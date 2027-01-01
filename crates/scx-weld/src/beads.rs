// Written for solidcorex. Apache-2.0.
//! Beads for a set of picked joints on one or several parts (research 86 task WE2, row
//! `LP3-A`: the pin's `beads_among`).
//!
//! [`beads`] lays a bead along every picked joint with one crown (a weld has one profile).
//! A joint is an edge of one part ([`BeadJoint::Edge`], built as [`bead`](crate::bead()) builds it) or two
//! faces, of one part or two, along a curve where they meet ([`BeadJoint::Faces`]: a gusset
//! on a plate against a tube is three joints, gusset and plate, gusset and tube, tube and
//! plate). Each bead is a function of its own joint, its parts and the crown alone, so the
//! beads are the same whatever order the joints are listed in or what else is picked, and
//! the failures are reported as a set, not as the first one met.
//!
//! Beads meet at a corner where their joints' ends lie within the weld's fit (0.01 mm, the
//! pin's `WELD_FIT_TOLERANCE`) of each other, not only at a vertex two edges share. The
//! corners are built as the pin's `corner_beads` builds them (row `PF530`,
//! [`crate::corner`]): two joints that run on share one square end; an inside corner at 90°
//! or more is joined as it is; below 90° each bead is cut at the other's wall, its toes
//! behind that wall counting as on their face; an outside corner is closed by the first
//! bead's end section turned about the floor's normal to the second's, or mitred
//! ([`beads_with`], [`OutsideCorner::Mitre`], and always with more than two beads there);
//! beads that share no face cross, and beads on the two sides of one wall are joined as
//! they are. The beads of a
//! corner group (joints linked through corners) are joined into one body by
//! `scx_boolean`, one [`Weld`]; a joint that meets no other is a [`Weld`] of its own bead.
//! A corner none of these builds is refused as [`BeadsError::Corner`] with its cause.

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_make::MakeError;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::PlanarError;
use std::borrow::Cow;

use scx_algo::point_grid::PointGrid;
use scx_num::budget::Exhausted;

use crate::bead::{Bead, Joint, NoItems, bead_cut};
use crate::corner::{
    self, CornerEnd, CornerRead, CornerWhy, OutsideCorner, OutsideCorners, WallCut,
};
use crate::error::{BeadError, JointFailure};
use crate::run::BeadRun;
use crate::section::{Crown, Legs};

/// Where one bead of [`beads`] lies.
#[derive(Debug, Clone, PartialEq)]
pub enum BeadJoint {
    /// An edge of `parts[part]`, as [`bead`](crate::bead()) takes it.
    Edge {
        /// The part the edge is of.
        part: usize,
        /// The edge, its legs and the face the first leg runs along.
        joint: Joint,
    },
    /// Face `faces[0]` of `parts[parts[0]]` and face `faces[1]` of `parts[parts[1]]` along
    /// `curve` over `interval`, a piece of the line where the two faces meet (as their
    /// intersection gives it): a bead between two parts.
    Faces {
        /// The parts the two faces are of, in order.
        parts: [usize; 2],
        /// The two faces, the first the one the first leg runs along.
        faces: [FaceId; 2],
        /// The legs, two distances.
        legs: Legs,
        /// Where the two faces meet.
        curve: Curve,
        /// The piece of `curve` the bead runs along.
        interval: Extent1d,
    },
}

impl BeadJoint {
    /// The parts its two faces are on, in order.
    #[must_use]
    pub const fn parts(&self) -> [usize; 2] {
        match self {
            Self::Edge { part, .. } => [*part; 2],
            Self::Faces { parts, .. } => *parts,
        }
    }

    /// Its curve's ends and its unit directions away from them, at its start and at its end;
    /// `None` for an edge not in its part or with no curve, or a curve with no tangent at an
    /// end (the bead refuses those itself).
    fn ends(&self, parts: &[&Brep], chain: &[EdgeId]) -> Option<[(Point3, Option<Vec3>); 2]> {
        let (curve, interval) = match self {
            Self::Edge { part, .. } => {
                let (curve, interval, _) = crate::bead::reach(parts.get(*part)?, chain)?;
                (curve, interval)
            }
            Self::Faces {
                curve, interval, ..
            } => (curve, *interval),
        };
        let end = |t: f64, away: f64, side: Approach| {
            let j = curve.jet::<1>(t, side);
            let [d] = j.d;
            (j.point, d.normalized().map(|u| u.as_vec() * away))
        };
        Some([
            end(interval.min(), 1.0, Approach::Above),
            end(interval.max(), -1.0, Approach::Below),
        ])
    }

    /// Whether its curve (along `chain` for an edge) is a line within the approximation
    /// tolerance `approx`, as the planar bead reads it.
    fn straight(&self, parts: &[&Brep], chain: &[EdgeId], approx: f64) -> bool {
        let (curve, interval) = match self {
            Self::Edge { part, .. } => {
                match parts.get(*part).and_then(|b| crate::bead::reach(b, chain)) {
                    Some((curve, interval, _)) => (curve, interval),
                    None => return false,
                }
            }
            Self::Faces {
                curve, interval, ..
            } => (curve, *interval),
        };
        curve.line_within(interval, approx).is_some()
    }

    /// Its bead, along `chain` for an edge ([`crate::bead::reach`]), toes inside `cuts`
    /// counting as on their faces, carried `carry` past its start and its end (a mitre).
    #[allow(clippy::too_many_arguments)]
    fn bead(
        &self,
        parts: &[&Brep],
        chain: &[EdgeId],
        crown: Crown,
        run: &BeadRun,
        cuts: &[WallCut],
        carry: [f64; 2],
        cx: &mut Cx<'_>,
    ) -> Result<Bead, BeadError> {
        match self {
            Self::Edge { part, joint } => match parts.get(*part) {
                Some(body) => bead_cut(body, *joint, chain, crown, run, cuts, carry, cx),
                None => Err(BeadError::Defect(crate::error::BeadDefect::Frame)),
            },
            Self::Faces {
                parts: [a, b],
                faces,
                legs,
                curve,
                interval,
            } => match (parts.get(*a), parts.get(*b)) {
                (Some(pa), Some(pb)) => crate::foot::bead_between(
                    [pa, pb],
                    *faces,
                    *legs,
                    curve,
                    *interval,
                    crown,
                    run,
                    cuts,
                    carry,
                    cx,
                ),
                _ => Err(BeadError::Defect(crate::error::BeadDefect::Frame)),
            },
        }
    }

    /// Its legs, two distances, mm; `None` for legs given otherwise.
    fn distances(&self) -> Option<[f64; 2]> {
        let legs = match self {
            Self::Edge { joint, .. } => joint.legs,
            Self::Faces { legs, .. } => *legs,
        };
        match legs {
            Legs::Distances(d) => Some(d.map(Length::mm)),
            _ => None,
        }
    }

    /// Its bead's end at its start (`at_start`) or its end, as a corner reads it.
    fn end(
        &self,
        parts: &[&Brep],
        chain: &[EdgeId],
        crown: Crown,
        at_start: bool,
        cx: &Cx<'_>,
    ) -> Result<crate::foot::EndReading, BeadError> {
        let none = || BeadError::Defect(crate::error::BeadDefect::Frame);
        match self {
            Self::Edge { part, joint } => {
                let body = parts.get(*part).ok_or_else(none)?;
                crate::foot::end_of_edge(body, *joint, chain, crown, at_start, cx)
            }
            Self::Faces {
                parts: [a, b],
                faces,
                legs,
                curve,
                interval,
            } => {
                let (pa, pb) = (
                    parts.get(*a).ok_or_else(none)?,
                    parts.get(*b).ok_or_else(none)?,
                );
                crate::foot::end_of_faces(
                    [pa, pb],
                    *faces,
                    *legs,
                    curve,
                    *interval,
                    crown,
                    at_start,
                    cx,
                )
            }
        }
    }
}

/// The beads of one joint, or of joints linked through corners, as one body.
#[derive(Debug, Clone)]
pub enum Weld {
    /// A joint that meets no other at a corner, and its bead.
    Alone {
        /// The joint's index in the call.
        joint: usize,
        /// Its bead.
        bead: Bead,
    },
    /// Joints linked through corners: their beads cut at the walls they run into, the
    /// outside corners' wraps added, all joined into one body.
    Corners {
        /// The joints' indices in the call, in order.
        joints: Vec<usize>,
        /// The joined body (no changes: every entity is new) and the work done.
        done: Done<NoItems>,
        /// The outside corners wrapped round walls that lean off square to their floors
        /// (the pin's `BeadNotice::WrapOnLeaningWalls`), what the user is told.
        leaning: Vec<Leaning>,
    },
}

/// An outside corner wrapped round a wall leaning off square to its floor past the weld's
/// fit (the pin's `BeadNotice::WrapOnLeaningWalls`): where a wall leans out over its bead,
/// the part's corner is cut from the wrap behind both walls' planes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Leaning {
    /// The corner.
    pub at: Point3,
    /// The larger of the two walls' leans off square to the floor, in degrees: positive
    /// leaning out over the bead.
    pub lean: f64,
}

impl Weld {
    /// The joints whose beads it holds, in index order.
    #[must_use]
    pub fn joints(&self) -> Cow<'_, [usize]> {
        match self {
            Self::Alone { joint, .. } => Cow::Owned(vec![*joint]),
            Self::Corners { joints, .. } => Cow::Borrowed(joints),
        }
    }
}

impl Outcome for Weld {
    fn body(&self) -> &Brep {
        match self {
            Self::Alone { bead, .. } => &bead.done.body,
            Self::Corners { done, .. } => &done.body,
        }
    }

    fn changes(&self) -> Cow<'_, Changes> {
        match self {
            Self::Alone { bead, .. } => Cow::Borrowed(&bead.done.changes),
            Self::Corners { done, .. } => Cow::Borrowed(&done.changes),
        }
    }

    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        match self {
            Self::Alone { bead, .. } => Cow::Borrowed(&bead.done.report.warnings),
            Self::Corners { done, .. } => Cow::Borrowed(&done.report.warnings),
        }
    }

    fn into_body(self) -> Brep {
        match self {
            Self::Alone { bead, .. } => bead.done.body,
            Self::Corners { done, .. } => done.body,
        }
    }
}

/// Why a corner's pieces did not build or join: the kernel's or a boolean's refusal.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CornerBuild {
    /// A cut's block or a wrap had no frame: the corner's directions do not span one.
    Frame,
    /// A cut's block was not made.
    Block(MakeError),
    /// A wrap's profile is not a region.
    Profile(PlanarError),
    /// A wrap was not turned.
    Wrap(MakeError),
    /// A cut or a join was refused.
    Boolean(BooleanError),
}

impl core::fmt::Display for CornerBuild {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Frame => write!(f, "the corner's directions span no frame"),
            Self::Block(e) => write!(f, "a cut's block was not made: {e}"),
            Self::Profile(e) => write!(f, "a wrap's profile is not a region: {e}"),
            Self::Wrap(e) => write!(f, "a wrap was not turned: {e}"),
            Self::Boolean(e) => write!(f, "a cut or join was refused: {e}"),
        }
    }
}

/// How near two joints' ends lie to meet at a corner, mm: the weld's fit (the pin's
/// `WELD_FIT_TOLERANCE`).
const MEET: f64 = 0.01;

/// Why no beads were made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BeadsError {
    /// No joint was picked.
    NoJoints,
    /// A joint names a part that is not given (the first such joint).
    NoPart {
        /// The joint's index.
        joint: usize,
        /// The part it names.
        part: usize,
    },
    /// An edge of a part is picked twice (the smallest such part and edge): its bead would
    /// be made twice.
    TwiceListed {
        /// The part.
        part: usize,
        /// The edge.
        edge: EdgeId,
    },
    /// Some joints have no bead, each with its cause, sorted by joint. Nothing is built for
    /// the others: the call is all or nothing.
    Joints(Vec<JointFailure>),
    /// Beads meet at a corner this build does not make: the ends of `joints` lie within
    /// the weld's fit of `at` (the least of them by x, then y, then z), refused for `why`.
    /// The least such corner by its point.
    Corner {
        /// The corner's point.
        at: Point3,
        /// The joints meeting there, in index order.
        joints: Vec<usize>,
        /// Why it is not built.
        why: CornerWhy,
    },
    /// A corner's cut, wrap or join failed (the corner's point and the joints of its
    /// group).
    CornerBuild {
        /// The corner's point, or the group's first corner's for a join.
        at: Point3,
        /// The group's joints, in index order.
        joints: Vec<usize>,
        /// What failed (boxed: a boolean's error is large).
        cause: Box<CornerBuild>,
    },
    /// A single corner is chosen ([`OutsideCorners::at`]) at a place that is no outside corner
    /// of these beads.
    NoOutsideCorner {
        /// The place given.
        at: Point3,
    },
    /// A single corner is chosen at a place within the weld's fit of two outside corners.
    BetweenCorners {
        /// The place given.
        at: Point3,
    },
    /// Two of the single corners chosen are the same corner.
    ChosenTwice {
        /// The corner's point.
        at: Point3,
    },
    /// Matching the single corners chosen to the beads' corners took more work than the caller
    /// allows.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped,
}

impl BeadsError {
    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoJoints => "no_joints",
            Self::NoPart { .. } => "no_part",
            Self::TwiceListed { .. } => "twice_listed",
            Self::Joints(_) => "joints",
            Self::Corner { .. } => "corner",
            Self::CornerBuild { .. } => "corner_build",
            Self::NoOutsideCorner { .. } => "no_outside_corner",
            Self::BetweenCorners { .. } => "between_corners",
            Self::ChosenTwice { .. } => "chosen_twice",
            Self::Exhausted(_) => "exhausted",
            Self::Stopped => "stopped",
        }
    }

    /// The largest crown that builds on every joint that failed only for its crown: the
    /// smallest fit over the failures (above `floor`, the resolution's zone), so one retry
    /// with it clears them all. `None` when no joint failed for its crown, or a joint failed
    /// for another cause too (a retry would not build).
    #[must_use]
    pub fn largest_sagitta(&self, floor: Length) -> Option<Length> {
        let Self::Joints(all) = self else {
            return None;
        };
        let mut least: Option<Length> = None;
        for f in all {
            let BeadError::Refused(r) = &f.error else {
                return None;
            };
            let fit = r.largest_sagitta(floor)?;
            if least.is_none_or(|l| fit.mm() < l.mm()) {
                least = Some(fit);
            }
        }
        least
    }
}

impl core::fmt::Display for BeadsError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NoJoints => write!(f, "no joint is picked"),
            Self::NoPart { joint, part } => {
                write!(f, "joint {joint} names part {part}, which is not given")
            }
            Self::TwiceListed { part, .. } => {
                write!(f, "an edge of part {part} is picked twice")
            }
            Self::Joints(all) => {
                write!(f, "{} joint(s) have no bead:", all.len())?;
                for j in all {
                    write!(f, " joint {}: {};", j.joint, j.error)?;
                }
                Ok(())
            }
            Self::Corner { at, joints, why } => write!(
                f,
                "{} beads meet at ({}, {}, {}); their corner is not built ({})",
                joints.len(),
                at.x,
                at.y,
                at.z,
                why.name()
            ),
            Self::CornerBuild { at, cause, .. } => write!(
                f,
                "the beads' corner at ({}, {}, {}) did not build: {cause}",
                at.x, at.y, at.z
            ),
            Self::NoOutsideCorner { at } => write!(
                f,
                "a choice is given at ({}, {}, {}), where these beads have no outside corner",
                at.x, at.y, at.z
            ),
            Self::BetweenCorners { at } => write!(
                f,
                "the choice at ({}, {}, {}) is within the weld's fit of two outside corners",
                at.x, at.y, at.z
            ),
            Self::ChosenTwice { at } => write!(
                f,
                "two choices are given for the corner at ({}, {}, {})",
                at.x, at.y, at.z
            ),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "stopped"),
        }
    }
}

impl core::error::Error for BeadsError {}

impl From<Exhausted> for BeadsError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<scx_num::budget::Stopped> for BeadsError {
    fn from(_: scx_num::budget::Stopped) -> Self {
        Self::Stopped
    }
}

/// The welds along `joints` on `parts`: a joint that meets no other at a corner is a
/// [`Weld::Alone`] of its bead, built as [`bead`](crate::bead()) builds an edge's and by toes along its
/// curve between faces; joints linked through corners are one [`Weld::Corners`], their
/// beads cut and wrapped as the corners need and joined (the module docs). All take
/// `crown`, and `run`'s spans and ends along each joint (the pin's `spans` and `ends`, one
/// for every joint; as [`bead`](crate::bead()) takes them). The welds come in order of each one's first joint; a joint's bead does not
/// depend on the order of the joints, only on the corners its ends meet.
///
/// With spans, a corner joins only the ends whose span reaches it (the first span starting
/// there, the last ending there), each square there whatever `run`'s ends say, the corner's
/// lengths those spans' (the pin's Q286: the shaped ends go on the chain's free ends). With
/// fewer than two such beads there is no corner: each end there is free, its own shape, and
/// the beads are joined as they are. Below 90° inside, a cut bead whose span stops short of
/// its other end before it passes its part behind the wall is refused
/// ([`CornerWhy::Spans`]).
///
/// # Errors
///
/// - [`BeadsError::NoJoints`], [`BeadsError::NoPart`], [`BeadsError::TwiceListed`].
/// - [`BeadsError::Corner`] for a corner not built, with its cause, read from the joints'
///   ends before any bead is built.
/// - [`BeadsError::Joints`] with every joint whose bead (or end at a corner) is refused,
///   sorted by joint.
/// - [`BeadsError::CornerBuild`] where a corner's cut, wrap or join fails.
/// - [`BeadsError::Stopped`] when `cx.stop` is set (the one cause that depends on timing).
///
/// A refused call returns no welds; every part is only read.
pub fn beads(
    parts: &[&Brep],
    joints: &[BeadJoint],
    crown: Crown,
    run: &BeadRun,
    cx: &mut Cx<'_>,
) -> Result<Vec<Weld>, BeadsError> {
    beads_with(parts, joints, crown, run, OutsideCorner::default(), cx)
}

/// [`beads`] with two beads round an outside corner meeting as `outside` asks (the pin's
/// `beads_among_with` and `bead_body_with`): wrapped, or mitred to a sharp point, each bead
/// carried past the vertex along its own line and cut on the plane halfway between the two.
/// Three or more beads at an outside corner are mitred whichever is asked.
///
/// # Errors
///
/// Those of [`beads`]; mitred, [`CornerWhy::NotStraight`] for a joint not straight between
/// two planes, and a bead built by its toes (legs leaving a toe obtuse, a joint between
/// faces) refused [`crate::BeadUnsupported::CarriedAlongToes`].
pub fn beads_with(
    parts: &[&Brep],
    joints: &[BeadJoint],
    crown: Crown,
    run: &BeadRun,
    outside: OutsideCorner,
    cx: &mut Cx<'_>,
) -> Result<Vec<Weld>, BeadsError> {
    beads_at(parts, joints, crown, run, &outside.into(), cx).map(|w| w.welds)
}

/// The welds of [`beads_at`], and how their outside corners were met.
#[derive(Debug, Clone)]
pub struct Welds {
    /// The welds, as [`beads_with`] gives them.
    pub welds: Vec<Weld>,
    /// Every outside corner of the welds, by x, then y, then z.
    pub corners: Vec<CornerRead>,
}

/// [`beads_with`] with a choice for each outside corner: `outside` says how all are met, and
/// how single ones are, given by their place. The answer lists each outside corner, how it was
/// met and whether a mitre builds there.
///
/// # Errors
///
/// Those of [`beads_with`]; [`BeadsError::NoOutsideCorner`] for a place that is no outside
/// corner of these beads (also one their spans do not reach), [`BeadsError::BetweenCorners`]
/// for a place within the weld's fit of two of them, [`BeadsError::ChosenTwice`] for a corner
/// given twice, [`CornerWhy::WrapOfMany`] where a wrap is asked for one corner of three or
/// more beads, and [`BeadsError::Exhausted`] where matching the places runs out of work.
///
/// The order of `outside.at` changes nothing: of several places refused alike the least by x,
/// then y, then z is named, and a place in doubt before a corner that is refused. A place with a
/// coordinate that is not finite is no outside corner, and is named before any other.
pub fn beads_at(
    parts: &[&Brep],
    joints: &[BeadJoint],
    crown: Crown,
    run: &BeadRun,
    outside: &OutsideCorners,
    cx: &mut Cx<'_>,
) -> Result<Welds, BeadsError> {
    if joints.is_empty() {
        return Err(BeadsError::NoJoints);
    }
    for (i, j) in joints.iter().enumerate() {
        if let Some(&part) = j.parts().iter().find(|&&p| p >= parts.len()) {
            return Err(BeadsError::NoPart { joint: i, part });
        }
    }
    let mut edges: Vec<(usize, EdgeId)> = joints
        .iter()
        .filter_map(|j| match j {
            BeadJoint::Edge { part, joint } => Some((*part, joint.edge)),
            BeadJoint::Faces { .. } => None,
        })
        .collect();
    edges.sort_unstable();
    if let Some(&(part, edge)) = edges
        .iter()
        .zip(edges.iter().skip(1))
        .find_map(|(a, b)| (a == b).then_some(a))
    {
        return Err(BeadsError::TwiceListed { part, edge });
    }
    let units = units(parts, joints);
    built(parts, &units, crown, run, outside, cx)
        .map(|w| Welds {
            welds: over_welds(w.welds, &units),
            corners: w.corners,
        })
        .map_err(|e| over_error(e, &units))
}

/// A toe of a joint's bead lying over a hole of its face ([`holes_under`]): the joint's
/// index in the joints asked, and the part the hole is in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HoleUnder {
    /// The joint's index.
    pub joint: usize,
    /// The part's index.
    pub part: usize,
}

/// Which toes of the beads [`beads`] builds for `joints` among `parts` over `run` lie over a
/// hole of their face (the pin's `holes_under`, #29090): one [`HoleUnder`] for each joint and
/// part, in joint order. The bead is built over such a hole; a caller tells the user of it
/// (the pin's notice). A hole is an inner loop of the face whose rim is proved convex all
/// along (a hole through the part, a blind hole, a pocket); a hole that cuts the joint is a
/// gap, not a hole under the toe, and is not told. A joint's toes are read as its bead's:
/// each strip from the root to the toe over the run's spans, proved against the holes' rims.
/// Parts with no face of more than one loop answer none at once, their joints not read; a
/// joint whose legs are not two distances tells nothing. The parts are only read.
///
/// # Errors
///
/// [`BeadsError::NoJoints`], [`BeadsError::NoPart`]; [`BeadsError::Joints`] with each joint
/// whose reading is refused (as its bead's reading would be), sorted by joint;
/// [`BeadsError::Stopped`].
pub fn holes_under(
    parts: &[&Brep],
    joints: &[BeadJoint],
    run: &BeadRun,
    cx: &Cx<'_>,
) -> Result<Vec<HoleUnder>, BeadsError> {
    if joints.is_empty() {
        return Err(BeadsError::NoJoints);
    }
    for (i, j) in joints.iter().enumerate() {
        if let Some(&part) = j.parts().iter().find(|&&p| p >= parts.len()) {
            return Err(BeadsError::NoPart { joint: i, part });
        }
    }
    // parts with no face of more than one loop have no hole: none, without reading the
    // joints (every weld may ask this)
    if !parts.iter().any(|b| b.faces().any(|f| f.loops().len() > 1)) {
        return Ok(Vec::new());
    }
    let mut found = Vec::new();
    let mut failed = Vec::new();
    for (i, joint) in joints.iter().enumerate() {
        let over = match joint {
            BeadJoint::Edge { part, joint: asked } => {
                if !matches!(asked.legs, Legs::Distances(_)) {
                    continue;
                }
                let Some(body) = parts.get(*part) else {
                    continue;
                };
                crate::foot::holes_under_edge(body, *asked, run, cx)
            }
            BeadJoint::Faces {
                parts: [a, b],
                faces,
                legs,
                curve,
                interval,
            } => {
                if !matches!(legs, Legs::Distances(_)) {
                    continue;
                }
                let (Some(pa), Some(pb)) = (parts.get(*a), parts.get(*b)) else {
                    continue;
                };
                crate::foot::holes_under_faces([pa, pb], *faces, *legs, (curve, *interval), run, cx)
            }
        };
        match over {
            Ok(over) => {
                for (side, part) in joint.parts().into_iter().enumerate() {
                    let hole = HoleUnder { joint: i, part };
                    if over.get(side).copied().unwrap_or(false) && !found.contains(&hole) {
                        found.push(hole);
                    }
                }
            }
            Err(BeadError::Stopped) => return Err(BeadsError::Stopped),
            Err(error) => failed.push(JointFailure { joint: i, error }),
        }
    }
    if failed.is_empty() {
        Ok(found)
    } else {
        Err(BeadsError::Joints(failed))
    }
}

/// A cut at an inside corner below 90° still to place ([`built`]): the cut bead's end (its
/// unit, and whether at its start), its length, the bound on its part behind the wall, the
/// cut, and the corner's point and joints.
type WallRun = ((usize, bool), f64, f64, WallCut, Point3, Vec<usize>);

/// The beads of `units` ([`beads`] after its checks), in the units' indices.
fn built(
    parts: &[&Brep],
    units: &[Unit],
    crown: Crown,
    run: &BeadRun,
    outside: &OutsideCorners,
    cx: &mut Cx<'_>,
) -> Result<Welds, BeadsError> {
    let approx = cx.doc.resolution().approx().mm();
    let corners = corners(parts, units, run)?;
    // a corner's ends refuse two halves (`foot`'s HalvesAlongToes) before any plan
    let sagitta = match crown {
        Crown::Flat | Crown::Halves(_) => 0.0,
        Crown::Convex(h) => h.mm(),
        Crown::Concave(h) => -h.mm(),
    };
    // every corner read and planned before any bead is built: its cuts on each bead and
    // its wraps, with the ends the wraps turn
    let mut cuts: Vec<Vec<WallCut>> = vec![Vec::new(); units.len()];
    // per unit, how far its bead is carried past its start and its end (a mitre)
    let mut carried: Vec<[f64; 2]> = vec![[0.0; 2]; units.len()];
    let mut failed: Vec<JointFailure> = Vec::new();
    let mut refused: Option<(Point3, Vec<usize>, CornerWhy)> = None;
    let mut picks = Picks::default();
    picks.fill(outside, &corners, cx)?;
    // per corner, how its outside pair is met, also where the corner is then refused
    let mut reads: Vec<Option<CornerRead>> = vec![None; corners.len()];
    let mut planned: Vec<(Point3, Vec<CornerEnd>, Vec<corner::Wrap>)> = Vec::new();
    // beads that run on smoothly into each other at a corner (each end and its bead's
    // length), and the cuts at inside corners below 90° still to place: the cut bead's end,
    // its length, the bound on its part behind the wall, the cut, and the corner
    let mut smooth: Vec<[((usize, bool), f64); 2]> = Vec::new();
    let mut walls: Vec<WallRun> = Vec::new();
    // per unit, whether its start, its end, is joined at a corner: square there, whatever
    // shape the run asks for its ends (the pin's Q286: the shaped ends go on the chain's
    // free ends)
    let mut square: Vec<[bool; 2]> = vec![[false; 2]; units.len()];
    for (nth, c) in corners.iter().enumerate() {
        // the ends whose span reaches the corner (the pin's `corner_beads`); fewer than two
        // beads there: no corner, each end there is free, its own shape, and the beads are
        // joined as they are ([`weld_groups`] still unites the corner's group)
        let joined: Vec<(usize, bool)> = c
            .ends
            .iter()
            .copied()
            .filter(|&(_, at_start)| run.reaching(at_start).is_some())
            .collect();
        let mut meeting: Vec<usize> = joined.iter().map(|e| e.0).collect();
        meeting.sort_unstable();
        meeting.dedup();
        if meeting.len() < 2 {
            continue;
        }
        let mut ends = Vec::with_capacity(joined.len());
        let mut why = None;
        for &(j, at_start) in &joined {
            let Some(unit) = units.get(j) else { continue };
            let joint = &unit.joint;
            let Some(legs) = joint.distances() else {
                why = Some(CornerWhy::Legs);
                break;
            };
            if let Some([start, end]) = square.get_mut(j) {
                *if at_start { start } else { end } = true;
            }
            match joint.end(parts, &unit.edges, crown, at_start, cx) {
                Ok(mut end) => {
                    // the bead's length at the corner: its span there
                    let share = run.reaching(at_start).map_or(1.0, |s| s.to() - s.from());
                    end.length *= share;
                    ends.push(CornerEnd {
                        joint: j,
                        at_start,
                        parts: joint.parts(),
                        legs,
                        straight: end.planar == [true; 2]
                            && joint.straight(parts, &unit.edges, approx),
                        end,
                    });
                }
                Err(BeadError::Stopped) => return Err(BeadsError::Stopped),
                Err(error) => {
                    if !failed.iter().any(|f| f.joint == j) {
                        failed.push(JointFailure { joint: j, error });
                    }
                }
            }
        }
        let own = picks.only(nth, outside);
        let how = own.unwrap_or(outside.all);
        let mut plan = || {
            let (met, plan) = corner::plan(c.at, &ends, sagitta, how);
            if let (Some(met), Some(read)) = (met, reads.get_mut(nth)) {
                *read = Some(CornerRead {
                    at: c.at,
                    how: met.how,
                    mitre_builds: met.mitre_builds,
                });
                if own == Some(OutsideCorner::Wrap) && met.how == OutsideCorner::Mitre {
                    return Err(CornerWhy::WrapOfMany);
                }
            }
            plan
        };
        let why = match why {
            Some(w) => Some(w),
            None if ends.len() != joined.len() => continue,
            None => match plan() {
                Ok(plan) => {
                    let of = |e: &CornerEnd| ((e.joint, e.at_start), e.end.length);
                    for (e, cut, need) in plan.cuts {
                        let Some(end) = ends.get(e) else { continue };
                        match need {
                            Some(need) => {
                                let (me, length) = of(end);
                                walls.push((me, length, need, cut, c.at, c.joints()));
                            }
                            None => {
                                if let Some(list) = cuts.get_mut(end.joint) {
                                    list.push(cut);
                                }
                            }
                        }
                    }
                    for [x, y] in plan.smooth {
                        if let (Some(x), Some(y)) = (ends.get(x), ends.get(y)) {
                            smooth.push([of(x), of(y)]);
                        }
                    }
                    for (e, by) in plan.carry {
                        let Some(end) = ends.get(e) else { continue };
                        if let Some(side) = carried
                            .get_mut(end.joint)
                            .and_then(|c| c.get_mut(usize::from(!end.at_start)))
                        {
                            *side = side.max(by);
                        }
                    }
                    planned.push((c.at, ends, plan.wraps));
                    None
                }
                Err(w) => Some(w),
            },
        };
        if let Some(why) = why {
            let lower = refused.as_ref().is_none_or(|(l, _, _)| less(c.at, *l));
            if lower {
                refused = Some((c.at, c.joints(), why));
            }
        }
    }
    // each cut at an inside corner below 90° on its bead, and on the beads that bead runs
    // on into smoothly from its other end until their lengths together pass its part
    // behind the wall (the pin's T29: a tube's foot split by its seam near the corner); a
    // run no longer than that is refused. The run is along material that runs on: a bead
    // whose span stops short of its other end (named spans) has a gap there, past which
    // nothing of this part is ([`CornerWhy::Spans`]). The bound is a plane's, so it can
    // refuse a bead against a cylinder whose cut would leave some of it, as the pin does.
    let whole = !run.named_spans();
    for (me, length, need, cut, at, joints) in walls {
        let mut run = length;
        let mut seen = vec![me.0];
        let mut on = me;
        if let Some(c) = cuts.get_mut(me.0) {
            c.push(cut);
        }
        while run <= need {
            if !whole {
                if refused.as_ref().is_none_or(|(l, _, _)| less(at, *l)) {
                    refused = Some((at, joints, CornerWhy::Spans));
                }
                break;
            }
            // the run leaves the bead at its other end
            let out = (on.0, !on.1);
            let next = smooth.iter().find_map(|&[(i, _), (j, lj)]| {
                (i == out && !seen.contains(&j.0)).then_some((j, lj))
            });
            let next = next.or_else(|| {
                smooth.iter().find_map(|&[(i, li), (j, _)]| {
                    (j == out && !seen.contains(&i.0)).then_some((i, li))
                })
            });
            let Some((into, lj)) = next else {
                if refused.as_ref().is_none_or(|(l, _, _)| less(at, *l)) {
                    refused = Some((at, joints, CornerWhy::TooShort));
                }
                break;
            };
            seen.push(into.0);
            run += lj;
            on = into;
            if let Some(c) = cuts.get_mut(into.0) {
                c.push(cut);
            }
        }
    }
    // a choice in doubt was not taken as made, so it is refused before the corner it left as
    // the others; a place without a corner only once every corner is read. A joint's end
    // refused has no corner planned: its own refusal comes before both
    if failed.is_empty()
        && let Some(e) = picks.doubtful(outside, &reads)
    {
        return Err(e);
    }
    if let Some((at, joints, why)) = refused {
        return Err(BeadsError::Corner { at, joints, why });
    }
    if failed.is_empty()
        && let Some(e) = picks.nowhere(outside, &reads)
    {
        return Err(e);
    }
    let mut reads: Vec<CornerRead> = reads.into_iter().flatten().collect();
    reads.sort_by(|a, b| order(a.at, b.at));
    let mut made: Vec<Option<Bead>> = Vec::with_capacity(units.len());
    for (i, unit) in units.iter().enumerate() {
        if failed.iter().any(|f| f.joint == i) {
            made.push(None);
            continue;
        }
        let mine = cuts.get(i).map_or(&[][..], Vec::as_slice);
        let carry = carried.get(i).copied().unwrap_or_default();
        let squared = square.get(i).copied().unwrap_or_default();
        let own = if squared == [false; 2] {
            None
        } else {
            Some(run.squared_at(squared))
        };
        match unit.joint.bead(
            parts,
            &unit.edges,
            crown,
            own.as_ref().unwrap_or(run),
            mine,
            carry,
            cx,
        ) {
            Ok(b) => made.push(Some(b)),
            Err(BeadError::Stopped) => return Err(BeadsError::Stopped),
            Err(error) => {
                failed.push(JointFailure { joint: i, error });
                made.push(None);
            }
        }
    }
    if !failed.is_empty() {
        failed.sort_by_key(|f| f.joint);
        return Err(BeadsError::Joints(failed));
    }
    let welds = weld_groups(units.len(), &corners, made, &cuts, &planned, cx)?;
    Ok(Welds {
        welds,
        corners: reads,
    })
}

/// The single corners chosen, matched to the corners once: planning a corner and judging a
/// place read the same matches.
#[derive(Default)]
struct Picks {
    /// Per corner of [`corners`], the choices whose place is within [`MEET`] of it; empty
    /// without choices.
    of: Vec<Vec<usize>>,
    /// Per choice, the corners within [`MEET`] of its place.
    near: Vec<Vec<usize>>,
}

impl Picks {
    /// Matches the choices `outside` makes for single ones of `corners`: one unit of work for
    /// each corner, each choice and each corner looked at for a choice. The lists grow only
    /// with what is paid for, so a stop or a spent budget leaves them no longer than that.
    ///
    /// # Errors
    ///
    /// A stop, a spent budget, or [`BeadsError::NoOutsideCorner`] for the least place that is
    /// not finite, after every choice is paid for.
    fn fill(
        &mut self,
        outside: &OutsideCorners,
        corners: &[Found],
        cx: &mut Cx<'_>,
    ) -> Result<(), BeadsError> {
        if outside.at.is_empty() {
            return Ok(());
        }
        let mut budget = cx.budget();
        cx.stop.check()?;
        budget.charge(corners.len() as u64)?;
        self.of.resize_with(corners.len(), Vec::new);
        let grid = PointGrid::new(corners.iter().map(|c| c.at), MEET);
        let mut unreal: Option<Point3> = None;
        for (i, &(place, _)) in outside.at.iter().enumerate() {
            cx.stop.check()?;
            budget.charge(1)?;
            let mut mine = Vec::new();
            if ![place.x, place.y, place.z].iter().all(|v| v.is_finite()) {
                if unreal.is_none_or(|l| less(place, l)) {
                    unreal = Some(place);
                }
                self.near.push(mine);
                continue;
            }
            for c in grid.near(place) {
                cx.stop.check()?;
                budget.charge(1)?;
                let (Some(corner), Some(of)) = (corners.get(c), self.of.get_mut(c)) else {
                    continue;
                };
                if corner.at.distance(place) <= MEET {
                    of.push(i);
                    mine.push(c);
                }
            }
            self.near.push(mine);
        }
        match unreal {
            Some(at) => Err(BeadsError::NoOutsideCorner { at: unsigned(at) }),
            None => Ok(()),
        }
    }

    /// The one choice made for corner `c`; none where there are more, which
    /// [`Self::doubtful`] refuses.
    fn only(&self, c: usize, outside: &OutsideCorners) -> Option<OutsideCorner> {
        let [i] = self.of.get(c)?[..] else {
            return None;
        };
        outside.at.get(i).map(|p| p.1)
    }

    /// The least place that is two of the corners `read` as outside ones, or least such corner
    /// that two places name.
    fn doubtful(
        &self,
        outside: &OutsideCorners,
        read: &[Option<CornerRead>],
    ) -> Option<BeadsError> {
        let mut least: Option<(Point3, BeadsError)> = None;
        let mut taken = vec![false; read.len()];
        for (&(at, _), near) in outside.at.iter().zip(&self.near) {
            let mut mine = (near.iter()).filter_map(|&c| Some((c, read.get(c)?.as_ref()?)));
            let Some((c, first)) = mine.next() else {
                continue;
            };
            let fault = if mine.next().is_some() {
                (at, BeadsError::BetweenCorners { at: unsigned(at) })
            } else if taken
                .get_mut(c)
                .is_some_and(|t| core::mem::replace(t, true))
            {
                (first.at, BeadsError::ChosenTwice { at: first.at })
            } else {
                continue;
            };
            if least.as_ref().is_none_or(|(l, _)| less(fault.0, *l)) {
                least = Some(fault);
            }
        }
        least.map(|l| l.1)
    }

    /// The least place that is none of the corners `read` as outside ones.
    fn nowhere(&self, outside: &OutsideCorners, read: &[Option<CornerRead>]) -> Option<BeadsError> {
        (outside.at.iter().zip(&self.near))
            .filter(|(_, near)| !near.iter().any(|&c| matches!(read.get(c), Some(Some(_)))))
            .map(|(p, _)| p.0)
            .reduce(|p, q| if less(q, p) { q } else { p })
            .map(|at| BeadsError::NoOutsideCorner { at: unsigned(at) })
    }
}

/// The welds: each corner group's beads (joints linked through corners) cut at the walls
/// they run into and joined with the group's wraps (the pin's `corner_beads` after its
/// checks), every other joint's bead alone; in order of each weld's first joint.
fn weld_groups(
    count: usize,
    corners: &[Found],
    made: Vec<Option<Bead>>,
    cuts: &[Vec<WallCut>],
    planned: &[(Point3, Vec<CornerEnd>, Vec<corner::Wrap>)],
    cx: &mut Cx<'_>,
) -> Result<Vec<Weld>, BeadsError> {
    // each joint takes the smallest joint index it is linked to through a corner
    let mut group: Vec<usize> = (0..count).collect();
    for c in corners {
        let js = c.joints();
        let Some(low) = js.iter().filter_map(|&j| group.get(j).copied()).min() else {
            continue;
        };
        let highs: Vec<usize> = js.iter().filter_map(|&j| group.get(j).copied()).collect();
        for g in &mut group {
            if highs.contains(g) {
                *g = low;
            }
        }
    }
    let mut beads: Vec<Option<Bead>> = made;
    let mut welds = Vec::new();
    for lead in 0..count {
        if group.get(lead) != Some(&lead) {
            continue;
        }
        let members: Vec<usize> = (0..count)
            .filter(|&j| group.get(j) == Some(&lead))
            .collect();
        let Some(first) = beads.get_mut(lead).and_then(Option::take) else {
            continue;
        };
        if members.len() == 1 {
            welds.push(Weld::Alone {
                joint: lead,
                bead: first,
            });
            continue;
        }
        let at = corners
            .iter()
            .find(|c| c.ends.iter().any(|e| e.0 == lead))
            .map_or(Point3::new(0.0, 0.0, 0.0), |c| c.at);
        let fail = |cause| BeadsError::CornerBuild {
            at,
            joints: members.clone(),
            cause: Box::new(cause),
        };
        let mut work = 0_u64;
        let mut last: Option<Report<scx_boolean::NoItems>> = None;
        let mut joined: Option<Brep> = None;
        for &j in &members {
            let bead = if j == lead {
                Some(first.clone())
            } else {
                beads.get_mut(j).and_then(Option::take)
            };
            let Some(bead) = bead else { continue };
            work += bead.done.report.work;
            let mut body = bead.done.body;
            for cut in cuts.get(j).map_or(&[][..], Vec::as_slice) {
                let block = cut.block(cx).map_err(|f| {
                    fail(match f {
                        corner::PieceFault::Make(m) => CornerBuild::Block(m),
                        corner::PieceFault::Profile(p) => CornerBuild::Profile(p),
                        corner::PieceFault::Frame => CornerBuild::Frame,
                        corner::PieceFault::Boolean(e) => CornerBuild::Boolean(e),
                    })
                })?;
                let done = boolean(&body, &block, BooleanOp::Subtract, cx)
                    .map_err(|e| fail(CornerBuild::Boolean(e)))?;
                work += done.report.work;
                body = done.body;
                last = Some(done.report);
            }
            joined = Some(match joined {
                None => body,
                Some(sum) => {
                    let done = boolean(&sum, &body, BooleanOp::Union, cx)
                        .map_err(|e| fail(CornerBuild::Boolean(e)))?;
                    work += done.report.work;
                    let b = done.body;
                    last = Some(done.report);
                    b
                }
            });
        }
        let mut leaning = Vec::new();
        for (at, ends, wraps) in planned.iter().filter(|(_, ends, _)| {
            ends.first()
                .is_some_and(|e| group.get(e.joint) == Some(&lead))
        }) {
            for w in wraps {
                let (Some(e), Some(other)) = (ends.get(w.end), ends.get(w.other)) else {
                    continue;
                };
                let (piece, cut) = corner::wrap(e, other, w, cx).map_err(|f| {
                    fail(match f {
                        corner::PieceFault::Profile(p) => CornerBuild::Profile(p),
                        corner::PieceFault::Make(m) => CornerBuild::Wrap(m),
                        corner::PieceFault::Frame => CornerBuild::Frame,
                        corner::PieceFault::Boolean(e) => CornerBuild::Boolean(e),
                    })
                })?;
                work += cut;
                if let Some(lean) = w.lean {
                    leaning.push(Leaning { at: *at, lean });
                }
                let Some(sum) = joined.take() else { continue };
                let done = boolean(&sum, &piece, BooleanOp::Union, cx)
                    .map_err(|e| fail(CornerBuild::Boolean(e)))?;
                work += done.report.work;
                joined = Some(done.body);
                last = Some(done.report);
            }
        }
        let Some(body) = joined else { continue };
        let report = match last {
            Some(r) => Report {
                warnings: r.warnings,
                skipped: Vec::new(),
                raised: r.raised,
                work,
                closed: Vec::new(),
            },
            None => Report::empty(work),
        };
        welds.push(Weld::Corners {
            joints: members,
            done: Done::new(body, Changes::default(), report),
            leaning,
        });
    }
    Ok(welds)
}

/// `p` with each zero positive: the one way a place is compared and named.
fn unsigned(p: Point3) -> Point3 {
    Point3::new(p.x + 0.0, p.y + 0.0, p.z + 0.0)
}

/// `p` against `q` by x, then y, then z; zero is one place, whatever its sign, and what is not
/// a number has its place too, so the least of a list is the same in any order.
fn order(p: Point3, q: Point3) -> core::cmp::Ordering {
    let (p, q) = (unsigned(p), unsigned(q));
    (p.x.total_cmp(&q.x))
        .then(p.y.total_cmp(&q.y))
        .then(p.z.total_cmp(&q.z))
}

/// Whether `p` comes before `q` by x, then y, then z.
fn less(p: Point3, q: Point3) -> bool {
    order(p, q).is_lt()
}

/// Ends that meet at a corner: its point (the least of them by x, then y, then z) and each
/// end as its joint's index and whether it is the joint's start.
struct Found {
    at: Point3,
    ends: Vec<(usize, bool)>,
}

impl Found {
    /// The joints meeting there, in index order.
    fn joints(&self) -> Vec<usize> {
        let mut js: Vec<usize> = self.ends.iter().map(|e| e.0).collect();
        js.sort_unstable();
        js.dedup();
        js
    }
}

/// One end of a joint: the joint's index, whether it is the joint's start, its point.
#[derive(Clone, Copy)]
struct End {
    joint: usize,
    at_start: bool,
    at: Point3,
}

/// The corners: the joints' ends gathered where they lie within [`MEET`] of each other
/// (linked through others, so the groups do not depend on the order), each with two or
/// more joints. Refused, the least corner by its point first: ends linked but not all within
/// [`MEET`] of each other ([`CornerWhy::Spread`]), and a closed joint whose two ends both
/// meet others there where `run`'s spans reach both ([`CornerWhy::BothEnds`]; an end no
/// span reaches is a free end, not in the corner: the pin's `ends_reached`).
fn corners(parts: &[&Brep], units: &[Unit], run: &BeadRun) -> Result<Vec<Found>, BeadsError> {
    let mut ends: Vec<End> = Vec::with_capacity(2 * units.len());
    for (i, u) in units.iter().enumerate() {
        let Some(both) = u.joint.ends(parts, &u.edges) else {
            continue;
        };
        for ((at, _), at_start) in both.into_iter().zip([true, false]) {
            ends.push(End {
                joint: i,
                at_start,
                at,
            });
        }
    }
    // each end takes the smallest group number it is linked to
    let mut group: Vec<usize> = (0..ends.len()).collect();
    loop {
        let mut changed = false;
        for (a, ea) in ends.iter().enumerate() {
            for (b, eb) in ends.iter().enumerate().skip(a + 1) {
                let (Some(&ga), Some(&gb)) = (group.get(a), group.get(b)) else {
                    continue;
                };
                if ga != gb && ea.at.distance(eb.at) <= MEET {
                    let low = ga.min(gb);
                    for g in &mut group {
                        if *g == ga || *g == gb {
                            *g = low;
                        }
                    }
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    let mut numbers = group.clone();
    numbers.sort_unstable();
    numbers.dedup();
    let mut found = Vec::new();
    let mut refused: Option<(Point3, Vec<usize>, CornerWhy)> = None;
    for n in numbers {
        let members: Vec<End> = ends
            .iter()
            .zip(&group)
            .filter(|&(_, &g)| g == n)
            .map(|(&e, _)| e)
            .collect();
        let c = Found {
            at: members
                .iter()
                .map(|e| e.at)
                .reduce(|p, q| if less(q, p) { q } else { p })
                .unwrap_or(Point3::new(0.0, 0.0, 0.0)),
            ends: members.iter().map(|e| (e.joint, e.at_start)).collect(),
        };
        let meeting = c.joints();
        let spread = members
            .iter()
            .any(|a| members.iter().any(|b| a.at.distance(b.at) > MEET));
        // the ends a span reaches; a joint with two of them here is a ring meeting others
        let mut active: Vec<usize> = members
            .iter()
            .filter(|e| run.reaching(e.at_start).is_some())
            .map(|e| e.joint)
            .collect();
        let reached = active.len();
        active.sort_unstable();
        active.dedup();
        // a free end, or a ring's two ends meeting only each other: no corner
        let why = if spread {
            Some(CornerWhy::Spread)
        } else if meeting.len() < 2 {
            continue;
        } else if active.len() != reached {
            Some(CornerWhy::BothEnds)
        } else {
            None
        };
        match why {
            Some(why) => {
                if refused.as_ref().is_none_or(|(l, _, _)| less(c.at, *l)) {
                    refused = Some((c.at, meeting, why));
                }
            }
            None => found.push(c),
        }
    }
    match refused {
        Some((at, joints, why)) => Err(BeadsError::Corner { at, joints, why }),
        None => Ok(found),
    }
}

/// The joints a bead is built for: one joint, or edge joints that run on along one curve
/// (`members`, in order along it), built as one bead along their `edges` where the pin has
/// one edge (a Boolean cuts a joint line at the operands' seams), with no Boolean join.
struct Unit {
    /// The joint the bead is built from: the first member's, its first leg along the face
    /// every member's runs along.
    joint: BeadJoint,
    /// An edge joint's edges in order along the curve; empty for a joint between faces.
    edges: Vec<EdgeId>,
    /// The joints' indices in the call, in order along the curve.
    members: Vec<usize>,
}

/// The edge of an edge joint, its curve and interval, its uses' faces and senses, and its
/// faces in the order its legs run along (`along` first); `None` for a joint between faces,
/// or an edge that is missing, has no curve, or not two faces (its bead refuses it).
#[allow(clippy::type_complexity)]
fn edge_reading<'b>(
    parts: &[&'b Brep],
    joint: &BeadJoint,
) -> Option<(
    scx_brep::Edge<'b>,
    &'b Curve,
    Extent1d,
    Vec<(FaceId, bool)>,
    [FaceId; 2],
)> {
    let BeadJoint::Edge { part, joint } = joint else {
        return None;
    };
    let edge = parts.get(*part)?.edge(joint.edge)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let pair = crate::bead::pair_uses(edge, joint).ok()?;
    let mut uses: Vec<(FaceId, bool)> = pair
        .iter()
        .map(|u| (u.face().id(), u.sense().sign() > 0.0))
        .collect();
    let order = pair.map(|u| u.face().id());
    uses.sort_unstable();
    Some((edge, curve, *interval, uses, order))
}

/// The units of `joints` ([`Unit`]): edge joint `a` runs on into `b` where both are of one
/// part, on the same curve, `a`'s interval ending where `b`'s starts and its end vertex
/// `b`'s start vertex, with the same faces at the same senses, the same legs along the same
/// face, and no other joint's end within the weld's fit of that vertex (else it is a corner,
/// [`corners`]). Units come in order of their first joint's index.
fn units(parts: &[&Brep], joints: &[BeadJoint]) -> Vec<Unit> {
    let readings: Vec<_> = joints.iter().map(|j| edge_reading(parts, j)).collect();
    let ends: Vec<Point3> = joints
        .iter()
        .filter_map(|j| j.ends(parts, &own_edge(j)))
        .flat_map(|e| e.map(|(p, _)| p))
        .collect();
    let runs_on = |a: usize, b: usize| -> bool {
        let (Some(Some(ra)), Some(Some(rb)), Some(ja), Some(jb)) = (
            readings.get(a),
            readings.get(b),
            joints.get(a),
            joints.get(b),
        ) else {
            return false;
        };
        let (BeadJoint::Edge { part: pa, joint: x }, BeadJoint::Edge { part: pb, joint: y }) =
            (ja, jb)
        else {
            return false;
        };
        let at = ra.0.end().point();
        pa == pb
            && x.legs == y.legs
            && ra.1 == rb.1
            && ra.2.max().to_bits() == rb.2.min().to_bits()
            && ra.0.end().id() == rb.0.start().id()
            && ra.3 == rb.3
            && ra.4 == rb.4
            && ends.iter().filter(|p| p.distance(at) <= MEET).count() == 2
    };
    let count = joints.len();
    let next: Vec<Option<usize>> = (0..count)
        .map(|a| (0..count).find(|&b| b != a && runs_on(a, b)))
        .collect();
    let has_prev: Vec<bool> = (0..count).map(|b| next.contains(&Some(b))).collect();
    let mut taken = vec![false; count];
    let mut units: Vec<Unit> = Vec::new();
    for head in 0..count {
        if has_prev.get(head).copied().unwrap_or(false) || taken.get(head).copied().unwrap_or(true)
        {
            continue;
        }
        let mut members = vec![head];
        let mut at = head;
        while let Some(Some(b)) = next.get(at) {
            if members.contains(b) {
                break;
            }
            members.push(*b);
            at = *b;
        }
        for &m in &members {
            if let Some(t) = taken.get_mut(m) {
                *t = true;
            }
        }
        units.extend(unit(joints, &readings, members));
    }
    // joints left are on a cycle of joints running on (each starts where another ends,
    // which the intervals rule out on one curve): each its own
    for (i, t) in taken.iter().enumerate() {
        if !t {
            units.extend(unit(joints, &readings, vec![i]));
        }
    }
    units.sort_by_key(|u| u.members.iter().copied().min());
    units
}

/// The unit of `members` (in order along their curve), built from the first one's joint;
/// `None` for no members.
#[allow(clippy::type_complexity)]
fn unit(
    joints: &[BeadJoint],
    readings: &[Option<(
        scx_brep::Edge<'_>,
        &Curve,
        Extent1d,
        Vec<(FaceId, bool)>,
        [FaceId; 2],
    )>],
    members: Vec<usize>,
) -> Option<Unit> {
    let first = *members.first()?;
    let mut joint = joints.get(first)?.clone();
    let edges: Vec<EdgeId> = members
        .iter()
        .filter_map(|&m| match joints.get(m) {
            Some(BeadJoint::Edge { joint, .. }) => Some(joint.edge),
            _ => None,
        })
        .collect();
    if members.len() > 1
        && let (BeadJoint::Edge { joint: j, .. }, Some(Some(r))) = (&mut joint, readings.get(first))
    {
        j.along = Some(r.4[0]);
    }
    Some(Unit {
        joint,
        edges,
        members,
    })
}

/// An edge joint's own edge, as its chain alone; none for a joint between faces.
fn own_edge(joint: &BeadJoint) -> Vec<EdgeId> {
    match joint {
        BeadJoint::Edge { joint, .. } => vec![joint.edge],
        BeadJoint::Faces { .. } => Vec::new(),
    }
}

/// `welds` in the units' indices read in the joints': a unit of several joints is one weld
/// of them all.
fn over_welds(welds: Vec<Weld>, units: &[Unit]) -> Vec<Weld> {
    welds
        .into_iter()
        .map(|w| match w {
            Weld::Alone { joint, bead } => match units.get(joint).map(|u| u.members.as_slice()) {
                Some(&[one]) => Weld::Alone { joint: one, bead },
                _ => Weld::Corners {
                    joints: over(&[joint], units),
                    done: bead.done,
                    leaning: Vec::new(),
                },
            },
            Weld::Corners {
                joints,
                done,
                leaning,
            } => Weld::Corners {
                joints: over(&joints, units),
                done,
                leaning,
            },
        })
        .collect()
}

/// `error` in the units' indices read in the joints': a unit's failure is each member's.
fn over_error(error: BeadsError, units: &[Unit]) -> BeadsError {
    match error {
        BeadsError::Joints(failed) => {
            let mut all: Vec<JointFailure> = failed
                .into_iter()
                .flat_map(|f| {
                    let members = units.get(f.joint).map_or(&[][..], |u| u.members.as_slice());
                    members
                        .iter()
                        .map(|&joint| JointFailure {
                            joint,
                            error: f.error.clone(),
                        })
                        .collect::<Vec<_>>()
                })
                .collect();
            all.sort_by_key(|f| f.joint);
            BeadsError::Joints(all)
        }
        BeadsError::Corner { at, joints, why } => BeadsError::Corner {
            at,
            joints: over(&joints, units),
            why,
        },
        BeadsError::CornerBuild { at, joints, cause } => BeadsError::CornerBuild {
            at,
            joints: over(&joints, units),
            cause,
        },
        other => other,
    }
}

/// The joints of `units`' indices, in index order.
fn over(indices: &[usize], units: &[Unit]) -> Vec<usize> {
    let mut joints: Vec<usize> = indices
        .iter()
        .filter_map(|&i| units.get(i))
        .flat_map(|u| u.members.iter().copied())
        .collect();
    joints.sort_unstable();
    joints
}

impl scx_brep::Located for BeadsError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::TwiceListed { edge, .. } => edge.loci(),
            Self::Joints(c0) => c0.loci(),
            Self::Corner { at, .. }
            | Self::NoOutsideCorner { at }
            | Self::BetweenCorners { at }
            | Self::ChosenTwice { at } => at.loci(),
            Self::CornerBuild { at, cause, .. } => [at.loci(), cause.loci()].concat(),
            Self::NoJoints | Self::NoPart { .. } | Self::Exhausted(_) | Self::Stopped => Vec::new(),
        }
    }
}

impl scx_brep::Located for CornerBuild {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Block(c0) | Self::Wrap(c0) => c0.loci(),
            Self::Boolean(c0) => c0.loci(),
            Self::Frame | Self::Profile(..) => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;

    /// What the matching holds after a stop or a spent budget depends on what was paid for, not
    /// on how many choices follow: nothing before the first unit, `k` choices after `k` more.
    #[test]
    fn matching_holds_no_more_than_is_paid_for() {
        let corners: Vec<Found> = (0..4)
            .map(|i| Found {
                at: Point3::new(f64::from(i), 0.0, 0.0),
                ends: Vec::new(),
            })
            .collect();
        let fill = |choices: usize, grant: u64, stop: &Stop| {
            let d = Document::default();
            let settings = Settings::new().with_budget(grant);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&d, &settings, &mut scratch, stop, &NoTrace);
            let outside = OutsideCorners {
                all: OutsideCorner::Wrap,
                at: vec![(Point3::new(0.0, 9.0, 0.0), OutsideCorner::Mitre); choices],
            };
            let mut picks = Picks::default();
            let end = picks.fill(&outside, &corners, &mut cx);
            (
                end,
                picks.of.capacity(),
                picks.near.len(),
                picks.near.capacity(),
            )
        };
        let set = Stop::new();
        set.set();
        for choices in [100, 10_000] {
            let (end, of, _, near) = fill(choices, 1_000_000, &set);
            assert!(matches!(end, Err(BeadsError::Stopped)), "{end:?}");
            assert_eq!((of, near), (0, 0));
            for grant in [0, 3] {
                let (end, of, _, near) = fill(choices, grant, &Stop::new());
                assert!(matches!(end, Err(BeadsError::Exhausted(_))), "{end:?}");
                assert_eq!((of, near), (0, 0), "{grant}");
            }
            let (end, _, len, near) = fill(choices, 4 + 20, &Stop::new());
            assert!(matches!(end, Err(BeadsError::Exhausted(_))), "{end:?}");
            assert_eq!(len, 20);
            assert!(near <= 40, "{near} of {choices}");
        }
        let (end, of, _, near) = fill(0, 0, &Stop::new());
        assert!(end.is_ok(), "{end:?}");
        assert_eq!((of, near), (0, 0));
    }
}
