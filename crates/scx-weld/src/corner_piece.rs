// Written for solidcorex. Apache-2.0.
//! The piece round one outside corner between two beads laid apart (the pin's
//! `corner_between`): [`beads`](crate::beads())' wrap-around as a body of its own, its section
//! growing round the corner from the first bead's end section to the second's, each with its
//! own legs and its own crown. Its two flat ends are the beads' end sections, so it joins them
//! face to face. The beads are not built, and the parts are only read.
//!
//! The corner is where one end of each joint meets the other's within the weld's fit, and the
//! piece turns about the floor's normal there: the corner is planned and built as
//! [`beads`](crate::beads()) plans and builds it (the corner module). With a round wall named,
//! the corner is where one end of each joint lies on that cylinder. Both walls run on into it
//! smoothly, the piece turns about its axis, and the piece's own wall is that cylinder.
//!
//! What a bead is refused for at that end alone is refused here too, with the bead's own
//! error: its legs, a crown that reaches a face, a toe off its face. Whether the piece's toe
//! stays on the floor all round is not looked at, as for the wrap in a weld.

use core::f64::consts::TAU;
use std::borrow::Cow;

use scx_brep::op::{Cx, Done, Outcome, Report, Warning};
use scx_brep::{Brep, Changes, FaceId};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector3d::{Point3, Vec3};

use crate::bead::NoItems;
use crate::beads::{BeadJoint, CornerBuild, MEET, own_edge};
use crate::corner::{
    self, CornerEnd, CornerWhy, OutsideCorner, PieceFault, Rod, Spin, turned_gap, turned_piece,
};
use crate::error::BeadError;
use crate::foot::FIT;
use crate::section::Crown;

/// The piece round an outside corner ([`corner_between`]).
#[derive(Debug, Clone)]
pub struct CornerPiece {
    /// The new body (no changes: every entity is new) and the work done.
    pub done: Done<NoItems>,
    /// The corner: the first joint's end there.
    pub at: Point3,
    /// The angle it turns through, radians.
    pub angle: f64,
    /// Where a wall leans off square to the floor past the weld's fit, the larger lean in
    /// degrees, as [`Leaning`](crate::Leaning) tells it.
    pub lean: Option<f64>,
}

impl Outcome for CornerPiece {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// Why [`corner_between`] made no piece.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CornerError {
    /// A joint, or the face that rounds the corner off, names a part that is not given.
    NoPart {
        /// The part it names.
        part: usize,
    },
    /// The face that rounds the corner off is not in its part.
    NoFace {
        /// The face.
        face: FaceId,
    },
    /// The face that rounds the corner off is not a cylinder.
    RoundNotCylinder {
        /// The face.
        face: FaceId,
    },
    /// The two joints do not have one end each at the corner: this many pairs of their ends
    /// meet (or lie on the round wall).
    Ends {
        /// The pairs of ends that meet.
        pairs: usize,
    },
    /// A bead is refused at the corner, with its own error.
    Bead {
        /// The bead, 0 or 1.
        bead: usize,
        /// Its error.
        error: BeadError,
    },
    /// The corner is not one this makes.
    Corner {
        /// The corner's point.
        at: Point3,
        /// Why it is not built.
        why: CornerWhy,
    },
    /// The piece failed to build.
    Build {
        /// The corner's point.
        at: Point3,
        /// What failed (boxed: a boolean's error is large).
        cause: Box<CornerBuild>,
    },
    /// The caller's budget of work ran out.
    Exhausted {
        /// The budget.
        limit: u64,
    },
    /// The caller stopped the work.
    Stopped,
}

impl CornerError {
    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoPart { .. } => "no_part",
            Self::NoFace { .. } => "no_face",
            Self::RoundNotCylinder { .. } => "round_not_cylinder",
            Self::Ends { .. } => "ends",
            Self::Bead { .. } => "bead",
            Self::Corner { .. } => "corner",
            Self::Build { .. } => "build",
            Self::Exhausted { .. } => "exhausted",
            Self::Stopped => "stopped",
        }
    }
}

impl core::fmt::Display for CornerError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NoPart { part } => write!(f, "part {part} is not given"),
            Self::NoFace { .. } => write!(f, "the round wall is not in its part"),
            Self::RoundNotCylinder { .. } => write!(f, "the round wall is not a cylinder"),
            Self::Ends { pairs } => write!(
                f,
                "the two joints need one end each at the corner; {pairs} pairs of ends meet"
            ),
            Self::Bead { bead, error } => {
                write!(f, "bead {bead} is refused at the corner: {error}")
            }
            Self::Corner { at, why } => write!(
                f,
                "the corner at ({}, {}, {}) is not built ({})",
                at.x,
                at.y,
                at.z,
                why.name()
            ),
            Self::Build { at, cause } => write!(
                f,
                "the corner at ({}, {}, {}) did not build: {cause}",
                at.x, at.y, at.z
            ),
            Self::Exhausted { limit } => write!(f, "the budget of {limit} ran out"),
            Self::Stopped => write!(f, "stopped"),
        }
    }
}

impl core::error::Error for CornerError {}

impl scx_brep::Located for CornerError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoFace { face } | Self::RoundNotCylinder { face } => face.loci(),
            Self::Bead { error, .. } => error.loci(),
            Self::Corner { at, .. } => at.loci(),
            Self::Build { at, cause } => [at.loci(), cause.loci()].concat(),
            Self::NoPart { .. } | Self::Ends { .. } | Self::Exhausted { .. } | Self::Stopped => {
                Vec::new()
            }
        }
    }
}

/// The piece round the outside corner where `beads` meet on `parts`, each a joint with its own
/// legs and its own crown (the module docs). `round` names the face that rounds the corner
/// off, a cylinder, by its part's index and its id; without it the corner is sharp. The
/// piece's wall is that cylinder where the beads' ends lie on it within the resolution; an end
/// further off, up to the weld's fit (0.01 mm), stays where it is, and the wall with it.
///
/// It is always the wrap-around ([`OutsideCorner::Wrap`]), never a mitre. **Not looked at:**
/// whether the piece's toe stays on the floor all round. Only the two beads' own toes are, so
/// at the plate's edge a piece can reach out past it.
///
/// # Errors
///
/// - [`CornerError::NoPart`], [`CornerError::NoFace`], [`CornerError::RoundNotCylinder`],
///   and [`CornerError::Ends`] for joints without one end each at the corner.
/// - [`CornerError::Corner`] where it is no outside corner of two beads on one plane
///   ([`CornerWhy::NotOutside`], [`CornerWhy::NoFloor`], [`CornerWhy::FloorNotPlane`]), a sharp
///   corner's wall leans back or leans out and is not flat ([`CornerWhy::LeansAway`],
///   [`CornerWhy::WallNotPlane`]), or the round wall does not carry both walls on
///   ([`CornerWhy::RoundApart`]).
/// - [`CornerError::Bead`] where a bead is refused at that end: its legs, its crown (two
///   halves are not made at a corner) or a toe off its face.
/// - [`CornerError::Build`] where the piece is not turned or cut.
/// - [`CornerError::Exhausted`] when the settings' budget runs out, [`CornerError::Stopped`]
///   when `cx.stop` is set.
pub fn corner_between(
    parts: &[&Brep],
    beads: [(&BeadJoint, Crown); 2],
    round: Option<(usize, FaceId)>,
    cx: &mut Cx<'_>,
) -> Result<CornerPiece, CornerError> {
    cx.counted(|cx| {
        let made = cx.own_budget(|budget, cx| {
            let piece = piece(parts, beads, round, budget, cx)?;
            Ok((piece, budget.used()))
        });
        match made {
            Ok((piece, work)) => (Ok(piece), work),
            Err(e) => (Err(e), 0),
        }
    })
}

/// [`corner_between`], all its work charged to `budget`.
fn piece(
    parts: &[&Brep],
    beads: [(&BeadJoint, Crown); 2],
    round: Option<(usize, FaceId)>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<CornerPiece, CornerError> {
    let limit = budget.limit();
    if cx.stop.check().is_err() {
        return Err(CornerError::Stopped);
    }
    let named = beads.iter().flat_map(|(j, _)| j.parts());
    if let Some(part) = named.chain(round.map(|r| r.0)).find(|&p| p >= parts.len()) {
        return Err(CornerError::NoPart { part });
    }
    let rod = match round {
        None => None,
        Some((part, face)) => {
            let found = parts.get(part).and_then(|b| b.face(face));
            let found = found.ok_or(CornerError::NoFace { face })?;
            let rod = Rod::of(found.surface()).ok_or(CornerError::RoundNotCylinder { face })?;
            Some(rod)
        }
    };
    let (starts, at) = meeting(parts, beads.map(|b| b.0), rod.as_ref())?;
    let read = |bead: usize,
                (joint, crown): (&BeadJoint, Crown),
                at_start: bool,
                budget: &mut Budget|
     -> Result<CornerEnd, CornerError> {
        let chain = own_edge(joint);
        let end = joint
            .end(parts, &chain, crown, at_start, budget, cx)
            .map_err(|e| of_bead(bead, e, limit))?;
        let legs = joint.distances().ok_or(CornerError::Corner {
            at,
            why: CornerWhy::Legs,
        })?;
        Ok(CornerEnd {
            joint: bead,
            at_start,
            parts: joint.parts(),
            legs,
            straight: joint.straight(parts, &chain, cx.doc.resolution().approx().mm()),
            end,
        })
    };
    let ([first, second], [start_a, start_b]) = (beads, starts);
    let ends = [
        read(0, first, start_a, budget)?,
        read(1, second, start_b, budget)?,
    ];
    let sagitta = beads
        .iter()
        .map(|(_, crown)| match crown {
            Crown::Convex(h) | Crown::Concave(h) => h.mm(),
            Crown::Flat | Crown::Halves(_) => 0.0,
        })
        .fold(0.0, f64::max);
    let refused = |why| CornerError::Corner { at, why };
    let failed = |fault| of_piece(at, fault, limit);
    let holds = |budget: &mut Budget, cx: &Cx<'_>| -> Result<(), CornerError> {
        for (bead, ((joint, crown), at_start)) in beads.into_iter().zip(starts).enumerate() {
            joint
                .end_holds(parts, crown, at_start, budget, cx)
                .map_err(|e| of_bead(bead, e, limit))?;
        }
        Ok(())
    };
    let (body, angle, lean) = if let Some(rod) = rod {
        let turn = about_round(&ends, &rod, sagitta).map_err(refused)?;
        holds(budget, cx)?;
        let [a, b] = &ends;
        let sides = [(a, turn.floors[0]), (b, turn.floors[1])];
        let out = rod.off_axis(a.end.root);
        let body = cx
            .metered(budget, |cx| turned_piece(sides, out, turn.spin, cx))
            .map_err(failed)?;
        (body, turn.spin.angle, None)
    } else {
        let plan = corner::plan(at, &ends, sagitta, OutsideCorner::Wrap).map_err(refused)?;
        let ([w], [], [], []) = (
            &plan.wraps[..],
            &plan.cuts[..],
            &plan.carry[..],
            &plan.smooth[..],
        ) else {
            return Err(refused(CornerWhy::NotOutside));
        };
        holds(budget, cx)?;
        let (Some(from), Some(to)) = (ends.get(w.end), ends.get(w.other)) else {
            return Err(failed(PieceFault::Frame));
        };
        let (body, work) = cx
            .metered(budget, |cx| corner::wrap(from, to, w, cx))
            .map_err(failed)?;
        // the cut's work, which it reports and does not note in the scratch
        let spent = |_| CornerError::Exhausted { limit };
        budget.charge(work).map_err(spent)?;
        (body, w.angle, w.lean)
    };
    Ok(CornerPiece {
        done: Done::new(body, Changes::default(), Report::empty(budget.used())),
        at,
        angle,
        lean,
    })
}

/// A bead's error at the corner: the budget and the stop are the call's own.
fn of_bead(bead: usize, error: BeadError, limit: u64) -> CornerError {
    match error {
        BeadError::Exhausted(_) => CornerError::Exhausted { limit },
        BeadError::Stopped => CornerError::Stopped,
        error => CornerError::Bead { bead, error },
    }
}

/// Why the piece at `at` did not build, as [`of_bead`].
fn of_piece(at: Point3, fault: PieceFault, limit: u64) -> CornerError {
    let kind = match &fault {
        PieceFault::Frame => ErrorKind::Defect,
        PieceFault::Profile(e) => e.kind(),
        PieceFault::Make(e) => e.kind(),
        PieceFault::Boolean(e) => e.kind(),
    };
    match kind {
        ErrorKind::Exhausted => CornerError::Exhausted { limit },
        ErrorKind::Cancelled => CornerError::Stopped,
        _ => CornerError::Build {
            at,
            cause: Box::new(match fault {
                PieceFault::Frame => CornerBuild::Frame,
                PieceFault::Profile(e) => CornerBuild::Profile(e),
                PieceFault::Make(e) => CornerBuild::Wrap(e),
                PieceFault::Boolean(e) => CornerBuild::Boolean(e),
            }),
        },
    }
}

/// The one end of each joint at the corner, whether it is the joint's start, and the corner's
/// point: the ends within the weld's fit of each other, or both on `rod` within it.
fn meeting(
    parts: &[&Brep],
    joints: [&BeadJoint; 2],
    rod: Option<&Rod>,
) -> Result<([bool; 2], Point3), CornerError> {
    let [a, b] = joints.map(|j| j.ends(parts, &own_edge(j)));
    // a joint with no curve is refused by its bead; its ends meet nothing here
    let (Some(a), Some(b)) = (a, b) else {
        return Err(CornerError::Ends { pairs: 0 });
    };
    let on = |r: &Rod, p: Point3| (r.off_axis(p).length() - r.radius).abs() <= MEET;
    let mut found = Vec::new();
    for (start_a, (p, _)) in [true, false].into_iter().zip(&a) {
        for (start_b, (q, _)) in [true, false].into_iter().zip(&b) {
            let meet = match rod {
                None => p.distance(*q) <= MEET,
                Some(r) => on(r, *p) && on(r, *q),
            };
            if meet {
                found.push(([start_a, start_b], *p));
            }
        }
    }
    match found[..] {
        [one] => Ok(one),
        _ => Err(CornerError::Ends { pairs: found.len() }),
    }
}

/// How two beads' ends turn into each other about a round wall.
struct Around {
    /// Each end's support that is the floor.
    floors: [usize; 2],
    spin: Spin,
}

/// The turn from the first end to the second about `rod`: both lie on one plane, the floor,
/// square to its axis, each wall square to the floor and running on into the cylinder from
/// outside, all within the weld's fit over the section (`sagitta` the larger crown's).
fn about_round(ends: &[CornerEnd; 2], rod: &Rod, sagitta: f64) -> Result<Around, CornerWhy> {
    let [ea, eb] = ends;
    let fa = ea.faces();
    let mut common = eb.faces().into_iter().filter(|f| fa.contains(f));
    let (Some(floor), None) = (common.next(), common.next()) else {
        return Err(CornerWhy::NoFloor);
    };
    let side = |e: &CornerEnd| e.faces().iter().position(|&f| f == floor);
    let (Some(ja), Some(jb)) = (side(ea), side(eb)) else {
        return Err(CornerWhy::NoFloor);
    };
    if !(ea.planar(ja) && eb.planar(jb)) {
        return Err(CornerWhy::FloorNotPlane);
    }
    let toward = |e: &CornerEnd, j: usize| e.toward(j).ok_or(CornerWhy::NoFloor);
    let (ua, ub) = (toward(ea, ja)?, toward(eb, jb)?);
    // the floor's normal, the way the corner turns on from the first bead's end
    let axis = ea.end.away.cross(ua).normalized();
    let axis: Vec3 = axis.ok_or(CornerWhy::NoFloor)?.as_vec();
    let mut angle = fmath::atan2(ua.cross(ub).dot(axis), ua.dot(ub));
    if angle < 0.0 {
        angle += TAU;
    }
    // the turn comes to the second bead's end the way that bead goes on, both on one side of
    // the floor
    let rises = toward(ea, 1 - ja)?.dot(axis) * toward(eb, 1 - jb)?.dot(axis);
    let outside = angle > EFF_ZERO_RAD
        && angle < TAU - EFF_ZERO_RAD
        && axis.cross(ub).dot(eb.end.away) > 0.0
        && rises > 0.0;
    if !outside {
        return Err(CornerWhy::NotOutside);
    }
    let lead = ends.iter().flat_map(|e| e.legs).fold(0.0, f64::max) + sagitta;
    let mut runs_on = rod.axis.cross(axis).length() * lead <= FIT;
    for (e, j, u) in [(ea, ja, ua), (eb, jb, ub)] {
        let (off, _, _) = e.stand(j, 1 - j).ok_or(CornerWhy::NoFloor)?;
        let out = rod.off_axis(e.end.root).normalized();
        let out = out.ok_or(CornerWhy::RoundApart)?.as_vec();
        runs_on &= off.abs() <= FIT && (out - u).length() * lead <= FIT;
    }
    if !runs_on {
        return Err(CornerWhy::RoundApart);
    }
    let centre = ea.end.root - rod.off_axis(ea.end.root);
    let turned = ea.profile(ja).turned(centre, axis, angle);
    let plain = turned_gap(&turned, &eb.profile(jb)).is_some_and(|g| g <= FIT);
    Ok(Around {
        floors: [ja, jb],
        spin: Spin {
            centre,
            axis,
            angle,
            rod: Some(rod.radius),
            plain,
        },
    })
}
