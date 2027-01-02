// Written for solidcorex. Apache-2.0.
//! The exact pcurve writer (research 63 §6.5 BR5, §6.11): each use of a face gets the
//! closed-form pcurve [`pcurve_of`] gives its edge's curve on the face's surface, moved by
//! whole periods into the window its loop needs, and each collapsed edge at a pole the
//! pole's segment in uv. Where no closed form exists the writer refuses by name,
//! [`PcurveWriteError::NeedsFit`]: fitting is the fitted writer's (BR9), not this one's.
//!
//! What it writes is exact, so a use's `bound` is `None` (63 §6.2: exact kinds carry
//! no record and no proof), with two exceptions. [`Draft::write_pcurves_projecting`]'s
//! (research 74 §40): a use whose curve stands near the surface but not on it gets its
//! projection's pcurve, and its bound records the certified gap that leaves. And an edge
//! that records its own accuracy (a traced section's distance from the true intersection,
//! `QK3c`): its exact form is the chart's of a curve that far off, so the use records that
//! distance through [`chart_gap`], on the edge's basis, or its own gap where the form is not
//! the curve's image through the surface's chart and stands farther off ([`covering`]). A form that stands off the surface,
//! inside its edge's reach, records its certified distance ([`standing_off`]), and one not proved
//! within it is refused, [`PcurveWriteError::PastReach`]; `None` is only for one exact up to
//! rounding (01 §2.1). What is accepted is within the body's resolution: `pcurve_of`'s
//! lifting check runs at the approximation tolerance, half the zone, at 9 parameters. A line
//! or a conic misses sinusoidally, at most `1 / cos(pi / 8)` of the larger sampled miss between
//! two of them, so its pcurve is within the zone everywhere. A spline may do anything there: it
//! is bounded over the whole edge ([`between_samples`]), and one that no
//! bound decides owes [`Owed::CurveOnSurface`].
//!
//! The rules it keeps (07 §3 rule 5, 63 §6.7, the checks of [`finish`](crate::finish)):
//!
//! - **Periods.** A loop's first use with a curve keeps `pcurve_of`'s base window; each
//!   next one is moved by the whole periods that close the gap to the use before. What a
//!   whole period cannot close (beyond the two ends' budgets, taken to uv by the surface's
//!   speed) is refused, [`PcurveWriteError::PoleNeedsEdge`] where the joint is at a pole
//!   and [`PcurveWriteError::LoopOpen`] elsewhere. A loop that comes back a whole period
//!   away winds round the surface and needs a seam edge, [`PcurveWriteError::Winds`],
//!   unless it passed a pole twice and one pass took a whole turn: that pass is then no
//!   turn (`unturned`, BO24). A loop on a NURBS net that lies on one copy of it is written on
//!   the net's own (`onto_own_copy`).
//! - **Poles.** A collapsed edge whose vertex is a pole of the surface (a sphere's two, a
//!   cone's apex, a horn torus's touch on its axis, a revolution's generator end on its axis)
//!   gets the segment along `u` at the pole's `v` from where the loop
//!   arrives to where it leaves, over `[0, 1]`, in the direction that keeps the face on
//!   the left: toward `-u` when the face lies below the `v` the loop arrives at, `+u` above. Its length
//!   is moved by whole periods into `(0, period]`, a zero gap being a whole turn. A pcurve
//!   never runs along a pole's line itself (no dog-leg) and never passes a pole inside a
//!   use (`pcurve_of` refuses a meridian across one, [`PcurveWriteError::CrossesPole`]).
//!   A ring torus's inner circle is one too where the collapsed edge's vertex holds all of
//!   it within its reach (`inner_circle_reach`, PF3346), as a horn torus's pole would.
//!   A NURBS net that has its period has such poles too, where a side across it is one
//!   point; the segment runs along that side, `v` as well as `u`. A collapsed edge elsewhere
//!   is the point where the loop stands.
//! - **Inner loops.** Each loop after the first is moved by whole periods so its centre is
//!   nearest the first loop's.

use core::fmt;
use std::borrow::Cow;
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, AngleWave2, BoostLine2, Circle, Curve, Curve2, Line2};
use scx_num::budget::Exhausted;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Proofs, Reads, Recorded};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, norm3_upper, round_up};
use scx_num::math::EFF_ZERO;
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{Ended, FitError};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis};
use scx_surface::{
    Aim, Bracket, Closest, CurveKind, Definition, GapError, GapRoute, PcurveAim, PcurveError,
    PcurveFitError, PcurveStart, Pole, Short, Sphere, Standing, Surface, SurfaceKind,
    curve_surface_gap, flat_projection, image_of_feet_gap, is_chart_image, lifts_in_kind,
    pcurve_edge_gap, pcurve_edge_gap_then, pcurve_gap_route, pcurve_gap_under, pcurve_net_proof,
    pcurve_of_projection, pcurve_seen_gap, pcurve_standing, pcurve_standing_from,
    rounding_covers_radius, ruling_past_apex, samples_bound_a_turn, spline_off_plane,
    spline_pcurve, standing_of, standing_rounding,
};

use crate::check::{Corner, clear_corner, dog_legs, jumps};
use crate::document::Document;
use crate::draft::Draft;
use crate::error::Absent;
use crate::id::{EdgeId, FaceId};
use crate::op::{Raise, afresh, of_pcurve_gap};
use crate::record::{EdgeShape, EdgeUse, FaceRecord, LoopRecord, UseGeom};
use crate::use_proof::{OnSurface, UseProof};

/// The share of the zone an exact use's gap is read to, and below which a gap is no gap: a
/// thousandth of it, as a power of two, as the Blend's insert states it (`Insert::gap_between`).
const EXACT_SHARE: f64 = 1.0 / 1024.0;

/// How many times its samples' rounding ([`standing_rounding`]) a proof of a form exact to rounding
/// may leave: the certified searches leave up to four, and the image's own is added to that.
/// A wider one is a gap, and is recorded.
const ROUNDINGS: f64 = 8.0;

/// The least share of the zone a use's gap is searched to where its edge is recorded closer
/// than that: about a millionth, as a power of two. A choice of work, not a tolerance: the
/// bound holds at any width.
const LEAST_SHARE: f64 = 1.0 / 1_048_576.0;

/// The width, as a share of the zone, to which the fitting writer certifies an exact
/// projection's gap off its surface ([`FittedUse`] with no fits): its bound is the curve's
/// gap off the surface to within this share of the zone above (row PF2932 owes closed-form
/// gaps for the exact forms).
pub const PROJECTED_GAP_WIDTH: f64 = 1.0 / 64.0;

/// Why the writer gave no pcurves. Nothing is written when it errs.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PcurveWriteError {
    /// The draft holds no such face or edge.
    Absent(Absent),
    /// The edge's curve is not attached yet.
    Pending {
        /// The edge.
        edge: EdgeId,
    },
    /// The edge's curve lies on the surface but has no exact pcurve there (no closed form
    /// for the pair, or a near configuration the closed form misses, or a curve within
    /// the edge's reach of the surface but not within the approximation tolerance): it
    /// needs a fitted one (BR9).
    NeedsFit {
        /// The edge.
        edge: EdgeId,
    },
    /// The edge's curve leaves the surface: at its parameter `at`, the farthest sample, it is
    /// `miss` (mm) from it, beyond the edge's reach.
    OffSurface {
        /// The edge.
        edge: EdgeId,
        /// The curve's parameter.
        at: f64,
        /// The distance from the surface, in mm.
        miss: f64,
    },
    /// A sphere's meridian passes a pole at `at` inside the edge: split the edge there.
    CrossesPole {
        /// The edge.
        edge: EdgeId,
        /// The curve's parameter at the pole.
        at: f64,
    },
    /// `pcurve_of` refused the edge's arguments (an interval of no length).
    Pcurve {
        /// The edge.
        edge: EdgeId,
        /// Its cause.
        cause: PcurveError,
    },
    /// Use `at` of loop `lp` does not start where the use before it ends, by `gap` in uv,
    /// and no whole period closes it.
    LoopOpen {
        /// The loop.
        lp: usize,
        /// The use.
        at: usize,
        /// The gap left, in uv (the larger coordinate).
        gap: f64,
    },
    /// Use `at` of loop `lp` meets the use before it at a pole across the pole's line: the
    /// loop needs a collapsed edge there (a pole is a vertex with a collapsed edge).
    PoleNeedsEdge {
        /// The loop.
        lp: usize,
        /// The use.
        at: usize,
        /// Where the joint runs along a net's line that is one point within the joint's reach
        /// and has no period along it: that line, from where the use before ends to beside
        /// where this one starts ([`line_reach`] is how far an edge there stands off).
        line: Option<IsoLine>,
    },
    /// Use `at` of loop `lp` meets the use before across a pole, after a collapsed edge
    /// that is there already but whose vertex stands off the pole past its reach (the zone,
    /// the edge's and the vertex's accuracy): the edge is placed as a point, so the loop does
    /// not turn along the pole's line, and another collapsed edge there would end where it
    /// does (row PF2909); or where the vertex's certified gap from the pole is past the
    /// file's allowance, so no collapsed edge is added (row PF2928). The edge or its vertex
    /// needs the accuracy that covers the pole.
    PoleEdgeOffPole {
        /// The loop.
        lp: usize,
        /// The use.
        at: usize,
    },
    /// Loop `lp` comes back a whole period from where it starts: it winds round the
    /// surface and needs a seam edge.
    Winds {
        /// The loop.
        lp: usize,
    },
    /// [`Draft::exact_face_loops`]: the face's first loop, loop `lp`, runs clockwise in uv
    /// seen from the front. The outer loop must be counter-clockwise and only inner loops
    /// clockwise (01 §2.1), so written so the loops would bound holes in the whole domain,
    /// not a face. Wind the loop the other way (reverse its uses and their senses), or flip
    /// the surface's sense.
    Reversed {
        /// The loop.
        lp: usize,
    },
    /// Loop `lp` has no use with a curve, so nothing places it in uv.
    NoCurveUse {
        /// The loop.
        lp: usize,
    },
    /// Use `at` of loop `lp` is a collapsed edge after another one: the writer gives one
    /// pole segment per joint.
    CollapsedRun {
        /// The loop.
        lp: usize,
        /// The use.
        at: usize,
    },
    /// Use `at` of loop `lp` passes a pole whose ends meet at one angle, between two
    /// different curves tangent there, and the face's side does not decide whether it is no
    /// turn or a whole one: no choice of the loop's such passes closes the loop with the
    /// region on its left proved, or two choices with as few whole turns do.
    PoleTurnUndecided {
        /// The loop.
        lp: usize,
        /// The use.
        at: usize,
    },
    /// The fitting writer could not fit the edge's pcurve ([`Draft::fitted_loops`]).
    Fit {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: FitCause,
    },
    /// The gap a projected pcurve leaves from its edge's curve has no finite certified
    /// bound ([`Draft::write_pcurves_projecting`]): the search was stopped, or ended with
    /// nothing proved, or the geometry cannot be enclosed.
    Gap {
        /// The edge.
        edge: EdgeId,
        /// Its cause.
        cause: GapError,
    },
    /// The edge's pcurve, given or an exact form, is not proved within the edge's reach (its
    /// accuracy, or the zone) of its curve: `gap` lies past the reach or still straddles it
    /// where the search ended. No smaller record is written for it.
    PastReach {
        /// The edge.
        edge: EdgeId,
        /// The certified gap.
        gap: Bracket,
    },
    /// The use of collapsed edge `edge`, given a pcurve, would be moved across a seam the
    /// writer inferred from a closed net with no period, and nothing proves where the moved
    /// pcurve's image stands against the edge's vertex: the move is withheld. Unlike
    /// [`Self::Pending`], the edge is finished.
    MovedUnproved {
        /// The edge.
        edge: EdgeId,
    },
}

impl PcurveWriteError {
    /// [`ErrorKind::Unsupported`] for what a fitted or a further writer would give
    /// ([`Self::NeedsFit`], [`Self::NoCurveUse`], [`Self::CollapsedRun`],
    /// [`Self::PastReach`]), and for a pcurve cause of that kind; [`ErrorKind::Refused`] for the rest, which the caller
    /// fixes in the topology (split, add a seam or a pole edge) or the geometry.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NeedsFit { .. }
            | Self::NoCurveUse { .. }
            | Self::CollapsedRun { .. }
            | Self::PoleTurnUndecided { .. }
            | Self::PastReach { .. }
            | Self::MovedUnproved { .. } => ErrorKind::Unsupported,
            Self::Pcurve { cause, .. } => cause.kind(),
            Self::Gap { cause, .. } => cause.kind(),
            Self::Fit { cause, .. } => cause.kind(),
            Self::Absent(_)
            | Self::Pending { .. }
            | Self::OffSurface { .. }
            | Self::CrossesPole { .. }
            | Self::LoopOpen { .. }
            | Self::PoleNeedsEdge { .. }
            | Self::PoleEdgeOffPole { .. }
            | Self::Reversed { .. }
            | Self::Winds { .. } => ErrorKind::Refused,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Absent(a) => a.name(),
            Self::Pending { .. } => "pcurve_edge_pending",
            Self::NeedsFit { .. } => "pcurve_needs_fit",
            Self::OffSurface { .. } => "pcurve_off_surface",
            Self::CrossesPole { .. } => "pcurve_crosses_pole",
            Self::Pcurve { cause, .. } => cause.name(),
            Self::LoopOpen { .. } => "pcurve_loop_open",
            Self::PoleNeedsEdge { .. } => "pcurve_pole_needs_edge",
            Self::PoleEdgeOffPole { .. } => "pcurve_pole_edge_off_pole",
            Self::Winds { .. } => "pcurve_loop_winds",
            Self::Reversed { .. } => "pcurve_loop_reversed",
            Self::NoCurveUse { .. } => "pcurve_no_curve_use",
            Self::CollapsedRun { .. } => "pcurve_collapsed_run",
            Self::PoleTurnUndecided { .. } => "pcurve_pole_turn_undecided",
            Self::Gap { .. } => "pcurve_gap_unbounded",
            Self::PastReach { .. } => "pcurve_past_reach",
            Self::MovedUnproved { .. } => "pcurve_moved_unproved",
            Self::Fit { cause, .. } => cause.name(),
        }
    }
}

impl fmt::Display for PcurveWriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Absent(a) => write!(f, "{a}"),
            Self::Pending { edge } => write!(f, "edge {edge} has no curve yet"),
            Self::NeedsFit { edge } => {
                write!(f, "edge {edge} has no exact pcurve: it needs a fitted one")
            }
            Self::OffSurface { edge, at, miss } => write!(
                f,
                "edge {edge} leaves the surface: {miss} mm from it at {at}"
            ),
            Self::CrossesPole { edge, at } => {
                write!(f, "edge {edge} crosses a pole at {at}: split it there")
            }
            Self::Pcurve { edge, cause } => write!(f, "edge {edge}: {cause}"),
            Self::LoopOpen { lp, at, gap } => write!(
                f,
                "loop {lp}: use {at} starts {gap} in uv from where the use before ends"
            ),
            Self::PoleNeedsEdge { lp, at, .. } => write!(
                f,
                "loop {lp}: use {at} meets the use before across a pole: add a collapsed edge"
            ),
            Self::PoleEdgeOffPole { lp, at } => write!(
                f,
                "loop {lp}: use {at} meets the use before across a pole, but the vertex there is \
                 too far from the pole for a collapsed edge to turn along the pole's line"
            ),
            Self::Winds { lp } => {
                write!(f, "loop {lp} winds round the surface: add a seam edge")
            }
            Self::Reversed { lp } => write!(
                f,
                "loop {lp} is the face's first loop but runs clockwise in uv: wind it the other way"
            ),
            Self::NoCurveUse { lp } => write!(f, "loop {lp} has no use with a curve"),
            Self::CollapsedRun { lp, at } => {
                write!(f, "loop {lp}: use {at} is a second collapsed edge in a row")
            }
            Self::PoleTurnUndecided { lp, at } => write!(
                f,
                "loop {lp}: use {at} passes a pole between two curves tangent there, \
                 and whether it turns is not decided"
            ),
            Self::Gap { edge, cause } => write!(
                f,
                "edge {edge}: how far its projected pcurve stands off it is not found: {cause}"
            ),
            Self::PastReach { edge, gap } => write!(
                f,
                "edge {edge}: its pcurve is {} to {} mm off its curve, not proved within its reach",
                gap.lower(),
                gap.upper()
            ),
            Self::Fit { edge, cause } => write!(f, "edge {edge}: no fitted pcurve: {cause}"),
            Self::MovedUnproved { edge } => write!(
                f,
                "edge {edge}: collapsed, its given pcurve moved across an inferred seam with \
                 no proof of where it stands"
            ),
        }
    }
}

impl core::error::Error for PcurveWriteError {}

impl From<Absent> for PcurveWriteError {
    fn from(a: Absent) -> Self {
        Self::Absent(a)
    }
}

impl Draft {
    /// How far `edge`'s curve stands off `surface` past the edge's reach, by the exact
    /// writer's own test: the miss of its [`PcurveWriteError::OffSurface`] refusal (the
    /// farthest sample of [`pcurve_standing`]'s `NotOnSurface`, past the reach of the edge's
    /// distance from its faces' surfaces). `None` when the writer would not refuse the curve
    /// so: on or near the surface, no exact form, undecided, pending, collapsed or absent. A
    /// heal raises the edge to this before the face is written (PF2474), so the writer writes
    /// it once.
    #[must_use]
    pub fn off_surface_miss(
        &self,
        edge: EdgeId,
        surface: &Surface,
        res: Resolution,
    ) -> Option<f64> {
        let view = self.edge(edge)?;
        let EdgeShape::Curve { curve, interval } = view.shape()? else {
            return None;
        };
        let own = off_surfaces(view.accuracy());
        let re = reach(own, res.zone().mm());
        let cause = pcurve_standing(curve, surface, *interval, res).err()?;
        match refusal_alone(edge, cause, (curve, surface, *interval), (own, re)) {
            PcurveWriteError::OffSurface { miss, .. } => Some(miss),
            _ => None,
        }
    }

    /// The loop records of a face on `surface` whose loops run through `loops`' edges in
    /// their senses (the first loop the outer one), every use given its exact pcurve as
    /// the [module](self) says, every `bound` `None` but a recorded edge's ([`chart_gap`]) and that of
    /// a form off the surface ([`standing_off`]).
    /// For [`Draft::add_face`].
    ///
    /// # Errors
    ///
    /// [`PcurveWriteError`]: an edge the draft does not hold or whose curve is pending, an
    /// edge with no exact pcurve ([`PcurveWriteError::NeedsFit`], Unsupported) or off the
    /// surface, and a loop the rules cannot place in uv.
    pub fn exact_loops(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        doc: &Document,
    ) -> Result<Vec<LoopRecord>, PcurveWriteError> {
        self.exact_loops_under(surface, loops, doc, Proofs::Prove)
    }

    /// [`Draft::exact_loops`] under the caller's `proofs`: a near form's gap
    /// ([`Standing::Near`], which the writer measures) takes the pin's sampled measure where
    /// `proofs` samples and it is well within the reach (bound site `PcurveEdgeGap`,
    /// [`standing_off_under`]), as [`KeptUses::under`] resolves a face's uses; every other
    /// use is written as by [`Draft::exact_loops`]. The pin's trims are raised the same way
    /// whoever sets them, an operation's exact trims too (`trim_raise_distance`, "Certify
    /// geometry" off: `sampled_trim_raise_distance`; row PF4837).
    ///
    /// # Errors
    ///
    /// As [`Draft::exact_loops`].
    pub fn exact_loops_under(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        doc: &Document,
        proofs: Proofs,
    ) -> Result<Vec<LoopRecord>, PcurveWriteError> {
        let res = doc.resolution();
        let out = loops
            .iter()
            .enumerate()
            .map(|(lp, uses)| self.loop_uses(surface, lp, uses, res, &mut Mode::Exact(&[], proofs)))
            .collect::<Result<Vec<_>, _>>()?;
        placed(surface, out)
    }

    /// Ends the uses of `face`'s loops that meet at a vertex recording an accuracy at one uv
    /// ([`common_ends`]), each moved use's bound grown by its move: as the pin's boolean
    /// leaves its result, each pcurve trimmed to the vertex's parameter (PF801). The Boolean
    /// calls it once on each of its result's faces, after every stage has decided on the
    /// loops as written. No other writer moves ends: a sew, an import or a sweep records a
    /// vertex's accuracy for gaps it was given or made, far wider than a boolean's merge, and
    /// its pcurves stay as they are. Only a hair moves: a move whose image goes past `doc`'s
    /// zone is left as written. The face is edited only where a use moves; a use whose
    /// edge the draft does not hold is left as it is.
    ///
    /// # Errors
    ///
    /// [`Absent`] where the draft holds no `face`.
    pub fn end_at_one_uv(&mut self, face: FaceId, doc: &Document) -> Result<(), Absent> {
        let zone = doc.resolution().zone().mm();
        let absent = || Absent {
            entity: face.into(),
        };
        let view = self.face(face).ok_or_else(absent)?;
        let surface = view.surface();
        // (loop, use, its new geometry, how far its image moved)
        let mut moves = Vec::new();
        for (lp, l) in view.record().loops.iter().enumerate() {
            let uses: Vec<(Sense, bool)> = l
                .uses
                .iter()
                .map(|u| {
                    let end = self.edge(u.edge).and_then(|e| match u.sense {
                        Sense::Forward => e.end(),
                        Sense::Reversed => e.start(),
                    });
                    (u.sense, end.is_some_and(|v| v.accuracy().is_some()))
                })
                .collect();
            if !uses.iter().any(|&(_, recorded)| recorded) {
                continue;
            }
            let mut placed: Vec<Option<(UseGeom, [Point2; 2])>> = l
                .uses
                .iter()
                .map(|u| {
                    let ends = match &u.geom {
                        UseGeom::Pcurve { curve, interval } => use_ends(curve, *interval, u.sense),
                        UseGeom::Point(p) => [*p, *p],
                    };
                    Some((u.geom.clone(), ends))
                })
                .collect();
            let moved = common_ends(surface, &uses, &mut placed, zone);
            for (k, (p, by)) in placed.into_iter().zip(moved).enumerate() {
                if let (Some((geom, _)), Some(by)) = (p, by) {
                    moves.push((lp, k, geom, by));
                }
            }
        }
        if moves.is_empty() {
            return Ok(());
        }
        self.edit_face(face, |rec| {
            for (lp, k, geom, by) in moves {
                let Some(u) = rec.loops.get_mut(lp).and_then(|l| l.uses.get_mut(k)) else {
                    continue;
                };
                u.geom = geom;
                u.bound = widened(u.bound.as_deref(), by);
            }
        })
        .ok_or_else(absent)
    }

    /// Puts `surface`, within `by` (mm) of `face`'s own at every parameter of the face, in its
    /// place: a net written again on other knots, or carried on past its ends. The loops and
    /// their pcurves stay, and each use's bound grows by `by`, so what is built on the face
    /// carries the distance (row `PF7262`). `None`, with nothing changed, where the draft holds
    /// no such face or `by` is no bound.
    #[must_use]
    pub fn restate_surface(&mut self, face: FaceId, surface: Surface, by: f64) -> Option<()> {
        if !(by >= 0.0 && by.is_finite()) {
            return None;
        }
        let mut bounds = Vec::new();
        if by > 0.0 {
            for u in self.face(face)?.record().loops.iter().flat_map(|l| &l.uses) {
                bounds.push(Some(widened(u.bound.as_deref(), by)?));
            }
        }
        self.edit_face(face, |rec| {
            rec.surface = surface;
            let uses = rec.loops.iter_mut().flat_map(|l| &mut l.uses);
            for (u, b) in uses.zip(bounds) {
                u.bound = b;
            }
        })
    }

    /// [`Draft::restate_surface`] for a face whose pcurves need not be exact: what the face's edges
    /// state of their distance from its surface grows by `by` too. A record of nothing says "within
    /// the resolution", which leaves no room to grow, and to call it `by` would be less than the
    /// truth. So every use must state its bound, and an edge that states no accuracy stays so only
    /// where each of its uses here is still within `zone`, the body's resolution (row `PF9058`).
    ///
    /// `None`, with nothing changed, where that does not hold, and as [`Draft::restate_surface`].
    #[must_use]
    pub fn recut_surface(
        &mut self,
        face: FaceId,
        surface: Surface,
        by: f64,
        zone: Length,
    ) -> Option<()> {
        let mut edges: BTreeMap<EdgeId, Option<Arc<Recorded>>> = BTreeMap::new();
        if by > 0.0 {
            for u in self.face(face)?.record().loops.iter().flat_map(|l| &l.uses) {
                let stated = |r: Option<&Recorded>| r.and_then(Recorded::stated).is_some();
                let bound = u.bound.as_deref().filter(|r| stated(Some(*r)))?;
                let grown = widened(Some(bound), by)?;
                let edge = self.edge(u.edge)?.accuracy();
                if stated(edge) {
                    edges.insert(u.edge, Some(widened(edge, by)?));
                } else if grown.acc.length() > zone {
                    return None;
                }
            }
        }
        self.restate_surface(face, surface, by)?;
        for (id, accuracy) in edges {
            if let Some(g) = self.edge_mut(id) {
                g.accuracy = accuracy;
            }
        }
        Some(())
    }

    /// [`Draft::exact_loops`], resolving only the uses `kept` does not hold already and
    /// keeping those it resolves: the same records. A caller rewriting one face after each
    /// change to a few of its edges calls [`KeptUses::take`] on each edge it changed (its
    /// curve, its interval or its ends) and resolves those again, where `exact_loops`
    /// resolves every use of the face each time (PF34: a helix wall's joins, each written
    /// over the whole face, made the union quadratic in the turns). `kept` serves one face
    /// and one document.
    ///
    /// # Errors
    ///
    /// As [`Draft::exact_loops`].
    pub fn exact_loops_kept(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        doc: &Document,
        kept: &mut KeptUses,
    ) -> Result<Vec<LoopRecord>, PcurveWriteError> {
        let Ok(written) = self.exact_loops_paid(surface, loops, *doc, kept, &mut |_| {
            Ok::<_, core::convert::Infallible>(())
        });
        written
    }

    /// [`Draft::exact_loops_kept`], `pay` asked for each use before it is resolved, and for each loop's
    /// uses before they are placed.
    fn exact_loops_paid<E>(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        doc: Document,
        kept: &mut KeptUses,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Result<Vec<LoopRecord>, PcurveWriteError>, E> {
        let res = doc.resolution();
        let mut out = Vec::with_capacity(loops.len());
        for (lp, uses) in loops.iter().enumerate() {
            let mut items = Vec::with_capacity(uses.len());
            for &(edge, sense) in uses {
                pay(1)?;
                let key = (edge, sense == Sense::Forward);
                if let Some(i) = kept.items.get(&key) {
                    items.push(i.clone());
                    continue;
                }
                let mut mode = Mode::Exact(&[], kept.proofs);
                match self.item(surface, (edge, sense), uses, res, &mut mode) {
                    Ok(i) => {
                        kept.items.insert(key, i.clone());
                        items.push(i);
                    }
                    Err(e) => return Ok(Err(e)),
                }
            }
            pay(uses.len())?;
            match place_items(self, surface, lp, &items, res) {
                Ok(placed) => out.push(placed),
                Err(e) => return Ok(Err(e)),
            }
        }
        Ok(placed(surface, out))
    }

    /// [`Draft::exact_loops`] for a face whose first loop is its outer loop: the same
    /// records, except that a first loop running clockwise in uv (seen from the front) is
    /// refused, [`PcurveWriteError::Reversed`], where `exact_loops` writes it as given.
    ///
    /// `exact_loops` is orientation-agnostic on purpose: an importer writes a face's loops
    /// as its file gives them, asks [`FaceRecord::is_bounded_region`], and turns the face
    /// when the loops prove it inside out, and a caller that sorts loops into faces writes
    /// each alone. A builder that knows its loops (a polygon it wound itself) gets from this
    /// the refusal a wrongly wound one would otherwise only meet later, as a face of holes
    /// in the whole domain that cuts nothing (BO16's note). The refusal is the face
    /// boundary's certified sign; a loop whose sign does not show (a sliver) is passed
    /// on to the body's check.
    ///
    /// # Errors
    ///
    /// As [`Draft::exact_loops`]; [`PcurveWriteError::Reversed`] for the first loop.
    pub fn exact_face_loops(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        doc: &Document,
    ) -> Result<Vec<LoopRecord>, PcurveWriteError> {
        let records = self.exact_loops(surface, loops, doc)?;
        refuse_reversed(surface, records)
    }

    /// One loop of a face on `surface` through `uses`' edges in their senses, written
    /// alone: as [`Draft::exact_loops`] writes it as a face's only loop, with the centre
    /// [`placed`] needs to set it among the face's other loops. So `exact_loops` of some
    /// loops is `placed` of each one's `exact_loop`, and a caller that needs each loop
    /// alone first (to sort loops into faces) writes each once.
    ///
    /// # Errors
    ///
    /// As [`Draft::exact_loops`] for one loop.
    pub fn exact_loop(
        &self,
        surface: &Surface,
        uses: &[(EdgeId, Sense)],
        doc: &Document,
    ) -> Result<ExactLoop, PcurveWriteError> {
        self.loop_uses(
            surface,
            0,
            uses,
            doc.resolution(),
            &mut Mode::Exact(&[], Proofs::Prove),
        )
    }

    /// The uses of `face` resolved for [`Draft::exact_loops_kept`] on its own surface: each
    /// exact, as [`Draft::exact_loops`] writes them, where the exact writer has every one;
    /// else (a joined top, with edges up to a zone off its plane, or a fitted pcurve's
    /// edge) the pcurves and recorded
    /// bounds the face holds, as they are. One or the other for the whole face, so its uses
    /// are placed in uv together. A rewrite of the face after a change to some of its edges
    /// then needs no exact pcurve for the others. A caller giving the face another surface
    /// starts from [`KeptUses::new`]. `None` for a face the draft does not hold.
    #[must_use]
    pub fn kept_uses(&self, face: FaceId, doc: &Document) -> Option<KeptUses> {
        self.kept_uses_under(face, doc, Proofs::Prove)
    }

    /// [`Draft::kept_uses`] under the caller's `proofs`, as are the uses resolved into it later:
    /// a near form's gap is measured as [`KeptUses::under`] says.
    #[must_use]
    pub fn kept_uses_under(
        &self,
        face: FaceId,
        doc: &Document,
        proofs: Proofs,
    ) -> Option<KeptUses> {
        let res = doc.resolution();
        let view = self.face(face)?;
        let surface = view.surface();
        // A pole's segment is made from its neighbours, which may move.
        let uses: Vec<_> = view
            .record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .filter_map(|u| {
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    return None;
                };
                let edge = self.edge(u.edge)?;
                matches!(edge.shape(), Some(EdgeShape::Curve { .. }))
                    .then_some((u, edge, curve, *interval))
            })
            .collect();
        let mut kept = KeptUses::under(proofs);
        let mut held = false;
        for (u, _, _, _) in &uses {
            let Ok(item) = self.item(
                surface,
                (u.edge, u.sense),
                &[],
                res,
                &mut Mode::Exact(&[], proofs),
            ) else {
                held = true;
                break;
            };
            kept.items.insert((u.edge, u.sense == Sense::Forward), item);
        }
        if held {
            kept = KeptUses::under(proofs);
            kept.held = true;
            for (u, edge, curve, interval) in uses {
                let kind = Kind::Curve {
                    pc: curve.clone(),
                    interval,
                    projected: false,
                    bound: u.bound.clone(),
                    proof: None,
                };
                let item = Item::new(&edge, u.sense, kind, res.zone().mm());
                kept.items.insert((u.edge, u.sense == Sense::Forward), item);
            }
        }
        Some(kept)
    }

    /// Keeps in `kept` the uses of edge `keep`, just given the curve of it and `gone` joined at
    /// their vertex (one curve run on, `keep` stored the way both ran), as its two pieces'
    /// pcurves run on over `keep`'s interval: where `kept` holds the face's pcurves as the face
    /// holds them ([`Draft::kept_uses`]: the exact writer has none for some, e.g. an ellipse on a
    /// NURBS net that an affine map made of a sphere, its seam's pcurves the map's angle lines),
    /// the two pieces are pieces of a seam of the face (each used both ways on it), or of an end
    /// of its surface (each used once, along one end of the surface's domain: the seam between
    /// two walls of one drafted outline, row PF8167), and in each sense there the pieces,
    /// `pieces` (`keep`'s, as [`KeptUses::take`] took them) and `gone`'s, are one iso line of
    /// the surface whose intervals run on, as [`Draft::join_edges_at`] joins a face's two uses.
    /// Other held pieces (a joined top's, a coil's crest) are left to the writer, which leaves
    /// those vertices as the pin does. The joined use's bound is the larger of the two where
    /// both images and edges go on as they were, else how far the joined image is from the edge
    /// (row PF8402), and the uses are left where nothing bounds that: on an end
    /// of the surface each piece's bound must already be about the joined pcurve and the joined
    /// curve, so there the pieces are one pcurve to the bit, their intervals meet and end where
    /// `keep`'s does to the bit, and `one_curve` says both edges were one parametrized curve, the
    /// joined edge's record true of both. Lines a rounding apart are not one: a net may be that
    /// steep beside its end. Nor may a piece that states no length take a finer one from the
    /// other ([`Recorded::larger_covers`]). The pin drops the
    /// joined edge's curve onto the face again (`delete_topological_vertex_joining`,
    /// `get_or_create_uv_trim_curve`); the pieces' pcurves run on are the pcurve of the joined
    /// curve, so nothing is fitted. `kept` is unchanged where the face's uses are exact
    /// (the writer resolves the joined use from its curve), `keep` is not live, the pieces are
    /// not a seam's or an end's, or a sense's pieces are not one iso line running on.
    pub fn kept_run_on(
        &self,
        surface: &Surface,
        kept: &mut KeptUses,
        pieces: &KeptUses,
        keep: EdgeId,
        gone: EdgeId,
        one_curve: bool,
        (doc, proofs): (&Document, Proofs),
    ) {
        let Some(edge) = self.edge(keep) else {
            return;
        };
        let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
            return;
        };
        if !kept.held {
            return;
        }
        let zone = doc.resolution().zone().mm();
        let geom = |i: &Item| match &i.kind {
            Kind::Curve {
                pc,
                interval,
                projected: false,
                bound,
                ..
            } => Some((
                UseGeom::Pcurve {
                    curve: pc.clone(),
                    interval: *interval,
                },
                bound.clone(),
            )),
            _ => None,
        };
        let mut joined = Vec::with_capacity(2);
        let (mut one_way, mut on_end) = (false, false);
        for forward in [true, false] {
            let (a, b) = (
                pieces.items.get(&(keep, forward)),
                kept.items.get(&(gone, forward)),
            );
            // Both senses: the edge is a seam of the face. One: a side of it.
            let (a, b) = match (a, b) {
                (Some(a), Some(b)) => (a, b),
                (None, None) => {
                    one_way = true;
                    continue;
                }
                _ => return,
            };
            let (Some((ga, ba)), Some((gb, bb))) = (geom(a), geom(b)) else {
                return;
            };
            // The piece whose interval starts first along the curve, then the other.
            let starts = |g: &UseGeom| match g {
                UseGeom::Pcurve { interval, .. } => interval.min(),
                UseGeom::Point(_) => f64::NAN,
            };
            let (first, then) = if starts(&ga) <= starts(&gb) {
                (&ga, &gb)
            } else {
                (&gb, &ga)
            };
            let Some(UseGeom::Pcurve {
                curve: pc,
                interval: over,
            }) = crate::draft::joined_geom(first, then, *interval)
            else {
                return;
            };
            // An iso line of the surface: the seam's own line in uv.
            if iso_at(&pc, 0).is_none() && iso_at(&pc, 1).is_none() {
                return;
            }
            // Each piece's image and edge go on as they were, in one parameter.
            let same = one_curve && is_one_run(first, then, *interval);
            on_end = same
                && is_at_end(surface, &pc)
                && Recorded::larger_covers(ba.as_deref(), bb.as_deref(), doc.resolution().zone());
            let Ok(bound) = crate::draft::joined_bound(
                [ba.as_ref(), bb.as_ref()],
                same,
                (surface, &pc, curve, &over),
                doc.resolution().zone(),
                proofs,
            ) else {
                return;
            };
            let kind = Kind::Curve {
                pc,
                interval: over,
                projected: false,
                bound,
                proof: None,
            };
            let sense = if forward {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            joined.push(((keep, forward), Item::new(&edge, sense, kind, zone)));
        }
        if one_way && !on_end {
            return;
        }
        kept.items.extend(joined);
    }

    /// Writes every use of `face` with its exact pcurve from its edge, as
    /// [`Draft::exact_loops`] gives for the face's own surface, edges and senses; the
    /// uses' edges and senses, and so the fins, stay as they are. All or nothing.
    ///
    /// # Errors
    ///
    /// [`PcurveWriteError::Absent`] for a face the draft does not hold; otherwise as
    /// [`Draft::exact_loops`]. The face is unchanged on error.
    pub fn write_pcurves(&mut self, face: FaceId, doc: &Document) -> Result<(), PcurveWriteError> {
        self.write_pcurves_under(face, doc, Proofs::Prove)
    }

    /// [`Draft::write_pcurves`] under the caller's `proofs`, as [`Draft::exact_loops_under`]
    /// takes them.
    ///
    /// # Errors
    ///
    /// As [`Draft::write_pcurves`]. The face is unchanged on error.
    pub fn write_pcurves_under(
        &mut self,
        face: FaceId,
        doc: &Document,
        proofs: Proofs,
    ) -> Result<(), PcurveWriteError> {
        let (surface, loops) = self.face_uses(face)?;
        let written = self.exact_loops_under(&surface, &loops, doc, proofs)?;
        self.set_uses(face, written)
    }

    /// [`Draft::write_pcurves`] through `kept` ([`Draft::exact_loops_kept`]): the same
    /// records, resolving only the uses `kept` does not hold for `face` already, and keeping
    /// those it resolves.
    ///
    /// # Errors
    ///
    /// As [`Draft::write_pcurves`]. The face is unchanged on error.
    pub fn write_pcurves_kept(
        &mut self,
        face: FaceId,
        doc: &Document,
        kept: &mut KeptUses,
    ) -> Result<(), PcurveWriteError> {
        let (surface, loops) = self.face_uses(face)?;
        let written = self.exact_loops_kept(&surface, &loops, doc, kept)?;
        self.set_uses(face, written)
    }

    /// [`Draft::write_pcurves`], the same records, `pay` asked before each use is read. A use's own
    /// search for its gap has a limit of its own ([`gap_work`]).
    ///
    /// # Errors
    ///
    /// What `pay` answers; within, as [`Draft::write_pcurves`]. The face is unchanged on either.
    pub(crate) fn write_pcurves_paid<E>(
        &mut self,
        face: FaceId,
        doc: Document,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Result<(), PcurveWriteError>, E> {
        let (surface, loops) = match self.face_uses(face) {
            Ok(read) => read,
            Err(e) => return Ok(Err(e)),
        };
        let mut kept = KeptUses::under(Proofs::Prove);
        Ok(
            match self.exact_loops_paid(&surface, &loops, doc, &mut kept, pay)? {
                Ok(written) => self.set_uses(face, written),
                Err(e) => Err(e),
            },
        )
    }

    /// `face`'s surface and its loops' edges and senses, for a writer.
    fn face_uses(&self, face: FaceId) -> Result<FaceUses, PcurveWriteError> {
        let view = self.face(face).ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        let loops = view
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        Ok((view.surface().clone(), loops))
    }

    /// Each use of `face` given its geometry and bound from `written`, its loops' records
    /// for the same edges and senses.
    fn set_uses(&mut self, face: FaceId, written: Vec<LoopRecord>) -> Result<(), PcurveWriteError> {
        // Through `edit_face`, so a loop written as it was keeps its boxes; the fins have
        // nothing to follow, the edges and senses being the same.
        self.edit_face(face, |rec| {
            for (l, w) in rec.loops.iter_mut().zip(written) {
                for (u, w) in l.uses.iter_mut().zip(w.uses) {
                    u.geom = w.geom;
                    u.bound = afresh(u.bound.as_deref(), w.bound, of_pcurve_gap);
                }
            }
        })
        .ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        Ok(())
    }

    /// Writes every use of `face` as [`Draft::write_pcurves`] does, except a use whose
    /// edge's curve has no exact pcurve on the face's surface but stands within `within`
    /// of it: that one gets the pcurve of the curve's closest-point projection onto the
    /// surface ([`pcurve_of_projection`]), and its bound records the certified gap the
    /// pcurve's image leaves from the curve, `|S(p(t)) - C(t)|` (the claim
    /// [`Claim::PcurveOnSurface`], by interval search, to a width of `1/64` of the zone).
    /// The face's geometry is not moved. Each such use is returned with its gap, in loop
    /// order; every other use is exact, its bound `None` (a recorded edge's as the
    /// [module](self) says), except one written again to the
    /// same bits, of an edge whose curve is the same bits, which keeps its certified bound
    /// and is not searched or returned again. A caller that proved the curve
    /// within `within` of the face (a stitch's coincidence) names that distance; whether a
    /// gap past the edge's reach is a raise is the caller's to say. All or nothing.
    ///
    /// A face whose loops span more than a period (a surface's axis put slightly off the
    /// seam's line, or a refit sphere's or torus's meridians off their circles) has its
    /// seam written as one iso line pair where the uses joining it stand: a seam whose
    /// pcurves are not iso lines first gets its near form (a meridian or parallel within
    /// the seam's reach, [`scx_surface::near_form`]), and the uses joining it are turned
    /// along the period to meet it. The pair and the turned uses are the curves' pcurves
    /// only to within a gap, so each is certified and returned as a projected use is, but for
    /// a pole's edge: it has no curve, and is not returned. Its whole turned use is proved
    /// within its own, the edge's and the vertex's accuracy of the vertex, as the Full check
    /// asks, or the write is refused ([`PcurveWriteError::Pending`]). No other face is changed.
    ///
    /// The search runs on `budget`: one that runs out, or meets the precision floor, still
    /// leaves a certified bracket, and its upper end is what is recorded.
    ///
    /// # Errors
    ///
    /// As [`Draft::write_pcurves`], and [`PcurveWriteError::Gap`] where a projected use's
    /// gap has no finite certified bound (`stop` set, nothing proved, or a geometry the
    /// search cannot enclose). The face is unchanged on error.
    pub fn write_pcurves_projecting(
        &mut self,
        face: FaceId,
        doc: &Document,
        within: Length,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Projected>, PcurveWriteError> {
        let view = self.face(face).ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        let surface = view.surface().clone();
        let loops: Vec<Vec<(EdgeId, Sense)>> = view
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        // A use written again to the same bits, of an edge whose curve is the same bits,
        // keeps its certified bound: the gap is of the same curves. Only the gap this
        // writer searched (`PcurveOnSurface` by interval) is kept: an exact form's chart
        // bound (`QK3c`, the edge's own record carried over) is not that gap, and a
        // measured one would stand in for the certified search (`QK3d`).
        let before: Vec<Vec<Option<Bounded>>> = view
            .record()
            .loops
            .iter()
            .map(|l| {
                l.uses
                    .iter()
                    .map(|u| {
                        let b = u.bound.clone()?;
                        let Basis::Certified(Cert {
                            claim: Claim::PcurveOnSurface,
                            method: Method::Interval,
                            ..
                        }) = b.basis
                        else {
                            return None;
                        };
                        let Some(EdgeShape::Curve { curve, .. }) =
                            self.edge(u.edge).and_then(super::view::Edge::shape)
                        else {
                            return None;
                        };
                        Some((u.edge, curve.clone(), u.geom.clone(), b))
                    })
                    .collect()
            })
            .collect();
        let res = doc.resolution();
        let mut flags = Vec::with_capacity(loops.len());
        let mut alone = Vec::with_capacity(loops.len());
        for (lp, uses) in loops.iter().enumerate() {
            let mut l = self.loop_uses(&surface, lp, uses, res, &mut Mode::Project(within.mm()))?;
            flags.push(core::mem::take(&mut l.projected));
            alone.push(l);
        }
        let mut written = placed(&surface, alone)?;
        // A circle off the face by up to the reach: its closed form, for a wrapping seam.
        let near = |e: EdgeId, over: Extent1d| {
            let Some(EdgeShape::Curve { curve, .. }) =
                self.edge(e).and_then(super::view::Edge::shape)
            else {
                return None;
            };
            scx_surface::near_form(curve, &surface, over, within)
        };
        for (lp, i) in seam_pair(&surface, &mut written, &near) {
            // A pole's edge has no curve to stand off from: its use, turned along the pole's line, is
            // held against its vertex. One that is not proved there lacks a curve, and is refused
            // below.
            if let Some(u) = written.get(lp).and_then(|l| l.uses.get(i))
                && self.held_at_its_vertex(&surface, u, res.zone().mm(), budget, stop)?
            {
                continue;
            }
            if let Some(f) = flags.get_mut(lp).and_then(|f| f.get_mut(i)) {
                *f = true;
            }
        }
        let width = res.zone().mm() / 64.0;
        let mut out = Vec::new();
        let mut bounds: Vec<Vec<Option<Arc<Recorded>>>> = Vec::with_capacity(written.len());
        for ((l, flags), was) in written.iter().zip(&flags).zip(&before) {
            let mut lb = Vec::with_capacity(l.uses.len());
            for (i, (u, &projected)) in l.uses.iter().zip(flags).enumerate() {
                let (
                    true,
                    UseGeom::Pcurve {
                        curve: pc,
                        interval,
                    },
                ) = (projected, &u.geom)
                else {
                    lb.push(u.bound.clone());
                    continue;
                };
                let edge = u.edge;
                let Some(EdgeShape::Curve { curve, .. }) =
                    self.edge(edge).and_then(super::view::Edge::shape)
                else {
                    return Err(PcurveWriteError::Pending { edge });
                };
                if let Some(Some((e, c, g, b))) = was.get(i)
                    && *e == edge
                    && c == curve
                    && *g == u.geom
                {
                    lb.push(Some(Arc::clone(b)));
                    continue;
                }
                let gap = certified_gap(&surface, pc, curve, interval, width, budget, stop)
                    .map_err(|cause| PcurveWriteError::Gap { edge, cause })?;
                let held = self.edge(edge).and_then(super::view::Edge::accuracy);
                let held = held.and_then(proved_record);
                let bound = Length::from_mm(gap.upper());
                let rec = Recorded::certified(Claim::PcurveOnSurface, Method::Interval, bound)
                    .ok_or(PcurveWriteError::Gap {
                        edge,
                        cause: GapError::NotFinite,
                    })?;
                let closer = match held {
                    Some(held) => {
                        let (image, zone) = ((&surface, pc, curve, *interval), res.zone().mm());
                        closer_at_its_edge(image, bound, held, zone, budget, stop)
                            .map_err(|cause| PcurveWriteError::Fit { edge, cause })?
                    }
                    None => None,
                };
                let rec = closer.unwrap_or(rec);
                lb.push(Some(Arc::new(rec)));
                out.push(Projected { edge, gap });
            }
            bounds.push(lb);
        }
        self.edit_face(face, |rec| {
            for ((l, w), b) in rec.loops.iter_mut().zip(written).zip(bounds) {
                for ((u, w), b) in l.uses.iter_mut().zip(w.uses).zip(b) {
                    u.geom = w.geom;
                    u.bound = afresh(u.bound.as_deref(), b, of_pcurve_gap);
                }
            }
        })
        .ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        Ok(out)
    }

    /// Whether the use `u` is of a collapsed edge that starts and ends at one vertex, and the image
    /// of its whole pcurve on `surface` is proved within the sum of the use's, the edge's and the
    /// vertex's accuracy of that vertex, each at least `zone`: what the Full check holds it to.
    ///
    /// # Errors
    ///
    /// [`PcurveWriteError::Gap`] where `budget` ends or `stop` is set before that is decided.
    fn held_at_its_vertex(
        &self,
        surface: &Surface,
        u: &EdgeUse,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, PcurveWriteError> {
        let (Some(edge), UseGeom::Pcurve { curve, interval }) = (self.edge(u.edge), &u.geom) else {
            return Ok(false);
        };
        let (Some(EdgeShape::Collapsed), Some((a, b))) =
            (edge.shape(), edge.start().zip(edge.end()))
        else {
            return Ok(false);
        };
        if a.id() != b.id() {
            return Ok(false);
        }
        let allowed = reach(u.bound.as_deref(), zone)
            + reach(edge.accuracy(), zone)
            + reach(a.accuracy(), zone);
        image_within(
            surface,
            (curve, *interval),
            (a.point(), allowed),
            budget,
            stop,
        )
        .map_err(|cause| PcurveWriteError::Gap {
            edge: u.edge,
            cause,
        })
    }

    /// Loop `lp`'s uses, and the centre of their starts in uv. A use with no exact pcurve
    /// is refused under [`Mode::Exact`]; under [`Mode::Project`] one whose curve stands
    /// within that distance (mm) of the surface is given its projection's, and marked;
    /// under [`Mode::Fit`] it is fitted, and its bound recorded on the use.
    fn loop_uses(
        &self,
        surface: &Surface,
        lp: usize,
        uses: &[(EdgeId, Sense)],
        res: Resolution,
        mode: &mut Mode<'_>,
    ) -> Result<ExactLoop, PcurveWriteError> {
        // Once round the loop from the first use whose place on the surface is known, each
        // other use going on from where the one before it ends.
        let n = uses.len();
        let first = match &*mode {
            Mode::Fit(f) => uses.iter().position(|u| f.known(*u).is_some()),
            _ => None,
        };
        let mut items = Vec::with_capacity(n);
        let mut end: Option<Point2> = None;
        for &(edge, sense) in uses.iter().cycle().skip(first.unwrap_or(0)).take(n) {
            if let Mode::Fit(f) = mode {
                f.from = f.known((edge, sense)).or_else(|| {
                    let view = self.edge(edge)?;
                    let EdgeShape::Curve { interval, .. } = view.shape()? else {
                        return None;
                    };
                    let at = match sense {
                        Sense::Forward => interval.min(),
                        Sense::Reversed => interval.max(),
                    };
                    end.map(|uv| PcurveStart { at, uv })
                });
            }
            let item = self.item(surface, (edge, sense), uses, res, mode)?;
            // A collapsed edge leaves its pole at any place along it, which says nothing.
            end = match &item.kind {
                Kind::Curve { pc, interval, .. } if first.is_some() => {
                    let [_, end] = use_ends(pc, *interval, sense);
                    Some(end)
                }
                _ => None,
            };
            items.push(item);
        }
        items.rotate_right(first.unwrap_or(0));
        place_items(self, surface, lp, &items, res)
    }

    /// Where the uses of the loop `uses` that meet `edge` end, at the start of `edge`'s
    /// interval and at its end: the points of their own curves there, one per use of `edge`.
    /// A collapsed neighbour has none.
    fn neighbours_ends(&self, uses: &[(EdgeId, Sense)], edge: EdgeId) -> [Vec<Point3>; 2] {
        let mut out = [Vec::new(), Vec::new()];
        let n = uses.len();
        for (i, &(_, sense)) in uses.iter().enumerate().filter(|(_, u)| u.0 == edge) {
            // The use before is met where it finishes, the use after where it begins.
            let around = [((i + n - 1) % n, true), ((i + 1) % n, false)];
            let around = match sense {
                Sense::Forward => around,
                Sense::Reversed => [around[1], around[0]],
            };
            for (slot, (k, finish)) in out.iter_mut().zip(around) {
                let Some(&(next, sense)) = uses.get(k) else {
                    continue;
                };
                let view = self.edge(next);
                let Some(EdgeShape::Curve { curve, interval }) =
                    view.as_ref().and_then(|v| v.shape())
                else {
                    continue;
                };
                let last = finish == (sense == Sense::Forward);
                slot.push(curve.point(if last { interval.max() } else { interval.min() }));
            }
        }
        out
    }

    /// The use `(edge, sense)`, resolved: its raw pcurve or its pole, and its ends' budgets.
    /// `uses` is the loop it stands in, which only [`Mode::Fit`] reads.
    fn item(
        &self,
        surface: &Surface,
        (edge, sense): (EdgeId, Sense),
        uses: &[(EdgeId, Sense)],
        res: Resolution,
        mode: &mut Mode<'_>,
    ) -> Result<Item, PcurveWriteError> {
        let zone = res.zone().mm();
        let view = self.edge(edge).ok_or_else(|| Absent {
            entity: edge.into(),
        })?;
        let shape = view.shape().ok_or(PcurveWriteError::Pending { edge })?;
        let own = off_surfaces(view.accuracy());
        // An edge the caller proved near the face reaches as far as that (a stitch's join).
        let stands = match &*mode {
            Mode::Fit(f) => f.stands.filter(|(e, _)| *e == edge).map(|(_, by)| by.mm()),
            _ => None,
        };
        let re = stands.unwrap_or(0.0).max(reach(own, zone));
        let start = match sense {
            Sense::Forward => view.start(),
            Sense::Reversed => view.end(),
        }
        .map(|v| (v.point(), reach(v.accuracy(), zone)));
        let proofs = match &*mode {
            Mode::Fit(f) => f.proofs,
            Mode::Exact(_, proofs) => *proofs,
            Mode::Project(_) => Proofs::Prove,
        };
        let given = match &*mode {
            Mode::Fit(f) => f
                .given
                .get(&(edge, sense == Sense::Forward))
                .map(|&g| g.clone()),
            _ => None,
        };
        // What a given use owes beside its pcurve's own gap it owes in any form (rows PF8087,
        // PF8524).
        let had = given.as_ref().and_then(|g| g.bound.clone());
        // The face's own tolerance, the pin's tau_f of Edge test 13: a given trim is held to
        // the edge's reach plus it ([`given_bound`]); the zone where the caller states none.
        let face = match &*mode {
            Mode::Fit(f) => f.face.map_or(zone, |t| t.mm().max(zone)),
            _ => zone,
        };
        let kind = match shape {
            EdgeShape::Curve { curve, interval } => {
                let interval = *interval;
                // The pin's glue keeps a NURBS curve's recorded trim curve on a NURBS face
                // (`glue_edges_general`), and its offset of a face the source's uv curve on the
                // offset surface (`offset_surface_rail`); it drops the curve onto the surface
                // (`pcurve_of`'s iso line) only where it builds one anew. A drop finds one of a
                // closed surface's two ends for both uses of its seam, and an offset records no
                // closure to move the second by (row PF7493); a blend's exact net records it, and
                // its edges are dropped. On an offset a record is kept only where it is
                // certified, else the gap is searched (row PF2495).
                let kept = match (&given, curve, surface) {
                    (Some(g), Curve::Nurbs(_), Surface::Nurbs(_)) => Some(g.clone()),
                    (Some(g), Curve::Nurbs(_), Surface::Procedural(p))
                        if matches!(p.definition(), Definition::Offset(_)) =>
                    {
                        Some(Given {
                            bound: g
                                .bound
                                .clone()
                                .filter(|r| matches!(r.basis, Basis::Certified(_))),
                            ..g.clone()
                        })
                    }
                    _ => None,
                };
                let (pc, projected, bound, proof) = if let Some(g) = kept {
                    // a record not certified is not taken for the gap, but may cover it (PF7470)
                    let bound = within_given(
                        given_bound(&g, surface, curve, interval, (zone, face), re, proofs),
                        given.as_ref(),
                    )?;
                    (g.pcurve, false, bound, None)
                } else {
                    let from = match &*mode {
                        Mode::Fit(f) => f.from,
                        _ => None,
                    };
                    let mut exact = pcurve_standing_from(curve, surface, interval, from, res);
                    // An exact chart form ending at a pole whose angle turns there (a weld's
                    // circle cut beside a pole, PF3997): the body's check reads it as a
                    // dog-leg (`DogLeg`), so it is no exact form; a fit holds its `u` over the
                    // stretch at the pole. The check's own test on the check's samples, with
                    // its tolerance (the zone for the bound an exact form leaves, and the
                    // edge's reach); only where the curve ends within that of a pole.
                    // perf: on a surface with a pole, two curve points per use; where an end
                    // is at a pole, the check's 9 samples and 10 probes per pole.
                    if let (Ok((pc, _)), Mode::Exact(..) | Mode::Fit(_)) = (&exact, &*mode)
                        && ends_at_pole(surface, curve, interval, zone + re)
                        && dog_legs(surface, pc, interval, (zone + re, zone))
                    {
                        exact = Err(PcurveError::NoClosedForm {
                            curve: CurveKind::of(curve),
                            surface: SurfaceKind::of(surface),
                        });
                    }
                    match (exact, &mut *mode) {
                        // An exact form of a curve recorded off the true intersection: its gap
                        // is the chart's of the curve's distance from the surface (QK3c).
                        (Ok((pc, standing)), mode) => {
                            let bound = stated(view.accuracy(), curve).and_then(|r| {
                                covering(r, (surface, &pc, curve, interval), standing, zone, re)
                            });
                            // A curve proved near the surface: its exact form's gap is the
                            // chart's of that distance where the form is the chart's image of
                            // the curve, else its own. A recorded edge's use has its bound.
                            let proof = bound
                                .is_none()
                                .then(|| mode.near())
                                .into_iter()
                                .flatten()
                                .find_map(|n| n.bound_for(curve, &interval, surface))
                                .and_then(|off| {
                                    exact_gap((surface, &pc, curve, interval), standing, off, zone)
                                });
                            // The same pcurve given with a certified record keeps it where
                            // the gap would be searched: a procedural offset's rail is fitted
                            // to the image of exactly this pcurve by the surface's definition
                            // (the pin's `offset_surface_rail`, row PF1107), which a search
                            // through the surface's net, at least twice its bound wide, cannot
                            // always decide against the reach (row PF2495).
                            let held = given
                                .as_ref()
                                .filter(|g| {
                                    g.pcurve == pc
                                        && g.bound
                                            .as_deref()
                                            .is_some_and(|r| matches!(r.basis, Basis::Certified(_)))
                                })
                                .and_then(|g| g.bound.clone());
                            // A form the curve stands off says by how much, inside the
                            // resolution too (01 §2.1): the volume is closed across it.
                            let bound = match standing {
                                Standing::Near if bound.is_none() => match (proof, held) {
                                    (Some(gap), _) => certified(gap),
                                    (None, Some(r)) => Some(r),
                                    (None, None) => within_given(
                                        standing_off_under(
                                            proofs,
                                            (edge, surface, &pc, curve, interval),
                                            zone,
                                            re,
                                        ),
                                        given.as_ref(),
                                    )?,
                                },
                                // On it at the samples: a spline may leave it between them,
                                // as far as a certified record of the same pcurve says, else
                                // searched (row PF4157: a mirrored sweep's walls rewritten
                                // whole for one shared rim piece).
                                Standing::Exact if bound.is_none() && proof.is_none() => match held
                                {
                                    Some(r) => Some(r),
                                    None => within_given(
                                        between_bound_under(
                                            proofs,
                                            (edge, surface, &pc, curve, interval),
                                            zone,
                                            re,
                                        ),
                                        given.as_ref(),
                                    )?,
                                },
                                // On it at the samples, but proved only within that gap: it
                                // is the use's, past rounding, or the faces leak through it
                                // where they are measured.
                                Standing::Exact if bound.is_none() => proof
                                    .filter(|g| {
                                        let left = standing_rounding(curve, surface, interval);
                                        g.mm() > (left * ROUNDINGS).min(zone * EXACT_SHARE)
                                    })
                                    .and_then(certified),
                                _ => bound,
                            };
                            // The check lays its band at a record's width, and measures the
                            // gap itself where the edge's mark of no length is all it is told
                            // ([`stated`]): twice the samples' largest is wider by up to the
                            // gap again, and at 1e-5 met the other rail of a torus's slit,
                            // 0.05 mm on (row PF7143). A wide one is proved instead.
                            // perf: one gap search per such use, where the samples show it
                            // more than an eighth of the zone off
                            let marked = off_surfaces(view.accuracy()).is_some()
                                && stated(view.accuracy(), curve).is_none();
                            let bound = match bound {
                                Some(r)
                                    if marked
                                        && matches!(r.basis, Basis::Deferred { .. })
                                        && r.acc.length().mm() > 0.25 * zone =>
                                {
                                    lift_gap((surface, &pc, curve, interval), zone / 64.0)
                                        .filter(|gap| *gap < r.acc.length())
                                        .and_then(certified)
                                        .or(Some(r))
                                }
                                bound => bound,
                            };
                            (pc, false, bound, proof)
                        }
                        (
                            Err(
                                PcurveError::NoClosedForm { .. }
                                | PcurveError::Inexact { .. }
                                | PcurveError::NotOnSurface { .. }
                                | PcurveError::CrossesPole { .. },
                            ),
                            Mode::Project(within),
                        ) => {
                            let within = Length::from_mm(*within);
                            let pc = pcurve_of_projection(curve, surface, interval, res, within)
                                .map_err(|cause| {
                                    refusal_alone(
                                        edge,
                                        cause,
                                        (curve, surface, interval),
                                        (own, re),
                                    )
                                })?;
                            (pc, true, None, None)
                        }
                        (Err(cause), Mode::Fit(fitter)) => {
                            // Only what the exact writer would call `NeedsFit` is fitted.
                            // An edge fitted here before was near then.
                            let near = fitter.done.contains_key(&edge)
                                || is_near(
                                    &cause,
                                    (curve, surface, interval),
                                    (own, re),
                                    fitter.budget,
                                    fitter.stop,
                                )
                                .map_err(|cause| PcurveWriteError::Fit { edge, cause })?;
                            let refused = refusal(edge, cause, near);
                            let PcurveWriteError::NeedsFit { .. } = refused else {
                                return Err(refused);
                            };
                            if let Some(g) = given {
                                let bound = given_bound(
                                    &g,
                                    surface,
                                    curve,
                                    interval,
                                    (zone, face),
                                    re,
                                    proofs,
                                )?;
                                (g.pcurve, false, bound, None)
                            } else {
                                let rec =
                                    stated(view.accuracy(), curve).map(|r| r.acc.length().mm());
                                let target = Target {
                                    zone,
                                    re,
                                    rec,
                                    stands: stands.is_some(),
                                };
                                // The exact form to certify, picked from the cause up
                                // front. A curve off the surface: its projection's exact
                                // form (PF46). So too a curve the exact writer read on the
                                // surface at every sample but whose closed form then
                                // missed it by more than the tolerance (`Inexact`): a
                                // curve standing the tolerance itself off, where rounding
                                // decides which of the two it reads (PF3558: a cylinder's
                                // line 5e-6 under a block's face, half the zone, in a frame
                                // 1e5 off the origin: within 5e-6 at every sample, its
                                // lifted projection 5.00000045e-6 off). There the chart's
                                // form is taken only through a chart that is an isometry (a
                                // plane's, a cylinder's: `flat_projection`): the fit comes
                                // within such a curve everywhere else, and through a
                                // sphere's or cone's chart the form costs more than the fit
                                // (a ball's circle cut beside its pole: the op 1.9-4.6x). A
                                // circle within the
                                // tolerance at every sample with no form on the surface: the
                                // surface's near circle (a sphere's meridian off it by more
                                // than `NEAR` and less than the tolerance; PF2899: a ball's
                                // seam on a ball 5.6e-6 beside it, whose fit runs into the
                                // pole). So too a copy of a revolution's generator beside it
                                // (PF8463: a spindle's seam on its twin slid 5e-6).
                                // Any other curve has no form the exact writer did not
                                // try. Either form is taken only on its certified gap.
                                let exact = match cause {
                                    PcurveError::NotOnSurface { .. } => fitter.projected(
                                        (edge, curve, surface, interval, res),
                                        target,
                                        pcurve_of_projection,
                                    ),
                                    PcurveError::Inexact { .. } => fitter.projected(
                                        (edge, curve, surface, interval, res),
                                        target,
                                        flat_projection,
                                    ),
                                    PcurveError::NoClosedForm { .. }
                                        if matches!(
                                            (curve, surface),
                                            (Curve::Nurbs(_), Surface::Sphere(_))
                                        ) =>
                                    {
                                        // No circle of the ball is near it, so what its
                                        // neighbours do at its ends is not asked.
                                        let vertex = [view.start(), view.end()].map(|v| {
                                            v.map(|v| (v.point(), reach(v.accuracy(), zone)))
                                        });
                                        let c = (curve, surface, interval);
                                        fitter.ended_at_pole(edge, c, res, target, vertex).map_err(
                                            |cause| PcurveWriteError::Fit { edge, cause },
                                        )?
                                    }
                                    PcurveError::NoClosedForm { .. }
                                        if matches!(curve, Curve::Circle(_))
                                            || matches!(surface, Surface::Procedural(_)) =>
                                    {
                                        let vertex = [view.start(), view.end()].map(|v| {
                                            v.map(|v| (v.point(), reach(v.accuracy(), zone)))
                                        });
                                        let [a, b] = vertex;
                                        // The scan reads every use of the loop: a unit each 64, so that an
                                        // ordinary loop's work is as it was.
                                        fitter.budget.charge(uses.len() as u64 / 64).map_err(
                                            |x| PcurveWriteError::Fit {
                                                edge,
                                                cause: FitCause::Exhausted(x),
                                            },
                                        )?;
                                        let [before, after] = self.neighbours_ends(uses, edge);
                                        let held = [
                                            Held {
                                                vertex: a,
                                                next: before,
                                            },
                                            Held {
                                                vertex: b,
                                                next: after,
                                            },
                                        ];
                                        let c = (curve, surface, interval);
                                        match fitter
                                            .near(edge, curve, surface, interval, target, &held)
                                        {
                                            Some(found) => Some(found),
                                            None => fitter
                                                .ended_at_pole(edge, c, res, target, vertex)
                                                .map_err(|cause| PcurveWriteError::Fit {
                                                    edge,
                                                    cause,
                                                })?,
                                        }
                                    }
                                    _ => None,
                                };
                                let f = match exact {
                                    Some(found) => found,
                                    None => {
                                        fitter.fit(edge, curve, surface, interval, res, target)?
                                    }
                                };
                                (f.pc, false, f.recorded, f.proof)
                            }
                        }
                        (Err(cause), _) => {
                            return Err(refusal_alone(
                                edge,
                                cause,
                                (curve, surface, interval),
                                (own, re),
                            ));
                        }
                    }
                };
                // However the form was found, a bound just past the edge's record is asked again.
                let bound = match (bound, view.accuracy().and_then(proved_record)) {
                    (Some(r), Some(held)) if matches!(r.basis, Basis::Certified(_)) => {
                        let gap = r.acc.length();
                        let image = (surface, &pc, curve, interval);
                        let closer = if let Mode::Fit(f) = mode {
                            closer_at_its_edge(image, gap, held, zone, f.budget, f.stop)
                        } else {
                            let mut own = gap_budget(surface, &pc, curve, &interval);
                            closer_at_its_edge(image, gap, held, zone, &mut own, &Stop::new())
                        };
                        let closer =
                            closer.map_err(|cause| PcurveWriteError::Fit { edge, cause })?;
                        Some(closer.map_or(r, Arc::new))
                    }
                    (bound, _) => bound,
                };
                let bound = afresh(had.as_deref(), bound, of_pcurve_gap);
                Kind::Curve {
                    pc,
                    interval,
                    projected,
                    bound,
                    proof,
                }
            }
            EdgeShape::Collapsed => {
                let pole = start.and_then(|(p, rv)| {
                    (poles(surface)
                        .into_iter()
                        .flatten()
                        .any(|pole| (pole.point - p).length() <= zone + re + rv)
                        || inner_circle_reach(surface, p).is_some_and(|d| d <= zone + re + rv))
                    .then_some(ParamAxis::U)
                });
                match given {
                    Some(g) if pole.is_none() => Kind::Curve {
                        pc: g.pcurve,
                        interval: g.interval,
                        projected: false,
                        bound: g.bound,
                        proof: None,
                    },
                    _ => Kind::Collapsed {
                        pole: pole.or_else(|| match (surface, start) {
                            (Surface::Nurbs(n), Some((p, rv))) => net_pole(n, p, zone + re + rv),
                            _ => None,
                        }),
                        bound: afresh(had.as_deref(), None, of_pcurve_gap),
                    },
                }
            }
        };
        Ok(Item::new(&view, sense, kind, zone))
    }
}

/// Whether the exact pcurve of `curve` over `interval` on `surface` turns further round a
/// closed direction than a join may carry into one edge: two of the check's regular samples
/// of it stand most of a period apart (more than about seven turns). The check itself
/// decides such a step on the curve and passes a pcurve of any number of turns
/// ([`GeometryCause::PeriodJump`](crate::GeometryCause::PeriodJump) only for a real break);
/// a join keeps to this rule all the same. A thread's crest cut by the rod's seam once a turn
/// is such a curve when its pieces would run on into one edge; a caller joining edges asks
/// this of the joined curve first and keeps the pieces. `false` where `curve` has no exact pcurve there,
/// which the writer then refuses on its own.
#[must_use]
pub fn turns_past_check(
    surface: &Surface,
    curve: &Curve,
    interval: Extent1d,
    res: Resolution,
) -> bool {
    let domain = surface.domain();
    if domain.u.period().is_none() && domain.v.period().is_none() {
        return false;
    }
    pcurve_standing(curve, surface, interval, res).is_ok_and(|(pc, _)| jumps(domain, &pc, interval))
}

/// An edge's record where it bounds the curve off its faces' surfaces, the part of the
/// edge's accuracy a pcurve is fitted within (D10's `rec`, the pin's
/// `SmTol::GetApproxTol3d` of the edge's tolerance); `None` for a record that only says
/// where the curve ends against a vertex ([`Claim::EndsAtVertex`]): such a curve lies on its
/// surfaces, and its end miss is no distance from them, so it does not loosen the fit nor
/// reach the face through the use's bound (research 98 §4 piece 2, 12-08 PF2329 ruling (i)).
fn off_surfaces(r: Option<&Recorded>) -> Option<&Recorded> {
    r.filter(|r| match &r.basis {
        Basis::Certified(c) | Basis::Unproven(c) => !matches!(c.claim, Claim::EndsAtVertex(_)),
        Basis::Measured
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Decided { .. }
        | Basis::Several(_) => true,
    })
}

/// [`off_surfaces`]' record of an edge on `curve` that a use's own may be read from: `None` too
/// for a spline's mark of no length, which says which proof the edge owes and nothing of how far
/// it is from its faces (a Boolean's sampled foot or decision). Its use's gap is measured: read as
/// a distance, it recorded a use 5e-6 off as exact, and the volume leaked through it (row PF7143).
/// A line's or conic's is kept: [`covering`] proves its form's gap.
fn stated<'a>(r: Option<&'a Recorded>, curve: &Curve) -> Option<&'a Recorded> {
    off_surfaces(r).filter(|r| match &r.basis {
        Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Decided { .. }
        | Basis::Several(_) => r.acc.length() > Length::ZERO || !matches!(curve, Curve::Nurbs(_)),
        Basis::Certified(_) | Basis::Unproven(_) | Basis::Measured | Basis::Stated => true,
    })
}

/// A recorded accuracy's reach: `zone`, or the record where it is past that.
fn reach(r: Option<&Recorded>, zone: f64) -> f64 {
    r.map_or(zone, |r| r.acc.length().mm().max(zone))
}

/// [`Draft::loop_uses`]' placing: the uses `items` of loop `lp` placed in uv, each pcurve
/// shifted by whole periods to start where the one before ends.
fn place_items(
    draft: &Draft,
    surface: &Surface,
    lp: usize,
    items: &[Item],
    res: Resolution,
) -> Result<ExactLoop, PcurveWriteError> {
    let zone = res.zone().mm();
    let own = surface.domain();
    let n = items.len();
    let seams = Seams::of(surface, items, [own.u.period(), own.v.period()]);
    // A seam with no period ([`Seams`]) is placed as a period's: its uses and the turns at its
    // poles move by the domain's length across it, and the loop is put back on the domain.
    let domain = seams.periodic(own);
    let periods = [domain.u.period(), domain.v.period()];
    // The loop starts on a use off any such seam where it has one, so that each seam use
    // takes the copy where the use before it ends.
    let first = items
        .iter()
        .position(|i| matches!(i.kind, Kind::Curve { .. }) && !seams.holds(i))
        .or_else(|| {
            items
                .iter()
                .position(|i| matches!(i.kind, Kind::Curve { .. }))
        })
        .ok_or(PcurveWriteError::NoCurveUse { lp })?;
    let mut placed: Vec<Option<(UseGeom, [Point2; 2])>> = vec![None; n];
    // Where the loop stands, the budget of the end that stands there, and the last
    // pcurve's middle (which side of a pole the face lies on).
    let mut at: Option<(Point2, f64)> = None;
    let mut side = Point2::ORIGIN;
    // The edge of the last curve use: the one a pole pass arrives on.
    let mut arrived: Option<EdgeId> = None;
    // The lone pole passes whose ends meet at one angle between two different edges, placed
    // as whole turns until [`decided_passes`] decides them.
    let mut open: Vec<usize> = Vec::new();
    // Whether the use before is a collapsed edge placed as a point (no pole for it): a pole
    // joint after it is not one another collapsed edge would turn ([`off_pole`]).
    let mut after_point = false;
    // The vertex the use `k` starts at, where the loop's corners beside it are clear of it.
    let corner = |k: usize| {
        let of = |k: usize| items.get(k % n).and_then(|i| i.start_vertex);
        clear_corner(of(k + n - 1), of(k), of(k + 1))
    };
    for j in 0..n {
        let k = (first + j) % n;
        let Some(item) = items.get(k) else { continue };
        let geom = match &item.kind {
            Kind::Curve { pc, interval, .. } => {
                let mut pc = pc.clone();
                let [start, _] = use_ends(&pc, *interval, item.sense);
                if let Some((end, budget)) = at {
                    let m = whole(end - start, periods);
                    if m != [0.0, 0.0] {
                        pc = shifted(&pc, m, periods)
                            .ok_or(PcurveWriteError::NeedsFit { edge: item.edge })?;
                    }
                    let [start, _] = use_ends(&pc, *interval, item.sense);
                    joint(
                        surface,
                        end,
                        start,
                        budget + item.start_budget,
                        corner(k),
                        (lp, k),
                    )
                    .map_err(|e| off_pole(e, after_point))?;
                }
                let ends = use_ends(&pc, *interval, item.sense);
                after_point = false;
                side = pc.point(0.5 * (interval.min() + interval.max()));
                at = Some((ends[1], item.end_budget));
                arrived = Some(item.edge);
                (
                    UseGeom::Pcurve {
                        curve: pc,
                        interval: *interval,
                    },
                    ends,
                )
            }
            Kind::Collapsed { pole, .. } => {
                let Some((start, _)) = at else {
                    return Err(PcurveWriteError::NoCurveUse { lp });
                };
                // A run of collapsed uses (a pole met twice, as where a face's seam
                // crosses its pole) shares the turn to the next placed or curve use
                // evenly: each use of the run its part, the last ending at the target.
                let mut run = 1_u32;
                let mut next = (k + 1) % n;
                let target = loop {
                    match (items.get(next).map(|i| &i.kind), placed.get(next)) {
                        (_, Some(Some((_, [s, _])))) => break *s,
                        (Some(Kind::Curve { pc, interval, .. }), _) => {
                            let nx = items.get(next).map_or(Sense::Forward, |i| i.sense);
                            break use_ends(pc, *interval, nx)[0];
                        }
                        (Some(Kind::Collapsed { .. }), _) if (run as usize) < n => {
                            run += 1;
                            next = (next + 1) % n;
                        }
                        _ => return Err(PcurveWriteError::CollapsedRun { lp, at: next }),
                    }
                };
                // The loop then stands at this use's end, with its budget, as `finish`
                // measures the next joint.
                // Which side of the pole's line the face is on, against the `v` the loop
                // arrives at: the pole's own, or a period from it where `v` is periodic (a
                // horn torus's). Along `v` (a net's pole at a side of `u`) the left is the
                // other side.
                let (turn, gap) = match (pole, periods) {
                    (Some(ParamAxis::U), [Some(period), _]) => {
                        let sign = if side.y < start.y { -1.0 } else { 1.0 };
                        let gap = target.x - start.x;
                        let tol = turn_rounding(surface, [start, target], Vec2::new(period, 0.0));
                        let du = toward(gap, period, tol, sign) / f64::from(run);
                        (Some(Vec2::new(du, 0.0)), Some((gap, period, tol)))
                    }
                    (Some(ParamAxis::V), [_, Some(period)]) => {
                        let sign = if side.x < start.x { 1.0 } else { -1.0 };
                        let gap = target.y - start.y;
                        let tol = turn_rounding(surface, [start, target], Vec2::new(0.0, period));
                        let dv = toward(gap, period, tol, sign) / f64::from(run);
                        (Some(Vec2::new(0.0, dv)), Some((gap, period, tol)))
                    }
                    // No period along the pole's line: a net's collapsed side, or a net
                    // that closes round its pole written in a loop whose seam is not placed
                    // as a period (a traced piece of a closed net, PF3166), has no turn to
                    // choose, only the step along the side ([`open_pole`], certified).
                    _ => (
                        open_pole(surface, start, target, item.end_budget, periods, run),
                        None,
                    ),
                };
                // A lone pass whose ends meet at one angle is the whole turn ([`toward`]) on
                // one edge both ways (a seam or a slit run to the pole, out and back: one
                // curve, no side of it); between two different edges, tangent there, the
                // face may lie between them instead (no turn), which the loop as a whole
                // decides ([`decided_passes`]).
                let leaving = items.get((k + 1) % n).map(|i| i.edge);
                if run == 1
                    && gap.is_some_and(|(g, p, tol)| meets(g, p, tol))
                    && arrived.is_some()
                    && arrived != leaving
                {
                    open.push(k);
                }
                if let Some(turn) = turn {
                    let end = start + turn;
                    at = Some((end, item.end_budget));
                    after_point = false;
                    (
                        pole_segment(start, end, item.sense, item.edge)?,
                        [start, end],
                    )
                } else {
                    at = Some((start, item.end_budget));
                    after_point = true;
                    (UseGeom::Point(start), [start, start])
                }
            }
        };
        if let Some(slot) = placed.get_mut(k) {
            *slot = Some(geom);
        }
    }
    // The loop closes: the last end back at the first start, within no whole period.
    let first_start = placed
        .get(first)
        .and_then(|p| p.as_ref())
        .map(|(_, [s, _])| *s);
    if let (Some((mut end, budget)), Some(start)) = (at, first_start) {
        if !open.is_empty() {
            end = decided_passes(
                surface,
                lp,
                items,
                &mut placed,
                first,
                &open,
                [start, end],
                periods,
            )?;
        }
        let w = whole(end - start, periods);
        if w != [0.0, 0.0] {
            end = unturned(items, &mut placed, first, w, periods)
                .ok_or(PcurveWriteError::Winds { lp })??;
        }
        let b = items.get(first).map_or(zone, |i| i.start_budget);
        joint(surface, end, start, budget + b, corner(first), (lp, first))
            .map_err(|e| off_pole(e, after_point))?;
    }
    // A NURBS loop, or one across an inferred seam of a procedural face's exact net, is put
    // back onto the base box of the domain ([`Seams::off`] holds it there).
    if periods != [None, None] && (matches!(surface, Surface::Nurbs(_)) || seams.any()) {
        let ends: Vec<Point2> = placed.iter().flatten().flat_map(|(_, e)| *e).collect();
        let m = seams.kept(onto_own_copy(&domain, &ends), &ends);
        if m != [0.0, 0.0] {
            for (item, (geom, ends)) in items.iter().zip(placed.iter_mut().flatten()) {
                *geom = moved(geom, m, periods)
                    .ok_or(PcurveWriteError::NeedsFit { edge: item.edge })?;
                let d = Vec2::new(
                    m[0] * periods[0].unwrap_or(0.0),
                    m[1] * periods[1].unwrap_or(0.0),
                );
                *ends = ends.map(|e| e + d);
            }
        }
    }
    // An end past such a seam by no more than its own budget is put on the seam ([`Seams::meet`]).
    seams.meet(surface, items, &mut placed);
    // A loop placed across a seam with no period stands on the domain, or it is left to the fit.
    if let Some(item) = seams.off(&placed).and_then(|k| items.get(k)) {
        return Err(PcurveWriteError::NeedsFit { edge: item.edge });
    }
    let mut sum = Vec2::ZERO;
    let mut out = Vec::with_capacity(n);
    let mut projected = Vec::with_capacity(n);
    let mut proofs = Vec::with_capacity(n);
    for (item, p) in items.iter().zip(placed) {
        let Some((geom, [s, _])) = p else { continue };
        sum += Vec2::new(s.x, s.y);
        // A pcurve the placing moved (by a period, or onto the base box) is not the one the
        // writer bounded and proved: each shift is rounded, so its image is not the edge's to
        // the same gap.
        let moved = match (&item.kind, &geom) {
            (Kind::Curve { pc, .. }, UseGeom::Pcurve { curve, .. }) => curve != pc,
            _ => false,
        };
        let mut u = EdgeUse::new(item.edge, item.sense, geom);
        let (Kind::Curve { bound, .. } | Kind::Collapsed { bound, .. }) = &item.kind;
        u.bound.clone_from(bound);
        // One moved across a seam inferred from the net's closure (no period of the surface's
        // own) is proved against its edge over its whole interval ([`seam_moved_bound`]). The
        // use is kept, so its new record is written over the old one keeping any mark the old
        // one carries (PF3475, [`crate::op::rewrite`]): a fresh proof of the moved gap does not
        // settle a sampled decision or a debt the given pcurve was made under.
        if moved && seams.any() {
            let placed = seam_moved_bound(draft, surface, &u, zone)?;
            crate::op::rewrite(&mut u.bound, placed);
        }
        out.push(u);
        projected.push(matches!(
            item.kind,
            Kind::Curve {
                projected: true,
                ..
            }
        ));
        // The writer's proof binds the gap of the pcurve it wrote; a moved one has none, so
        // the check proves it ([`Draft::fitted_loops_proved`]).
        proofs.push(match item.kind {
            Kind::Curve { proof, .. } if !moved => proof,
            Kind::Curve { .. } | Kind::Collapsed { .. } => None,
        });
    }
    let centre = Point2::new(sum.x / n as f64, sum.y / n as f64);
    Ok(ExactLoop {
        record: LoopRecord::new(out),
        centre,
        projected,
        proofs,
        stand: Stand::Written,
    })
}

/// The seams of a NURBS net that closes across its ends in a direction with no period: one
/// [`NurbsSurface::with_period`] proves closed but that records none, as a loft's skin creased
/// across its cut ([`NurbsSurface::with_smooth_periods`] gives that one no period, PF2718). Its
/// uv meets itself there: the iso line at either end of the domain is the one curve on the
/// surface, to the rounding the proof allows, and `pcurve_of` gives a seam edge's two uses the
/// one line at the start. The loop is placed as on a periodic surface, the domain's length
/// across the seam taken for the period: a use moves by whole lengths to meet the use before,
/// a pole turns by one, and the loop is moved back onto the domain. The pin's closed surfaces
/// are periodic (PR #19561's `is_closed`), so this is the placement it makes.
///
/// A revolution of a section turned as one wall whose two ends are one point, with a joint there
/// (an ellipse drawn as one curve from tip to tip), closes across its `v` with no period too: the
/// rim at the joint is one circle, the start of one part of the wall and the end of the other
/// (row PF12005).
///
/// A blend's face is its exact net ([`scx_surface::Procedural::exact_net`], in the
/// surface's own `uv`; no other procedural definition is), so where that net closes with no
/// period it has the same seams: a whole-turn round between a cylinder and a slanted
/// top, rebuilt face by face (PF5393, SolidCraft's wrap of an emboss onto such a post). A
/// seam use may come as a fitted pcurve on that end ([`seam_iso_at`]).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Seams {
    /// Per direction, `u` first, the domain's ends where the net closes with no period there
    /// and some use stands on an end.
    ends: [Option<(f64, f64)>; 2],
}

impl Seams {
    /// The seams of `surface` the uses `items` stand on. The closure is proved only for a
    /// direction with no period where some use is an iso line on an end of the domain.
    fn of(surface: &Surface, items: &[Item], periods: [Option<f64>; 2]) -> Self {
        let none = Self { ends: [None, None] };
        let net = match surface {
            Surface::Nurbs(net) => &**net,
            // Only a surface whose points are its net's ([`scx_surface::Procedural::exact_net`],
            // a blend's), or a revolution, whose net turns the generator's own ends: any other
            // definition's net is a fit within its bound, so the net's closure says nothing of
            // where the surface's two ends meet.
            Surface::Procedural(p) => match (p.exact_net(), p.definition()) {
                (Some(net), _) => net,
                (None, Definition::Revolution(_)) => p.net(),
                (None, _) => return none,
            },
            _ => return none,
        };
        let box_ = net.domain();
        let sides = [
            (ParamAxis::U, box_.x_min(), box_.x_max()),
            (ParamAxis::V, box_.y_min(), box_.y_max()),
        ];
        let mut ends = [None, None];
        for (d, ((slot, (axis, a, b)), period)) in
            ends.iter_mut().zip(sides).zip(periods).enumerate()
        {
            let on = |i: &Item| matches!(&i.kind, Kind::Curve { pc, .. } if seam_iso_at(pc, d, a, b).is_some_and(|x| x == a || x == b));
            if period.is_none() && items.iter().any(on) && net.closes(axis) {
                *slot = Some((a, b));
            }
        }
        Self { ends }
    }

    /// Whether any direction has a seam: a period inferred from the net's closure.
    fn any(&self) -> bool {
        self.ends.iter().any(Option::is_some)
    }

    /// Whether `item` stands on a seam.
    fn holds(&self, item: &Item) -> bool {
        let Kind::Curve { pc, .. } = &item.kind else {
            return false;
        };
        self.ends.iter().enumerate().any(|(d, e)| {
            e.is_some_and(|(a, b)| seam_iso_at(pc, d, a, b).is_some_and(|x| x == a || x == b))
        })
    }

    /// `domain` with each seam's direction periodic, its length the period.
    fn periodic(&self, domain: UvDomain) -> UvDomain {
        let take = |d: ParamDomain, e: Option<(f64, f64)>| {
            e.and_then(|(a, b)| ParamDomain::periodic(b - a, a))
                .unwrap_or(d)
        };
        UvDomain {
            u: take(domain.u, self.ends[0]),
            v: take(domain.v, self.ends[1]),
        }
    }

    /// The whole lengths `m` that put a loop with `ends` onto the domain, none across a seam
    /// where its ends already stand on the domain: a loop on the seam at the domain's end
    /// stays there, where a period's window would take it to the start.
    fn kept(&self, mut m: [f64; 2], ends: &[Point2]) -> [f64; 2] {
        for (d, (m, s)) in m.iter_mut().zip(self.ends).enumerate() {
            let Some((a, b)) = s else { continue };
            let slack = seam_slack(a, b);
            let on = |e: &Point2| {
                let x = if d == 0 { e.x } else { e.y };
                a - slack <= x && x <= b + slack
            };
            if ends.iter().all(on) {
                *m = 0.0;
            }
        }
        m
    }

    /// Each end of a use that stands past the domain across a seam put on the seam, where that is
    /// within the end's own budget as a joint is ([`joint`]): a marched edge ends near the seam
    /// to its accuracy, not on it, so on the seam's other side it hangs over by the same hair
    /// (row `PF7262`). Its pcurve's end moves there ([`end_moved`]); the caller proves every
    /// moved use against its edge over its whole interval ([`seam_moved_bound`]), and an end
    /// left off is refused ([`Seams::off`]).
    fn meet(
        &self,
        surface: &Surface,
        items: &[Item],
        placed: &mut [Option<(UseGeom, [Point2; 2])>],
    ) {
        if !self.any() {
            return;
        }
        let onto = |x: f64, s: Option<(f64, f64)>| match s {
            Some((a, b)) if x < a - seam_slack(a, b) => a,
            Some((a, b)) if b + seam_slack(a, b) < x => b,
            _ => x,
        };
        for (item, slot) in items.iter().zip(placed.iter_mut()) {
            let Some((UseGeom::Pcurve { curve, interval }, ends)) = slot else {
                continue;
            };
            for (last, (end, budget)) in ends
                .iter_mut()
                .zip([item.start_budget, item.end_budget])
                .enumerate()
            {
                let to = Point2::new(onto(end.x, self.ends[0]), onto(end.y, self.ends[1]));
                if to == *end || joint(surface, to, *end, budget, None, (0, 0)).is_err() {
                    continue;
                }
                if let Some(on) = end_moved(curve, *interval, item.sense, last == 1, to) {
                    (*curve, *end) = (on, to);
                }
            }
        }
    }

    /// The first placed use with an end off the domain across a seam, past the roundings of the
    /// moves.
    fn off(&self, placed: &[Option<(UseGeom, [Point2; 2])>]) -> Option<usize> {
        placed.iter().position(|p| {
            p.as_ref().is_some_and(|(_, ends)| {
                ends.iter().any(|e| {
                    [e.x, e.y].into_iter().zip(self.ends).any(|(x, s)| {
                        s.is_some_and(|(a, b)| {
                            let slack = seam_slack(a, b);
                            x < a - slack || b + slack < x
                        })
                    })
                })
            })
        })
    }
}

/// The bound of `u`, a use [`place_items`] moved across a seam that [`Seams`] inferred from
/// the net's closure. A seam is read from the uv of the uses and the closure of the net's two
/// end curves; neither bounds where an interior point of a moved use lands in 3-D: on a net
/// stretched hard near its end (a knot span of 2^-36) a seam use within one rounding of the
/// end in uv stands 1/256 mm off its edge once moved, the rounding of the shift dropping the
/// offset (t2 1218zzA6). So the moved pcurve's gap from its edge's curve is proved over the
/// whole interval ([`standing_off_bracket`]) and:
///
/// - placement is decided by the allowed reach: the edge's reach (its accuracy off its
///   surfaces, at least the zone) or the use's own (its record, at least the zone), the
///   larger. Taking the larger keeps an allowance the use already has past the edge's; the
///   edge caps a new increase, not every existing record. A gap whose bracket is not proved
///   within that reach is refused [`PcurveWriteError::PastReach`] with the bracket the search
///   ended at, which holds the gap (never its upper end alone: a narrow bracket straddling
///   the reach, t2 1218zzB1);
/// - the record is the use's own where that covers the proved upper end (its accuracy, and
///   for a certificate its own claim, `|S(p(t)) - C(t)|`, and bound, are at least that end);
///   none where the use has none and the gap is exact to rounding (within the thousandth of
///   the zone [`Between::Exact`] is); else a fresh certificate of the proved upper end. The
///   zone justifies placing a use; it does not certify a smaller number recorded for the
///   pcurve before it moved (t2 1218zzB1: a moved use 3.8e-6 mm off kept `None`, or a
///   certified 1e-9). The caller writes this over the use's record with
///   [`crate::op::rewrite`], so a mark the old record carries (a sampled decision, a debt, a
///   deferred proof) stays on the new accuracy (t2 1218zzB8).
///
/// A collapsed edge given a pcurve has no curve to prove the moved one against; its move is
/// withheld ([`PcurveWriteError::MovedUnproved`]).
///
/// perf: one certified gap search per use the placing moves, only on a face with an inferred
/// seam (a closed net with no period).
///
/// # Errors
///
/// [`PcurveWriteError::PastReach`] past the allowed reach, [`PcurveWriteError::Gap`] with no
/// bound, [`PcurveWriteError::MovedUnproved`] for a collapsed edge, and [`Absent`] or
/// [`PcurveWriteError::Pending`] for an edge the draft lacks or whose curve is not attached.
fn seam_moved_bound(
    draft: &Draft,
    surface: &Surface,
    u: &EdgeUse,
    zone: f64,
) -> Result<Option<Arc<Recorded>>, PcurveWriteError> {
    let UseGeom::Pcurve {
        curve: pc,
        interval,
    } = &u.geom
    else {
        return Ok(u.bound.clone());
    };
    let edge = u.edge;
    let view = draft.edge(edge).ok_or_else(|| Absent {
        entity: edge.into(),
    })?;
    let curve = match view.shape() {
        Some(EdgeShape::Curve { curve, .. }) => curve,
        Some(EdgeShape::Collapsed) => return Err(PcurveWriteError::MovedUnproved { edge }),
        None => return Err(PcurveWriteError::Pending { edge }),
    };
    let own = reach(u.bound.as_deref(), zone);
    let re = reach(off_surfaces(view.accuracy()), zone).max(own);
    let gap = standing_off_bracket(edge, surface, pc, curve, *interval, zone, re)?;
    let up = gap.upper();
    if up > re {
        return Err(PcurveWriteError::PastReach { edge, gap });
    }
    let covers = |r: &Recorded| {
        r.acc.length().mm() >= up
            && match &r.basis {
                Basis::Certified(c) | Basis::Unproven(c) => {
                    c.claim == Claim::PcurveOnSurface && c.bound.mm() >= up
                }
                Basis::Measured
                | Basis::Stated
                | Basis::Sampled { .. }
                | Basis::Deferred { .. }
                | Basis::Decided { .. }
                | Basis::Several(_) => true,
            }
    };
    Ok(match u.bound.as_deref() {
        Some(r) if covers(r) => u.bound.clone(),
        None if up <= zone * EXACT_SHARE => None,
        _ => certified(Length::from_mm(up)),
    })
}

/// PF801 (Option B): where two uses of a loop meet at a vertex that records an accuracy and
/// their pcurves end apart in uv by more than numeric zero (each lifts within the vertex's
/// ball, so the joint held, but not at one point), both are made to end at one uv, as the pin's trim of each
/// pcurve to the vertex leaves them. The common end is the middle of the two where both
/// pcurves can move an end ([`end_moved`]) and are of one kind, the line's end where a line
/// meets a NURBS curve (a turned line moves along its whole length, a NURBS end only over its
/// last two spans), the fixed one's end where only one can; the joint
/// stays as it is where neither can, where either's image would move past the `zone` (not a
/// hair: a tolerant vertex's joint, left as written), and on a surface with no enclosure of
/// its partials (a procedural one). Decided from the kinds up front: nothing is tried and undone. Gives, per
/// use, how far (3-D, certified) its pcurve's image moved anywhere along it, by which its
/// bound grows ([`widened`]); `None` for a use not moved.
fn common_ends(
    surface: &Surface,
    uses: &[(Sense, bool)],
    placed: &mut [Option<(UseGeom, [Point2; 2])>],
    zone: f64,
) -> Vec<Option<f64>> {
    let n = uses.len();
    let mut moved: Vec<Option<f64>> = vec![None; n];
    if n < 2 || matches!(surface, Surface::Procedural(_)) {
        return moved;
    }
    let periods = {
        let d = surface.domain();
        [d.u.period(), d.v.period()]
    };
    for k in 0..n {
        let next = (k + 1) % n;
        let (Some(&(sense, end_recorded)), Some(&(nsense, _))) = (uses.get(k), uses.get(next))
        else {
            continue;
        };
        if !end_recorded {
            continue;
        }
        let (
            Some(Some((
                UseGeom::Pcurve {
                    curve: a,
                    interval: ia,
                },
                [_, end],
            ))),
            Some(Some((
                UseGeom::Pcurve {
                    curve: b,
                    interval: ib,
                },
                [start, _],
            ))),
        ) = (placed.get(k), placed.get(next))
        else {
            continue;
        };
        // A gap of numeric zero (the pin's `SM_EFF_ZERO`, `EFF_ZERO`) is the rounding of the
        // two ends' evaluation, not a joint apart: moving there would only turn exact
        // pcurves inexact.
        let gap = *start - *end;
        if gap.length() <= EFF_ZERO || whole(gap, periods) != [0.0, 0.0] {
            continue;
        }
        let to = match (movable(a, *ia, sense, true), movable(b, *ib, nsense, false)) {
            // A line's end move turns the whole line about its other end, so its image moves
            // along all its length (a strip of the face's area, gap times length over two); a
            // NURBS end move moves its last two spans only. So a line meeting a NURBS curve keeps
            // its place (an iso of the face, the exact one, stays on it) and the NURBS end
            // meets it, as the pin trims each pcurve to the vertex and leaves the line whole.
            (true, true) if matches!((a, b), (Curve2::Line(_), Curve2::Nurbs(_))) => *end,
            (true, true) if matches!((a, b), (Curve2::Nurbs(_), Curve2::Line(_))) => *start,
            (true, true) => Point2::new(0.5 * (end.x + start.x), 0.5 * (end.y + start.y)),
            (true, false) => *start,
            (false, true) => *end,
            (false, false) => continue,
        };
        let a2 = end_move(surface, a, *ia, sense, true, *end, to, zone);
        let b2 = end_move(surface, b, *ib, nsense, false, *start, to, zone);
        // A move `end_moved` cannot write or `lifted` cannot bound (it found no enclosure)
        // leaves both as they are: the joint holds within its budget as before.
        let (Some(a2), Some(b2)) = (a2, b2) else {
            continue;
        };
        // A hair only: a move whose image goes past the zone is a joint the writer made apart
        // on purpose (a tolerant vertex of a tangential cut, millimetres wide), not the two
        // roundings of one point, and stays as it is; within the zone a moved exact pcurve
        // stays within what the check allows it ([`reach`] of no bound).
        // A pcurve stands on its edge to the rounding of the numbers there alone, and the check
        // measures both together, so that much of the zone is not the move's (PF11783: a pole and a
        // corner merged `1e-5` apart, the moved end proved `4e-17` past the zone).
        let o = surface.point(to);
        let size = o.x.abs().max(o.y.abs()).max(o.z.abs());
        let room = zone - rounding_of_copies(size).mm();
        let past = |m: &Option<(UseGeom, [Point2; 2], f64)>| m.as_ref().is_some_and(|m| m.2 > room);
        if past(&a2) || past(&b2) {
            continue;
        }
        for (slot, m) in [(k, a2), (next, b2)] {
            let Some((geom, ends, by)) = m else { continue };
            if let Some(e) = placed.get_mut(slot) {
                *e = Some((geom, ends));
            }
            if let Some(s) = moved.get_mut(slot) {
                *s = Some(s.map_or(by, |b| Ivl::from(b).add_ulp(Ivl::from(by)).hi));
            }
        }
    }
    moved
}

/// The use of `pc` over `over` in `sense` with its last (or first) end moved from `from` to
/// `to`: its geometry, its ends and how far its image moved ([`lifted`]). `Some(None)` where
/// there is nothing to move; `None` where the move cannot be written or bounded. A stub of a
/// span at that end goes first ([`without_end_stub`], within the `zone`), where that changes the
/// curve by no more than the move does; and so does one at the other end where the move reaches
/// it, since [`end_moved`] then cuts the curve there too (row PF9058: a use ending 8e-15 past a
/// knot kept that much of a span).
#[allow(clippy::option_option)]
fn end_move(
    surface: &Surface,
    pc: &Curve2,
    over: Extent1d,
    sense: Sense,
    last: bool,
    from: Point2,
    to: Point2,
    zone: f64,
) -> Option<Option<(UseGeom, [Point2; 2], f64)>> {
    if from == to {
        return Some(None);
    }
    let t = end_param(over, sense, last);
    let by = (to - from).length();
    let (near, off) = without_end_stub(surface, pc, over, t, zone, by)?;
    let near = near.as_ref().unwrap_or(pc);
    let far = end_param(over, sense, !last);
    let (both, more) = if let Curve2::Nurbs(n) = near
        && ramp_end(n, t, far).is_none()
    {
        without_end_stub(surface, near, over, far, zone, by)?
    } else {
        (None, 0.0)
    };
    let pc2 = end_moved(both.as_ref().unwrap_or(near), over, sense, last, to)?;
    // The curve without its stub stands within `off` of `pc`, and its end moves by at most `off`
    // more than `pc`'s would.
    let off = Ivl::from(off).add_ulp(Ivl::from(more));
    let off = off.add_ulp(off);
    let grown = |d: f64| off.add_ulp(Ivl::from(d.abs())).hi;
    let d = to - from;
    let by = lifted(surface, pc, &pc2, over, Vec2::new(grown(d.x), grown(d.y)))?;
    let ends = use_ends(&pc2, over, sense);
    Some(Some((
        UseGeom::Pcurve {
            curve: pc2,
            interval: over,
        },
        ends,
        by,
    )))
}

/// The parameter of a use's last end (`last`) or first end along `sense`.
fn end_param(over: Extent1d, sense: Sense, last: bool) -> f64 {
    if last == (sense == Sense::Forward) {
        over.max()
    } else {
        over.min()
    }
}

/// Whether [`end_moved`] can move this end of `pc`: a line's (turned about its other end), and
/// a NURBS curve's where the end is its clamped end or lies inside its domain (cut there
/// first, [`cut_at`], so its end control point moves).
fn movable(pc: &Curve2, over: Extent1d, sense: Sense, last: bool) -> bool {
    let t = end_param(over, sense, last);
    match pc {
        Curve2::Line(_) => over.max() > over.min(),
        Curve2::Nurbs(n) => {
            let d = n.domain();
            clamped_end(n, t).is_some() || (d.min() < t && t < d.max())
        }
        _ => false,
    }
}

/// `n` cut at `t`, an end of a use's interval inside its domain, keeping the side the use
/// runs over (`last`: the use ends at `t`, so the part below it): the same curve there
/// ([`NurbsCurve::trimmed`], knots inserted at `t` to full multiplicity), clamped at `t`.
/// As the pin's boolean trims each pcurve to the vertex's parameter. `n` itself where `t`
/// is clamped already.
fn cut_at(n: &NurbsCurve<2>, t: f64, below: bool) -> Option<NurbsCurve<2>> {
    if clamped_end(n, t).is_some() {
        return Some(n.clone());
    }
    let d = n.domain();
    let range = if below {
        Extent1d::new(d.min(), t)
    } else {
        Extent1d::new(t, d.max())
    }?;
    n.trimmed(range).ok()
}

/// A NURBS `pc` cut at `t`, an end of its use's interval `over`, with no stub of a span there,
/// and a certified bound (in uv) on how far it is from `pc` at any one parameter, at most `by`;
/// `None` for the curve where there is no stub, and for both where it cannot be written or
/// bounded.
///
/// `by` is how far the end is about to move (uv). A stub is what is left between `t` and a knot
/// beside it: a boolean puts a vertex a hair past a knot of its section, and the piece cut there
/// keeps the knot. Moving the end of a span `h` long by `by` gives it a second derivative of the
/// order `by / h^2`, a turn that is not the curve's (row PF6563: a trim ending 7.4e-10 past a
/// knot turned at a mapped radius of 3e-5, the check's `TrimShape` `Sharp`). The span before the
/// stub is run on to `t` instead ([`NurbsCurve::lengthened`]), as nodes within the zone are one
/// node on a rail (row PF2940); `t` stays the end, since the edge's interval does.
///
/// Only where the curve run on is within `by` of `pc`: at a knot where the second derivative
/// steps by `J` it is `J h^2 / 2` off, so that is where the move would turn the span by as much
/// as its own shape does. A span whose shape is more than the move (a longer one, or one past a
/// corner) stays. The `zone` only ends the search: knots whose image is farther from the end's
/// are not asked.
fn without_end_stub(
    surface: &Surface,
    pc: &Curve2,
    over: Extent1d,
    t: f64,
    zone: f64,
    by: f64,
) -> Option<(Option<Curve2>, f64)> {
    let Curve2::Nurbs(n) = pc else {
        return Some((None, 0.0));
    };
    let below = t == over.max();
    // perf: two surface points a moved NURBS end, and for each knot within the zone one more cut
    // and a bound over the whole curve.
    let end = surface.point(pc.point(t));
    let hair = |k: &f64| {
        over.min() < *k && *k < over.max() && surface.point(pc.point(*k)).distance(end) <= zone
    };
    let kv = n.knot_vector();
    let beside: Vec<f64> = if below {
        let inward = kv.breakpoints_down_from(t).map(|(k, _)| k);
        inward.filter(|&k| k < t).take_while(hair).collect()
    } else {
        let inward = kv.breakpoints_from(t).map(|(k, _)| k);
        inward.filter(|&k| k > t).take_while(hair).collect()
    };
    if beside.is_empty() {
        return Some((None, 0.0));
    }
    let whole = cut_at(n, t, below)?;
    let mut kept = (None, 0.0);
    for k in beside {
        let run_on = cut_at(n, k, below)?.lengthened(whole.domain()).ok()?;
        let off = scx_nurbs::deviation::distance(&whole, &run_on).ok()?;
        if off > by {
            break;
        }
        kept = (Some(Curve2::Nurbs(Arc::new(run_on))), off);
    }
    Some(kept)
}

/// The index of the control point a NURBS curve ends at, where `t` is an end of its domain
/// and its knots are clamped there (the curve passes through that control point alone).
fn clamped_end(n: &NurbsCurve<2>, t: f64) -> Option<usize> {
    let d = n.domain();
    let p = n.degree();
    let knots = n.knots();
    let len = n.points().len();
    if t == d.max() && knots.iter().rev().take(p + 1).all(|&k| k == t) {
        len.checked_sub(1)
    } else if t == d.min() && knots.iter().take(p + 1).all(|&k| k == t) && len > 1 {
        Some(0)
    } else {
        None
    }
}

/// The knot where a move of `n`'s end at `t` falls off to none ([`end_moved`]): the second from
/// `t`, towards the use's other end `far`; `None` where that is no nearer than `far`.
fn ramp_end(n: &NurbsCurve<2>, t: f64, far: f64) -> Option<f64> {
    let kv = n.knot_vector();
    let second = if far < t {
        let inward = kv.breakpoints_down_from(t).map(|(k, _)| k);
        inward.filter(|&k| k < t).nth(1)
    } else {
        let inward = kv.breakpoints_from(t).map(|(k, _)| k);
        inward.filter(|&k| k > t).nth(1)
    };
    second.filter(|k| (k - t).abs() < (far - t).abs())
}

/// `pc` with the end [`movable`] names moved to `to`, the same over `over` elsewhere as far
/// as the kind allows: a line turned about its other end over the same parameters (each
/// point moves by its share of the move), a NURBS curve's end control point moved and the
/// others over its last two spans by a share falling off linearly to none (each point of the
/// curve moves by a share of the move, at most the whole).
fn end_moved(pc: &Curve2, over: Extent1d, sense: Sense, last: bool, to: Point2) -> Option<Curve2> {
    let t = end_param(over, sense, last);
    match pc {
        Curve2::Line(l) => {
            let o = if t == over.max() {
                over.min()
            } else {
                over.max()
            };
            let fixed = l.point(o);
            let dir = (to - fixed) / (t - o);
            Line2::new(fixed - dir * o, dir).ok().map(Curve2::Line)
        }
        Curve2::Nurbs(n) => {
            let below = t == over.max();
            let n = cut_at(n, t, below)?;
            // The move falls off over the two spans next to the end: a cut a hair before a
            // knot leaves a stub of a span, and the end control point moved alone turns the
            // trim within the stub (PF3450: a section grazing a dome's seam, its end moved
            // 8e-10 across a span 4e-9 long, a mapped radius of 1.7e-7). Where those spans
            // reach the use's other end, the curve is cut there too, so that end's control
            // point stays; where that end is no clamped end even so (an unclamped domain end),
            // the end control point moves alone, as before.
            let far = if below { over.min() } else { over.max() };
            let (n, reach) = if let Some(k) = ramp_end(&n, t, far) {
                (n, Some(k))
            } else {
                let cut = cut_at(&n, far, !below)?;
                let held = clamped_end(&cut, far).is_some();
                (cut, held.then_some(far))
            };
            let i = clamped_end(&n, t)?;
            let mut points = n.points().to_vec();
            let [x, y] = *points.get(i)?;
            let d = [to.x - x, to.y - y];
            let (p, knots) = (n.degree(), n.knots());
            for (j, at) in points.iter_mut().enumerate() {
                // The point's share by its Greville abscissa: a linear ramp from the end
                // (one) to `reach` (none), reproduced exactly where the curve is polynomial.
                let share = match reach {
                    Some(r) => {
                        let xi = knots.get(j + 1..=j + p)?.iter().sum::<f64>() / p as f64;
                        (1.0 - (xi - t).abs() / (r - t).abs()).clamp(0.0, 1.0)
                    }
                    None => 0.0,
                };
                if j == i {
                    *at = [to.x, to.y];
                } else if share > 0.0 {
                    *at = [at[0] + share * d[0], at[1] + share * d[1]];
                }
            }
            NurbsCurve::new(
                n.knot_vector().clone(),
                points,
                n.weights().map(<[f64]>::to_vec),
            )
            .ok()
            .map(|c| Curve2::Nurbs(Arc::new(c)))
        }
        _ => None,
    }
}

/// A certified bound (mm) on how far the image of `pc2` stands from that of `pc` at any one
/// parameter over `over`, where `pc2` is `pc` with one end moved by `d` in uv
/// ([`end_moved`]): every point moves by a share of `d` of at most the whole, inside the
/// box of the two curves' end points (a line) or control points (a NURBS curve's hull), so
/// the image moves by at most `|S_u| |d_u| + |S_v| |d_v|` with the partials enclosed over
/// that box. `None` where the surface's partials have no enclosure there.
fn lifted(surface: &Surface, pc: &Curve2, pc2: &Curve2, over: Extent1d, d: Vec2) -> Option<f64> {
    let pts = corners(pc, over).into_iter().chain(corners(pc2, over));
    speeds(surface, Extent2d::hull(pts)?, [d.x.abs(), d.y.abs()])
}

/// A certified bound (mm) on how far the point of `surface` moves where its parameters move by at
/// most `by` inside `over`: `|S_u| by_u + |S_v| by_v`, the partials enclosed. `None` where they have
/// no enclosure there.
fn speeds(surface: &Surface, over: Extent2d, by: [f64; 2]) -> Option<f64> {
    let (su, sv) = (surface.jet1_over(over).map(|j| (j.su, j.sv)))
        .or_else(|| surface.swept_jet_over(over).map(|j| (j.su, j.sv)))?;
    let size = |v: Vec3<Ivl>| {
        let sq = |c: Ivl| Ivl::from(c.mag()).mul_ulp(Ivl::from(c.mag()));
        sq(v.x).add_ulp(sq(v.y)).add_ulp(sq(v.z)).sqrt()
    };
    let by = size(su)
        .mul_ulp(Ivl::from(by[0]))
        .add_ulp(size(sv).mul_ulp(Ivl::from(by[1])));
    by.hi.is_finite().then_some(by.hi)
}

/// Points whose hull `pc` over `over` lies in: a NURBS curve's control points, and the ends of a
/// line.
fn corners(pc: &Curve2, over: Extent1d) -> Vec<Point2> {
    match pc {
        Curve2::Nurbs(n) => (n.points().iter())
            .map(|&[x, y]| Point2::new(x, y))
            .collect(),
        _ => vec![pc.point(over.min()), pc.point(over.max())],
    }
}

/// `bound` grown by `by` (mm), on its own basis: an exact pcurve's (no bound) becomes a
/// certified gap of `by`.
fn widened(bound: Option<&Recorded>, by: f64) -> Option<Arc<Recorded>> {
    let grow = |l: Length| Length::from_mm(Ivl::from(l.mm()).add_ulp(Ivl::from(by)).hi);
    let Some(r) = bound else {
        return certified(Length::from_mm(by));
    };
    let with = |c: Cert| Cert {
        bound: grow(c.bound),
        ..c
    };
    let basis = r.basis.map_cert(with);
    Some(Arc::new(Recorded {
        acc: Accuracy::new(grow(r.acc.length()))?,
        basis,
    }))
}

/// A face's surface and its loops' edges and senses.
type FaceUses = (Surface, Vec<Vec<(EdgeId, Sense)>>);

/// The uses [`Draft::exact_loops_kept`] resolved on one face, by edge and whether forward,
/// and the proofs it resolves them under.
#[derive(Debug, Default)]
pub struct KeptUses {
    items: BTreeMap<(EdgeId, bool), Item>,
    proofs: Proofs,
    /// Whether the uses are the pcurves the face holds, as it holds them: the exact writer
    /// has no pcurve for some ([`Draft::kept_uses`]).
    held: bool,
}

impl KeptUses {
    /// None kept, resolved under [`Proofs::Prove`].
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// None kept, resolved under `proofs`: a near form's gap ([`Standing::Near`], whose
    /// distance the writer measures) takes the pin's sampled
    /// measure where `proofs` samples and it is well within the reach (bound site
    /// `PcurveEdgeGap`, as [`Draft::fitted_loops`] measures under its proofs); every other
    /// use is resolved as [`KeptUses::new`]'s.
    #[must_use]
    pub fn under(proofs: Proofs) -> Self {
        Self {
            items: BTreeMap::new(),
            proofs,
            held: false,
        }
    }

    /// Takes out what is kept of `edge`'s uses: its curve, interval or ends changed.
    #[must_use]
    pub fn take(&mut self, edge: EdgeId) -> Self {
        Self {
            items: [true, false]
                .into_iter()
                .filter_map(|forward| self.items.remove_entry(&(edge, forward)))
                .collect(),
            proofs: self.proofs,
            held: self.held,
        }
    }

    /// Drops what is kept of `edge`'s uses: its curve, interval or ends changed, or it is
    /// gone.
    pub fn forget(&mut self, edge: EdgeId) {
        for forward in [true, false] {
            self.items.remove(&(edge, forward));
        }
    }

    /// Keeps `uses` again, in place of what is kept of those uses now: the change they were
    /// taken out for was undone.
    pub fn put_back(&mut self, uses: Self) {
        self.items.extend(uses.items);
    }
}

/// A use as the writer resolved it.
#[derive(Debug, Clone)]
struct Item {
    edge: EdgeId,
    sense: Sense,
    kind: Kind,
    /// The 3-D budget of the use's start and of its end: its own reach (the zone, or a
    /// fitted bound past it), its edge's and its vertex's.
    start_budget: f64,
    end_budget: f64,
    /// The vertex the use starts at.
    start_vertex: Option<Corner>,
}

impl Item {
    /// `edge`'s use in `sense` resolved to `kind`, with its ends' budgets.
    fn new(
        edge: &crate::view::Edge<'_, crate::view::Drafting<'_>>,
        sense: Sense,
        kind: Kind,
        zone: f64,
    ) -> Self {
        let own = match &kind {
            Kind::Curve { bound, .. } => reach(bound.as_deref(), zone),
            Kind::Collapsed { .. } => zone,
        } + reach(edge.accuracy(), zone);
        let budget = |v: Option<crate::view::Vertex<'_, crate::view::Drafting<'_>>>| {
            own + v.map_or(0.0, |v| reach(v.accuracy(), zone))
        };
        let (start, end) = match sense {
            Sense::Forward => (edge.start(), edge.end()),
            Sense::Reversed => (edge.end(), edge.start()),
        };
        Self {
            edge: edge.id(),
            sense,
            kind,
            start_budget: budget(start),
            end_budget: budget(end),
            start_vertex: start.map(|v| Corner {
                id: v.id(),
                point: v.point(),
                reach: reach(v.accuracy(), zone),
                zone,
            }),
        }
    }
}

#[derive(Debug, Clone)]
enum Kind {
    /// An edge with a curve: its pcurve as `pcurve_of` gives it, in the base window, or
    /// (`projected`) as `pcurve_of_projection` does, or as the fitting writer fitted it,
    /// with the `bound` it records on the use, and the gap the writer proved of `pc`
    /// ([`UseProof`]) where it proved one.
    Curve {
        pc: Curve2,
        interval: Extent1d,
        projected: bool,
        bound: Option<Arc<Recorded>>,
        proof: Option<Length>,
    },
    /// A collapsed edge; `pole` is the axis the pole's line runs along in uv, when its
    /// vertex is a pole of the surface, and `bound` what a given use there still owes.
    Collapsed {
        pole: Option<ParamAxis>,
        bound: Option<Arc<Recorded>>,
    },
}

/// The writer's refusal for a pcurve cause on `edge`: a curve near the surface ([`is_near`]) with
/// no exact pcurve needs a fitted one; one farther leaves it.
fn refusal(edge: EdgeId, cause: PcurveError, near: bool) -> PcurveWriteError {
    match cause {
        PcurveError::NoClosedForm { .. } | PcurveError::Inexact { .. } => {
            PcurveWriteError::NeedsFit { edge }
        }
        PcurveError::NotOnSurface { .. } if near => PcurveWriteError::NeedsFit { edge },
        PcurveError::NotOnSurface { at, miss } => PcurveWriteError::OffSurface { edge, at, miss },
        PcurveError::CrossesPole { at } => PcurveWriteError::CrossesPole { edge, at },
        cause => PcurveWriteError::Pcurve { edge, cause },
    }
}

/// [`refusal`] where the caller gives no budget: a gap not proved within [`NEAR_WORK`] is not near.
fn refusal_alone(
    edge: EdgeId,
    cause: PcurveError,
    of: (&Curve, &Surface, Extent1d),
    reach: (Option<&Recorded>, f64),
) -> PcurveWriteError {
    let mut budget = Budget::new(NEAR_WORK);
    let near = is_near(&cause, of, reach, &mut budget, &Stop::new());
    refusal(edge, cause, near.unwrap_or(false))
}

/// The most points [`is_near`]'s search evaluates; a conic's series on an analytic surface takes a
/// few dozen.
const NEAR_WORK: u64 = 4096;

/// Whether `cause` is a curve off `surface` by no more than its edge's reach `re`.
///
/// The miss is a rounded sample's. A circle or an ellipse whose edge has no record of its own
/// (`own`) and whose gap is within the reach by less than a coordinate rounds may read past it, by
/// no more than [`standing_rounding`]: it is near where its gap is proved within `re` all along
/// `over` (row PF10536). A record states what its edge is allowed, and no rounding is added to it.
///
/// The search is charged to `budget`, at most [`NEAR_WORK`] of it; ended by that ceiling alone, the
/// miss stands.
///
/// perf: one gap search, only for a miss that close to the reach.
///
/// # Errors
///
/// [`FitCause::Stopped`] and [`FitCause::Exhausted`] where `stop` or `budget` ended the search.
fn is_near(
    cause: &PcurveError,
    (curve, surface, over): (&Curve, &Surface, Extent1d),
    (own, re): (Option<&Recorded>, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, FitCause> {
    let PcurveError::NotOnSurface { miss, .. } = *cause else {
        return Ok(false);
    };
    if miss <= re {
        return Ok(true);
    }
    let asked = own.is_none()
        && matches!(curve, Curve::Circle(_) | Curve::Ellipse(_))
        && miss <= re + standing_rounding(curve, surface, over);
    if !asked {
        return Ok(false);
    }
    stop.check().map_err(|_| FitCause::Stopped)?;
    let left = budget.remaining();
    let mut work = Budget::new(left.min(NEAR_WORK));
    let gap = curve_surface_gap(curve, &over, surface, Aim::Against(re), &mut work, stop);
    let spent = work.remaining() == 0;
    match gap {
        Err(GapError::Undecided {
            why: Short::Exhausted(_),
            ..
        }) if spent && left <= NEAR_WORK => {
            budget.record(work.used());
            Err(FitCause::Exhausted(Exhausted {
                limit: budget.limit(),
            }))
        }
        gap => {
            // The charge the ceiling refused was not worked off.
            budget.record(work.used().min(work.limit()));
            match gap {
                Ok(gap) => Ok(gap.exceeds(re) == Some(false)),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => Err(FitCause::Stopped),
                Err(_) => Ok(false),
            }
        }
    }
}

/// Whether the image on `surface` of the whole of `pc` over `over` is proved within `allowed` (mm)
/// of `p`, by halving until each piece's box is. `false` where a point of it is past that, where the
/// farthest stands too near it to tell (a thousandth of it), and where the surface has no box. Each
/// box is paid from `budget`, and `stop` asked, before it is made.
///
/// # Errors
///
/// [`GapError::Undecided`] where `budget` ends or `stop` is set first.
fn image_within(
    surface: &Surface,
    (pc, over): (&Curve2, Extent1d),
    (p, allowed): (Point3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GapError> {
    const TOO_NEAR: f64 = 1.0 / 1024.0;
    let open = |why: Short| match Bracket::new(0.0, f64::INFINITY) {
        Some(reached) => GapError::Undecided { reached, why },
        None => GapError::NotFinite,
    };
    let mut off = |a: f64, b: f64| -> Result<Option<Ivl>, GapError> {
        if stop.is_set() {
            return Err(open(Short::Stopped));
        }
        budget.charge(1).map_err(|e| open(Short::Exhausted(e)))?;
        let uv = pc.point_over(Ivl::new(a, b));
        // A line's coordinate that is constant is exact: rounded outward, one on a net's side would
        // be taken past the net, where its control points do not bound it.
        let exact = |o: f64, d: f64, x: Ivl| if d == 0.0 { Ivl::from(o) } else { x };
        let (x, y) = match pc {
            Curve2::Line(l) => (
                exact(l.origin().x, l.direction().x, uv.x),
                exact(l.origin().y, l.direction().y, uv.y),
            ),
            _ => (uv.x, uv.y),
        };
        let held = Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi);
        Ok(held.and_then(|uv| surface.box_over(uv)).map(|e| {
            let (lo, hi) = (e.min(), e.max());
            let x = Ivl::new(lo.x, hi.x) - Ivl::from(p.x);
            let y = Ivl::new(lo.y, hi.y) - Ivl::from(p.y);
            let z = Ivl::new(lo.z, hi.z) - Ivl::from(p.z);
            (x * x + y * y + z * z).sqrt()
        }))
    };
    let mut todo = vec![(over.min(), over.max())];
    while let Some((a, b)) = todo.pop() {
        let whole = off(a, b)?;
        if whole.is_some_and(|d| d.hi <= allowed) {
            continue;
        }
        let mid = a + 0.5 * (b - a);
        let Some(at) = off(mid, mid)? else {
            return Ok(false);
        };
        let near = whole.is_some_and(|d| d.hi - at.lo <= TOO_NEAR * allowed);
        let past = !at.lo.is_finite() || at.lo > allowed;
        let unhalved = mid <= a || b <= mid;
        if past || near || unhalved {
            return Ok(false);
        }
        todo.push((mid, b));
        todo.push((a, mid));
    }
    Ok(true)
}

/// The certified gap of a projected pcurve from its edge's curve, to `width`; a search
/// ended by the budget or the precision floor gives the bracket it reached, which is still
/// certified, while a stop or a bracket with no finite upper end is the error.
pub(crate) fn certified_gap(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: &Extent1d,
    width: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, GapError> {
    match pcurve_edge_gap(surface, pc, curve, over, Aim::Width(width), budget, stop) {
        Err(GapError::Undecided {
            reached,
            why: Short::Exhausted(_) | Short::Precision,
        }) if reached.upper().is_finite() => Ok(reached),
        r => r,
    }
}

/// How far a pcurve's edge curve stands off it over the whole use, certified, where that is
/// more than rounding ([`Standing::Near`]). A line or conic on an analytic surface is
/// searched to a thousandth of the zone. One with a spline in it is first proved within the
/// zone, which is all the writer's test asks; where that bracket is wider than a sixty-fourth
/// of the zone it is then searched to that width, and the two brackets' common part is the
/// answer (each holds the gap). The answer is the bracket's upper end, so what is recorded is
/// the gap measured as far as the searches reach. A search stopped as soon as the gap is
/// proved within the zone left its bracket's upper end anywhere up to the zone, and that was
/// recorded: the check takes a use's record as a floor on its trim's reach (`scx_check`
/// `gaps::trim_bound`, row PF2744), so an unmeasured record held a band at a width the gap
/// never had (26766's shell, E18 on F10: recorded 9.78e-6, the gap 2.2e-6; row PF2795). The
/// narrow search alone, in place of the first, ran out of work on a use the first proves
/// (`cov-shell-plate-with-a-hole-through-its-arc-side`'s edge e4 on face 7, its bracket left
/// at [4.2e-6, 1.95e-5] against a zone of 1e-5), so it only narrows a proved answer.
///
/// # Errors
///
/// [`PcurveWriteError::PastReach`] for a gap past the edge's reach `re`, or whose search ended
/// before either answer, and
/// [`PcurveWriteError::Gap`] for one with no bound.
fn standing_off(
    edge: EdgeId,
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    interval: Extent1d,
    zone: f64,
    re: f64,
) -> Result<Length, PcurveWriteError> {
    standing_off_bracket(edge, surface, pc, curve, interval, zone, re)
        .map(|gap| Length::from_mm(gap.upper()))
}

/// [`standing_off`]'s search, giving the bracket it took. A narrow bracket whose lower end is
/// within `re` is taken whole even where its upper end is past `re` (the gap is recorded as
/// that upper end, all the search can prove of it); a caller that must hold the gap within a
/// reach reads the bracket, never its upper end as the gap itself.
///
/// # Errors
///
/// As [`standing_off`].
fn standing_off_bracket(
    edge: EdgeId,
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    interval: Extent1d,
    zone: f64,
    re: f64,
) -> Result<Bracket, PcurveWriteError> {
    let spline = matches!(curve, Curve::Nurbs(_))
        || matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_));
    let read = |got: Result<Bracket, GapError>| match got {
        Ok(gap) | Err(GapError::Undecided { reached: gap, .. }) => Ok(gap),
        Err(cause) => Err(PcurveWriteError::Gap { edge, cause }),
    };
    let search = |aim| {
        let (mut budget, stop) = (gap_budget(surface, pc, curve, &interval), Stop::new());
        read(pcurve_edge_gap(
            surface,
            pc,
            curve,
            &interval,
            aim,
            &mut budget,
            &stop,
        ))
    };
    let fine = zone / 64.0;
    // A surface held by its definition is read through its net, so no bracket of its gap is
    // narrower than the net's recorded bound on either side. Where that is past the width asked
    // for, `pcurve_edge_gap` asks the width of the net's own gap, so a straddling bracket ends
    // at most `fine` plus twice the bound wide (row PF1648; asking that sum here as well
    // widened it twice, row PF2504), and only a gap proved within the reach is taken: the
    // wider bracket lets nothing further off through. A surface whose gap is read by its own
    // formula (`Procedural::gap_by_definition`, row PF1756) is held to no net's bound.
    // A net that states an estimate is proved first, along the pcurve (row PF7877).
    if let Surface::Procedural(p) = surface
        && p.exact_net().is_none()
        && !p.gap_by_definition()
        && let bound =
            pcurve_net_proof(surface, pc, &interval).map_or_else(|| p.bound(), |(b, _)| b)
        && 2.0 * bound > fine
    {
        let reach = zone.max(re);
        let mut gap = search(Aim::Decide {
            allowance: zone,
            width: fine,
        })?;
        // The widest bracket a search to `fine` ends at through the net, rounded as
        // `pcurve_edge_gap` widens the aim.
        let ends_at = round_up(fine + round_up(2.0 * bound));
        if gap.upper() > reach && gap.lower() <= reach && gap.width() > ends_at {
            gap = search(Aim::Width(fine))?;
        }
        return if gap.upper() <= reach {
            Ok(gap)
        } else {
            Err(PcurveWriteError::PastReach { edge, gap })
        };
    }
    if !spline {
        let gap = search(Aim::Width(zone * EXACT_SHARE))?;
        return if gap.upper() <= zone || (gap.lower() <= re && gap.width() <= fine) {
            Ok(gap)
        } else {
            Err(PcurveWriteError::PastReach { edge, gap })
        };
    }
    // perf: a second search of a spline's gap, to `fine`, wherever the first left a bracket
    // wider than that (PF2795; it was run only where the first straddled the reach). Read by
    // the definition's formula, the first search is carried on to `fine`, not started again
    // (row PF4074): on one budget of `work`, as the second search alone had, it ends where
    // that one ends. A first search short of its aim is followed by a fresh second, as before.
    let wide = |g: Bracket| g.width() > fine;
    let (mut gap, narrow) = {
        let (mut budget, stop) = (gap_budget(surface, pc, curve, &interval), Stop::new());
        let both = (Aim::Against(zone), Aim::Width(fine));
        let once = pcurve_edge_gap_then(
            surface,
            pc,
            curve,
            &interval,
            both,
            wide,
            &mut budget,
            &stop,
        );
        if let Some((first, then)) = once {
            let carried = first.is_ok();
            let gap = read(first)?;
            let narrow = match then {
                Some(t) => Some(read(t)?),
                None if !carried && wide(gap) => Some(search(Aim::Width(fine))?),
                None => None,
            };
            (gap, narrow)
        } else {
            let gap = search(Aim::Against(zone))?;
            let narrow = if wide(gap) {
                Some(search(Aim::Width(fine))?)
            } else {
                None
            };
            (gap, narrow)
        }
    };
    if let Some(narrow) = narrow
        && let Some(both) = Bracket::new(
            gap.lower().max(narrow.lower()),
            gap.upper().min(narrow.upper()),
        )
    {
        gap = both;
    }
    if gap.upper() <= zone || (gap.lower() <= re && gap.width() <= fine) {
        Ok(gap)
    } else {
        Err(PcurveWriteError::PastReach { edge, gap })
    }
}

/// The record of a use whose edge's curve stands off its pcurve by more than rounding: the
/// sample site [`BoundSite::PcurveEdgeGap`](scx_num::cert::BoundSite::PcurveEdgeGap)
/// ([`pcurve_gap_under`], row PF3758), shared with the Blend's insert (row PF3744).
///
/// - Prove arm: [`standing_off`], its certified gap, recorded [`certified`].
/// - Sampled arm, under [`Proofs::Sample`] only: the pin's trim with "Certify geometry" off
///   (`solidcore::topology::edgeuse::p3::sampled_trim_raise_distance`): a use whose largest
///   distance seen at the pin's samples, twice over, is within its reach (the zone or the
///   edge's, the wider) records that twice, at least the fine width of an exact use (a
///   thousandth of the zone), with the stamp's basis, `Deferred { PcurveEdgeGap }`. Any
///   other use is searched as under Prove, so a [`PcurveWriteError::PastReach`] refusal is
///   always proved. The imprint writer reaches it with its caller's proofs
///   ([`Draft::fitted_loops`] and its kin), as do [`Draft::exact_loops_under`] (the Boolean's
///   merged faces, row PF4837) and [`KeptUses::under`]; the other exact writers
///   ([`Draft::exact_loops`] and its kin) have no proofs and prove.
///
/// [`Proofs::Defer`] and [`Proofs::Prove`] run the Prove arm, as before.
///
/// # Errors
///
/// As [`standing_off`], where the Prove arm runs.
fn standing_off_under(
    proofs: Proofs,
    (edge, surface, pc, curve, interval): (EdgeId, &Surface, &Curve2, &Curve, Extent1d),
    zone: f64,
    re: f64,
) -> Result<Option<Arc<Recorded>>, PcurveWriteError> {
    let reach = Length::from_mm(zone.max(re));
    let est = pcurve_gap_under(
        proofs,
        (surface, pc, curve, &interval),
        reach,
        || {
            Ok::<_, core::convert::Infallible>(standing_off(
                edge, surface, pc, curve, interval, zone, re,
            ))
        },
        // at least the fine width of an exact use, a thousandth of the zone, as the Blend's
        // insert states it (`Insert::gap_between`): a use seen on its curve at every sample
        // still records a width
        |twice| Ok(twice.max(Length::from_mm(zone * EXACT_SHARE))),
    );
    let Ok(est) = est;
    let (gap, stamp) = est.into_parts();
    let gap = gap?;
    Ok(match stamp.into_basis() {
        Some(basis) => Accuracy::new(gap).map(|acc| Arc::new(Recorded { acc, basis })),
        None => certified(gap),
    })
}

/// The budget of a use's gap search: the points it evaluates at most ([`gap_work`]), and what
/// the face's net is to be proved by first where it states an estimate
/// ([`pcurve_net_proof`], row PF7877), which the search is charged too.
pub(crate) fn gap_budget(surface: &Surface, pc: &Curve2, curve: &Curve, over: &Extent1d) -> Budget {
    let proof = pcurve_net_proof(surface, pc, over).map_or(0, |(_, work)| work);
    Budget::new(gap_work(pc, curve).saturating_add(proof))
}

/// The points a use's gap search ([`pcurve_edge_gap`]) evaluates at most.
#[must_use]
pub fn gap_work(pc: &Curve2, curve: &Curve) -> u64 {
    /// Points evaluated at most, besides `PER_KNOT`. Over the corpora the median search takes
    /// 29 and the longest 1028, a spline's as well: its spans are bounded in closed form. A
    /// search that runs out gives no bound.
    const WORK: u64 = 4096;
    /// And as many for each knot of the edge and its pcurve: a search reads every span (four
    /// points, or one closed bound) before it can bound anything, and a traced edge may have
    /// tens of thousands.
    const PER_KNOT: u64 = 8;
    let knots = match curve {
        Curve::Nurbs(n) => n.knots().len(),
        _ => 0,
    } + match pc {
        Curve2::Nurbs(n) => n.knots().len(),
        _ => 0,
    };
    WORK.saturating_add(PER_KNOT.saturating_mul(knots as u64))
}

/// How a spline edge stands to a pcurve that meets it to rounding at
/// the samples of [`Standing::Exact`], between them ([`between_samples`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Between {
    /// Within a thousandth of the zone of it everywhere, the width a line or conic's own gap
    /// is searched to: proved within this distance. It is a gap all the same where it is past
    /// rounding, and the use records it (01 §2.1).
    Exact(Length),
    /// Proved within this distance of it.
    Within(Length),
    /// Proved farther from it than the reach at some point.
    Off(Bracket),
    /// Neither: the search ended first.
    Undecided,
    /// Not looked at here: a line or a conic, which the writer's own rule bounds where it
    /// makes the form ([`Standing::Exact`]: the module's sinusoidal miss on an analytic
    /// surface, the proved iso of a NURBS one). It proves nothing by itself.
    NotHere,
}

/// Whether `curve` stays within `reach` of `pc`'s image on `surface` over all of `over`,
/// for a pcurve found on it at samples alone (research 91, row 1). Nine samples say nothing
/// of a spline between them, which has as many freedoms as control points. A spline on a
/// plane is bounded by its control points, on any other surface, a NURBS or procedural one
/// too, by [`pcurve_edge_gap`]. A curve that is no spline is [`Between::NotHere`].
#[must_use]
pub fn between_samples(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    zone: Length,
    reach: Length,
) -> Between {
    standing(surface, pc, curve, over, zone, reach, Narrow::First)
}

/// [`between_samples`] for a caller that reads only whether the curve is within `reach`
/// ([`Between::Exact`] and [`Between::Within`] alike do the same for it): where it can, one
/// search decides `reach` itself and never narrows the gap first to a thousandth of the zone.
///
/// It is never weaker than [`between_samples`]. It narrows to the reach alone where `reach` is
/// at least `zone` and [`pcurve_edge_gap`] does not read the gap through a NURBS net
/// ([`GapRoute::Search`] or [`GapRoute::Analytic`], row PF2299); through a net
/// ([`GapRoute::Net`]) the allowance chooses the first cuts of a traced edge and narrows a
/// composed bound, so it is [`between_samples`] there.
///
/// [`between_samples`] stops at the first step that meets `Decide { fine, w }` (`fine = zone /
/// 1024`, `w = zone / 64`), and this stops at the first that meets `Decide { reach, w }`. On a
/// search route, [`pcurve_edge_gap`]'s steps (the points and pieces it cuts, in order, on the
/// same budget) do not depend on the aim, and the aim only says when to stop; the plane's
/// closed form is one more step that does not read the allowance. Where the first meets with a
/// lower end past `fine`, not past `reach`, and an upper end past `reach`,
/// [`between_samples`] runs its second search, which is this one. Any other bracket that meets
/// the first meets the second: an upper end within `fine` is within `reach`, a lower end past
/// `fine` and not meeting the second is the case above, a width within `w` is the same width.
/// So this stops no later, on a bracket that meets the first search's aim, or earlier on one
/// within `reach` (it proves more). It stops on a straddling width `w` only where the first
/// search does too (`fine + w` is below `reach`), and that is the second search again. A
/// budget that runs out does so at the same step.
///
/// A cylinder moved away from its chart has a separate first pass. It reads the same
/// controls and spans for both aims and charges the same work, even if it cannot prove the
/// gap. Its bracket is independent of the aim, as for the plane above.
///
/// On its own analytic surface a chart pcurve's closed form comes first, and it reads the aim's
/// reach as the bound under which a span is not halved further (a few halvings at most). A
/// span halved for `reach` is halved for `fine`, which is smaller, so the pieces it bounds
/// are a subset of the ones bounded for `fine`, and it fails (a bound not finite) only where
/// that one does. A piece it leaves whole is either within `reach` or at the halving limit,
/// where the pass for `fine` keeps it too. So where the pass for `fine` ends within `reach`,
/// the pass for `reach` does as well, and this decides within `reach` up front. Where the pass
/// for `reach` ends within `reach` and the one for `fine` does not, this proves more. Where
/// neither meets its aim, neither charges the budget and both go on to the same search. The
/// projected spline's closed form on a plane applies to a spline pcurve, never to a chart one,
/// so it is never the one passed over.
///
/// What [`between_samples`] decides ([`Between::Exact`], [`Between::Within`],
/// [`Between::Off`]) this decides alike, and it may decide more.
#[must_use]
pub fn within_reach(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    zone: Length,
    reach: Length,
) -> Between {
    let width = zone.mm() / 64.0;
    let route = pcurve_gap_route(surface, pc, curve, &over, Aim::Width(width));
    let alone = reach >= zone && matches!(route, Ok(GapRoute::Search | GapRoute::Analytic));
    let narrow = if alone { Narrow::Reach } else { Narrow::First };
    standing(surface, pc, curve, over, zone, reach, narrow)
}

/// How far [`standing`]'s search narrows the gap before it decides against the reach.
#[derive(Clone, Copy)]
enum Narrow {
    /// To the fine distance first, so that [`Between::Exact`] is told from
    /// [`Between::Within`].
    First,
    /// Not at all: straight to the reach.
    Reach,
}

fn standing(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    zone: Length,
    reach: Length,
    narrow: Narrow,
) -> Between {
    if !matches!(curve, Curve::Nurbs(_)) {
        return Between::NotHere;
    }
    searched(surface, pc, curve, over, zone, reach, narrow)
}

/// [`between_samples`] for a line or conic edge whose pcurve is not its own form: another
/// face's section the edge was made from, which this face's own section meets only within
/// the resolution (a blend's Join between two rounds whose sections differ, row `PF2725`).
/// The writer's rule that bounds a form where it is made says nothing of such a pair, so
/// the gap is searched as a spline's is.
#[must_use]
pub fn between_sections(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    zone: Length,
    reach: Length,
) -> Between {
    searched(surface, pc, curve, over, zone, reach, Narrow::First)
}

/// [`standing`]'s search, for any curve.
fn searched(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    zone: Length,
    reach: Length,
    narrow: Narrow,
) -> Between {
    let (zone, reach) = (zone.mm(), reach.mm());
    let fine = zone * EXACT_SHARE;
    let judge = |upper: f64| {
        if upper <= fine {
            Some(Between::Exact(Length::from_mm(upper)))
        } else if upper <= reach {
            Some(Between::Within(Length::from_mm(upper)))
        } else {
            None
        }
    };
    if let Surface::Plane(plane) = surface
        && let Some(found) = spline_off_plane(curve, pc, plane, over).and_then(|d| judge(d.mm()))
    {
        return found;
    }
    let search = |aim| {
        let (mut budget, stop) = (gap_budget(surface, pc, curve, &over), Stop::new());
        match pcurve_edge_gap(surface, pc, curve, &over, aim, &mut budget, &stop) {
            Ok(gap) | Err(GapError::Undecided { reached: gap, .. }) => Some(gap),
            Err(_) => None,
        }
    };
    let width = zone / 64.0;
    let mut gap = search(Aim::Decide {
        allowance: match narrow {
            Narrow::First => fine,
            Narrow::Reach => reach,
        },
        width,
    });
    // a search that finds it past the fine distance ends there, its upper end anywhere
    if matches!(narrow, Narrow::First)
        && gap.is_some_and(|g| g.lower() > fine && g.lower() <= reach && g.upper() > reach)
    {
        gap = search(Aim::Decide {
            allowance: reach,
            width,
        })
        .or(gap);
    }
    match gap {
        Some(gap) => match judge(gap.upper()) {
            Some(found) => found,
            None if gap.lower() > reach => Between::Off(gap),
            None => Between::Undecided,
        },
        None => Between::Undecided,
    }
}

/// The record of a use whose curve is on its pcurve at the samples ([`between_samples`]).
///
/// # Errors
///
/// [`PcurveWriteError::PastReach`] for a curve proved past the edge's reach `re` between them.
fn between_bound(
    edge: EdgeId,
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    interval: Extent1d,
    zone: f64,
    re: f64,
) -> Result<Option<Arc<Recorded>>, PcurveWriteError> {
    let [zone, reach] = [zone, re].map(Length::from_mm);
    match between_samples(surface, pc, curve, interval, zone, reach) {
        // proved to the fine width, not to rounding: a gap past rounding is the use's, or the
        // volume leaks through it (01 §2.1, row PF7143)
        Between::Exact(gap) => {
            let rounding = standing_rounding(curve, surface, interval);
            Ok((gap.mm() > ROUNDINGS * rounding)
                .then(|| certified(gap))
                .flatten())
        }
        found => between_record(found, edge, reach),
    }
}

/// The record of a use found so between its samples.
fn between_record(
    found: Between,
    edge: EdgeId,
    reach: Length,
) -> Result<Option<Arc<Recorded>>, PcurveWriteError> {
    match found {
        // a line or conic's form is bounded where it was made, and a caller's is on its curve at
        // the samples to rounding
        Between::Exact(_) | Between::NotHere => Ok(None),
        Between::Within(gap) => Ok(certified(gap)),
        Between::Off(gap) => Err(PcurveWriteError::PastReach { edge, gap }),
        Between::Undecided => Ok(undecided(reach)),
    }
}

/// What [`between_bound_under`]'s arms give: the Prove arm's record, or the gap the sampled
/// arm states.
enum ExactGap {
    /// [`between_bound`]'s record.
    Proved(Option<Arc<Recorded>>),
    /// Twice the largest distance seen, at least the fine width of an exact use.
    Seen(Length),
}

/// The record of an exact form's use whose curve is on its pcurve at the samples: the sample
/// site [`BoundSite::PcurveEdgeGap`](scx_num::cert::BoundSite::PcurveEdgeGap)
/// ([`pcurve_gap_under`], rows PF3758, PF4844), as [`standing_off_under`] takes it for a use
/// standing off.
///
/// - Prove arm: [`between_bound`], the gap searched between the samples.
/// - Sampled arm, under [`Proofs::Sample`] only: the pin's trim with "Certify geometry" off
///   (`solidcore::topology::edgeuse::p3::sampled_trim_raise_distance`): a use whose largest
///   distance seen at the pin's samples, twice over, is within the edge's reach records that
///   twice, at least the fine width of an exact use (a thousandth of the zone), with the
///   stamp's basis, `Deferred { PcurveEdgeGap }`. The pin searches no trim with the setting
///   off. Any other use is searched as under Prove, so a [`PcurveWriteError::PastReach`]
///   refusal is always proved. Row PF4844: a rod less two coils spent half its Booleans
///   here, the coils' walls' rims searched through the screw's enclosures.
///
/// [`Proofs::Defer`] and [`Proofs::Prove`] run the Prove arm, as before.
///
/// # Errors
///
/// As [`between_bound`], where the Prove arm runs.
fn between_bound_under(
    proofs: Proofs,
    (edge, surface, pc, curve, interval): (EdgeId, &Surface, &Curve2, &Curve, Extent1d),
    zone: f64,
    re: f64,
) -> Result<Option<Arc<Recorded>>, PcurveWriteError> {
    let est = pcurve_gap_under(
        proofs,
        (surface, pc, curve, &interval),
        Length::from_mm(re),
        || {
            Ok::<_, core::convert::Infallible>(
                between_bound(edge, surface, pc, curve, interval, zone, re).map(ExactGap::Proved),
            )
        },
        |twice| {
            Ok(ExactGap::Seen(
                twice.max(Length::from_mm(zone * EXACT_SHARE)),
            ))
        },
    );
    let Ok(est) = est;
    let (gap, stamp) = est.into_parts();
    Ok(match gap? {
        ExactGap::Proved(r) => r,
        ExactGap::Seen(gap) => {
            let basis = stamp.into_basis().unwrap_or(Basis::Deferred {
                owed: Owed::PcurveEdgeGap,
            });
            Accuracy::new(gap).map(|acc| Arc::new(Recorded { acc, basis }))
        }
    })
}

/// The record of a use whose curve was seen within `reach` of its pcurve at samples and
/// proved neither there nor off it between them ([`Between::Undecided`]).
#[must_use]
pub fn undecided(reach: Length) -> Option<Arc<Recorded>> {
    let basis = Basis::Sampled {
        owed: Owed::CurveOnSurface,
    };
    Accuracy::new(reach).map(|acc| Arc::new(Recorded { acc, basis }))
}

/// A use's record of a certified gap.
fn certified(gap: Length) -> Option<Arc<Recorded>> {
    let cert = crate::use_proof::certificate(gap);
    Accuracy::new(cert.bound).map(|acc| {
        Arc::new(Recorded {
            acc,
            basis: Basis::Certified(cert),
        })
    })
}

/// The record `found` for an exact form's use, or a kept trim's on an offset face, or, where
/// its gap is not proved within the edge's reach, the record its caller gave the use, where that covers the proved upper end of
/// the gap (whatever its basis: the search is what holds it). A caller that raised a use to the
/// gap a [`PcurveWriteError::PastReach`] named gives it back so, and the use is written with the
/// wider bound it states (PF7470: a saved trim along a side of an offset face, whose gap is
/// read through the offset's net, at best twice the net's bound wide).
fn within_given(
    found: Result<Option<Arc<Recorded>>, PcurveWriteError>,
    given: Option<&Given>,
) -> Result<Option<Arc<Recorded>>, PcurveWriteError> {
    match found {
        Err(PcurveWriteError::PastReach { edge, gap }) => given
            .and_then(|g| g.bound.as_ref())
            .filter(|r| r.acc.length().mm() >= gap.upper())
            .map(|r| Some(Arc::clone(r)))
            .ok_or(PcurveWriteError::PastReach { edge, gap }),
        found => found,
    }
}

/// The record of a given pcurve of a curve edge: its own, or where it has none and the curve
/// stands off it by more than rounding, its gap ([`standing_off`]). An edge recorded on one
/// of its faces only leaks more volume than one recorded on neither.
///
/// A given pcurve is the face's own trim, read as the file has it. The pin keeps it unmeasured
/// and holds the edge to its tube: every point of the curve within the edge's tolerance plus
/// the face's (its validity doc section 5.2, Edge test 13). So its reach here is the edge's
/// `re` plus `face`, the face's own tolerance (the zone where its caller states none,
/// [`Draft::fitted_loops_in_face`]): a trim whose image stands off the curve past the edge's
/// own reach but inside that tube is taken, with its certified gap as its bound.
///
/// Under [`Proofs::Defer`] (the fitting writer's, [`Draft::fitted_loops`]) a trim whose curve is
/// seen at most `s` from it ([`pcurve_seen_gap`]), with `2 s` within that same tube, states `2 s` recorded
/// `Deferred { PcurveEdgeGap }` and skips the search, as the pin's Certify Geometry off mode
/// leaves twice the sampled distance (`sampled_trim_raise_distance`, #27716). A trim seen
/// nearer the tube, or off it, is searched as under Prove, so a `PastReach` refusal is
/// always proved.
#[allow(clippy::too_many_arguments)]
fn given_bound(
    g: &Given,
    surface: &Surface,
    curve: &Curve,
    interval: Extent1d,
    (zone, face): (f64, f64),
    re: f64,
    proofs: Proofs,
) -> Result<Option<Arc<Recorded>>, PcurveWriteError> {
    if g.bound.is_some() {
        return Ok(g.bound.clone());
    }
    let tube = re + face;
    if proofs.defers()
        && let Some(seen) = pcurve_seen_gap(surface, &g.pcurve, curve, &interval).map(Length::mm)
        && 2.0 * seen <= tube
    {
        return Ok(Accuracy::new(Length::from_mm(2.0 * seen)).map(|acc| {
            Arc::new(Recorded {
                acc,
                basis: Basis::Deferred {
                    owed: Owed::PcurveEdgeGap,
                },
            })
        }));
    }
    match standing_of(&g.pcurve, curve, surface, interval) {
        // A line's or conic's miss from a caller's pcurve is held by the samples only where the
        // pcurve's image is known to be of the curve's kind. Any other (a spline, one on a net, a
        // row of an extruded spline, a line wound round a cylinder) may leave it between them, and
        // no rule bounds it where it was made: searched as a spline edge's is (row PF6835).
        // perf: one gap search per such use given with no bound, a second where the first finds a gap
        Standing::Exact
            if !matches!(curve, Curve::Nurbs(_)) && !lifts_in_kind(&g.pcurve, curve, surface) =>
        {
            let [z, reach] = [zone, tube].map(Length::from_mm);
            let found = searched(surface, &g.pcurve, curve, interval, z, reach, Narrow::First);
            // that search stops at a width past the share of the zone below which a gap is none:
            // one it only bounds so is read to that share, and the lesser recorded
            let found = match found {
                Between::Within(gap) => {
                    let fine = zone * EXACT_SHARE;
                    match lift_gap((surface, &g.pcurve, curve, interval), 0.5 * fine) {
                        Some(near) if near.mm() <= fine => Between::Exact(near),
                        Some(near) => Between::Within(Length::from_mm(near.mm().min(gap.mm()))),
                        None => found,
                    }
                }
                _ => found,
            };
            between_record(found, g.edge, reach)
        }
        Standing::Exact => between_bound(g.edge, surface, &g.pcurve, curve, interval, zone, tube),
        Standing::Near => standing_off_under(
            proofs,
            (g.edge, surface, &g.pcurve, curve, interval),
            zone,
            tube,
        ),
    }
}

/// The largest gap `|S(p(t)) - C(t)|` that a curve's image through `surface`'s own chart
/// leaves for a curve standing at most `off` from it (`QK3c`), or `None` for a surface with no
/// such rule. That image is the surface's nearest-point projection (a plane's orthogonal one,
/// a cylinder's, sphere's or torus's radial one), whose gap is the curve's distance from the
/// surface, except a cone's, which keeps the height and so misses along the parallel, `off /
/// cos` of the half-angle (`pcurve_of_projection` gives the same account).
///
/// It is for such an image only ([`is_chart_image`]). [`pcurve_of`]'s other forms (a ruling, a
/// parallel, a tube circle) may also stand off the curve along the surface, which `off` does
/// not see: [`exact_gap`] bounds those by themselves.
#[must_use]
pub fn chart_gap(surface: &Surface, off: Length) -> Option<Length> {
    let factor = match surface {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Torus(_) => 1.0,
        Surface::Cone(c) => fmath::hypot(1.0, c.slope()),
        _ => return None,
    };
    Some(Length::from_mm(off.mm() * factor))
}

/// The bound of an exact form's pcurve of an edge recorded as `edge` (`QK3c`): the edge's
/// accuracy through [`chart_gap`], on the edge's own basis (a certified curve gives a
/// certified [`Claim::PcurveOnSurface`] by the same method, reading the whole body); `None` where the
/// surface has no rule.
fn on_chart_of(surface: &Surface, edge: &Recorded) -> Option<Arc<Recorded>> {
    let bound = chart_gap(surface, edge.acc.length())?;
    let with = |c: Cert| Cert {
        claim: Claim::PcurveOnSurface,
        bound: chart_gap(surface, c.bound).unwrap_or(bound),
        method: c.method,
        reads: Reads::NONE,
    };
    let basis = edge.basis.map_cert(with);
    Some(Arc::new(Recorded {
        acc: Accuracy::new(bound)?,
        basis,
    }))
}

/// A use's surface, pcurve, edge curve and interval.
type Image<'a> = (&'a Surface, &'a Curve2, &'a Curve, Extent1d);

/// The certified gap `|S(p(t)) - C(t)|` of an exact form's pcurve for a curve proved within
/// `off` of the surface: [`chart_gap`]'s where the pcurve is the curve's image through the
/// surface's chart ([`is_chart_image`]), with the rounding that image is held to; the rounding
/// alone where the form is exact by construction ([`exact_throughout`]); else [`lift_gap`]'s.
/// `None` on a surface with no chart, or where no bound is finite.
fn exact_gap(image: Image<'_>, standing: Standing, off: Length, zone: f64) -> Option<Length> {
    let (surface, pc, curve, _) = image;
    let chart = chart_gap(surface, off)?;
    let gap = if is_chart_image(curve, pc, surface) {
        round_up(chart.mm() + standing_rounding(curve, surface, image.3))
    } else if let Some(rounding) = exact_throughout(image, standing, zone) {
        rounding
    } else {
        return lift_gap(image, zone * EXACT_SHARE);
    };
    gap.is_finite().then(|| Length::from_mm(gap))
}

/// How far, at most, the image of an exact form read on its curve at the samples
/// ([`Standing::Exact`]) stands from it anywhere on the use, where the form's construction says
/// so: rounding, and no search is needed. `None` for a form that does not, and where the
/// samples' rounding is itself past a gap ([`EXACT_SHARE`]; coordinates of a kilometre and
/// more), under which a true gap could hide, or is not all the rounding there is
/// ([`rounding_covers_radius`]: a cone all but flat, a thick ring's inside).
///
/// `pc` is the form [`pcurve_standing`] gives `curve` on `surface`. A line's ruling is affine in
/// `t` as the line is, so the miss between them is `P + A t`, longest at an end, and the ends are
/// samples. A conic's own conic on a plane is at the angle `t` or `-t` in its frame, and a
/// circle's parallel or tube circle at `start + t` or `start - t` round the surface, through the
/// arc parameter and back, which undo each other; the other coordinate is fixed. Both go round as
/// fast as the circle, so the miss is `P + A cos t + B sin t`, nowhere twice its longest sample
/// where [`samples_bound_a_turn`] says so. Elsewhere (more than a turn and a third, or parameters
/// so far out that the samples fall together) the form is searched.
///
/// The samples are read to [`standing_rounding`] and hold the miss to as much again, so twice
/// their longest is four roundings. The angle `start + t` adds its own: the sum, the arc's middle
/// and its parameter are rounded to that angle's size, under 8 units of rounding of it in all, an
/// eighth of one [`standing_rounding`] (`gamma_64` of at least the radius) a radian. It is counted
/// apart, and a form whose angle passes 16 is searched: the bound is at most [`ROUNDINGS`].
fn exact_throughout(image: Image<'_>, standing: Standing, zone: f64) -> Option<f64> {
    let (surface, pc, curve, over) = image;
    // The largest angle the form is read at with a phase of its own.
    let angle = match (curve, pc, surface) {
        (Curve::Line(_), Curve2::Line(l), Surface::Cylinder(_) | Surface::Cone(_))
            if l.direction().x == 0.0 =>
        {
            0.0
        }
        (Curve::Circle(_), Curve2::Circle(_), Surface::Plane(_))
        | (Curve::Ellipse(_), Curve2::Ellipse(_), Surface::Plane(_))
            if samples_bound_a_turn(over) =>
        {
            0.0
        }
        (
            Curve::Circle(_),
            Curve2::AngleLine(l),
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_),
        ) if l.rate() == 0.0 && samples_bound_a_turn(over) => {
            l.angle(over.min()).abs().max(l.angle(over.max()).abs())
        }
        _ => return None,
    };
    if !matches!(standing, Standing::Exact) || angle > 16.0 {
        return None;
    }
    let rounding = standing_rounding(curve, surface, over);
    (rounding <= zone * EXACT_SHARE && rounding_covers_radius(surface, rounding))
        .then(|| round_up((4.0 + angle / 4.0) * rounding))
}

/// The certified largest distance of a pcurve's image from its edge's curve over the whole
/// use: at most `width` past the distance itself, or where the search ends sooner (its work, or
/// rounding) the least bound it reached.
///
/// perf: one search per line's or conic's use whose form is neither the chart's image nor exact
/// by construction ([`exact_throughout`]), where the curve is proved near the surface (an import) or its edge
/// records an accuracy.
fn lift_gap((surface, pc, curve, over): Image<'_>, width: f64) -> Option<Length> {
    let (mut budget, stop) = (gap_budget(surface, pc, curve, &over), Stop::new());
    let gap = match pcurve_edge_gap(
        surface,
        pc,
        curve,
        &over,
        Aim::Width(width),
        &mut budget,
        &stop,
    ) {
        Ok(gap) | Err(GapError::Undecided { reached: gap, .. }) => gap.upper(),
        Err(_) => return None,
    };
    gap.is_finite().then(|| Length::from_mm(gap))
}

/// Whether the image stands within `covered` of the curve, to rounding, at nine places of the use.
/// One past it asks for the use's own gap to be searched: a record may be of walls its edge no
/// longer bounds (PF8506). All nine within it prove nothing of a record that is not of this face.
///
/// perf: nine points of the curve and the surface for each chart image of a recorded edge.
fn seen_within((surface, pc, curve, over): Image<'_>, covered: f64) -> bool {
    let most = covered + ROUNDINGS * standing_rounding(curve, surface, over);
    (0..=8).all(|i| {
        let t = over.min() + (over.max() - over.min()) * f64::from(i) / 8.0;
        surface.point(pc.point(t)).distance(curve.point(t)) <= most
    })
}

/// An edge's record where it is proved: no use is asked again against one that is owed a proof, whose
/// uses are left as they are for that.
fn proved_record(edge: &Recorded) -> Option<Length> {
    matches!(edge.basis, Basis::Certified(_)).then(|| edge.acc.length())
}

/// A length and its last two digits' room: a bound and the record it is held against are each rounded up
/// once, and state one distance where they are no farther apart than that.
pub(crate) fn last_digits_past(x: f64) -> f64 {
    round_up(round_up(x))
}

/// The record of a use whose `gap` is a bound that ends just past its edge's record `held`: a search
/// ends up to a 64th of the zone past the gap ([`standing_off_bracket`]) and a closed form its rounding,
/// so a record past the zone may hold the gap all the same. Its accuracy stays `gap`, which its readers
/// measure against; where a closer bound is proved, the certificate states that, for the face's accuracy
/// to tell whether the gap is past the edge's record ([`super::query::face_accuracy`]). `None` where no
/// closer one is proved: the gap may be past the record by all of it (PF13126).
///
/// A rim's image at its feet is as far from it as the wall is, which is what the edge's record bounds
/// ([`image_of_feet_gap`]). Any other is searched against the record.
///
/// perf: for a use that ends so, a closed form or one more search, of at most its own [`gap_budget`]
/// together, taken from `budget`.
fn closer_at_its_edge(
    image: Image<'_>,
    gap: Length,
    held: Length,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Recorded>, FitCause> {
    let (surface, pc, curve, over) = image;
    if gap <= held || held.mm() <= zone || gap.mm() > held.mm() + zone / 64.0 {
        return Ok(None);
    }
    stop.check().map_err(|_| FitCause::Stopped)?;
    let (left, most) = (
        budget.remaining(),
        gap_budget(surface, pc, curve, &over).limit(),
    );
    let mut work = Budget::new(left.min(most));
    let within = |b: f64| b <= last_digits_past(held.mm());
    let feet = image_of_feet_gap(surface, pc, curve, &over, &mut work, stop).filter(|&b| within(b));
    let found = if let Some(b) = feet {
        Ok(Some(b))
    } else {
        let aim = Aim::Decide {
            allowance: held.mm(),
            width: zone * LEAST_SHARE,
        };
        match pcurve_edge_gap(surface, pc, curve, &over, aim, &mut work, stop) {
            Ok(b) => Ok(Some(b.upper()).filter(|&b| within(b))),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => Err(FitCause::Stopped),
            Err(GapError::Undecided {
                why: Short::Exhausted(_),
                ..
            }) if left < most => Err(FitCause::Exhausted(Exhausted {
                limit: budget.limit(),
            })),
            Err(_) => Ok(None),
        }
    };
    budget.record(work.used().min(work.limit()));
    let Some(acc) = Accuracy::new(gap) else {
        return Ok(None);
    };
    let cert = |b: f64| Recorded {
        basis: Basis::Certified(crate::use_proof::certificate(Length::from_mm(b))),
        acc,
    };
    Ok(found?.map(cert))
}

/// The record of an exact form's pcurve of an edge recorded as `edge`: the edge's accuracy
/// through the chart, on the edge's basis ([`on_chart_of`]), where that covers the form's own gap
/// from the curve. For the curve's image through the surface's chart ([`is_chart_image`]) it does by
/// identity where the record is of this face, which its writer answers for: it is searched where a
/// sample stands past the record ([`seen_within`]). For a form exact by construction
/// ([`exact_throughout`]) nothing is searched.
/// Any other form's gap is searched ([`lift_gap`]): a wider one is recorded in its place,
/// [`certified`], and one with no bound owes it ([`undecided`]).
///
/// The record is the edge's own claim, and carries no more rounding than the edge's does: a
/// record is held up to rounding (01 §2.1), which its readers pay (`coincidence_reach_3d` adds
/// it, a use's reach is at least the zone). [`exact_gap`] makes a new certificate of a distance
/// just measured, and states the rounding in it.
///
/// The bound is never less than a gap proved, on any basis: a record of no distance is no
/// licence to keep one. The edge's mark stays on the edge.
fn covering(
    edge: &Recorded,
    image: Image<'_>,
    standing: Standing,
    zone: f64,
    re: f64,
) -> Option<Arc<Recorded>> {
    let (surface, pc, curve, _) = image;
    let record = on_chart_of(surface, edge)?;
    let covered = match record.basis {
        // What is proved, which the record's accuracy may be wider than.
        Basis::Certified(c) | Basis::Unproven(c) => c.bound.mm(),
        Basis::Measured
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Decided { .. }
        | Basis::Several(_) => record.acc.length().mm(),
    };
    let chart = is_chart_image(curve, pc, surface);
    if chart && seen_within(image, covered) || exact_throughout(image, standing, zone).is_some() {
        return Some(record);
    }
    // A sixteenth of it, so that a form well inside is seen to be.
    // perf: no finer than a millionth of the zone: searched to the samples' rounding, a circle's
    // parallel took 490 units on average, and 8 here, for the same bound. A chart image seen past the
    // record is wider than it: there is no such form to see, only its own gap.
    let width = if chart {
        zone * EXACT_SHARE
    } else {
        (covered / 16.0).clamp(zone * LEAST_SHARE, zone * EXACT_SHARE)
    };
    // A cone's chart widens a record. A gap at the edge's own is stated as it is, for
    // [`closer_at_its_edge`] to ask whether it is past that.
    let own = proved_record(edge).filter(|own| own.mm() > zone && record.acc > edge.acc);
    match lift_gap(image, width) {
        Some(gap) if !chart && own.is_some_and(|own| gap.mm() <= own.mm() + zone / 64.0) => {
            certified(gap)
        }
        Some(gap) if gap.mm() <= covered => Some(record),
        Some(gap) => certified(gap),
        None => undecided(Length::from_mm(re)),
    }
}

/// A use's edge, the edge's curve, the use's geometry and its certified bound, as a face
/// was last written: a rewrite to the same bits keeps the bound.
type Bounded = (EdgeId, Curve, UseGeom, Arc<Recorded>);

/// A use [`Draft::write_pcurves_projecting`] gave its curve's projection, with the
/// certified gap its pcurve's image leaves from the curve (mm); its upper end is the use's
/// recorded bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Projected {
    /// The use's edge.
    pub edge: EdgeId,
    /// The gap's certified bracket.
    pub gap: Bracket,
}

/// The share of the zone within which two distances of a circle from a pole are one: above the
/// rounding of a place at a part's size.
pub(crate) const POLE_ROUNDING: f64 = 1e-5;

/// Whether an end of `curve` over `interval` lies within `reach` of a pole of `surface`
/// ([`poles`]).
fn ends_at_pole(surface: &Surface, curve: &Curve, interval: Extent1d, reach: f64) -> bool {
    let ends = [curve.point(interval.min()), curve.point(interval.max())];
    poles(surface)
        .into_iter()
        .flatten()
        .any(|p| ends.iter().any(|e| e.distance(p.point) <= reach))
}

/// Whether the end `p` of a use is at `pole`: its vertex (`held`, the vertex's point and reach)
/// reaches the pole, or, where it has none, `p` is within `zone` of it. The one test of every form
/// a circle beside a pole may take: only such an end may be moved round the pole or onto it, as
/// the collapsed edge at the vertex makes the turn there.
fn held_to_pole(p: Point3, held: Option<(Point3, f64)>, zone: f64, pole: Point3) -> bool {
    let (vertex, reach) = held.unwrap_or((p, zone));
    vertex.distance(pole) <= reach
}

/// The circle on the ball `surface` in a plane as that of its circle `curve`, moved so that it is
/// at a pole where an end of `curve` over `interval` is within `zone` of it and is held to it
/// ([`held_to_pole`]); `None` where no end is, or one is there already, or `curve` or `surface` is
/// of another kind.
fn circle_to_pole(
    curve: &Curve,
    surface: &Surface,
    interval: Extent1d,
    zone: f64,
    held: [Option<(Point3, f64)>; 2],
) -> Option<Circle> {
    let (Curve::Circle(c), Surface::Sphere(ball)) = (curve, surface) else {
        return None;
    };
    let ends = [interval.min(), interval.max()].map(|t| c.point(t));
    let near = |p: Point3| {
        let off = ends
            .iter()
            .zip(held)
            .filter(|&(&e, held)| held_to_pole(e, held, zone, p));
        off.map(|(&e, _)| (e.distance(p), e, p))
            .min_by(|a, b| a.0.total_cmp(&b.0))
    };
    let (off, end, pole) = (ball.poles().into_iter())
        .filter_map(|p| near(p.point))
        .min_by(|a, b| a.0.total_cmp(&b.0))?;
    // through the pole to rounding the circle's own fit ends there; one zone off it to rounding, the
    // check takes the circle through it
    if off <= zone * POLE_ROUNDING || off > zone * (1.0 + POLE_ROUNDING) {
        return None;
    }
    let (z, centre) = (c.frame().z().as_vec(), ball.frame().origin());
    let o = centre + z * (pole - centre).dot(z);
    let (from, to) = (end - c.frame().origin(), pole - o);
    let turn = fmath::atan2(from.cross(to).dot(z), from.dot(to));
    let (x, y) = (c.frame().x().as_vec(), c.frame().y().as_vec());
    let frame = Frame::new(o, z, x * fmath::cos(turn) + y * fmath::sin(turn))?;
    Circle::new(frame, Length::from_mm(to.length()), c.sense()).ok()
}

/// The spline `curve` of the ball `ball` over `interval`, moved on the ball so that each end within
/// `zone` of a pole and held to it ([`held_to_pole`]) is at the pole, and an end that is not stays;
/// `None` where neither end is moved. With the most a point of it over `interval` is moved by at one
/// parameter, where that is bounded ([`most_moved`]).
///
/// Each place `p` moves by `w x (p - o)`, `o` the ball's centre: a turn of the ball to first order,
/// so the curve stays on the ball, and by no more than its ends do. `w` runs evenly over the
/// interval from the first end's turn to the last's, read at the control points' own parameters,
/// and a translation that runs evenly too takes up what that leaves at the two ends.
///
/// The curve is not cut to the interval: a section cut a rounding past one of its knots would get
/// a span that long, over which no fit is proved. So all its control points are read, however short
/// the interval: only once an end is to be moved, and charged first ([`POLE_WALKS`] units each),
/// the stop flag read between blocks of them.
///
/// # Errors
///
/// [`FitCause::Exhausted`] and [`FitCause::Stopped`].
fn spline_to_poles(
    curve: &NurbsCurve<3>,
    ball: &Sphere,
    interval: Extent1d,
    zone: f64,
    held: [Option<(Point3, f64)>; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, Option<f64>)>, FitCause> {
    stop.check().map_err(|_| FitCause::Stopped)?;
    budget.charge(2).map_err(FitCause::Exhausted)?;
    let Some(ends) = turns_to_poles(curve, ball, interval, zone, held) else {
        return Ok(None);
    };
    let work = POLE_WALKS.saturating_mul(curve.points().len() as u64);
    budget.charge(work).map_err(FitCause::Exhausted)?;
    let Some(turned) = turned_to_poles(curve, ball, interval, &ends, stop)? else {
        return Ok(None);
    };
    let moved = most_moved(curve, &turned, interval, stop)?;
    Ok(Some((turned, moved)))
}

/// The most a point of `from` over `interval` stands from `to`'s at the same parameter, rounded up:
/// on the same knots and positive weights both are the same mean of their control points, so it is
/// no more than the most a control point that acts there is moved by. `None` where the weights are
/// not the same or a move is not bounded.
///
/// A rational curve's control point is its stored numerator over its weight, not the point it was
/// made from: the two differ by the rounding of the product, which far from the origin is as large
/// as the move itself.
///
/// # Errors
///
/// [`FitCause::Stopped`].
fn most_moved(
    from: &NurbsCurve<3>,
    to: &NurbsCurve<3>,
    interval: Extent1d,
    stop: &Stop,
) -> Result<Option<f64>, FitCause> {
    let (knots, reach) = (from.knots(), from.degree() + 1);
    let stored = |c: &NurbsCurve<3>, i: usize| {
        let h = *c.weighted_points().unwrap_or_else(|| c.points()).get(i)?;
        let w = c.weights().map_or(Some(1.0), |w| w.get(i).copied())?;
        Some((h, w))
    };
    let mut most = 0.0_f64;
    for i in 0..from.points().len() {
        if i % POLE_POLL == 0 {
            stop.check().map_err(|_| FitCause::Stopped)?;
        }
        let acts = |(a, b): (&f64, &f64)| *a <= interval.max() && *b >= interval.min();
        if !knots.get(i).zip(knots.get(i + reach)).is_none_or(acts) {
            continue;
        }
        let Some(((p, w), (q, v))) = stored(from, i).zip(stored(to, i)) else {
            return Ok(None);
        };
        if w.to_bits() != v.to_bits() {
            return Ok(None);
        }
        let ([px, py, pz], [qx, qy, qz]) = (p, q);
        let by = [(px, qx), (py, qy), (pz, qz)]
            .map(|(a, b)| Ivl::difference(a, b).div_ulp(Ivl::from(w)).mag());
        most = most.max(norm3_upper(by));
    }
    Ok(most.is_finite().then_some(most))
}

/// The walks [`spline_to_poles`] takes over a spline's control points: their shares, the points,
/// the weights and the knots of each of the two curves it makes, and how far they moved.
const POLE_WALKS: u64 = 8;

/// The control points [`turned_to_poles`] walks between two looks at the stop flag.
const POLE_POLL: usize = 1024;

/// An end of a spline to be moved: its place on the curve, and the pole it goes to with the turn
/// that takes it there, where it is to go to one.
type PoleEnd = ([f64; 3], Option<(Point3, Vec3)>);

/// Which ends of [`spline_to_poles`]' curve are moved; `None` where neither is.
fn turns_to_poles(
    curve: &NurbsCurve<3>,
    ball: &Sphere,
    interval: Extent1d,
    zone: f64,
    held: [Option<(Point3, f64)>; 2],
) -> Option<[PoleEnd; 2]> {
    let o = ball.frame().origin();
    let r2 = ball.radius().mm() * ball.radius().mm();
    let (lo, hi) = (interval.min(), interval.max());
    let from = curve.point(lo, Approach::Above).ok()?;
    let to = curve.point(hi, Approach::Below).ok()?;
    let ends = [(from, held[0]), (to, held[1])].map(|(own, held)| {
        let e = Point3::from(own);
        let turn = (ball.poles().into_iter())
            .map(|p| (e.distance(p.point), p.point))
            // One a zone off to rounding is not moved, as in `circle_to_pole`. One a rounding off is:
            // unlike a circle's, a spline's image there turns half round the pole in that rounding.
            .filter(|&(off, p)| {
                off > 0.0
                    && off <= zone * (1.0 + POLE_ROUNDING)
                    && held_to_pole(e, held, zone, p)
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, p)| (p, (e - o).cross(p - o) / r2));
        (own, turn)
    });
    ends.iter().any(|(_, turn)| turn.is_some()).then_some(ends)
}

/// [`spline_to_poles`]' curve, its `ends` read; `None` where the moved points make no curve.
fn turned_to_poles(
    curve: &NurbsCurve<3>,
    ball: &Sphere,
    interval: Extent1d,
    &[(from, first), (to, last)]: &[PoleEnd; 2],
    stop: &Stop,
) -> Result<Option<NurbsCurve<3>>, FitCause> {
    let o = ball.frame().origin();
    let (lo, hi) = (interval.min(), interval.max());
    let (degree, knots) = (curve.degree(), curve.knots());
    let mut shares = Vec::with_capacity(curve.points().len());
    for i in 0..curve.points().len() {
        if i % POLE_POLL == 0 {
            stop.check().map_err(|_| FitCause::Stopped)?;
        }
        let Some((own, n)) = knots
            .get(i + 1..=i + degree)
            .zip(u32::try_from(degree).ok())
        else {
            return Ok(None);
        };
        shares.push((own.iter().sum::<f64>() / f64::from(n) - lo) / (hi - lo));
    }
    // The curve with each control point `p`, at the share `s` of the interval, at `to(p, s)`.
    let moved = |c: &NurbsCurve<3>, to: &dyn Fn(Point3, f64) -> Point3| {
        let mut points = Vec::with_capacity(shares.len());
        for (some, at) in c.points().chunks(POLE_POLL).zip(shares.chunks(POLE_POLL)) {
            stop.check().map_err(|_| FitCause::Stopped)?;
            points.extend(some.iter().zip(at).map(|(&p, &s)| {
                let q = to(Point3::from(p), s);
                [q.x, q.y, q.z]
            }));
        }
        let weights = c.weights().map(<[f64]>::to_vec);
        Ok(NurbsCurve::new(c.knot_vector().clone(), points, weights).ok())
    };
    let even = |[a, b]: [Vec3; 2], s: f64| a * (1.0 - s) + b * s;
    let turns = [first, last].map(|e| e.map_or(Vec3::ZERO, |(_, turn)| turn));
    let Some(turned) = moved(curve, &|p, s| p + even(turns, s).cross(p - o))? else {
        return Ok(None);
    };
    let [first, last] = [first, last].map(|e| e.map(|(pole, _)| pole));
    let miss = |t: f64, side: Approach, own: [f64; 3], pole: Option<Point3>| {
        let at = turned.point(t, side).ok()?;
        Some(pole.unwrap_or_else(|| Point3::from(own)) - Point3::from(at))
    };
    let left = miss(lo, Approach::Above, from, first).zip(miss(hi, Approach::Below, to, last));
    let Some(left) = left.map(|(a, b)| [a, b]) else {
        return Ok(None);
    };
    moved(&turned, &|p, s| p + even(left, s))
}

/// What holds one end of an edge in its loop.
struct Held {
    /// The vertex there: its point and its reach.
    vertex: Option<(Point3, f64)>,
    /// Where the uses it meets there end ([`Draft::neighbours_ends`]).
    next: Vec<Point3>,
}

/// Whether `pc`, a form standing off `curve` by up to D10's sum (`t`'s reach and zone) at the
/// same parameters, moves an end of it that stands beside a pole of `surface` further round
/// the pole than a loop's joint there can take up.
///
/// A form off its curve by less than the sum closes a loop in space wherever it ends. Beside a
/// pole it need not close it in uv: an end 2e-5 from a ball's pole, moved 1.6e-5, stands an
/// eighth of a turn round it, and `joint` holds the two uses there to the surface's larger speed.
/// So an end is held to the same measure: its uv gap from the curve's own foot, taken to space
/// by that speed, within the sum, the use's own part of the joint's budget.
///
/// The form stays where the uses the end meets (`held`) all end nearer to its end than to the
/// curve's own foot: a fit ends at that foot, and the joint would be the wider for it. A vertex
/// 1.5e-5 from a ball's pole and 1.1e-5 off the ball's seam stands an eighth of a turn round
/// from the seam, and the piece of seam that runs on from it into the pole meets the meridian,
/// not the fit.
///
/// An end whose vertex reaches the pole is at it, however far beside it the curve stops: a merge
/// that took a cube's corner and a ball's pole for one vertex records how far apart they stood.
/// The collapsed edge there makes the turn, and the form must end on the pole for it, where a
/// fit would stop short. An end with no vertex is at the pole within the zone. An end farther
/// off than the budget of a joint of two such uses, each with its bound (the sum), its edge's
/// reach and its vertex's zone, is held in space alone (`joint_off_pole`).
// perf: two curve points per use; a foot per use met there, a lift and a jet only for an end
// beside a pole.
fn turns_beside_pole(
    surface: &Surface,
    curve: &Curve,
    pc: &Curve2,
    interval: Extent1d,
    t: Target,
    held: &[Held; 2],
) -> bool {
    let sum = t.re + t.zone;
    let budget = 2.0 * (sum + t.re + t.zone);
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let foot = |p: Point3| {
        let closest = match surface {
            Surface::Sphere(k) => k.closest(p),
            Surface::Cone(k) => k.closest(p),
            Surface::Torus(k) => k.closest(p),
            // No other kind has both a near form and a pole.
            _ => return None,
        };
        // On the axis there is no one foot: every angle is the point's own.
        match closest {
            Closest::One(foot) => Some(foot.at),
            _ => None,
        }
    };
    // As `joint` measures the gap of two ends, past whole periods.
    let apart = |a: Point2, b: Point2| {
        let gap = a - b;
        let m = whole(gap, periods);
        let du = gap.x - m[0] * periods[0].unwrap_or(0.0);
        let dv = gap.y - m[1] * periods[1].unwrap_or(0.0);
        du.abs().max(dv.abs())
    };
    let ends = [interval.min(), interval.max()];
    ends.into_iter().zip(held).any(|(s, held)| {
        let p = curve.point(s);
        let beside = (poles(surface).into_iter().flatten()).any(|pole| {
            p.distance(pole.point) <= budget && !held_to_pole(p, held.vertex, t.zone, pole.point)
        });
        if !beside {
            return false;
        }
        let Some(own) = foot(p) else {
            return false;
        };
        let end = pc.point(s);
        let jet = surface.jet::<1>(end, [Approach::Above; 2]);
        let len = |d: Option<Vec3>| d.map_or(0.0, Vec3::length);
        let speed = len(jet.get(1, 0)).max(len(jet.get(0, 1)));
        if apart(end, own) * speed <= sum {
            return false;
        }
        let met = |&q: &Point3| foot(q).is_some_and(|q| apart(end, q) < apart(own, q));
        held.next.is_empty() || !held.next.iter().all(met)
    })
}

/// The surface's poles: a sphere's two, a cone's apex, a horn torus's touch on its axis.
pub(crate) fn poles(surface: &Surface) -> [Option<Pole>; 2] {
    match surface {
        Surface::Sphere(s) => s.poles().map(Some),
        Surface::Cone(c) => [Some(c.pole()), None],
        Surface::Torus(t) => [t.pole(), None],
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => {
                let ps = r.poles();
                [ps.first().copied(), ps.get(1).copied()]
            }
            _ => [None, None],
        },
        _ => [None, None],
    }
}

/// How far `p` is from the farthest point of a ring torus's inner circle (its `v = 1/2`
/// iso line about the axis), `None` on any other surface: `sqrt(h^2 + (d + a)^2)` for `p` at
/// height `h` over the torus's plane, `d` from its axis, and the circle's radius `a`
/// (`major - minor`), exact up to rounding. A collapsed edge whose vertex holds the whole
/// circle within its reach images any arc of it (PF3346: a turned arc whose circle keeps
/// a hair off the bend's axis), so the writer runs it along `u` as at a pole: from where
/// the loop arrives to where it leaves, past a half turn too.
fn inner_circle_reach(surface: &Surface, p: Point3) -> Option<f64> {
    let Surface::Torus(t) = surface else {
        return None;
    };
    if t.pole().is_some() {
        return None;
    }
    let frame = t.frame();
    let w = p - frame.origin();
    let h = w.dot(frame.z().as_vec());
    let d = (w - frame.z().as_vec() * h).length();
    let a = t.major().mm() - t.minor().mm();
    Some(fmath::hypot(h, d + a))
}

/// How far `p` is, at most, from the nearest pole of `surface` ([`poles`]): the farthest it
/// is from the pole's collapsed iso line over a whole period of `u`, certified
/// ([`scx_surface::point_patch_reach`]), so from any point a pole segment there lifts to.
/// `None` for a surface with no such pole (a net's collapsed side included) or where no box
/// encloses the line. A collapsed edge added at a vertex off a pole stands off its face by
/// this much (row PF2928).
#[must_use]
pub fn pole_reach(surface: &Surface, p: Point3) -> Option<f64> {
    let ParamDomain::Periodic { period, base, .. } = surface.domain().u else {
        return None;
    };
    poles(surface)
        .into_iter()
        .flatten()
        .filter_map(|pole| {
            let line = Extent2d::from_bounds(base, pole.v, base + period, pole.v)?;
            scx_surface::point_patch_reach(surface, line, p).ok()
        })
        .reduce(f64::min)
}

/// A piece of a surface's line along `axis`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IsoLine {
    /// The parameter that runs along it.
    pub axis: ParamAxis,
    /// The other parameter.
    pub at: f64,
    /// Where it starts and ends along `axis`, in the order it is run.
    pub range: [f64; 2],
}

/// The line of `surface` along `axis` from `end` to beside `start`, where it has no period that way.
fn open_line(surface: &Surface, axis: ParamAxis, end: Point2, start: Point2) -> Option<IsoLine> {
    let own = surface.domain();
    let (period, at, range) = match axis {
        ParamAxis::U => (own.u.period(), end.y, [end.x, start.x]),
        ParamAxis::V => (own.v.period(), end.x, [end.y, start.y]),
    };
    period.is_none().then_some(IsoLine { axis, at, range })
}

/// The accuracy a collapsed edge at a vertex at `p` needs for its use to run along `line`, a net's
/// iso line that is nearly one point ([`PcurveWriteError::PoleNeedsEdge`]): every point of the line
/// is within it of `p`, and it is no less than the line is across, both certified
/// ([`scx_surface::point_patch_reach`], [`NurbsSurface::collapsed`]). The line need not be the net's
/// pole: a face trimmed a little short of the pole ends on one beside it, whose own length is what
/// the edge leaves out. `own`, the reach the edge has already, is the least answer: it is given where
/// both hold within it. `None` for another surface, or where either is not bounded.
#[must_use]
pub fn line_reach(surface: &Surface, line: IsoLine, p: Point3, own: f64) -> Option<f64> {
    let Surface::Nurbs(n) = surface else {
        return None;
    };
    if !p.is_finite() {
        return None;
    }
    let dom = surface.domain();
    let held = |d: &ParamDomain, x: f64| match d {
        ParamDomain::Bounded(e) => x.clamp(e.min(), e.max()),
        _ => x,
    };
    let IsoLine { axis, at, range } = line;
    let (along, across) = match axis {
        ParamAxis::U => (&dom.u, &dom.v),
        ParamAxis::V => (&dom.v, &dom.u),
    };
    let (at, range) = (held(across, at), range.map(|x| held(along, x)));
    let (lo, hi) = (range[0].min(range[1]), range[0].max(range[1]));
    let (from, flat) = match axis {
        ParamAxis::U => ([range[0], at], Extent2d::from_bounds(lo, at, hi, at)?),
        ParamAxis::V => ([at, range[0]], Extent2d::from_bounds(at, lo, at, hi)?),
    };
    let one = |reach: f64| n.collapsed(axis, from, reach, Some(range)) == Ok(true);
    let far = scx_surface::point_patch_reach(surface, flat, p)
        .ok()?
        .max(own);
    // No two points within `far` of `p` are more than twice that apart.
    [far, 2.0 * far].into_iter().find(|&r| one(r))
}

/// The axis along which a side of the net `n` is the one point `p` within `reach` (mm), where
/// the net has its period along that axis: the pole of a turned net. A side is the control
/// line at a clamped end of the knots, and lies in the hull of its control points. A net with
/// no period has none here: its loop does not say how far round the pole it goes.
fn net_pole(n: &NurbsSurface<3>, p: Point3, reach: f64) -> Option<ParamAxis> {
    let net = n.points();
    let at = |i: usize, j: usize| {
        net.get(i, j)
            .is_some_and(|&[x, y, z]| (Point3::new(x, y, z) - p).length() <= reach)
    };
    let (rows, cols) = (net.nrows(), net.ncols());
    [ParamAxis::U, ParamAxis::V].into_iter().find(|&along| {
        let across = match along {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        // A net closed round its pole with no period recorded ([`Seams`]) turns there too.
        (n.period(along).is_some() || n.closes(along))
            && n.knot_vector(across).is_clamped()
            && match along {
                ParamAxis::U => [0, cols - 1].iter().any(|&j| (0..rows).all(|i| at(i, j))),
                ParamAxis::V => [0, rows - 1].iter().any(|&i| (0..cols).all(|j| at(i, j))),
            }
    })
}

/// Where a use in `sense` over `interval` of `pc` starts and ends.
pub(crate) fn use_ends(pc: &Curve2, interval: Extent1d, sense: Sense) -> [Point2; 2] {
    let (a, b) = (pc.point(interval.min()), pc.point(interval.max()));
    match sense {
        Sense::Forward => [a, b],
        Sense::Reversed => [b, a],
    }
}

/// Whether `a` and then `b` are the one pcurve over the two parts of `whole`, all to the bit.
fn is_one_run(a: &UseGeom, b: &UseGeom, whole: Extent1d) -> bool {
    let (
        UseGeom::Pcurve {
            curve: ca,
            interval: ia,
        },
        UseGeom::Pcurve {
            curve: cb,
            interval: ib,
        },
    ) = (a, b)
    else {
        return false;
    };
    ca == cb && ia.max() == ib.min() && [ia.min(), ib.max()] == [whole.min(), whole.max()]
}

/// Whether `pc` runs along an end of `surface`'s own domain, one it has (no closed direction's
/// seam): an iso line ([`iso_at`]) at that end's parameter.
fn is_at_end(surface: &Surface, pc: &Curve2) -> bool {
    let d = surface.domain();
    [d.u, d.v].into_iter().enumerate().any(|(k, d)| match d {
        ParamDomain::Bounded(e) => iso_at(pc, k).is_some_and(|c| c == e.min() || c == e.max()),
        _ => false,
    })
}

/// Where `pc` stands across direction `d` (`0` for `u`), if it is an iso line there: a
/// [`Line2`] whose direction has no `d` component, or an [`AngleLine2`] of no rate whose
/// angle runs along the other direction (a cylinder's ruling, a sphere's or torus's
/// meridian, a torus's parallel).
fn iso_at(pc: &Curve2, d: usize) -> Option<f64> {
    match pc {
        Curve2::Line(l) => {
            let (o, v) = (l.origin(), l.direction());
            let (c, across) = if d == 0 { (o.x, v.x) } else { (o.y, v.y) };
            (across == 0.0).then_some(c)
        }
        Curve2::AngleLine(a) => {
            let along = if d == 0 { AngleAxis::V } else { AngleAxis::U };
            (a.axis() == along && a.rate() == 0.0).then_some(a.other())
        }
        Curve2::BoostLine(a) => {
            let along = if d == 0 { AngleAxis::V } else { AngleAxis::U };
            (a.axis() == along && a.rate() == 0.0).then_some(a.other())
        }
        _ => None,
    }
}

/// Where `pc` is constant across `d` as [`Seams`] reads a seam use on a domain running from `a`
/// to `b` across `d`: an iso line ([`iso_at`]), or a NURBS pcurve (a fitted one) whose every
/// control point stands on one end of the domain, that end. "On" is what [`Seams::off`] and
/// [`Seams::kept`] hold a placed use's ends to: a fit's points carry the roundings of the
/// inversions and solves that made them, not one (row PF6531: a moved bore's seam, three
/// roundings off `-pi`). The control polygon bounds the curve, so the whole use is on the line
/// to that. It says only which line the use runs along: a use then moved across the seam is
/// proved against its edge over its whole interval ([`seam_moved_bound`]).
fn seam_iso_at(pc: &Curve2, d: usize, a: f64, b: f64) -> Option<f64> {
    if let Some(c) = iso_at(pc, d) {
        return Some(c);
    }
    let Curve2::Nurbs(n) = pc else {
        return None;
    };
    let slack = seam_slack(a, b);
    let at = |end: f64| {
        let on = |p: &[f64; 2]| p.get(d).is_some_and(|x| (x - end).abs() <= slack);
        n.points().iter().all(on)
    };
    [a, b].into_iter().find(|&end| at(end))
}

/// How far across a seam a use may stand off the end of the domain `[a, b]` and be on it: the
/// roundings of the moves and fits that placed it.
fn seam_slack(a: f64, b: f64) -> f64 {
    1e-12 * (b - a)
}

/// The iso line `pc` ([`iso_at`] in `d`) put at `to` across `d`, the rest of it as it was.
fn iso_moved(pc: &Curve2, d: usize, to: f64) -> Option<Curve2> {
    iso_at(pc, d)?;
    match pc {
        Curve2::Line(l) => {
            let o = l.origin();
            let o = if d == 0 {
                Point2::new(to, o.y)
            } else {
                Point2::new(o.x, to)
            };
            Line2::new(o, l.direction()).ok().map(Curve2::Line)
        }
        Curve2::AngleLine(a) => {
            AngleLine2::new(a.arcs(), a.axis(), a.start(), a.sense(), to, a.rate())
                .ok()
                .map(Curve2::AngleLine)
        }
        Curve2::BoostLine(a) => {
            BoostLine2::new(a.boosts(), a.axis(), a.start(), a.sense(), to, a.rate())
                .ok()
                .map(Curve2::BoostLine)
        }
        _ => None,
    }
}

/// A seam written as one iso line pair, where the face's uses would span more than a
/// period across it. A face that turns once round a closed direction meets itself along a
/// seam edge, used twice, once each way; where its pcurves are not iso lines across that
/// direction a period apart, or not where the uses joining them stand, the face spans more
/// than a turn and the body's check refuses it. A use of the pair that is not an iso line
/// ([`iso_at`]: constant there) is given `near`'s closed form of its edge, when that is
/// one: a circle standing off the face by up to the projection's reach is a meridian or
/// parallel (scx-surface `near_form`) where its exact pcurve went through the chart. The
/// pair is put at `c` and `c` plus the whole periods between them, `c` the mean, over both
/// uses, of where the uses before and after each one meet it; then each use joining the
/// pair that runs along the direction (a parallel, a cap's circle: [`along_to`], after
/// `near` as for the pair) is turned along it to meet the pair where it now stands, so no
/// row of the face is wider than the period by its ends' mismatch. Gives the changed uses
/// as (loop, use), for their gaps to be certified as a projection's are (75 §13.81b).
///
/// Only a face whose loops span more than a period there (`check::past_a_period`, on the
/// check's own samples) is changed: no other can cover a place twice. One that does span more
/// may still cover each place once, where the pair wiggles alike a period apart; it is put on
/// iso lines all the same, the simpler form of the same seam.
fn seam_pair(
    surface: &Surface,
    loops: &mut [LoopRecord],
    near: &dyn Fn(EdgeId, Extent1d) -> Option<Curve2>,
) -> Vec<(usize, usize)> {
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let mut moved = Vec::new();
    // No edge used twice, once each way, in one loop: no seam, nothing to change, and the
    // check's samples are not taken.
    let seamed = loops.iter().any(|l| {
        l.uses.iter().enumerate().any(|(i, a)| {
            l.uses
                .iter()
                .skip(i + 1)
                .any(|b| b.edge == a.edge && b.sense != a.sense)
        })
    });
    if !seamed || periods.iter().all(Option::is_none) {
        return moved;
    }
    // Taken again only after a change.
    let mut past: Option<[bool; 2]> = None;
    // A direction's change can widen the other (its uses along that one turned), so the
    // directions are taken again while one still wraps, at most twice round.
    for (d, period) in periods.iter().enumerate().cycle().take(4) {
        let Some(period) = *period else { continue };
        let at = |p: Point2| if d == 0 { p.x } else { p.y };
        let ends = |u: &EdgeUse| match &u.geom {
            UseGeom::Point(p) => [*p, *p],
            UseGeom::Pcurve { curve, interval } => use_ends(curve, *interval, u.sense),
        };
        let w = *past.get_or_insert_with(|| crate::check::past_a_period(domain, loops));
        if !w.get(d).copied().unwrap_or(false) {
            continue;
        }
        past = None;
        // A use's pcurve, or `near`'s closed form of its edge lifted to where it stands.
        let refit = |u: &EdgeUse| -> Option<Curve2> {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                return None;
            };
            let n = near(u.edge, *interval)?;
            let gap = curve.point(interval.min()) - n.point(interval.min());
            shifted(&n, whole(gap, periods), periods)
        };
        let iso = |u: &EdgeUse| -> Option<(f64, Option<Curve2>)> {
            let UseGeom::Pcurve { curve, .. } = &u.geom else {
                return None;
            };
            if let Some(c) = iso_at(curve, d) {
                return Some((c, None));
            }
            let n = refit(u)?;
            iso_at(&n, d).map(|c| (c, Some(n)))
        };
        // The seam pairs: (loop, use) of each of an edge's two uses, both iso.
        let mut pairs = Vec::new();
        for (lp, l) in loops.iter().enumerate() {
            for (i, a) in l.uses.iter().enumerate() {
                let Some(ia) = iso(a) else { continue };
                for (j, b) in l.uses.iter().enumerate().skip(i + 1) {
                    if b.edge == a.edge
                        && b.sense != a.sense
                        && let Some(ib) = iso(b)
                    {
                        pairs.push((lp, (i, ia.clone()), (j, ib)));
                    }
                }
            }
        }
        for (lp, (i, (ci, ni)), (j, (cj, nj))) in pairs {
            let Some(l) = loops.get_mut(lp) else { continue };
            let n = l.uses.len();
            let met = |l: &LoopRecord, k: usize, c: f64| {
                let before = l.uses.get((k + n - 1) % n).map_or(c, |u| at(ends(u)[1]));
                let after = l.uses.get((k + 1) % n).map_or(c, |u| at(ends(u)[0]));
                let near = |x: f64| x - (((x - c) / period).round() * period);
                0.5 * (near(before) + near(after))
            };
            let k = ((cj - ci) / period).round() * period;
            let c = 0.5 * (met(l, i, ci) + met(l, j, cj) - k);
            for (idx, to, form) in [(i, c, ni), (j, c + k, nj)] {
                let Some(UseGeom::Pcurve { curve, .. }) = l.uses.get_mut(idx).map(|u| &mut u.geom)
                else {
                    continue;
                };
                if let Some(form) = form {
                    *curve = form;
                }
                if let Some(m) = iso_moved(curve, d, to) {
                    *curve = m;
                }
                moved.push((lp, idx));
                // The uses before and after, turned along `d` to meet it at `to`.
                for (nb, end) in [((idx + n - 1) % n, 1), ((idx + 1) % n, 0)] {
                    let Some(u) = l.uses.get(nb).cloned() else {
                        continue;
                    };
                    let UseGeom::Pcurve {
                        curve: pc,
                        interval,
                    } = &u.geom
                    else {
                        continue;
                    };
                    let t = match (end, u.sense) {
                        (1, Sense::Forward) | (0, Sense::Reversed) => interval.max(),
                        _ => interval.min(),
                    };
                    let here = at(pc.point(t));
                    let goal = to + ((here - to) / period).round() * period;
                    if here == goal {
                        continue;
                    }
                    let turned =
                        along_to(pc, d, t, goal).or_else(|| along_to(&refit(&u)?, d, t, goal));
                    if let (Some(turned), Some(u)) = (turned, l.uses.get_mut(nb)) {
                        u.geom = UseGeom::Pcurve {
                            curve: turned,
                            interval: *interval,
                        };
                        moved.push((lp, nb));
                    }
                }
            }
        }
    }
    moved.sort_unstable();
    moved.dedup();
    moved
}

/// `pc` turned along direction `d` to stand at `goal` there at `t`, if it runs along `d`:
/// a [`Line2`] with no component across `d`, moved along it; an [`AngleLine2`] of no rate
/// whose angle runs along `d`, its start angle moved (by secant steps on the arc
/// parameter, which has no closed inverse) until `t` lands within rounding of `goal`.
fn along_to(pc: &Curve2, d: usize, t: f64, goal: f64) -> Option<Curve2> {
    let at = |p: Point2| if d == 0 { p.x } else { p.y };
    match pc {
        Curve2::Line(l) => {
            let v = l.direction();
            if (if d == 0 { v.y } else { v.x }) != 0.0 {
                return None;
            }
            let step = goal - at(l.point(t));
            let o = l.origin()
                + if d == 0 {
                    Vec2::new(step, 0.0)
                } else {
                    Vec2::new(0.0, step)
                };
            Line2::new(o, v).ok().map(Curve2::Line)
        }
        Curve2::AngleLine(a) => {
            let along = if d == 0 { AngleAxis::U } else { AngleAxis::V };
            // A single arc's start is its own place on the arc, not a turn to move by.
            if a.axis() != along || a.rate() != 0.0 || a.arcs().is_mobius() {
                return None;
            }
            let with = |start: f64| {
                AngleLine2::new(a.arcs(), a.axis(), start, a.sense(), a.other(), 0.0).ok()
            };
            let miss = |l: &AngleLine2| goal - at(l.point(t));
            let mut line = *a;
            for _ in 0..8 {
                let m = miss(&line);
                if m == 0.0 {
                    break;
                }
                // The arc parameter's rate in the angle, by the jet along `t`.
                let v = line.jet::<1>(t, Approach::Above).d[0];
                let rate = if d == 0 { v.x } else { v.y } * line.sense().sign();
                if rate == 0.0 || !rate.is_finite() {
                    return None;
                }
                let next = with(line.start() + m / rate)?;
                if miss(&next).abs() >= m.abs() {
                    break;
                }
                line = next;
            }
            Some(Curve2::AngleLine(line))
        }
        _ => None,
    }
}

/// The whole periods nearest `gap`, per direction; 0 where a direction is not periodic.
fn whole(gap: Vec2, periods: [Option<f64>; 2]) -> [f64; 2] {
    let w = |g: f64, p: Option<f64>| p.map_or(0.0, |p| (g / p).round());
    [w(gap.x, periods[0]), w(gap.y, periods[1])]
}

/// `pc` moved by `m[i]` whole periods along u and v; `None` for a kind that has no exact
/// move here (one `pcurve_of` gives only on a plane, which has no period), and for an angle or a
/// chart's curve whose own turn is not the period ([`one_turn`]). A direction with no period does
/// not move. A NURBS pcurve (a fitted one) moves its stored points, exact up to their rounding, and
/// stays as stored along a direction it does not move ([`NurbsCurve::moved`]). A joint of its pieces
/// that the rounding of its points alone would turn is kept straight, within that rounding
/// ([`joints_laid`]).
pub fn shifted(pc: &Curve2, m: [f64; 2], periods: [Option<f64>; 2]) -> Option<Curve2> {
    let tau = core::f64::consts::TAU;
    let m = turns_of(m, periods);
    let d = Vec2::new(
        m[0] * periods[0].unwrap_or(0.0),
        m[1] * periods[1].unwrap_or(0.0),
    );
    match pc {
        Curve2::Line(l) => Line2::new(l.origin() + d, l.direction())
            .ok()
            .map(Curve2::Line),
        // A single arc's map is relative to its middle (`offset`, [`AngleLine2::on_arc`]): a
        // whole period moves that, and the angle stays where it is.
        Curve2::AngleLine(a) if a.arcs().is_mobius() => {
            let (own, other) = match a.axis() {
                AngleAxis::U => (d.x, d.y),
                AngleAxis::V => (d.y, d.x),
            };
            AngleLine2::on_arc(
                a.arcs(),
                a.offset() + own,
                a.axis(),
                a.start(),
                a.sense(),
                a.other() + other,
            )
            .ok()
            .map(Curve2::AngleLine)
        }
        Curve2::AngleLine(a) => {
            // The angle moves by whole turns, the other coordinate by the period itself.
            let (turns, period, other) = match a.axis() {
                AngleAxis::U => (m[0], periods[0], d.y),
                AngleAxis::V => (m[1], periods[1], d.x),
            };
            one_turn(turns, turn_of(a.arcs()), period)?;
            AngleLine2::new(
                a.arcs(),
                a.axis(),
                a.start() + turns * tau,
                a.sense(),
                a.other() + other,
                a.rate(),
            )
            .ok()
            .map(Curve2::AngleLine)
        }
        // The spline's parameter has no period: only the other coordinate moves.
        Curve2::BoostLine(a) => {
            let (own, other) = match a.axis() {
                AngleAxis::U => (m[0], d.y),
                AngleAxis::V => (m[1], d.x),
            };
            if own != 0.0 {
                return None;
            }
            BoostLine2::new(
                a.boosts(),
                a.axis(),
                a.start(),
                a.sense(),
                a.other() + other,
                a.rate(),
            )
            .ok()
            .map(Curve2::BoostLine)
        }
        Curve2::AngleWave(w) => {
            one_turn(m[0], turn_of(w.arcs()), periods[0])?;
            let (c, s) = w.amplitudes();
            AngleWave2::new(
                w.arcs(),
                w.start() + m[0] * tau,
                w.sense(),
                w.mean() + d.y,
                c,
                s,
            )
            .ok()
            .map(Curve2::AngleWave)
        }
        Curve2::OnChart(o) => {
            let own = o.chart().periods();
            one_turn(m[0], own[0], periods[0])?;
            one_turn(m[1], own[1], periods[1])?;
            o.shifted(m).ok().map(Curve2::from)
        }
        Curve2::Nurbs(n) => {
            let now = n.moved([d.x, d.y]).ok()?;
            let laid = joints_laid(n, &now, [d.x, d.y]);
            Some(Curve2::Nurbs(Arc::new(laid.unwrap_or(now))))
        }
        _ => None,
    }
}

/// `now`, the polynomial `was` moved by `d` point by point, with the legs at each joint of its pieces
/// (a knot inside the domain, of its degree's multiplicity) in one line again where the rounding of
/// their stored points is all that turned them.
///
/// A point moved nearer 0 keeps the rounding of the place it was made at: a joint made at `u = 1.18`
/// and moved to 0.18 turns by `8.5e-13` over a leg of `2e-4`, and a trim's certificate reads a
/// corner (row PF4051). The joint's own point stays, and so does every coordinate not moved. Along
/// one moved axis the two points beside it are laid on a line through it, each by no more than half
/// an ulp of its own coordinate as stored in `was` ([`leg_ends`]); where no line does that, the
/// points are left as moved. Where both axes are moved the one is tried, then the other, each
/// within its own rounding. `None` where no joint is laid. Below degree 3 a point may be of two
/// joints' legs, and nothing is laid.
fn joints_laid(was: &NurbsCurve<2>, now: &NurbsCurve<2>, d: [f64; 2]) -> Option<NurbsCurve<2>> {
    let p = was.degree();
    if p < 3 || was.is_rational() {
        return None;
    }
    let mut to = Cow::Borrowed(now.points());
    let (knots, over) = (was.knots(), was.domain());
    let mut first = 0;
    while let Some(&k) = knots.get(first) {
        let times = knots.iter().skip(first).take_while(|&&x| x == k).count();
        // the curve at a knot of full multiplicity is the point before its first copy
        let at = first.checked_sub(1);
        first += times;
        let Some(i) = at.filter(|_| times == p && over.min() < k && k < over.max()) else {
            continue;
        };
        let three = |points: &[[f64; 2]]| -> Option<[[f64; 2]; 3]> {
            points.get(i.checked_sub(1)?..=i + 1)?.try_into().ok()
        };
        let (Some(old), Some(new)) = (three(was.points()), three(&to)) else {
            continue;
        };
        let laid = (d[0] != 0.0)
            .then(|| {
                leg_ends(
                    old.map(|[u, _]| u),
                    new.map(|[u, _]| u),
                    new.map(|[_, v]| v),
                )
            })
            .flatten()
            .map(|[a, b]| [[a, new[0][1]], [b, new[2][1]]])
            .or_else(|| {
                (d[1] != 0.0)
                    .then(|| {
                        leg_ends(
                            old.map(|[_, v]| v),
                            new.map(|[_, v]| v),
                            new.map(|[u, _]| u),
                        )
                    })
                    .flatten()
                    .map(|[a, b]| [[new[0][0], a], [new[2][0], b]])
            });
        let Some([a, b]) = laid else { continue };
        for (j, q) in [(i - 1, a), (i + 1, b)] {
            if let Some(at) = to.to_mut().get_mut(j) {
                *at = q;
            }
        }
    }
    let Cow::Owned(points) = to else { return None };
    NurbsCurve::new(was.knot_vector().clone(), points, None).ok()
}

/// The coordinate along a moved axis of the two points beside a joint that puts them on one line
/// through it: `old` and `new` the three points' own before the move and after, `other` their
/// coordinates across, which stay. `None` where no line through the joint is proved to pass both
/// within half an ulp of their `old` ([`one_line_fits`]; two points as rounded can both be that near
/// where none does), or where the two as stored are farther from `new` than that; where a leg does
/// not go across, or the two turn back (no move along the axis lines those up); where the joint is
/// moved no nearer 0; and where the stored points would turn no less.
fn leg_ends(old: [f64; 3], new: [f64; 3], other: [f64; 3]) -> Option<[f64; 2]> {
    let ([_, was, _], [a, m, b], [x, y, z]) = (old, new, other);
    let nearer = m.abs() < was.abs();
    let (back, on) = (y - x, z - y);
    let across = back * on > 0.0;
    if !nearer || !across {
        return None;
    }
    let half = |x: f64| 0.5 * (x.abs().next_up() - x.abs());
    let [ha, _, hb] = old.map(half);
    if !one_line_fits(new, other, [ha, hb]) {
        return None;
    }
    // each leg's slope, and how far its end's rounding lets it turn; the mean weighed by the other's
    // room is within both rooms wherever any slope is
    let (sa, sb) = ((m - a) / back, (b - m) / on);
    let (ra, rb) = (ha / back.abs(), hb / on.abs());
    let slope = sa + (sb - sa) * (ra / (ra + rb));
    let (a1, b1) = (m - slope * back, m + slope * on);
    let within = |x: f64, y: f64, h: f64| Ivl::difference(x, y).mag() <= h;
    let turn = |a: f64, b: f64| ((m - a) * on - (b - m) * back).abs();
    (within(a1, a, ha) && within(b1, b, hb) && turn(a1, b1) < turn(a, b)).then_some([a1, b1])
}

/// Whether a line through the middle one of three points passes the first within `rooms[0]` and the
/// last within `rooms[1]`, each along the axis of their coordinates `at` with those `other` across
/// fixed: `|(m - a) on - (b - m) back| <= rooms[0] |on| + rooms[1] |back|` for legs `back` and `on`
/// that go across the same way. Every difference and product is enclosed; `false` where that does
/// not settle it.
fn one_line_fits([a, m, b]: [f64; 3], [x, y, z]: [f64; 3], rooms: [f64; 2]) -> bool {
    let (back, on) = (Ivl::difference(y, x), Ivl::difference(z, y));
    if !((back.lo > 0.0 && on.lo > 0.0) || (back.hi < 0.0 && on.hi < 0.0)) {
        return false;
    }
    let size = |x: Ivl| Ivl::new(x.lo.abs().min(x.hi.abs()), x.mag());
    let [ha, hb] = rooms.map(Ivl::from);
    let (first, second) = (Ivl::difference(m, a), Ivl::difference(b, m));
    let off = first.mul_ulp(on).sub_ulp(second.mul_ulp(back)).mag();
    let room = ha.mul_ulp(size(on)).add_ulp(hb.mul_ulp(size(back))).lo;
    // (written to refuse: a NaN fits nothing)
    off <= room
}

/// The joint from `end` to `start` holds within `budget` (3-D) taken to uv by the
/// surface's larger speed at `end`, or away from a pole by each direction's own speed
/// ([`crate::check::joint_off_pole`]), or beside one, where the vertex at the joint (`held`)
/// does not reach it, by a way that does not either
/// ([`crate::check::joint_beside_pole`]), as `finish` checks it; otherwise the use `at` of loop
/// `lp` is refused, across a pole's line when `end` lifts to a pole or the joint runs along
/// a net's collapsed line ([`crate::check::along_collapsed`]).
fn joint(
    surface: &Surface,
    end: Point2,
    start: Point2,
    budget: f64,
    held: Option<Corner>,
    (lp, at): (usize, usize),
) -> Result<(), PcurveWriteError> {
    let gap = (end.x - start.x).abs().max((end.y - start.y).abs());
    if gap == 0.0 {
        return Ok(());
    }
    let jet = surface.jet::<1>(end, [Approach::Above; 2]);
    let len = |d: Option<Vec3>| d.map_or(0.0, Vec3::length);
    let speed = len(jet.get(1, 0)).max(len(jet.get(0, 1)));
    let allowed = if speed > 0.0 { budget / speed } else { 0.0 };
    if gap <= allowed || crate::check::joint_off_pole(surface, end, start, budget) {
        return Ok(());
    }
    // Beside a pole the turn parameter of the two ends is read only to within its rounding:
    // what is left once that is taken out is the joint's gap.
    let rounded = turn_rounded(surface, end, start);
    if rounded != start && (end.x - rounded.x).abs().max((end.y - rounded.y).abs()) <= allowed {
        return Ok(());
    }
    if crate::check::joint_beside_pole(surface, end, start, budget, held) {
        return Ok(());
    }
    let p = surface.point(end);
    // A net's collapsed line is a pole too (PF2813): the joint jumps along it.
    let at_pole = poles(surface)
        .into_iter()
        .flatten()
        .any(|pole| (pole.point - p).length() <= budget);
    let along = crate::check::along_collapsed(surface, end, start, budget);
    Err(if at_pole || along.is_some() {
        let line = along.and_then(|axis| open_line(surface, axis, end, start));
        PcurveWriteError::PoleNeedsEdge { lp, at, line }
    } else {
        PcurveWriteError::LoopOpen { lp, at, gap }
    })
}

/// [`joint`]'s refusal `e` of a joint just after a collapsed use placed as a point
/// (`after_point`): a pole joint there is [`PcurveWriteError::PoleEdgeOffPole`], the edge
/// it would need being there already.
const fn off_pole(e: PcurveWriteError, after_point: bool) -> PcurveWriteError {
    match e {
        PcurveWriteError::PoleNeedsEdge { lp, at, .. } if after_point => {
            PcurveWriteError::PoleEdgeOffPole { lp, at }
        }
        e => e,
    }
}

/// The step of each of a run of `run` collapsed uses along a net's pole line with no period
/// along it, from `start`, where the loop meets the pole, toward `target`, where it leaves
/// (the collapsed side of a Duffy triangle, PF2699): `None` where the net is not proved
/// collapsed along that line or the loop does not move along it.
///
/// **Why.** A loop is closed in uv, so a pole's line is its collapsed edge's pcurve. Written
/// as a point, the loop jumps from `start` to `target`, and a mesher takes the jump for a
/// side of the face whose two ends are the one vertex. With no period along the line there
/// is no turn to choose ([`toward`]): the line runs straight along the axis between the two,
/// as the face's own maker writes it ([`crate::iso_face`]). The step is taken along the axis
/// only; what is left across it the next joint holds, as after a periodic pole's turn.
/// Decided from the net before it is written: the part of the iso line from `start` to
/// `target` is proved within `reach` of one point ([`NurbsSurface::collapsed`], certified on
/// the control points). A side that ends a rounding past the net's range is read at the range's end,
/// as the joint that asks for the edge reads it ([`crate::check::along_collapsed`]), unless the net
/// turns that way: there a place past the range is another one. An offset of a net is one point along
/// that line where the net is and its normal has one limit there ([`Surface::is_smooth_pole`], row
/// `PF9136`: the net of the next offset takes these uses as they are).
fn open_pole(
    surface: &Surface,
    start: Point2,
    target: Point2,
    reach: f64,
    periods: [Option<f64>; 2],
    run: u32,
) -> Option<Vec2> {
    // the net the line is read on, and which of its parameters run the other way there
    let (n, [fu, fv], moved) = match surface {
        Surface::Nurbs(n) => (n, [false; 2], None),
        Surface::Procedural(p) => match p.definition() {
            Definition::Offset(o) => match o.base() {
                Surface::Nurbs(n) => (n, o.flip(), Some(o.base())),
                _ => return None,
            },
            _ => return None,
        },
        _ => return None,
    };
    let of = |x: f64, flip: bool| if flip { -x } else { x };
    let have = n.domain();
    let on = |x: f64, period: Option<f64>, lo: f64, hi: f64| match period {
        None => x.clamp(lo, hi),
        Some(_) => x,
    };
    let from = [
        on(of(start.x, fu), periods[0], have.x_min(), have.x_max()),
        on(of(start.y, fv), periods[1], have.y_min(), have.y_max()),
    ];
    [ParamAxis::U, ParamAxis::V].into_iter().find_map(|axis| {
        let (d, period, range) = match axis {
            ParamAxis::U => {
                let range = [start.x, target.x].map(|x| of(x, fu));
                (target.x - start.x, periods[0], range)
            }
            ParamAxis::V => {
                let range = [start.y, target.y].map(|x| of(x, fv));
                (target.y - start.y, periods[1], range)
            }
        };
        if period.is_some() || d == 0.0 || !d.is_finite() {
            return None;
        }
        if n.collapsed(axis, from, reach, Some(range)) != Ok(true) {
            return None;
        }
        // The base short along the line says nothing of its offset: the side the line runs along has
        // to be the pole, not one that ends at it.
        if let Some(base) = moved {
            let (at, [lo, hi], [min, max]) = match axis {
                ParamAxis::U => (
                    from[1],
                    [have.y_min(), have.y_max()],
                    [Boundary::VMin, Boundary::VMax],
                ),
                ParamAxis::V => (
                    from[0],
                    [have.x_min(), have.x_max()],
                    [Boundary::UMin, Boundary::UMax],
                ),
            };
            let side = if at == lo {
                min
            } else if at == hi {
                max
            } else {
                return None;
            };
            if base.is_smooth_pole(side) != Ok(true) {
                return None;
            }
        }
        let step = d / f64::from(run);
        Some(match axis {
            ParamAxis::U => Vec2::new(step, 0.0),
            ParamAxis::V => Vec2::new(0.0, step),
        })
    })
}

/// `gap` moved by whole `period`s to the sign of `sign`: the length of a pole segment. Its size is
/// in `(0, period)` where the ends do not meet, and within `max(tol, 1e-12 period)` of `period`,
/// under it or over, where they do.
///
/// Where the ends meet ([`meets`]) a segment of zero is the whole turn, and it ends on the
/// target all the same: past the parameter's own rounding, the step between the ends is part of
/// it ([`past_whole`]). `tol` is wide for an end a rounding off the pole, and a whole turn alone
/// then stopped short of the next use by a step the joint after it refused (row PF4788: a
/// curve tangent to a ball net's seam at its pole, its end `8e-16` off it and `3.3e-4` round).
fn toward(gap: f64, period: f64, tol: f64, sign: f64) -> f64 {
    if meets(gap, period, tol) {
        period * sign + past_whole(gap, period)
    } else {
        let g = gap * sign;
        (g - period * (g / period).floor()) * sign
    }
}

/// What `gap` is past the nearest whole number of `period`s; zero within the parameter's own
/// rounding (`1e-12` of the period, as in [`meets`]).
fn past_whole(gap: f64, period: f64) -> f64 {
    let rest = gap - period * (gap / period).round();
    if rest.abs() <= period * 1e-12 {
        0.0
    } else {
        rest
    }
}

/// Whether `gap` is whole periods: a gap a rounding short of a whole period is a whole
/// period, and one a rounding past zero is zero. The rounding is the parameter's own
/// (`1e-12` of the period), or `tol` where the ends' places round to more
/// ([`turn_rounding`]).
fn meets(gap: f64, period: f64, tol: f64) -> bool {
    let m = gap - period * (gap / period).floor();
    let r = (period * 1e-12).max(tol);
    m > period - r || m < r
}

/// How far the turn parameter of `ends` (two places of `surface` beside one of its poles) may
/// stand from its true value by the rounding of the places alone, in parameter units: a turn
/// `step` (one period along the pole's line) carries each place round a circle of radius `r`
/// about the pole's axis, so a place rounded by `gamma(8)` of the surface's size there (the
/// place's own, and the reach of its tightest bend, `2 / |k|`: a ball's place is read off its
/// centre a radius away, however near the origin the place is) stands that over `r` radians
/// round it. Near a pole, `r` is small: two ends a hair off the pole (a vertex joined `d / 2`
/// from a ball's pole, PF3599) are read at one angle only to within that, and so meet. Zero
/// where `r` is within the rounding (an end on the pole, whose angle comes from its pcurve,
/// not its place). `gamma(8)` of that size is a model of the places' rounding, not a derived
/// enclosure of where a pcurve puts its ends: ends a pcurve fitted past the rounding stand
/// further apart than this, do not meet, and are read as before (1e-12 of a turn, [`meets`]).
// perf: four surface points and two curvature jets per pole pass of a periodic pole line, and
// a pass whose ends now meet within the rounding is decided by both closings' signs
// ([`decided_passes`]): +2% (0.29e9 instructions:u) on balls 1.2e-5 and 2e-5 apart with their
// seams across the circle, none at 1e-3.
fn turn_rounding(surface: &Surface, ends: [Point2; 2], step: Vec2) -> f64 {
    let mut tol: f64 = 0.0;
    for at in ends {
        let p = surface.point(at);
        let r = 0.5 * p.distance(surface.point(at + step * 0.5));
        let bend = surface
            .principal_curvatures(at, [Approach::Above; 2])
            .map(|k| k[0].abs().max(k[1].abs()))
            .filter(|k| *k > 0.0)
            .map_or(0.0, |k| 2.0 / k);
        // A cone's place is `O + (r + k v) D(u) + v Z`: by its apex `r + k v` cancels, and
        // the place rounds by the sizes it is made of, not its own (an apex read 5e-12 off
        // the axis at 2.3e3 from the origin, PF3488). Bounded as the evaluation runs: the
        // turn's rational quarter arc, the radius, and the frame's sums per coordinate (each
        // axis's coordinates at most `sqrt 3 < 2` together), within `gamma(24)` of those.
        let made = match surface {
            Surface::Cone(c) => {
                let o = c.frame().origin();
                let along = c.radius().mm() + (c.slope() * at.y).abs() + at.y.abs();
                scx_num::certified::gamma(24) * (o.x.abs() + o.y.abs() + o.z.abs() + 2.0 * along)
            }
            _ => 0.0,
        };
        let size = p.x.abs().max(p.y.abs()).max(p.z.abs()) + bend;
        let round = scx_num::certified::gamma(8) * size + made;
        if r > round {
            tol = tol.max(round / r / core::f64::consts::TAU * step.length());
        }
    }
    tol
}

/// `start` with each periodic parameter that stands within the rounding of the turn of
/// `end` and `start` ([`turn_rounding`], one period along that parameter) taken as `end`'s.
/// Two ends of one vertex a hair off a pole are read at one angle only to within that
/// rounding: a seam's end on the turn's zero and a traced curve's end lifted from its
/// place differ there by rounding alone, not by a turn of the loop about the pole (a ball
/// of radius `1e4` less a cylinder passing `2e-5` from its poles: the curve's end stands
/// `3.7e-9` of a turn from the seam's, within the `2.1e-7` its place rounds to, PF5274). A
/// parameter whose difference is past the rounding is left as it is, so a turn about the
/// pole still needs its collapsed edge ([`PcurveWriteError::PoleNeedsEdge`]).
///
/// perf: [`turn_rounding`]'s four surface points and two curvature jets per periodic
/// parameter, only for a joint the larger speed has already refused.
pub(crate) fn turn_rounded(surface: &Surface, end: Point2, start: Point2) -> Point2 {
    let dom = surface.domain();
    let mut out = start;
    if let Some(period) = dom.u.period() {
        let tol = turn_rounding(surface, [end, start], Vec2::new(period, 0.0));
        if (end.x - start.x).abs() <= tol {
            out.x = end.x;
        }
    }
    if let Some(period) = dom.v.period() {
        let tol = turn_rounding(surface, [end, start], Vec2::new(0.0, period));
        if (end.y - start.y).abs() <= tol {
            out.y = end.y;
        }
    }
    out
}

/// A use as [`place_items`] places it: its image in uv and its two ends, once placed.
type Placed = Option<(UseGeom, [Point2; 2])>;

/// The most lone pole passes [`decided_passes`] weighs at once: the pin's own bound on the
/// free pole junctions its loop closing tries (`eval/pcurve.rs` `close`, `free.len() <= 6`).
const MOST_OPEN_PASSES: usize = 6;

/// Decides the `open` pole passes of loop `lp` (lone passes whose ends meet at one angle,
/// between two different edges tangent at the pole), placed as whole turns, as the pin's
/// loop closing decides the free turns at its pole junctions (`eval/pcurve.rs` `close`):
/// the face lies on the loop's left, so of the choices of no turn or the whole turn at each,
/// those that close the loop (it ends where it starts, within no whole period) are read for
/// their certified sign ([`FaceRecord::is_bounded_region`]), and the one with the fewest whole
/// turns is taken among the positive ones (the pin's signed area past rounding, its fewest
/// moves from its continuity, where meeting ends take no turn), or among all of them where
/// every closing choice is proved of one sign: the writer is not told the face's sense (an
/// importer reads it from this sign afterwards; a full horn torus as a void in a cube, pin
/// #23153, has both its closing choices negative). Two closing choices of one sign differ by a
/// whole turn one way at one pole and the other way at the other, which adds the whole
/// surface between and covers the face's region again, so the fewest is the face. A pass
/// made no turn becomes a point, or the step it is left with where its ends meet only within the
/// rounding of their places ([`toward`]), and the uses after it in the walk move back by its turn.
/// `[start, end]` are where the walk starts and where it ends as placed; gives the new end.
/// `periods` are those the loop was placed by, a closed net's seams ([`Seams`]) among them: by
/// the surface's own alone, a net with none kept a use's pcurve a whole turn off its ends (row
/// PF4788).
///
/// **Decided, not sampled:** each choice is read from the loop's certified sign, and a
/// choice is taken only when it is the one closing choice of the wanted sign with that few
/// whole turns; a choice whose sign does not show is not taken. Two such choices, none, or
/// more than [`MOST_OPEN_PASSES`] passes refuse with [`PcurveWriteError::PoleTurnUndecided`].
/// A boundary circle through a sphere's pole along its seam's meridian (brep-bench's napkin ring with its ball's poles on its rims) passes
/// one pole beside the seam with no turn; a circle a resolution beside both poles bounds a
/// cap with no turn at either and the rest of the ball with a whole turn at both.
fn decided_passes(
    surface: &Surface,
    lp: usize,
    items: &[Item],
    placed: &mut [Placed],
    first: usize,
    open: &[usize],
    [start, end]: [Point2; 2],
    periods: [Option<f64>; 2],
) -> Result<Point2, PcurveWriteError> {
    let undecided = PcurveWriteError::PoleTurnUndecided {
        lp,
        at: open.first().copied().unwrap_or(first),
    };
    if open.len() > MOST_OPEN_PASSES {
        return Err(undecided);
    }
    let n = items.len();
    let walk = |k: usize| (k + n - first) % n;
    let shell = crate::id::ShellId::from_raw(0);
    // (whole turns kept, the loop's sign, the choice's uses, its end), for the choices that
    // close.
    let mut closing: Vec<(u32, Option<bool>, Vec<Placed>, Point2)> = Vec::new();
    for mask in 0_u32..(1 << open.len()) {
        let mut cand = placed.to_vec();
        let mut at = end;
        for (bit, &k) in open.iter().enumerate() {
            if mask & (1 << bit) == 0 {
                continue;
            }
            let Some(Some((_, [s, e]))) = cand.get(k).cloned() else {
                return Err(undecided);
            };
            // The turn goes; what the pass runs past it to the next use ([`toward`]) stays.
            let back = whole(s - e, periods);
            let d = Vec2::new(
                -back[0] * periods[0].unwrap_or(0.0),
                -back[1] * periods[1].unwrap_or(0.0),
            );
            let rest = Vec2::new(
                periods[0].map_or(0.0, |p| past_whole(e.x - s.x, p)),
                periods[1].map_or(0.0, |p| past_whole(e.y - s.y, p)),
            );
            if let Some(slot) = cand.get_mut(k) {
                let to = s + rest;
                *slot = Some(match items.get(k) {
                    Some(item) if rest != Vec2::new(0.0, 0.0) => {
                        (pole_segment(s, to, item.sense, item.edge)?, [s, to])
                    }
                    _ => (UseGeom::Point(s), [s, s]),
                });
            }
            for (i, slot) in cand.iter_mut().enumerate() {
                if walk(i) <= walk(k) {
                    continue;
                }
                let (Some(item), Some((geom, ends))) = (items.get(i), slot.as_mut()) else {
                    continue;
                };
                *geom = moved(geom, back, periods)
                    .ok_or(PcurveWriteError::NeedsFit { edge: item.edge })?;
                *ends = [ends[0] - d, ends[1] - d];
            }
            at -= d;
        }
        if whole(at - start, periods) != [0.0, 0.0] {
            continue;
        }
        let uses = items
            .iter()
            .zip(&cand)
            .filter_map(|(item, p)| {
                let (geom, _) = p.as_ref()?;
                let mut u = EdgeUse::new(item.edge, item.sense, geom.clone());
                if let Kind::Curve { bound, .. } = &item.kind {
                    u.bound.clone_from(bound);
                }
                Some(u)
            })
            .collect();
        let face = FaceRecord::new(surface.clone(), [shell, shell], vec![LoopRecord::new(uses)]);
        let kept = u32::try_from(open.len()).unwrap_or(u32::MAX) - mask.count_ones();
        closing.push((kept, face.is_bounded_region(), cand, at));
    }
    // Every closing choice proved of one sign: the face's sense (which the loop writer is not
    // told: an importer reads it from this sign) does not tell them apart, and the fewest
    // whole turns is the face. Of mixed signs, the positive ones, as the pin asks.
    let first_sign = closing.first().and_then(|c| c.1);
    let one_sign = first_sign.is_some() && closing.iter().all(|c| c.1 == first_sign);
    let want = if one_sign { first_sign } else { Some(true) };
    let mut best: Option<usize> = None;
    let mut tied = false;
    for (i, c) in closing.iter().enumerate() {
        if c.1 != want {
            continue;
        }
        match best.and_then(|b| closing.get(b)) {
            Some(b) if b.0 < c.0 => {}
            Some(b) if b.0 == c.0 => tied = true,
            _ => {
                tied = false;
                best = Some(i);
            }
        }
    }
    match best.and_then(|b| closing.into_iter().nth(b)) {
        Some((_, _, cand, at)) if !tied => {
            placed.clone_from_slice(&cand);
            Ok(at)
        }
        _ => Err(undecided),
    }
}

/// A loop that passes one pole twice (a cut ending at the pole the face's own pole use
/// also stands on: BO24's fitted sections through a sphere's pole) gets a whole turn at
/// the pass where its ends meet at one angle ([`toward`] reads a gap of zero as the whole
/// turn), and then winds by `w`. That pass is made no turn instead, and the uses after it
/// in the walk move back by `w` periods. A pass of half a turn (its ends across the pole,
/// which side of the pole's line the face lies on read the other way round) rounds to `w`
/// alike, and turns the other half way instead. Gives the loop's new end; `None` when no
/// pole segment turns by `w` whole periods, rounded.
fn unturned(
    items: &[Item],
    placed: &mut [Option<(UseGeom, [Point2; 2])>],
    first: usize,
    w: [f64; 2],
    periods: [Option<f64>; 2],
) -> Option<Result<Point2, PcurveWriteError>> {
    let n = items.len();
    let d = Vec2::new(
        -w[0] * periods[0].unwrap_or(0.0),
        -w[1] * periods[1].unwrap_or(0.0),
    );
    let order = (0..n).map(|j| (first + j) % n);
    let turn = order.clone().position(|k| {
        matches!(
            items.get(k).map(|i| &i.kind),
            Some(Kind::Collapsed { pole: Some(_), .. })
        ) && matches!(placed.get(k), Some(Some((_, [s, e]))) if whole(*e - *s, periods) == w)
    })?;
    let mut end = None;
    for (j, k) in order.enumerate().skip(turn) {
        let (Some(item), Some(Some((geom, ends)))) = (items.get(k), placed.get_mut(k)) else {
            continue;
        };
        if j == turn {
            // A pass of half a turn (which `whole` rounds to `w`) turns that much less, the
            // other half way round its pole (the pin's pole junction a period less,
            // `eval/pcurve.rs` `close`). Any other pass is made no turn, as before: one a hair
            // short of `w` periods leaves its loop open by the hair, which is refused.
            let back = ends[1] + d;
            let rest = back - ends[0];
            let half =
                |r: f64, p: Option<f64>| p.is_some_and(|p| 2.0 * r.abs() >= p * (1.0 - 1e-12));
            if half(rest.x, periods[0]) || half(rest.y, periods[1]) {
                *geom = match pole_segment(ends[0], back, item.sense, item.edge) {
                    Ok(g) => g,
                    Err(e) => return Some(Err(e)),
                };
                ends[1] = back;
            } else {
                *geom = UseGeom::Point(ends[0]);
                ends[1] = ends[0];
            }
        } else {
            *geom = match moved(geom, [-w[0], -w[1]], periods) {
                Some(g) => g,
                None => return Some(Err(PcurveWriteError::NeedsFit { edge: item.edge })),
            };
            *ends = [ends[0] + d, ends[1] + d];
        }
        end = Some(ends[1]);
    }
    end.map(Ok)
}

/// The whole periods that take a loop whose uses run between `ends` onto the net's own knots:
/// 0 in a direction where the loop runs over the cut, or is there already. A net is read past
/// its cut only by going round, and its spans end at its knots, so a loop that a pole's turn
/// or its first use left on the next copy is written on the net's own.
fn onto_own_copy(domain: &UvDomain, ends: &[Point2]) -> [f64; 2] {
    let turns = |d: ParamDomain, at: fn(&Point2) -> f64| {
        let ParamDomain::Periodic { period, base, .. } = d else {
            return 0.0;
        };
        let (lo, hi) = ends
            .iter()
            .map(at)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| {
                (l.min(x), h.max(x))
            });
        let k = ((0.5 * (lo + hi) - base) / period).floor();
        // What an end may stand past the copy's by: the roundings of the shifts.
        let slack = 1e-12 * period;
        let start = base + k * period;
        if k.is_finite() && start - slack <= lo && hi <= start + period + slack {
            -k
        } else {
            0.0
        }
    };
    [turns(domain.u, |p| p.x), turns(domain.v, |p| p.y)]
}

/// The pole segment from `start` to `end` in the use's direction, over `[0, 1]`.
pub fn pole_segment(
    start: Point2,
    end: Point2,
    sense: Sense,
    edge: EdgeId,
) -> Result<UseGeom, PcurveWriteError> {
    let (origin, dir) = match sense {
        Sense::Forward => (start, end - start),
        Sense::Reversed => (end, start - end),
    };
    let line = Line2::new(origin, dir).map_err(|_| PcurveWriteError::NeedsFit { edge })?;
    let interval = Extent1d::new(0.0, 1.0).ok_or(PcurveWriteError::NeedsFit { edge })?;
    Ok(UseGeom::Pcurve {
        curve: Curve2::Line(line),
        interval,
    })
}

/// One loop's uses with their exact pcurves, written alone by [`Draft::exact_loop`], and
/// the centre of their starts in uv.
#[derive(Debug, Clone, PartialEq)]
pub struct ExactLoop {
    record: LoopRecord,
    centre: Point2,
    /// Which uses (in the record's order) carry a projection's pcurve.
    projected: Vec<bool>,
    /// The gap the writer proved of each use's pcurve (in the record's order), if any.
    proofs: Vec<Option<Length>>,
    stand: Stand,
}

/// How an [`ExactLoop`] came to be.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Stand {
    /// Its uses were written now.
    Written,
    /// It was taken as it was ([`ExactLoop::kept`]).
    Kept,
    /// So it was, and it lies beside the outer loop with this centre already ([`ExactLoop::beside`]).
    /// Beside one with another centre it may have to move again.
    Beside(Point2),
}

impl ExactLoop {
    /// `record`, a loop of a face on `surface`, as it is: what a hole that nothing changed gives
    /// [`placed`] in place of its uses written afresh. `None` where the loop winds round the surface,
    /// each use's end beside the start of the next but one of them a whole period away, or has a
    /// collapsed use at a point.
    #[must_use]
    pub fn kept(surface: &Surface, record: LoopRecord) -> Option<Self> {
        let domain = surface.domain();
        let periods = [domain.u.period(), domain.v.period()];
        let ends = (record.uses.iter())
            .map(|u| match &u.geom {
                UseGeom::Pcurve { curve, interval } => Some(use_ends(curve, *interval, u.sense)),
                UseGeom::Point(_) => None,
            })
            .collect::<Option<Vec<_>>>()?;
        let mut sum = Vec2::ZERO;
        for ([start, end], [next, _]) in ends.iter().zip(ends.iter().cycle().skip(1)) {
            if whole(*next - *end, periods) != [0.0, 0.0] {
                return None;
            }
            sum += Vec2::new(start.x, start.y);
        }
        let n = ends.len();
        (n > 0).then(|| Self {
            centre: Point2::new(sum.x / n as f64, sum.y / n as f64),
            projected: vec![false; n],
            proofs: vec![None; n],
            record,
            stand: Stand::Kept,
        })
    }

    /// This loop beside `first`, the outer loop of its piece on `surface`: one taken as it was
    /// ([`ExactLoop::kept`]) is moved by whole periods as [`placed`] moves a loop, and what each of its
    /// uses records grows by all the move does to the use's points. One that lies beside `first`
    /// already stays there; one put beside another loop before is moved on from there. A loop written
    /// now is left for [`placed`].
    ///
    /// # Errors
    ///
    /// The loop, as it was, where the move of a use has no certified bound: the surface's partials
    /// have no enclosure there, or its step at the cut of a period has no bound. Such a loop has to
    /// be written again.
    pub fn beside(mut self, surface: &Surface, first: &Self) -> Result<Self, Self> {
        if self.stand == Stand::Written || self.move_beside(surface, first).is_ok() {
            Ok(self)
        } else {
            Err(self)
        }
    }

    /// [`ExactLoop::beside`] of a loop taken as it was; the edge of the first use whose move is
    /// declined, the loop then as it was.
    fn move_beside(&mut self, surface: &Surface, first: &Self) -> Result<(), EdgeId> {
        if self.stand == Stand::Beside(first.centre) {
            return Ok(());
        }
        let domain = surface.domain();
        let periods = [domain.u.period(), domain.v.period()];
        let m = whole(first.centre - self.centre, periods);
        if m != [0.0, 0.0] {
            let mut uses = self.record.uses.clone();
            for u in &mut uses {
                move_use_by(surface, u, m, true).ok_or(u.edge)?;
            }
            self.record.uses = uses;
            self.centre += turned_by(m, periods);
        }
        self.stand = Stand::Beside(first.centre);
        Ok(())
    }

    /// The loop as written alone: a face's only loop.
    #[must_use]
    pub const fn record(&self) -> &LoopRecord {
        &self.record
    }

    /// The loop as written alone, owned.
    #[must_use]
    pub fn into_record(self) -> LoopRecord {
        self.record
    }
}

/// The loop records of a face on `surface` whose loops, each written alone, are `loops`
/// (the first the outer one): each loop after the first moved by whole periods so its
/// centre is nearest the first's, as [`Draft::exact_loops`] places them. A loop taken as it was
/// ([`ExactLoop::kept`]) may be moved at every cut and is never written again, so it goes by
/// [`ExactLoop::beside`], here where its caller has not asked that first.
///
/// # Errors
///
/// [`PcurveWriteError::NeedsFit`] for a loop taken as it was that cannot be moved so;
/// [`PcurveWriteError::NeedsFit`] for a use whose pcurve cannot be moved by a period.
pub fn placed(
    surface: &Surface,
    mut loops: Vec<ExactLoop>,
) -> Result<Vec<LoopRecord>, PcurveWriteError> {
    nearest_first(&mut loops, surface)?;
    Ok(loops.into_iter().map(ExactLoop::into_record).collect())
}

/// `records` as they are, unless the first loop runs clockwise in uv (the face's loops would
/// bound holes in the whole domain, which no finished face is: [`PcurveWriteError::Reversed`]).
/// A cheap polyline area decides whether to look; the refusal itself is the face
/// boundary's certified sign ([`FaceRecord::is_bounded_region`]), so a sliver or a loop whose
/// sign does not show is passed on to `finish`'s check, never refused here.
fn refuse_reversed(
    surface: &Surface,
    records: Vec<LoopRecord>,
) -> Result<Vec<LoopRecord>, PcurveWriteError> {
    let Some(first) = records.first() else {
        return Ok(records);
    };
    if polyline_area(first) >= 0.0 {
        return Ok(records);
    }
    let shell = crate::id::ShellId::from_raw(0);
    let mut face = FaceRecord::new(surface.clone(), [shell, shell], records);
    if face.is_bounded_region() == Some(false) {
        return Err(PcurveWriteError::Reversed { lp: 0 });
    }
    Ok(core::mem::take(&mut face.loops))
}

/// The signed area, in uv, of the polygon through a loop's uses' end points and, along each
/// curved pcurve, eight samples (positive counter-clockwise). A guide to the loop's
/// orientation, not a bound.
fn polyline_area(lp: &LoopRecord) -> f64 {
    let mut pts: Vec<Point2> = Vec::with_capacity(lp.uses.len() * 2);
    for u in &lp.uses {
        match &u.geom {
            UseGeom::Point(p) => pts.push(*p),
            UseGeom::Pcurve { curve, interval } => {
                let n = if matches!(curve, Curve2::Line(_)) {
                    1
                } else {
                    8
                };
                for k in 0..n {
                    let f = f64::from(k) / f64::from(n);
                    let t = match u.sense {
                        Sense::Forward => interval.min() + (interval.max() - interval.min()) * f,
                        Sense::Reversed => interval.max() - (interval.max() - interval.min()) * f,
                    };
                    pts.push(curve.point(t));
                }
            }
        }
    }
    let mut twice = 0.0;
    for (i, a) in pts.iter().enumerate() {
        let b = pts.get((i + 1) % pts.len()).unwrap_or(a);
        twice += a.x * b.y - b.x * a.y;
    }
    0.5 * twice
}

/// Moves each loop after the first by whole periods so its centre is nearest the first's.
fn nearest_first(loops: &mut [ExactLoop], surface: &Surface) -> Result<(), PcurveWriteError> {
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let Some((first, rest)) = loops.split_first_mut() else {
        return Ok(());
    };
    for l in rest {
        if l.stand != Stand::Written {
            l.move_beside(surface, first)
                .map_err(|edge| PcurveWriteError::NeedsFit { edge })?;
            continue;
        }
        let m = whole(first.centre - l.centre, periods);
        if m == [0.0, 0.0] {
            continue;
        }
        for u in &mut l.record.uses {
            u.geom =
                moved(&u.geom, m, periods).ok_or(PcurveWriteError::NeedsFit { edge: u.edge })?;
        }
        l.centre += turned_by(m, periods);
    }
    Ok(())
}

/// `m` whole `periods` along u and v.
fn turned_by(m: [f64; 2], periods: [Option<f64>; 2]) -> Vec2 {
    Vec2::new(
        m[0] * periods[0].unwrap_or(0.0),
        m[1] * periods[1].unwrap_or(0.0),
    )
}

/// `m` turns along u and v, none in a direction with no period.
fn turns_of(m: [f64; 2], periods: [Option<f64>; 2]) -> [f64; 2] {
    let of = |m: f64, p: Option<f64>| p.map_or(0.0, |_| m);
    [of(m[0], periods[0]), of(m[1], periods[1])]
}

/// How far a whole turn of the angle moves the parameter of `arcs`; `None` where it does not go round.
fn turn_of(arcs: Arcs) -> Option<f64> {
    arcs.is_turn().then(|| arcs.length())
}

/// How far (at most) `m` turns of a pcurve's own chart, each `own` long, fall from `m` of the
/// surface's `period`. A pcurve turned about its own angle lands on the surface's next copy only
/// where the two are one length: `None` where they differ by more than their rounding, or one is
/// missing, and nothing is moved so.
fn one_turn(m: f64, own: Option<f64>, period: Option<f64>) -> Option<f64> {
    if m == 0.0 {
        return Some(0.0);
    }
    let (own, period) = own.zip(period)?;
    let apart = Ivl::from(own).sub_ulp(Ivl::from(period)).mag();
    (apart <= READ * period.abs()).then(|| Ivl::from(apart).mul_ulp(Ivl::from(m.abs())).hi)
}

/// A use's image on `surface` moved by `m` whole periods along u and v, as [`placed`] moves
/// a loop after the first (a direction with no period does not move). `None` for a pcurve
/// whose kind has no exact move by a period.
#[must_use]
pub fn moved_by_periods(surface: &Surface, geom: &UseGeom, m: [f64; 2]) -> Option<UseGeom> {
    let domain = surface.domain();
    moved(geom, m, [domain.u.period(), domain.v.period()])
}

/// Moves `u`, a use on `surface`, by `m` whole periods along u and v ([`moved_by_periods`]), and
/// grows the bound it records by how far the pcurve as stored stands from the old one a whole
/// number of periods on ([`Shift`]), times the surface's partials enclosed over the strip between
/// the two, and by what the surface steps there at the cut of a period, which no partial counts: a
/// point next to the cut rounds onto it. What a proof says of the use still holds after it, or it is
/// no longer said:
///
/// - A use that records none stays so where the shift is the period's to the rounding of the
///   place the pcurve lies at and the surface does not step there, and records the certified gap
///   otherwise.
/// - One that records none is declined where neither bound is there: a net's step at the cut may
///   have none.
/// - Where the partials have no enclosure (an offset's, a blend's that is not its net), a shift
///   that is the period's to that rounding leaves a certified record [`Basis::Unproven`], its
///   bound as it was; any other is declined.
///
/// `None`, with `u` as it was, for a move declined, and for a pcurve whose kind has no exact move
/// by a period.
pub fn move_use(surface: &Surface, u: &mut EdgeUse, m: [f64; 2]) -> Option<()> {
    move_use_by(surface, u, m, false)
}

/// [`move_use`]; where `proved`, only by a move that has a certified bound: a use of a surface whose
/// partials have no enclosure is declined, whatever it records and however little it moves.
fn move_use_by(surface: &Surface, u: &mut EdgeUse, m: [f64; 2], proved: bool) -> Option<()> {
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let to = moved(&u.geom, m, periods)?;
    let shift = Shift::of(&u.geom, &to, m, periods)?;
    let bound = match (u.bound.as_deref(), shift.rounds()) {
        (None, true)
            if shift.step(surface) == Some(0.0) && (!proved || shift.lifted(surface).is_some()) =>
        {
            None
        }
        (had, rounds) => match (shift.lifted(surface), had) {
            (Some(by), _) => Some(widened(had, by)?),
            (None, Some(had)) if rounds && !proved => Some(Arc::new(Recorded {
                basis: had.basis.unproven(),
                ..*had
            })),
            (None, _) => return None,
        },
    };
    u.bound = bound;
    u.geom = to;
    Some(())
}

/// How the pcurve [`moved`] stored stands to the one it moved by whole periods: the numbers a kind
/// is moved by (a line's origin, a spline's points, an angle's start) are sums, each rounded, and
/// may be far larger than any point of the use, so that the ends as evaluated tell nothing.
struct Shift([Along; 2]);

/// A [`Shift`] in one direction.
#[derive(Clone, Copy)]
struct Along {
    /// At every parameter, how far the new image is from the old one's exact move.
    off: f64,
    /// The largest number the coordinate is evaluated from.
    from: f64,
    /// How far it moves.
    step: f64,
    /// The images over the use's interval, the old and the new; none where they have no enclosure.
    images: Option<[Ivl; 2]>,
}

impl Along {
    /// The largest coordinate of the two images, or no more than it: one of two places `step` apart
    /// is half of it from 0.
    fn place(&self) -> f64 {
        self.images.map_or_else(
            || 0.5 * self.step.abs(),
            |[was, now]| was.mag().max(now.mag()),
        )
    }

    /// `off` and what both images are read to; a direction with the same numbers is read as it was.
    fn by(&self) -> f64 {
        if self.off == 0.0 {
            return 0.0;
        }
        let read = READ * self.from.max(self.place());
        Ivl::from(self.off).add_ulp(Ivl::from(read)).hi
    }
}

/// The roundings, in units of the last place, a pcurve's coordinate is read with: its own
/// evaluation from its stored numbers and the surface's turn back into its domain, a few each.
const READ: f64 = 16.0 * f64::EPSILON;

impl Shift {
    /// The shift of `was` to `now`, by `m` of `periods` along u and v. `None` for a kind [`shifted`]
    /// does not move.
    fn of(was: &UseGeom, now: &UseGeom, m: [f64; 2], periods: [Option<f64>; 2]) -> Option<Self> {
        let [dx, dy] = [
            m[0] * periods[0].unwrap_or(0.0),
            m[1] * periods[1].unwrap_or(0.0),
        ];
        let tau = core::f64::consts::TAU;
        let m = turns_of(m, periods);
        // (how far `b` is from `a + d`, `d` itself a product rounded once; the larger of the two)
        let one = |a: f64, b: f64, d: f64| {
            if d == 0.0 && a == b {
                return (0.0, a.abs());
            }
            let off = Ivl::from(b).sub_ulp(Ivl::from(a)).sub_ulp(Ivl::from(d));
            let d = Ivl::from(d.abs()).mul_ulp(Ivl::from(f64::EPSILON));
            (Ivl::from(off.mag()).add_ulp(d).hi, a.abs().max(b.abs()))
        };
        let (was, now, over) = match (was, now) {
            (UseGeom::Point(p), UseGeom::Point(q)) => {
                let at = |p: &Point2| [Ivl::from(p.x), Ivl::from(p.y)];
                let (x, y) = (one(p.x, q.x, dx), one(p.y, q.y, dy));
                return Self::new([x, y], [dx, dy], Some([at(p), at(q)]));
            }
            (
                UseGeom::Pcurve { curve, interval },
                UseGeom::Pcurve {
                    curve: now,
                    interval: _,
                },
            ) => (curve, now, *interval),
            _ => return None,
        };
        // an angle's own coordinate and the other one, back in u and v
        let turned = |axis, own, other| match axis {
            AngleAxis::U => [own, other],
            AngleAxis::V => [other, own],
        };
        let off = match (was, now) {
            (Curve2::Line(a), Curve2::Line(b)) => {
                let (a, b) = (a.origin(), b.origin());
                [one(a.x, b.x, dx), one(a.y, b.y, dy)]
            }
            (Curve2::Nurbs(a), Curve2::Nurbs(b)) => spline_shift(a, b, [dx, dy])?,
            (Curve2::AngleLine(a), Curve2::AngleLine(b)) => {
                let (own, other, turns, period) = match a.axis() {
                    AngleAxis::U => (dx, dy, m[0], periods[0]),
                    AngleAxis::V => (dy, dx, m[1], periods[1]),
                };
                let own = if a.arcs().is_mobius() {
                    one(a.offset(), b.offset(), own)
                } else {
                    let apart = one_turn(turns, turn_of(a.arcs()), period)?;
                    on_arcs(a.arcs(), one(a.start(), b.start(), turns * tau), apart)
                };
                turned(a.axis(), own, one(a.other(), b.other(), other))
            }
            // the spline's own parameter is not moved
            (Curve2::BoostLine(a), Curve2::BoostLine(b)) => {
                let other = match a.axis() {
                    AngleAxis::U => dy,
                    AngleAxis::V => dx,
                };
                turned(a.axis(), (0.0, 0.0), one(a.other(), b.other(), other))
            }
            (Curve2::AngleWave(a), Curve2::AngleWave(b)) => [
                on_arcs(
                    a.arcs(),
                    one(a.start(), b.start(), m[0] * tau),
                    one_turn(m[0], turn_of(a.arcs()), periods[0])?,
                ),
                one(a.mean(), b.mean(), dy),
            ],
            // no sum is stored: each point is the chart's own angle and the turns it lies on
            (Curve2::OnChart(a), Curve2::OnChart(_)) => {
                let own = a.chart().periods();
                let of = |d: f64, apart: f64| {
                    let (off, from) = one(0.0, d, d);
                    (Ivl::from(off).add_ulp(Ivl::from(apart)).hi, from)
                };
                [
                    of(dx, one_turn(m[0], own[0], periods[0])?),
                    of(dy, one_turn(m[1], own[1], periods[1])?),
                ]
            }
            _ => return None,
        };
        let images = image_of(was, over).zip(image_of(now, over));
        Self::new(off, [dx, dy], images.map(|(a, b)| [a, b]))
    }

    /// The shift from each coordinate's miss and largest number, asked in a direction that does not
    /// move too: what is stored there may have been rounded again.
    fn new(of: [(f64, f64); 2], d: [f64; 2], images: Option<[[Ivl; 2]; 2]>) -> Option<Self> {
        let along = |(off, from): (f64, f64), step: f64, images| {
            (off.is_finite() && from.is_finite()).then_some(Along {
                off,
                from,
                step,
                images,
            })
        };
        let [x, y] = of;
        let (u, v) = images
            .map(|[[u0, v0], [u1, v1]]| ([u0, u1], [v0, v1]))
            .unzip();
        Some(Self([along(x, d[0], u)?, along(y, d[1], v)?]))
    }

    /// Whether the new image is the old one's move to the rounding of the place they lie at.
    fn rounds(&self) -> bool {
        self.0.iter().all(|a| a.off <= READ * a.place())
    }

    /// A certified bound (mm) on how far the point of `surface` at the new pcurve stands from the one
    /// at the old, at any one parameter, both as read: over the strip between the new image and
    /// the old one's exact move, or the same strip where the old one lies. `None` where the images
    /// have no enclosure, or the partials or the step at a cut none on either.
    fn lifted(&self, surface: &Surface) -> Option<f64> {
        let by = self.0.map(|a| a.by());
        let cut = cut_net(surface);
        let over = |strip| match &cut {
            None => speeds(surface, strip, by),
            Some(net) => {
                let (along, step) = (speeds(net, strip, by)?, net.step_over(strip)?);
                Some(Ivl::from(along).add_ulp(Ivl::from(step)).hi)
            }
        };
        let [was, now] = self.strips()?;
        over(now).or_else(|| over(was))
    }

    /// How far the surface may step at a cut between the two points at one parameter
    /// ([`Surface::step_over`]): both are read in the strip about the new image, whole periods
    /// apart. `None` where that has no bound.
    fn step(&self, surface: &Surface) -> Option<f64> {
        let Some(net) = cut_net(surface) else {
            return Some(0.0);
        };
        let [_, now] = self.strips()?;
        net.step_over(now)
    }

    /// The boxes of the old image and of the new, each out by how far the new one is from the old one's
    /// exact move and by what both are read to.
    fn strips(&self) -> Option<[Extent2d; 2]> {
        let [u, v] = self.0;
        let wide = |x: Ivl, a: Along| x.add_ulp(Ivl::new(-a.by(), a.by()));
        let of = |x: Ivl, y: Ivl| {
            let (x, y) = (wide(x, u), wide(y, v));
            Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)
        };
        let ([u0, u1], [v0, v1]) = u.images.zip(v.images)?;
        Some([of(u0, v0)?, of(u1, v1)?])
    }
}

/// The net `surface` is, a blend's its own, where that may step at the cut of a period: its two ends
/// are not the same to the bit. `None` for any other. A revolution or an extrusion has a period only
/// where a circle's or an ellipse's turn has; of an offset, a sweep or a drafted wall nothing is told,
/// and no move on them is certified, as their partials have no enclosure.
fn cut_net(surface: &Surface) -> Option<Surface> {
    let net = match surface {
        Surface::Nurbs(n) => n,
        Surface::Procedural(p) => p.exact_shared_net()?,
        _ => return None,
    };
    let steps = net.steps_at_cut(ParamAxis::U) || net.steps_at_cut(ParamAxis::V);
    steps.then(|| Surface::Nurbs(Arc::clone(net)))
}

/// A box of `c` over `over`: read whole, or in [`IMAGE_PIECES`] where that has no enclosure, as a
/// chart's curve has none over an arc whose own box holds the chart's axis.
fn image_of(c: &Curve2, over: Extent1d) -> Option<[Ivl; 2]> {
    let read = |a: f64, b: f64| {
        let p = c.enclose_over(a, b);
        (p.x.is_finite() && p.y.is_finite()).then_some([p.x, p.y])
    };
    let (a, b) = (over.min(), over.max());
    read(a, b).or_else(|| {
        let at = |i: u32| {
            if i == IMAGE_PIECES {
                b
            } else {
                a + (b - a) * (f64::from(i) / f64::from(IMAGE_PIECES))
            }
        };
        let mut whole: Option<[Ivl; 2]> = None;
        for i in 0..IMAGE_PIECES {
            let [x, y] = read(at(i), at(i + 1))?;
            whole = Some(whole.map_or([x, y], |[u, v]| [u.hull(x), v.hull(y)]));
        }
        whole
    })
}

/// The pieces [`image_of`] cuts a use into: a turn's are under a quarter turn each.
const IMAGE_PIECES: u32 = 16;

/// How far a spline's points stand from `was`'s moved by `d`, and their largest coordinate: the
/// curve is `sum N_i q_i / sum N_i w_i` of its stored `q_i = w_i P_i`, so the miss is a mean of
/// `(q'_i - q_i) / w_i - d` with positive weights, whatever they are.
fn spline_shift(was: &NurbsCurve<2>, now: &NurbsCurve<2>, d: [f64; 2]) -> Option<[(f64, f64); 2]> {
    fn stored(c: &NurbsCurve<2>) -> &[[f64; 2]] {
        c.weighted_points().unwrap_or_else(|| c.points())
    }
    let one = |(off, from): (f64, f64), a: f64, b: f64, w: f64, d: f64| {
        if d == 0.0 && a == b {
            return (off, from.max(round_up(a.abs() / w)));
        }
        let step = Ivl::from(b).sub_ulp(Ivl::from(a));
        let miss = step.sub_ulp(Ivl::from(d).mul_ulp(Ivl::from(w)));
        let miss = Ivl::from(miss.mag()).div_ulp(Ivl::from(w));
        let product = Ivl::from(d.abs()).mul_ulp(Ivl::from(f64::EPSILON));
        (
            off.max(miss.add_ulp(product).hi),
            from.max(round_up(a.abs().max(b.abs()) / w)),
        )
    };
    let mut out = [(0.0_f64, 0.0_f64); 2];
    for (i, (&[ax, ay], &[bx, by])) in stored(was).iter().zip(stored(now)).enumerate() {
        let w = was.weights().map_or(Some(1.0), |w| w.get(i).copied());
        let w = w.filter(|w| *w > 0.0)?;
        let [x, y] = out;
        out = [one(x, ax, bx, w, d[0]), one(y, ay, by, w, d[1])];
    }
    Some(out)
}

/// An angle's miss and largest number, in the parameter of quarter `arcs`: the angle turns by at most
/// [`Arcs::rates_most`] at an arc's middle, and slower by `1 + tan^2(pi / 8)`, under 1.172, at its ends.
/// `apart` is what its turns miss the surface's by, in the parameter already ([`one_turn`]).
fn on_arcs(arcs: Arcs, (off, from): (f64, f64), apart: f64) -> (f64, f64) {
    let [most, _] = arcs.rates_most();
    let slowest = Ivl::from(1.25).div_ulp(Ivl::from(most));
    let on = |x: f64| slowest.mul_ulp(Ivl::from(x)).hi;
    (Ivl::from(on(off)).add_ulp(Ivl::from(apart)).hi, on(from))
}

/// `geom` moved by `m` whole `periods` along u and v.
fn moved(geom: &UseGeom, m: [f64; 2], periods: [Option<f64>; 2]) -> Option<UseGeom> {
    let d = turned_by(m, periods);
    Some(match geom {
        UseGeom::Point(p) => UseGeom::Point(*p + d),
        UseGeom::Pcurve { curve, interval } => UseGeom::Pcurve {
            curve: shifted(curve, m, periods)?,
            interval: *interval,
        },
    })
}

/// How [`Draft::loop_uses`] treats a use with no exact pcurve.
enum Mode<'a> {
    /// It refuses ([`PcurveWriteError::NeedsFit`]). An exact form of a curve that one of
    /// these proves near the surface gets a [`UseProof`]. A near form's gap is measured
    /// under these proofs ([`standing_off_under`]).
    Exact(&'a [OnSurface], Proofs),
    /// It projects a curve within this distance (mm), [`Draft::write_pcurves_projecting`].
    Project(f64),
    /// It fits, [`Draft::fitted_loops`].
    Fit(Fitter<'a>),
}

impl Mode<'_> {
    /// The curves proved near the surface, for the exact forms.
    fn near(&self) -> &[OnSurface] {
        match self {
            Self::Exact(near, _) => near,
            Self::Fit(f) => f.near,
            Self::Project(_) => &[],
        }
    }
}

/// What a writer wrote of a face's loops ([`Draft::exact_loops_proved`],
/// [`Draft::fitted_loops_proved`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Written {
    /// The loop records, for [`Draft::add_face`].
    pub records: Vec<LoopRecord>,
    /// The edges fitted, as [`Draft::fitted_loops`] reports them.
    pub fitted: Vec<FittedUse>,
    /// What the writer proved of the uses it wrote, for the body's check.
    pub proofs: Vec<UseProof>,
}

/// The fitting writer's state over one face: the budget, the fits made so far (an edge
/// used twice, a seam, is fitted once) and what it reports.
struct Fitter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// Whether a fit's span gaps are proved or, where seen well within the aim, deferred
    /// ([`PcurveAim::with_proofs`]).
    proofs: Proofs,
    /// The pcurves given, by edge and whether the use runs forward.
    given: BTreeMap<(EdgeId, bool), &'a Given>,
    /// Where uses are known to run on the surface, by edge and whether the use is forward.
    starts: BTreeMap<(EdgeId, bool), PcurveStart>,
    /// The place the use being written is followed from: its own known one, or where the use
    /// before it in the loop ends ([`Draft::loop_uses`]).
    from: Option<PcurveStart>,
    /// The face's own tolerance, where its caller states one ([`Draft::fitted_loops_in_face`]).
    face: Option<Length>,
    /// An edge its caller proved to stand within a distance of the surface, past its own record
    /// ([`Draft::write_pcurves_fitting_within`]).
    stands: Option<(EdgeId, Length)>,
    /// As [`Mode::Exact`]'s, for the uses with an exact form.
    near: &'a [OnSurface],
    /// The first fit made of each edge on this surface, which its other uses take.
    done: BTreeMap<EdgeId, Fit>,
    out: Vec<FittedUse>,
}

/// One edge's fit on the face: its pcurve, the bound recorded on the use, and the bound
/// proved where every span came within the aim.
#[derive(Clone)]
struct Fit {
    pc: Curve2,
    recorded: Option<Arc<Recorded>>,
    proof: Option<Length>,
}

/// What the fitting writer's caller knows of a face's uses: the pcurves given, the places uses
/// run at, the face's own tolerance, and an edge proved to stand within a distance of the
/// surface ([`Fitter`]).
type Known<'a> = (
    &'a [Given],
    &'a [Start],
    Option<Length>,
    Option<(EdgeId, Length)>,
);

/// A projection's pcurve writer ([`pcurve_of_projection`], [`flat_projection`]).
type Project = fn(&Curve, &Surface, Extent1d, Resolution, Length) -> Result<Curve2, PcurveError>;

/// D10's parts for one edge (mm): the zone, the edge's reach (its recorded accuracy or
/// the zone) and its recorded accuracy if it has one.
#[derive(Clone, Copy)]
struct Target {
    zone: f64,
    re: f64,
    rec: Option<f64>,
    /// Whether `re` is what the caller proved ([`Fitter::stands`]), not what the edge records.
    stands: bool,
}

impl Fitter<'_> {
    /// The known place of the use `(edge, sense)`.
    fn known(&self, (edge, sense): (EdgeId, Sense)) -> Option<PcurveStart> {
        self.starts.get(&(edge, sense == Sense::Forward)).copied()
    }

    /// `curve`'s pcurve on `surface` over `interval` as the exact form of its nearest-point
    /// projection (`pcurve_of_projection`: a cylinder's ruling for a line along its axis),
    /// its gap certified within D10's sum (the edge's reach and the zone), so no edge's
    /// accuracy is raised: for a curve off the surface by up to the tolerance, where a
    /// spline aimed at half the zone cannot come within it (PF46, the pin's #23685). `None`
    /// where there is no such form or its gap is not certified within the sum; the caller
    /// fits. `project` is the projection asked: [`pcurve_of_projection`], or
    /// [`flat_projection`] where a chart's form off a flat chart would cost more than the fit
    /// (PF3558).
    fn projected(
        &mut self,
        (edge, curve, surface, interval, res): (EdgeId, &Curve, &Surface, Extent1d, Resolution),
        t: Target,
        project: Project,
    ) -> Option<Fit> {
        if let Some(done) = self.done.get(&edge) {
            return Some(done.clone());
        }
        // Exact forms only: a line or conic on an analytic surface. A spline curve, or a spline
        // or procedural surface has none, and its chart's projection costs a fit's work
        // before the fit (a fillet's spline rail on a cylinder).
        let analytic = !matches!(curve, Curve::Nurbs(_))
            && !matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_));
        if !analytic {
            return None;
        }
        let sum = t.re + t.zone;
        // A line along a cone's ruling run past the apex: the pin's line between the ends'
        // feet (`along`'s candidate on the NURBS patch, `eval/pcurve.rs` ~803, not
        // `On::exact`, which runs on past the apex), the far one at the apex (its
        // projection stands still past the apex, row PF2928). Chosen from the geometry; its gap is certified below as any other's.
        let pc = match ruling_past_apex(curve, surface, interval) {
            Some(pc) => pc,
            None => project(curve, surface, interval, res, Length::from_mm(sum)).ok()?,
        };
        self.certified(edge, curve, surface, interval, pc, t)
    }

    /// `curve`'s pcurve on `surface` over `interval` as the surface's near circle
    /// (`scx_surface::near_form`: a parallel, a sphere's meridian or a torus's tube circle
    /// within D10's sum of the circle, or a procedural revolution's generator turned), its gap certified within that sum as
    /// [`projected`](Self::projected)'s: for a circle the exact writer read within the
    /// tolerance at every sample but with no form on the surface, off its nearest exact
    /// form by more than `NEAR` (PF2899: a ball's seam on a ball 5.623e-6 beside it, the
    /// meridian's gap the centres' distance). The writer picks this from that cause up
    /// front; it is not tried after a projection. `None` where there is no such circle, where
    /// it would turn an end beside a pole ([`turns_beside_pole`], asked before the gap's
    /// search), or where its gap is not certified within the sum; the caller fits. `held` is
    /// what holds each end of `interval`.
    fn near(
        &mut self,
        edge: EdgeId,
        curve: &Curve,
        surface: &Surface,
        interval: Extent1d,
        t: Target,
        held: &[Held; 2],
    ) -> Option<Fit> {
        if let Some(done) = self.done.get(&edge) {
            return Some(done.clone());
        }
        let pc = scx_surface::near_form(curve, surface, interval, Length::from_mm(t.re + t.zone))?;
        if turns_beside_pole(surface, curve, &pc, interval, t, held) {
            return None;
        }
        self.certified(edge, curve, surface, interval, pc, t)
    }

    /// The pcurve of a ball's circle or spline that ends beside a pole, up to a zone off it: the fit
    /// of the ball's curve beside it that ends at the pole itself ([`circle_to_pole`],
    /// [`spline_to_poles`]), its gap stated within D10's sum. The curve followed to the letter
    /// goes round the pole there in no length at all, and a pcurve so fitted turns sharply next to
    /// its end (the check's `TrimShape` `Sharp`, rows PF7666 and PF10296). `None` for any other
    /// curve, and where the gap is not so stated; the caller fits the curve.
    ///
    /// A spline's gap is the fit's own bound with the most the spline was moved by
    /// ([`spline_to_poles`]), so it is proved where the fit is and deferred where that is
    /// ([`Proofs::Sample`]). A circle's is searched for, and a spline's whose move is not bounded.
    ///
    /// # Errors
    ///
    /// [`FitCause::Exhausted`] and [`FitCause::Stopped`], which are no answer about the curve.
    // perf: a curve on a ball that ends within a zone of a pole: for a circle, and for a spline
    // whose move is not bounded or whose summed bound is past D10's sum, one gap search past the
    // fit's.
    fn ended_at_pole(
        &mut self,
        edge: EdgeId,
        (curve, surface, interval): (&Curve, &Surface, Extent1d),
        res: Resolution,
        t: Target,
        held: [Option<(Point3, f64)>; 2],
    ) -> Result<Option<Fit>, FitCause> {
        if let Some(done) = self.done.get(&edge) {
            return Ok(Some(done.clone()));
        }
        let beside = match (curve, surface) {
            (Curve::Nurbs(c), Surface::Sphere(ball)) => {
                spline_to_poles(c, ball, interval, t.zone, held, self.budget, self.stop)?
                    .map(|(c, moved)| (Curve::Nurbs(Arc::new(c)), moved))
            }
            _ => circle_to_pole(curve, surface, interval, t.zone, held)
                .map(|c| (Curve::Circle(c), None)),
        };
        let Some((beside, moved)) = beside else {
            return Ok(None);
        };
        let aim = PcurveAim::within(t.zone / 4.0).with_proofs(self.proofs);
        let fit = spline_pcurve(&beside, surface, interval, aim, res, self.budget, self.stop);
        let fit = match fit {
            Ok(fit) => fit,
            Err(PcurveFitError::Exhausted(x)) => return Err(FitCause::Exhausted(x)),
            Err(PcurveFitError::Stopped) => return Err(FitCause::Stopped),
            // A fit that missed its aim because its search was ended says so by the budget and flag.
            Err(_) => return self.ended().map(|()| None),
        };
        let sum = t.re + t.zone;
        let bound = moved.map(|by| (fit.bound + by).next_up());
        if let Some(bound) = bound.filter(|b| *b <= sum) {
            let pc = fit.curve();
            // As [`Self::certified`] refuses it.
            if ends_at_pole(surface, curve, interval, sum)
                && dog_legs(surface, &pc, interval, (sum, t.zone))
            {
                return Ok(None);
            }
            return Ok(self.stated(edge, pc, bound, fit.deferred));
        }
        let found = self.certified(edge, curve, surface, interval, fit.curve(), t);
        if found.is_none() {
            self.ended()?;
        }
        Ok(found)
    }

    /// Whether the work limit or the caller has ended this face's searches: a form not found then
    /// is not one that is not there.
    fn ended(&mut self) -> Result<(), FitCause> {
        self.stop.check().map_err(|_| FitCause::Stopped)?;
        self.budget.charge(0).map_err(FitCause::Exhausted)
    }

    /// `pc` as `curve`'s pcurve on `surface` where its certified gap is within D10's sum
    /// (the edge's reach and the zone), recorded at that gap with no edge's accuracy
    /// raised; `None` past the sum or where the gap is not certified.
    fn certified(
        &mut self,
        edge: EdgeId,
        curve: &Curve,
        surface: &Surface,
        interval: Extent1d,
        pc: Curve2,
        t: Target,
    ) -> Option<Fit> {
        let sum = t.re + t.zone;
        // Not a form the check reads as a dog-leg at a pole the curve ends at (PF3997: a
        // weld's circle, off the ball by its gap, cut beside the pole): the fit holds `u`
        // there. Asked before the gap's search, and before the form is kept for the edge.
        if ends_at_pole(surface, curve, interval, sum)
            && dog_legs(surface, &pc, interval, (sum, t.zone))
        {
            return None;
        }
        let gap = certified_gap(
            surface,
            &pc,
            curve,
            &interval,
            t.zone * PROJECTED_GAP_WIDTH,
            self.budget,
            self.stop,
        )
        .ok()?;
        let bound = gap.upper();
        if bound.is_nan() || bound > sum {
            return None;
        }
        self.stated(edge, pc, bound, false)
    }

    /// `pc` recorded as `edge`'s pcurve at the gap `bound`, within D10's sum: proved, or, where it
    /// is `deferred`, read from samples and owed ([`Owed::PcurveEdgeGap`]).
    fn stated(&mut self, edge: EdgeId, pc: Curve2, bound: f64, deferred: bool) -> Option<Fit> {
        let acc = Accuracy::new(Length::from_mm(bound))?;
        // The curve is off the surface (`pcurve_of` refused it), so the use says by how much,
        // inside the zone too (01 §2.1).
        let basis = if deferred {
            Basis::Deferred {
                owed: Owed::PcurveEdgeGap,
            }
        } else {
            Basis::Certified(crate::use_proof::certificate(Length::from_mm(bound)))
        };
        let recorded = Some(Arc::new(Recorded { acc, basis }));
        self.out.push(FittedUse {
            edge,
            bound,
            proved: true,
            deferred,
            fits: 0,
            raise: None,
        });
        let fit = Fit {
            pc,
            recorded,
            proof: (!deferred).then(|| Length::from_mm(bound)),
        };
        self.done.entry(edge).or_insert_with(|| fit.clone());
        Some(fit)
    }

    /// How far `curve` is off `surface` over `interval`, certified within `sum` (D10's sum,
    /// the edge's reach and the zone), from the fit's `bracket`: the fit decides its gap
    /// against its own aim only, so where that bracket still straddles `sum` the gap is
    /// asked against `sum` itself. The bracket's upper end where it is within `sum`;
    /// [`FitCause::OffSurface`] with the bracket reached where the curve is off past `sum`,
    /// [`FitCause::AtAim`] where the search leaves that undecided, `sum` in its bracket.
    /// Where the caller proved the reach ([`Fitter::stands`]) `sum` may be many times the
    /// distance, and a bracket within it is no measure of it: the distance is then searched to
    /// a share of the zone, since the fit's aim and the bound recorded follow from it.
    // perf: a second gap search, from the start rather than carried on from the fit's
    // (`curve_surface_gap_then`): it runs only where the fit refused the curve off its
    // surface with a bracket straddling `sum`, a refusal before (PF2028).
    fn off_by(
        &mut self,
        curve: &Curve,
        surface: &Surface,
        interval: Extent1d,
        bracket: Bracket,
        t: Target,
    ) -> Result<f64, FitCause> {
        let sum = t.re + t.zone;
        match bracket.exceeds(sum) {
            Some(false) if !t.stands => return Ok(bracket.upper()),
            Some(true) => return Err(FitCause::OffSurface { bracket }),
            _ => {}
        }
        let aim = if t.stands {
            Aim::Bound {
                allowance: sum,
                width: t.zone * PROJECTED_GAP_WIDTH,
            }
        } else {
            Aim::near(sum)
        };
        match curve_surface_gap(curve, &interval, surface, aim, self.budget, self.stop) {
            Ok(b)
            | Err(GapError::Undecided {
                reached: b,
                why: Short::Precision,
            }) => match b.exceeds(sum) {
                Some(false) => Ok(b.upper()),
                Some(true) => Err(FitCause::OffSurface { bracket: b }),
                None => Err(FitCause::AtAim { bracket: b }),
            },
            Err(e) => Err(FitCause::from_fit(&PcurveFitError::from(e))),
        }
    }

    /// `curve`'s pcurve on `surface` over `interval`, fitted to D10's aim: the
    /// approximation tolerance (half the zone) plus the edge's recorded accuracy (a face
    /// records none: its surface is exact). A curve off the surface by a certified `G` within the edge's reach and
    /// the zone is fitted once more at the aim plus `G` (D10's third part). A search the
    /// cap ends first still leaves certified span gaps: their largest is recorded,
    /// `Unproven`.
    fn fit(
        &mut self,
        edge: EdgeId,
        curve: &Curve,
        surface: &Surface,
        interval: Extent1d,
        res: Resolution,
        t: Target,
    ) -> Result<Fit, PcurveWriteError> {
        if let Some(done) = self.done.get(&edge) {
            return Ok(done.clone());
        }
        let fail = |cause| PcurveWriteError::Fit { edge, cause };
        let aim = t.zone / 2.0 + t.rec.unwrap_or(0.0);
        let mut g = 0.0;
        let mut first = true;
        let (fit, proved) = loop {
            let within = aim + g;
            let r = spline_pcurve(
                curve,
                surface,
                interval,
                PcurveAim {
                    start: self.from,
                    ..PcurveAim::within(within).with_proofs(self.proofs)
                },
                res,
                self.budget,
                self.stop,
            );
            match r {
                Ok(f) => break (f, true),
                Err(PcurveFitError::Missed { fit, .. }) if fit.bound.is_finite() => {
                    break (*fit, false);
                }
                // Off past the aim, or not told from it (row PF8341): the larger fit's size is
                // the distance's upper end either way, and that fit has its own bound.
                Err(PcurveFitError::OffSurface { bracket } | PcurveFitError::AtAim { bracket })
                    if first =>
                {
                    first = false;
                    g = self
                        .off_by(curve, surface, interval, bracket, t)
                        .map_err(fail)?;
                }
                Err(PcurveFitError::CrossesPole { at }) => {
                    return Err(PcurveWriteError::CrossesPole { edge, at });
                }
                Err(cause) => return Err(fail(FitCause::from_fit(&cause))),
            }
        };
        let bound = fit.bound;
        let acc = Accuracy::new(Length::from_mm(bound)).ok_or_else(|| fail(FitCause::NotFinite))?;
        let cert = Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(bound),
            method: Method::Interval,
            reads: Reads::NONE,
        };
        // Fast mode: a fit some span of which states twice its sampled distance instead of
        // its proved gap records that the proof was skipped (research 99, PF2481).
        let basis = if fit.deferred {
            Basis::Deferred {
                owed: Owed::PcurveEdgeGap,
            }
        } else if proved {
            Basis::Certified(cert)
        } else {
            Basis::Unproven(cert)
        };
        // A fit is never exact, so its use says by how much inside the zone too (01 §2.1).
        let recorded = Some(Arc::new(Recorded { acc, basis }));
        // Lost accuracy is a raise past D10's sum, or wherever the bound is unproven.
        let sum = t.re + t.zone + g;
        let raise = (!proved || bound > sum)
            .then(|| Accuracy::new(Length::from_mm(t.re)))
            .flatten()
            .map(|before| Raise {
                entity: edge.into(),
                before,
                after: acc,
            });
        let pc = fit.curve();
        self.out.push(FittedUse {
            edge,
            bound,
            proved,
            deferred: fit.deferred,
            fits: fit.fits,
            raise,
        });
        // A proved fit's bound is the use's proof, recorded or not; a deferred one's is no
        // proof, so the check proves the use.
        let proof = (proved && !fit.deferred).then(|| Length::from_mm(bound));
        let fit = Fit {
            pc,
            recorded,
            proof,
        };
        self.done.entry(edge).or_insert_with(|| fit.clone());
        Ok(fit)
    }
}

/// A use's pcurve its caller already holds ([`Draft::fitted_loops`]): the operand's own
/// pcurve of a boundary piece, or the pcurve the general intersector traced and certified
/// beside a section's 3D curve, on the same parameter (`BO23c`). The fitting writer takes it
/// where it would otherwise fit: for a use of a curve edge with no exact pcurve, and for a
/// collapsed edge at no pole the writer knows (a NURBS face's pole line), in place of the
/// point it would write. It is moved by whole periods and joined like any other use;
/// `bound` is recorded on the use as it is; a curve edge's with none gets the gap the writer
/// finds, if it has one.
#[derive(Debug, Clone, PartialEq)]
pub struct Given {
    /// The edge.
    pub edge: EdgeId,
    /// The use's sense.
    pub sense: Sense,
    /// Its pcurve on the face's surface, over the edge's parameter (a collapsed edge's over
    /// its own interval).
    pub pcurve: Curve2,
    /// The interval a collapsed edge's pcurve runs over; a curve edge's use runs over its
    /// edge's interval.
    pub interval: Extent1d,
    /// The record it carries, `None` where its caller knows of none.
    pub bound: Option<Arc<Recorded>>,
}

/// A place where a use is known to run on its face's surface
/// ([`Draft::write_pcurves_fitting_from`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Start {
    /// The edge.
    pub edge: EdgeId,
    /// The use's sense.
    pub sense: Sense,
    /// The edge's parameter, in its interval, and the uv there.
    pub from: PcurveStart,
}

impl FaceRecord {
    /// Every pcurve use on this face whose edge satisfies `keep`, packaged as [`Given`] for
    /// [`Draft::fitted_loops`] and [`Draft::write_pcurves_fitting_given`]. Collapsed point
    /// uses ([`UseGeom::Point`]) are skipped.
    #[must_use]
    pub fn given_where(&self, mut keep: impl FnMut(EdgeId) -> bool) -> Vec<Given> {
        self.loops
            .iter()
            .flat_map(|lp| lp.uses.iter())
            .filter(|u| keep(u.edge))
            .filter_map(|u| match &u.geom {
                UseGeom::Pcurve { curve, interval } => Some(Given {
                    edge: u.edge,
                    sense: u.sense,
                    pcurve: curve.clone(),
                    interval: *interval,
                    bound: u.bound.clone(),
                }),
                UseGeom::Point(_) => None,
            })
            .collect()
    }
}

/// An edge the fitting writer fitted ([`Draft::fitted_loops`]), once however many uses it
/// has on the face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FittedUse {
    /// The edge.
    pub edge: EdgeId,
    /// The certified gap of its pcurve's image from its curve, `|S(p(t)) - C(t)|` (mm):
    /// the largest of the fit's span bounds.
    pub bound: f64,
    /// Whether every span came within the aim (`Certified`); otherwise the search's cap
    /// ended it first and the bound is recorded `Unproven` (77 §1.3).
    pub proved: bool,
    /// Whether some span's gap was stated from its samples under [`Proofs::Defer`]
    /// ([`FittedPcurve::deferred`](scx_surface::FittedPcurve::deferred)): `bound` is then an
    /// estimate, recorded
    /// `Deferred { PcurveEdgeGap }`.
    pub deferred: bool,
    /// How many fits the search made: none for an exact projection, its bound the curve's
    /// certified gap off the surface ([`PROJECTED_GAP_WIDTH`]).
    pub fits: usize,
    /// The edge's raise, where the bound is unproven or past D10's sum (the edge's reach,
    /// the zone and a certified off-surface gap).
    pub raise: Option<Raise>,
}

/// Why the fitting writer could not fit a pcurve: [`PcurveFitError`]'s causes, less the
/// fit itself (a search the cap ended is recorded, not refused).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FitCause {
    /// The interval is a single parameter or not finite.
    EmptyInterval {
        /// Its start.
        at: f64,
    },
    /// The aim is not a positive distance (an accuracy not finite).
    Aim {
        /// The distance.
        within: f64,
    },
    /// The curve is off the surface by `bracket`, whose lower end reached the fit's cutoff within its
    /// search's width ([`PcurveFitError::OffSurface`]), or is past D10's sum.
    OffSurface {
        /// The distance's bracket.
        bracket: Bracket,
    },
    /// Whether the curve is off the surface is not decided: `bracket` holds the threshold it was
    /// asked at, the fit's cutoff ([`PcurveFitError::AtAim`]) or D10's sum.
    AtAim {
        /// The distance's bracket.
        bracket: Bracket,
    },
    /// The face is procedural.
    ProceduralFace,
    /// The curve's uv on a NURBS face jumps at `at`.
    Jumps {
        /// The curve's parameter.
        at: f64,
    },
    /// A search inside the fit failed.
    Defect {
        /// What failed.
        reason: &'static str,
    },
    /// The curve's angle has no line near it ([`PcurveFitError::WideBand`]).
    WideBand,
    /// The curve ends on the surface's axis at `at`.
    PoleTangent {
        /// The curve's parameter.
        at: f64,
    },
    /// The curve, its uv or the fit's bound is not finite.
    NotFinite,
    /// The fit's own cause.
    Fit(FitError),
    /// The budget ran out while spans were fitted or checked.
    Exhausted(Exhausted),
    /// The caller stopped it.
    Stopped,
    /// The search ended with no finite bound.
    Missed {
        /// What ran out.
        ended: Ended,
        /// The control points of the last fit made.
        points: usize,
    },
}

impl FitCause {
    /// The cause of the fit's refusal `e`.
    #[must_use]
    pub fn from_fit(e: &PcurveFitError) -> Self {
        match *e {
            PcurveFitError::EmptyInterval { at } => Self::EmptyInterval { at },
            PcurveFitError::Aim { within } => Self::Aim { within },
            PcurveFitError::OffSurface { bracket } => Self::OffSurface { bracket },
            PcurveFitError::AtAim { bracket } => Self::AtAim { bracket },
            PcurveFitError::ProceduralFace => Self::ProceduralFace,
            PcurveFitError::Jumps { at } => Self::Jumps { at },
            PcurveFitError::Defect { reason } => Self::Defect { reason },
            PcurveFitError::WideBand => Self::WideBand,
            PcurveFitError::PoleTangent { at } => Self::PoleTangent { at },
            PcurveFitError::Fit(f) => Self::Fit(f),
            PcurveFitError::Exhausted(x) => Self::Exhausted(x),
            PcurveFitError::Stopped => Self::Stopped,
            PcurveFitError::Missed { ended, ref fit } => Self::Missed {
                ended,
                points: fit.pcurve.points().len(),
            },
            // A pole crossing is the writer's own `CrossesPole`, mapped before this.
            PcurveFitError::CrossesPole { .. } => Self::Defect {
                reason: "pole crossing past the exact writer",
            },
            _ => Self::NotFinite,
        }
    }

    /// The cause's kind (research 62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::EmptyInterval { .. }
            | Self::Aim { .. }
            | Self::OffSurface { .. }
            | Self::Jumps { .. }
            | Self::NotFinite => ErrorKind::Refused,
            // A curve whose angle no line is near (`PcurveFitError::WideBand`) is the fitter's
            // limit, not a fault in the caller's topology (BO40a); so is a curve that leaves
            // the axis along it, whose angle the fit takes no limit of
            // (`PcurveFitError::PoleTangent`'s own kind, row `PF3739`).
            Self::ProceduralFace
            | Self::AtAim { .. }
            | Self::Missed { .. }
            | Self::WideBand
            | Self::PoleTangent { .. } => ErrorKind::Unsupported,
            Self::Fit(e) => e.kind(),
            Self::Defect { .. } => ErrorKind::Defect,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::EmptyInterval { .. } => "fit_pcurve_interval_empty",
            Self::Aim { .. } => "fit_pcurve_bad_aim",
            Self::OffSurface { .. } => "fit_pcurve_off_surface",
            Self::AtAim { .. } => "fit_pcurve_at_aim",
            Self::ProceduralFace => "fit_pcurve_procedural_face",
            Self::Jumps { .. } => "fit_pcurve_jumps",
            Self::Defect { .. } => "fit_pcurve_defect",
            Self::WideBand => "fit_pcurve_wide_band",
            Self::PoleTangent { .. } => "fit_pcurve_pole_tangent",
            Self::NotFinite => "fit_pcurve_not_finite",
            Self::Fit(e) => e.name(),
            Self::Exhausted(_) => "fit_pcurve_exhausted",
            Self::Stopped => "fit_pcurve_stopped",
            Self::Missed { .. } => "fit_pcurve_missed",
        }
    }
}

impl fmt::Display for FitCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyInterval { at } => write!(f, "interval at {at} is empty"),
            Self::Aim { within } => write!(f, "aim {within} is not a positive distance"),
            Self::OffSurface { bracket } => write!(
                f,
                "curve is off the surface by {}..{} mm, which reaches the fit's cutoff within its \
                 search width",
                bracket.lower(),
                bracket.upper()
            ),
            Self::AtAim { bracket } => write!(
                f,
                "curve is {}..{} mm off the surface: the fit could not decide at its working \
                 threshold",
                bracket.lower(),
                bracket.upper()
            ),
            Self::ProceduralFace => f.write_str("fit on a procedural face is not built"),
            Self::Jumps { at } => write!(f, "curve's uv on the NURBS face jumps at {at}"),
            Self::Defect { reason } => write!(f, "fit failed inside: {reason}"),
            Self::WideBand => f.write_str("curve's angle has no line near it"),
            Self::PoleTangent { at } => write!(f, "curve ends on the surface's axis at {at}"),
            Self::NotFinite => f.write_str("curve, uv or bound is not finite"),
            Self::Fit(e) => write!(f, "{e}"),
            Self::Exhausted(_) => {
                f.write_str("the work limit was reached while fitting the edge's curve on the face")
            }
            Self::Stopped => f.write_str("stopped"),
            Self::Missed { ended, points } => write!(
                f,
                "search ended with no finite bound at {points} control points: {ended}"
            ),
        }
    }
}

impl Draft {
    /// The loop records of a face on `surface` as [`Draft::exact_loops`] writes them,
    /// except a use whose edge has no exact pcurve there (what `exact_loops` refuses as
    /// [`PcurveWriteError::NeedsFit`]): that one gets a B-spline pcurve fitted to D10's
    /// aim ([`spline_pcurve`]; research 77 §FT6, BR9), and its bound records the fit's
    /// certified gap, `Certified`, or `Unproven` where the search's cap ended it first,
    /// inside the zone too (a fit is never exact). Each fitted edge is returned once, in loop order,
    /// with its raise where the gap is past D10's sum or unproven. A use with an exact
    /// pcurve does no fitting work: it is written as `exact_loops` writes it. A use
    /// `given` names (by edge and sense) takes its [`Given`] pcurve instead of a fit.
    ///
    /// Under [`Proofs::Defer`] (the caller's `cx.settings.proofs`) a fit's span seen well
    /// within the aim is not proved ([`PcurveAim::with_proofs`]), and the use's bound is
    /// recorded `Deferred { PcurveEdgeGap }`; the fits, raises and refusals are as under
    /// [`Proofs::Prove`] but where a proof would have refined a span the samples passed.
    ///
    /// # Errors
    ///
    /// As [`Draft::exact_loops`], less `NeedsFit`, and [`PcurveWriteError::Fit`] where the
    /// fit itself refuses (a NURBS face's uv that jumps, a procedural face, `stop` set
    /// before any span was certified).
    #[allow(clippy::too_many_arguments)]
    pub fn fitted_loops(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        given: &[Given],
        doc: &Document,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<LoopRecord>, Vec<FittedUse>), PcurveWriteError> {
        let (alone, fitted) =
            self.fitted_loops_alone(surface, loops, given, doc, proofs, budget, stop)?;
        Ok((placed(surface, alone)?, fitted))
    }

    /// As [`Draft::fitted_loops`], on a face whose own tolerance is `face` (a record's: the
    /// pin's face zone tolerance, the least of its loops' edges' and vertex loops' vertices'
    /// zones and the body's). A [`Given`] trim is then held to its edge's reach plus `face`, the
    /// tube of the pin's Edge test 13, rather than plus the zone; a `face` within the zone is
    /// the zone.
    ///
    /// # Errors
    ///
    /// As [`Draft::fitted_loops`].
    #[allow(clippy::too_many_arguments)]
    pub fn fitted_loops_in_face(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        given: &[Given],
        face: Length,
        doc: &Document,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<LoopRecord>, Vec<FittedUse>), PcurveWriteError> {
        let (alone, fitted) = self.fitted_loops_near(
            surface,
            loops,
            (given, &[], Some(face), None),
            &[],
            *doc,
            proofs,
            budget,
            stop,
        )?;
        Ok((placed(surface, alone)?, fitted))
    }

    /// As [`Draft::fitted_loops`], with the proofs of the uses written ([`UseProof`]): a
    /// proved fit's, and an exact form's of a curve one of `near` proves near `surface`.
    ///
    /// # Errors
    ///
    /// As [`Draft::fitted_loops`].
    #[allow(clippy::too_many_arguments)]
    pub fn fitted_loops_proved(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        given: &[Given],
        near: &[OnSurface],
        doc: &Document,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Written, PcurveWriteError> {
        let (alone, fitted) = self.fitted_loops_near(
            surface,
            loops,
            (given, &[], None, None),
            near,
            *doc,
            proofs,
            budget,
            stop,
        )?;
        self.placed_proved(surface, alone, fitted)
    }

    /// As [`Draft::exact_loops`], with the proofs of the uses written ([`UseProof`]): an
    /// exact form's of a curve one of `near` proves near `surface`.
    ///
    /// # Errors
    ///
    /// As [`Draft::exact_loops`].
    pub fn exact_loops_proved(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        near: &[OnSurface],
        doc: &Document,
    ) -> Result<Written, PcurveWriteError> {
        let res = doc.resolution();
        let alone = loops
            .iter()
            .enumerate()
            .map(|(lp, uses)| {
                self.loop_uses(
                    surface,
                    lp,
                    uses,
                    res,
                    &mut Mode::Exact(near, Proofs::Prove),
                )
            })
            .collect::<Result<Vec<_>, _>>()?;
        self.placed_proved(surface, alone, Vec::new())
    }

    /// [`placed`] of `alone`, with a proof of each use the writer proved, bound to the values
    /// it was written with.
    fn placed_proved(
        &self,
        surface: &Surface,
        alone: Vec<ExactLoop>,
        fitted: Vec<FittedUse>,
    ) -> Result<Written, PcurveWriteError> {
        // Of each use as written, before placing: a loop that placing moves by a period
        // has new pcurves, which the proofs do not answer, so the check proves them.
        let mut proofs = Vec::new();
        for l in &alone {
            for (u, gap) in l.record.uses.iter().zip(&l.proofs) {
                let (Some(gap), UseGeom::Pcurve { curve: pc, .. }) = (gap, &u.geom) else {
                    continue;
                };
                let Some(EdgeShape::Curve { curve, interval }) =
                    self.edge(u.edge).and_then(super::view::Edge::shape)
                else {
                    continue;
                };
                proofs.push(UseProof::new(
                    u.edge,
                    surface.clone(),
                    curve.clone(),
                    *interval,
                    pc.clone(),
                    *gap,
                ));
            }
        }
        let records = placed(surface, alone)?;
        Ok(Written {
            records,
            fitted,
            proofs,
        })
    }

    /// Each of `loops` written alone, as [`Draft::exact_loop`] writes one, except that a
    /// use with no exact pcurve is fitted as [`Draft::fitted_loops`] fits it; an edge used
    /// in several of the loops (a cut both pieces of a face run along) is fitted once.
    /// So `fitted_loops` of some loops is [`placed`] of these, and a caller that sorts
    /// loops into faces first (the Boolean's trace) writes each loop once.
    ///
    /// # Errors
    ///
    /// As [`Draft::fitted_loops`], less the placing.
    #[allow(clippy::too_many_arguments)]
    pub fn fitted_loops_alone(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        given: &[Given],
        doc: &Document,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<ExactLoop>, Vec<FittedUse>), PcurveWriteError> {
        self.fitted_loops_near(
            surface,
            loops,
            (given, &[], None, None),
            &[],
            *doc,
            proofs,
            budget,
            stop,
        )
    }

    /// [`Draft::fitted_loops_alone`], an exact form proved where `near` proves its curve.
    #[allow(clippy::too_many_arguments)]
    fn fitted_loops_near(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        (given, starts, face, stands): Known<'_>,
        near: &[OnSurface],
        doc: Document,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<ExactLoop>, Vec<FittedUse>), PcurveWriteError> {
        let res = doc.resolution();
        // the first given of a use counts
        let given = (given.iter().rev())
            .map(|g| ((g.edge, g.sense == Sense::Forward), g))
            .collect();
        let mut mode = Mode::Fit(Fitter {
            budget,
            stop,
            proofs,
            given,
            starts: starts
                .iter()
                .map(|s| ((s.edge, s.sense == Sense::Forward), s.from))
                .collect(),
            from: None,
            face,
            stands,
            near,
            done: BTreeMap::new(),
            out: Vec::new(),
        });
        let mut alone = Vec::with_capacity(loops.len());
        for (lp, uses) in loops.iter().enumerate() {
            alone.push(self.loop_uses(surface, lp, uses, res, &mut mode)?);
        }
        let Mode::Fit(fitter) = mode else {
            unreachable!("the mode is set to fit above")
        };
        Ok((alone, fitter.out))
    }

    /// Writes every use of `face` as [`Draft::fitted_loops`] gives for the face's own
    /// surface, edges and senses; the uses' edges and senses stay as they are. All or nothing.
    ///
    /// # Errors
    ///
    /// [`PcurveWriteError::Absent`] for a face the draft does not hold; otherwise as
    /// [`Draft::fitted_loops`]. The face is unchanged on error.
    pub fn write_pcurves_fitting(
        &mut self,
        face: FaceId,
        doc: &Document,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<FittedUse>, PcurveWriteError> {
        self.write_pcurves_fitting_given(face, &[], doc, proofs, budget, stop)
    }

    /// [`Draft::write_pcurves_fitting`], with the pcurves of some uses `given` (each held
    /// to its record, or bounded as [`Draft::fitted_loops`] bounds a given one).
    ///
    /// # Errors
    ///
    /// As [`Draft::write_pcurves_fitting`].
    pub fn write_pcurves_fitting_given(
        &mut self,
        face: FaceId,
        given: &[Given],
        doc: &Document,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<FittedUse>, PcurveWriteError> {
        self.write_pcurves_fitting_from(face, (given, &[]), doc, proofs, budget, stop)
    }

    /// [`Draft::write_pcurves_fitting`], where the caller proved the curve of `edge` to stand
    /// within a distance of the face's surface: that edge is fitted, and its gap certified, as
    /// one whose record reaches that far, so a curve farther off than its own record allows gets
    /// a pcurve that says by how much. Every other edge is held to its own record. No edge's
    /// accuracy is changed: whether a gap past the edge's reach is a raise is the caller's to say,
    /// as for [`Draft::write_pcurves_projecting`].
    ///
    /// # Errors
    ///
    /// As [`Draft::write_pcurves_fitting`].
    pub fn write_pcurves_fitting_within(
        &mut self,
        face: FaceId,
        (edge, within): (EdgeId, Length),
        doc: &Document,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<FittedUse>, PcurveWriteError> {
        let known = (&[][..], &[][..], None, Some((edge, within)));
        self.write_pcurves_fitting_known(face, known, *doc, proofs, budget, stop)
    }

    /// [`Draft::write_pcurves_fitting_given`], where some uses are known to run on the face's
    /// surface at `starts`: a net continued past the face may pass an edge twice, and the
    /// surface's nearest point is then either place. Each such use is followed from its own
    /// place, every other use of its loop from where the use before it ends. A loop with no
    /// known use is written as before.
    ///
    /// # Errors
    ///
    /// As [`Draft::write_pcurves_fitting`].
    pub fn write_pcurves_fitting_from(
        &mut self,
        face: FaceId,
        (given, starts): (&[Given], &[Start]),
        doc: &Document,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<FittedUse>, PcurveWriteError> {
        let known = (given, starts, None, None);
        self.write_pcurves_fitting_known(face, known, *doc, proofs, budget, stop)
    }

    /// The fitting writer over a whole face, with what its caller knows of the uses.
    fn write_pcurves_fitting_known(
        &mut self,
        face: FaceId,
        known: Known<'_>,
        doc: Document,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<FittedUse>, PcurveWriteError> {
        let view = self.face(face).ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        let surface = view.surface().clone();
        let loops: Vec<Vec<(EdgeId, Sense)>> = view
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        let (alone, fitted) =
            self.fitted_loops_near(&surface, &loops, known, &[], doc, proofs, budget, stop)?;
        let written = placed(&surface, alone)?;
        self.edit_face(face, |rec| {
            for (l, w) in rec.loops.iter_mut().zip(written) {
                for (u, w) in l.uses.iter_mut().zip(w.uses) {
                    u.geom = w.geom;
                    u.bound = afresh(u.bound.as_deref(), w.bound, of_pcurve_gap);
                }
            }
        })
        .ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        Ok(fitted)
    }
}

impl crate::Located for PcurveWriteError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Absent(c0) => c0.loci(),
            Self::Pending { edge }
            | Self::NeedsFit { edge }
            | Self::OffSurface { edge, .. }
            | Self::CrossesPole { edge, .. }
            | Self::Pcurve { edge, .. }
            | Self::Fit { edge, .. }
            | Self::Gap { edge, .. }
            | Self::PastReach { edge, .. }
            | Self::MovedUnproved { edge } => edge.loci(),
            Self::LoopOpen { .. }
            | Self::PoleNeedsEdge { .. }
            | Self::PoleEdgeOffPole { .. }
            | Self::Winds { .. }
            | Self::Reversed { .. }
            | Self::NoCurveUse { .. }
            | Self::CollapsedRun { .. }
            | Self::PoleTurnUndecided { .. } => Vec::new(),
        }
    }
}

#[cfg(test)]
mod pole_turns {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_curve::{Curve2, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_nurbs_surface::ParamAxis;
    use scx_surface::{Sphere, Surface};

    use super::{Item, Kind, past_whole, place_items, toward, use_ends};
    use crate::draft::Draft;
    use crate::id::EdgeId;
    use crate::record::{EdgeUse, UseGeom};

    /// Ends that meet within the rounding of their places make the whole turn, and the turn
    /// still ends on its target: a step past the parameter's own rounding is part of it.
    #[test]
    fn a_whole_turn_ends_on_its_target() {
        let (period, wide) = (1.0, 0.1);
        for step in [3.3e-4, -3.3e-4, 0.0] {
            for whole in [-1.0, 0.0, 1.0] {
                for sign in [-1.0, 1.0] {
                    let gap = step + whole * period;
                    let turn = toward(gap, period, wide, sign);
                    assert!(
                        (turn - sign * period).abs() <= 3.4e-4,
                        "{gap} {sign}: {turn}"
                    );
                    let left = past_whole(gap - turn, period);
                    assert!(left.abs() < 1e-15, "{gap} {sign}: {left} left");
                }
            }
        }
    }

    /// A step within the parameter's own rounding is none, and one the places tell apart is
    /// turned the way asked, by less than a period.
    #[test]
    fn a_rounding_is_no_step_and_a_real_one_goes_its_own_way() {
        assert!((toward(1e-14, 1.0, 0.0, 1.0) - 1.0).abs() < 1e-15);
        assert!((toward(0.25, 1.0, 0.0, 1.0) - 0.25).abs() < 1e-15);
        assert!((toward(0.25, 1.0, 0.0, -1.0) + 0.75).abs() < 1e-15);
    }

    /// The loop on the unit ball (a turn is `u` over `[0, 1]`, the pole `v = 1`) of a sector
    /// `wide` round from `u = 0`, from the equator to the pole: along the equator, up to `short`
    /// off the pole and `step` round from the way down, a pass of the pole, and down at `u = 0`.
    /// Three edges, so the pass is weighed. The ends of the uses as placed, the pass third.
    fn sector(wide: f64, step: f64, short: f64) -> Vec<[Point2; 2]> {
        let ball = Sphere::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let top = 1.0 - short;
        let up = if wide > 0.9 { wide + step } else { step };
        let item = |edge: u32, kind: Kind| Item {
            edge: EdgeId::from_raw(edge),
            sense: Sense::Forward,
            kind,
            start_budget: 1e-5,
            end_budget: 1e-5,
            start_vertex: None,
        };
        let line = |edge: u32, a: Point2, b: Point2| {
            let kind = Kind::Curve {
                pc: Curve2::Line(Line2::new(a, b - a).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
                projected: false,
                bound: None,
                proof: None,
            };
            item(edge, kind)
        };
        let at = Point2::new;
        let pole = Kind::Collapsed {
            pole: Some(ParamAxis::U),
            bound: None,
        };
        let items = [
            line(0, at(0.0, 0.5), at(wide, 0.5)),
            line(1, at(wide, 0.5), at(up, top)),
            item(2, pole),
            line(3, at(0.0, top), at(0.0, 0.5)),
        ];
        let surface = Surface::Sphere(ball);
        let res = Resolution::DEFAULT;
        let placed = place_items(&Draft::new(), &surface, 0, &items, res).unwrap();
        let ends = |u: &EdgeUse| match &u.geom {
            UseGeom::Pcurve { curve, interval } => use_ends(curve, *interval, u.sense),
            UseGeom::Point(p) => [*p, *p],
        };
        placed.record().uses.iter().map(ends).collect()
    }

    /// A pass of a pole between two curves tangent there, whose ends `1e-13` off the pole stand a
    /// step apart round it (row PF4788). The sector's loop closes only with the whole turn taken
    /// out, and the step stays as a short pole edge; round the whole ball the turn stays, the step
    /// on it, so it is longer than a turn or shorter by the step. Either way each use starts where
    /// the one before it ends.
    #[test]
    fn a_loop_keeps_the_step_at_a_pole_when_its_whole_turn_is_taken_out() {
        for step in [3.3e-4, -3.3e-4, 0.0] {
            for (wide, kept) in [(0.25, 0.0), (1.0, 1.0)] {
                let ends = sector(wide, step, 1e-13);
                assert_eq!(ends.len(), 4);
                for (k, [_, end]) in ends.iter().enumerate() {
                    let [next, _] = ends[(k + 1) % 4];
                    let gap = (*end - next).length();
                    assert!(gap < 1e-14, "wide {wide}, step {step}, use {k}: {gap}");
                }
                let [start, end] = ends[2];
                let run = start.x - end.x;
                assert!((run - (kept + step)).abs() < 1e-14, "{wide} {step}: {run}");
            }
        }
    }
}

#[cfg(test)]
mod side_runs {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::cert::{Basis, Owed, Proofs, Recorded};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;

    use super::{Item, KeptUses, Kind};
    use crate::draft::Draft;
    use crate::record::{EdgeGeom, EdgeShape, VertexRecord};
    use crate::{Document, EdgeId};

    /// How far `u` the second piece's pcurve stands: within what two lines of one pcurve may.
    const ASIDE: f64 = 1.0 / (1_u64 << 41) as f64;

    /// `S(u, v) = (v, 2^16 u + 2^30 rise (u - ASIDE) h(v), 0)`, `rise` 1 here, `u` in `[0, 2^-27]`, `h` linear
    /// between 0, 0, 1, 0 at `v` = 0, 1, 1.5, 2. Its side `u = 0` is on the line `(t, 0, 0)` up
    /// to `t` = 1 and leaves it after; `u = ASIDE` stays `2^-25` from it all along.
    fn steep() -> Surface {
        steep_by(1.0)
    }

    /// [`steep`] with another `rise`; at 0 both lines stay within `2^-25` of the edge.
    fn steep_by(rise: f64) -> Surface {
        let wide = 1.0 / f64::from(1 << 27);
        let points = [0.0, wide]
            .into_iter()
            .flat_map(|u| {
                [(0.0, 0.0), (1.0, 0.0), (1.5, 1.0), (2.0, 0.0)].map(|(v, h)| {
                    let y = f64::from(1 << 16) * u + f64::from(1 << 30) * rise * (u - ASIDE) * h;
                    [v, y, 0.0]
                })
            })
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, wide, wide]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.5, 2.0, 2.0]).unwrap(),
            Net::new(2, 4, points).unwrap(),
            None,
        );
        Surface::Nurbs(Arc::new(net.unwrap()))
    }

    /// `S(u, v) = (v, u - 2^-18 h(v), 0)`, `u` in `[0, 1]`, `h` linear between 0 at `v` = 0, 1 and
    /// 2, and 1 at `at`: its side `u = 0` is on the line `(t, 0, 0)` at both ends of both halves
    /// and `2^-18` off it at `at`.
    fn bumped(at: f64) -> Surface {
        let vs = if at < 1.0 {
            [0.0, at, 1.0, 2.0]
        } else {
            [0.0, 1.0, at, 2.0]
        };
        let points = [0.0, 1.0]
            .into_iter()
            .flat_map(|u| {
                vs.map(|v| {
                    let h = if v == at { 1.0 } else { 0.0 };
                    [v, u - h / f64::from(1 << 18), 0.0]
                })
            })
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, vs[1], vs[2], 2.0, 2.0]).unwrap(),
            Net::new(2, 4, points).unwrap(),
            None,
        );
        Surface::Nurbs(Arc::new(net.unwrap()))
    }

    type Record = Option<Arc<Recorded>>;

    fn record(mm: f64, basis: Basis) -> Arc<Recorded> {
        let acc = Accuracy::new(Length::from_mm(mm)).unwrap();
        Arc::new(Recorded { acc, basis })
    }

    /// The joined use's record where [`Draft::kept_run_on`] joins two uses, used in `senses`
    /// (one, or both as a seam is), of the
    /// line `(t, 0, 0)` over `[0, 1]` and `[from, 2]` with the records `bounds`, the first at
    /// `u = 0`, the second at `u = aside`; `None` where it leaves them. Used both ways the two
    /// senses give one record.
    fn run_on(
        surface: &Surface,
        at: (f64, f64),
        bounds: [Record; 2],
        one_curve: bool,
    ) -> Option<Record> {
        run_on_in(&[true], Proofs::Prove, surface, at, bounds, one_curve)
    }

    fn run_on_in(
        senses: &[bool],
        proofs: Proofs,
        surface: &Surface,
        (aside, from): (f64, f64),
        [first, second]: [Record; 2],
        one_curve: bool,
    ) -> Option<Record> {
        let over = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let mut draft = Draft::new();
        let mut vertex = |x: f64| {
            draft
                .add_vertex(VertexRecord::new(Point3::new(x, 0.0, 0.0)))
                .unwrap()
        };
        let ends = [vertex(0.0), vertex(2.0)];
        // The edge as joined already, as the Boolean hands it over.
        let shape = EdgeShape::Curve {
            curve: Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap()),
            interval: over(0.0, 2.0),
        };
        let keep = draft.add_edge(EdgeGeom::new(shape, ends)).unwrap();
        let gone = EdgeId::from_raw(keep.raw() + 1);
        let held = |edge, u: f64, interval, bound: Record| {
            let kind = || Kind::Curve {
                pc: Curve2::Line(Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)).unwrap()),
                interval,
                projected: false,
                bound: bound.clone(),
                proof: None,
            };
            let item = |&forward: &bool| {
                let item = Item {
                    edge,
                    sense: if forward {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                    kind: kind(),
                    start_budget: 1e-5,
                    end_budget: 1e-5,
                    start_vertex: None,
                };
                ((edge, forward), item)
            };
            KeptUses {
                items: senses.iter().map(item).collect(),
                held: true,
                ..KeptUses::new()
            }
        };
        let pieces = held(keep, 0.0, over(0.0, 1.0), first);
        let mut kept = held(gone, aside, over(from, 2.0), second);
        let doc = Document::default();
        draft.kept_run_on(
            surface,
            &mut kept,
            &pieces,
            keep,
            gone,
            one_curve,
            (&doc, proofs),
        );
        let mut records = senses.iter().map(|&forward| {
            let joined = kept.items.remove(&(keep, forward))?;
            let Kind::Curve { bound, .. } = joined.kind else {
                panic!("{joined:?}");
            };
            Some(bound)
        });
        let first = records.next().unwrap();
        assert!(records.all(|r| r == first));
        first
    }

    /// Two pieces along the end of a net join only where each one's bound is about the joined
    /// pcurve and curve (row `PF8167`). The second piece here holds its bound of `2^-24` where it
    /// is, `2^-41` beside the end; on the end itself, which the joined use would run along, the
    /// net is `2^-11` from the edge.
    #[test]
    fn a_bound_is_not_carried_to_the_line_beside_it() {
        let net = steep();
        let off = |u: f64| net.point(Point2::new(u, 1.5)).y.abs();
        let fine = 1.0 / f64::from(1 << 24);
        assert!(off(ASIDE) < fine, "{}", off(ASIDE));
        assert!(off(0.0) > 4e-4, "{}", off(0.0));

        let joins = |at, one_curve| {
            let both = [(); 2].map(|()| Some(record(fine, Basis::Stated)));
            run_on(&net, at, both, one_curve).is_some()
        };
        assert!(joins((0.0, 1.0), true));
        assert!(!joins((ASIDE, 1.0), true));
        assert!(!joins((0.0, 1.0 + 1e-15), true), "a joint a rounding apart");
        assert!(!joins((0.0, 1.0), false), "two curves");
    }

    /// A piece that states no length is within the body's resolution of its edge and may be
    /// farther than the other piece states, here `2^-18` for `2^-24`: the two stay two, whichever
    /// of them it is, and where its record is a debt with no length too. Pieces that both state
    /// none join and still state none, owing what either owed; a length of the resolution or
    /// more holds for both.
    #[test]
    fn a_piece_that_states_no_length_takes_no_finer_one() {
        let owed = Basis::Decided {
            owed: Owed::TangentTrace,
        };
        let debt = || Some(record(0.0, owed));
        let zone = Document::default().resolution().zone().mm();
        let fine = 1.0 / f64::from(1 << 24);
        for (at, unstated_first) in [(0.5, true), (1.5, false)] {
            let net = bumped(at);
            let off = |v: f64| net.point(Point2::new(0.0, v)).y.abs();
            assert!(off(at) > 60.0 * fine && off(at) < zone, "{}", off(at));
            assert!(off(2.0 - at) < fine, "{}", off(2.0 - at));

            let run = |stated: Record, unstated: Record| {
                let both = if unstated_first {
                    [unstated, stated]
                } else {
                    [stated, unstated]
                };
                run_on(&net, (0.0, 1.0), both, true)
            };
            for unstated in [None, debt()] {
                for stated in [record(fine, Basis::Stated), record(0.0, Basis::Stated)] {
                    assert_eq!(
                        run(Some(stated), unstated.clone()),
                        None,
                        "{at} {unstated:?}"
                    );
                }
            }
            assert_eq!(run(None, None), Some(None));
            assert_eq!(run(None, debt()), Some(debt()));
            assert_eq!(run(debt(), None), Some(debt()));
            let wide = Some(record(2.0 * zone, Basis::Stated));
            assert_eq!(run(wide.clone(), None), Some(wide.clone()));
            assert_eq!(run(wide, debt()), Some(Some(record(2.0 * zone, owed))));
        }
    }

    /// The two pieces of a seam, used both ways, are one edge whatever they state (row PF8402). A
    /// piece that states no length, `2^-18` from its edge here, does not take the other's
    /// `2^-24`, whichever of them it is: the joined use states the distance itself, no proof kept
    /// and every debt kept.
    #[test]
    fn a_seam_s_piece_that_states_no_length_is_covered_by_the_joined_one() {
        let owed = Basis::Decided {
            owed: Owed::TangentTrace,
        };
        let fine = 1.0 / f64::from(1 << 24);
        let zone = Document::default().resolution().zone().mm();
        for (at, unstated_first) in [(0.5, true), (1.5, false)] {
            let net = bumped(at);
            let off = net.point(Point2::new(0.0, at)).y.abs();
            assert!(off > 60.0 * fine);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let run = |stated: Record, unstated: Record| {
                    let both = if unstated_first {
                        [unstated, stated]
                    } else {
                        [stated, unstated]
                    };
                    run_on_in(&[true, false], proofs, &net, (0.0, 1.0), both, true).unwrap()
                };
                for length in [fine, 0.0] {
                    let stated = || Some(record(length, Basis::Stated));
                    let bare = run(stated(), None).unwrap();
                    let marked = run(stated(), Some(record(0.0, owed))).unwrap();
                    for r in [&bare, &marked] {
                        let told = r.acc.length().mm();
                        assert!((off..=zone).contains(&told), "{proofs:?} {at}: {r:?}");
                    }
                    assert!(marked.basis.debts().iter().any(|b| b == owed), "{marked:?}");
                }
                assert_eq!(run(None, None), None);
                let wide = Some(record(2.0 * zone, Basis::Stated));
                assert_eq!(run(wide.clone(), None), wide);
            }
        }
    }

    /// Review 1266E: two pieces of a seam whose lines are `ASIDE` apart are taken as one line, the
    /// first's, and there a record says nothing of the second piece: on the steep net the joined
    /// use would be `2^-11` from the edge where the records allow `2e-5`. The pieces stay two,
    /// whichever of them states a length, and where both or neither do. On the plain net the same
    /// lines join, on what is read of the joined use.
    #[test]
    fn a_seam_s_pieces_on_two_lines_join_only_on_what_the_joined_one_stands_off() {
        let zone = Document::default().resolution().zone().mm();
        let wide = || Some(record(2.0 * zone, Basis::Stated));
        let (net, plain) = (steep(), steep_by(0.0));
        let off = net.point(Point2::new(0.0, 1.5)).y.abs();
        assert!(off > 24.0 * 2.0 * zone, "{off}");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for bounds in [
                [wide(), None],
                [None, wide()],
                [wide(), wide()],
                [None, None],
            ] {
                let what = format!("{proofs:?} {bounds:?}");
                let run = |net: &Surface| {
                    let at = (ASIDE, 1.0);
                    run_on_in(&[true, false], proofs, net, at, bounds.clone(), true)
                };
                assert_eq!(run(&net), None, "{what}");
                let joined = run(&plain).unwrap();
                let stated = bounds.iter().flatten().next().is_some();
                match joined.as_deref() {
                    Some(r) if stated => {
                        assert!(r.acc.length().mm() >= 2.0 * zone, "{what}: {r:?}");
                    }
                    Some(r) => assert!(r.basis.owes().is_some(), "{what}: {r:?}"),
                    None => assert!(!stated, "{what}"),
                }
            }
        }
    }
}

#[cfg(test)]
mod line_reach_tests {
    use std::sync::Arc;

    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::Surface;

    use super::{IsoLine, line_reach};

    /// A net whose side `v = 0` bows away from the origin: no two of its points are 1e-5 apart, its
    /// ends are 8.06e-6 from the origin and its middle 1.2e-5.
    fn bowed() -> Surface {
        let points = [
            [-1e-6, 0.0, 8e-6],
            [-1.0, 1.0, 0.0],
            [0.0, 0.0, 16e-6],
            [0.0, 1.0, 0.0],
            [1e-6, 0.0, 8e-6],
            [1.0, 1.0, 0.0],
        ];
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 2, points.to_vec()).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// The accuracy reaches every point of the line, not its ends or its length alone, whichever way the
    /// line is run.
    #[test]
    fn a_short_line_that_bows_away_from_its_corner_needs_more_than_its_length() {
        let s = bowed();
        for range in [[0.0, 1.0], [1.0, 0.0]] {
            let line = |at| IsoLine {
                axis: ParamAxis::U,
                at,
                range,
            };
            let reach = |p, own| line_reach(&s, line(0.0), p, own);
            let got = reach(Point3::ORIGIN, 1e-5).unwrap();
            assert!((1.2e-5..=3.3e-5).contains(&got), "{range:?}: {got}");
            // What the edge has reaches the line already: no more is asked.
            assert_eq!(reach(Point3::ORIGIN, 1e-4), Some(1e-4));
            // From the middle of it, the line is within 1e-5 all along.
            let middle = Point3::new(0.0, 0.0, 12e-6);
            assert_eq!(reach(middle, 1e-5), Some(1e-5), "{range:?}");
            // A corner far off the line is as far off as it is, however short the line.
            let off = reach(Point3::new(0.0, 0.0, -0.01), 1e-5).unwrap();
            assert!((0.010_012..0.010_02).contains(&off), "{range:?}: {off}");
            // Nothing is proved of a corner at no place.
            let nowhere = Point3::new(f64::NAN, 0.0, 0.0);
            assert_eq!(reach(nowhere, 1e-5), None, "{range:?}");
        }
    }
}

#[cfg(test)]
mod moved_pole_tests {
    use std::sync::Arc;

    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::{Offset, Procedural, Surface};

    use super::open_pole;

    /// Row `PF9136`: a loop is run along the pole's own side of a moved net, and not along a side that ends
    /// at the pole, however short the base is on the way: on each of the four sides, and with the moved
    /// net run the other way. Far out on the parameter line the middle of a step of one rounding from the
    /// corner is the corner itself, which is on the pole's side too.
    #[test]
    fn a_moved_nets_loop_runs_along_the_poles_side_alone() {
        let near = |h: f64| h - 1e-9;
        moved_net_runs(1.0, 1.0, 0.1, 1e-3, 1e-6, near);
        // 2^40 and 2^41
        moved_net_runs(1_099_511_627_776.0, 8e-6, 1.0, 1e-5, 1e-5, f64::next_down);
        moved_net_runs(2_199_023_255_552.0, 8e-6, 0.1, 1e-5, 1e-5, f64::next_down);
    }

    /// A net's side that is one point, asked for from a place on it, a rounding past it, and past the other
    /// side, which is none: on each of the four sides. A net closed round the other way is read where
    /// it is asked.
    #[test]
    fn a_loop_runs_along_a_pole_it_ends_a_rounding_past() {
        let ring = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let p = (ring.iter())
            .flat_map(|&[x, y]| [[x, y, -0.4], [0.5 * x, 0.5 * y, 0.0], [0.0; 3]])
            .collect();
        let knots =
            |degree| KnotVector::new(degree, [vec![0.3; 3], vec![1.7; 3]].concat()).unwrap();
        let net = NurbsSurface::new(knots(2), knots(2), Net::new(3, 3, p).unwrap(), None).unwrap();
        let past = 3e-12;
        for (swapped, n) in [(false, net.clone()), (true, net.swapped())] {
            let s = Surface::Nurbs(Arc::new(n));
            let uv = |along: f64, across: f64| {
                if swapped {
                    Point2::new(across, along)
                } else {
                    Point2::new(along, across)
                }
            };
            let across = [None, Some(1.4)].map(|p| if swapped { [p, None] } else { [None, p] });
            let step =
                |at: f64, periods| open_pole(&s, uv(0.3, at), uv(1.7, 1.7), 1e-5, periods, 1);
            let whole = (uv(1.7, 0.0) - uv(0.3, 0.0), 1e-15);
            for at in [1.7 - past, 1.7, 1.7 + past] {
                let got = step(at, across[0]).unwrap();
                assert!(
                    (got - whole.0).length() <= whole.1,
                    "{swapped} {at}: {got:?}"
                );
            }
            for at in [0.3 - past, 0.3, 1.0] {
                assert_eq!(step(at, across[0]), None, "{swapped} {at}");
            }
            assert_eq!(step(1.7 + past, across[1]), None, "{swapped}");
        }
    }

    /// A net `size` across with its pole at the end `h` of the unit span below it, moved `d`; asked to run
    /// along the pole, and from the pole's corner to `near` of `h` along the side that ends there.
    fn moved_net_runs(h: f64, size: f64, d: f64, tol: f64, reach: f64, near: fn(f64) -> f64) {
        let ring = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let p = (ring.iter())
            .flat_map(|&[x, y]| [[x, y, -0.4], [0.5 * x, 0.5 * y, 0.0], [0.0; 3]])
            .map(|p| p.map(|x| x * size))
            .collect();
        let kv = |lo: f64, hi: f64| KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap();
        let off = near(h);
        let up = NurbsSurface::new(
            kv(0.0, 1.0),
            kv(h - 1.0, h),
            Net::new(3, 3, p).unwrap(),
            None,
        );
        let up = up.unwrap();
        // the pole on v max, v min, u max and u min, with where it is and a step off it; a net turned
        // over is moved the other way, which is the same way in space
        let down = up.reversed(ParamAxis::V);
        let nets = [
            (up.swapped(), ParamAxis::U, [h, off], -d),
            (down.swapped(), ParamAxis::U, [-h, -off], d),
            (up, ParamAxis::V, [h, off], d),
            (down, ParamAxis::V, [-h, -off], -d),
        ];
        for (net, across, [pole, off], d) in nets {
            let over = net.domain();
            let moved = Offset::new(
                Surface::Nurbs(Arc::new(net)),
                Length::from_mm(d),
                Extent2d::from_bounds(over.x_min(), over.y_min(), over.x_max(), over.y_max())
                    .unwrap(),
                tol,
                &mut Budget::new(50_000_000),
                &Stop::new(),
            )
            .unwrap();
            let s = Surface::Procedural(Arc::new(Procedural::new(moved).unwrap()));
            let turned = s.reversed(across).0;
            for (s, way) in [(&s, 1.0), (&turned, -1.0)] {
                let what = format!("{across:?} {pole} {off} {way}");
                let at = |along: f64, c: f64| match across {
                    ParamAxis::U => Point2::new(way * c, along),
                    ParamAxis::V => Point2::new(along, way * c),
                };
                assert_ne!(pole, off, "{what}");
                let step = |to: Point2| open_pole(s, at(0.0, pole), to, reach, [None; 2], 1);
                let whole = match across {
                    ParamAxis::U => Vec2::new(0.0, 1.0),
                    ParamAxis::V => Vec2::new(1.0, 0.0),
                };
                assert_eq!(step(at(1.0, pole)), Some(whole), "{what}");
                assert_eq!(step(at(0.0, off)), None, "{what}");
            }
        }
    }
}

#[cfg(test)]
mod joints_laid_tests {
    use core::f64::consts::PI;
    use std::sync::Arc;

    use scx_curve::Curve2;
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath::{cos, sin};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::ParamAxis;
    use scx_surface::{ImageBound, ImageRefusal, Surface, certify_image};

    use super::shifted;

    /// Row PF4051: two cubic pieces of a line, joined at `u = 63.1` with legs of 1.4e-4 and 2.6e-4
    /// and moved a period down to 0.3. Moved point by point some of them turn by more there than the
    /// check takes for rounding; as [`shifted`] moves them none does, and each point is within the
    /// old place's rounding of where the period takes it. A corner of 2e-10, a little past what that
    /// rounding can turn those legs (4e-11), is moved point by point and refused.
    #[test]
    fn a_joint_moved_a_period_keeps_its_legs_in_line() {
        let turn = 20.0 * PI;
        let rod = scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward)
            .unwrap();
        let net = rod
            .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, turn, 20.0).unwrap())
            .unwrap();
        let rod = Surface::Nurbs(Arc::new(net.with_period(ParamAxis::U).unwrap()));
        let kv = || {
            let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
            KnotVector::new(3, knots.to_vec()).unwrap()
        };
        let read = |c: &NurbsCurve<2>| certify_image(c, &rod, 0.0, 1.0, ImageBound::Radius(1e-3));
        let corner = Err(ImageRefusal::CornerKnot { at: 0.5 });
        let mut refused = 0;
        for i in 0..24 {
            let (at, way) = (turn + 0.3 + 0.001 * f64::from(i), 0.2 + 0.1 * f64::from(i));
            let made = |bend: f64| {
                let point = |k: f64| {
                    let way = if k > 0.0 { way + bend } else { way };
                    [at + 2e-4 * k * cos(way), 0.1 + 2e-4 * k * sin(way)]
                };
                [-2.1, -1.4, -0.7, 0.0, 1.3, 2.6, 3.9].map(point).to_vec()
            };
            let by_points = |points: &[[f64; 2]]| {
                let points = points.iter().map(|&[u, v]| [u - turn, v]).collect();
                NurbsCurve::new(kv(), points, None).unwrap()
            };
            let moved = |points: Vec<[f64; 2]>| {
                let c = Curve2::Nurbs(Arc::new(NurbsCurve::new(kv(), points, None).unwrap()));
                match shifted(&c, [-1.0, 0.0], [Some(turn), None]) {
                    Some(Curve2::Nurbs(c)) => c,
                    other => panic!("{other:?}"),
                }
            };
            let smooth = made(0.0);
            let (plain, laid) = (by_points(&smooth), moved(smooth));
            refused += usize::from(read(&plain) == corner);
            assert_eq!(read(&laid), Ok(()), "{i}");
            for (a, b) in plain.points().iter().zip(laid.points()) {
                assert_eq!(a[1], b[1], "{i}");
                assert!((a[0] - b[0]).abs() <= 16.0 * f64::EPSILON, "{i}");
            }
            let bent = made(2e-10);
            let (plain, laid) = (by_points(&bent), moved(bent));
            assert_eq!(plain.points(), laid.points(), "{i}");
            assert_eq!(read(&laid), corner, "{i}");
        }
        assert!(refused > 0);
    }
    /// Two joints that no rounding of the moved coordinate made, `2^36` turns out, where it rounds
    /// to 6e-5, and back: legs along the axis and up by 6e-5, and a joint of an unclamped curve, whose
    /// first point is a knot before its domain. Neither is touched, nor along the other axis.
    #[test]
    fn a_turn_across_the_moved_axis_is_the_curves_own() {
        let turns = 68_719_476_736.0;
        let tau = 2.0 * PI;
        let far = turns * tau;
        let d = 1.0 / 16384.0;
        let level = [
            [0.0, 0.0],
            [0.5, 0.0],
            [1.0, 0.0],
            [3.0, 0.0],
            [4.0, d],
            [5.0, 2.0 * d],
            [6.0, 3.0 * d],
        ];
        let open = [
            [0.0, 0.0],
            [1.0, 0.0],
            [3.0, 0.0],
            [4.0, d],
            [4.0, 1.0],
            [5.0, 1.0],
            [6.0, 1.0],
        ];
        for (points, start) in [(level, 0.0), (open, -1.0)] {
            for axis in [0, 1] {
                let place =
                    |[u, v]: [f64; 2], by: f64| if axis == 0 { [u + by, v] } else { [v, u + by] };
                let knots = [start, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
                let kv = KnotVector::new(3, knots.to_vec()).unwrap();
                let made = points.map(|q| place(q, far)).to_vec();
                let c = Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, made, None).unwrap()));
                let (m, periods) = if axis == 0 {
                    ([-turns, 0.0], [Some(tau), None])
                } else {
                    ([0.0, -turns], [None, Some(tau)])
                };
                let Some(Curve2::Nurbs(back)) = shifted(&c, m, periods) else {
                    panic!("{start} {axis}");
                };
                // the far place takes the points to its own spacing, and the move is exact
                let stored = points.map(|q| place([(q[0] + far) - far, q[1]], 0.0));
                assert_eq!(back.points(), stored, "{start} {axis}");
            }
        }
    }
    /// A turn no line through the joint undoes: beside it the points may move by `h`, so the first
    /// leg's slope can be 5/4 at most and the second's 5/3.875 at least. Both can still be rounded to
    /// `(5, 5) h`, each within its room, the turn a tenth of what it was. The points stay as moved,
    /// at `2^35` turns and at one, along either axis.
    #[test]
    fn a_turn_no_line_undoes_is_left_though_the_rounded_points_fit() {
        let units = [
            [-12.0, -12.0],
            [-8.0, -8.0],
            [-4.0, -4.0],
            [0.0, 0.0],
            [6.0, 3.875],
            [12.0, 7.75],
            [18.0, 11.625],
        ];
        let far = 34_359_738_368.0;
        for (period, h) in [
            (2.0 * PI * far, 1.0 / 32768.0),
            (2.0 * PI, 4.0 * f64::EPSILON),
        ] {
            let made = units.map(|[x, y]| [1.5 * period + x * h, y * h]);
            let moved = made.map(|[u, v]| [u - period, v]);
            // the points are stored as given, and the move is exact
            let read = |c: [[f64; 2]; 7], off: f64| c.map(|[u, v]| [(u - off) / h, v / h]);
            assert_eq!(read(made, 1.5 * period), units);
            assert_eq!(read(moved, 0.5 * period), units);
            for axis in [0, 1] {
                let place = |[u, v]: [f64; 2]| if axis == 0 { [u, v] } else { [v, u] };
                let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
                let kv = KnotVector::new(3, knots.to_vec()).unwrap();
                let c = NurbsCurve::new(kv, made.map(place).to_vec(), None).unwrap();
                let (m, periods) = if axis == 0 {
                    ([-1.0, 0.0], [Some(period), None])
                } else {
                    ([0.0, -1.0], [None, Some(period)])
                };
                let Some(Curve2::Nurbs(back)) = shifted(&Curve2::Nurbs(Arc::new(c)), m, periods)
                else {
                    panic!("{period} {axis}");
                };
                assert_eq!(back.points(), moved.map(place), "{period} {axis}");
            }
        }
    }
}

/// Row PF10296: a spline on a ball that ends beside a pole.
#[cfg(test)]
mod pole_spline_tests {
    use std::collections::BTreeMap;
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::Proofs;
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    use scx_surface::{Sphere, Surface};

    use super::{FitCause, Fitter, Mode, PcurveWriteError, Target, most_moved, spline_to_poles};
    use crate::{Draft, EdgeGeom, EdgeShape, VertexRecord};

    const ZONE: f64 = 1e-5;
    /// The angle the splines begin at from the ball's pole: half a zone on a ball of 10.
    const FROM: f64 = 5e-7;

    fn ball() -> Sphere {
        let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        Sphere::new(at, Length::from_mm(10.0), Sense::Forward).unwrap()
    }

    /// The place at the angle `a` from the pole, on a half circle aslant to the ball's own.
    fn at(a: f64) -> [f64; 3] {
        let (s, c) = fmath::sin_cos(a);
        [6.0 * s, 8.0 * s, 10.0 * c]
    }

    /// A polygon of `n` sides from [`FROM`] to a radian on.
    fn polygon(n: usize) -> NurbsCurve<3> {
        let share =
            |i: usize| f64::from(u32::try_from(i).unwrap()) / f64::from(u32::try_from(n).unwrap());
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(share));
        knots.push(1.0);
        let points = (0..=n).map(|i| at(FROM + share(i))).collect();
        NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
    }

    /// The arc from [`FROM`] to a radian on, exactly, as a rational spline.
    fn arc() -> NurbsCurve<3> {
        arc_from(FROM)
    }

    /// The arc from the angle `from` to a radian on, as [`arc`].
    fn arc_from(from: f64) -> NurbsCurve<3> {
        let half = 0.5_f64;
        let w = fmath::cos(half);
        let points = vec![at(from), at(from + half).map(|x| x / w), at(from + 1.0)];
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(knots, points, Some(vec![1.0, w, 1.0])).unwrap()
    }

    /// Two sides of twenty thousand: the polygon is walked only where an end is to be moved, and is
    /// charged before it is. A limit reached or a stop is told as that, not as an end to be left.
    #[test]
    fn a_dense_spline_is_charged_before_it_is_walked() {
        let (n, ball) = (20_000, ball());
        let curve = polygon(n);
        let two = |i: u32| Extent1d::new(f64::from(i) / 2e4, f64::from(i + 2) / 2e4).unwrap();
        let run = |over: Extent1d, budget: &mut Budget, stop: &Stop| {
            spline_to_poles(&curve, &ball, over, ZONE, [None; 2], budget, stop)
        };
        let mut all = Budget::unlimited();
        let (moved, by) = run(two(0), &mut all, &Stop::new()).unwrap().unwrap();
        let by = by.unwrap();
        let first = Point3::from(moved.point(0.0, Approach::Above).unwrap());
        assert!(
            first.distance(Point3::new(0.0, 0.0, 10.0)) < 1e-12,
            "{first:?}"
        );
        let last = Point3::from(moved.point(1e-4, Approach::Below).unwrap());
        assert!(last.distance(Point3::from(curve.point(1e-4, Approach::Below).unwrap())) < 1e-12);
        assert_eq!(all.used(), 2 + 8 * (n as u64 + 1));
        for i in 0..=100 {
            let t = 1e-4 * f64::from(i) / 100.0;
            let [p, q] = [&moved, &curve].map(|c| c.point(t, Approach::Below).unwrap());
            let off = Point3::from(p).distance(Point3::from(q));
            assert!(off <= by + 1e-14, "{t}: {off:e} past {by:e}");
        }
        // The end is half a zone from the pole, and no point is moved by more.
        assert!((by - 10.0 * FROM).abs() < 1e-9 * ZONE + 1e-14, "{by:e}");

        for grant in [0, 1, 2, 100, all.used() - 1] {
            let got = run(two(0), &mut Budget::new(grant), &Stop::new());
            assert!(matches!(got, Err(FitCause::Exhausted(_))), "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        let got = run(two(0), &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(FitCause::Stopped)));
        // away from the pole two places are read and nothing is walked
        let mut few = Budget::new(2);
        assert!(run(two(9_000), &mut few, &Stop::new()).unwrap().is_none());
        assert_eq!(few.used(), 2);
    }

    fn fitter<'a>(budget: &'a mut Budget, stop: &'a Stop) -> Fitter<'a> {
        Fitter {
            budget,
            stop,
            proofs: Proofs::Prove,
            given: BTreeMap::new(),
            starts: BTreeMap::new(),
            from: None,
            face: None,
            stands: None,
            near: &[],
            done: BTreeMap::new(),
            out: Vec::new(),
        }
    }

    /// A limit that ends the fit or the proof of its gap is never told as a curve that has no such
    /// pcurve, at any grant; nor is a stop.
    #[test]
    fn a_form_not_reached_is_not_told_as_none() {
        let (curve, surface) = (Curve::Nurbs(Arc::new(arc())), Surface::Sphere(ball()));
        let edge = crate::EdgeId::from_raw(0);
        let t = Target {
            zone: ZONE,
            re: 0.5 * ZONE,
            rec: None,
            stands: false,
        };
        let c = (&curve, &surface, Extent1d::new(0.0, 1.0).unwrap());
        let res = Resolution::new(Length::from_mm(ZONE)).unwrap();
        let run = |budget: &mut Budget, stop: &Stop| {
            fitter(budget, stop)
                .ended_at_pole(edge, c, res, t, [None; 2])
                .map(|f| f.is_some())
        };
        let mut all = Budget::unlimited();
        assert!(run(&mut all, &Stop::new()).unwrap());
        let mut short = 0;
        for k in 0..=64 {
            match run(&mut Budget::new(all.used() * k / 64), &Stop::new()) {
                Ok(found) => assert!(found, "{k}"),
                Err(cause) => {
                    assert!(matches!(cause, FitCause::Exhausted(_)), "{k}: {cause:?}");
                    short += 1;
                }
            }
        }
        assert!(short > 32, "{short}");
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            run(&mut Budget::unlimited(), &stop),
            Err(FitCause::Stopped)
        ));
    }

    /// The gap stated is at least the image's distance from the spline and no more than the fit's aim
    /// past what the end was moved by; with sampled proofs it is owed, not proved.
    #[test]
    fn a_form_ended_at_a_pole_states_its_gap() {
        let (curve, surface) = (Curve::Nurbs(Arc::new(arc())), Surface::Sphere(ball()));
        let edge = crate::EdgeId::from_raw(0);
        let t = Target {
            zone: ZONE,
            re: ZONE,
            rec: None,
            stands: false,
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let res = Resolution::new(Length::from_mm(ZONE)).unwrap();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut fitter = Fitter {
                proofs,
                ..fitter(&mut budget, &stop)
            };
            let fit = fitter
                .ended_at_pole(edge, (&curve, &surface, over), res, t, [None; 2])
                .unwrap()
                .unwrap();
            let used = fitter.out.first().unwrap();
            assert_eq!(used.deferred, proofs == Proofs::Sample);
            assert_eq!(fit.proof.is_some(), proofs == Proofs::Prove);
            let bound = used.bound;
            let least = 10.0 * FROM;
            assert!((least..=least + 0.25 * ZONE + 1e-12).contains(&bound));
            for i in 0..=2000 {
                let s = f64::from(i) / 2000.0;
                let uv = fit.pc.point(s);
                let off = surface.point(uv).distance(curve.point(s));
                assert!(
                    off <= bound + 1e-13,
                    "{proofs:?} {s}: {off:e} past {bound:e}"
                );
            }
        }
    }

    /// The ball of 10 about `(x, 0, 0)`, and a straight piece on it from one double beside its pole
    /// to `y` from it, both weights `w`.
    fn beside_pole_at(x: f64, y: f64, w: f64) -> (Sphere, NurbsCurve<3>) {
        let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let ball = Sphere::new(at, Length::from_mm(10.0), Sense::Forward).unwrap();
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![[x.next_up(), 0.0, 10.0], [x, y, 10.0]];
        let curve = NurbsCurve::new(knots, points, Some(vec![w; 2])).unwrap();
        (ball, curve)
    }

    /// The most a stored control point of `a`, its numerator over its weight, is off `b`'s along an
    /// axis. The numerators are within a factor of two or equal, so their difference is exact.
    fn stored_move(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> f64 {
        let [p, q] = [a, b].map(|c| c.weighted_points().unwrap());
        let of = p.iter().zip(q).zip(a.weights().unwrap());
        of.flat_map(|((p, q), w)| [0, 1, 2].map(|k| (p[k] - q[k]).abs() / w))
            .fold(0.0, f64::max)
    }

    /// A weighted spline's points are its stored numerators over the weights. The move stated for it
    /// covers how far those are apart, which the points it was made from do not show.
    #[test]
    fn a_weighted_spline_moved_to_a_pole_states_the_move_of_what_it_stores() {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        for x in [1.0, 1e6, 1e8, 1e9] {
            for w in [1.0, 3.0] {
                let (ball, curve) = beside_pole_at(x, 1e-3, w);
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let got = spline_to_poles(&curve, &ball, over, ZONE, [None; 2], &mut budget, &stop);
                let (moved, by) = got.unwrap().unwrap();
                let (by, off) = (by.unwrap(), stored_move(&curve, &moved));
                assert!(off > 0.0 && by >= off, "{x} {w}: {by:e} under {off:e}");
                assert!(by <= 1.001 * off, "{x} {w}: {by:e} for {off:e}");
                let made = (curve.points()[0][0] - moved.points()[0][0]).abs();
                assert_eq!(made < off, w > 1.0, "{x} {w}: {made:e}, {off:e}");
            }
        }
    }

    /// Curves of other weights have no such bound, whatever their points.
    #[test]
    fn a_move_between_other_weights_is_not_bounded() {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let [a, b] = [1.0, 3.0].map(|w| beside_pole_at(1.0, 1e-3, w).1);
        assert_eq!(most_moved(&a, &b, over, &Stop::new()).unwrap(), None);
        assert_eq!(most_moved(&b, &b, over, &Stop::new()).unwrap(), Some(0.0));
    }

    /// Where the fit's bound and the move are together past D10's sum the gap is searched for: what is
    /// then stated is proved, with sampled proofs too, and within the sum. The ends stand from three
    /// quarters of a zone to a whole one off the pole, no reach beside it.
    #[test]
    fn a_form_past_the_sum_by_its_parts_has_its_gap_searched_for() {
        let surface = Surface::Sphere(ball());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let res = Resolution::new(Length::from_mm(ZONE)).unwrap();
        let t = Target {
            zone: ZONE,
            re: 0.0,
            rec: None,
            stands: false,
        };
        let edge = crate::EdgeId::from_raw(0);
        let (mut owed, mut searched) = (0, 0);
        for i in 0..50 {
            let from = (0.75 + 0.005 * f64::from(i)) * ZONE / 10.0;
            let curve = Curve::Nurbs(Arc::new(arc_from(from)));
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut fitter = Fitter {
                proofs: Proofs::Sample,
                ..fitter(&mut budget, &stop)
            };
            let fit = fitter.ended_at_pole(edge, (&curve, &surface, over), res, t, [None; 2]);
            let Some(fit) = fit.unwrap() else { continue };
            let used = fitter.out.first().unwrap();
            assert!(
                (10.0 * from - 1e-12..=ZONE).contains(&used.bound),
                "{i}: {:e}",
                used.bound
            );
            assert_eq!(used.deferred, fit.proof.is_none());
            *if used.deferred {
                &mut owed
            } else {
                &mut searched
            } += 1;
        }
        assert!(owed > 0 && searched > 0, "{owed} owed, {searched} searched");
    }

    /// Each use of a spline in a loop of two thousand is written without a look at the others: a
    /// scan of a loop is charged by its uses, and past the first use, whose fit is kept, all of
    /// them together take less than two scans.
    #[test]
    fn a_spline_in_a_long_loop_does_not_read_its_neighbours() {
        let (curve, surface) = (arc(), Surface::Sphere(ball()));
        let mut d = Draft::new();
        let ends = [0.0, 1.0].map(|t| {
            let p = Point3::from(at(FROM + t));
            d.add_vertex(VertexRecord::new(p)).unwrap()
        });
        let shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(curve)),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let edge = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
        let uses: Vec<_> = (0..2_000)
            .map(|i| {
                (
                    edge,
                    if i % 2 == 0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                )
            })
            .collect();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut mode = Mode::Fit(fitter(&mut budget, &stop));
        let res = Resolution::new(Length::from_mm(ZONE)).unwrap();
        let mut first = 0;
        for (i, &one) in uses.iter().enumerate() {
            let got: Result<_, PcurveWriteError> = d.item(&surface, one, &uses, res, &mut mode);
            assert!(got.is_ok());
            let Mode::Fit(f) = &mode else { panic!() };
            assert!(f.done.contains_key(&edge), "the spline was fitted");
            if i == 0 {
                first = f.budget.used();
            }
        }
        assert!(first > 0);
        assert!(
            budget.used() - first < 2 * uses.len() as u64,
            "{}",
            budget.used()
        );
    }

    #[test]
    fn face_record_given_where_filters_edges_and_skips_point_uses() {
        use crate::{EdgeId, EdgeUse, FaceRecord, Given, LoopRecord, ShellId, UseGeom};
        use scx_curve::{Curve2, Line2};
        use scx_num::cert::Recorded;
        use scx_num::frame::Frame;
        use scx_num::vector2d::{Point2, Vec2};
        use scx_surface::Plane;

        let e0 = EdgeId::from_raw(0);
        let e1 = EdgeId::from_raw(1);
        let e2 = EdgeId::from_raw(2);
        let c0 = Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::X).unwrap());
        let c1 = Curve2::Line(Line2::new(Point2::new(1.0, 0.0), Vec2::Y).unwrap());
        let iv0 = Extent1d::new(0.0, 1.0).unwrap();
        let iv1 = Extent1d::new(0.0, 2.0).unwrap();
        let rec0 = Arc::new(Recorded::measured(Length::from_mm(1e-9)).unwrap());
        let face = FaceRecord {
            surface: Surface::Plane(Plane::new(Frame::WORLD)),
            sides: [ShellId::from_raw(0); 2],
            loops: vec![
                LoopRecord {
                    uses: vec![
                        EdgeUse {
                            edge: e0,
                            sense: Sense::Forward,
                            geom: UseGeom::Pcurve {
                                curve: c0.clone(),
                                interval: iv0,
                            },
                            bound: Some(Arc::clone(&rec0)),
                        },
                        EdgeUse {
                            edge: e1,
                            sense: Sense::Reversed,
                            geom: UseGeom::Pcurve {
                                curve: c1.clone(),
                                interval: iv1,
                            },
                            bound: None,
                        },
                    ],
                },
                LoopRecord {
                    uses: vec![EdgeUse {
                        edge: e2,
                        sense: Sense::Forward,
                        geom: UseGeom::Point(Point2::ORIGIN),
                        bound: None,
                    }],
                },
            ],
            made_over: None,
            cells: crate::cells::FaceCells::default(),
        };

        let all = face.given_where(|_| true);
        assert_eq!(all.len(), 2);
        assert_eq!(
            all[0],
            Given {
                edge: e0,
                sense: Sense::Forward,
                pcurve: c0.clone(),
                interval: iv0,
                bound: Some(rec0),
            }
        );
        assert_eq!(
            all[1],
            Given {
                edge: e1,
                sense: Sense::Reversed,
                pcurve: c1,
                interval: iv1,
                bound: None,
            }
        );

        let only_e0 = face.given_where(|e| e != e1);
        assert_eq!(only_e0.len(), 1);
        assert_eq!(only_e0[0].edge, e0);
    }
}

/// PF13126: what a use's bound a hair past its edge's record becomes.
#[cfg(test)]
mod edge_record_tests {
    use std::sync::Arc;

    use scx_curve::{Circle, Line};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Frame;
    use scx_surface::{Cylinder, pcurve_of};

    use super::*;

    /// A circle and a ruling 0.005 off a wall, and the ruling off the wall's spline copy. The use's
    /// bound, ended by a search's width past a record that holds the gap, is the record; past one that
    /// does not, by a hair less, it stays. No more than a 64th of the zone is asked again, and the work
    /// is paid for and stops when told.
    #[test]
    fn a_bound_is_the_edges_only_where_the_gap_is_proved_within_it() {
        let mm = Length::from_mm;
        let round = Cylinder::new(Frame::WORLD, mm(5.0), Sense::Forward).unwrap();
        let span = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let over = Extent2d::from_intervals(span(0.0, 1.0), span(0.0, 1.0));
        let spline = Surface::Nurbs(Arc::new(round.to_nurbs(&over).unwrap()));
        let wall = Surface::Cylinder(round);
        let ring =
            |r: f64| Curve::Circle(Circle::new(Frame::WORLD, mm(r), Sense::Forward).unwrap());
        // where the copy's parameters are the wall's own: up its first ruling
        let up = |r: f64| {
            let foot = Point3::new(r, 0.0, 0.0);
            Curve::Line(Line::new(foot, Vec3::new(0.0, 0.0, 1.0)).unwrap())
        };
        let (turn, one) = (span(0.0, core::f64::consts::TAU), span(0.0, 1.0));
        let res = Resolution::default();
        let zone = res.zone().mm();
        for (surface, on, edge, over) in [
            (&wall, ring(5.0), ring(5.005), turn),
            (&wall, up(5.0), up(5.005), one),
            (&spline, up(5.0), up(5.005), one),
        ] {
            let pc = pcurve_of(&on, &wall, over, res).unwrap();
            let image = (surface, &pc, &edge, over);
            let bound = |past: f64, by: f64, units: u64, stop: &Stop| {
                let held = mm(0.005 + past);
                let gap = mm(held.mm() + by);
                let mut budget = Budget::new(units);
                let to = closer_at_its_edge(image, gap, held, zone, &mut budget, stop);
                let to = to.map(|r| {
                    r.is_some_and(|r| {
                        assert_eq!(r.acc.length(), gap);
                        matches!(r.basis, Basis::Certified(c) if c.bound <= held)
                    })
                });
                (to, budget.used())
            };
            let all = 1 << 24;
            let go = Stop::new();
            let hair = 0.9 * zone / 64.0;
            let (kept, needs) = bound(2e-9, hair, all, &go);
            assert_eq!(kept, Ok(true));
            assert_eq!(bound(-2e-9, hair, all, &go).0, Ok(false));
            assert_eq!(bound(2e-9, 1.1 * zone / 64.0, 0, &go).0, Ok(false));
            assert_eq!(bound(2e-9, hair, needs, &go).0, Ok(true));
            for units in [0, needs / 2, needs - 1] {
                let short = bound(2e-9, hair, units, &go).0;
                assert!(
                    matches!(short, Err(FitCause::Exhausted(_))),
                    "{units}: {short:?}"
                );
            }
            let stop = Stop::new();
            stop.set();
            assert_eq!(bound(2e-9, hair, all, &stop).0, Err(FitCause::Stopped));
        }
    }
}
