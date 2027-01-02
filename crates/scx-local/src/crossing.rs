// Written for solidcorex. Apache-2.0.
//! A plane face whose loops cross once its walls have moved, rebuilt from the stretches of its
//! loops that bound it (the pin's `offset_executive::crossing_loops`,
//! `resolve_crossing_loops_of_face`; fork WR-345, solidcore#854).
//!
//! [`replace_faces`](crate::replace_faces) keeps the topology: each face on its new surface,
//! each edge where its faces' new surfaces meet. Its result is the pin's offset temporary
//! (the offset faces built one by one, each trimmed by its own loops) joined as one body, and
//! where an inner loop's wall moves past the outer loop's, the plane face between them has
//! loops that cross, as the pin's temporary face has. [`resolve_crossing_loops`] is the pin's
//! step on that face, in the pin's order: the faces are built, the crossings are classified,
//! the walls are cut, and the pieces are joined (the pin's merge; here the body is already
//! one, so the join is the edges the cut makes).
//!
//! 1. **Crossings.** A plane face whose loops of lines and circles are proved to cross
//!    (`scx_planar::Region::new`'s [`PlanarError::Crossing`] between two loops) has every
//!    meet of its loops' carriers found in closed form, a line or a circle against a line or
//!    a circle in the plane's frame, and kept where it lies inside both edges (the pin's
//!    `crossings_of`). Each edge is cut there and the two loops share one vertex.
//! 2. **Stretches.** Each use, cut so, is a stretch (`LoopStretch`). Seen from the face's
//!    front its loops wind: each loop alone `+1` inside when counter-clockwise (an outer
//!    loop), `-1` when clockwise (a hole). The winding just left of a stretch is the other
//!    loops' winding at its middle plus 1 for a counter-clockwise loop of its own. Where it is
//!    1 the stretch bounds the face (`classify_loops`); where it is 0, the region on its right
//!    winds `-1`: a lens, round which the loops wind the other way. Any other winding is not
//!    built.
//! 3. **Lenses.** Each lens is a loop of two stretches, one of each loop. The walls across
//!    them (the face across each edge) leave the face on the side of its outward normal or
//!    the other (the pin's `walls_part_at_crossings`), read from each wall's normal and its
//!    use's direction at the stretch's middle:
//!    - **opposite sides** (solidcraft#18374: a boss whose foot the drafted side now runs
//!      inside): the walls meet only at the crossings, and the lens is the underside of what
//!      the inner loop's wall stands on, past the outer loop's wall. It is kept, reversed:
//!      a face on the same plane facing the other way, bounded by the lens's stretches
//!      (`split_walls_at_crossings`; the pin keeps it as the cut-out region turned over);
//!    - **walled**, opposite sides with every wall moved by the offset (solidcore#3329: a
//!      round's offset running past the moved side below it): the loops cross because the
//!      walls pass through each other, and the lens lies within them, not the cavity's floor
//!      (the pin's `under_an_opening` false: no stretch stands on a face the offset leaves).
//!      Each wall is carried on past its stretch on its own surface (`extend_walls_across`)
//!      and the two are cut as below, along their meet on the one side where it is found: on
//!      the region of the wall that leaves the face there. A wall tangent to the face leaves
//!      it by its bend (`bend_side`);
//!    - **one side** (solidcraft#18301: a hole's wall carried up with a moved top, out
//!      through the side that narrows as it goes up): the two walls pass through each other
//!      between the two crossings. Each wall is cut along the curve where their surfaces meet,
//!      between the crossings, and its piece over the lens goes (`cut_passing_walls`,
//!      `cut_wall`). The curve is the replacement's own section of the two surfaces
//!      (`Work::section`: the closed form, or the general method's trace held to the
//!      approximation tolerance), the piece through both crossings on the walls' side.
//!    - **along several walls** (#26597: a chamfer moved out past a block's corner edge, the
//!      chamfer one cone or two half cones): a stretch, or both, runs along several walls in
//!      turn, the walls across met pair by pair (`meet_along`), each leg ending at the hit of
//!      a run's shared edge on the other run's current wall's surface, where that edge is
//!      cut. A hanging edge the meet crosses inside a piece (a wall's seam) parts the piece
//!      there and is cut there too.
//! 4. **Join.** The face keeps the stretches of winding 1: one face per counter-clockwise
//!    loop (the pin's one face per outer loop, #26597's corner cut off from the top by two
//!    lenses; an island of holes' stretches, the pin's `chain_orientation`, is one such),
//!    each with the holes inside it (the pin refuses holes there,
//!    `ComesApartAroundHole`). The lens's stretches go with the walls' pieces, and the
//!    pcurves are written again.
//!
//! **Not built yet** (the face is left as it is, and the caller's check of the loops refuses
//! it as before): loops that cross at a vertex; loops that touch where the walls below do not
//! part, as two upright walls on one line (the pin's `walls_touch`), those that do being joined
//! ([`touching`], row PF10293); a lens of more than two stretches or
//! whose walls part on both sides, a lens whose walls pass through each other along more than
//! one face other than one wall's chain one face deep ([`chain`], PF1283), a curve other
//! than a line or a circle in the face, and the cavity's floor under an
//! opening (fork 1b016ca's `floor_is_cavity`: an opposite-sided lens not walled is kept).
//! A plane face of one loop that crosses itself is
//! [`resolve_plane_loops_crossing_themselves`]'s (the pin's `classify_one_loop`), run on the
//! offset's faces once their loops are written.

use core::convert::Infallible;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, Drafting, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Face, FaceId, FaceRecord,
    LoopRecord, Origin, ShellId, UseGeom, VertexId,
};
use scx_curve::{Curve, CurveError, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::invert::Inversion;
use scx_num::jet::Jet2;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{LoopId, Place, PlanarError, Region, Segment, SegmentRef};
use scx_surface::{Plane, Surface};

use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError};
use crate::least_gap::LeastGap;
use crate::loops::{
    draft_plane_loops, face_region, place_error, plane_frame, plane_point, plane_use_pieces,
    use_segment,
};
use crate::replace::{NewCurve, ReplaceRefusal, Work};

mod breakout;
mod chain;
mod itself;
mod past_opening;
mod plane_itself;
mod through;
mod touching;

pub(crate) use breakout::broken_out;
pub(crate) use itself::{Itself, resolve_loops_crossing_themselves};
pub use past_opening::cut_past_opening;
pub use plane_itself::{Cavity, resolve_plane_loops_crossing_themselves};
pub(crate) use touching::AtTouch;

/// The result kind of [`resolve_crossing_loops`]: its report has nothing besides its work.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Resolved {}

impl scx_brep::op::NoSkips for Resolved {
    fn never<T>(self) -> T {
        match self {}
    }
}

/// `body` with each plane face of `faces` whose loops cross rebuilt from the stretches that
/// bound it (module docs), one face at a time; `None` when no such face is rebuilt. A face
/// whose crossing is of a kind not built is left as it is, for the caller's check of the
/// loops to refuse. The work is the sections traced.
///
/// `moved` are the faces of `body` that an offset moved (its asked faces). A lens whose walls
/// leave the face on opposite sides and are all moved lies within the walls (module docs, 3,
/// **walled**); a draft passes none, as the pin asks no such question of a draft.
///
/// # Errors
///
/// [`LocalError`]: the stop flag and the draft's defects. A meet the section does not
/// certify leaves its face as it was.
pub fn resolve_crossing_loops(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    moved: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    resolved(body, faces, moved, cx).map(|(made, _)| made)
}

/// [`resolve_crossing_loops`], and the faces it took up: those whose loops cross, and those whose
/// walls cut each other though their loops, overlapping by less than the resolution, do not
/// ([`touching`]). One budget pays for all of it, and what is spent is told whatever comes of it:
/// in the report of a body made, else as work no report carries.
pub(crate) fn resolved(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    moved: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<(Option<Done<Resolved>>, BTreeSet<FaceId>), LocalError> {
    let mut budget = cx.budget();
    let found = resolved_within(body, faces, moved, &mut budget, cx);
    let spent = budget.used();
    match found {
        Ok((Some(done), seen)) => {
            let work = done.report.work.saturating_add(spent);
            let done = Done::new(done.body, done.changes, Report::empty(work));
            Ok((Some(done), seen))
        }
        none => {
            cx.scratch.note_unreported(spent);
            none
        }
    }
}

/// `made`, a rebuild that took `spent` and has none of it in its report: told in the report of a body
/// made, else as work no report carries.
fn told(
    made: Result<Option<Done<Resolved>>, LocalError>,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    if let Ok(Some(done)) = made {
        let report = Report::empty(spent);
        return Ok(Some(Done::new(done.body, done.changes, report)));
    }
    cx.scratch.note_unreported(spent);
    made
}

/// [`resolved`] on `budget`; the report of what it makes has only the sections traced.
fn resolved_within(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    moved: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Option<Done<Resolved>>, BTreeSet<FaceId>), LocalError> {
    let mut cut: BTreeSet<FaceId> = BTreeSet::new();
    let mut made = touching::joined(body, faces, &mut cut, budget, cx)?;
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    loop {
        let now = made.as_ref().map_or(body, |d| &d.body);
        let mut next = None;
        let mut gaps = LeastGap::new(now);
        for &f in faces {
            if !seen.contains(&f)
                && (cut.contains(&f) || loops_cross_within(&mut gaps, now, f, budget, cx.stop)?)
            {
                next = Some(f);
                break;
            }
        }
        let Some(f) = next else {
            break;
        };
        seen.insert(f);
        let Some(next) = resolve_face(now, f, moved, cut.contains(&f), budget, cx)? else {
            continue;
        };
        made = Some(combine_done(made, next));
    }
    Ok((made, seen))
}

/// Appends `next` onto an earlier resolved step, chaining changes and summing work.
fn combine_done(made: Option<Done<Resolved>>, next: Done<Resolved>) -> Done<Resolved> {
    match made {
        None => next,
        Some(was) => {
            let changes = was.changes.then(next.changes, &next.body, |o| o);
            let work = was.report.work.saturating_add(next.report.work);
            Done::new(next.body, changes, Report::empty(work))
        }
    }
}

/// Adds a new face to `draft` derived from `origin`; `Ok(None)` if lineage derivation fails.
fn add_derived_face(
    draft: &mut Draft,
    surface: Surface,
    sides: [ShellId; 2],
    loops: Vec<LoopRecord>,
    origin: FaceId,
) -> Result<Option<FaceId>, LocalError> {
    let new = draft.add_face(FaceRecord::new(surface, sides, loops))?;
    if draft.derive(new, Origin::Face(origin)).is_err() {
        return Ok(None);
    }
    Ok(Some(new))
}

/// Writes fitted pcurves on `face`, mapping cancellation to [`LocalError::Stopped`].
fn write_fitted_pcurves(
    draft: &mut Draft,
    face: FaceId,
    cx: &Cx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LocalError> {
    draft
        .write_pcurves_fitting(face, cx.doc, cx.settings.proofs, budget, stop)
        .map_err(|e| match stop.check() {
            Err(_) => LocalError::Stopped,
            Ok(()) => LocalDefect::Pcurves(e).into(),
        })?;
    Ok(())
}

/// Converts a stretch into an unwritten [`EdgeUse`].
fn stretch_use(s: &Stretch) -> EdgeUse {
    EdgeUse::new(s.edge, s.sense, unwritten())
}

/// Charges `n` units and polls the stop, before the work they stand for.
pub(crate) fn pay(budget: &mut Budget, stop: &Stop, n: u64) -> Result<(), LocalError> {
    #[cfg(test)]
    paid::told(stop, n);
    stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(budget.charge(n).map_err(CurveError::Exhausted)?)
}

/// A count as units of work.
fn units(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
}

/// Pays for a look at every use of `face`, a loop at a time.
pub(crate) fn pay_uses(face: Face<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    for lp in face.loops() {
        pay(budget, stop, units(lp.uses().len()))?;
    }
    Ok(())
}

/// [`loops_cross`], paid for.
fn loops_cross_within(
    gaps: &mut LeastGap<'_>,
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let Some(face) = body.face(f).filter(|x| x.loops().len() >= 2) else {
        return Ok(false);
    };
    if !matches!(face.surface(), Surface::Plane(_)) {
        return Ok(false);
    }
    pay_uses(face, budget, stop)?;
    let Some(l) = plane_use_pieces(face, None) else {
        return Ok(false);
    };
    let flat = l.into_iter().map(|lp| lp.into_iter().flatten().collect());
    segments_cross(flat.collect(), |mut loops| {
        if loops.is_empty() {
            return Ok(Ok(()));
        }
        let outer = loops.remove(0);
        gaps.bounds_by(face, (outer, loops), |n| pay(budget, stop, n))
    })
}

/// Whether plane face `f`'s loops are proved to cross one another (not one loop itself).
// perf: loops touching at an ellipse's, a conic's or a spline's segment count as crossing, so
// [`resolve_face`] pays their edges' meetings even where the face is refused after (SD211: a
// leaning hole widened through both of a block's sides refuses at 2.56x main).
pub(crate) fn loops_cross(body: &Brep, f: FaceId) -> bool {
    let mut gaps = LeastGap::new(body);
    loops_cross_within(&mut gaps, body, f, &mut Budget::unlimited(), &Stop::new()).unwrap_or(false)
}

/// Whether plane face `face` of a draft has loops that bound no region of its plane between
/// them: they cross one another (as [`loops_cross`] reads them), or a hole lies outside the outer loop
/// or inside another hole, as where an offset moves a face's outer loop in past its hole (a
/// ring's top whose two walls have crossed, row PF6018). Such a face is the offset's
/// temporary, which its caller's gate reads and refuses or resolves: it encloses nothing to
/// orient.
pub(crate) fn draft_loops_bound_nothing(face: Face<'_, Drafting<'_>>, res: Resolution) -> bool {
    face.loops().len() >= 2
        && draft_plane_loops(face).is_some_and(|loops| {
            let mut rest = loops.clone();
            let outer = rest.remove(0);
            let region = match plane_frame(face) {
                Some(frame) => face_region(frame, outer, rest, res),
                None => Region::new(outer, rest, res),
            };
            match region {
                Err(PlanarError::HoleOutside { .. } | PlanarError::HoleInHole { .. }) => true,
                Err(PlanarError::Touching { a, b }) if a.in_loop != b.in_loop => true,
                Err(_) => match face.surface() {
                    Surface::Plane(p) => {
                        // A draft's vertices may still move: the loops' own places alone.
                        let read = segments_cross(loops, |loops| {
                            let none =
                                |_: &mut dyn FnMut(u64) -> Result<(), Infallible>| Ok([0.0; 3]);
                            scx_planar::loops_hold(loops, res, p.frame(), none, |_| Ok(()))
                                .map(|read| read.map(drop))
                        });
                        match read {
                            Ok(cross) => cross,
                            Err(never) => match never {},
                        }
                    }
                    _ => false,
                },
                Ok(_) => false,
            }
        })
}

/// Whether two edges of curved face `face`'s first loop cross, in a draft (the pin's
/// `crossing_loops::loop_crosses_itself`, #25013): where the moved faces on two sides of a
/// band meet again across it, the band's two edges with them cross, and the face no longer
/// bounds one region of its surface. Two edges cross where their curves, over their
/// intervals, meet at a point ([`Curve::meetings`] within the approximation tolerance) more
/// than ten times the larger of that tolerance and both edges' recorded accuracies from
/// every end of both, and more than the recorded accuracy of the vertex at that end from it,
/// their tangents there more than [`PARALLEL_ANGLE_RAD`] apart. Only the
/// edges' own curves are read, each edge once. `false` for a plane face (the offset's gate
/// reads its loops) and for one with an edge whose curve is not yet written.
///
/// # Errors
///
/// [`LocalError::Stopped`], and the budget's exhaustion as the curves' defect. A meeting
/// search refused otherwise finds no crossing, as the pin's does.
pub(crate) fn draft_loop_crosses_itself(
    face: Face<'_, Drafting<'_>>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    if matches!(face.surface(), Surface::Plane(_)) {
        return Ok(false);
    }
    draft_loop_crosses(face, 0, res, budget, stop)
}

/// The loops of `face`, by their places, that run through a vertex of `ends`.
pub(crate) fn draft_loops_at(face: Face<'_, Drafting<'_>>, ends: [VertexId; 2]) -> Vec<usize> {
    let at = |e: scx_brep::Edge<'_, Drafting<'_>>| {
        let on = |v: Option<scx_brep::Vertex<'_, Drafting<'_>>>| {
            v.is_some_and(|v| ends.contains(&v.id()))
        };
        on(e.start()) || on(e.end())
    };
    let loops = face.loops().enumerate();
    loops
        .filter(|(_, lp)| lp.uses().any(|u| u.edge().is_some_and(at)))
        .map(|(i, _)| i)
        .collect()
}

/// [`draft_loop_crosses_itself`] of the loop at place `at`, a plane face read as a curved one
/// is: for a corner that is not built where it leaves one crossed (`replace::cap`, a step beside
/// a tangent edge).
///
/// # Errors
///
/// As [`draft_loop_crosses_itself`].
pub(crate) fn draft_loop_crosses(
    face: Face<'_, Drafting<'_>>,
    at: usize,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    Ok(!self_crossings(face, at, res, budget, stop, true)?.is_empty())
}

/// What [`draft_loops_cross`] reads of a face's edges.
#[derive(Debug, PartialEq, Eq)]
pub(crate) enum Crossed {
    /// Two of them cross: the refusal.
    Shown(ReplaceRefusal),
    /// An edge has no curve yet, or a pair's meetings were not found, and no other pair crosses.
    Unread,
    /// No crossing found. Two edges that lie along each other, or meet at a small angle or beside
    /// their ends, are not told: no proof that the face is clear.
    NotSeen,
}

/// Whether any two edges of `face`, on whatever surface, cross, found as
/// [`draft_loop_crosses_itself`] does: one loop crossing itself, or two each other.
///
/// # Errors
///
/// As [`draft_loop_crosses_itself`].
pub(crate) fn draft_loops_cross(
    face: Face<'_, Drafting<'_>>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Crossed, LocalError> {
    let read = crossings_of(face.loops(), res, budget, stop, true)?;
    let face = face.id();
    Ok(match read.found.first() {
        Some(_) if read.one_loop => Crossed::Shown(ReplaceRefusal::LoopCrossesItself { face }),
        Some(_) => Crossed::Shown(ReplaceRefusal::LoopsCross { face }),
        None if read.unread => Crossed::Unread,
        None => Crossed::NotSeen,
    })
}

/// How many times two edges of curved face `face`'s first loop cross, as
/// [`draft_loop_crosses_itself`] finds them, every crossing counted.
///
/// # Errors
///
/// As [`draft_loop_crosses_itself`].
pub(crate) fn draft_loop_crossings(
    face: Face<'_, Drafting<'_>>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<usize, LocalError> {
    if matches!(face.surface(), Surface::Plane(_)) {
        return Ok(0);
    }
    Ok(self_crossings(face, 0, res, budget, stop, false)?.len())
}

/// An edge of the loops read: its curve over its interval, its ends each with the recorded
/// accuracy of its vertex, its own recorded accuracy, and the first and last loop that use it.
struct Held<'c> {
    id: EdgeId,
    curve: &'c Curve,
    interval: Extent1d,
    ends: [(Point3, f64); 2],
    acc: f64,
    loops: [usize; 2],
}

/// What [`crossings_of`] finds.
struct Crossings {
    found: Vec<Crossing>,
    /// Whether one loop uses both edges of the first.
    one_loop: bool,
    /// An edge has no curve yet, or the meetings of a pair were not found.
    unread: bool,
}

/// Where two edges of face `face`'s loop at place `at` cross, as
/// [`draft_loop_crosses_itself`] finds them: each crossing's point (on the first edge's curve)
/// and both edges with their parameters there; only the first found when `first`. An edge
/// whose curve is not yet written is passed over.
///
/// # Errors
///
/// As [`draft_loop_crosses_itself`].
fn self_crossings(
    face: Face<'_, Drafting<'_>>,
    at: usize,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    first: bool,
) -> Result<Vec<Crossing>, LocalError> {
    let own = face.loops().skip(at).take(1);
    Ok(crossings_of(own, res, budget, stop, first)?.found)
}

/// [`self_crossings`] of the edges of all of `loops` together. Pays a unit a loop, a use and a pair,
/// and two for the ends of an edge, before each is read, `stop` asked each time; the meetings
/// charge the same `budget`.
///
/// # Errors
///
/// As [`draft_loop_crosses_itself`].
fn crossings_of<'a, 'd: 'a>(
    loops: impl Iterator<Item = scx_brep::Loop<'a, Drafting<'d>>>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    first: bool,
) -> Result<Crossings, LocalError> {
    let mut out = Vec::new();
    let (mut unread, mut one_loop) = (false, false);
    let tol = res.approx().mm();
    let mut edges: Vec<Held<'_>> = Vec::new();
    let mut held: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (l, lp) in loops.enumerate() {
        pay(budget, stop, 1)?;
        for u in lp.uses() {
            pay(budget, stop, 1)?;
            let Some(e) = u.edge() else {
                unread = true;
                continue;
            };
            if let Some(seen) = held.get(&e.id()).and_then(|&i| edges.get_mut(i)) {
                seen.loops[1] = l;
                continue;
            }
            let (curve, interval) = match e.shape() {
                Some(EdgeShape::Curve { curve, interval }) => (curve, interval),
                Some(EdgeShape::Collapsed) => continue,
                None => {
                    unread = true;
                    continue;
                }
            };
            pay(budget, stop, 2)?;
            // A vertex's recorded accuracy says where the body's point there lies: within that
            // of the vertex, as at a crossing node of a traced section, where two surfaces are
            // tangent and the section is bounded only by its reach from the node (`NodeRun`,
            // PF2491). A meeting of two of its edges inside that ball is that vertex, not a
            // crossing of the loop away from it: where the faces of a traced edge are tangent at
            // the vertex, the edge's place beside it moves by the surfaces' error over the sine of
            // their angle, which no tolerance at the vertex bounds (PF2637: flare2's 2 thick shell,
            // whose intersection edge meets a line edge 3.6e-4 and 3.2e-3 from a vertex recorded
            // to 7.5e-3). The pin reads only the edges' tolerances here; the vertex's is the bound
            // the pin grows there too.
            let [held_min, held_max] = [e.start(), e.end()].map(|v| {
                v.and_then(scx_brep::Vertex::accuracy)
                    .map_or(0.0, |r| r.acc.length().mm())
            });
            let ends = [
                (curve.point(interval.min()), held_min),
                (curve.point(interval.max()), held_max),
            ];
            let acc = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
            held.insert(e.id(), edges.len());
            edges.push(Held {
                id: e.id(),
                curve,
                interval: *interval,
                ends,
                acc,
                loops: [l, l],
            });
        }
    }
    let sine = fmath::sin(PARALLEL_ANGLE_RAD);
    for (i, a) in edges.iter().enumerate() {
        for b in edges.iter().skip(i + 1) {
            pay(budget, stop, 1)?;
            let met = a
                .curve
                .meetings(a.interval, b.curve, b.interval, tol, budget, stop);
            let met = match met {
                Ok(m) => m,
                Err(e @ (CurveError::Stopped | CurveError::Exhausted(_))) => return Err(e.into()),
                Err(_) => {
                    unread = true;
                    continue;
                }
            };
            let near = 10.0 * tol.max(a.acc).max(b.acc);
            for m in &met.meets {
                let Meeting::Point { t: [ta, tb], .. } = *m else {
                    continue;
                };
                let p = a.curve.point(ta);
                if a.ends
                    .iter()
                    .chain(&b.ends)
                    .any(|(end, held)| p.distance(*end) <= near.max(*held))
                {
                    continue;
                }
                let [da] = a.curve.jet::<1>(ta, Approach::Above).d;
                let [db] = b.curve.jet::<1>(tb, Approach::Above).d;
                let lengths = da.length() * db.length();
                if lengths > 0.0 && da.cross(db).length() > sine * lengths {
                    one_loop |= out.is_empty() && a.loops.iter().any(|l| b.loops.contains(l));
                    out.push(Crossing {
                        at: p,
                        cuts: [(a.id, ta), (b.id, tb)],
                    });
                    if first {
                        return Ok(Crossings {
                            found: out,
                            one_loop,
                            unread,
                        });
                    }
                }
            }
        }
    }
    Ok(Crossings {
        found: out,
        one_loop,
        unread,
    })
}

/// Whether a face's loops, as plane segments outer first, are proved to cross one another.
///
/// A region reads a segment other than a line or an arc (an ellipse's arc, a spline's span)
/// only as apart from another or touching it, so two loops touching at such a segment are
/// taken as crossing too: [`resolve_face`] finds where the edges meet and leaves a face whose
/// loops only touch as it is.
fn segments_cross<E>(
    loops: Vec<Vec<Segment>>,
    bound: impl FnOnce(Vec<Vec<Segment>>) -> Result<Result<(), PlanarError>, E>,
) -> Result<bool, E> {
    // Which segments are general, by loop (outer first).
    let general: Vec<Vec<bool>> = loops
        .iter()
        .map(|l| {
            l.iter()
                .map(|s| {
                    !matches!(
                        s,
                        Segment::Line { .. } | Segment::Arc { .. } | Segment::Circle { .. }
                    )
                })
                .collect()
        })
        .collect();
    let is_general = |r: &SegmentRef| {
        let l = match r.in_loop {
            LoopId::Outer => Some(0),
            LoopId::Hole(i) => i.checked_add(1),
        };
        l.and_then(|l| general.get(l))
            .and_then(|g| g.get(r.segment))
            .is_some_and(|&g| g)
    };
    Ok(match bound(loops)? {
        Err(PlanarError::Crossing { a, b }) => a.in_loop != b.in_loop,
        Err(PlanarError::Touching { a, b }) => {
            a.in_loop != b.in_loop && (is_general(&a) || is_general(&b))
        }
        _ => false,
    })
}

/// Where two edges of the face cross: the point, and each edge with its parameter there.
struct Crossing {
    at: Point3,
    cuts: [(EdgeId, f64); 2],
}

/// A use of the face once its edges are cut at the crossings.
#[derive(Clone)]
struct Stretch {
    /// The loop of the face it came from.
    from: usize,
    edge: EdgeId,
    sense: Sense,
    start: VertexId,
    end: VertexId,
}

/// A lens whose walls are cut along their meet. The two stretches, each with its walls (in its
/// own run's order, one or more, #26597) and the side it leaves the face on, in the face's loop
/// order (the first runs from `ends[0]` to `ends[1]`).
struct CutLens {
    walls: [Vec<FaceId>; 2],
    stretches: [Vec<EdgeId>; 2],
    ends: [VertexId; 2],
    sides: [f64; 2],
}

/// How the walls of a lens leave the face.
enum Lens {
    /// On opposite sides: the lens is kept, turned over.
    Turned,
    /// On one side, or walled: the walls are cut along their meet.
    Cut(CutLens),
}

/// Finds transversal crossings between distinct loops of a plane face. Where the walls are known
/// to cut each other (`cut`), edges that overlap by less than the resolution cross too: a touch
/// is one only by the error of that pair's own separation.
#[allow(clippy::too_many_arguments)]
fn find_crossings(
    body: &Brep,
    fr: &Frame,
    pieces: &[Vec<Vec<Segment>>],
    uses: &[Vec<EdgeId>],
    cut: bool,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Crossing>>, LocalError> {
    let error = place_error(fr);
    let mut found: Vec<Crossing> = Vec::new();
    for (i, li) in pieces.iter().enumerate() {
        for (j, lj) in pieces.iter().enumerate().skip(i + 1) {
            for (si, a) in li.iter().enumerate() {
                for (sj, b) in lj.iter().enumerate() {
                    pay(budget, stop, 1)?;
                    let (Some(&ea), Some(&eb)) = (
                        uses.get(i).and_then(|u| u.get(si)),
                        uses.get(j).and_then(|u| u.get(sj)),
                    ) else {
                        return Ok(None);
                    };
                    let curve_of = |e: EdgeId| match body.edge(e)?.shape() {
                        EdgeShape::Curve { curve, .. } => Some(curve),
                        EdgeShape::Collapsed => None,
                    };
                    let (Some(ca), Some(cb)) = (curve_of(ea), curve_of(eb)) else {
                        return Ok(None);
                    };
                    // A pair of lines and circles meets in closed form; any other pair (an
                    // ellipse, a conic or a spline in the face) by the curves' own meetings,
                    // as the pin's `global_curve_intersect` finds every pair's.
                    let meets = match (a.as_slice(), b.as_slice()) {
                        ([a], [b]) if is_carrier(a, ca) && is_carrier(b, cb) => {
                            let touch = if cut {
                                scx_planar::separation_error(a, b, zone, &error).unwrap_or(0.0)
                            } else {
                                zone
                            };
                            let Some(meets) = carrier_meets((a, ca), (b, cb), touch) else {
                                return Ok(None);
                            };
                            meets
                        }
                        _ => {
                            let Some(more) = curve_crossings(body, (ea, eb), zone, budget, stop)?
                            else {
                                return Ok(None);
                            };
                            found.extend(more);
                            continue;
                        }
                    };
                    for p in meets {
                        let at = fr.origin() + fr.x().as_vec() * p.x + fr.y().as_vec() * p.y;
                        let on = |e: EdgeId, budget: &mut _| -> Result<On, LocalError> {
                            on_edge(body, e, at, zone, budget, stop)
                        };
                        match (on(ea, budget)?, on(eb, budget)?) {
                            (On::Inside(ta), On::Inside(tb)) => found.push(Crossing {
                                at,
                                cuts: [(ea, ta), (eb, tb)],
                            }),
                            (On::Off, _) | (_, On::Off) => {}
                            _ => return Ok(None),
                        }
                    }
                }
            }
        }
    }
    Ok(Some(found))
}

/// One loop of a face read on its own, for its winding contribution.
struct LoopWinding {
    region: Region,
    turn: i32,
    disc: Option<(Point2, f64)>,
}

/// Stretches of a face partitioned by winding: those bounding the face (winding 1) and those
/// bounding lenses (winding 0).
struct ClassifiedStretches {
    bounding: Vec<Stretch>,
    lens: Vec<Stretch>,
}

/// Counter-clockwise outer loops of a rebuilt face, each paired with its enclosed clockwise holes.
struct FaceLoops {
    outers: Vec<Vec<Stretch>>,
    holes_of: Vec<Vec<Vec<Stretch>>>,
}

/// Vertex chain along a cut lens's meet path and the hanging edge parts cut off along it.
struct JoinedChain {
    chain: Vec<VertexId>,
    cut_off: BTreeSet<EdgeId>,
}

/// Classifies each cut use of `record` by the winding just left of it into bounding stretches
/// (winding 1) and lens stretches (winding 0).
fn classify_stretches(
    draft: &Draft,
    record: &FaceRecord,
    fr: &Frame,
    alone: &[LoopWinding],
    crossing_vertices: &[VertexId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ClassifiedStretches>, LocalError> {
    // perf: each split rim contributes several stretches. Index the uses
    // leaving a crossing once instead of looking through the other loop
    // for every stretch, retaining its first use if the loop returns.
    let mut starts: BTreeMap<VertexId, Vec<(usize, &EdgeUse)>> =
        crossing_vertices.iter().map(|&v| (v, Vec::new())).collect();
    for (j, lp) in record.loops.iter().enumerate() {
        for u in &lp.uses {
            let g = draft.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            if let Some(at) = starts.get_mut(&g.geometry().start(u.sense)) {
                at.push((j, u));
            }
        }
    }
    let mut bounding: Vec<Stretch> = Vec::new();
    let mut lens: Vec<Stretch> = Vec::new();
    for (from, lp) in record.loops.iter().enumerate() {
        for u in &lp.uses {
            let g = draft
                .edge(u.edge)
                .ok_or_else(|| absent(u.edge.into()))?
                .geometry();
            let EdgeShape::Curve { curve, interval } = &g.shape else {
                return Ok(None);
            };
            let mid = plane_point(fr, curve.point(interval.mid()));
            let at = [g.start(u.sense), g.end(u.sense)]
                .map(|v| starts.get(&v).map_or(&[][..], Vec::as_slice));
            let mut wind = alone.get(from).map_or(0, |w| i32::from(w.turn > 0));
            for (j, w) in alone.iter().enumerate() {
                if j == from {
                    continue;
                }
                pay(budget, stop, units(w.region.outer().segments().len()))?;
                // At a crossing with loop `j`, the side the use leaves it on (or comes into it
                // from) decides, as the pin's `side_left_at_crossing` reads it: a stretch a
                // hair from the other loop has no middle its region places (#18301's rim).
                let inside = match crossing_side(draft, fr, at, u, j) {
                    Some(left) => left == (w.turn > 0),
                    // perf: a distant circular hole contributes no winding.
                    // The sides at a crossing still take precedence.
                    None if w.disc.is_some_and(|(c, reach)| beyond(mid, c, reach)) => false,
                    None => match w.region.classify(mid) {
                        Ok(Place::Inside) => true,
                        Ok(Place::Outside) => false,
                        _ => return Ok(None),
                    },
                };
                if inside {
                    wind += w.turn;
                }
            }
            let s = Stretch {
                from,
                edge: u.edge,
                sense: u.sense,
                start: g.start(u.sense),
                end: g.end(u.sense),
            };
            match wind {
                1 => bounding.push(s),
                0 => lens.push(s),
                _ => return Ok(None),
            }
        }
    }
    Ok(Some(ClassifiedStretches { bounding, lens }))
}

/// Splits `kept` loops into counter-clockwise outer loops and their enclosed clockwise holes,
/// validating each outer-plus-holes region.
fn group_face_loops(
    draft: &Draft,
    fr: &Frame,
    kept: Vec<Vec<Stretch>>,
    res: Resolution,
) -> Option<FaceLoops> {
    // The face's loops: its counter-clockwise loops, each with the holes inside it. A face
    // that comes apart is one face per counter-clockwise loop (the pin's one face per outer
    // loop); a hole goes with the one loop round it (the pin refuses holes then,
    // `ComesApartAroundHole`, for want of `MakeFaceFromLoopOnFace`).
    let mut outers: Vec<(Vec<Stretch>, Vec<Segment>)> = Vec::new();
    let mut holes: Vec<(Vec<Stretch>, Vec<Segment>)> = Vec::new();
    for lp in kept {
        let s = segments(draft, fr, &lp)?;
        let r = Region::new(s.clone(), Vec::new(), res).ok()?;
        if r.outer_reversed() {
            holes.push((lp, s));
        } else {
            outers.push((lp, s));
        }
    }
    if outers.is_empty() {
        return None;
    }
    // Each outer loop's holes, as stretches and as plane segments.
    let mut holes_of: Vec<Vec<Vec<Stretch>>> = vec![Vec::new(); outers.len()];
    let mut segs_of: Vec<Vec<Vec<Segment>>> = vec![Vec::new(); outers.len()];
    for (lp, s) in holes {
        let slot = if outers.len() == 1 {
            0
        } else {
            let mid = lp.first().and_then(|st| stretch_mid(draft, fr, st))?;
            let mut round = Vec::new();
            for (k, (_, os)) in outers.iter().enumerate() {
                let r = Region::new(os.clone(), Vec::new(), res).ok()?;
                match r.classify(mid) {
                    Ok(Place::Inside) => round.push(k),
                    Ok(Place::Outside) => {}
                    _ => return None,
                }
            }
            let [k] = round[..] else {
                return None;
            };
            k
        };
        holes_of.get_mut(slot)?.push(lp);
        segs_of.get_mut(slot)?.push(s);
    }
    for (ss, (_, os)) in segs_of.into_iter().zip(&outers) {
        if face_region(fr, os.clone(), ss, res).is_err() {
            return None;
        }
    }
    let outers = outers.into_iter().map(|(lp, _)| lp).collect();
    Some(FaceLoops { outers, holes_of })
}

/// Writes the rebuilt loops onto `f` and adds derived faces for any split-off outer loops.
fn write_face_loops(
    draft: &mut Draft,
    f: FaceId,
    record: &FaceRecord,
    outers: &[Vec<Stretch>],
    holes_of: &[Vec<Vec<Stretch>>],
    written: &mut BTreeSet<FaceId>,
) -> Result<bool, LocalError> {
    for (k, (outer, holes)) in outers.iter().zip(holes_of).enumerate() {
        let loops: Vec<LoopRecord> = core::iter::once(outer)
            .chain(holes)
            .map(|lp| LoopRecord::new(lp.iter().map(stretch_use).collect()))
            .collect();
        if k == 0 {
            draft
                .edit_face(f, |rec| rec.loops = loops)
                .ok_or_else(|| absent(f.into()))?;
        } else {
            let Some(new) =
                add_derived_face(draft, record.surface.clone(), record.sides, loops, f)?
            else {
                return Ok(false);
            };
            written.insert(new);
        }
    }
    Ok(true)
}

/// Resolves a `Met::NoRun` cut lens via the through-face ([`through`]) or chained-wall ([`chain`])
/// routes; returns `Ok(false)` when neither builds the lens.
#[allow(clippy::too_many_arguments)]
fn resolve_no_run_lens(
    work: &mut Work<'_, '_>,
    draft: &mut Draft,
    f: FaceId,
    walls: [FaceId; 2],
    named: EdgeId,
    ends: [VertexId; 2],
    sides: [f64; 2],
    outward: Vec3,
    lens: &BTreeSet<EdgeId>,
    inner: &BTreeSet<VertexId>,
    written: &mut BTreeSet<FaceId>,
    fitted: &mut BTreeSet<FaceId>,
) -> Result<bool, LocalError> {
    let [side, other] = sides;
    // One side, the walls passing through each other from this face through to another
    // (#32203, the pin's `cut_passing_walls` walking the meeting on past the walls): each wall
    // cut along both walks, the far face's lens going with them (`through`). Read from where
    // the walls' meet leaves them, on meet's decided answer, not as a retry of it.
    let through = if side == other {
        through::meet_through(work, draft, f, walls, named, ends, side, outward, lens)?
    } else {
        through::Walked::Not
    };
    if matches!(through, through::Walked::Undecided) {
        return Ok(false);
    }
    if let through::Walked::Found(th) = through {
        let Some((faces, g)) = through::cut_through(work, draft, lens, inner, ends, walls, &th)?
        else {
            return Ok(false);
        };
        work.note_traces(draft);
        fitted.extend(faces);
        written.insert(g);
        return Ok(true);
    }
    // One side, the walls passing through each other along more than one face of one of them
    // (PF1283): the meet carried along that chain. Tried only on meet's decided answer, not as
    // a retry of it.
    let chained = if side == other {
        chain::meet_chain(work, draft, f, walls, named, ends, side, outward)?
    } else {
        None
    };
    let Some(ch) = chained else {
        return Ok(false);
    };
    let Some(faces) = chain::cut_chain(draft, lens, inner, ends, ch)? else {
        return Ok(false);
    };
    work.note_traces(draft);
    fitted.extend(faces);
    Ok(true)
}

/// Edges hanging into a lens from vertices inside its stretches (e.g. a wall's seam ending on the
/// cut-off rim).
fn hanging_edges(
    draft: &Draft,
    inner: &BTreeSet<VertexId>,
    lens: &BTreeSet<EdgeId>,
) -> Result<Vec<(EdgeId, VertexId)>, LocalError> {
    let mut hanging: Vec<(EdgeId, VertexId)> = Vec::new();
    for &v in inner {
        let vx = draft.vertex(v).ok_or_else(|| absent(v.into()))?;
        for e in vx.edges() {
            if !lens.contains(&e.id()) && !hanging.iter().any(|h| h.0 == e.id()) {
                hanging.push((e.id(), v));
            }
        }
    }
    Ok(hanging)
}

/// Parts any piece of `path` that a hanging edge crosses strictly inside itself (e.g. #26597's
/// chamfer cone seam ending on the cut-off rim).
fn split_hanging_on_path(
    draft: &Draft,
    path: &mut Vec<Piece>,
    hanging: &[(EdgeId, VertexId)],
    work: &mut Work<'_, '_>,
) -> Result<bool, LocalError> {
    // A hanging edge the meet crosses inside one of its pieces (the single wall's seam:
    // #26597's chamfer cone moved out past the side, its seam vertex on the cut-off rim): the
    // piece is parted there, a junction of its own. An edge met nowhere inside a piece, or at
    // more than one point, is left to [`join_hanging_edges`].
    // perf: one meeting search per hanging edge and piece of a cut lens's meet.
    for &(e, _) in hanging {
        let g = draft.edge(e).ok_or_else(|| absent(e.into()))?.geometry();
        let EdgeShape::Curve {
            curve: c,
            interval: iv,
        } = &g.shape
        else {
            continue;
        };
        let mut inside: Vec<(usize, f64)> = Vec::new();
        for (k, (pc, piv, _)) in path.iter().enumerate() {
            let found = match c.meetings(*iv, pc, *piv, work.tol, work.budget, work.stop) {
                Ok(m) => m,
                Err(e @ (CurveError::Stopped | CurveError::Exhausted(_))) => return Err(e.into()),
                Err(_) => return Ok(false),
            };
            for m in &found.meets {
                let Meeting::Point { t: [_, t], .. } = *m else {
                    continue;
                };
                let p = pc.point(t);
                if [piv.min(), piv.max()]
                    .iter()
                    .all(|&s| pc.point(s).distance(p) > work.tol)
                {
                    inside.push((k, t));
                }
            }
        }
        let [(k, t)] = inside[..] else {
            continue;
        };
        let Some((pc, piv, forward)) = path.get(k).cloned() else {
            return Ok(false);
        };
        let (Some(lo), Some(hi)) = (Extent1d::new(piv.min(), t), Extent1d::new(t, piv.max()))
        else {
            return Ok(false);
        };
        let parted = if forward { [lo, hi] } else { [hi, lo] };
        path.splice(k..=k, parted.map(|iv| (pc.clone(), iv, forward)));
    }
    Ok(true)
}

/// How a hanging edge is joined to a junction of the meet.
#[derive(Clone, Copy)]
enum Join {
    /// Cut at this parameter: the part that reaches the vertex that goes is cut off.
    Cut(f64),
    /// Carried on to the junction, over this interval.
    Carried(Extent1d),
}

/// How hanging edge `e`, whose end at `v` goes, is joined to a junction at `p`; `None` where it
/// does not pass there. `walled`: a wall carried on past its stretch carries its hanging edges on
/// with it (a seam), each to the junction on its curve's own continuation.
fn join_at(
    draft: &Draft,
    (e, v): (EdgeId, VertexId),
    p: Point3,
    walled: bool,
    work: &mut Work<'_, '_>,
) -> Result<Option<Join>, LocalError> {
    let g = draft.edge(e).ok_or_else(|| absent(e.into()))?.geometry();
    let EdgeShape::Curve {
        curve: c,
        interval: iv,
    } = &g.shape
    else {
        return Ok(None);
    };
    let starts = g.ends[0] == v;
    match work.feet.invert(c, p, Some(iv), work.budget, work.stop)? {
        Inversion::Inside(foot) if foot.distance <= work.tol => Ok(Some(Join::Cut(foot.at))),
        _ if walled => {
            let Some(t) = carried_to(work, c, iv, p, starts)? else {
                return Ok(None);
            };
            let (lo, hi) = if starts { (t, iv.max()) } else { (iv.min(), t) };
            Ok(Extent1d::new(lo, hi).map(Join::Carried))
        }
        _ => Ok(None),
    }
}

/// Of the junctions `found` on hanging edge `e`, in the path's order, the one the edge is joined
/// to: the only one, or of several the farthest from the end at `v`, which goes. The path then runs
/// along the edge from the nearest to that one, in place of the part cut off, so each piece between
/// them must be proved to lie on the edge ([`Curve::proved_along_paid`]), all the same way.
/// `None` where one does not, where the edge would be carried on to one of them, or where it is
/// closed: both its ends are at `v`, and no junction is the farthest.
fn farthest_join(
    draft: &Draft,
    path: &[Piece],
    (e, v): (EdgeId, VertexId),
    mut found: Vec<(usize, Join)>,
    work: &mut Work<'_, '_>,
) -> Result<Option<(usize, Join)>, LocalError> {
    if found.len() < 2 {
        return Ok(found.pop());
    }
    let g = draft.edge(e).ok_or_else(|| absent(e.into()))?.geometry();
    let EdgeShape::Curve { curve, .. } = &g.shape else {
        return Ok(None);
    };
    let [start, end] = g.ends;
    if start == end {
        return Ok(None);
    }
    // Whether the path runs with the edge's parameter.
    let mut with: Option<bool> = None;
    for pair in found.windows(2) {
        let &[(j, Join::Cut(from)), (k, Join::Cut(to))] = pair else {
            return Ok(None);
        };
        let way = from < to;
        if k != j + 1 || from == to || with.is_some_and(|w| w != way) {
            return Ok(None);
        }
        with = Some(way);
        // Junction `k` is the end of piece `k`, which starts at the junction before it.
        let Some((c, over, forward)) = path.get(k) else {
            return Ok(None);
        };
        let [a, b] = if *forward {
            [over.min(), over.max()]
        } else {
            [over.max(), over.min()]
        };
        if !c.proved_along_paid(curve, [a, from], [b, to], work.tol, work.budget, work.stop)? {
            return Ok(None);
        }
    }
    // An edge that starts at `v` has its farthest junction at the greatest parameter.
    let last = with == Some(start == v);
    Ok(if last {
        found.pop()
    } else {
        found.into_iter().next()
    })
}

/// Joins the interior junctions of `path` with `hanging` edges (splitting or carrying each hanging
/// edge onto its junction), returning the full vertex chain from `ends[0]` to `ends[1]` and the
/// set of cut-off edge parts. `None` where an edge passes no junction, or more than one and the
/// path does not run along it between them ([`farthest_join`]).
fn join_hanging_edges(
    draft: &mut Draft,
    path: &[Piece],
    hanging: &[(EdgeId, VertexId)],
    ends: [VertexId; 2],
    sides: [f64; 2],
    work: &mut Work<'_, '_>,
) -> Result<Option<JoinedChain>, LocalError> {
    pay(work.budget, work.stop, units(path.len()))?;
    let junctions: Vec<Point3> = path
        .iter()
        .take(path.len().saturating_sub(1))
        .map(|(curve, interval, forward)| {
            curve.point(if *forward {
                interval.max()
            } else {
                interval.min()
            })
        })
        .collect();
    // Every edge read whole, before one of them is cut or carried. The joins stand by junction,
    // each junction's in the order of `hanging`.
    let mut joins: Vec<Vec<(EdgeId, VertexId, Join)>> = vec![Vec::new(); junctions.len()];
    for &(e, v) in hanging {
        let mut found = Vec::new();
        for (k, &p) in junctions.iter().enumerate() {
            pay(work.budget, work.stop, 1)?;
            if let Some(join) = join_at(draft, (e, v), p, sides[0] != sides[1], work)? {
                found.push((k, join));
            }
        }
        let Some((k, join)) = farthest_join(draft, path, (e, v), found, work)? else {
            return Ok(None);
        };
        let Some(at) = joins.get_mut(k) else {
            return Ok(None);
        };
        at.push((e, v, join));
    }
    let mut chain: Vec<VertexId> = vec![ends[0]];
    let mut cut_off: BTreeSet<EdgeId> = BTreeSet::new();
    for (&p, joins) in junctions.iter().zip(joins) {
        pay(work.budget, work.stop, 1)?;
        let mut at = None;
        for (e, v, join) in joins {
            pay(work.budget, work.stop, 1)?;
            let j = match join {
                Join::Carried(span) => {
                    let g = draft.edge_mut(e).ok_or_else(|| absent(e.into()))?;
                    if let EdgeShape::Curve { interval, .. } = &mut g.shape {
                        *interval = span;
                    }
                    draft.vertex_mut(v).ok_or_else(|| absent(v.into()))?.point = p;
                    v
                }
                Join::Cut(t) => {
                    let g = draft.edge(e).ok_or_else(|| absent(e.into()))?;
                    let [start, end] = g.geometry().ends;
                    // The far end of the edge at the junction (the pin's `vertex_on`, a vertex of
                    // the walls at the point): the whole edge goes, and the junction is that
                    // vertex.
                    let far = if start == v { end } else { start };
                    match draft.vertex(far) {
                        Some(x) if far != v && (x.record().point - p).length() <= work.tol => {
                            cut_off.insert(e);
                            far
                        }
                        _ => {
                            let Ok((j, rest)) = draft.split_edge(e, t) else {
                                return Ok(None);
                            };
                            // The part reaching `v` goes; seams of both walls may meet there.
                            cut_off.insert(if start == v { e } else { rest });
                            j
                        }
                    }
                }
            };
            match at {
                None => at = Some(j),
                Some(keep) => {
                    merge_into(draft, [j, keep], work.budget, work.stop)?;
                }
            }
        }
        let j = if let Some(j) = at {
            j
        } else {
            let j = draft.add_vertex(scx_brep::VertexRecord::new(p))?;
            if draft.derive(j, Origin::Free).is_err() {
                return Ok(None);
            }
            j
        };
        chain.push(j);
    }
    chain.push(ends[1]);
    Ok(Some(JoinedChain { chain, cut_off }))
}

/// Reroutes each wall's loops through `along` instead of `lens`/`cut_off`, then removes the gone
/// edges and any orphaned interior lens vertices.
#[allow(clippy::too_many_arguments)]
fn reroute_walls_and_prune(
    draft: &mut Draft,
    walls: &[Vec<FaceId>; 2],
    lens: &BTreeSet<EdgeId>,
    inner: &BTreeSet<VertexId>,
    cut_off: &BTreeSet<EdgeId>,
    chain: &[VertexId],
    along: &[(EdgeId, bool)],
    fitted: &mut BTreeSet<FaceId>,
) -> Result<bool, LocalError> {
    let gone: BTreeSet<EdgeId> = lens.iter().chain(cut_off).copied().collect();
    // Each side's walls together run along every meet edge once: a wall of a run along several
    // walls (`meet_along`) along its own legs.
    for side in walls {
        let mut used = 0;
        for &wall in side {
            let rec = draft.face(wall).ok_or_else(|| absent(wall.into()))?;
            let Some((loops, n)) = rerouted(draft, &rec.record().loops, &gone, chain, along) else {
                return Ok(false);
            };
            used += n;
            draft
                .edit_face(wall, |rec| rec.loops = loops)
                .ok_or_else(|| absent(wall.into()))?;
            fitted.insert(wall);
        }
        if used != along.len() {
            return Ok(false);
        }
    }
    // The lens's edges, the cut-off parts and the vertices inside the stretches go.
    for e in &gone {
        if draft.edge(*e).is_some_and(|x| !x.is_wire()) {
            return Ok(false);
        }
        draft.remove_edge(*e);
    }
    for &v in inner {
        if draft.vertex(v).is_some_and(|x| x.edges().next().is_none()) {
            draft.remove_vertex(v);
        }
    }
    Ok(true)
}

/// Cuts the walls of a [`CutLens`] along their meet and updates `draft`, returning the section
/// call count added or `Ok(None)` when the lens is not built.
#[allow(clippy::too_many_arguments)]
fn resolve_cut_lens(
    body: &Brep,
    res: Resolution,
    draft: &mut Draft,
    f: FaceId,
    lp: &[Stretch],
    cut_lens: CutLens,
    outward: Vec3,
    written: &mut BTreeSet<FaceId>,
    fitted: &mut BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<u64>, LocalError> {
    let CutLens {
        walls,
        stretches,
        ends,
        sides,
    } = cut_lens;
    let mut work = Work::new(body, res, budget, stop);
    let Some(&named) = stretches.first().and_then(|s| s.first()) else {
        return Ok(None);
    };
    let lens: BTreeSet<EdgeId> = lp.iter().map(|s| s.edge).collect();
    let inner: BTreeSet<VertexId> = lp
        .iter()
        .flat_map(|s| [s.start, s.end])
        .filter(|v| !ends.contains(v))
        .collect();
    // A stretch along several walls (one side only, `lens_kind`): the walls met pair by pair,
    // the second stretch's walls turned to run from `ends[0]` as the first's do.
    let met = match (walls[0].as_slice(), walls[1].as_slice()) {
        (&[x], &[y]) => meet(&mut work, draft, [x, y], named, ends, sides, outward)?,
        (one, two) => {
            let two: Vec<FaceId> = two.iter().rev().copied().collect();
            let along = Along {
                runs: [one, &two],
                inner: &inner,
                lens: &lens,
            };
            meet_along(&mut work, draft, &along, named, ends, sides[0], outward)?
        }
    };
    let mut path = match met {
        Met::Run(path) => path,
        Met::Undecided => return Ok(None),
        Met::NoRun if walls.iter().any(|w| w.len() > 1) => return Ok(None),
        Met::NoRun => {
            let (Some(&wa), Some(&wb)) = (walls[0].first(), walls[1].first()) else {
                return Ok(None);
            };
            let ok = resolve_no_run_lens(
                &mut work,
                draft,
                f,
                [wa, wb],
                named,
                ends,
                sides,
                outward,
                &lens,
                &inner,
                written,
                fitted,
            )?;
            return Ok(ok.then_some(work.calls));
        }
    };
    let calls = work.calls;
    work.note_traces(draft);
    let hanging = hanging_edges(draft, &inner, &lens)?;
    if !split_hanging_on_path(draft, &mut path, &hanging, &mut work)? {
        return Ok(None);
    }
    let Some(JoinedChain { chain, cut_off }) =
        join_hanging_edges(draft, &path, &hanging, ends, sides, &mut work)?
    else {
        return Ok(None);
    };
    let mut along: Vec<(EdgeId, bool)> = Vec::with_capacity(path.len());
    for (k, (curve, interval, forward)) in path.into_iter().enumerate() {
        let (Some(&a), Some(&b)) = (chain.get(k), chain.get(k + 1)) else {
            return Ok(None);
        };
        let m = draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve { curve, interval },
            if forward { [a, b] } else { [b, a] },
        ))?;
        if draft.derive(m, Origin::Free).is_err() {
            return Ok(None);
        }
        along.push((m, forward));
    }
    if !reroute_walls_and_prune(
        draft, &walls, &lens, &inner, &cut_off, &chain, &along, fitted,
    )? {
        return Ok(None);
    }
    Ok(Some(calls))
}

/// One face's crossing loops rebuilt, or `None` for a kind not built (module docs).
fn resolve_face(
    body: &Brep,
    f: FaceId,
    moved: &BTreeSet<FaceId>,
    cut: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    let fr = *plane.frame();
    let Some(out) = out_side(body, f)? else {
        return Ok(None);
    };
    let outward = fr.z().as_vec() * out;
    // Each use as its plane pieces: one for a line or an arc, more for a whole ellipse or a
    // spline's spans.
    let Some(pieces) = plane_use_pieces(face, None) else {
        return Ok(None);
    };
    let segs: Vec<Vec<Segment>> = pieces
        .iter()
        .map(|lp| lp.iter().flatten().copied().collect())
        .collect();
    // Each loop alone, for its winding: `+1` inside a counter-clockwise loop, `-1` a clockwise.
    let mut alone = Vec::with_capacity(segs.len());
    for l in &segs {
        let Ok(r) = Region::new(l.clone(), Vec::new(), res) else {
            return Ok(None);
        };
        let turn = if r.outer_reversed() { -1 } else { 1 };
        alone.push(LoopWinding {
            region: r,
            turn,
            disc: disc_band(l, zone),
        });
    }
    let uses: Vec<Vec<EdgeId>> = face
        .loops()
        .map(|l| l.uses().map(|u| u.edge().id()).collect())
        .collect();
    let stop = cx.stop;

    // 1. Crossings.
    let Some(found) = find_crossings(body, &fr, &pieces, &uses, cut, zone, budget, stop)? else {
        return Ok(None);
    };
    if found.len() < 2 {
        return Ok(None);
    }

    let mut draft = body.edit();
    let Some(crossing_vertices) = cut_at(&mut draft, &found, budget, stop)? else {
        return Ok(None);
    };

    // 2. Stretches, by the winding just left of each.
    let record = draft
        .face(f)
        .ok_or_else(|| absent(f.into()))?
        .record()
        .clone();
    let Some(ClassifiedStretches { bounding, lens }) = classify_stretches(
        &draft,
        &record,
        &fr,
        &alone,
        &crossing_vertices,
        budget,
        stop,
    )?
    else {
        return Ok(None);
    };
    let (Some(kept), Some(lenses)) = (chained(&bounding), chained(&lens)) else {
        return Ok(None);
    };
    let Some(FaceLoops { outers, holes_of }) = group_face_loops(&draft, &fr, kept, res) else {
        return Ok(None);
    };

    // 3. Lenses, by how their walls leave the face.
    let mut kinds: Vec<(Vec<Stretch>, Lens)> = Vec::with_capacity(lenses.len());
    for lp in lenses {
        let Some(kind) = lens_kind(&draft, f, &lp, outward, moved, budget, stop)? else {
            return Ok(None);
        };
        kinds.push((lp, kind));
    }

    // 4. Join.
    let mut written: BTreeSet<FaceId> = BTreeSet::from([f]);
    if !write_face_loops(&mut draft, f, &record, &outers, &holes_of, &mut written)? {
        return Ok(None);
    }
    let mut fitted: BTreeSet<FaceId> = BTreeSet::new();
    let mut calls = 0;
    for (lp, kind) in kinds {
        match kind {
            Lens::Turned => {
                let Some(turned) = Frame::new(fr.origin(), -fr.z().as_vec(), fr.x().as_vec())
                else {
                    return Ok(None);
                };
                let loops = vec![LoopRecord::new(lp.iter().map(stretch_use).collect())];
                let Some(new) = add_derived_face(
                    &mut draft,
                    Surface::Plane(Plane::new(turned)),
                    record.sides,
                    loops,
                    f,
                )?
                else {
                    return Ok(None);
                };
                written.insert(new);
            }
            Lens::Cut(cut_lens) => {
                let Some(added) = resolve_cut_lens(
                    body,
                    res,
                    &mut draft,
                    f,
                    &lp,
                    cut_lens,
                    outward,
                    &mut written,
                    &mut fitted,
                    budget,
                    stop,
                )?
                else {
                    return Ok(None);
                };
                calls += added;
            }
        }
    }
    for g in &written {
        draft
            .write_pcurves(*g, cx.doc)
            .map_err(LocalDefect::Pcurves)?;
    }
    for g in &fitted {
        write_fitted_pcurves(&mut draft, *g, cx, budget, stop)?;
    }
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    Ok(Some(Done::new(made, changes, Report::empty(calls))))
}

/// Each edge of `draft` cut at the crossings `found`, and each crossing made one vertex of
/// both passes, at its point: the vertices, in `found`'s order. `None` where an edge does not
/// split there.
fn cut_at(
    draft: &mut Draft,
    found: &[Crossing],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<VertexId>>, LocalError> {
    // The cuts, each edge's in rising order: the edge keeps its first piece and each cut
    // makes a new edge of the rest.
    let mut per_edge: BTreeMap<EdgeId, Vec<(f64, usize, usize)>> = BTreeMap::new();
    for (k, c) in found.iter().enumerate() {
        for (side, &(e, t)) in c.cuts.iter().enumerate() {
            per_edge.entry(e).or_default().push((t, k, side));
        }
    }
    let mut at_crossing: Vec<[Option<VertexId>; 2]> = vec![[None; 2]; found.len()];
    for (&e, cuts) in &mut per_edge {
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut rest = e;
        for &(t, k, side) in cuts.iter() {
            let Ok((v, next)) = draft.split_edge(rest, t) else {
                return Ok(None);
            };
            if let Some(slot) = at_crossing.get_mut(k).and_then(|s| s.get_mut(side)) {
                *slot = Some(v);
            }
            rest = next;
        }
    }
    // Each crossing one vertex of both loops.
    let mut crossing_vertices: Vec<VertexId> = Vec::with_capacity(found.len());
    for (c, vs) in found.iter().zip(&at_crossing) {
        let [Some(keep), Some(gone)] = *vs else {
            return Ok(None);
        };
        merge_into(draft, [gone, keep], budget, stop)?;
        let v = draft.vertex_mut(keep).ok_or_else(|| absent(keep.into()))?;
        v.point = c.at;
        crossing_vertices.push(keep);
    }
    Ok(Some(crossing_vertices))
}

/// The direction loop `lp`'s use `u` runs at its vertex `at` (its start when `leaving`, its
/// end otherwise), along its sense, in the plane's frame `fr`.
fn use_direction(draft: &Draft, fr: &Frame, u: &EdgeUse, leaving: bool) -> Option<Vec2> {
    let d = use_tangent(draft, u.edge, u.sense, leaving)?;
    Some(Vec2::new(d.dot(fr.x().as_vec()), d.dot(fr.y().as_vec())))
}

/// The tangent a use of edge `e` in `sense` runs with at its start (when `leaving`) or its
/// end, along its sense.
fn use_tangent(draft: &Draft, e: EdgeId, sense: Sense, leaving: bool) -> Option<Vec3> {
    let g = draft.edge(e)?.geometry();
    let EdgeShape::Curve { curve, interval } = &g.shape else {
        return None;
    };
    let forward = sense == Sense::Forward;
    let (t, from) = if forward == leaving {
        (interval.min(), Approach::Above)
    } else {
        (interval.max(), Approach::Below)
    };
    Some(curve.jet::<1>(t, from).d[0] * sense.sign())
}

/// A whole circle's radius including its seam's distance (as in
/// scx-planar's contact test) and the region's boundary band.
fn disc_band(loop_segments: &[Segment], zone: f64) -> Option<(Point2, f64)> {
    let [s @ Segment::Circle { centre, radius, .. }] = loop_segments else {
        return None;
    };
    let p = s.start();
    let x = Ivl::from(p.x) - Ivl::from(centre.x);
    let y = Ivl::from(p.y) - Ivl::from(centre.y);
    let r = Ivl::from(*radius).hull((x * x + y * y).sqrt());
    let reach = r + Ivl::from(zone);
    reach.is_finite().then_some((*centre, reach.hi))
}

/// A strict gap in either coordinate puts the point outside the disc.
fn beyond(p: Point2, c: Point2, reach: f64) -> bool {
    let past = |d: Ivl| d.is_finite() && (d.lo > reach || d.hi < -reach);
    past(Ivl::from(p.x) - Ivl::from(c.x)) || past(Ivl::from(p.y) - Ivl::from(c.y))
}

/// Whether use `u` lies left of loop `j` where they cross: at its start, the side it leaves
/// the crossing on; else at its end, the side it comes from. `None` where `u` touches no
/// crossing with `j`, or the two run too nearly along each other there to tell.
fn crossing_side(
    draft: &Draft,
    fr: &Frame,
    at: [&[(usize, &EdgeUse)]; 2],
    u: &EdgeUse,
    j: usize,
) -> Option<bool> {
    for (leaving, starts) in [true, false].into_iter().zip(at) {
        let Some((_, w)) = starts.iter().find(|(k, _)| *k == j) else {
            continue;
        };
        let (Some(tj), Some(tu)) = (
            use_direction(draft, fr, w, true),
            use_direction(draft, fr, u, leaving),
        ) else {
            continue;
        };
        // Coming in, the use lies on the side its reversed direction points to.
        let tu = if leaving { tu } else { -tu };
        let cross = tj.x * tu.y - tj.y * tu.x;
        // The product's rounding is within a few units in the last place of the lengths'
        // product; the pin's `side_left_at_crossing` asks 64 of them.
        if cross.abs() > 64.0 * f64::EPSILON * tj.length() * tu.length() {
            return Some(cross > 0.0);
        }
    }
    None
}

/// What is paid under one stop, and the payment that sets it.
#[cfg(test)]
pub(crate) mod paid {
    use scx_num::budget::Stop;

    /// By a stop's address: the payments to come before the one that sets it, the payments told
    /// and their units.
    static STOPS: std::sync::Mutex<Vec<(usize, usize, [u64; 2])>> =
        std::sync::Mutex::new(Vec::new());

    fn key(stop: &Stop) -> usize {
        core::ptr::from_ref(stop).addr()
    }

    /// `f` with `stop` set at the payment after the first `after`: its answer, and how many
    /// payments and units were told.
    pub(crate) fn with<T>(stop: &Stop, after: usize, f: impl FnOnce() -> T) -> (T, [u64; 2]) {
        STOPS.lock().unwrap().push((key(stop), after, [0; 2]));
        let out = f();
        let mut stops = STOPS.lock().unwrap();
        let i = stops.iter().position(|s| s.0 == key(stop)).unwrap();
        (out, stops.remove(i).2)
    }

    pub(crate) fn told(stop: &Stop, units: u64) {
        let mut stops = STOPS.lock().unwrap();
        if let Some((_, left, sum)) = stops.iter_mut().find(|s| s.0 == key(stop)) {
            *sum = [sum[0] + 1, sum[1] + units];
            if *left == 0 {
                stop.set();
            }
            *left = left.saturating_sub(1);
        }
    }
}

/// Merges vertex `gone` into `keep`, the edges ending at `gone` ending at `keep` instead: a unit for
/// it, and for each run of a crossing read there. Nothing where the two are one.
fn merge_into(
    draft: &mut Draft,
    [gone, keep]: [VertexId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LocalError> {
    let ends: Vec<EdgeId> = draft
        .vertex(gone)
        .map_or_else(Vec::new, |v| v.edges().map(scx_brep::Edge::id).collect());
    for e in ends {
        let g = draft.edge_mut(e).ok_or_else(|| absent(e.into()))?;
        for end in &mut g.ends {
            if *end == gone {
                *end = keep;
            }
        }
    }
    let _one = draft.merge_vertices(&[gone], keep, &mut || crate::merge::look(budget, stop))?;
    Ok(())
}

fn absent(entity: scx_brep::Entity) -> LocalError {
    LocalDefect::Absent(scx_brep::Absent { entity }).into()
}

/// Where a point lies on an edge.
enum On {
    /// Strictly inside, at this parameter.
    Inside(f64),
    /// Within the zone of an end.
    AtEnd,
    /// Not on it.
    Off,
}

/// Where `p` (a point of the edge's carrier) lies on edge `e`.
fn on_edge(
    body: &Brep,
    e: EdgeId,
    p: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<On, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(On::Off);
    };
    if [edge.start().point(), edge.end().point()]
        .iter()
        .any(|q| q.distance(p) <= zone)
    {
        return Ok(On::AtEnd);
    }
    Ok(
        match curve.invert_within(p, Some(interval), budget, stop)? {
            Inversion::Inside(foot) if foot.distance <= zone => On::Inside(foot.at),
            _ => On::Off,
        },
    )
}

/// Whether plane segment `s` of an edge on curve `curve` is a line or a circle's arc, whose
/// meets [`carrier_meets`] gives in closed form.
fn is_carrier(s: &Segment, curve: &Curve) -> bool {
    matches!(
        (s, curve),
        (Segment::Line { .. } | Segment::Circle { .. }, _)
            | (Segment::Arc { .. }, Curve::Circle(_))
    )
}

/// Where edges `ea` and `eb` of a plane face cross inside both, as the pin's
/// `cut_at_crossings_refusing_touch` finds them for curves of any kind (its
/// `global_curve_intersect` on the pair): [`Curve::meetings`] within `zone`. `None`, the face
/// left as it is for the caller's check to refuse as the pin refuses it, where the meetings
/// are not proved to be all of them, where the edges run along each other (the pin's
/// `WallContact::RunAlong`), touch (`WallContact::Touch`: tangents no more than
/// [`PARALLEL_ANGLE_RAD`] apart), or meet within `zone` of an end (`AtLoopVertex`).
///
/// # Errors
///
/// [`LocalError`] for the stop flag and an exhausted budget.
fn curve_crossings(
    body: &Brep,
    (ea, eb): (EdgeId, EdgeId),
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Crossing>>, LocalError> {
    let shaped = |e: EdgeId| {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        Ok::<_, LocalError>(match edge.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some((curve, *interval, [edge.start().point(), edge.end().point()]))
            }
            EdgeShape::Collapsed => None,
        })
    };
    let (Some((ca, ia, ends_a)), Some((cb, ib, ends_b))) = (shaped(ea)?, shaped(eb)?) else {
        return Ok(None);
    };
    let found = match ca.meetings(ia, cb, ib, zone, budget, stop) {
        Ok(m) => m,
        Err(e @ (CurveError::Stopped | CurveError::Exhausted(_))) => return Err(e.into()),
        Err(_) => return Ok(None),
    };
    if !found.proved {
        return Ok(None);
    }
    let sine = fmath::sin(PARALLEL_ANGLE_RAD);
    let mut out = Vec::with_capacity(found.meets.len());
    for m in &found.meets {
        let Meeting::Point { t: [ta, tb], .. } = *m else {
            return Ok(None);
        };
        let p = ca.point(ta);
        if ends_a
            .iter()
            .chain(&ends_b)
            .any(|end| p.distance(*end) <= zone)
        {
            return Ok(None);
        }
        let [da] = ca.jet::<1>(ta, Approach::Above).d;
        let [db] = cb.jet::<1>(tb, Approach::Above).d;
        let lengths = da.length() * db.length();
        if !(lengths > 0.0 && da.cross(db).length() > sine * lengths) {
            return Ok(None);
        }
        out.push(Crossing {
            at: p,
            cuts: [(ea, ta), (eb, tb)],
        });
    }
    Ok(Some(out))
}

/// Where the carriers of two plane segments (lines and circles) meet, transversally: `None`
/// for a pair that touches or runs along each other within `zone`, or is of another kind. Each
/// segment comes with its edge's curve: an arc's circle has the curve's own radius, not the
/// distance of the arc's (vertex) end from the centre, which may stand off the circle by the
/// vertex's gap (PF1194; the pin's `crossings_of` evaluates the edge's own curve).
fn carrier_meets(
    (a, ca): (&Segment, &Curve),
    (b, cb): (&Segment, &Curve),
    zone: f64,
) -> Option<Vec<Point2>> {
    enum Carrier {
        /// Both ends as they are stored: one rebuilt from the other and the step between them is
        /// off by its rounding, and the answer would turn with the segment.
        Line([Point2; 2]),
        Circle(Point2, f64),
    }
    let carrier = |s: &Segment, curve: &Curve| match (*s, curve) {
        (Segment::Line { start, end }, _) => Some(Carrier::Line([start, end])),
        (Segment::Arc { centre, .. }, Curve::Circle(c)) => {
            Some(Carrier::Circle(centre, c.radius().mm()))
        }
        (Segment::Circle { centre, radius, .. }, _) => Some(Carrier::Circle(centre, radius)),
        _ => None,
    };
    // The rounding of a distance between places no farther out than `size`, and of a projection
    // onto a segment there: two segments are clear of each other where they are over `zone` apart
    // by more than that.
    let rounding = |size: f64| rounding_of_copies(size).mm();
    let line_circle = |[p, q]: [Point2; 2], c: Point2, r: f64| {
        let d = q - p;
        let len = d.length();
        let u = d * (1.0 / len);
        let proj = (c - p).dot(u);
        let foot = p + u * proj;
        let h = foot.distance(c);
        if h > r + zone {
            return Some(Vec::new());
        }
        if (h - r).abs() <= zone {
            // The infinite line is tangent to the circle at `foot`. A segment that ends before
            // `foot` is nearest to the circle at that end: where the end is clear of the circle,
            // so is the segment.
            let size = [p, q, c].map(Point2::max_dimension);
            let slack = rounding(size.into_iter().fold(r, f64::max));
            let nearest = if proj < -slack {
                Some(p)
            } else if proj > len + slack {
                Some(q)
            } else {
                None
            };
            if nearest.is_some_and(|end| end.distance(c) > r + zone + slack) {
                return Some(Vec::new());
            }
            return None;
        }
        let s = (r * r - h * h).sqrt();
        Some(vec![foot - u * s, foot + u * s])
    };
    match (carrier(a, ca)?, carrier(b, cb)?) {
        (Carrier::Line([p, p1]), Carrier::Line([q, q1])) => {
            let (d, e) = (p1 - p, q1 - q);
            let cross = d.x * e.y - d.y * e.x;
            if cross == 0.0 {
                let n = d.length();
                let off = ((q - p).x * d.y - (q - p).y * d.x).abs() / n;
                if off > zone {
                    return Some(Vec::new());
                }
                // Collinear segments that do not overlap along their shared line within `zone`
                // do not run along each other.
                let size = [p, p1, q, q1].map(Point2::max_dimension);
                let apart = zone + rounding(size.into_iter().fold(0.0, f64::max));
                let u = d * (1.0 / n);
                let t0 = (q - p).dot(u);
                let t1 = (q1 - p).dot(u);
                return (t0.max(t1) < -apart || t0.min(t1) > n + apart).then(Vec::new);
            }
            let t = ((q - p).x * e.y - (q - p).y * e.x) / cross;
            Some(vec![p + d * t])
        }
        (Carrier::Line(ends), Carrier::Circle(c, r))
        | (Carrier::Circle(c, r), Carrier::Line(ends)) => line_circle(ends, c, r),
        (Carrier::Circle(c, r), Carrier::Circle(k, s)) => {
            let d = c.distance(k);
            if d <= zone && (r - s).abs() <= zone {
                return None;
            }
            if d > r + s + zone || d < (r - s).abs() - zone {
                return Some(Vec::new());
            }
            if (d - (r + s)).abs() <= zone || (d - (r - s).abs()).abs() <= zone {
                return None;
            }
            let a = (d * d + r * r - s * s) / (2.0 * d);
            let h = (r * r - a * a).sqrt();
            let u = (k - c) * (1.0 / d);
            let w = Vec2::new(-u.y, u.x);
            let m = c + u * a;
            Some(vec![m + w * h, m - w * h])
        }
    }
}

/// The stretches joined end to start into loops: `None` where two start at one vertex or one
/// is left open.
fn chained(stretches: &[Stretch]) -> Option<Vec<Vec<Stretch>>> {
    let mut by_start: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (i, s) in stretches.iter().enumerate() {
        if by_start.insert(s.start, i).is_some() {
            return None;
        }
    }
    let mut used = vec![false; stretches.len()];
    let mut loops = Vec::new();
    for first in 0..stretches.len() {
        if used.get(first).copied().unwrap_or(true) {
            continue;
        }
        let mut lp = Vec::new();
        let mut i = first;
        loop {
            let slot = used.get_mut(i)?;
            if *slot {
                return None;
            }
            *slot = true;
            let s = stretches.get(i)?;
            lp.push(s.clone());
            i = *by_start.get(&s.end)?;
            if i == first {
                break;
            }
        }
        loops.push(lp);
    }
    Some(loops)
}

/// The middle of stretch `s`'s edge, in the plane's frame `fr`.
fn stretch_mid(draft: &Draft, fr: &Frame, s: &Stretch) -> Option<Point2> {
    let g = draft.edge(s.edge)?.geometry();
    let EdgeShape::Curve { curve, interval } = &g.shape else {
        return None;
    };
    Some(plane_point(fr, curve.point(interval.mid())))
}

/// A loop of stretches as plane segments.
fn segments(draft: &Draft, fr: &Frame, lp: &[Stretch]) -> Option<Vec<Segment>> {
    lp.iter()
        .map(|s| {
            let g = draft.edge(s.edge)?.geometry();
            let EdgeShape::Curve { curve, .. } = &g.shape else {
                return None;
            };
            let ends = [
                draft.vertex(s.start)?.record().point,
                draft.vertex(s.end)?.record().point,
            ];
            use_segment(curve, s.sense, ends, s.start == s.end, fr)
        })
        .collect()
}

/// How the walls of lens `lp` (of face `f`, whose outward normal is `outward`) leave it, or
/// `None` for a lens of a kind not built.
fn lens_kind(
    draft: &Draft,
    f: FaceId,
    lp: &[Stretch],
    outward: Vec3,
    moved: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Lens>, LocalError> {
    // The lens's two stretches, each a run of uses from one loop: turned to start where the
    // loop changes.
    let n = lp.len();
    let Some(start) = (0..n).find(|&i| {
        let prev = lp.get((i + n - 1) % n).map(|s| s.from);
        lp.get(i).map(|s| s.from) != prev
    }) else {
        return Ok(None);
    };
    let turned: Vec<&Stretch> = lp.iter().cycle().skip(start).take(n).collect();
    let Some(head) = turned.first().map(|s| s.from) else {
        return Ok(None);
    };
    let split = turned.iter().position(|s| s.from != head).unwrap_or(n);
    let (one, two) = turned.split_at(split);
    if two.is_empty()
        || two
            .iter()
            .any(|s| s.from == head || Some(s.from) != two.first().map(|t| t.from))
    {
        return Ok(None);
    }
    let runs = [one, two];
    // Each run's walls in its order, and whether a run comes back to one after another.
    let mut again = false;
    let mut walls: [Vec<FaceId>; 2] = [Vec::new(), Vec::new()];
    let mut sides: [Option<f64>; 2] = [None; 2];
    for (r, run) in runs.iter().enumerate() {
        for s in *run {
            let edge = draft.edge(s.edge).ok_or_else(|| absent(s.edge.into()))?;
            if edge.fins().len() != 2 {
                return Ok(None);
            }
            let Some(fin) = edge.fins().find(|x| x.face != f) else {
                return Ok(None);
            };
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                return Ok(None);
            };
            let wall = draft
                .face(fin.face)
                .ok_or_else(|| absent(fin.face.into()))?;
            let t = interval.mid();
            let p = curve.point(t);
            let along = curve.jet::<1>(t, Approach::Above).d[0] * fin.sense.sign();
            let surface = wall.surface();
            let uv = surface.invert(p, None, None, budget, stop)?.foot().at;
            let Some(n) = surface.normal(uv, [Approach::Above; 2]) else {
                return Ok(None);
            };
            // Into the wall from the edge: a face lies left of its use seen from its front.
            let into = n.as_vec().cross(along);
            let lean = into.dot(outward);
            // A wall tangent to the face along the edge (a round's offset beside the floor's,
            // solidcore#3329) leaves it by its bend: the side is the certified sign of its
            // second-order rise ([`bend_side`]), and a lens whose sign is not proved is not
            // built.
            let side = if lean.abs() > EFF_ZERO_RAD * into.length() {
                lean.signum()
            } else {
                let Some(side) = bend_side(surface, uv, into, outward) else {
                    return Ok(None);
                };
                side
            };
            if sides.get(r).copied().flatten().is_some_and(|x| x != side) {
                return Ok(None);
            }
            if let (Some(sd), Some(w)) = (sides.get_mut(r), walls.get_mut(r)) {
                *sd = Some(side);
                if w.last() != Some(&fin.face) {
                    pay(budget, stop, units(w.len()))?;
                    again |= w.contains(&fin.face);
                    w.push(fin.face);
                }
            }
        }
    }
    let [Some(a), Some(b)] = sides else {
        return Ok(None);
    };
    let walled = a != b && walls.iter().flatten().all(|w| moved.contains(w));
    if a != b && !walled {
        return Ok(Some(Lens::Turned));
    }
    // One side, or walled: each stretch along its walls, no wall on both. A stretch along
    // several walls in turn (a lens across their corner, #26597, one stretch or both) is
    // built on one side ([`meet_along`]); a walled lens along several is not built yet.
    // A run that comes back to a wall after another is not cut (the pin's `LoopCrossing::Unmerged`,
    // #26597). A lens kept turned over cuts no wall, so it may: the foot of a rib open at three
    // sides that all stand past the outer loop starts and ends on the rib's fourth side.
    let [wa, wb] = &walls;
    if again || wa.is_empty() || wb.is_empty() || wa.iter().any(|w| wb.contains(w)) {
        return Ok(None);
    }
    if (wa.len() > 1 || wb.len() > 1) && a != b {
        return Ok(None);
    }
    let (Some(s0), Some(s1)) = (one.first(), two.first()) else {
        return Ok(None);
    };
    Ok(Some(Lens::Cut(CutLens {
        walls,
        stretches: [
            one.iter().map(|s| s.edge).collect(),
            two.iter().map(|s| s.edge).collect(),
        ],
        ends: [s0.start, s1.start],
        sides: [a, b],
    })))
}

/// The side of the face's plane, along `outward`, that `surface` leaves it on from `uv` in
/// the tangent direction `into`, where it is tangent to the plane there: the sign of the
/// second derivative along `outward` of the surface's uv line from `uv` whose tangent is
/// `into`, enclosed in rounded interval arithmetic ([`Jet2`] through the kind's ring
/// evaluator). `None` where the enclosure holds 0 (a degenerate tie, a plane), or the kind has
/// no ring evaluator (a NURBS or procedural surface).
fn bend_side(surface: &Surface, uv: Point2, into: Vec3, outward: Vec3) -> Option<f64> {
    // `into` in uv: the least-squares solution of `J w = into`. Any uv direction whose image
    // runs into the wall serves: the rise's sign does not depend on its length.
    let jet = surface.jet::<1>(uv, [Approach::Above; 2]);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (a, b) = (su.dot(into), sv.dot(into));
    let det = e * g - f * f;
    let w = Vec2::new((g * a - f * b) / det, (e * b - f * a) / det);
    if !(w.x.is_finite() && w.y.is_finite()) {
        return None;
    }
    let t = Jet2::variable(Ivl::from(0.0));
    let line = |o: f64, d: f64| t * Jet2::lift_ivl(Ivl::from(d)) + Jet2::lift_ivl(Ivl::from(o));
    let (u, v) = (line(uv.x, w.x), line(uv.y, w.y));
    let p = match surface {
        Surface::Cylinder(s) => s.eval(u, v, uv),
        Surface::Cone(s) => s.eval(u, v, uv),
        Surface::Sphere(s) => s.eval(u, v, uv),
        Surface::Torus(s) => s.eval(u, v, uv),
        _ => return None,
    };
    let rise = p.x.d2 * Ivl::from(outward.x)
        + p.y.d2 * Ivl::from(outward.y)
        + p.z.d2 * Ivl::from(outward.z);
    if rise.lo > 0.0 {
        Some(1.0)
    } else if rise.hi < 0.0 {
        Some(-1.0)
    } else {
        None
    }
}

/// A piece of a section taken along a path: its curve, its interval, and whether the path
/// runs with the curve's parameter.
type Piece = (Curve, Extent1d, bool);

/// The meet of the two walls' surfaces between the lens's crossings, on the walls' side of
/// the face: the pieces of the section from `ends[0]` to `ends[1]`, in order (more than one
/// where a branch the section traces ends at a surface's seam and the next begins there).
/// [`Met::NoRun`] where the section is certified and no run of its pieces joins the two on
/// that side: the only answer the chained meet ([`chain`], PF1283) is tried on.
///
/// Walls on opposite sides (`sides`, walled) are carried on past the lens on their surfaces
/// (the pin's `extend_walls_across`): the meet is the run on one side, on the region of the
/// wall that leaves the face there and past the other's edge on its surface.
/// [`Met::NoRun`] where such a run is found on neither side, [`Met::Undecided`] on both.
#[allow(clippy::too_many_arguments)]
fn meet(
    work: &mut Work<'_, '_>,
    draft: &Draft,
    walls: [FaceId; 2],
    named: EdgeId,
    ends: [VertexId; 2],
    sides: [f64; 2],
    outward: Vec3,
) -> Result<Met, LocalError> {
    let corners = work.work_box(&BTreeSet::new())?;
    // A meet the section does not certify (walls all but tangent) is a lens not built: the
    // face is left for the caller's check, as the pin leaves a crossing it does not resolve
    // (`unresolved`). A defect or the stop flag is passed on.
    let pieces = match work.section(named, walls[0], walls[1], &corners) {
        Ok(NewCurve::Pieces(pieces, _)) => pieces,
        Ok(_) | Err(LocalError::Unsupported(_)) => return Ok(Met::Undecided),
        Err(e) => return Err(e),
    };
    let (Some(a), Some(b)) = (draft.vertex(ends[0]), draft.vertex(ends[1])) else {
        return Ok(Met::Undecided);
    };
    let (pa, pb) = (a.record().point, b.record().point);
    let tol = work.tol;
    // Where each piece holds a point, within the tolerance.
    let on = |i: usize, p: Point3, work: &mut Work<'_, '_>| -> Result<Option<f64>, LocalError> {
        let Some(c) = pieces.get(i) else {
            return Ok(None);
        };
        Ok(
            match work
                .feet
                .invert(&c.curve, p, Some(&c.span), work.budget, work.stop)?
            {
                Inversion::Inside(f) if f.distance <= tol => Some(f.at),
                _ => None,
            },
        )
    };
    let mut found: Option<Vec<Piece>> = None;
    for (k, &side) in sides.iter().enumerate() {
        if sides.get(..k).is_some_and(|before| before.contains(&side)) {
            continue;
        }
        // The walls whose own regions hold the meet: those that leave on its side.
        let held: Vec<FaceId> = walls
            .iter()
            .zip(sides)
            .filter(|&(_, s)| s == side)
            .map(|(&w, _)| w)
            .collect();
        let mut here: Option<Vec<Piece>> = None;
        for first in 0..pieces.len() {
            let Some(t0) = on(first, pa, work)? else {
                continue;
            };
            for up in [true, false] {
                let mut path: Vec<Piece> = Vec::new();
                let (mut i, mut t, mut up) = (first, t0, up);
                let mut done = false;
                // Each piece once, a closed one in its two parts.
                for _ in 0..=pieces.len() {
                    let Some(c) = pieces.get(i) else { break };
                    let end = if up { c.span.max() } else { c.span.min() };
                    if let Some(tb) = on(i, pb, work)?
                        && (if up { tb > t } else { tb < t })
                    {
                        let Some(iv) = Extent1d::new(t.min(tb), t.max(tb)) else {
                            break;
                        };
                        path.push((c.curve.clone(), iv, up));
                        done = true;
                        break;
                    }
                    let Some(iv) = Extent1d::new(t.min(end), t.max(end)) else {
                        break;
                    };
                    path.push((c.curve.clone(), iv, up));
                    // The next piece begins or ends where this one ends.
                    let q = c.curve.point(end);
                    // A closed piece runs on from its own other end.
                    let next = pieces.iter().enumerate().find_map(|(j, d)| {
                        let (lo, hi) = (d.span.min(), d.span.max());
                        let from_lo = j != i || up;
                        let from_hi = j != i || !up;
                        if from_lo && d.curve.point(lo).distance(q) <= tol {
                            Some((j, lo, true))
                        } else if from_hi && d.curve.point(hi).distance(q) <= tol {
                            Some((j, hi, false))
                        } else {
                            None
                        }
                    });
                    let Some((j, tj, uj)) = next else { break };
                    (i, t, up) = (j, tj, uj);
                }
                let leaves =
                    |(c, iv, _): &Piece| (c.point(iv.mid()) - pa).dot(outward) * side > 0.0;
                if done && path.iter().all(leaves) && on_walls(work, &held, &path)? {
                    here = Some(path);
                    break;
                }
            }
            if here.is_some() {
                break;
            }
        }
        if let Some(path) = here {
            if found.is_some() {
                return Ok(Met::Undecided);
            }
            found = Some(path);
        }
    }
    Ok(found.map_or(Met::NoRun, Met::Run))
}

/// A one-sided lens whose stretches run along several walls in turn ([`meet_along`]).
struct Along<'a> {
    /// Each stretch's walls in the order the meet passes them (from the lens's first end):
    /// one or several each, not one and one.
    runs: [&'a [FaceId]; 2],
    /// The lens's vertices besides its ends.
    inner: &'a BTreeSet<VertexId>,
    /// The lens's edges.
    lens: &'a BTreeSet<EdgeId>,
}

/// The meet of a one-sided lens across corners of its walls (the pin's `cut_passing_walls`
/// at pin 303f928276, #26597: a chamfer moved out past a box's corner edge, the chamfer
/// itself one cone or two half cones): from `ends[0]` to `ends[1]`, the walls of the two
/// stretches met pair by pair. At each pair the next junction is where a run's shared edge
/// with its next wall, the one hanging into the lens from its vertex between their
/// stretches, hits the other run's current wall's surface: that edge's hit nearest the
/// vertex ([`Work::hit`]), inside the edge. Where both runs' edges hit inside, the one whose
/// hit lies on the other run's current wall's region is the junction (one cone's corner
/// edge hits the surface the next half cone shares too). Between two of the lens's ends and
/// junctions, the leg is the one run of the section of the pair through both
/// ([`chain::runs`]), leaving the face on `side` and lying on both walls' regions at its
/// middle, as [`meet`] holds its path. The legs in turn are the meet; the junctions cut
/// their edges there (the caller's hanging edges, the pin's `vertex_on`). The pin walks every
/// pair's intersection curves from crossing to crossing; the pairs here are those the
/// junctions pass, each section read once. [`Met::Undecided`] where a junction or a leg is
/// not the one found: the lens is not built (the pin's `LoopCrossing::Unmerged`).
#[allow(clippy::too_many_arguments)]
fn meet_along(
    work: &mut Work<'_, '_>,
    draft: &Draft,
    along: &Along<'_>,
    named: EdgeId,
    ends: [VertexId; 2],
    side: f64,
    outward: Vec3,
) -> Result<Met, LocalError> {
    let corners = work.work_box(&BTreeSet::new())?;
    let (Some(a), Some(b)) = (draft.vertex(ends[0]), draft.vertex(ends[1])) else {
        return Ok(Met::Undecided);
    };
    let (pa, pb) = (a.record().point, b.record().point);
    let tol = work.tol;
    // The section of a pair is read with the run of one wall first, as the one-run meet
    // always read it.
    let first = along.runs[0].len() > 1 && along.runs[1].len() == 1;
    let mut at = [0_usize; 2];
    let mut points = vec![pa];
    let mut pairs: Vec<[FaceId; 2]> = Vec::new();
    loop {
        let (Some(&w0), Some(&w1)) = (along.runs[0].get(at[0]), along.runs[1].get(at[1])) else {
            return Ok(Met::Undecided);
        };
        let now = [w0, w1];
        // Each run's junction with its next wall on the other run's current wall.
        let mut found: Vec<(usize, Point3, FaceId)> = Vec::new();
        for (r, (run, &i)) in along.runs.iter().zip(&at).enumerate() {
            let (Some(&w), Some(&x)) = (run.get(i), run.get(i + 1)) else {
                continue;
            };
            let across = if r == 0 { w1 } else { w0 };
            let other = work.surface_of(across)?.clone();
            // The edge of the two walls hanging into the lens from one of its vertices.
            let mut shared: Vec<(EdgeId, Point3)> = Vec::new();
            for &v in along.inner {
                let vx = draft.vertex(v).ok_or_else(|| absent(v.into()))?;
                for e in vx.edges() {
                    let faces: BTreeSet<FaceId> = e.fins().map(|fin| fin.face).collect();
                    if !along.lens.contains(&e.id()) && faces == BTreeSet::from([w, x]) {
                        shared.push((e.id(), vx.record().point));
                    }
                }
            }
            let [(e, near)] = shared[..] else {
                return Ok(Met::Undecided);
            };
            let geom = draft.edge(e).ok_or_else(|| absent(e.into()))?.geometry();
            let EdgeShape::Curve { curve, interval } = &geom.shape else {
                return Ok(Met::Undecided);
            };
            let Some(p) = work.hit(curve, &other, near, &corners)? else {
                continue;
            };
            if let Inversion::Inside(foot) =
                work.feet
                    .invert(curve, p, Some(interval), work.budget, work.stop)?
                && foot.distance <= tol
            {
                found.push((r, p, across));
            }
        }
        if found.is_empty() {
            if at[0] + 1 == along.runs[0].len() && at[1] + 1 == along.runs[1].len() {
                pairs.push(now);
                break;
            }
            return Ok(Met::Undecided);
        }
        if found.len() > 1 {
            let mut held = Vec::new();
            for &(r, p, across) in &found {
                if on_region(work, across, p)? {
                    held.push((r, p, across));
                }
            }
            found = held;
        }
        let [(r, p, _)] = found[..] else {
            return Ok(Met::Undecided);
        };
        pairs.push(now);
        points.push(p);
        if r == 0 {
            at[0] += 1;
        } else {
            at[1] += 1;
        }
    }
    points.push(pb);
    let mut path: Vec<Piece> = Vec::new();
    for (k, pair) in pairs.iter().enumerate() {
        let (Some(&from), Some(&to)) = (points.get(k), points.get(k + 1)) else {
            return Ok(Met::Undecided);
        };
        let [x, y] = if first { [pair[1], pair[0]] } else { *pair };
        let pieces = match work.section(named, x, y, &corners) {
            Ok(NewCurve::Pieces(pieces, _)) => pieces,
            Ok(_) | Err(LocalError::Unsupported(_)) => return Ok(Met::Undecided),
            Err(e) => return Err(e),
        };
        let mut legs = Vec::new();
        for run in chain::runs(work, &pieces, from, to)? {
            let leaves = |(c, iv, _): &Piece| (c.point(iv.mid()) - pa).dot(outward) * side > 0.0;
            if run.iter().all(leaves) && on_walls(work, &[x, y], &run)? {
                legs.push(run);
            }
        }
        let mut legs = legs.into_iter();
        let (Some(leg), None) = (legs.next(), legs.next()) else {
            return Ok(Met::Undecided);
        };
        path.extend(leg);
    }
    Ok(Met::Run(path))
}

/// What [`meet`] decided.
enum Met {
    /// The run from one crossing to the other.
    Run(Vec<Piece>),
    /// The section is certified and no run of it joins the crossings on the walls' side.
    NoRun,
    /// Not decided: a section not certified, an end gone, or a run on both sides.
    Undecided,
}

/// Whether each piece of `path` lies on the regions of `walls` at its middle (a run of the
/// section past a wall's other edges is not their meet).
fn on_walls(work: &mut Work<'_, '_>, walls: &[FaceId], path: &[Piece]) -> Result<bool, LocalError> {
    for (c, iv, _) in path {
        let p = c.point(iv.mid());
        for &w in walls {
            if !on_region(work, w, p)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether `p`'s foot on the wall's surface lies on its region (inside or near its loops).
fn on_region(work: &mut Work<'_, '_>, wall: FaceId, p: Point3) -> Result<bool, LocalError> {
    let face = work.body.face(wall).ok_or_else(|| absent(wall.into()))?;
    let (uv, _) = work.foot(face.surface(), p)?;
    Ok(matches!(
        face.contains_uv(uv),
        Some(scx_brep::UvSide::Inside | scx_brep::UvSide::Near)
    ))
}

/// The parameter of `c`, past the end of `iv` at its start (`at_start`) or its end, where its
/// own continuation holds `p` within the tolerance: a walled wall's hanging edge carried on
/// to the meet. `None` where `p` is not on the continuation past that end.
fn carried_to(
    work: &mut Work<'_, '_>,
    c: &Curve,
    iv: &Extent1d,
    p: Point3,
    at_start: bool,
) -> Result<Option<f64>, LocalError> {
    let foot = *work.feet.invert(c, p, None, work.budget, work.stop)?.foot();
    let past = if at_start {
        foot.at < iv.min()
    } else {
        foot.at > iv.max()
    };
    Ok((foot.distance <= work.tol && past).then_some(foot.at))
}

/// A use's image before the face's pcurves are written.
fn unwritten() -> UseGeom {
    UseGeom::Point(Point2::new(0.0, 0.0))
}

/// `loops` with each run of uses of `gone` replaced by the meet's edges `along` between the
/// run's first and last vertices, found on the meet's vertex `chain`, and how many meet edges
/// the runs use: `None` where a run does not start and end on the chain.
fn rerouted(
    draft: &Draft,
    loops: &[LoopRecord],
    gone: &BTreeSet<EdgeId>,
    chain: &[VertexId],
    along: &[(EdgeId, bool)],
) -> Option<(Vec<LoopRecord>, usize)> {
    // A use's start and end vertices.
    let span = |u: &EdgeUse| -> Option<[VertexId; 2]> {
        let [a, b] = draft.edge(u.edge)?.geometry().ends;
        Some(if u.sense == Sense::Forward {
            [a, b]
        } else {
            [b, a]
        })
    };
    let mut used = 0;
    let mut out = Vec::with_capacity(loops.len());
    for lp in loops {
        let n = lp.uses.len();
        let hit = |u: &EdgeUse| gone.contains(&u.edge);
        if !lp.uses.iter().any(hit) {
            out.push(lp.clone());
            continue;
        }
        if lp.uses.iter().all(hit) {
            return None;
        }
        // Start at a run's first use so that no run wraps.
        let start = (0..n).find(|&i| {
            lp.uses.get(i).is_some_and(hit) && !lp.uses.get((i + n - 1) % n).is_some_and(hit)
        })?;
        let mut turned = lp.uses.clone();
        turned.rotate_left(start);
        let mut uses: Vec<EdgeUse> = Vec::with_capacity(n);
        let mut rest = turned.as_slice();
        while let Some(first) = rest.first() {
            if !hit(first) {
                uses.push(first.clone());
                rest = rest.get(1..)?;
                continue;
            }
            let len = rest.iter().take_while(|u| hit(u)).count();
            let [from, _] = span(first)?;
            let [_, to] = span(rest.get(len - 1)?)?;
            rest = rest.get(len..)?;
            let a = chain.iter().position(|&v| v == from)?;
            let b = chain.iter().position(|&v| v == to)?;
            if a == b {
                return None;
            }
            let (lo, hi) = (a.min(b), a.max(b));
            let mut run: Vec<EdgeUse> = along
                .get(lo..hi)?
                .iter()
                .map(|&(m, forward)| {
                    let sense = if (a < b) == forward {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    EdgeUse::new(m, sense, unwritten())
                })
                .collect();
            if b < a {
                run.reverse();
            }
            used += hi - lo;
            uses.extend(run);
        }
        out.push(LoopRecord::new(uses));
    }
    Some((out, used))
}

#[cfg(test)]
mod tests {
    use scx_brep::{Document, RegionId, ShellRecord, VertexRecord};
    use scx_curve::Circle;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    use super::*;

    #[test]
    fn the_disc_band_holds_the_seam_and_the_zone() {
        let c = Point2::new(1.0e16, 0.0);
        let rim = Segment::circle(c, 1.5, Sense::Reversed);
        // Here adding 1.5 to x places the seam two units from the centre.
        let (centre, reach) = disc_band(&[rim], 0.125).unwrap();
        assert_eq!(rim.start().x - c.x, 2.);
        assert!(!beyond(rim.start(), centre, reach));
        assert!(!beyond(Point2::new(c.x, -2.125), centre, reach));
        assert!(beyond(Point2::new(c.x, 2.25), centre, reach));
        assert!(disc_band(&[Segment::line(c, rim.start())], 0.125).is_none());
    }

    /// PF1194: an arc's carrier is its edge's circle. The arc's ends stand off the circle of
    /// radius 10 by 1e-4 (a vertex gap far above the zone), and a line through the centre
    /// meets the carrier on the circle itself, not at the ends' radius.
    #[test]
    fn an_arc_meets_on_its_own_circle_not_at_its_ends_radius() {
        let gap = 1e-4;
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let circle =
            Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap());
        let r = 10.0 + gap;
        let arc = Segment::arc(
            Point2::new(0.0, 0.0),
            Point2::new(r, 0.0),
            Point2::new(0.0, r),
            Sense::Forward,
        );
        let line_curve = Curve::Line(
            scx_curve::Line::new(Point3::new(-20.0, -20.0, 0.0), Vec3::new(1.0, 1.0, 0.0)).unwrap(),
        );
        let line = Segment::line(Point2::new(-20.0, -20.0), Point2::new(20.0, 20.0));
        let meets = carrier_meets((&arc, &circle), (&line, &line_curve), 1e-6).unwrap();
        assert_eq!(meets.len(), 2);
        for p in meets {
            let off = (p.distance(Point2::new(0.0, 0.0)) - 10.0).abs();
            assert!(off < 1e-12, "meet {p:?} stands {off} off the circle");
        }
        // Two arcs of one gapped circle against an exact one of radius 10 about (10, 0).
        let far = Curve::Circle(
            Circle::new(
                Frame::new(Point3::new(10.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
                Length::from_mm(10.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let other = Segment::circle(Point2::new(10.0, 0.0), 10.0, Sense::Forward);
        let meets = carrier_meets((&arc, &circle), (&other, &far), 1e-6).unwrap();
        assert_eq!(meets.len(), 2);
        for p in meets {
            assert!((p.x - 5.0).abs() < 1e-12, "meet {p:?} is not on x = 5");
        }
    }

    /// A sheet on `z = 0` bounded by the polygons `rings`, the first outside; its face.
    fn sheet(rings: &[Vec<[f64; 2]>]) -> (Draft, FaceId) {
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let mut loops = Vec::new();
        for ring in rings {
            let at: Vec<_> = ring.iter().map(|p| Point3::new(p[0], p[1], 0.0)).collect();
            let corners = at
                .iter()
                .map(|p| d.add_vertex(VertexRecord::new(*p)).unwrap());
            let v: Vec<_> = corners.collect();
            let uses = (0..at.len()).map(|i| {
                let j = (i + 1) % at.len();
                let curve = scx_curve::Line::new(at[i], at[j] - at[i]).unwrap();
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(curve),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                let e = d.add_edge(EdgeGeom::new(shape, [v[i], v[j]])).unwrap();
                (e, Sense::Forward)
            });
            loops.push(uses.collect::<Vec<_>>());
        }
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let loops = d.exact_loops(&plane, &loops, &Document::default()).unwrap();
        let face = d.add_face(FaceRecord::new(plane, [shell, shell], loops));
        (d, face.unwrap())
    }

    fn square(x: f64, y: f64, side: f64) -> Vec<[f64; 2]> {
        vec![[x, y], [x, y + side], [x + side, y + side], [x + side, y]]
    }

    fn read(d: &Draft, f: FaceId, budget: &mut Budget) -> Result<Crossed, LocalError> {
        let res = Document::default().resolution();
        draft_loops_cross(d.face(f).unwrap(), res, budget, &Stop::new())
    }

    /// Four holes in a square, the last two over each other or apart; and an outline that crosses
    /// itself. The two that cross are the last pair of loops read.
    #[test]
    fn a_crossing_between_the_last_two_holes_is_found_and_a_miss_is_none() {
        let around = vec![[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]];
        for (last, crosses) in [(15.0, true), (17.0, false)] {
            let holes = [(2.0, 2.0), (2.0, 14.0), (14.0, 14.0), (last, last)];
            let mut rings = vec![around.clone()];
            rings.extend(holes.map(|(x, y)| square(x, y, 2.0)));
            let (d, face) = sheet(&rings);
            let mut all = Budget::unlimited();
            let want = if crosses {
                Crossed::Shown(ReplaceRefusal::LoopsCross { face })
            } else {
                Crossed::NotSeen
            };
            assert_eq!(read(&d, face, &mut all).unwrap(), want);
            // any smaller grant ends the work within it, and says so
            for grant in 0..all.used() {
                let mut short = Budget::new(grant);
                let spent = read(&d, face, &mut short);
                assert!(
                    matches!(
                        spent,
                        Err(LocalError::Defect(LocalDefect::Curve(
                            CurveError::Exhausted(_)
                        )))
                    ),
                    "{grant}: {spent:?}"
                );
            }
        }
        let (d, face) = sheet(&[vec![[0.0, 0.0], [4.0, 4.0], [4.0, 0.0], [0.0, 3.0]]]);
        let want = Crossed::Shown(ReplaceRefusal::LoopCrossesItself { face });
        assert_eq!(read(&d, face, &mut Budget::unlimited()).unwrap(), want);
    }

    /// An edge with no curve yet is told apart from no crossing.
    #[test]
    fn an_edge_not_written_is_not_read_as_clear() {
        let (mut d, _) = sheet(&[square(0.0, 0.0, 2.0)]);
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let v = d.add_vertex(VertexRecord::new(Point3::ORIGIN)).unwrap();
        let e = d.add_edge_pending([v, v]).unwrap();
        let lp = LoopRecord::new(vec![EdgeUse::new(
            e,
            Sense::Forward,
            UseGeom::Point(Point2::new(0.0, 0.0)),
        )]);
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let face = d.add_face(FaceRecord::new(plane, [shell, shell], vec![lp]));
        let got = read(&d, face.unwrap(), &mut Budget::unlimited()).unwrap();
        assert_eq!(got, Crossed::Unread);
    }

    /// The edges are collected for a few units each, however many there are, and a stop asked
    /// between two loops ends it there.
    #[test]
    fn the_edges_are_paid_for_one_by_one_and_a_stop_ends_their_collection() {
        let n = 4096_u32;
        let turn = |i: u32| std::f64::consts::TAU * f64::from(i) / f64::from(n);
        let round = (0..n).map(|i| [90.0 * fmath::cos(turn(i)), 90.0 * fmath::sin(turn(i))]);
        let (d, face) = sheet(&[round.collect(), square(0.0, 0.0, 2.0)]);
        let collected = u64::from(n) * 3 + 1 + 4 * 3 + 1;
        let mut short = Budget::new(collected);
        assert!(read(&d, face, &mut short).is_err());
        // the first pair is the one refused
        assert_eq!(short.used(), collected + 1);

        let (mut all, stop) = (Budget::unlimited(), Stop::new());
        let face = d.face(face).unwrap();
        let loops = face.loops().enumerate().map(|(i, lp)| {
            if i == 1 {
                stop.set();
            }
            lp
        });
        let res = Document::default().resolution();
        let stopped = crossings_of(loops, res, &mut all, &stop, true);
        assert!(matches!(stopped, Err(LocalError::Stopped)));
        assert_eq!(all.used(), u64::from(n) * 3 + 1);
    }

    /// Disjoint segments that happen to lie on the same infinite line or whose infinite line is
    /// tangent to a distant circle do not touch or run along each other: `carrier_meets` must
    /// return `Some(vec![])` rather than `None` (which aborts `find_crossings` / `resolve_face`).
    #[test]
    fn carrier_meets_ignores_disjoint_collinear_and_distant_tangent_segments() {
        let zone = 1e-6;
        // Two collinear line segments on y = 10, separated by a 4 mm gap (x in [10, 20] vs [-2, 6]).
        let la = Segment::line(Point2::new(10.0, 10.0), Point2::new(20.0, 10.0));
        let ca = Curve::Line(
            scx_curve::Line::new(Point3::new(10.0, 10.0, 0.0), Vec3::new(10.0, 0.0, 0.0)).unwrap(),
        );
        let lb = Segment::line(Point2::new(-2.0, 10.0), Point2::new(6.0, 10.0));
        let cb = Curve::Line(
            scx_curve::Line::new(Point3::new(-2.0, 10.0, 0.0), Vec3::new(8.0, 0.0, 0.0)).unwrap(),
        );
        assert_eq!(
            carrier_meets((&la, &ca), (&lb, &cb), zone),
            Some(Vec::new()),
            "disjoint collinear segments 4 mm apart must not abort carrier_meets"
        );

        // Line segment on y = 5, x in [10, 20], whose infinite line is tangent at (1, 5) to a
        // circle centred at (1, 8) of radius 3 (9 mm away from the segment).
        let lc = Segment::line(Point2::new(10.0, 5.0), Point2::new(20.0, 5.0));
        let cc = Curve::Line(
            scx_curve::Line::new(Point3::new(10.0, 5.0, 0.0), Vec3::new(10.0, 0.0, 0.0)).unwrap(),
        );
        let circle = Segment::circle(Point2::new(1.0, 8.0), 3.0, Sense::Forward);
        let ccirc = Curve::Circle(
            Circle::new(
                Frame::new(Point3::new(1.0, 8.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
                Length::from_mm(3.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        assert_eq!(
            carrier_meets((&lc, &cc), (&circle, &ccirc), zone),
            Some(Vec::new()),
            "line segment 9 mm from tangency foot must not abort carrier_meets"
        );
        // Same check on the far end (`proj > len`): segment on y = 5, x in [-20, -10].
        let ld = Segment::line(Point2::new(-20.0, 5.0), Point2::new(-10.0, 5.0));
        let cd = Curve::Line(
            scx_curve::Line::new(Point3::new(-20.0, 5.0, 0.0), Vec3::new(10.0, 0.0, 0.0)).unwrap(),
        );
        assert_eq!(
            carrier_meets((&ld, &cd), (&circle, &ccirc), zone),
            Some(Vec::new()),
            "line segment ending 11 mm before tangency foot must not abort carrier_meets"
        );

        // Overlapping collinear segments and a segment actually tangent to the circle must still
        // return `None`.
        let overlap = Segment::line(Point2::new(15.0, 10.0), Point2::new(25.0, 10.0));
        let coverlap = Curve::Line(
            scx_curve::Line::new(Point3::new(15.0, 10.0, 0.0), Vec3::new(10.0, 0.0, 0.0)).unwrap(),
        );
        assert_eq!(carrier_meets((&la, &ca), (&overlap, &coverlap), zone), None);
        let touching = Segment::line(Point2::new(0.0, 5.0), Point2::new(5.0, 5.0));
        let ctouching = Curve::Line(
            scx_curve::Line::new(Point3::new(0.0, 5.0, 0.0), Vec3::new(5.0, 0.0, 0.0)).unwrap(),
        );
        assert_eq!(
            carrier_meets((&touching, &ctouching), (&circle, &ccirc), zone),
            None
        );
    }

    /// Two segments on one line, the second starting `zone` past the first's end or just less by
    /// rounding: read as numbers the gap comes out over `zone`, and the pair is not apart for that.
    /// A little further off it is.
    #[test]
    fn a_gap_over_the_zone_by_rounding_alone_does_not_part_collinear_segments() {
        let line = |a: Point2, b: Point2| {
            let [p, q] = [a, b].map(|p| Point3::new(p.x, p.y, 0.0));
            let curve = Curve::Line(scx_curve::Line::new(p, q - p).unwrap());
            (Segment::line(a, b), curve)
        };
        let (a, b) = (Point2::new(39.9, -9.0), Point2::new(44.9, 3.0));
        let c = Point2::new(44.900_000_384_615_38, 3.000_000_923_076_923);
        let d = Point2::new(49.900_000_384_615_38, 15.000_000_923_076_923);
        let (first, second) = (line(a, b), line(c, d));
        let meets = |zone: f64| {
            let forth = carrier_meets((&first.0, &first.1), (&second.0, &second.1), zone);
            let back = carrier_meets((&second.0, &second.1), (&first.0, &first.1), zone);
            assert_eq!(forth, back);
            forth
        };
        assert_eq!(meets(1e-6), None);
        assert_eq!(meets(0.999e-6), Some(Vec::new()));
    }

    /// [`carrier_meets`] for the segment between `a` and `b` and the unit circle about the origin,
    /// asked in both orders of the two and with the segment run both ways: the one answer.
    fn beside_the_unit_circle(a: [f64; 2], b: [f64; 2], zone: f64) -> Option<Vec<Point2>> {
        let circle = Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward);
        let round = ring([0.0, 0.0], 1.0, 0.0);
        let answers = [[a, b], [b, a]].map(|ends| {
            let [p, q] = ends.map(|[x, y]| Point3::new(x, y, 0.0));
            let line = Curve::Line(scx_curve::Line::new(p, q - p).unwrap());
            let [p, q] = ends.map(|[x, y]| Point2::new(x, y));
            let segment = Segment::line(p, q);
            let forth = carrier_meets((&segment, &line), (&circle, &round), zone);
            let back = carrier_meets((&circle, &round), (&segment, &line), zone);
            assert_eq!(forth, back, "{a:?} {b:?}: the order of the two");
            forth
        });
        let [one, other] = answers;
        assert_eq!(one, other, "{a:?} {b:?}: the way the segment runs");
        one
    }

    /// A segment on a tangent of the circle whose nearer end stands off it by the zone, or by more
    /// only through rounding, is not clear of it, whichever way it runs: the other end is far out,
    /// and the nearer one, worked out from there, would come out past the zone. One that ends
    /// clearly outside is clear, on either side of the tangent's foot.
    #[test]
    fn a_segment_that_ends_in_the_zone_of_a_circle_is_not_clear_of_it() {
        for (zone, near, far) in [
            (1e-5, 0.004_472_147_135_315_491_6, 2000.0),
            (1e-6, 0.001_414_213_915_916_441_5, 1000.0),
        ] {
            for side in [1.0, -1.0] {
                let ask = |x: f64| beside_the_unit_circle([side * x, 1.0], [side * far, 1.0], zone);
                assert_eq!(ask(near), None, "{zone} {side}");
                assert_eq!(ask(0.5 * near), None, "{zone} {side}");
                assert_eq!(ask(1.01 * near), Some(Vec::new()), "{zone} {side}");
                assert_eq!(ask(9.0), Some(Vec::new()), "{zone} {side}");
            }
        }
    }

    /// Ends at every rounding step about the edge of the zone, on tangents turned all round the
    /// circle: the answer is the same whichever way the segment runs, and no segment whose nearer
    /// end is in the zone is clear.
    #[test]
    fn the_edge_of_a_circles_zone_reads_the_same_both_ways() {
        let (zone, far) = (1e-5, 2000.0);
        let near = 0.004_472_147_135_315_491_6_f64;
        let (mut clear, mut asked) = (0, 0);
        for turn in 0..64 {
            let (s, c) = {
                let a = 0.1 * f64::from(turn);
                (fmath::sin(a), fmath::cos(a))
            };
            let on = |x: f64| [x * c - s, x * s + c];
            for step in -30..=30 {
                let end = on(near + 1e-10 * f64::from(step));
                let off = Point2::new(end[0], end[1]).distance(Point2::new(0.0, 0.0)) - 1.0;
                let got = beside_the_unit_circle(end, on(far), zone);
                assert!(got.is_none() || off > zone, "{turn} {step}: {off}");
                clear += usize::from(got.is_some());
                asked += 1;
            }
            assert!(beside_the_unit_circle(on(1.01 * near), on(far), zone).is_some());
        }
        // The steps reach over the band of rounding, so both answers come up.
        assert!(0 < clear && clear < asked, "{clear} of {asked}");
    }

    /// A hanging edge on `curve` over `over`, whose end at the greater parameter goes, or the one
    /// at the lesser (`starts`), joined to the inner corners of `path`: the vertices of the chain,
    /// the part cut off and the part that stays.
    fn joined(
        (curve, over): (&Curve, Extent1d),
        starts: bool,
        path: &[Piece],
        sides: [f64; 2],
    ) -> Option<(usize, [f64; 2], [f64; 2])> {
        let doc = Document::default();
        let mut d = Draft::new();
        let mut vertex = |p| d.add_vertex(VertexRecord::new(p)).unwrap();
        let tip = |(c, iv, forward): &Piece, last: bool| {
            c.point(if *forward == last { iv.max() } else { iv.min() })
        };
        let ends = [
            vertex(tip(&path[0], false)),
            vertex(tip(&path[path.len() - 1], true)),
        ];
        let [low, high] = [over.min(), over.max()].map(|t| curve.point(t));
        let start = vertex(low);
        // One vertex for both ends of a closed edge.
        let closed = low.distance(high) < 1e-9;
        let span = [start, if closed { start } else { vertex(high) }];
        let shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: over,
        };
        let e = d.add_edge(EdgeGeom::new(shape, span)).unwrap();
        let [goes, far] = if starts { span } else { [span[1], span[0]] };
        let (body, _) = Draft::new().finish(&doc).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = Work::new(&body, doc.resolution(), &mut budget, &stop);
        let got =
            join_hanging_edges(&mut d, path, &[(e, goes)], ends, sides, &mut work).unwrap()?;
        let read = |v: VertexId| {
            let x = d.vertex(v).unwrap();
            let [e] = x.edges().collect::<Vec<_>>()[..] else {
                panic!("one edge ends there");
            };
            let EdgeShape::Curve { interval, .. } = e.geometry().shape else {
                panic!("a point");
            };
            (e.id(), [interval.min(), interval.max()])
        };
        let ((cut, off), (stays, on)) = (read(goes), read(far));
        assert_eq!(got.cut_off, BTreeSet::from([cut]));
        assert_ne!(cut, stays);
        // The cut is a vertex of the chain.
        let [from, to] = d.edge(stays).unwrap().geometry().ends;
        assert!(got.chain.contains(if from == far { &to } else { &from }));
        Some((got.chain.len(), off, on))
    }

    /// The straight piece from `a` to `b` on `z = 0`, its curve running there or, not `forward`,
    /// back.
    fn straight(a: [f64; 2], b: [f64; 2], forward: bool) -> Piece {
        let at = |[x, y]: [f64; 2]| Point3::new(x, y, 0.0);
        let [p, q] = if forward { [a, b] } else { [b, a] }.map(at);
        let line = Curve::Line(scx_curve::Line::new(p, q - p).unwrap());
        (line, Extent1d::new(0.0, 1.0).unwrap(), forward)
    }

    /// The straight pieces along `corners`.
    fn polyline(corners: &[[f64; 2]], forward: bool) -> Vec<Piece> {
        corners
            .windows(2)
            .map(|w| straight(w[0], w[1], forward))
            .collect()
    }

    /// The circle of radius `r` about `(x, y)` on `z = 0`, its seam at the angle `seam`.
    fn ring([x, y]: [f64; 2], r: f64, seam: f64) -> Curve {
        let to = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
        let frame = Frame::new(Point3::new(x, y, 0.0), Vec3::Z, to).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// The path from (0, 0) over (1, 0) and (1, -2) to (3, 0), its middle piece an arc that bulges
    /// by `off` from the straight one.
    fn arced(off: f64) -> Vec<Piece> {
        let r = (1.0 + off * off) / (2.0 * off);
        let half = fmath::atan(1.0 / (r - off));
        let circle = ring([1.0 - off + r, -1.0], r, std::f64::consts::PI);
        vec![
            straight([0.0, 0.0], [1.0, 0.0], true),
            (circle, Extent1d::new(-half, half).unwrap(), true),
            straight([1.0, -2.0], [3.0, 0.0], true),
        ]
    }

    /// `path` run the other way.
    fn back(path: &[Piece]) -> Vec<Piece> {
        let turned = path.iter().rev();
        turned.map(|(c, iv, f)| (c.clone(), *iv, !f)).collect()
    }

    /// [`joined`] for the edge along `x = 1` from `y = -5` up to `y = 1`, whose upper end goes: the
    /// vertices of the chain, the length cut off and the `y` up to which the edge stays.
    fn joined_upright(path: &[Piece], starts: bool, sides: [f64; 2]) -> Option<(usize, f64, f64)> {
        // Down for an edge that starts at the end that goes, up for one that ends there.
        let up = if starts { -1.0 } else { 1.0 };
        let line = scx_curve::Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::Y * up).unwrap();
        let over = Extent1d::new((-5.0 * up).min(up), (-5.0 * up).max(up)).unwrap();
        let (chain, [a, b], [c, d]) = joined((&Curve::Line(line), over), starts, path, sides)?;
        let [far, to] = if starts { [d, c] } else { [c, d] }.map(|t| t * up);
        assert_eq!(far, -5.0);
        Some((chain, b - a, to))
    }

    /// A hanging edge that one junction lies on is cut there, whichever way the edge runs, and the
    /// part up to the end that goes is cut off.
    #[test]
    fn a_hanging_edge_is_cut_at_its_one_junction() {
        for starts in [false, true] {
            for y in [0.0, -2.0] {
                let path = polyline(&[[0.0, 0.0], [1.0, y], [3.0, 0.0]], true);
                let (chain, cut, to) = joined_upright(&path, starts, [1.0; 2]).unwrap();
                assert_eq!(chain, 3);
                assert!((cut - (1.0 - y)).abs() < 1e-12, "{starts} {y}: {cut}");
                assert!((to - y).abs() < 1e-12, "{starts} {y}: {to}");
            }
        }
    }

    /// A path that runs along a hanging edge joins it at the junction farthest from the end that
    /// goes, whichever way the edge, the path and the path's curves run: all of the edge that the
    /// path lies on is cut off. So with the walls on one side or on both.
    #[test]
    fn a_path_along_a_hanging_edge_joins_it_at_the_farthest_junction() {
        for ys in [&[0.0, -2.0][..], &[0.5, -1.0, -2.0], &[1.0, -2.0]] {
            for down in [true, false] {
                let mut corners: Vec<[f64; 2]> = ys.iter().map(|&y| [1.0, y]).collect();
                if !down {
                    corners.reverse();
                }
                corners.insert(0, [0.0, 0.0]);
                corners.push([3.0, 0.0]);
                for (starts, forward) in
                    [(false, true), (true, true), (false, false), (true, false)]
                {
                    for sides in [[1.0, 1.0], [1.0, -1.0]] {
                        let of = format!("{ys:?} {down} {starts} {forward} {sides:?}");
                        let path = polyline(&corners, forward);
                        let (chain, cut, to) = joined_upright(&path, starts, sides).expect(&of);
                        assert_eq!(chain, corners.len(), "{of}");
                        assert!((cut - 3.0).abs() < 1e-12, "{of}: {cut}");
                        assert!((to + 2.0).abs() < 1e-12, "{of}: {to}");
                    }
                }
            }
        }
    }

    /// A path that leaves a hanging edge between two junctions on it is refused, whichever way the
    /// edge and the path run: by a corner off the edge, by an arc from one junction to the next, by
    /// turning back along the edge, or by a junction past the edge's end.
    #[test]
    fn a_path_beside_a_hanging_edge_between_two_junctions_is_refused() {
        let tol = Document::default().resolution().xsect().mm();
        let line = |ys: &[f64]| {
            let inner = ys.iter().map(|&y| [1.0, y]);
            let corners: Vec<[f64; 2]> = std::iter::once([0.0, 0.0])
                .chain(inner)
                .chain([[3.0, 0.0]])
                .collect();
            polyline(&corners, true)
        };
        let corner = [[0.0, 0.0], [1.0, 0.0], [2.0, -1.0], [1.0, -2.0], [3.0, 0.0]];
        for starts in [false, true] {
            for (name, path, sides) in [
                ("a corner", polyline(&corner, true), [1.0, 1.0]),
                ("an arc", arced(0.5), [1.0, 1.0]),
                ("a flat arc", arced(10.0 * tol), [1.0, 1.0]),
                ("turned back", line(&[0.0, -3.0, -2.0]), [1.0, 1.0]),
                ("past the end", line(&[2.0, -2.0]), [1.0, -1.0]),
            ] {
                for path in [back(&path), path] {
                    let got = joined_upright(&path, starts, sides);
                    assert_eq!(got, None, "{name} {starts}");
                }
            }
        }
    }

    /// A draft with the ends of `path` and an upright edge for each of `edges`, from the end that
    /// stays to the one that goes, or run the other way (`starts`): the ends, and the edges each
    /// with its vertex that goes.
    fn hung(
        path: &[Piece],
        edges: &[([f64; 2], [f64; 2])],
        starts: bool,
    ) -> (Draft, [VertexId; 2], Vec<(EdgeId, VertexId)>) {
        let mut d = Draft::new();
        let tip = |(c, iv, forward): &Piece, last: bool| {
            c.point(if *forward == last { iv.max() } else { iv.min() })
        };
        let ends = [tip(&path[0], false), tip(&path[path.len() - 1], true)]
            .map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
        let mut hanging = Vec::new();
        for &(stays, goes) in edges {
            let run = if starts { [goes, stays] } else { [stays, goes] };
            let at = run.map(|[x, y]| Point3::new(x, y, 0.0));
            let span = at.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
            let shape = EdgeShape::Curve {
                curve: Curve::Line(scx_curve::Line::new(at[0], at[1] - at[0]).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let e = d.add_edge(EdgeGeom::new(shape, span)).unwrap();
            hanging.push((e, span[usize::from(!starts)]));
        }
        (d, ends, hanging)
    }

    /// [`join_hanging_edges`] on a draft of [`hung`].
    fn join_hung(
        d: &mut Draft,
        path: &[Piece],
        hanging: &[(EdgeId, VertexId)],
        ends: [VertexId; 2],
        sides: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<JoinedChain>, LocalError> {
        let doc = Document::default();
        let (body, _) = Draft::new().finish(&doc).unwrap();
        let mut work = Work::new(&body, doc.resolution(), budget, stop);
        join_hanging_edges(d, path, hanging, ends, sides, &mut work)
    }

    /// Joining is paid before it is done: a unit for each piece of the path, for each edge read
    /// against each junction, and for each junction and each edge joined. A budget one short runs
    /// out and a stop set at any payment stops it, and until the last edge is read none is cut.
    #[test]
    fn joining_hanging_edges_is_paid_for_and_stops_at_every_payment() {
        for n in [4_u32, 16] {
            let xs: Vec<f64> = (1..=n).map(f64::from).collect();
            let corners: Vec<[f64; 2]> = (0..=n + 1).map(|x| [f64::from(x), 0.0]).collect();
            let path = polyline(&corners, true);
            // Against the path's order.
            let edges: Vec<_> = xs.iter().rev().map(|&x| ([x, -5.0], [x, 1.0])).collect();
            let n = u64::from(n);
            let read = (n + 1) + n * n;
            let total = read + 2 * n;
            let run = |budget: &mut Budget, after: usize| {
                let (mut d, ends, hanging) = hung(&path, &edges, false);
                let stop = Stop::new();
                let (got, told) = paid::with(&stop, after, || {
                    join_hung(&mut d, &path, &hanging, ends, [1.0; 2], budget, &stop)
                });
                let whole = hanging.iter().all(|&(e, _)| {
                    let EdgeShape::Curve { interval, .. } = d.edge(e).unwrap().geometry().shape
                    else {
                        panic!("a point");
                    };
                    interval.max() == 1.0
                });
                let at = got.map(|j| {
                    let chain = j.unwrap().chain;
                    let x = |v: &VertexId| d.vertex(*v).unwrap().record().point.x;
                    chain.iter().map(x).collect::<Vec<f64>>()
                });
                (at, told, whole)
            };
            let mut exact = Budget::new(total);
            let (at, [payments, units], whole) = run(&mut exact, usize::MAX);
            assert_eq!((units, exact.used(), whole), (total, total, false));
            for (got, want) in at.unwrap().iter().zip(&corners) {
                assert!((got - want[0]).abs() < 1e-12, "{got} {want:?}");
            }
            let (short, ..) = run(&mut Budget::new(total - 1), usize::MAX);
            let ran_out = |e: &LocalError| {
                matches!(
                    e,
                    LocalError::Defect(LocalDefect::Curve(CurveError::Exhausted(_)))
                )
            };
            assert!(ran_out(&short.unwrap_err()));
            // The path is one payment, each reading one.
            let planned = 1 + n * n;
            assert_eq!(payments, planned + 2 * n);
            for after in 0..payments {
                let after_n = usize::try_from(after).unwrap();
                let (got, _, whole) = run(&mut Budget::unlimited(), after_n);
                assert!(matches!(got, Err(LocalError::Stopped)), "{n} {after}");
                // The first cut comes after the first junction's payment and its edge's.
                assert_eq!(whole, after <= planned + 1, "{n} {after}");
            }
        }
    }

    /// A hanging edge that would be carried on to two junctions, one past the other, with the walls on
    /// opposite sides, is refused whichever way the edge and the path run: its end would move to the
    /// one and then to the other. Carried on to either alone it is joined there.
    #[test]
    fn a_hanging_edge_carried_on_to_two_junctions_is_refused() {
        let line = |ys: &[f64]| {
            let inner = ys.iter().map(|&y| [1.0, y]);
            let corners: Vec<[f64; 2]> = std::iter::once([0.0, 0.0])
                .chain(inner)
                .chain([[3.0, 0.0]])
                .collect();
            polyline(&corners, true)
        };
        for starts in [false, true] {
            let ask = |ys: &[f64], turned: bool| {
                let path = if turned { back(&line(ys)) } else { line(ys) };
                let (mut d, ends, hanging) = hung(&path, &[([1.0, -5.0], [1.0, 1.0])], starts);
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let sides = [1.0, -1.0];
                let got = join_hung(&mut d, &path, &hanging, ends, sides, &mut budget, &stop);
                got.unwrap().map(|j| {
                    let at = d.vertex(hanging[0].1).unwrap().record().point;
                    (j.chain.len(), j.cut_off.len(), at.y)
                })
            };
            for turned in [false, true] {
                assert_eq!(ask(&[2.0, 3.0], turned), None, "{starts} {turned}");
                assert_eq!(ask(&[3.0, 2.0], turned), None, "{starts} {turned}");
                assert_eq!(ask(&[2.0], turned), Some((3, 0, 2.0)), "{starts} {turned}");
                assert_eq!(ask(&[3.0], turned), Some((3, 0, 3.0)), "{starts} {turned}");
            }
        }
    }

    /// An arc from one junction to the next that keeps within the tolerance of a hanging edge runs
    /// along it.
    #[test]
    fn a_path_within_the_tolerance_of_a_hanging_edge_runs_along_it() {
        let tol = Document::default().resolution().xsect().mm();
        for starts in [false, true] {
            for path in [arced(0.1 * tol), back(&arced(0.1 * tol))] {
                let (chain, cut, _) = joined_upright(&path, starts, [1.0; 2]).unwrap();
                assert_eq!(chain, 4);
                assert!((cut - 3.0).abs() < tol, "{starts}: {cut}");
            }
        }
    }

    /// A path along a round hanging edge joins it at the farthest junction wherever the seam of the
    /// edge's circle lies, the path's own seam a junction between the two. The arc the other way
    /// round between the same two junctions is refused.
    #[test]
    fn a_path_along_a_round_hanging_edge_joins_it_through_the_seam() {
        // The edge from 1 to 5, the path along it between 2 and 4, parted at 3.
        for seam in [0.0, 1.5, 2.5, 3.0, 4.5] {
            let edge = ring([0.0, 0.0], 2.0, seam);
            let over = Extent1d::new(1.0 - seam, 5.0 - seam).unwrap();
            let own = ring([0.0, 0.0], 2.0, 3.0);
            let turn = 2.0 * std::f64::consts::PI;
            let piece = |a: f64, b: f64| (own.clone(), Extent1d::new(a, b).unwrap(), true);
            let at = |t: f64| [2.0 * fmath::cos(t), 2.0 * fmath::sin(t)];
            let first = straight([0.0, 0.0], at(2.0), true);
            let last = straight(at(4.0), [0.0, 0.0], true);
            let along = [
                first.clone(),
                piece(turn - 1.0, turn),
                piece(0.0, 1.0),
                last.clone(),
            ];
            let other = (own.clone(), Extent1d::new(1.0, turn - 1.0).unwrap(), false);
            for (starts, off, on) in [
                (true, [1.0, 4.0], [4.0, 5.0]),
                (false, [2.0, 5.0], [1.0, 2.0]),
            ] {
                let (chain, cut, stays) = joined((&edge, over), starts, &along, [1.0; 2]).unwrap();
                assert_eq!(chain, 5);
                for (got, want) in cut.iter().chain(&stays).zip(off.iter().chain(&on)) {
                    assert!((got + seam - want).abs() < 1e-12, "{seam} {starts}: {got}");
                }
                let round = [first.clone(), other.clone(), last.clone()];
                assert_eq!(joined((&edge, over), starts, &round, [1.0; 2]), None);
            }
        }
    }

    /// A closed hanging edge with two junctions on it is refused, though the path runs along it: both
    /// its ends go, and neither junction is the farthest from them.
    #[test]
    fn a_path_along_a_closed_hanging_edge_is_refused() {
        let turn = 2.0 * std::f64::consts::PI;
        let edge = ring([0.0, 0.0], 2.0, 0.0);
        let at = |t: f64| [2.0 * fmath::cos(t), 2.0 * fmath::sin(t)];
        let path = [
            straight([0.0, 0.0], at(2.0), true),
            (edge.clone(), Extent1d::new(2.0, 4.0).unwrap(), true),
            straight(at(4.0), [0.0, 0.0], true),
        ];
        let over = Extent1d::new(0.0, turn).unwrap();
        for path in [back(&path), path.to_vec()] {
            assert_eq!(joined((&edge, over), true, &path, [1.0; 2]), None);
        }
    }

    /// `hanging_edges` collects non-lens edges incident on `inner` vertices without duplicates.
    #[test]
    fn hanging_edges_collects_unique_non_lens_edges() {
        let mut d = Draft::new();
        let v0 = d
            .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
            .unwrap();
        let v1 = d
            .add_vertex(VertexRecord::new(Point3::new(1.0, 0.0, 0.0)))
            .unwrap();
        let v2 = d
            .add_vertex(VertexRecord::new(Point3::new(0.0, 2.0, 0.0)))
            .unwrap();
        let line = |a: Point3, b: Point3| EdgeShape::Curve {
            curve: Curve::Line(scx_curve::Line::new(a, b - a).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let e_lens = d
            .add_edge(EdgeGeom::new(
                line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
                [v0, v1],
            ))
            .unwrap();
        let e_hang = d
            .add_edge(EdgeGeom::new(
                line(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 2.0, 0.0)),
                [v0, v2],
            ))
            .unwrap();
        let e_chord = d
            .add_edge(EdgeGeom::new(
                line(Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 2.0, 0.0)),
                [v1, v2],
            ))
            .unwrap();
        // Both v0 and v2 are in `inner`: `e_hang` touches both, so it must appear only once;
        // `e_lens` is in `lens` so it is excluded; `e_chord` touches v2 so it is included once.
        let inner = BTreeSet::from([v0, v2]);
        let lens = BTreeSet::from([e_lens]);
        let got = hanging_edges(&d, &inner, &lens).unwrap();
        assert_eq!(got.len(), 2);
        let ids: BTreeSet<EdgeId> = got.iter().map(|&(e, _)| e).collect();
        assert_eq!(ids, BTreeSet::from([e_hang, e_chord]));
    }

    /// `split_hanging_on_path` splits a path piece at a strict interior crossing for both
    /// forward and reversed pieces, and leaves endpoint-only crossings unsplit.
    #[test]
    fn split_hanging_on_path_splits_interior_crossings_in_both_directions() {
        let doc = Document::default();
        let res = doc.resolution();
        let (body, _) = Draft::new().finish(&doc).unwrap();
        let mut d = Draft::new();
        let va = d
            .add_vertex(VertexRecord::new(Point3::new(1.0, -2.0, 0.0)))
            .unwrap();
        let vb = d
            .add_vertex(VertexRecord::new(Point3::new(1.0, 2.0, 0.0)))
            .unwrap();
        let vc = d
            .add_vertex(VertexRecord::new(Point3::new(0.0, -2.0, 0.0)))
            .unwrap();
        let vd = d
            .add_vertex(VertexRecord::new(Point3::new(0.0, 2.0, 0.0)))
            .unwrap();
        let mk_edge = |d: &mut Draft, a: Point3, b: Point3, ends: [VertexId; 2]| {
            d.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Line(scx_curve::Line::new(a, b - a).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                },
                ends,
            ))
            .unwrap()
        };
        let e_mid = mk_edge(
            &mut d,
            Point3::new(1.0, -2.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            [va, vb],
        );
        let e_end = mk_edge(
            &mut d,
            Point3::new(0.0, -2.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
            [vc, vd],
        );
        let base_curve = Curve::Line(
            scx_curve::Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(4.0, 0.0, 0.0)).unwrap(),
        );
        for forward in [true, false] {
            let mut path = vec![(
                base_curve.clone(),
                Extent1d::new(0.0, 1.0).unwrap(),
                forward,
            )];
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let mut work = Work::new(&body, res, &mut budget, &stop);
            // Endpoint-only crossing does not split.
            assert!(split_hanging_on_path(&d, &mut path, &[(e_end, vd)], &mut work).unwrap());
            assert_eq!(path.len(), 1);
            // Strict interior crossing at x = 1.0 (t = 0.25) splits into two ordered pieces.
            assert!(split_hanging_on_path(&d, &mut path, &[(e_mid, vb)], &mut work).unwrap());
            assert_eq!(path.len(), 2);
            if forward {
                assert!((path[0].1.max() - 0.25).abs() < 1e-12);
                assert!((path[1].1.min() - 0.25).abs() < 1e-12);
            } else {
                assert!((path[0].1.min() - 0.25).abs() < 1e-12);
                assert!((path[1].1.max() - 0.25).abs() < 1e-12);
            }
        }
    }

    /// `join_hanging_edges` handles whole-edge removal when `far` is at the junction,
    /// carrying a walled hanging edge along its continuation, and rejects unmatched hanging edges.
    #[test]
    fn join_hanging_edges_covers_whole_cut_carried_and_unmatched() {
        let doc = Document::default();
        let res = doc.resolution();
        let (body, _) = Draft::new().finish(&doc).unwrap();
        let seg = |a: Point3, b: Point3| -> Piece {
            (
                Curve::Line(scx_curve::Line::new(a, b - a).unwrap()),
                Extent1d::new(0.0, 1.0).unwrap(),
                true,
            )
        };
        let path = vec![
            seg(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
            seg(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
        ];

        // 1. Far vertex coincides with junction (1, 0, 0): whole edge is cut off, junction is v_far.
        {
            let mut d = Draft::new();
            let v0 = d
                .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
                .unwrap();
            let v1 = d
                .add_vertex(VertexRecord::new(Point3::new(2.0, 0.0, 0.0)))
                .unwrap();
            let v_far = d
                .add_vertex(VertexRecord::new(Point3::new(1.0, 0.0, 0.0)))
                .unwrap();
            let v_in = d
                .add_vertex(VertexRecord::new(Point3::new(1.0, 2.0, 0.0)))
                .unwrap();
            let e = d
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Line(
                            scx_curve::Line::new(
                                Point3::new(1.0, 0.0, 0.0),
                                Vec3::new(0.0, 2.0, 0.0),
                            )
                            .unwrap(),
                        ),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    },
                    [v_far, v_in],
                ))
                .unwrap();
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let mut work = Work::new(&body, res, &mut budget, &stop);
            let got =
                join_hanging_edges(&mut d, &path, &[(e, v_in)], [v0, v1], [1.0, 1.0], &mut work)
                    .unwrap()
                    .unwrap();
            assert_eq!(got.chain, vec![v0, v_far, v1]);
            assert_eq!(got.cut_off, BTreeSet::from([e]));
        }

        // 2. Walled (`sides[0] != sides[1]`): hanging edge stopping short of junction is carried
        // along its continuation to (1, 0, 0) and `v_in` moves there.
        {
            let mut d = Draft::new();
            let v0 = d
                .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
                .unwrap();
            let v1 = d
                .add_vertex(VertexRecord::new(Point3::new(2.0, 0.0, 0.0)))
                .unwrap();
            let v_far = d
                .add_vertex(VertexRecord::new(Point3::new(1.0, 3.0, 0.0)))
                .unwrap();
            let v_in = d
                .add_vertex(VertexRecord::new(Point3::new(1.0, 1.0, 0.0)))
                .unwrap();
            let e = d
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Line(
                            scx_curve::Line::new(
                                Point3::new(1.0, 3.0, 0.0),
                                Vec3::new(0.0, -2.0, 0.0),
                            )
                            .unwrap(),
                        ),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    },
                    [v_far, v_in],
                ))
                .unwrap();
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let mut work = Work::new(&body, res, &mut budget, &stop);
            let got = join_hanging_edges(
                &mut d,
                &path,
                &[(e, v_in)],
                [v0, v1],
                [1.0, -1.0],
                &mut work,
            )
            .unwrap()
            .unwrap();
            assert_eq!(got.chain, vec![v0, v_in, v1]);
            assert!(got.cut_off.is_empty());
            assert!(
                d.vertex(v_in)
                    .unwrap()
                    .record()
                    .point
                    .distance(Point3::new(1.0, 0.0, 0.0))
                    < 1e-12
            );
        }

        // 3. Unmatched hanging edge off the junction returns `Ok(None)`.
        {
            let mut d = Draft::new();
            let v0 = d
                .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
                .unwrap();
            let v1 = d
                .add_vertex(VertexRecord::new(Point3::new(2.0, 0.0, 0.0)))
                .unwrap();
            let v_far = d
                .add_vertex(VertexRecord::new(Point3::new(5.0, 3.0, 0.0)))
                .unwrap();
            let v_in = d
                .add_vertex(VertexRecord::new(Point3::new(5.0, 1.0, 0.0)))
                .unwrap();
            let e = d
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Line(
                            scx_curve::Line::new(
                                Point3::new(5.0, 3.0, 0.0),
                                Vec3::new(0.0, -2.0, 0.0),
                            )
                            .unwrap(),
                        ),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    },
                    [v_far, v_in],
                ))
                .unwrap();
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let mut work = Work::new(&body, res, &mut budget, &stop);
            let got =
                join_hanging_edges(&mut d, &path, &[(e, v_in)], [v0, v1], [1.0, 1.0], &mut work)
                    .unwrap();
            assert!(got.is_none());
        }

        // 4. Two hanging edges meeting at the same junction (1, 0, 0): one carried with
        // `ends[0] == v_a` and one split across the junction, merged onto one junction vertex.
        {
            let mut d = Draft::new();
            let v0 = d
                .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
                .unwrap();
            let v1 = d
                .add_vertex(VertexRecord::new(Point3::new(2.0, 0.0, 0.0)))
                .unwrap();
            let v_a = d
                .add_vertex(VertexRecord::new(Point3::new(1.0, 1.0, 0.0)))
                .unwrap();
            let v_far_a = d
                .add_vertex(VertexRecord::new(Point3::new(1.0, 3.0, 0.0)))
                .unwrap();
            let ea = d
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Line(
                            scx_curve::Line::new(
                                Point3::new(1.0, 1.0, 0.0),
                                Vec3::new(0.0, 2.0, 0.0),
                            )
                            .unwrap(),
                        ),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    },
                    [v_a, v_far_a],
                ))
                .unwrap();
            let v_far_b = d
                .add_vertex(VertexRecord::new(Point3::new(1.0, 0.0, -3.0)))
                .unwrap();
            let v_b = d
                .add_vertex(VertexRecord::new(Point3::new(1.0, 0.0, 2.0)))
                .unwrap();
            let eb = d
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Line(
                            scx_curve::Line::new(
                                Point3::new(1.0, 0.0, -3.0),
                                Vec3::new(0.0, 0.0, 5.0),
                            )
                            .unwrap(),
                        ),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    },
                    [v_far_b, v_b],
                ))
                .unwrap();
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let mut work = Work::new(&body, res, &mut budget, &stop);
            let got = join_hanging_edges(
                &mut d,
                &path,
                &[(ea, v_a), (eb, v_b)],
                [v0, v1],
                [1.0, -1.0],
                &mut work,
            )
            .unwrap()
            .unwrap();
            assert_eq!(got.chain, vec![v0, v_a, v1]);
            assert_eq!(got.cut_off.len(), 1);
        }
    }

    /// `group_face_loops` and `write_face_loops` partition multiple outer loops with their holes
    /// and derive new faces for split-off outer loops; `combine_done` sums work across steps.
    #[test]
    fn group_and_write_face_loops_split_outers_with_holes() {
        let doc = Document::default();
        let res = doc.resolution();
        let ccw = |x: f64, y: f64, side: f64| {
            vec![[x, y], [x + side, y], [x + side, y + side], [x, y + side]]
        };
        // Two disjoint CCW squares, each containing its own CW hole (`square` is CW).
        let rings = vec![
            ccw(0.0, 0.0, 10.0),
            square(2.0, 2.0, 4.0),
            ccw(20.0, 0.0, 10.0),
            square(22.0, 2.0, 4.0),
        ];
        let (mut d, face) = sheet(&rings);
        let record = d.face(face).unwrap().record().clone();
        let kept: Vec<Vec<Stretch>> = record
            .loops
            .iter()
            .enumerate()
            .map(|(from, lp)| {
                lp.uses
                    .iter()
                    .map(|u| {
                        let g = d.edge(u.edge).unwrap().geometry();
                        Stretch {
                            from,
                            edge: u.edge,
                            sense: u.sense,
                            start: g.start(u.sense),
                            end: g.end(u.sense),
                        }
                    })
                    .collect()
            })
            .collect();
        let grouped = group_face_loops(&d, &Frame::WORLD, kept.clone(), res).unwrap();
        assert_eq!(grouped.outers.len(), 2);
        assert_eq!(grouped.holes_of[0].len(), 1);
        assert_eq!(grouped.holes_of[1].len(), 1);

        // Passing only CW holes (no CCW outer) returns `None`.
        assert!(group_face_loops(&d, &Frame::WORLD, vec![kept[1].clone()], res).is_none());

        // `write_face_loops` keeps the first outer on `face` and adds a derived face for the second.
        let mut written = BTreeSet::from([face]);
        assert!(
            write_face_loops(
                &mut d,
                face,
                &record,
                &grouped.outers,
                &grouped.holes_of,
                &mut written
            )
            .unwrap()
        );
        assert_eq!(written.len(), 2);
        assert_eq!(d.face(face).unwrap().record().loops.len(), 2);

        // `combine_done` sums work across chained steps.
        let (b1, c1) = Draft::new().finish(&doc).unwrap();
        let (b2, c2) = Draft::new().finish(&doc).unwrap();
        let first = combine_done(None, Done::new(b1, c1, Report::empty(7)));
        assert_eq!(first.report.work, 7);
        let both = combine_done(Some(first), Done::new(b2, c2, Report::empty(5)));
        assert_eq!(both.report.work, 12);
    }
}
