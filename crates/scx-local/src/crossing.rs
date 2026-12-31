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
    FirstUses, LoopRecord, Origin, UseGeom, VertexId,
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

mod chain;
mod itself;
mod past_opening;
mod plane_itself;
mod through;
mod touching;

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
        made = Some(match made {
            None => next,
            Some(was) => {
                let changes = was.changes.then(next.changes, &next.body, |o| o);
                let work = was.report.work.saturating_add(next.report.work);
                Done::new(next.body, changes, Report::empty(work))
            }
        });
    }
    Ok((made, seen))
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

/// How the walls of a lens leave the face.
enum Lens {
    /// On opposite sides: the lens is kept, turned over.
    Turned,
    /// On one side, or walled: the walls are cut along their meet. The two stretches, each
    /// with its walls (in its own run's order, one or more, #26597) and the side it leaves
    /// the face on, in the face's loop order (the first runs from `ends[0]` to `ends[1]`).
    Cut {
        walls: [Vec<FaceId>; 2],
        stretches: [Vec<EdgeId>; 2],
        ends: [VertexId; 2],
        sides: [f64; 2],
    },
}

/// One face's crossing loops rebuilt, or `None` for a kind not built (module docs).
#[allow(clippy::too_many_lines)]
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
        alone.push((r, turn, disc_band(l, zone)));
    }
    let uses: Vec<Vec<EdgeId>> = face
        .loops()
        .map(|l| l.uses().map(|u| u.edge().id()).collect())
        .collect();
    let stop = cx.stop;

    // 1. Crossings. Where the walls are known to cut each other, edges that overlap by less than
    // the resolution cross too: a touch is one only by the error of that pair's own separation.
    let error = place_error(&fr);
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
            let mid = plane_point(&fr, curve.point(interval.mid()));
            let at = [g.start(u.sense), g.end(u.sense)]
                .map(|v| starts.get(&v).map_or(&[][..], Vec::as_slice));
            let mut wind = alone
                .get(from)
                .map_or(0, |(_, turn, _)| i32::from(*turn > 0));
            for (j, (r, turn, disc)) in alone.iter().enumerate() {
                if j == from {
                    continue;
                }
                pay(budget, stop, units(r.outer().segments().len()))?;
                // At a crossing with loop `j`, the side the use leaves it on (or comes into it
                // from) decides, as the pin's `side_left_at_crossing` reads it: a stretch a
                // hair from the other loop has no middle its region places (#18301's rim).
                let inside = match crossing_side(&draft, &fr, at, u, j) {
                    Some(left) => left == (*turn > 0),
                    // perf: a distant circular hole contributes no winding.
                    // The sides at a crossing still take precedence.
                    None if disc.is_some_and(|(c, reach)| beyond(mid, c, reach)) => false,
                    None => match r.classify(mid) {
                        Ok(Place::Inside) => true,
                        Ok(Place::Outside) => false,
                        _ => return Ok(None),
                    },
                };
                if inside {
                    wind += turn;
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
    let (Some(kept), Some(lenses)) = (chained(&bounding), chained(&lens)) else {
        return Ok(None);
    };
    // The face's loops: its counter-clockwise loops, each with the holes inside it. A face
    // that comes apart is one face per counter-clockwise loop (the pin's one face per outer
    // loop); a hole goes with the one loop round it (the pin refuses holes then,
    // `ComesApartAroundHole`, for want of `MakeFaceFromLoopOnFace`).
    let mut outers: Vec<(Vec<Stretch>, Vec<Segment>)> = Vec::new();
    let mut holes: Vec<(Vec<Stretch>, Vec<Segment>)> = Vec::new();
    for lp in kept {
        let Some(s) = segments(&draft, &fr, &lp) else {
            return Ok(None);
        };
        let Ok(r) = Region::new(s.clone(), Vec::new(), res) else {
            return Ok(None);
        };
        if r.outer_reversed() {
            holes.push((lp, s));
        } else {
            outers.push((lp, s));
        }
    }
    if outers.is_empty() {
        return Ok(None);
    }
    // Each outer loop's holes, as stretches and as plane segments.
    let mut holes_of: Vec<Vec<Vec<Stretch>>> = vec![Vec::new(); outers.len()];
    let mut segs_of: Vec<Vec<Vec<Segment>>> = vec![Vec::new(); outers.len()];
    for (lp, s) in holes {
        let slot = if outers.len() == 1 {
            0
        } else {
            let Some(mid) = lp.first().and_then(|st| stretch_mid(&draft, &fr, st)) else {
                return Ok(None);
            };
            let mut round = Vec::new();
            for (k, (_, os)) in outers.iter().enumerate() {
                let Ok(r) = Region::new(os.clone(), Vec::new(), res) else {
                    return Ok(None);
                };
                match r.classify(mid) {
                    Ok(Place::Inside) => round.push(k),
                    Ok(Place::Outside) => {}
                    _ => return Ok(None),
                }
            }
            let [k] = round[..] else {
                return Ok(None);
            };
            k
        };
        let (Some(hs), Some(ss)) = (holes_of.get_mut(slot), segs_of.get_mut(slot)) else {
            return Ok(None);
        };
        hs.push(lp);
        ss.push(s);
    }
    for (ss, (_, os)) in segs_of.into_iter().zip(&outers) {
        if face_region(&fr, os.clone(), ss, res).is_err() {
            return Ok(None);
        }
    }

    // 3. Lenses, by how their walls leave the face.
    let mut kinds: Vec<(Vec<Stretch>, Lens)> = Vec::with_capacity(lenses.len());
    for lp in lenses {
        let Some(kind) = lens_kind(&draft, f, &lp, outward, moved, budget, stop)? else {
            return Ok(None);
        };
        kinds.push((lp, kind));
    }

    // 4. Join.
    let to_use = |s: &Stretch| EdgeUse::new(s.edge, s.sense, unwritten());
    let mut written: BTreeSet<FaceId> = BTreeSet::from([f]);
    for (k, ((outer, _), holes)) in outers.iter().zip(&holes_of).enumerate() {
        let loops: Vec<LoopRecord> = core::iter::once(outer)
            .chain(holes)
            .map(|lp| LoopRecord::new(lp.iter().map(to_use).collect()))
            .collect();
        if k == 0 {
            draft
                .edit_face(f, |rec| rec.loops = loops)
                .ok_or_else(|| absent(f.into()))?;
        } else {
            let rec = FaceRecord::new(record.surface.clone(), record.sides, loops);
            let new = draft.add_face(rec)?;
            if draft.derive(new, Origin::Face(f)).is_err() {
                return Ok(None);
            }
            written.insert(new);
        }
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
                let rec = FaceRecord::new(
                    Surface::Plane(Plane::new(turned)),
                    record.sides,
                    vec![LoopRecord::new(lp.iter().map(to_use).collect())],
                );
                let new = draft.add_face(rec)?;
                if draft.derive(new, Origin::Face(f)).is_err() {
                    return Ok(None);
                }
                written.insert(new);
            }
            Lens::Cut {
                walls,
                stretches,
                ends,
                sides,
            } => {
                let mut work = Work {
                    body,
                    new: BTreeMap::new(),
                    res,
                    tol: res.xsect().mm(),
                    budget,
                    stop,
                    calls: 0,
                    off_trims: BTreeMap::new(),
                    balls: BTreeMap::new(),
                    largest: None,
                    carry: None,
                    given: BTreeMap::new(),
                    images: BTreeMap::new(),
                    touching: BTreeMap::new(),
                    moves: crate::replace::Moves::default(),
                    wide: BTreeMap::new(),
                    no_wide: false,
                    owed: Vec::new(),
                    traced: Vec::new(),
                    feet: crate::feet::Feet::default(),
                    first: FirstUses::default(),
                    sampled: None,
                    fits: BTreeMap::new(),
                    definitions: Vec::new(),
                    reaches: BTreeMap::new(),
                    walls: BTreeMap::new(),
                    proposed: None,
                    grown: None,
                    riding: BTreeMap::new(),
                    rounds: BTreeMap::new(),
                    noded: Vec::new(),
                    unplaced: None,
                    doubted: BTreeSet::new(),
                    barred: crate::replace::same_sense::Barred::default(),
                    turns: BTreeMap::new(),
                    node_runs: Vec::new(),
                    cone_pairs: crate::replace::cone_pair::ConePairs::default(),
                    held: crate::delete::Held::WORLD,
                    open: BTreeSet::new(),
                    inverts: false,
                    passing: false,
                    stage: crate::replace::Stage::Final,
                    cut: BTreeSet::new(),
                    distances: crate::delete::Distances::Automatic,
                };
                let Some(&named) = stretches.first().and_then(|s| s.first()) else {
                    return Ok(None);
                };
                let lens: BTreeSet<EdgeId> = lp.iter().map(|s| s.edge).collect();
                let inner: BTreeSet<VertexId> = lp
                    .iter()
                    .flat_map(|s| [s.start, s.end])
                    .filter(|v| !ends.contains(v))
                    .collect();
                // A stretch along several walls (one side only, `lens_kind`): the walls met
                // pair by pair, the second stretch's walls turned to run from `ends[0]` as
                // the first's do.
                let met = match (walls[0].as_slice(), walls[1].as_slice()) {
                    (&[x], &[y]) => meet(&mut work, &draft, [x, y], named, ends, sides, outward)?,
                    (one, two) => {
                        let two: Vec<FaceId> = two.iter().rev().copied().collect();
                        let along = Along {
                            runs: [one, &two],
                            inner: &inner,
                            lens: &lens,
                        };
                        meet_along(&mut work, &draft, &along, named, ends, sides[0], outward)?
                    }
                };
                let path = match met {
                    Met::Run(path) => path,
                    Met::Undecided => return Ok(None),
                    Met::NoRun if walls.iter().any(|w| w.len() > 1) => return Ok(None),
                    Met::NoRun => {
                        let (Some(&wa), Some(&wb)) = (walls[0].first(), walls[1].first()) else {
                            return Ok(None);
                        };
                        let walls = [wa, wb];
                        let [side, other] = sides;
                        // One side, the walls passing through each other from this face
                        // through to another (#32203, the pin's `cut_passing_walls` walking
                        // the meeting on past the walls): each wall cut along both walks, the
                        // far face's lens going with them (`through`). Read from where the
                        // walls' meet leaves them, on meet's decided answer, not as a retry of
                        // it.
                        let through = if side == other {
                            through::meet_through(
                                &mut work, &draft, f, walls, named, ends, side, outward, &lens,
                            )?
                        } else {
                            through::Walked::Not
                        };
                        if matches!(through, through::Walked::Undecided) {
                            return Ok(None);
                        }
                        if let through::Walked::Found(th) = through {
                            calls += work.calls;
                            let Some((faces, g)) = through::cut_through(
                                &mut work, &mut draft, &lens, &inner, ends, walls, &th,
                            )?
                            else {
                                return Ok(None);
                            };
                            work.note_traces(&mut draft);
                            fitted.extend(faces);
                            written.insert(g);
                            continue;
                        }
                        // One side, the walls passing through each other along more than one
                        // face of one of them (PF1283): the meet carried along that chain. Tried
                        // only on meet's decided answer, not as a retry of it.
                        let chained = if side == other {
                            chain::meet_chain(
                                &mut work, &draft, f, walls, named, ends, side, outward,
                            )?
                        } else {
                            None
                        };
                        calls += work.calls;
                        let Some(ch) = chained else {
                            return Ok(None);
                        };
                        let Some(faces) = chain::cut_chain(&mut draft, &lens, &inner, ends, ch)?
                        else {
                            return Ok(None);
                        };
                        work.note_traces(&mut draft);
                        fitted.extend(faces);
                        continue;
                    }
                };
                calls += work.calls;
                work.note_traces(&mut draft);
                // Edges hanging into the lens from a vertex inside its stretches (a wall's
                // seam ending on the cut-off rim): the meet must cross each at a junction of
                // its pieces, where the edge is cut and its far part goes with the lens.
                let mut hanging: Vec<(EdgeId, VertexId)> = Vec::new();
                for &v in &inner {
                    let vx = draft.vertex(v).ok_or_else(|| absent(v.into()))?;
                    for e in vx.edges() {
                        if !lens.contains(&e.id()) && !hanging.iter().any(|h| h.0 == e.id()) {
                            hanging.push((e.id(), v));
                        }
                    }
                }
                // A hanging edge the meet crosses inside one of its pieces (the single wall's
                // seam: #26597's chamfer cone moved out past the side, its seam vertex on the
                // cut-off rim): the piece is parted there, a junction of its own. An edge met
                // nowhere inside a piece, or at more than one point, is left to the count of
                // the cut edges below.
                // perf: one meeting search per hanging edge and piece of a cut lens's meet.
                let mut path = path;
                for &(e, _) in &hanging {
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
                        let found =
                            match c.meetings(*iv, pc, *piv, work.tol, work.budget, work.stop) {
                                Ok(m) => m,
                                Err(e @ (CurveError::Stopped | CurveError::Exhausted(_))) => {
                                    return Err(e.into());
                                }
                                Err(_) => return Ok(None),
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
                        return Ok(None);
                    };
                    let (Some(lo), Some(hi)) =
                        (Extent1d::new(piv.min(), t), Extent1d::new(t, piv.max()))
                    else {
                        return Ok(None);
                    };
                    let parted = if forward { [lo, hi] } else { [hi, lo] };
                    path.splice(k..=k, parted.map(|iv| (pc.clone(), iv, forward)));
                }
                // The meet's pieces as edges along the chain `ends[0]`, junctions, `ends[1]`.
                let count = path.len();
                let mut chain: Vec<VertexId> = vec![ends[0]];
                let mut cut_off: BTreeSet<EdgeId> = BTreeSet::new();
                // Walled: a wall carried on past its stretch carries its hanging edges on with
                // it (a seam), each to the junction on its curve's own continuation.
                let mut carried: BTreeSet<EdgeId> = BTreeSet::new();
                for (curve, interval, forward) in path.iter().take(count.saturating_sub(1)) {
                    let p = curve.point(if *forward {
                        interval.max()
                    } else {
                        interval.min()
                    });
                    let mut at = None;
                    for &(e, v) in &hanging {
                        let g = draft.edge(e).ok_or_else(|| absent(e.into()))?;
                        let EdgeShape::Curve {
                            curve: c,
                            interval: iv,
                        } = &g.geometry().shape
                        else {
                            continue;
                        };
                        let ends_e = g.geometry().ends;
                        let foot = match work.feet.invert(c, p, Some(iv), work.budget, work.stop)? {
                            Inversion::Inside(foot) if foot.distance <= work.tol => foot,
                            _ if sides[0] != sides[1] => {
                                let Some(t) = carried_to(&mut work, c, iv, p, ends_e[0] == v)?
                                else {
                                    continue;
                                };
                                let (lo, hi) = if ends_e[0] == v {
                                    (t, iv.max())
                                } else {
                                    (iv.min(), t)
                                };
                                let Some(span) = Extent1d::new(lo, hi) else {
                                    continue;
                                };
                                let c = c.clone();
                                let g = draft.edge_mut(e).ok_or_else(|| absent(e.into()))?;
                                g.shape = EdgeShape::Curve {
                                    curve: c,
                                    interval: span,
                                };
                                draft.vertex_mut(v).ok_or_else(|| absent(v.into()))?.point = p;
                                carried.insert(e);
                                match at {
                                    None => at = Some(v),
                                    Some(keep) => {
                                        merge_into(&mut draft, [v, keep], work.budget, work.stop)?;
                                    }
                                }
                                continue;
                            }
                            _ => continue,
                        };
                        // The far end of the edge at the junction (the pin's `vertex_on`, a
                        // vertex of the walls at the point): the whole edge goes, and the
                        // junction is that vertex.
                        let far = if ends_e[0] == v { ends_e[1] } else { ends_e[0] };
                        let j = match draft.vertex(far) {
                            Some(x) if far != v && (x.record().point - p).length() <= work.tol => {
                                cut_off.insert(e);
                                far
                            }
                            _ => {
                                let Ok((j, rest)) = draft.split_edge(e, foot.at) else {
                                    return Ok(None);
                                };
                                // The part reaching `v` goes; seams of both walls may meet
                                // there.
                                cut_off.insert(if ends_e[0] == v { e } else { rest });
                                j
                            }
                        };
                        match at {
                            None => at = Some(j),
                            Some(keep) => {
                                merge_into(&mut draft, [j, keep], work.budget, work.stop)?;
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
                if cut_off.len() + carried.len() != hanging.len() {
                    return Ok(None);
                }
                let mut along: Vec<(EdgeId, bool)> = Vec::with_capacity(count);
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
                // Each wall's runs through the lens now run along the meet.
                let gone: BTreeSet<EdgeId> = lens.iter().chain(&cut_off).copied().collect();
                // Each side's walls together run along every meet edge once: a wall of a run
                // along several walls (`meet_along`) along its own legs.
                for side in &walls {
                    let mut used = 0;
                    for &wall in side {
                        let rec = draft.face(wall).ok_or_else(|| absent(wall.into()))?;
                        let Some((loops, n)) =
                            rerouted(&draft, &rec.record().loops, &gone, &chain, &along)
                        else {
                            return Ok(None);
                        };
                        used += n;
                        draft
                            .edit_face(wall, |rec| rec.loops = loops)
                            .ok_or_else(|| absent(wall.into()))?;
                        fitted.insert(wall);
                    }
                    if used != along.len() {
                        return Ok(None);
                    }
                }
                // The lens's edges, the cut-off parts and the vertices inside the stretches go.
                for e in &gone {
                    if draft.edge(*e).is_some_and(|x| !x.is_wire()) {
                        return Ok(None);
                    }
                    draft.remove_edge(*e);
                }
                for v in inner {
                    if draft.vertex(v).is_some_and(|x| x.edges().next().is_none()) {
                        draft.remove_vertex(v);
                    }
                }
            }
        }
    }
    for g in &written {
        draft
            .write_pcurves(*g, cx.doc)
            .map_err(LocalDefect::Pcurves)?;
    }
    for g in &fitted {
        draft
            .write_pcurves_fitting(*g, cx.doc, cx.settings.proofs, budget, stop)
            .map_err(|e| match stop.check() {
                Err(_) => LocalError::Stopped,
                Ok(()) => LocalDefect::Pcurves(e).into(),
            })?;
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

    pub(super) fn told(stop: &Stop, units: u64) {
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
        Line(Point2, Vec2),
        Circle(Point2, f64),
    }
    let carrier = |s: &Segment, curve: &Curve| match (*s, curve) {
        (Segment::Line { start, end }, _) => Some(Carrier::Line(start, end - start)),
        (Segment::Arc { centre, .. }, Curve::Circle(c)) => {
            Some(Carrier::Circle(centre, c.radius().mm()))
        }
        (Segment::Circle { centre, radius, .. }, _) => Some(Carrier::Circle(centre, radius)),
        _ => None,
    };
    let line_circle = |p: Point2, d: Vec2, c: Point2, r: f64| {
        let u = d * (1.0 / d.length());
        let foot = p + u * (c - p).dot(u);
        let h = foot.distance(c);
        if h > r + zone {
            return Some(Vec::new());
        }
        if (h - r).abs() <= zone {
            return None;
        }
        let s = (r * r - h * h).sqrt();
        Some(vec![foot - u * s, foot + u * s])
    };
    match (carrier(a, ca)?, carrier(b, cb)?) {
        (Carrier::Line(p, d), Carrier::Line(q, e)) => {
            let cross = d.x * e.y - d.y * e.x;
            if cross == 0.0 {
                let n = d.length();
                let off = ((q - p).x * d.y - (q - p).y * d.x).abs() / n;
                return (off > zone).then(Vec::new);
            }
            let t = ((q - p).x * e.y - (q - p).y * e.x) / cross;
            Some(vec![p + d * t])
        }
        (Carrier::Line(p, d), Carrier::Circle(c, r))
        | (Carrier::Circle(c, r), Carrier::Line(p, d)) => line_circle(p, d, c, r),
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
    // Each run's walls in its order: a wall the run comes back to after another is not
    // built (the pin's `LoopCrossing::Unmerged`, #26597).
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
                    if w.contains(&fin.face) {
                        return Ok(None);
                    }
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
    let [wa, wb] = &walls;
    if wa.is_empty() || wb.is_empty() || wa.iter().any(|w| wb.contains(w)) {
        return Ok(None);
    }
    if (wa.len() > 1 || wb.len() > 1) && a != b {
        return Ok(None);
    }
    let (Some(s0), Some(s1)) = (one.first(), two.first()) else {
        return Ok(None);
    };
    Ok(Some(Lens::Cut {
        walls,
        stretches: [
            one.iter().map(|s| s.edge).collect(),
            two.iter().map(|s| s.edge).collect(),
        ],
        ends: [s0.start, s1.start],
        sides: [a, b],
    }))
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
}
