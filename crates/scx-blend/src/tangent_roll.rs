// Written for solidcorex. Apache-2.0.

//! The whole-length tangent roll-over (row `PF80`, the pin's `roll_over_tangent_edges`,
//! `rails_wholly_past`): a round whose ball touches the surface of one of its edge's faces
//! `F` past a smooth far edge `T` of `F` rolls on the face `B` beyond `T` along the whole
//! edge. The pin replaces that side's offset surface with `B`'s before the trace, so the rail
//! is traced, classified and trimmed on `B`; `F` is consumed. Here the plan does the same:
//! [`decide`] reads the ball's contact at the edge's middle on the faces' surfaces
//! ([`crate::trace::contact`], the pin's section there) and, where it lies off `F` and `F`
//! has a smooth edge `T` away from the asked edge, names `B` the face the rail rolls onto.
//! The trace then puts that side's support on `B`'s surface ([`crate::closed::Rims`]'s
//! `onto`), and the leaves read after the trace proves the rail on `B` (the pin's
//! `rail_within_face`): a rail that leaves `B` is an overflow the plan refuses as before. Where the face beyond is an earlier
//! round, its support is that round's net, which is its points exactly at the same `uv`
//! ([`crate::geom::exact_net`]); the net carries a knot line at each of its own stations, so
//! the rails on it are the pin's sampled trace (`Owed::TraceOnRound`). The insert consumes
//! the face rolled off as an overflow's strip ([`crate::overflow`]'s traced [`crate::Roll`]):
//! the rail takes its far edge's place on `B`.
//!
//! The face beyond carries the ball only where its offset by the ball does not fold
//! anywhere on the face ([`offset_unfolded`], the pin's `offset_proved_regular` and
//! `nurb_offset_unfolded`): a side whose face beyond is not proved so is not rolled (a convex
//! ball larger than the cylinder it would roll inside).
//!
//! Nor does it where the ball is larger than the part is thick there ([`outgrows`]): the
//! face the other side stays on is flat, the round beyond turns back level with it, and no ball
//! larger than half the depth between them touches both. That size is told with the refusal.
//!
//! As the pin does, the section is solved at the edge's ends and [`SAMPLES`] - 1 points
//! between, and a side rolls over the whole length only where the contact is off its face at
//! every one ([`off_all_along`], the pin's `sides_wholly_off`; sampled, [`ROLL_BASIS`]).
//! Where the two faces are prismatic along the edge (two planes, a plane and a cylinder on
//! an axis it holds, two cylinders on parallel axes) every section is the middle's moved
//! along the edge, and the pin decides from that one section in closed form
//! (`tangent_rollover_supports`); here that is a proof ([`prismatic_off`]): the contact's
//! foot runs one straight segment in the face's uv, whose boxes are proved outside the
//! face's region, so the side is not sampled. The pin keeps its closed form to a lone round
//! and to a round no other round meets (`round_apart`), since there it also skips the
//! rolled rail's proof after the trace; scx proves every rolled rail on the face beyond as
//! it is traced, so the closed form serves every round.
//! These sections are the proposal; the certified trace on `B` and its leaves are the proof
//! of the rail on `B`. A side off its face
//! only part way along (row `PF1157`) is not rolled here: the trace starts where its feet
//! are on their faces (`trace::rolls_across`, `end_on_faces`), and where its rail crosses
//! `T` the roll-on piece carries it on `B` to the run's end (the plan's `onto_ends`), the
//! pin's recovery after the trace (`Recovery::segments`). As the pin does, every smooth edge
//! of `F` but the asked edge is a candidate, and the first whose face beyond carries the ball
//! at every section ([`carried`], the pin's `carried`: the section solved with that side on
//! the face beyond, its contact on that face) is taken; the candidates are tried nearest the
//! contact first (the pin: in the face's edge order). Two sides rolled must carry the ball
//! together too.
//!
//! A chamfer of fixed offsets rolls over the same way (the pin's #3465): its section joins
//! the feet of the point a fixed offset from each face, so that point rolls on the face
//! beyond as the ball's centre does, at that side's offset.

use scx_brep::{Brep, EdgeId, FaceId, FaceSide, UvSide};
use scx_curve::CurveError;
use scx_curve::arcs::Arcs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::{Blend, Section, Side, Station, Support};
use scx_surface::patch::Patch;
use std::collections::BTreeMap;
use std::sync::Arc;

use crate::chain::curve_of;
use crate::plan::{Character, character};
use crate::retried::Retried;
use crate::trace::At;
use crate::{PlanError, Size, TraceError};

/// A side of an asked edge that rolls over: the face it rolls off, the face beyond it rolls
/// onto, and the smooth far edge between them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RolledOver {
    pub(crate) edge: EdgeId,
    pub(crate) off: FaceId,
    pub(crate) onto: FaceId,
    pub(crate) far: EdgeId,
}

/// The support face `x` stands for at an end vertex of `edge`, among the run's `supports`:
/// `x` itself, or (row `PF1186`) the support beyond, where `x` is the face `edge`'s round
/// rolled off ([`RolledOver::off`]). A face rolled off is consumed, so at the vertex it
/// stands for the support its side rolled onto, which is not at the vertex. `None` for a
/// face that is no support.
pub(crate) fn support_of(
    rolled: &[RolledOver],
    edge: EdgeId,
    supports: &[FaceId],
    x: FaceId,
) -> Option<FaceId> {
    if supports.contains(&x) {
        return Some(x);
    }
    rolled
        .iter()
        .find(|r| r.edge == edge && r.off == x)
        .map(|r| r.onto)
        .filter(|o| supports.contains(o))
}

/// The faces of `edge`'s own at its two ends, where its run is on `supports`: a support the round
/// rolled onto ([`RolledOver::onto`]) stands beyond the vertices, and the face it rolled off holds
/// them (row `PF8622`), [`support_of`] read the other way.
pub(crate) fn at_ends(rolled: &[RolledOver], edge: EdgeId, supports: [FaceId; 2]) -> [FaceId; 2] {
    supports.map(|s| {
        rolled
            .iter()
            .find(|r| r.edge == edge && r.onto == s)
            .map_or(s, |r| r.off)
    })
}

/// [`decide`]'s answer: the sides that roll over, and those whose ball is off its face past
/// a smooth far edge but whose face beyond is not proved to carry it (its offset by the ball
/// folds, or is not proved unfolded): no ball of the asked size rolls on there (the pin
/// refuses the size as without the roll-over).
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Decided {
    pub(crate) rolled: Vec<RolledOver>,
    pub(crate) folded: Vec<RolledOver>,
    /// The sides whose ball is larger than any that touches the face beyond and the face the other
    /// side stays on, each with the largest that does, in mm ([`outgrows`]).
    pub(crate) outgrown: Vec<(RolledOver, f64)>,
    /// The sides of `rolled` decided from the pin's sections ([`ROLL_BASIS`], sampled); the
    /// rest were proved off their face all along in closed form ([`prismatic_off`],
    /// [`revolved_off`]).
    pub(crate) sampled: Vec<RolledOver>,
    /// [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry) where a candidate far edge whose
    /// foot distance does not invert was passed over and the nearest of the rest taken, as the
    /// pin's `sharp_far_edge` skips a candidate whose test fails (`let Some(..) = probe(..)?
    /// else { continue }`, RD15); `None` where none was.
    pub(crate) retried: Option<Owed>,
}

/// The sides of edge `e`, rounded at `size`, that roll over (module docs); none where neither
/// face has a smooth edge away from `e`, without reading the contact.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn decide(
    body: &Brep,
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Decided, PlanError> {
    let mut out = Decided::default();
    // a constant round rolls, and a chamfer of fixed offsets the same way (pin #3465: its
    // section joins the feet of the point a fixed offset from each face, so it rolls as the
    // ball does); a law's round keeps its faces
    let chamfer = matches!(size, Size::Chamfer(_)) && section == Section::Chord;
    if !(chamfer || matches!(size, Size::Radius(_)) && section == Section::Circle) {
        return Ok(out);
    }
    let Some(edge) = body.edge(e) else {
        return Ok(out);
    };
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let r = size.scale().mm();
    // each face's smooth edges other than `e`, with the face beyond: the pin's candidates
    // (`sides_wholly_off`, which skips only the asked edge; row PF1495, its #15767 case 2: the
    // top's contact circle with the foot round starts at the rounded edge's end W). Which of
    // them carries the ball is decided by its sections on the face beyond ([`carried`])
    let mut candidates: Vec<Vec<(EdgeId, FaceId)>> = Vec::with_capacity(2);
    for &f in &faces {
        let mut found: Vec<(EdgeId, FaceId)> = Vec::new();
        let Some(face) = body.face(f) else {
            candidates.push(found);
            continue;
        };
        for x in face.uses().map(|u| u.edge().id()) {
            let Some(xe) = body.edge(x) else {
                continue;
            };
            // a collapsed edge (a pole between two faces of one sphere split along its seam
            // meridian, solidcraft#20980) is a point: no ball rolls over it
            if x == e || matches!(xe.shape(), scx_brep::EdgeShape::Collapsed) {
                continue;
            }
            let beyond: Vec<FaceId> = xe.fins().map(|fin| fin.face).filter(|g| *g != f).collect();
            let &[b] = beyond.as_slice() else {
                continue;
            };
            if faces.contains(&b) || found.iter().any(|(y, _)| *y == x) {
                continue;
            }
            if planes_apart(face.surface(), body.face(b).map(scx_brep::Face::surface)) {
                continue;
            }
            if character(body, x, r, budget, stop)? == Character::Smooth {
                found.push((x, b));
            }
        }
        candidates.push(found);
    }
    if candidates.iter().all(Vec::is_empty) {
        return Ok(out);
    }
    let read_err = |cause: TraceError| match cause {
        TraceError::Exhausted(x) => PlanError::Exhausted(x),
        TraceError::Stopped => PlanError::Stopped,
        cause => PlanError::Read { edge: e, cause },
    };
    let mut middle = At::None;
    let asked = crate::trace::contacts_at(
        body,
        e,
        size,
        section,
        tolerance,
        &[None],
        budget,
        stop,
        |at| {
            middle = at;
            false
        },
    )
    .map_err(read_err)?;
    out.retried = out.retried.or(asked);
    let contact = match middle {
        At::Contact(c) => *c,
        // no ball of the size touches both faces' surfaces at the middle (one larger than the
        // cylinder it would roll inside, or standing still), or none was solved: it may touch
        // the faces beyond
        At::None | At::Unsolved => {
            let unsolved = matches!(middle, At::Unsolved);
            let past = past_unmet(
                body,
                e,
                size,
                section,
                tolerance,
                &faces,
                &candidates,
                budget,
                stop,
            )?;
            if let Some(u) = past.owing(&mut out.retried) {
                u.taken(&mut out);
                // the faces beyond were tried because the pair asked was not solved, which the
                // ball found there does not settle
                if unsolved {
                    out.retried = Some(Owed::PinRetry);
                }
                return Ok(out);
            }
            if !unsolved {
                return Ok(out);
            }
            // the middle's section not solved: no side rolls (the pin's sections stop at a
            // section they cannot solve, `sides_wholly_off`). That answer owes the pin's swallow
            // (RD11) only where it rests on it: a face with candidates whose contact is on it, or
            // decided to have none, at another section rolls nothing whatever the middle reads
            // perf: up to SAMPLES station solves per face with candidates, only where the middle
            // section is not solved (row PF1495)
            for (&f, found) in faces.iter().zip(&candidates) {
                if found.is_empty() {
                    continue;
                }
                let along = off_all_along(body, e, size, section, tolerance, f, budget, stop)?;
                if along.value || along.retried.is_some() {
                    out.retried = Some(Owed::PinRetry);
                }
            }
            return Ok(out);
        }
    };
    // a chamfer whose offsets belong to feet nearer the edge too says nothing by them of the faces
    // beyond (row PF9405): it is tried there by the distances it is held at, as the trace builds it
    // So is one whose exact section has a foot past its face (row PF9531): the offsets on the faces'
    // own curves are not those on the faces beyond
    let held = size.held_law(section)
        && (twinned(body, e, size, budget, stop)?
            || crate::angle_feet::past_faces(body, e, size, budget, stop)?);
    // the sides rolled here, for the joint trial below
    let mut here: Vec<RolledOver> = Vec::new();
    for (k, f) in contact.faces.iter().enumerate() {
        let Some(found) = faces
            .iter()
            .position(|g| g == f)
            .and_then(|i| candidates.get(i))
        else {
            continue;
        };
        let (Some(&uv), Some(&foot), Some(face)) = (
            contact.station.uv().get(k),
            contact.station.feet().get(k),
            body.face(*f),
        ) else {
            continue;
        };
        if found.is_empty()
            || crate::trace::side_on(face, uv, None).map_err(read_err)? != UvSide::Outside
        {
            continue;
        }
        // the candidates nearest the contact first (the pin tries them in the face's edge
        // order; the first carried is the same edge wherever one is)
        let mut near: Vec<(f64, EdgeId, FaceId)> = Vec::with_capacity(found.len());
        for &(x, b) in found {
            let (curve, [a, z]) = curve_of(body, x).map_err(read_err)?;
            budget.charge(1)?;
            // by its distance to the edge itself, not its curve run on (PF1507)
            let domain = Extent1d::new(a, z);
            let d = match curve.invert_within(foot, domain.as_ref(), budget, stop) {
                Ok(inv) => match domain {
                    Some(d) => curve.foot_within(&d, foot, inv).distance,
                    None => inv.foot().distance,
                },
                Err(CurveError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(PlanError::Stopped),
                // the pin's own skip of a candidate whose test fails (RD15)
                Err(_) => {
                    out.retried = Some(Owed::PinRetry);
                    continue;
                }
            };
            near.push((d, x, b));
        }
        near.sort_by(|p, q| p.0.total_cmp(&q.0));
        // the first candidate whose offset by the ball does not fold over its face beyond (the
        // pin's `offset_proved_regular`, asked first here as it is cheaper) and whose face
        // beyond carries the ball at every section (the pin's `carried`); one that folds is
        // kept to name the refusal where none rolls
        let mut folded: Option<RolledOver> = None;
        let mut outgrown: Option<(RolledOver, f64)> = None;
        let mut rolled: Option<RolledOver> = None;
        // whether the contact is off `F` all along (`Some`, sampled or proved), once asked
        let mut wholly: Option<Option<bool>> = None;
        let mut sampled = false;
        for (_, far, onto) in near {
            let side = RolledOver {
                edge: e,
                off: *f,
                onto,
                far,
            };
            // the ball's side of the face beyond's surface: the side it is on of the face it
            // rolls off, turned where the two surfaces face the material oppositely
            let (Some(beyond), Some(n)) = (body.face(onto), face.surface().normal(uv, ABOVE))
            else {
                continue;
            };
            let along = (contact.station.centre() - foot).dot(n.as_vec());
            let solid_front = |x: scx_brep::Face<'_>| x.shell(FaceSide::Front).region().is_solid();
            let flip = solid_front(face) != solid_front(beyond);
            // a round's offset is its radius; a chamfer's is that side's, the centre's
            // distance from its foot (its sizes turned into offsets at the edge's wedge)
            let offset = if chamfer {
                (contact.station.centre() - foot).length()
            } else {
                r
            };
            let d = if (along > 0.0) == flip {
                -offset
            } else {
                offset
            };
            // (the first read of the box reads the face's whole region)
            crate::graze::region(beyond, budget, stop).map_err(read_err)?;
            let Some(uv_box) = beyond.uv_box() else {
                continue;
            };
            let surface = crate::geom::exact_net(beyond.surface())
                .map_or_else(|| beyond.surface().clone(), |(net, _)| net);
            // a face beyond that cannot carry the ball is folded (row `PF1143`: the round is
            // refused past its fit)
            // (a held chamfer has no ball that could fold: it is tried all the same, and one that
            // does not roll keeps that refusal)
            let folds = !offset_unfolded(&surface, d, uv_box, budget, stop)?;
            if folds {
                folded = folded.or(Some(side));
                if !held {
                    continue;
                }
            }
            // (a chamfer's sides have no ball in common)
            if !chamfer
                && let Some(most) =
                    outgrows(body, e, &contact, k, beyond, d, tolerance, budget, stop)?
            {
                outgrown = outgrown.or(Some((side, most)));
                continue;
            }
            // asked once, for the first candidate whose offset does not fold
            let off = if let Some(off) = wholly {
                off
            } else {
                let off = wholly_off(
                    body, e, size, section, tolerance, &contact, k, face, budget, stop,
                )?;
                out.retried = out.retried.or(off.retried);
                *wholly.insert(off.value)
            };
            let Some(was_sampled) = off else {
                break;
            };
            sampled = was_sampled;
            let trial = if held {
                feet_carried(body, e, size, section, tolerance, &[side], budget, stop)?
            } else {
                carried(body, &contact, tolerance, &[side], budget, stop)?
            };
            out.retried = out.retried.or(trial.retried);
            if trial.value {
                rolled = Some(side);
                break;
            }
        }
        match (rolled, outgrown, folded) {
            (Some(side), ..) => {
                out.rolled.push(side);
                here.push(side);
                if sampled {
                    out.sampled.push(side);
                }
            }
            (None, Some(told), _) => out.outgrown.push(told),
            (None, None, Some(side)) => out.folded.push(side),
            (None, None, None) => {}
        }
    }
    // both sides rolled: they must carry the ball together too, else neither rolls (the
    // pin's `rails_wholly_past`, its joint `carried`)
    if here.len() == 2 {
        let both = if held {
            feet_carried(body, e, size, section, tolerance, &here, budget, stop)?
        } else {
            carried(body, &contact, tolerance, &here, budget, stop)?
        };
        out.retried = out.retried.or(both.retried);
        if !both.value {
            out.rolled.retain(|s| !here.contains(s));
            out.sampled.retain(|s| !here.contains(s));
        }
    }
    // a distance and an angle past the faces beside the edge is asked by its two distances where
    // its section is exact (row PF9530, `crate::angle_feet`); one that comes here is not known to
    // be, and the offsets rolled on hold neither the distance nor the angle
    if chamfer
        && matches!(size, Size::Chamfer(crate::Chamfer::DistanceAngle { .. }))
        && !one_surface_all(body, e, &out.rolled, budget, stop)?
    {
        return Err(PlanError::Read {
            edge: e,
            cause: TraceError::Size {
                edge: e,
                cause: crate::SizeError::AngleNotHeld { edge: e },
            },
        });
    }
    Ok(out)
}

/// Whether every side rolled over goes on on the surface it was on: a face split in two, whose offsets
/// hold there as before.
///
/// # Errors
///
/// The budget's and the stop's.
fn one_surface_all(
    body: &Brep,
    e: EdgeId,
    rolled: &[RolledOver],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let Ok((curve, [a, z])) = curve_of(body, e) else {
        return Ok(rolled.is_empty());
    };
    let (p, tol) = (curve.point(0.5 * (a + z)), body.resolution().zone().mm());
    for r in rolled {
        let on = [r.off, r.onto];
        match crate::angle_feet::one_surface(body, on, p, tol, budget, stop) {
            Ok(true) => {}
            Ok(false) => return Ok(false),
            Err(crate::InsertError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
            Err(_) => return Err(PlanError::Stopped),
        }
    }
    Ok(true)
}

/// Whether the offsets of a chamfer of `size` at the middle of `e` belong to feet nearer the edge
/// too ([`crate::chamfer_section::Measure::twinned`]).
///
/// # Errors
///
/// The budget's and the stop's.
fn twinned(
    body: &Brep,
    e: EdgeId,
    size: &Size,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let read =
        crate::insert::edge_ball(body, e, size.scale().mm(), budget, stop).map_err(|cause| {
            match cause {
                crate::InsertError::Exhausted(x) => PlanError::Exhausted(x),
                _ => PlanError::Stopped,
            }
        })?;
    let Some((_, at)) = read else {
        return Ok(false);
    };
    let Ok(reading) = at.reading else {
        return Ok(false);
    };
    let [a, b] = reading.into;
    let wedge = fmath::acos(a.dot(b).clamp(-1.0, 1.0));
    match crate::chamfer_section::measured(body, e, &reading, wedge, size, |_| None, budget, stop) {
        Ok(m) => Ok(m.twinned()),
        Err(TraceError::Exhausted(x)) => Err(PlanError::Exhausted(x)),
        Err(TraceError::Stopped) => Err(PlanError::Stopped),
        // no section to measure on: nothing belongs to nearer feet
        Err(_) => Ok(false),
    }
}

/// A face's smooth far edges, each with the face beyond it.
type FarEdges = Vec<(EdgeId, FaceId)>;

/// The sides [`past_unmet`] rolls over.
struct Unmet {
    sides: Vec<RolledOver>,
    sampled: bool,
}

impl Unmet {
    /// Its sides taken into `out`.
    fn taken(self, out: &mut Decided) {
        if self.sampled {
            out.sampled.extend(&self.sides);
        }
        out.rolled.extend(self.sides);
    }
}

/// The sides of a round that roll over where no ball of its size touches both faces' surfaces
/// (row `PF9047`, the pin's `supports_past_unmet_strip`): the ball has outgrown the face `F`
/// beside the edge (an arc of 5 meeting the side at height 3 holds no ball past 4), and one
/// that touches the other face `O` touches the face `B` beyond a smooth far edge of `F`
/// instead. `candidates` are each of `faces`' smooth far edges with the face beyond.
///
/// A side rolls where the ball on `B` and `O`, solved as the trace will solve it, has its foot
/// on `B` at every one of the pin's sections along the edge, `B`'s offset by the ball does not
/// fold, and its foot on `O` lies on `O`'s side of the edge, and on `O` where that has a smooth far
/// edge itself. Both sides roll where neither does
/// alone and the ball touches both faces beyond (the pin asks a plane for `O` and for `B`, and
/// one side only).
///
/// A far edge that ends on the asked edge is left out: it goes away from the edge, not along it,
/// so the sections square to the edge do not cross `F` to reach it (the upright side of a corner
/// round under the round of its rim: the ball stands still there and is the corner's to build).
///
/// `F` is then between the rails, and the ball must clear it. That is shown for one shape only
/// ([`clears_arc`]); every other roll rests on the sections it was read at ([`ROLL_BASIS`]): the
/// trace proves the rail on `B`, and says nothing of a bulge of `F` between two sections.
///
/// What the reads swallowed goes with the answer ([`Owed::PinRetry`]), a trial's that failed
/// too: it left the choice to a later one.
///
/// # Errors
///
/// The budget's and the stop's.
// perf: asked only where the middle's section is not solved and a face has a smooth far edge:
// one station per far edge that does not carry the ball, `SAMPLES + 1` where it does
#[allow(clippy::too_many_arguments)] // `decide`'s reads, the faces and their far edges
fn past_unmet(
    body: &Brep,
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    faces: &[FaceId],
    candidates: &[Vec<(EdgeId, FaceId)>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<Unmet>>, PlanError> {
    let ball = matches!((size, section), (Size::Radius(_), Section::Circle));
    if !(ball || size.held_law(section)) {
        return Ok(Retried::clean(None));
    }
    let ends = |x: EdgeId| body.edge(x).map(scx_brep::Edge::ends);
    let meet = |x: EdgeId, y: EdgeId| {
        ends(x)
            .zip(ends(y))
            .is_some_and(|(a, b)| a.iter().any(|v| b.contains(v)))
    };
    let sides = |i: usize| -> Vec<RolledOver> {
        let (Some(&off), Some(found)) = (faces.get(i), candidates.get(i)) else {
            return Vec::new();
        };
        found
            .iter()
            .filter(|(far, _)| !meet(e, *far))
            .map(|&(far, onto)| RolledOver {
                edge: e,
                off,
                onto,
                far,
            })
            .collect()
    };
    let [a, b] = [sides(0), sides(1)];
    let alone = a.iter().chain(&b).map(|&s| vec![s]);
    let both = a.iter().flat_map(|&s| b.iter().map(move |&t| vec![s, t]));
    let mut retried = None;
    for sides in alone.chain(both) {
        if sides
            .iter()
            .any(|s| sides.iter().any(|t| s != t && s.onto == t.onto))
        {
            continue;
        }
        let trial = carried_past(
            body,
            e,
            size,
            section,
            tolerance,
            &sides,
            Some((faces, candidates)),
            budget,
            stop,
        )?;
        if let Some(middle) = trial.owing(&mut retried) {
            // what clears the face rolled off is shown for a ball only
            let proved = match (sides.as_slice(), faces) {
                (&[side], &[x, y]) if ball => {
                    let kept = if side.off == x { y } else { x };
                    arc_cleared(body, side, kept, &middle, tolerance)
                }
                _ => false,
            };
            return Ok(Retried {
                value: Some(Unmet {
                    sides,
                    sampled: !proved,
                }),
                retried,
            });
        }
    }
    Ok(Retried {
        value: None,
        retried,
    })
}

/// [`clears_arc`] of the ball at `contact`, rolled over on `side`, `kept` the other face: whether
/// it clears the face rolled off all along the edge.
fn arc_cleared(
    body: &Brep,
    side: RolledOver,
    kept: FaceId,
    contact: &crate::trace::Contact,
    tolerance: Length,
) -> bool {
    let line = |e: EdgeId| body.edge(e).map(|e| [e.start().point(), e.end().point()]);
    let foot = (contact.faces.iter())
        .position(|f| *f == side.onto)
        .and_then(|j| contact.station.feet().get(j).copied());
    let (Some(off), Some(onto), Some(kept), Some(edge), Some(far), Some(foot)) = (
        body.face(side.off),
        body.face(side.onto),
        body.face(kept),
        line(side.edge),
        line(side.far),
        foot,
    ) else {
        return false;
    };
    let Some(uv) = off.uv_enclosure() else {
        return false;
    };
    clears_arc(
        [off.surface(), onto.surface(), kept.surface()],
        [uv.x_min(), uv.x_max()],
        [edge, far],
        [contact.station.centre(), foot],
        tolerance.mm(),
    )
}

/// Whether a ball that touches the planes `B` and `O` of `[F, B, O]` is proved clear of `F` all
/// along the asked edge. `F` is an arc of a cylinder, over `u` of it, between the lines
/// `[edge, far]`: the asked edge, where it meets `O`, and the far one, where `B` is tangent to it.
/// The ball is its centre and its foot on `B`.
///
/// One direction, the cylinder's axis, must run along both lines and lie in both planes, so
/// that every section square to the edge is the same. (Two faces at a time are not enough: a
/// plane holds many directions, and may stand between cylinders on two of them.) There let the
/// ball have radius `r` and its foot lie `p > 0` past the far edge, away from the arc, and the
/// arc have radius `q`, its centre on the ball's side of `B`, and turn by `a < pi` to the edge.
/// The square of the distance from the ball's centre to the arc's point at `x`, less the ball's
/// own, is `p^2 + 2 q p sin x - 2 q (r - q) (1 - cos x)`. Where `r <= q` no term is under 0.
/// Else it is `p^2` at the far edge, no less than 0 at the asked one (it lies on `O`, a plane
/// the ball only touches), and between the two a sinusoid that starts upward over less than half
/// its period, so nowhere less than at its ends.
fn clears_arc(
    [f, b, o]: [&Surface; 3],
    u: [f64; 2],
    [edge, far]: [[Point3; 2]; 2],
    [centre, foot]: [Point3; 2],
    tol: f64,
) -> bool {
    let (Surface::Cylinder(c), Surface::Plane(b), Surface::Plane(o)) = (f, b, o) else {
        return false;
    };
    let g: Vec3 = *c.frame().z();
    let along = |[p, q]: [Point3; 2]| (q - p).cross(g).length() <= tol;
    let holds = |p: &scx_surface::Plane| p.frame().z().dot(g).abs() <= ROUNDING;
    if !(along(edge) && along(far) && holds(b) && holds(o)) {
        return false;
    }
    // in the section: `n` from `B` to the ball, `w` along `B`; the arc's centre `q` over the far
    // edge on the ball's side
    let normal: Vec3 = *b.frame().z();
    let n = if (centre - foot).dot(normal) < 0.0 {
        -normal
    } else {
        normal
    };
    let w = n.cross(g);
    let q = c.radius().mm();
    let (axis, [edge, _], [far, _]) = (c.frame().origin(), edge, far);
    let tangent = ((axis - foot).dot(n) - q).abs() <= tol && (axis - far).dot(w).abs() <= tol;
    // the edge past the far one along `B`, and the foot on the other side of it
    let past = (edge - far).dot(w);
    let clear = (far - foot).dot(w) * past.signum();
    if !(tangent && past.abs() > tol && clear > 0.0) {
        return false;
    }
    // the arc runs from the one line to the other by less than half its circle
    let ends = u.map(|u| c.point(Point2::new(u, 0.0)));
    let on = |p: Point3, line: Point3| {
        let d = p - line;
        d.dot(n).abs().max(d.dot(w).abs()) <= tol
    };
    let [a, z] = ends;
    let spans = on(a, far) && on(z, edge) || on(a, edge) && on(z, far);
    spans && u[1] - u[0] < core::f64::consts::PI * q
}

/// Whether the feet of a held chamfer rolled over on `sides` are carried there, a side not rolled
/// left to its own trial ([`carried_past`]).
///
/// # Errors
///
/// As [`carried_past`].
#[allow(clippy::too_many_arguments)]
fn feet_carried(
    body: &Brep,
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    sides: &[RolledOver],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let trial = carried_past(body, e, size, section, tolerance, sides, None, budget, stop)?;
    Ok(Retried {
        value: trial.value.is_some(),
        retried: trial.retried,
    })
}

/// Whether the ball of a round of `size` on edge `e`, rolled over on `sides`, is carried by the
/// faces it then touches at every one of the pin's sections ([`past_unmet`]); or the feet of a
/// chamfer held from the edge ([`Size::held_law`], row `PF9405`), each its distance along the face
/// rolled off and on over the far edge: its contact at the middle where it is, `None` where not.
/// `kept` is the edge's faces with their far edges where the foot of a side not rolled is judged
/// too; `None` where the other side is tried apart. A step of the trial that fails (the edge not
/// read, a section not solved, a face the foot cannot be read against) is not carried and owes
/// [`Owed::PinRetry`], as in [`carried`]; a section decided to have no ball owes nothing.
///
/// # Errors
///
/// The budget's and the stop's.
#[allow(clippy::too_many_arguments)] // `past_unmet`'s
fn carried_past(
    body: &Brep,
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    sides: &[RolledOver],
    kept: Option<(&[FaceId], &[FarEdges])>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<crate::trace::Contact>>, PlanError> {
    // a step of the trial failed
    let failed = Retried {
        value: None,
        retried: Some(Owed::PinRetry),
    };
    let by_law = size.held_law(section);
    let r = size.scale().mm();
    let Ok((_, [a, z])) = curve_of(body, e) else {
        return Ok(failed);
    };
    let Some((ball, measured)) =
        crate::insert::edge_ball(body, e, r, budget, stop).map_err(|cause| match cause {
            crate::InsertError::Exhausted(x) => PlanError::Exhausted(x),
            _ => PlanError::Stopped,
        })?
    else {
        return Ok(failed);
    };
    let Ok(reading) = measured.reading else {
        return Ok(failed);
    };
    let at: Vec<Option<f64>> = core::iter::once(None)
        .chain(
            (0..=SAMPLES)
                .filter(|&i| 2 * i != SAMPLES)
                .map(|i| Some(a + (z - a) * f64::from(i) / f64::from(SAMPLES))),
        )
        .collect();
    let rims = crate::closed::Rims::new(body).rolled(sides.to_vec());
    let mut found = Vec::with_capacity(at.len());
    let mut caps = EndCaps::default();
    let mut unsolved = false;
    let asked = crate::trace::contacts_along(
        body,
        &[e],
        e,
        size,
        section,
        tolerance,
        &at,
        budget,
        stop,
        &rims,
        |at| match at {
            At::Contact(c) => {
                found.push(*c);
                true
            }
            At::None => false,
            At::Unsolved => {
                unsolved = true;
                false
            }
        },
    );
    let asked = match asked {
        Ok(asked) => asked,
        Err(TraceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(failed),
    };
    if unsolved {
        return Ok(failed);
    }
    // not carried, by a section that was read
    let not = Retried {
        value: None,
        retried: asked,
    };
    if found.len() != at.len() {
        return Ok(not);
    }
    for (i, c) in found.iter().enumerate() {
        for (k, &f) in ball.faces.iter().enumerate() {
            let side = sides.iter().find(|s| s.off == f);
            let on = side.map_or(f, |s| s.onto);
            let Some(j) = c.faces.iter().position(|g| *g == on) else {
                return Ok(not);
            };
            let (Some(&uv), Some(&foot), Some(face)) = (
                c.station.uv().get(j),
                c.station.feet().get(j),
                body.face(on),
            ) else {
                return Ok(not);
            };
            if side.is_none() {
                let Some((faces, candidates)) = kept else {
                    continue;
                };
                // the face kept: its foot on its own side of the edge
                let into = reading.into.get(k).copied().unwrap_or(Vec3::ZERO);
                // (a held chamfer's is on it by its law)
                if !by_law && i == 0 && (foot - reading.p).dot(into) <= tolerance.mm() {
                    return Ok(not);
                }
                // past a smooth far edge of its own it rolls over too, with the other side
                let smooth = faces
                    .iter()
                    .zip(candidates)
                    .any(|(&g, found)| g == f && !found.is_empty());
                let grow = c.station.bound() + tolerance.mm();
                if smooth {
                    let held = on_face(body, e, face, uv, foot, grow, budget, stop)?;
                    // (past the cap, as below)
                    let cut = by_law
                        && i > 0
                        && told_outside(held, uv)
                        && caps.past(body, e, f, foot, grow, budget, stop)?;
                    if !(held.value || cut) {
                        return Ok(Retried {
                            value: None,
                            retried: held.retried.or(asked),
                        });
                    }
                }
                continue;
            }
            let grow = c.station.bound() + tolerance.mm();
            let held = on_face(body, e, face, uv, foot, grow, budget, stop)?;
            // a held chamfer's foot told off the face, and past the cap its edge ends at, does not refuse
            // the trial: the trace and the end there decide. A rim not read is no such answer, and
            // the trial fails owing it
            let cut = by_law
                && i > 0
                && kept.is_some()
                && told_outside(held, uv)
                && caps.past(body, e, on, foot, grow, budget, stop)?;
            if !(held.value || cut) {
                return Ok(Retried {
                    value: None,
                    retried: held.retried.or(asked),
                });
            }
            if i > 0 || by_law {
                continue;
            }
            let (Some(n), Some(uv_box)) = (face.surface().normal(uv, ABOVE), face.uv_box()) else {
                return Ok(not);
            };
            let d = if (c.station.centre() - foot).dot(n.as_vec()) > 0.0 {
                r
            } else {
                -r
            };
            let surface = crate::geom::exact_net(face.surface())
                .map_or_else(|| face.surface().clone(), |(net, _)| net);
            if !offset_unfolded(&surface, d, uv_box, budget, stop)? {
                return Ok(not);
            }
        }
    }
    Ok(Retried {
        value: found.into_iter().next(),
        retried: asked,
    })
}

/// Whether [`on_face`]'s `held` at `uv` tells the contact outside the face: `false` where a rim was not
/// read, or the contact has no place on the surface.
const fn told_outside(held: Retried<bool>, uv: Point2) -> bool {
    !held.value && held.retried.is_none() && uv.x.is_finite() && uv.y.is_finite()
}

/// A flat face's plane: a point on it and its normal out of the solid.
type Cap = (Point3, Vec3);

/// The flat caps an edge ends at, for the feet of its sections: read off the body once, at the first
/// foot told off its face.
#[derive(Default)]
struct EndCaps {
    /// Those of the edge ([`end_caps`]).
    found: Option<BTreeMap<FaceId, Cap>>,
    /// Those that meet a face too, per face asked.
    met: Vec<(FaceId, Vec<Cap>)>,
}

impl EndCaps {
    /// Whether `foot`, told off face `onto`, is outside the plane of a flat cap that edge `e` ends at
    /// and that meets `onto` too. A cap that leans cuts the face beyond shorter than the edge, and
    /// the part ends there.
    ///
    /// This proposes the roll and proves no end. The outside of a plane does not show that the
    /// face's trim ends at that cap beside the foot: a stepped or pierced face may end elsewhere, or
    /// go on. The middle section, asked without this, has its foot on the face, and the rails and
    /// the ends built after it are what refuse a body that does not close there.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, each fin and cap visited a step whether it serves or not.
    // perf: PF9530: only for a foot told off its face; the fins about the edge's two ends once, those
    // round `onto` once, then the caps that meet it for each foot
    #[allow(clippy::too_many_arguments)] // `on_face`'s
    fn past(
        &mut self,
        body: &Brep,
        e: EdgeId,
        onto: FaceId,
        foot: Point3,
        grow: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, PlanError> {
        if self.found.is_none() {
            self.found = Some(end_caps(body, e, budget, stop)?);
        }
        let known = self.met.iter().position(|(f, _)| *f == onto);
        let at = if let Some(at) = known {
            at
        } else {
            let mut left = self.found.clone().unwrap_or_default();
            left.remove(&onto);
            let mut met = Vec::new();
            let uses = body.face(onto).into_iter().flat_map(scx_brep::Face::uses);
            for fin in uses.flat_map(|u| u.edge().fins()) {
                if left.is_empty() {
                    break;
                }
                visit(budget, stop)?;
                met.extend(left.remove(&fin.face));
            }
            self.met.push((onto, met));
            self.met.len() - 1
        };
        for (origin, out) in self.met.get(at).into_iter().flat_map(|(_, caps)| caps) {
            visit(budget, stop)?;
            if (foot - *origin).dot(*out) > grow {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The flat faces round edge `e`'s two ends but its own.
///
/// # Errors
///
/// The budget's and the stop's, each fin visited a step.
fn end_caps(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, Cap>, PlanError> {
    let mut caps = BTreeMap::new();
    let Some(edge) = body.edge(e) else {
        return Ok(caps);
    };
    let stars = edge.ends().into_iter().filter_map(|v| body.vertex(v));
    for fin in stars
        .flat_map(scx_brep::Vertex::edges)
        .flat_map(scx_brep::Edge::fins)
    {
        visit(budget, stop)?;
        if caps.contains_key(&fin.face) || edge.fins().any(|own| own.face == fin.face) {
            continue;
        }
        let Some(face) = body.face(fin.face) else {
            continue;
        };
        if let Surface::Plane(plane) = face.surface() {
            let z = *plane.frame().z();
            let solid = face.shell(FaceSide::Front).region().is_solid();
            let out = if solid { -z } else { z };
            caps.insert(fin.face, (plane.frame().origin(), out));
        }
    }
    Ok(caps)
}

/// The radius no ball is larger than that touches both the flat face the other side of `contact`
/// stays on and face `beyond`, a round the ball rolls inside (`d` its signed offset there), in mm,
/// where the asked ball (`d`'s length) is larger by more than `tolerance`.
///
/// In the section the round is a circle of radius `R` whose centre is `D` under the flat. A ball of
/// `r` that touches the flat has its centre `r` under it, and one that touches the circle from
/// inside has it `R - r` from the circle's centre: together `|D - r| <= R - r`, so with `D <= R`,
/// `r <= (D + R) / 2`. That is half the depth of the round's far point, `D + R` under the flat,
/// where its surface is level with the flat again.
///
/// It is an upper bound for this pair of surfaces and this side of the round: cutting them to their
/// faces only takes balls away. That a ball of that size touches both faces, or builds, is not shown.
///
/// `None`, and no size is told, where the asked ball is within it, or these two faces are not shown
/// to limit the ball so:
/// - the pair is not a plane and a cylinder along it or a ring torus about its normal;
/// - the ball rolls outside the round, or `D > R`;
/// - the far point is not on `beyond`: the ball may roll on past that face's end;
/// - the other side's contact is off its own face;
/// - whether either of the two is on its face is not read ([`Lies::Unread`]), which is neither.
///
/// perf: the closed form first; the faces are read, and paid for, only for a ball larger than it.
///
/// # Errors
///
/// The budget's and the stop's.
#[allow(clippy::too_many_arguments)] // `carried`'s reads and the side asked
fn outgrows(
    body: &Brep,
    e: EdgeId,
    contact: &crate::trace::Contact,
    k: usize,
    beyond: scx_brep::Face<'_>,
    d: f64,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, PlanError> {
    let other = 1 - k;
    let (Some(kept), Some(&at), Some(&foot)) = (
        contact.faces.get(other).and_then(|f| body.face(*f)),
        contact.station.uv().get(other),
        contact.station.feet().get(other),
    ) else {
        return Ok(None);
    };
    let centre = contact.station.centre();
    let Surface::Plane(plane) = kept.surface() else {
        return Ok(None);
    };
    let z = *plane.frame().z();
    // from the flat to the ball
    let down = if (centre - foot).dot(z) > 0.0 { z } else { -z };
    let (middle, radius) = match beyond.surface() {
        Surface::Cylinder(c) if c.frame().z().dot(z).abs() <= ROUNDING => {
            let (o, along) = (c.frame().origin(), *c.frame().z());
            (o + along * (centre - o).dot(along), c.radius().mm())
        }
        Surface::Torus(t) if t.frame().z().cross(z).length() <= ROUNDING => {
            let (o, axis) = (t.frame().origin(), *t.frame().z());
            let out = centre - o;
            let Some(out) = (out - axis * out.dot(axis)).normalized() else {
                return Ok(None);
            };
            (o + *out * t.major().mm(), t.minor().mm())
        }
        _ => return Ok(None),
    };
    let depth = (middle - foot).dot(down);
    let most = 0.5 * (depth + radius);
    if depth > radius || most <= 0.0 || d.abs() <= most + tolerance.mm() {
        return Ok(None);
    }
    let far = middle + down * radius;
    budget.charge(1)?;
    let uv = match beyond.surface().invert(far, None, None, budget, stop) {
        Ok(i) => i.into_foot().at,
        Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(scx_surface::SurfaceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(None),
    };
    // inside the round, the ball is on the side of the far point its centre is
    let inside =
        (beyond.surface().normal(uv, ABOVE)).is_some_and(|n| down.dot(n.as_vec()) * d < 0.0);
    if !inside {
        return Ok(None);
    }
    let tol = tolerance.mm();
    let reach = contact.station.bound() + tol;
    let on = lies_on(body, e, kept, at, foot, reach, budget, stop)? == Lies::On
        && lies_on(body, e, beyond, uv, far, tol, budget, stop)? == Lies::On;
    Ok(on.then_some(most))
}

/// Where a point of a face's surface lies ([`lies_on`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Lies {
    /// Inside the face, or within the reach of one of its edges.
    On,
    /// Outside its region, and every edge was read farther than the reach.
    Off,
    /// Neither is shown.
    Unread,
}

/// [`on_face`] for a caller that states something of the face from the answer, so that what is not
/// read is told as such, and that pays for all it reads: the region, the look at the point in it
/// ([`crate::trace::side_told_within`]) and each edge.
///
/// # Errors
///
/// The budget's and the stop's; an edge of `face`'s loops missing from the body.
#[allow(clippy::too_many_arguments)] // `on_face`'s
fn lies_on(
    body: &Brep,
    e: EdgeId,
    face: scx_brep::Face<'_>,
    uv: Point2,
    foot: Point3,
    grow: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Lies, PlanError> {
    if !(uv.x.is_finite() && uv.y.is_finite()) {
        return Ok(Lies::Unread);
    }
    let side =
        crate::trace::side_told_within(face, uv, budget, stop).map_err(|cause| match cause {
            TraceError::Exhausted(x) => PlanError::Exhausted(x),
            TraceError::Stopped => PlanError::Stopped,
            cause => PlanError::Read { edge: e, cause },
        })?;
    if side == Some(UvSide::Inside) {
        return Ok(Lies::On);
    }
    Ok(match meets_an_edge(body, face, foot, grow, budget, stop)? {
        // no edge is near, but the region did not tell the point outside
        Lies::Off if side != Some(UvSide::Outside) => Lies::Unread,
        told => told,
    })
}

/// Whether one of `face`'s edges passes within `grow` of `foot`: [`Lies::On`] at the first that
/// does, [`Lies::Off`] where all were read and none does, [`Lies::Unread`] where none does and the
/// distance of one could not be read. A collapsed edge is read at its point.
///
/// # Errors
///
/// The budget's and the stop's, each edge a unit and its search's own; an edge of `face`'s loops
/// missing from the body.
fn meets_an_edge(
    body: &Brep,
    face: scx_brep::Face<'_>,
    foot: Point3,
    grow: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Lies, PlanError> {
    let mut told = Lies::Off;
    for x in face.uses().map(|u| u.edge().id()) {
        #[cfg(test)]
        crate::trace::sets_the_stop(stop, budget.used());
        visit(budget, stop)?;
        let (curve, [a, z]) = match curve_of(body, x) {
            Ok(c) => c,
            // a collapsed edge is its point
            Err(TraceError::Collapsed { .. }) => {
                let Some(edge) = body.edge(x) else {
                    continue;
                };
                if (edge.start().point() - foot).length() <= grow {
                    return Ok(Lies::On);
                }
                continue;
            }
            Err(cause) => return Err(PlanError::Read { edge: x, cause }),
        };
        let near = match Extent1d::new(a, z) {
            Some(over) => crate::foot::near_edge(curve, over, foot, grow, budget, stop)?,
            None => None,
        };
        match near {
            Some(true) => return Ok(Lies::On),
            Some(false) => {}
            // another edge holding the point still decides it on
            None => told = Lies::Unread,
        }
    }
    Ok(told)
}

/// One step of a search: the stop asked, and a unit charged.
fn visit(budget: &mut Budget, stop: &Stop) -> Result<(), PlanError> {
    stop.check()?;
    budget.charge(1)?;
    Ok(())
}

/// Whether `a` and `b` are planes that are not parallel: every edge between them is sharp,
/// decided from their normals without reading the edge ([`character`]'s rule reads
/// `|n0 x n1|` there, the cross of the unit normals, against `chain::ROUNDING`; twice that
/// here, so an edge tangent off the planes' line by up to sixty degrees still reads sharp).
/// A box's side edges at the asked edge's ends are so passed over (row `PF1495`).
fn planes_apart(a: &Surface, b: Option<&Surface>) -> bool {
    let (Surface::Plane(p), Some(Surface::Plane(q))) = (a, b) else {
        return false;
    };
    p.frame().z().cross(*q.frame().z()).length() >= 2.0 * crate::chain::ROUNDING
}

/// Row `PF1157`: whether the contact (foot `k` of `contact`, on `face`) is off `face` at every
/// section along edge `e` (the pin's `sides_wholly_off`): `Some(sampled)` where it is, `None`
/// where not. Only then does the whole length roll; part way along, the trace starts where the
/// feet are on their faces and swaps the support where the rail crosses `T`
/// (`trace::rolls_across`, the roll-on pieces: the pin's recovery). A prismatic pair proves it
/// in closed form (the pin's lone-straight closed form, `tangent_rollover_supports`), and a
/// revolved pair the same way about its axis (the pin samples it); elsewhere the pin's
/// sections decide it, sampled ([`off_all_along`]).
///
/// # Errors
///
/// The budget's and the stop's.
#[allow(clippy::too_many_arguments)] // `decide`'s reads, the contact and the face
fn wholly_off(
    body: &Brep,
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    contact: &crate::trace::Contact,
    k: usize,
    face: scx_brep::Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<bool>>, PlanError> {
    let proved = match prismatic_off(body, e, contact, k, face, tolerance, budget, stop)? {
        Some(off) => Some(off),
        None => revolved_off(body, e, contact, k, face, tolerance, budget, stop)?,
    };
    if let Some(off) = proved {
        return Ok(Retried::clean(off.then_some(false)));
    }
    let along = off_all_along(body, e, size, section, tolerance, face.id(), budget, stop)?;
    Ok(Retried {
        value: along.value.then_some(true),
        retried: along.retried,
    })
}

/// Whether the ball of radius `r` rolled along edge `e` has its contact on face `f`'s surface
/// off `f` at every section along the edge: the middle's ([`crate::trace::contacts_at`]) off
/// `f`, then the rest as [`wholly_off`] reads them (closed form where the faces are prismatic
/// or revolved, else the pin's sections, [`ROLL_BASIS`]). One side of the pin's
/// `sides_wholly_off`, as `rolled_end_unbuilt` asks it ([`crate::rolled_end`]). A middle
/// section not solved is not off and owes [`Owed::PinRetry`] (the pin's sections stop at a
/// section they cannot solve, RD11).
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn off_whole_length(
    body: &Brep,
    e: EdgeId,
    r: f64,
    f: FaceId,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let read_err = |cause: TraceError| match cause {
        TraceError::Exhausted(x) => PlanError::Exhausted(x),
        TraceError::Stopped => PlanError::Stopped,
        cause => PlanError::Read { edge: e, cause },
    };
    let size = Size::Radius(Length::from_mm(r));
    let section = Section::Circle;
    let mut middle = At::None;
    let asked = crate::trace::contacts_at(
        body,
        e,
        &size,
        section,
        tolerance,
        &[None],
        budget,
        stop,
        |at| {
            middle = at;
            false
        },
    )
    .map_err(read_err)?;
    let contact = match middle {
        At::Contact(c) => *c,
        At::None => return Ok(Retried::clean(false)),
        At::Unsolved => {
            return Ok(Retried {
                value: false,
                retried: Some(Owed::PinRetry),
            });
        }
    };
    let (Some(k), Some(face)) = (contact.faces.iter().position(|g| *g == f), body.face(f)) else {
        return Ok(Retried::clean(false));
    };
    let Some(&uv) = contact.station.uv().get(k) else {
        return Ok(Retried::clean(false));
    };
    if crate::trace::side_on(face, uv, None).map_err(read_err)? != UvSide::Outside {
        return Ok(Retried {
            value: false,
            retried: asked,
        });
    }
    let off = wholly_off(
        body, e, &size, section, tolerance, &contact, k, face, budget, stop,
    )?;
    Ok(Retried {
        value: off.value.is_some(),
        retried: asked.or(off.retried),
    })
}

/// Whether the faces beyond carry the ball rolled on them on the sides `rolled` names, at
/// every one of the pin's sections along the edge (the ends and [`SAMPLES`] - 1 points
/// between): each section solved on `contact`'s blend with each such side's support on its
/// face beyond's surface (its side turned where the two faces' material lies on opposite
/// sides of their surfaces; the pin's `roll_solver_surface`), the middle's seeded on that
/// surface at its point nearest `contact`'s centre and each next one from the one before (the
/// pin's `sections`), and each such side's contact lies on that face ([`on_face`]). A trial
/// step that fails (a section not solved, no seed or blend on the face beyond, a contact the
/// face cannot be read against) is not carried and owes [`Owed::PinRetry`]: the pin's own
/// swallow, `carried` wrapping `carried_rolled` in `probe` (`tangent_rollover.rs`), which reads
/// any failure of the trial as not carried. The pin's `carried` and
/// `carried_rolled`; the fold of the face beyond's offset is [`offset_unfolded`], asked by
/// [`decide`]. That the contact stays on the face between the sections is sampled
/// ([`ROLL_BASIS`]), as for [`off_all_along`].
///
/// perf: up to [`SAMPLES`] + 1 station solves per candidate tried, as the pin's trial does;
/// asked only for a side off its face at the middle whose candidate passes the fold and
/// wholly-off tests (row `PF1495`).
///
/// # Errors
///
/// The budget's and the stop's.
fn carried(
    body: &Brep,
    contact: &crate::trace::Contact,
    tolerance: Length,
    rolled: &[RolledOver],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let not = Retried::clean(false);
    // a step of the trial failed: not carried, the pin's `probe` swallowing the failure of
    // `carried_rolled` (its `carried`), so the answer owes PinRetry
    let failed = Retried {
        value: false,
        retried: Some(Owed::PinRetry),
    };
    let Some(&RolledOver { edge: e, .. }) = rolled.first() else {
        return Ok(not);
    };
    let Ok((_, [a, z])) = curve_of(body, e) else {
        return Ok(failed);
    };
    let solid_front = |x: scx_brep::Face<'_>| x.shell(FaceSide::Front).region().is_solid();
    let mut supports = contact.blend.supports().clone();
    let mut seeds = contact.station.uv();
    // each rolled side's place among the station's feet, and its face beyond
    let mut sides = Vec::with_capacity(rolled.len());
    for side in rolled {
        let (Some(k), Some(off), Some(beyond)) = (
            contact.faces.iter().position(|g| *g == side.off),
            body.face(side.off),
            body.face(side.onto),
        ) else {
            return Ok(not);
        };
        let (Some(support), Some(seed)) = (supports.get_mut(k), seeds.get_mut(k)) else {
            return Ok(not);
        };
        let surface = crate::geom::exact_net(beyond.surface())
            .map_or_else(|| beyond.surface().clone(), |(net, _)| net);
        budget.charge(1)?;
        *seed = match surface.invert(contact.station.centre(), None, None, budget, stop) {
            Ok(i) => i.into_foot().at,
            Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
            Err(scx_surface::SurfaceError::Stopped) => return Err(PlanError::Stopped),
            // no seed on the face beyond: the trial fails, which the pin's `probe` swallows
            Err(_) => return Ok(failed),
        };
        let turned = match (solid_front(off) != solid_front(beyond), support.side()) {
            (false, s) => s,
            (true, Side::Front) => Side::Back,
            (true, Side::Back) => Side::Front,
        };
        let Some(rail) = crate::closed::constant2(*seed) else {
            return Ok(not);
        };
        *support = Support::new(Arc::new(surface), turned, rail);
        sides.push((k, beyond));
    }
    let Ok(blend) = Blend::new(
        supports,
        contact.blend.spine().clone(),
        contact.blend.size().clone(),
        contact.blend.section(),
    ) else {
        // the blend rolled on the faces beyond not made: the trial fails (the pin's
        // `roll_solver_surface` erring inside `probe`)
        return Ok(failed);
    };
    let tol = tolerance.mm();
    let on = |station: &Station, budget: &mut Budget| -> Result<Retried<bool>, PlanError> {
        for &(k, face) in &sides {
            let (Some(&uv), Some(&foot)) = (station.uv().get(k), station.feet().get(k)) else {
                return Ok(not);
            };
            let held = on_face(body, e, face, uv, foot, station.bound() + tol, budget, stop)?;
            if !held.value {
                return Ok(held);
            }
        }
        Ok(Retried::clean(true))
    };
    // a section not solved is not carried: the pin's own swallow (`ball_section_at` finding
    // none in its trial, RD11), so the answer owes PinRetry
    let unsolved = failed;
    budget.charge(1)?;
    let Ok(middle) = blend.station_from(contact.station.t(), seeds) else {
        return Ok(unsolved);
    };
    let held = on(&middle, budget)?;
    if !held.value {
        return Ok(held);
    }
    // the sections either way from the middle, each solved from the one before
    let ts: Vec<f64> = (0..=SAMPLES)
        .filter(|&i| 2 * i != SAMPLES)
        .map(|i| a + (z - a) * f64::from(i) / f64::from(SAMPLES))
        .collect();
    let (low, high) = ts.split_at(ts.len() / 2);
    for run in [high.to_vec(), low.iter().rev().copied().collect::<Vec<_>>()] {
        let mut seed = middle.uv();
        for t in run {
            budget.charge(1)?;
            if stop.check().is_err() {
                return Err(PlanError::Stopped);
            }
            let Ok(station) = blend.station_from(t, seed) else {
                return Ok(unsolved);
            };
            let held = on(&station, budget)?;
            if !held.value {
                return Ok(held);
            }
            seed = station.uv();
        }
    }
    Ok(Retried::clean(true))
}

/// Whether a contact at `uv` (its point `foot`) of `face`'s surface lies on `face`: inside its
/// region, near its boundary ([`UvSide::Near`], where the region's enclosures cannot tell: on
/// the boundary, which the pin's `classify` reads as on, not `off`), or within `grow` (the
/// station's certified bound and the tolerance) of one of its edges, as the pin classifies a
/// point within its tolerance (`classify`, where a point on the boundary is not off).
///
/// A `uv` that is not finite is no contact: not on (the pin's `is_ball_at` reads a section
/// whose miss is not a number as not the ball, so nothing is carried). An edge whose distance
/// cannot be read (its curve's foot refused) makes the answer not on, owing
/// [`Owed::PinRetry`]: the pin's `classify` erring there fails `carried_rolled`, which
/// `carried`'s `probe` swallows as not carried. A collapsed edge is read at its point.
///
/// # Errors
///
/// The budget's and the stop's; an edge of `face`'s loops missing from the body.
#[allow(clippy::too_many_arguments)] // the station's reads, and the asked edge for errors
fn on_face(
    body: &Brep,
    e: EdgeId,
    face: scx_brep::Face<'_>,
    uv: Point2,
    foot: Point3,
    grow: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    if !(uv.x.is_finite() && uv.y.is_finite()) {
        return Ok(Retried::clean(false));
    }
    // finite, so the region is asked (`side_on` refuses only a uv that is not)
    match crate::trace::side_on(face, uv, None) {
        Ok(UvSide::Outside) => {}
        Ok(UvSide::Inside | UvSide::Near) => return Ok(Retried::clean(true)),
        Err(cause) => {
            return Err(match cause {
                TraceError::Exhausted(x) => PlanError::Exhausted(x),
                TraceError::Stopped => PlanError::Stopped,
                cause => PlanError::Read { edge: e, cause },
            });
        }
    }
    Ok(match meets_an_edge(body, face, foot, grow, budget, stop)? {
        Lies::On => Retried::clean(true),
        Lies::Off => Retried::clean(false),
        // the edge's distance not read: the pin's `classify` errs, and its `probe` reads the trial
        // as not carried
        Lies::Unread => Retried {
            value: false,
            retried: Some(Owed::PinRetry),
        },
    })
}

/// The intervals the edge is cut into to tell where the ball's contacts lie, its section
/// solved at each cut, the edge's ends among them: the pin's `SAMPLES`.
const SAMPLES: u32 = 16;

/// The basis of [`off_all_along`]'s answer (a side [`prismatic_off`] does not decide): the
/// pin's sections at the cuts of [`SAMPLES`], which a contact back on the face between two
/// cuts escapes. Such a side is then traced on
/// the face beyond where it leaves it, and the leaves refuse it: a wrong answer is a
/// refusal, never a wrong body.
pub const ROLL_BASIS: Basis = Basis::Sampled {
    owed: Owed::RollSections,
};

/// Whether the ball's contact on face `f`'s surface lies off `f` at every section of edge `e`
/// at the cuts of [`SAMPLES`] but the middle, which [`decide`] read (the pin's
/// `sides_wholly_off`). A section not on `f`'s surface, or decided to have none, is not off,
/// and one such decides the answer however the others read; a section not solved, where every
/// other is off, is not off either and owes [`Owed::PinRetry`] (the pin's own swallow). The
/// sections only propose the roll: the certified trace on the face beyond and its leaves
/// prove the rail on that face, as at the middle. That the contact is off `f` between the
/// sections is sampled ([`ROLL_BASIS`]).
///
/// # Errors
///
/// The budget's and the stop's.
#[allow(clippy::too_many_arguments)] // `decide`'s reads, and the face
fn off_all_along(
    body: &Brep,
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let read_err = |cause: TraceError| match cause {
        TraceError::Exhausted(x) => PlanError::Exhausted(x),
        TraceError::Stopped => PlanError::Stopped,
        cause => PlanError::Read { edge: e, cause },
    };
    let (Some(face), Ok((_, [a, z]))) = (body.face(f), curve_of(body, e)) else {
        return Ok(Retried::clean(false));
    };
    let at: Vec<Option<f64>> = (0..=SAMPLES)
        .filter(|&i| 2 * i != SAMPLES)
        .map(|i| Some(a + (z - a) * f64::from(i) / f64::from(SAMPLES)))
        .collect();
    let mut off = true;
    let mut unsolved = false;
    let mut failed = None;
    let asked =
        crate::trace::contacts_at(body, e, size, section, tolerance, &at, budget, stop, |c| {
            let c = match c {
                At::Contact(c) => *c,
                // not solved: the rest are still asked, as one section on `f` decides the
                // answer whatever this one would have been
                At::Unsolved => {
                    unsolved = true;
                    return true;
                }
                At::None => {
                    off = false;
                    return false;
                }
            };
            let uv = c
                .faces
                .iter()
                .position(|g| *g == f)
                .and_then(|k| c.station.uv().get(k).copied());
            off = match uv.map(|uv| crate::trace::side_on(face, uv, None)) {
                Some(Ok(side)) => side == UvSide::Outside,
                Some(Err(cause)) => {
                    failed = Some(cause);
                    false
                }
                None => false,
            };
            off
        })
        .map_err(read_err)?;
    if let Some(cause) = failed {
        return Err(read_err(cause));
    }
    // off at every section solved, but one not solved: the pin's sections stop there and roll
    // nothing (`sides_wholly_off`, its `ball_section_at` finding none, RD11)
    if off && unsolved {
        return Ok(Retried {
            value: false,
            retried: Some(Owed::PinRetry),
        });
    }
    Ok(Retried {
        value: off,
        retried: asked,
    })
}

/// Whether the ball's contact on face `face`'s surface (foot `k` of `contact`, the section
/// at the middle of edge `e`) lies off `face` along the whole edge, proved in closed form
/// where the two faces' surfaces are prismatic along one direction `g`
/// ([`prismatic_direction`]): two planes, a plane and a cylinder whose axis it holds, or two
/// cylinders on parallel axes. The section is then the same at every point of the edge, so
/// the contact at each is the middle's moved along `g` (the pin's lone-straight closed form,
/// `tangent_rollover_supports`, whose one section decides the whole edge). Its foot runs a
/// straight segment in the face's uv ([`uv_rate`]: the plane's and the cylinder's `uv` are
/// both lengths), from the section through one end of the edge to the section through the
/// other. Covered by boxes grown by the station's certified bound and the resolution, each
/// is proved against the face's region ([`crate::trace::cell_on`]): `Some(true)` where every
/// box is outside, `Some(false)` where one is inside (the ball touches the face there).
/// A box near the boundary is halved, down to the spacing of the pin's [`SAMPLES`]
/// sections; there the box about the piece's middle point decides `Some(false)` where it is
/// inside (one contact on the face is enough), else the piece stays undecided. An
/// undecided piece and no inside one, or another pair or an edge not along `g`, give `None`:
/// the sections decide ([`off_all_along`]).
///
/// # Errors
///
/// The budget's and the stop's.
#[allow(clippy::too_many_arguments)] // `decide`'s reads, the contact and the face
fn prismatic_off(
    body: &Brep,
    e: EdgeId,
    contact: &crate::trace::Contact,
    k: usize,
    face: scx_brep::Face<'_>,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, PlanError> {
    let [a, b] = contact
        .faces
        .map(|f| body.face(f).map(scx_brep::Face::surface));
    let Some(g) = a.zip(b).and_then(|(a, b)| prismatic_direction(a, b)) else {
        return Ok(None);
    };
    let (Some(edge), Some(w), Some(&uv)) = (
        body.edge(e),
        uv_rate(face.surface(), g),
        contact.station.uv().get(k),
    ) else {
        return Ok(None);
    };
    let ends = [edge.start().point(), edge.end().point()];
    let res = tolerance.mm();
    // the edge runs along `g`: its ends lie within the resolution of one line along `g`
    let [p0, p1] = ends;
    if (p1 - p0).cross(g).length() > res {
        return Ok(None);
    }
    let centre = contact.station.centre();
    let [t0, t1] = ends.map(|p| (p - centre).dot(g));
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    let shortest = (hi - lo) / f64::from(SAMPLES);
    if shortest.is_nan() || shortest <= 0.0 {
        return Ok(None);
    }
    let grow = contact.station.bound() + res;
    off_over(
        face,
        vec![(lo, hi)],
        shortest,
        |s, t, cells| {
            let (p, q) = (uv + w * s, uv + w * t);
            Extent2d::from_bounds(
                p.x.min(q.x) - grow,
                p.y.min(q.y) - grow,
                p.x.max(q.x) + grow,
                p.y.max(q.y) + grow,
            )
            .map(|cell| cells.push(cell))
        },
        budget,
        stop,
    )
}

/// Whether a contact's foot is off `face` all along a run of the asked edge, proved on boxes
/// ([`prismatic_off`], [`revolved_off`]): `cover(s, t, cells)` pushes boxes of the face's uv
/// that together hold the foot's run from place `s` to place `t` of the edge (`s <= t`;
/// `None` where it cannot). The run starts as `pieces`. Each piece is proved against the
/// face's region ([`cells_on`]): `Some(true)` where every piece is outside, `Some(false)`
/// where one is inside (the ball touches the face there). A piece near the boundary is
/// halved, down to `shortest` (the spacing of the pin's [`SAMPLES`] sections); there the box
/// about the piece's middle point decides `Some(false)` where it is inside (one contact on
/// the face is enough), else the piece stays undecided. An undecided piece and no inside
/// one, or a run `cover` cannot hold, give `None`: the sections decide ([`off_all_along`]).
///
/// # Errors
///
/// The budget's and the stop's.
fn off_over(
    face: scx_brep::Face<'_>,
    mut pieces: Vec<(f64, f64)>,
    shortest: f64,
    mut cover: impl FnMut(f64, f64, &mut Vec<Extent2d>) -> Option<()>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, PlanError> {
    let mut cells = Vec::new();
    let mut undecided = false;
    while let Some((s, t)) = pieces.pop() {
        budget.charge(1)?;
        stop.check()?;
        cells.clear();
        if cover(s, t, &mut cells).is_none() {
            return Ok(None);
        }
        match cells_on(face, &cells) {
            UvSide::Outside => {}
            UvSide::Inside => return Ok(Some(false)),
            UvSide::Near => {
                if t - s <= shortest {
                    // one contact proved on the face is enough for "not off all along": a
                    // piece beside the face's boundary (its side edges at the edge's ends,
                    // or a partial roll's crossing) still decides by its middle's box
                    let m = 0.5 * (s + t);
                    cells.clear();
                    if cover(m, m, &mut cells).is_none() {
                        return Ok(None);
                    }
                    if cells_on(face, &cells) == UvSide::Inside {
                        return Ok(Some(false));
                    }
                    undecided = true;
                    continue;
                }
                let m = 0.5 * (s + t);
                pieces.push((s, m));
                pieces.push((m, t));
            }
        }
    }
    Ok((!undecided).then_some(true))
}

/// Where boxes `cells` of `face`'s uv lie together against its region
/// ([`crate::trace::cell_on`]): outside where all are, inside where all are (they hold one
/// run, so one of them holds a point of it), else near.
fn cells_on(face: scx_brep::Face<'_>, cells: &[Extent2d]) -> UvSide {
    let mut sides = cells.iter().map(|&c| crate::trace::cell_on(face, c));
    let Some(first) = sides.next() else {
        return UvSide::Near;
    };
    if sides.all(|x| x == first) {
        first
    } else {
        UvSide::Near
    }
}

/// [`prismatic_off`] for a revolved pair: a plane square to a cylinder's axis, whose edge is
/// an arc of the circle where the plane cuts the cylinder, the side rolling off the cylinder
/// (a band of it left by a round beyond, rows `PF80`, `PF1157`). Both surfaces turn into
/// themselves about the axis, so the section at each point of the edge is the middle's
/// turned about the axis to that point, and the contact's foot on the cylinder keeps its `v`
/// while its angle runs from the section through one end of the edge to the section through
/// the other. The pin has no closed form here (its lone-straight one,
/// `tangent_rollover_supports`, is for straight edges only) and reads its sections
/// (`sides_wholly_off`); scx proves it as [`prismatic_off`] does, on boxes of the foot's run
/// ([`off_over`]): the cylinder's `u` is its parameter of the angle ([`Arcs::parameter`],
/// increasing with the angle), so a piece of the turn between angles `s` and `t` is the box
/// from `u(s)` to `u(t)`, the angles widened by the station's certified bound and the
/// resolution over the radius and `v` grown by them, cut where a whole period from the
/// face's uv box falls inside it, so each part is read in one copy of the period.
///
/// A side rolling off the plane runs a circle about the axis, which boxes square to the
/// plane's uv cover only coarsely: where no edge of the plane's face comes near that circle,
/// [`plane_turned_off`] decides it from the foot alone.
///
/// `None` for another pair, an edge or a contact off the circle, or a plane side
/// [`plane_turned_off`] leaves to the sections.
///
/// # Errors
///
/// The budget's and the stop's, and those of the edge's curve.
#[allow(clippy::too_many_arguments)] // `decide`'s reads, the contact and the face
fn revolved_off(
    body: &Brep,
    e: EdgeId,
    contact: &crate::trace::Contact,
    k: usize,
    face: scx_brep::Face<'_>,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, PlanError> {
    use core::f64::consts::{FRAC_PI_2, TAU};
    let [a, b] = contact
        .faces
        .map(|f| body.face(f).map(scx_brep::Face::surface));
    let Some(cylinder) = a.zip(b).and_then(|(a, b)| revolved_axis(a, b)) else {
        return Ok(None);
    };
    let (Some(edge), Some(&uv)) = (body.edge(e), contact.station.uv().get(k)) else {
        return Ok(None);
    };
    let res = tolerance.mm();
    let frame = cylinder.frame();
    let (o, x, y) = (frame.origin(), *frame.x(), *frame.y());
    let radius = cylinder.radius().mm();
    // a point's distance from the axis and its angle about it, from the frame's `x`
    let local = |p: Point3| {
        let d = p - o;
        let (px, py) = (d.dot(x), d.dot(y));
        (fmath::hypot(px, py), fmath::atan2(py, px))
    };
    let period = TAU * radius;
    let arcs = Arcs::turn(period);
    let (curve, [ca, cz]) = curve_of(body, e).map_err(|cause| match cause {
        TraceError::Exhausted(x) => PlanError::Exhausted(x),
        TraceError::Stopped => PlanError::Stopped,
        cause => PlanError::Read { edge: e, cause },
    })?;
    let ends = [edge.start().point(), edge.end().point()];
    let middle = curve.point(0.5 * (ca + cz));
    // the edge lies on the circle of the cylinder's radius
    if [ends[0], ends[1], middle]
        .iter()
        .any(|&p| (local(p).0 - radius).abs() > res)
    {
        return Ok(None);
    }
    let grow = contact.station.bound() + res;
    match face.surface() {
        Surface::Plane(_) => {
            return Ok(plane_turned_off(
                face,
                face.surface().point(uv),
                uv,
                grow,
                o,
                *frame.z(),
            ));
        }
        Surface::Cylinder(own) if own == cylinder => {}
        _ => return Ok(None),
    }
    // the foot's angle, the section's: its `u` read back
    let am = arcs.angle(uv.x);
    // the edge's turn about the axis, as angles from the contact's: the way round from its
    // start to its end that holds its middle (a closed edge, the whole turn)
    let wrap = |t: f64| t.rem_euclid(TAU);
    let [a0, a1, a_mid] = [ends[0], ends[1], middle].map(|p| local(p).1);
    let (lo, hi) = if edge.start().id() == edge.end().id() {
        let d = wrap(am - a0);
        (-d, TAU - d)
    } else {
        let span = wrap(a1 - a0);
        let (from, span) = if wrap(a_mid - a0) <= span {
            (a0, span)
        } else {
            (a1, TAU - span)
        };
        let d = wrap(am - from);
        (-d, span - d)
    };
    let shortest = (hi - lo) / f64::from(SAMPLES);
    if shortest.is_nan() || shortest <= 0.0 || lo > 0.0 || hi < 0.0 {
        return Ok(None);
    }
    // pieces of at most a quarter turn, as the pin's sections are spaced along the edge
    let n = ((hi - lo) / FRAC_PI_2).ceil().max(1.0);
    let step = (hi - lo) / n;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // at most 4
    let pieces: Vec<(f64, f64)> = (0..n as u32)
        .map(|i| {
            let i = f64::from(i);
            (
                lo + step * i,
                if i + 1.0 >= n {
                    hi
                } else {
                    lo + step * (i + 1.0)
                },
            )
        })
        .collect();
    let v = uv.y;
    let widen = grow / radius;
    let window = face.uv_box().map(|w| w.x_min());
    off_over(
        face,
        pieces,
        shortest,
        |s, t, cells| {
            let u0 = arcs.parameter(am + s - widen);
            let u1 = arcs.parameter(am + t + widen);
            let (v0, v1) = (v - grow, v + grow);
            // cut where a whole period from the face's uv box falls inside
            let mut from = u0;
            if let Some(w) = window {
                let mut j = ((u0 - w) / period).floor() + 1.0;
                let mut cut = w + j * period;
                while cut < u1 {
                    cells.push(Extent2d::from_bounds(from, v0, cut, v1)?);
                    from = cut;
                    j += 1.0;
                    cut = w + j * period;
                }
            }
            cells.push(Extent2d::from_bounds(from, v0, u1, v1)?);
            Some(())
        },
        budget,
        stop,
    )
}

/// [`revolved_off`]'s side rolling off the plane: the foot at `foot` (`uv` on `face`'s
/// plane) turns about the axis through `o` along `axis` with the section, so it runs on the
/// circle about the axis through `foot`, of radius `rho`. Where no edge of the face's loops
/// comes within `grow` (the station's certified bound and the resolution) of that circle,
/// the whole circle lies on one side of the face, the side of the foot's box. Each edge is
/// held by its distances from the axis, in closed form: a line's from its nearest point to
/// its farther end, a circle's about the axis its radius, another circle's in the plane its
/// centre's distance less and plus its radius, a collapsed edge's its point's. So the foot
/// alone decides the whole turn: `Some(true)` outside, `Some(false)` inside. The pin samples
/// this side as it does the other (`sides_wholly_off`). `None` (the sections decide) for a
/// face with another kind of edge, an edge within `grow` of the circle, or a box beside
/// the boundary.
fn plane_turned_off(
    face: scx_brep::Face<'_>,
    foot: Point3,
    uv: Point2,
    grow: f64,
    o: Point3,
    axis: Vec3,
) -> Option<bool> {
    // a point's offset from the axis, square to it
    let square = |p: Point3| {
        let d = p - o;
        d - axis * d.dot(axis)
    };
    let rho = square(foot).length();
    for u in face.uses() {
        let edge = u.edge();
        let (near, far) = match edge.shape() {
            scx_brep::EdgeShape::Collapsed => {
                let d = square(edge.start().point()).length();
                (d, d)
            }
            scx_brep::EdgeShape::Curve { curve, .. } => match curve {
                scx_curve::Curve::Line(_) => {
                    let (a, b) = (square(edge.start().point()), square(edge.end().point()));
                    let ab = b - a;
                    let len2 = ab.dot(ab);
                    let s = if len2 > 0.0 {
                        (-a.dot(ab) / len2).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    ((a + ab * s).length(), a.length().max(b.length()))
                }
                scx_curve::Curve::Circle(c) => {
                    if c.frame().z().cross(axis).length() > ROUNDING {
                        return None;
                    }
                    let (d, r) = (square(c.frame().origin()).length(), c.radius().mm());
                    // the circle's points lie |d - r| to d + r from the axis: a circle about
                    // the axis (d = 0) is r from it all round (row PF1919: not 0, which read
                    // every coaxial ring's foot as near its rim and left it to the sections)
                    ((d - r).abs(), d + r)
                }
                _ => return None,
            },
        };
        if near - grow <= rho && rho <= far + grow {
            return None;
        }
    }
    let cell = Extent2d::from_bounds(uv.x - grow, uv.y - grow, uv.x + grow, uv.y + grow)?;
    match crate::trace::cell_on(face, cell) {
        UvSide::Outside => Some(true),
        UvSide::Inside => Some(false),
        UvSide::Near => None,
    }
}

/// The cylinder of a revolved pair ([`revolved_off`]): a plane and a cylinder whose axis is
/// along the plane's normal, within rounding ([`ROUNDING`]: the sine of the angle between
/// them). `None` for any other pair.
fn revolved_axis<'s>(a: &'s Surface, b: &'s Surface) -> Option<&'s scx_surface::Cylinder> {
    match (a, b) {
        (Surface::Plane(p), Surface::Cylinder(c)) | (Surface::Cylinder(c), Surface::Plane(p)) => {
            (p.frame().z().cross(*c.frame().z()).length() <= ROUNDING).then_some(c)
        }
        _ => None,
    }
}

/// The direction surfaces `a` and `b` are both prismatic along, unit: the planes' meeting
/// for two planes, the axis for a plane holding a cylinder's axis direction or for two
/// cylinders on parallel axes. Parallel within rounding: the sine of the angle, or the
/// plane normal's component along the axis, at most four ulps of one ([`ROUNDING`]).
/// `None` for any other pair.
pub(crate) fn prismatic_direction(a: &Surface, b: &Surface) -> Option<Vec3> {
    let axis = |c: &scx_surface::Cylinder| -> Vec3 { *c.frame().z() };
    match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            Some(*(*p.frame().z()).cross(*q.frame().z()).normalized()?)
        }
        (Surface::Plane(p), Surface::Cylinder(c)) | (Surface::Cylinder(c), Surface::Plane(p)) => {
            let g = axis(c);
            (p.frame().z().dot(g).abs() <= ROUNDING).then_some(g)
        }
        (Surface::Cylinder(c), Surface::Cylinder(d)) => {
            let g = axis(c);
            (g.cross(axis(d)).length() <= ROUNDING).then_some(g)
        }
        _ => None,
    }
}

/// Four ulps of one: how far from parallel two unit directions read from their frames may be
/// and still be the same direction ([`prismatic_direction`]).
const ROUNDING: f64 = 4.0 * f64::EPSILON;

/// How the `uv` of a point of `surface` moves as the point moves a unit along `g`, where
/// that is the same everywhere: a plane holding `g` (its frame's axes dotted with `g`), or a
/// cylinder along `g` (no turn, the axis's own sense along `g`). `None` for another surface.
fn uv_rate(surface: &Surface, g: Vec3) -> Option<scx_num::vector2d::Vec2> {
    match surface {
        Surface::Plane(p) => {
            let f = p.frame();
            (f.z().dot(g).abs() <= ROUNDING)
                .then(|| scx_num::vector2d::Vec2::new(f.x().dot(g), f.y().dot(g)))
        }
        Surface::Cylinder(c) => {
            let z = *c.frame().z() * c.sense().sign();
            (z.cross(g).length() <= ROUNDING).then(|| scx_num::vector2d::Vec2::new(0.0, z.dot(g)))
        }
        _ => None,
    }
}

/// Both directions read from above a knot line.
const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// The most boxes [`offset_unfolded`] encloses for one face: the pin's `FOLD_BOXES`.
const FOLD_BOXES: usize = 131_072;

/// The most times one of [`offset_unfolded`]'s boxes is halved: the pin's `FOLD_DEPTH`.
const FOLD_DEPTH: u32 = 32;

/// Whether the offset of `surface` by `d` along its normal `S_u x S_v` is proved regular and
/// not inside out at every point of `uv` (the pin's `nurb_offset_unfolded`): both factors
/// `1 - k_i d` positive, `k_i` the principal curvatures along that normal, which holds at a
/// point exactly where `A = X I - d II'` is positive definite (`X = |S_u x S_v|`, `II'` the
/// second partials dotted with `S_u x S_v`): `A11 > 0` and `det A > 0`. Both are proved on
/// boxes by interval arithmetic over the patch's enclosed jets, each box within one
/// polynomial piece of a NURBS surface (cut first at the knot lines inside it), so no point
/// is sampled and no sign is carried across a knot. A box neither proved nor refused is
/// halved across `u` or `v`, whichever leaves its halves nearer to proved; a box where
/// `A11` or `det A` is proved negative refuses. Past [`FOLD_BOXES`] boxes or
/// [`FOLD_DEPTH`] halvings nothing is proved. The pin turns an analytic surface into its
/// NURBS form first; here its own closed-form jets are enclosed.
///
/// A sphere is decided in closed form instead (row `PF2041`, beyond the pin): its offset
/// along `S_u x S_v`, which is outward times its sense, is the concentric sphere of radius
/// `r + d s`, regular and not inside out at every point, poles included, exactly where that
/// is positive. The interval proof can never settle a box at a pole, where `S_u x S_v`
/// vanishes though the sphere is smooth, so a face holding one (a rounded block's corner
/// patch) was read folded. The pin's NURBS form has the same degenerate pole and refuses.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn offset_unfolded(
    surface: &Surface,
    d: f64,
    uv: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    if !d.is_finite() {
        return Ok(false);
    }
    if let Surface::Sphere(sp) = surface {
        return Ok(sp.radius().mm() + d * sp.sense().sign() > 0.0);
    }
    interval_unfolded(surface, d, uv, budget, stop)
}

/// [`offset_unfolded`]'s interval proof over `uv`, for any surface with enclosed jets.
fn interval_unfolded(
    surface: &Surface,
    d: f64,
    uv: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let (u0, u1, v0, v1) = (uv.x_min(), uv.x_max(), uv.y_min(), uv.y_max());
    if !(u0 < u1 && v0 < v1) {
        return Ok(false);
    }
    // the box cut at the knot lines and arc breaks inside it: each cell on one formula (the
    // pin cuts its NURBS form at the knots, which are an analytic kind's arc breaks)
    let cuts = |axis: ParamAxis, lo: f64, hi: f64| -> Option<Vec<f64>> {
        let mut at = vec![lo];
        for x in surface.piece_breaks(axis, lo, hi)? {
            if at.last() != Some(&x) {
                at.push(x);
            }
        }
        at.push(hi);
        Some(at)
    };
    let (Some(us), Some(vs)) = (cuts(ParamAxis::U, u0, u1), cuts(ParamAxis::V, v0, v1)) else {
        return Ok(false);
    };
    let mut examined = 0usize;
    let mut stack: Vec<([f64; 4], u32, Open)> = Vec::new();
    for (&a, &b) in us.iter().zip(us.iter().skip(1)) {
        for (&c, &e) in vs.iter().zip(vs.iter().skip(1)) {
            examined += 1;
            if examined > FOLD_BOXES {
                return Ok(false);
            }
            budget.charge(1)?;
            stop.check()?;
            let cell = [a, b, c, e];
            match unfolded_on(surface, d, cell) {
                Unfolded::Proved => {}
                Unfolded::Refused => return Ok(false),
                Unfolded::Open(open) => stack.push((cell, 0, open)),
            }
        }
    }
    while let Some((cell, depth, open)) = stack.pop() {
        if depth >= FOLD_DEPTH {
            return Ok(false);
        }
        stop.check()?;
        let [a, b, c, e] = cell;
        let (mu, mv) = (0.5 * (a + b), 0.5 * (c + e));
        let mut best: Option<((f64, f64), Halves)> = None;
        let across = [
            ([[a, mu, c, e], [mu, b, c, e]], open.u_extent),
            ([[a, b, c, mv], [a, b, mv, e]], open.v_extent),
        ];
        for (halves, extent) in across {
            examined += 2;
            if examined > FOLD_BOXES {
                return Ok(false);
            }
            budget.charge(2)?;
            let judged = halves.map(|half| (half, unfolded_on(surface, d, half)));
            let mut least = f64::INFINITY;
            for (_, verdict) in &judged {
                match verdict {
                    Unfolded::Proved => {}
                    Unfolded::Refused => return Ok(false),
                    Unfolded::Open(o) => least = least.min(o.score),
                }
            }
            let better = best.as_ref().is_none_or(|((score, longest), _)| {
                least > *score || (least == *score && extent > *longest)
            });
            if better {
                best = Some(((least, extent), judged));
            }
        }
        if let Some((_, judged)) = best {
            for (half, verdict) in judged {
                if let Unfolded::Open(o) = verdict {
                    stack.push((half, depth + 1, o));
                }
            }
        }
    }
    Ok(true)
}

/// A box's two halves, each with [`unfolded_on`]'s answer.
type Halves = [([f64; 4], Unfolded); 2];

/// [`unfolded_on`]'s answer for one box.
enum Unfolded {
    /// Regular and not inside out at every point of the box.
    Proved,
    /// Proved to fold or turn inside out somewhere in the box, or not enclosed.
    Refused,
    /// Neither, with what chooses how to halve the box.
    Open(Open),
}

/// An open box of [`offset_unfolded`]: what chooses how to halve it.
#[derive(Debug, Clone, Copy)]
struct Open {
    /// The lesser of the two lower bounds (`A11`, `det A`; minus infinity where the normal is
    /// not proved non-zero).
    score: f64,
    /// Its extent across `u`: its side times the largest magnitude of `S_u` over it.
    u_extent: f64,
    /// Its extent across `v`.
    v_extent: f64,
}

/// [`offset_unfolded`]'s test on the box `[ua, ub] x [va, vb]` (the pin's `unfolded_on`).
fn unfolded_on(surface: &Surface, d: f64, [ua, ub, va, vb]: [f64; 4]) -> Unfolded {
    let mid = Point2::new(0.5 * (ua + ub), 0.5 * (va + vb));
    let (Some(patch), Ok(u), Ok(v)) = (
        Patch::at_from(surface, mid, ABOVE),
        Ok::<_, ()>(Ivl::new(ua, ub)),
        Ok::<_, ()>(Ivl::new(va, vb)),
    ) else {
        return Unfolded::Refused;
    };
    let Some(j) = patch.jet(u, v) else {
        return Unfolded::Refused;
    };
    let size = |a: Vec3<Ivl>| a.x.mag().max(a.y.mag()).max(a.z.mag());
    let open = |score: f64| {
        Unfolded::Open(Open {
            score,
            u_extent: (ub - ua) * size(j.su),
            v_extent: (vb - va) * size(j.sv),
        })
    };
    let normal = j.normal();
    let x2 = normal.dot(normal);
    if !x2.is_positive() {
        return open(f64::NEG_INFINITY);
    }
    let x = x2.sqrt();
    let di = Ivl::from(d);
    let a11 = x * j.su.dot(j.su) - di * j.suu.dot(normal);
    let a12 = x * j.su.dot(j.sv) - di * j.suv.dot(normal);
    let a22 = x * j.sv.dot(j.sv) - di * j.svv.dot(normal);
    let det = a11 * a22 - a12 * a12;
    if a11.hi < 0.0 || det.hi < 0.0 {
        return Unfolded::Refused;
    }
    if a11.is_positive() && det.is_positive() {
        Unfolded::Proved
    } else if a11.lo.is_nan() || det.lo.is_nan() {
        open(f64::NEG_INFINITY)
    } else {
        open(a11.lo.min(det.lo))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use super::*;
    use core::f64::consts::PI;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_surface::{Cylinder, Sphere};

    use crate::{BlendAsk, blend};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Document, EdgeShape};
    use scx_num::vector3d::Point3;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    const L: f64 = 10.0;

    /// The prism of `profile` (counter-clockwise in `xy`) from `z = 0` to `L`.
    fn prism(profile: &[[f64; 2]]) -> Brep {
        let doc = Document::default();
        let n = profile.len();
        let segs = (0..n)
            .map(|i| {
                let (a, b) = (profile[i], profile[(i + 1) % n]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        made::extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(L)),
            &doc,
        )
        .unwrap()
        .body
    }

    /// The edge whose curve passes nearest `(x, y, L/2)` at its middle.
    fn edge_at(body: &Brep, x: f64, y: f64) -> EdgeId {
        let q = Point3::new(x, y, L / 2.0);
        body.edges()
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    Some(((curve.point(interval.mid()) - q).length(), e.id()))
                }
                EdgeShape::Collapsed => None,
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .filter(|(d, _)| *d < 1e-6)
            .unwrap()
            .1
    }

    fn round(body: &Brep, e: EdgeId, r: f64) -> Brep {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        blend(body, &asks, &mut cx).unwrap().done.body
    }

    fn decided(body: &Brep, e: EdgeId, r: f64) -> Decided {
        decide(
            body,
            e,
            &Size::Radius(Length::from_mm(r)),
            Section::Circle,
            body.resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// The pin's lone-straight closed form (`tangent_rollover_supports`), here a proof: the
    /// L step below a wall at `x = 0`, its strip 3 wide, the strip's rim at `(3, 0)` rounded 2,
    /// then the wall's foot rounded `r`. The two faces of the foot are planes, so every
    /// section is the same and the side rolls onto the rim's cylinder from one segment's
    /// proof, not the sections (no sampled side); within the strip (`r = 0.8`) it does not
    /// roll, also without the sections' answer being needed.
    /// `on_face` decides every contact: inside the top of a 4 x 4 box, past its edge by
    /// less than the reach, and far past it are on, on and off, all clean; a contact whose uv
    /// is not finite is no contact, off, owing nothing (row `PF1495`, blend-cases9 vet).
    #[test]
    fn a_contact_is_on_the_face_inside_or_near_an_edge_and_off_far_past_it() {
        let body = prism(&[[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]]);
        let top = body
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if (p.frame().origin().z - L).abs() < 1e-9)
            })
            .unwrap();
        let e = top.uses().next().unwrap().edge().id();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut on = |p: Point3, grow: f64| {
            let uv = top
                .surface()
                .invert(p, None, None, &mut budget, &stop)
                .unwrap()
                .into_foot()
                .at;
            on_face(&body, e, top, uv, p, grow, &mut budget, &stop).unwrap()
        };
        assert_eq!(on(Point3::new(2.0, 2.0, L), 1e-6), Retried::clean(true));
        assert_eq!(
            on(Point3::new(4.0 + 1e-7, 2.0, L), 1e-6),
            Retried::clean(true)
        );
        assert_eq!(on(Point3::new(5.0, 2.0, L), 1e-6), Retried::clean(false));
        let nan = Point2::new(f64::NAN, 0.0);
        let p = Point3::new(2.0, 2.0, L);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        assert_eq!(
            on_face(&body, e, top, nan, p, 1e-6, &mut budget, &stop).unwrap(),
            Retried::clean(false)
        );
    }

    /// The prism 100 by 10, `holes` square holes 1 wide in a row through it, nothing kept of what was
    /// read of its faces.
    fn perforated(holes: u32) -> Brep {
        let (doc, q) = (Document::default(), Point2::new);
        let ring = |ps: [[f64; 2]; 4]| {
            (0..4)
                .map(|i| {
                    let (a, b) = (ps[i], ps[(i + 1) % 4]);
                    Segment::line(q(a[0], a[1]), q(b[0], b[1]))
                })
                .collect::<Vec<_>>()
        };
        let hole = |i: u32| {
            let x = 2.0 * f64::from(i) + 1.0;
            ring([[x, 4.0], [x, 5.0], [x + 1.0, 5.0], [x + 1.0, 4.0]])
        };
        let outer = ring([[0.0, 0.0], [100.0, 0.0], [100.0, 10.0], [0.0, 10.0]]);
        let region = Region::new(outer, (0..holes).map(hole).collect(), doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(L));
        let mut body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        body.shed_cells();
        body
    }

    fn top_of(body: &Brep) -> scx_brep::Face<'_> {
        body.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if (p.frame().origin().z - L).abs() < 1e-9)
            })
            .unwrap()
    }

    /// A place in the last of many holes is off the top, which only the walk over every edge tells: the
    /// region, the look and each edge are paid for, the same whether or not the region was read
    /// before. A grant one short ends in a spent budget, and a stop on the way ends it there.
    #[test]
    fn a_place_in_the_last_of_many_holes_is_told_off_paid_for_and_stopped() {
        let mut spent = Vec::new();
        for holes in [12, 48] {
            let body = perforated(holes);
            let place = Point3::new(2.0 * f64::from(holes) - 0.5, 4.5, L);
            let ask = |body: &Brep, budget: &mut Budget, stop: &Stop| {
                let top = top_of(body);
                let e = top.uses().next().unwrap().edge().id();
                let uv = top
                    .surface()
                    .invert(place, None, None, &mut Budget::unlimited(), stop)
                    .unwrap()
                    .into_foot()
                    .at;
                lies_on(body, e, top, uv, place, 1e-6, budget, stop)
            };
            assert!(!top_of(&body).uv_box_is_read());
            let mut cold = Budget::unlimited();
            assert_eq!(ask(&body, &mut cold, &Stop::new()).unwrap(), Lies::Off);
            assert!(top_of(&body).uv_box_is_read());
            let mut warm = Budget::unlimited();
            assert_eq!(ask(&body, &mut warm, &Stop::new()).unwrap(), Lies::Off);
            assert_eq!(cold.used(), warm.used());
            let edges = 4 * (u64::from(holes) + 1);
            assert!(cold.used() >= 2 * edges, "{}", cold.used());
            for shed in [true, false] {
                let mut body = perforated(holes);
                if !shed {
                    let _ = top_of(&body).uv_box();
                }
                for grant in [0, 1, cold.used() - edges, cold.used() - 1] {
                    if shed {
                        body.shed_cells();
                    }
                    let got = ask(&body, &mut Budget::new(grant), &Stop::new());
                    assert!(matches!(got, Err(PlanError::Exhausted(_))), "{grant}");
                }
                let got = ask(&body, &mut Budget::new(cold.used()), &Stop::new());
                assert_eq!(got.unwrap(), Lies::Off);
                // in the region, at the first edge and at the last
                for at in [0, cold.used() - edges, cold.used() - 1] {
                    if shed {
                        body.shed_cells();
                    }
                    let mut budget = Budget::unlimited();
                    let got = crate::trace::stops_after(at, |stop| ask(&body, &mut budget, stop));
                    assert!(matches!(got, Err(PlanError::Stopped)), "{at}: {got:?}");
                    assert!(budget.used() < cold.used(), "{at}: {}", budget.used());
                }
            }
            spent.push(cold.used());
        }
        assert!(spent[1] > 3 * spent[0], "{spent:?}");
    }

    /// What is not read is told apart from off and from on: a place that is no number, a distance to
    /// the edges that is none, and a place the region can't tell from its boundary with no edge near.
    #[test]
    fn a_place_not_read_is_neither_on_nor_off_its_face() {
        let body = prism(&[[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]]);
        let top = top_of(&body);
        let e = top.uses().next().unwrap().edge().id();
        let uv_of = |p: Point3| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let found = top.surface().invert(p, None, None, &mut budget, &stop);
            found.unwrap().into_foot().at
        };
        let lies = |uv: Point2, foot: Point3| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            lies_on(&body, e, top, uv, foot, 1e-6, &mut budget, &stop).unwrap()
        };
        let at = |x: f64| Point3::new(x, 2.0, L);
        let nowhere = Point3::new(f64::NAN, 2.0, L);
        assert_eq!(lies(uv_of(at(2.0)), at(2.0)), Lies::On);
        assert_eq!(lies(uv_of(at(4.0)), at(4.0)), Lies::On);
        assert_eq!(lies(uv_of(at(5.0)), at(5.0)), Lies::Off);
        assert_eq!(lies(Point2::new(f64::NAN, 0.0), at(2.0)), Lies::Unread);
        assert_eq!(lies(uv_of(at(5.0)), nowhere), Lies::Unread);
        assert_eq!(lies(uv_of(at(4.0)), at(9.0)), Lies::Unread);
    }

    /// The largest ball is asked for, and paid for, only where the one asked is larger: the block 3 wide
    /// with its far rim rounded 2 rolls a ball of 1.49 and tells 1.5 for one of 1.51. One unit short
    /// tells nothing.
    #[test]
    fn a_ball_larger_than_the_part_is_told_its_bound_on_a_budget() {
        let body = prism(&[[0.0, -10.0], [3.0, -10.0], [3.0, 0.0], [0.0, 0.0]]);
        let body = round(&body, edge_at(&body, 3.0, 0.0), 2.0);
        let e = edge_at(&body, 0.0, 0.0);
        let fits = decided(&body, e, 1.49);
        assert_eq!((fits.rolled.len(), fits.outgrown.len()), (1, 0));
        let ask = |budget: &mut Budget| {
            let size = Size::Radius(Length::from_mm(1.51));
            let tol = body.resolution().approx();
            decide(&body, e, &size, Section::Circle, tol, budget, &Stop::new())
        };
        let mut all = Budget::unlimited();
        let told = ask(&mut all).unwrap();
        assert!(told.rolled.is_empty() && told.folded.is_empty());
        let [(_, most)] = told.outgrown.as_slice() else {
            panic!("{told:?}");
        };
        assert!((most - 1.5).abs() < 1e-9, "{most}");
        let short = ask(&mut Budget::new(all.used() - 1));
        assert!(matches!(short, Err(PlanError::Exhausted(_))));
    }

    /// A rim that was not read does not tell a contact outside, nor does one without a place.
    #[test]
    fn a_contact_is_told_outside_only_where_every_rim_was_read() {
        let (at, nowhere) = (Point2::new(1.0, 2.0), Point2::new(f64::NAN, 2.0));
        let unread = Retried {
            value: false,
            retried: Some(Owed::PinRetry),
        };
        assert!(told_outside(Retried::clean(false), at));
        assert!(!told_outside(unread, at));
        assert!(!told_outside(Retried::clean(false), nowhere));
        assert!(!told_outside(Retried::clean(true), at));
    }

    /// The caps an edge ends at are looked for once, and every fin on the way is paid for and asks the
    /// stop, those that serve nothing too: on a prism, on its twin of nets, which has no flat cap,
    /// and round the top of 200 sides, where no other end cap is met.
    #[test]
    fn the_search_for_an_end_cap_is_paid_for_and_stopped_where_it_finds_none() {
        let q = Point2::new;
        let doc = Document::default();
        let line = |a: [f64; 2], b: [f64; 2]| Segment::line(q(a[0], a[1]), q(b[0], b[1]));
        let section = vec![
            Segment::arc(q(5.0, 3.0), q(0.0, 3.0), q(1.0, 0.0), Sense::Forward),
            line([1.0, 0.0], [20.0, 0.0]),
            line([20.0, 0.0], [20.0, 20.0]),
            line([20.0, 20.0], [0.0, 20.0]),
            line([0.0, 20.0], [0.0, 3.0]),
        ];
        let region = Region::new(section, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(L));
        let plain = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let twin = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
        let round: Vec<[f64; 2]> = (0..200)
            .map(|i| {
                let (s, c) = fmath::sin_cos(2.0 * PI * f64::from(i) / 200.0);
                [50.0 * c, 50.0 * s]
            })
            .collect();
        let many = prism(&round);
        let named = |body: &Brep, on: &dyn Fn(Point3) -> bool| {
            let mut faces = body.faces().filter(|f| {
                f.uses()
                    .all(|u| on(u.edge().start().point()) && on(u.edge().end().point()))
            });
            let found = faces.next().unwrap().id();
            assert!(faces.next().is_none());
            found
        };
        let wall = |p: Point3| p.x.abs() < 1e-6;
        let top = |p: Point3| (p.z - L).abs() < 1e-6;
        let foot = Point3::new(0.0, 6.0, L + 1.0);
        for (name, body, edge, onto, past, least) in [
            ("plain", &plain, [1.0, 0.0], named(&plain, &wall), true, 12),
            ("nets", &twin, [1.0, 0.0], named(&twin, &wall), false, 12),
            ("many", &many, [50.0, 0.0], named(&many, &top), false, 400),
        ] {
            let e = edge_at(body, edge[0], edge[1]);
            let ask = |caps: &mut EndCaps, limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let got = caps.past(body, e, onto, foot, 1e-5, &mut budget, stop);
                (got, budget.used())
            };
            let run = Stop::new();
            let mut caps = EndCaps::default();
            let (got, used) = ask(&mut caps, 10_000, &run);
            assert_eq!(got.unwrap(), past, "{name}");
            assert!(used >= least, "{name}: {used}");
            // a later foot walks nothing again
            let (again, later) = ask(&mut caps, 10_000, &run);
            assert_eq!(again.unwrap(), past, "{name}");
            assert!(later <= 2, "{name}: {later}");
            for limit in [0, used - 1] {
                let (got, _) = ask(&mut EndCaps::default(), limit, &run);
                assert!(
                    matches!(got, Err(PlanError::Exhausted(_))),
                    "{name} {limit}"
                );
            }
            let set = Stop::new();
            set.set();
            let (got, _) = ask(&mut EndCaps::default(), 10_000, &set);
            assert!(matches!(got, Err(PlanError::Stopped)), "{name}");
        }
    }

    #[test]
    fn a_roll_between_two_planes_is_proved_in_closed_form() {
        let body = prism(&[
            [-10.0, -5.0],
            [3.0, -5.0],
            [3.0, 0.0],
            [0.0, 0.0],
            [0.0, 10.0],
            [-10.0, 10.0],
        ]);
        let rim = round(&body, edge_at(&body, 3.0, 0.0), 2.0);
        let foot = edge_at(&rim, 0.0, 0.0);
        for r in [1.1, 1.5, 3.0] {
            let d = decided(&rim, foot, r);
            assert_eq!(d.rolled.len(), 1, "r {r}: {d:?}");
            assert!(d.sampled.is_empty(), "r {r}: {d:?}");
        }
        let d = decided(&rim, foot, 0.8);
        assert!(d.rolled.is_empty() && d.sampled.is_empty(), "{d:?}");
    }

    /// [`prismatic_off`] on a partial roll (row `PF1157`, the queue item retiring
    /// `Owed::RollSections` where the closed form covers it): the L step's strip cut slanted
    /// to `x < w0 + k z`, its rim rounded 1, the foot rounded 2. The foot's contact on the
    /// strip lies at `x = 2`, off the flat at one end and on it at the other, so the side is
    /// not off all along: proved so (`Some(false)`), where the pieces beside the flat's side
    /// edges used to leave it to the sections (`None`).
    #[test]
    fn a_partial_roll_between_two_planes_is_decided_without_the_sections() {
        use scx_boolean::{BooleanOp, boolean};
        for (w0, w1) in [(2.0, 4.0), (2.5, 3.5), (4.0, 2.0)] {
            let doc = Document::default();
            let body = prism(&[
                [-10.0, -5.0],
                [8.0, -5.0],
                [8.0, 0.0],
                [0.0, 0.0],
                [0.0, 10.0],
                [-10.0, 10.0],
            ]);
            let k = (w1 - w0) / L;
            let pts = [
                [-20.0, 5.0],
                [w0 - 5.0 * k, 5.0],
                [w0 + (L + 5.0) * k, -L - 5.0],
                [-20.0, -L - 5.0],
            ];
            let segs = (0..4)
                .map(|i| {
                    let (a, b) = (pts[i], pts[(i + 1) % 4]);
                    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
                })
                .collect();
            let region = Region::new(segs, vec![], doc.resolution()).unwrap();
            let frame = Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let span = Span::new(Length::from_mm(-20.0), Length::from_mm(20.0));
            let cut = made::extrude(&region, &frame, span, &doc).unwrap().body;
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = boolean(&body, &cut, BooleanOp::Intersect, &mut cx)
                .unwrap()
                .body;
            let rim = round(&body, edge_at(&body, 0.5 * (w0 + w1), 0.0), 1.0);
            let foot = edge_at(&rim, 0.0, 0.0);
            let tolerance = rim.resolution().approx();
            let size = Size::Radius(Length::from_mm(2.0));
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let contact = crate::trace::contact(
                &rim,
                foot,
                &size,
                Section::Circle,
                tolerance,
                &mut budget,
                &stop,
            )
            .unwrap();
            // a rounded strip's contact reads with no refusal swallowed
            assert_eq!(contact.retried, None);
            let contact = contact.value.unwrap();
            // the strip: the plane y = 0
            let k = contact
                .faces
                .iter()
                .position(|f| {
                    matches!(rim.face(*f).map(scx_brep::Face::surface),
                        Some(Surface::Plane(p)) if p.frame().z().y.abs() > 0.5)
                })
                .unwrap();
            let face = rim.face(contact.faces[k]).unwrap();
            let got = prismatic_off(&rim, foot, &contact, k, face, tolerance, &mut budget, &stop)
                .unwrap();
            assert_eq!(got, Some(false), "{w0}->{w1}");
        }
    }

    /// The uv of a plane and of a cylinder move straight along a direction the surface is
    /// prismatic along, at unit speed (both `uv` are lengths), and the cylinder's `v` follows
    /// its sense; a direction across either is not one.
    #[test]
    fn uv_moves_straight_along_a_prismatic_surface() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let plane: Surface = scx_surface::Plane::new(Frame::WORLD).into();
        let w = uv_rate(&plane, Vec3::new(0.6, 0.8, 0.0)).unwrap();
        assert!((w.x - 0.6).abs() < 1e-15 && (w.y - 0.8).abs() < 1e-15);
        assert!(uv_rate(&plane, z).is_none());
        for (sense, v) in [(Sense::Forward, 1.0), (Sense::Reversed, -1.0)] {
            let cyl: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(2.0), sense)
                .unwrap()
                .into();
            let w = uv_rate(&cyl, z).unwrap();
            assert!(w.x == 0.0 && w.y == v, "{sense:?}: {w:?}");
            assert!(uv_rate(&cyl, Vec3::new(1.0, 0.0, 0.0)).is_none());
        }
    }

    /// PF1118: a cylinder of radius 18 over a whole turn of its arc-length `u`, centred on its
    /// seam (as a boss's face is), and over one quarter arc. Its offset outward by 26 never
    /// folds, inward by 10 does not, and inward by 26 does, over either box. The whole turn
    /// was refused before: its one box read a quarter arc's rational quadratic round the
    /// whole circle, whose weight vanishes there, so the box was not enclosed.
    #[test]
    fn a_cylinders_offset_is_decided_over_a_whole_turn_as_over_one_arc() {
        let r = 18.0;
        let cyl: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward)
            .unwrap()
            .into();
        let whole =
            Extent2d::from_corners(Point2::new(-PI * r, 0.0), Point2::new(PI * r, 20.0)).unwrap();
        let arc =
            Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(PI * r / 2.0, 20.0)).unwrap();
        let decide = |d: f64, uv: Extent2d| {
            offset_unfolded(&cyl, d, uv, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        for uv in [whole, arc] {
            assert!(decide(26.0, uv), "{uv:?} out 26");
            assert!(decide(-10.0, uv), "{uv:?} in 10");
            assert!(!decide(-26.0, uv), "{uv:?} in 26");
        }
    }

    /// PF2041: a sphere's offset is decided in closed form, unfolded iff `r + d s > 0`, and
    /// over a box clear of its poles that agrees with the interval proof in both senses
    /// (so `S_u x S_v` is outward times the sense). Over a box holding a pole, and over the
    /// whole sphere, the interval proof cannot settle the pole and read every offset
    /// folded; the closed form gives the same answer as away from it.
    #[test]
    fn a_spheres_offset_is_decided_in_closed_form_poles_included() {
        let r = 10.0;
        let box_of = |u0: f64, u1: f64, v0: f64, v1: f64| {
            Extent2d::from_corners(Point2::new(u0, v0), Point2::new(u1, v1)).unwrap()
        };
        let clear = box_of(0.0, 0.25, 0.1, 0.4);
        let pole = box_of(0.0, 0.25, 0.0, 0.3);
        let whole = box_of(0.0, 1.0, 0.0, 1.0);
        for (sense, s) in [(Sense::Forward, 1.0), (Sense::Reversed, -1.0)] {
            let sphere: Surface = Sphere::new(Frame::WORLD, Length::from_mm(r), sense)
                .unwrap()
                .into();
            for d in [5.0, -5.0, 12.0, -12.0, 9.5, -9.5] {
                let truth = r + d * s > 0.0;
                let closed = |uv| {
                    offset_unfolded(&sphere, d, uv, &mut Budget::unlimited(), &Stop::new()).unwrap()
                };
                let interval = |uv| {
                    interval_unfolded(&sphere, d, uv, &mut Budget::unlimited(), &Stop::new())
                        .unwrap()
                };
                // within a unit of the fold (radius 0.5 left) the interval proof's
                // enclosures are too wide to settle in its box limit: its conservatism
                if (r + d * s).abs() > 1.0 {
                    assert_eq!(
                        interval(clear),
                        truth,
                        "{sense:?} d {d} interval, clear of poles"
                    );
                }
                for uv in [clear, pole, whole] {
                    assert_eq!(closed(uv), truth, "{sense:?} d {d} {uv:?}");
                }
                assert!(!interval(pole), "{sense:?} d {d}: the pole was settled");
            }
        }
    }

    /// The edge of `body` passing nearest `p` (its curve read at 64 points).
    fn edge_through(body: &Brep, p: Point3) -> EdgeId {
        body.edges()
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let d = (0..=64)
                        .map(|i| {
                            let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                            (curve.point(t) - p).length()
                        })
                        .fold(f64::INFINITY, f64::min);
                    Some((d, e.id()))
                }
                EdgeShape::Collapsed => None,
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap()
            .1
    }

    /// The extrusion of `outer` and `holes` from `z = 0` to `L`.
    fn extruded(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Brep {
        let doc = Document::default();
        let region = Region::new(outer, holes, doc.resolution()).unwrap();
        made::extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(L)),
            &doc,
        )
        .unwrap()
        .body
    }

    /// [`revolved_off`] with the face rolled off a cylinder: a quarter disc of radius 12, its
    /// arc's foot rounded 8.5 (a band of the cylinder 1.5 high left at the top, tangent to
    /// the torus), then its arc's top rounded `r`. The plane and the cylinder turn into
    /// themselves about the axis, so the contact at every point of the arc is the middle's
    /// turned, and the side off the band (r 2 and 3: the contact 2 and 3 down) rolls onto the
    /// torus from the boxes of one turned run, not the pin's sections (no sampled side).
    #[test]
    fn a_roll_off_a_cylinder_band_round_an_arc_is_proved_without_the_sections() {
        let p = Point2::new;
        let body = extruded(
            vec![
                Segment::line(p(0.0, 0.0), p(12.0, 0.0)),
                Segment::arc(p(0.0, 0.0), p(12.0, 0.0), p(0.0, 12.0), Sense::Forward),
                Segment::line(p(0.0, 12.0), p(0.0, 0.0)),
            ],
            vec![],
        );
        let mid = 12.0 * core::f64::consts::FRAC_1_SQRT_2;
        let rim = round(&body, edge_through(&body, Point3::new(mid, mid, 0.0)), 8.5);
        let top = edge_through(&rim, Point3::new(mid, mid, L));
        for r in [2.0, 3.0] {
            let d = decided(&rim, top, r);
            assert_eq!(d.rolled.len(), 1, "r {r}: {d:?}");
            assert!(d.sampled.is_empty(), "r {r}: {d:?}");
        }
        // the contact 1 down is on the band: nothing rolls
        let d = decided(&rim, top, 1.0);
        assert!(d.rolled.is_empty() && d.sampled.is_empty(), "{d:?}");
    }

    /// [`plane_turned_off`]: a quarter boss of radius 3 on a quarter ring 2.5 wide (both
    /// from `z = 5` up), the ring's rim rounded 1, then the boss's foot rounded `r`. The ball
    /// rolls off the ring's plane: its foot there runs the circle about the axis through the
    /// middle's, which no edge of the ring comes near, so the foot off the flat at the middle
    /// is off it all along, without the pin's sections (no sampled side); at 1 the foot is on
    /// the flat all along, and nothing rolls.
    #[test]
    fn a_roll_off_a_ring_about_its_boss_is_proved_without_the_sections() {
        use scx_boolean::{BooleanOp, boolean};
        let p = Point2::new;
        let quarter = extruded(
            vec![
                Segment::line(p(0.0, 0.0), p(5.5, 0.0)),
                Segment::arc(p(0.0, 0.0), p(5.5, 0.0), p(0.0, 5.5), Sense::Forward),
                Segment::line(p(0.0, 5.5), p(0.0, 0.0)),
            ],
            vec![],
        );
        let circle = |r: f64| {
            vec![
                Segment::arc(p(0.0, 0.0), p(r, 0.0), p(-r, 0.0), Sense::Forward),
                Segment::arc(p(0.0, 0.0), p(-r, 0.0), p(r, 0.0), Sense::Forward),
            ]
        };
        let doc = Document::default();
        let ring = Region::new(circle(20.0), vec![circle(3.0)], doc.resolution()).unwrap();
        let ring = made::extrude(
            &ring,
            &Frame::WORLD,
            Span::new(Length::from_mm(5.0), Length::from_mm(20.0)),
            &doc,
        )
        .unwrap()
        .body;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(&quarter, &ring, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let rim = round(
            &body,
            edge_through(&body, Point3::new(5.5 * h, 5.5 * h, 5.0)),
            1.0,
        );
        let foot = edge_through(&rim, Point3::new(3.0 * h, 3.0 * h, 5.0));
        for r in [2.0, 2.5] {
            let d = decided(&rim, foot, r);
            assert_eq!(d.rolled.len(), 1, "r {r}: {d:?}");
            assert!(d.sampled.is_empty(), "r {r}: {d:?}");
        }
        let d = decided(&rim, foot, 1.0);
        assert!(d.rolled.is_empty() && d.sampled.is_empty(), "{d:?}");
    }

    /// The arc of 5 of `tests/outgrown_arc.rs` under a ball of 8 is cleared; not where the edge, or
    /// a plane, runs another way than the arc's axis (a plane holds both), where the other face
    /// is a cylinder, or where the face is the rest of the arc's circle.
    #[test]
    fn an_arc_is_cleared_along_one_direction_of_all_three_faces() {
        let p = Point3::new;
        let (x, y, z) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let frame = |o, n, u| Frame::new(o, n, u).unwrap();
        let plane = |o, n, u| Surface::Plane(scx_surface::Plane::new(frame(o, n, u)));
        let round = |o, n, u, r| {
            Surface::Cylinder(
                Cylinder::new(frame(o, n, u), Length::from_mm(r), Sense::Forward).unwrap(),
            )
        };
        let arc = round(p(5.0, 3.0, 0.0), z, x, 5.0);
        let (wall, floor) = (plane(p(0.0, 0.0, 0.0), x, z), plane(p(0.0, 0.0, 0.0), y, z));
        let edge = [p(1.0, 0.0, 0.0), p(1.0, 0.0, 10.0)];
        let far = [p(0.0, 3.0, 0.0), p(0.0, 3.0, 10.0)];
        let ball = [p(8.0, 8.0, 5.0), p(0.0, 8.0, 5.0)];
        // from the wall's line, straight across from the centre, down to the edge
        let Surface::Cylinder(c) = &arc else { panic!() };
        let [a, b] = [PI, PI + fmath::atan2(3.0, 4.0)].map(|t| c.arcs().parameter(t));
        let turn = [a, b];
        let clear = |f: [&Surface; 3], u, lines| clears_arc(f, u, lines, ball, 1e-6);
        assert!(clear([&arc, &wall, &floor], turn, [edge, far]));
        let across = [p(1.0, 0.0, 0.0), p(1.0, 10.0, 0.0)];
        assert!(!clear([&arc, &wall, &floor], turn, [across, far]));
        let tilted = plane(p(1.0, 0.0, 0.0), Vec3::new(0.0, 0.8, 0.6), x);
        assert!(!clear([&arc, &wall, &tilted], turn, [edge, far]));
        let crossing = round(p(1.0, -4.0, 0.0), x, z, 4.0);
        assert!(!clear([&arc, &wall, &crossing], turn, [edge, far]));
        // the rest of the circle: from the edge up and over to the wall
        let rest = [b, a + 10.0 * PI];
        assert!(!clear([&arc, &wall, &floor], rest, [edge, far]));
    }
}
