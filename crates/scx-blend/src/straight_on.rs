// Written for solidcorex. Apache-2.0.
//! A blend run on past the end of its edge, as asked ([`EndStyle::RunOn`], row `PF7967`, Brett
//! D166 to D168): its section at the end goes straight on along the edge's line, through the
//! piece of stock it starts in, until that piece ends. It never follows the next edge.
//!
//! **One cut.** The picked stretch and its run-ons are one prism of one section, met once with
//! the body as given: the piece of that body in the prism that holds the pick's own corner is
//! taken away ([`taken`]). No body with a square end is made on the way, whose cap could leave a
//! sliver the run-on would take. Every run-on's piece is found on the body as given, before any
//! is cut, so the order of the picks can't matter. Across a gap the piece ends; what lies beyond
//! stays.
//!
//! **The section** is the blend's own, and past the two faces' planes it goes on outwards: a
//! round's level with its contact on each face, square to that face, which leaves the ledge of
//! D168 beside a side that turns out; a chamfer's along its plane, however it was measured (its two
//! distances back from the edge, equal or not). A round wider than a face
//! whose far edge is kept ([`EdgeOverflow::KeepEdges`]) is the ball on that edge and the other
//! face, carried on unchanged.
//!
//! **What stands past the planes** is taken only as a side of the same stock: seen from
//! outside, all of it past the end run on from ([`beyond`]). A second rib behind a gap is refused by
//! name, never cut in silence, and so is a wall or a boss there; under [`WallFoot::CutUnder`] the
//! section ends at the plane of the face it stands on ([`Run::flush`]), and it stands whole over the
//! cut.
//!
//! **An inside edge** is filled ([`filled`]): the air of the section that touches the pick, as far as
//! the part stands right behind both faces' planes without a break. The side that turns in cuts the
//! fill; one that turns out, or an opening in a part of the band, leaves nothing that says where the
//! fill ends, and is refused ([`RunOnWhy::Unbacked`]). An end that leans ends the fill in its own plane.
//!
//! **Ends not run on.** A square one is the prism's own end, one on a flat face across is cut
//! off at that face's plane, and one where the blend runs out of the part is run past.
//!
//! Straight edges between planes; every other pick is refused by name
//! ([`RunOnWhy`]).

use std::collections::BTreeSet;
use std::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, Report, Warning, carried, settle};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Origin, VertexId};
use scx_curve::{Curve, Line};
use scx_make::Span;
use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{ExactRound, Section, Side, Size as DefSize, Support};
use scx_surface::{Cylinder, Plane, Surface, pcurve_of};

use crate::carry_on::{
    Cut, Kind, RunOut, Slab, one, one_apart, own, piece_holding, slab_is_prism, stopped, stops,
    wedge_on_line,
};
use crate::insert::{Blended, EdgeRoll, InsertError, MadeBlend, MadeFace, RunOutWhy};
use crate::{
    BlendAsk, BlendEnd, BlendOptions, EdgeOverflow, EndChoice, EndStyle, EndsNow, NoChoice,
    RunOnWhy, WallFoot,
};

/// How far a face's normal must lean out of a plane, as a sine, to be a side seen from outside.
pub(crate) const OUT: f64 = 1e-6;

/// The end a step works for, which a refusal names, and where the operation began: every step has what the
/// ones before it left of one budget ([`counted`]).
#[derive(Clone, Copy)]
struct At<'a> {
    end: &'a BlendEnd,
    /// What the scratch had charged when the operation began.
    since: u64,
}

impl core::ops::Deref for At<'_> {
    type Target = BlendEnd;

    fn deref(&self) -> &BlendEnd {
        self.end
    }
}

/// What is left of the operation's budget.
pub(crate) fn left(since: u64, cx: &Cx<'_>) -> Budget {
    let spent = cx.scratch.charged().saturating_sub(since);
    Budget::new(cx.settings.budget.saturating_sub(spent))
}

/// The reading `f` on what is left of the operation's budget, its work noted.
pub(crate) fn reading<T>(
    since: u64,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &mut Cx<'_>) -> Result<T, InsertError>,
) -> Result<T, InsertError> {
    let mut budget = left(since, cx);
    let made = f(&mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    made
}

/// The step `f` on what is left of the operation's budget, the work its report states (`work`) noted
/// where the step did not note it itself.
pub(crate) fn noted<T, E>(
    since: u64,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<T, E>,
    work: impl FnOnce(&T) -> u64,
) -> Result<T, E> {
    let before = cx.scratch.charged();
    let made = cx.metered(&mut left(since, cx), f)?;
    let own = cx.scratch.charged().saturating_sub(before);
    cx.scratch.note_charged(work(&made).saturating_sub(own));
    Ok(made)
}

/// [`noted`] for a step with a report.
fn counted<C, E>(
    since: u64,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<Done<C>, E>,
) -> Result<Done<C>, E> {
    noted(since, cx, f, |d| d.report.work)
}

/// Refuses an operation that began at `since` and whose steps together took more than its budget: each
/// had what the ones before it left, and the last may have gone past that.
pub(crate) fn within_budget(since: u64, cx: &Cx<'_>) -> Result<(), InsertError> {
    let limit = cx.settings.budget;
    if cx.scratch.charged().saturating_sub(since) > limit {
        return Err(InsertError::Exhausted(Exhausted { limit }));
    }
    Ok(())
}

/// One picked edge and its run-ons.
struct Run {
    /// Its section, laid out square to the edge from the edge's start.
    out: RunOut,
    ask: usize,
    /// The edge's length.
    length: f64,
    /// The far edge a round wider than its face rests on, and the ball's centre and radius.
    kept: Option<Kept>,
    /// How the start and the end of the edge end, along the section's normal.
    ends: [Ending; 2],
    /// How far back from each end the piece past it starts: 0 where the blend ends on the plane there.
    back: [f64; 2],
    /// Whether the section ends at each face's own plane and goes no further out: a wall stands on
    /// the face, which is cut under.
    flush: [bool; 2],
}

pub(crate) struct Kept {
    rim: EdgeId,
    centre: [f64; 2],
    radius: f64,
}

#[derive(Clone, Copy)]
enum Ending {
    /// Run on: the prism goes past the part, and what stands past the planes there is taken.
    On,
    /// The prism goes past the part, which ends there.
    Out,
    /// The prism ends at the edge's end.
    Square,
    /// The prism is cut off at this plane.
    At(Plane),
}

/// What the checks of a request that runs on found ([`crate::insert::run_on_checked`]).
#[derive(Default)]
pub(crate) struct Checked {
    /// Whether a corner of the picks reads a setback asked: they are then built as one blend.
    pub(crate) set_back: bool,
    /// The picks of the request nothing honours.
    pub(crate) said: Vec<Warning>,
}

/// The blend of `asks` on `body`, each of its `ends` in the style asked, some of them run on, the
/// `first` of those named by a refusal of the whole request. It is part of an operation that began at `since`,
/// has what that left of its budget, and its report states the work of both.
///
/// # Errors
///
/// [`InsertError::RunOn`] naming the end where it can't be built, a spent budget, a stop, and a
/// step's defect ([`InsertError::RunOutDefect`]).
pub(crate) fn blend(
    body: &Brep,
    asks: &[BlendAsk],
    (opts, checked): (&BlendOptions, &Checked),
    ends: &[(BlendEnd, EndStyle)],
    first: &BlendEnd,
    since: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    // a size no blend is made at is the ordinary route's to refuse
    let real = |a: &BlendAsk| {
        let size = a.size.scale().mm();
        size.is_finite() && size > 0.0
    };
    if !asks.iter().all(real) {
        return crate::insert::blend_unplaced(body, asks, opts, cx);
    }
    let edges: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    // the Booleans can't meet a net on a plane with that plane: such faces about the edges are
    // put on their planes first (row PF1926)
    let with = reading(since, cx, |b, cx| {
        crate::flat::run_on_flats(body, &edges, b, cx)
    })?;
    let mut made = if with.is_empty() {
        past_cavities(body, asks, (opts, checked), ends, first, since, cx)?
    } else {
        let tol = cx.doc.resolution().approx().mm();
        let lines = reading(since, cx, |b, cx| {
            Ok(crate::flat::kept_lines(body, &with, tol, b, cx.stop))
        })?;
        // it notes its work itself
        let flat = |cx: &mut Cx<'_>| crate::flat::flatten_given(body, &with, lines, tol, cx);
        let (flat, before) = match noted(since, cx, flat, |_| 0) {
            Ok(flat) => flat,
            Err(cause) if matches!(cause.kind(), ErrorKind::Unsupported | ErrorKind::Refused) => {
                return Err(refused(first, RunOnWhy::NotFlat));
            }
            Err(cause) => {
                return Err(InsertError::Flatten {
                    vertex: first.vertex,
                    cause,
                });
            }
        };
        let Blended {
            done,
            made,
            corners,
            ends: _,
        } = past_cavities(&flat, asks, (opts, checked), ends, first, since, cx)?;
        let corners = crate::made_corner::traced(corners, &before);
        let changes = before.then(done.changes, &done.body, |o| o);
        Blended::new(Done::new(done.body, changes, done.report), made, corners)
    };
    within_budget(since, cx)?;
    // what every step took, those before and after the cuts with them
    made.done.report.work = cx.scratch.charged().saturating_sub(since);
    Ok(made)
}

/// [`on_planes`], the closed cavities the blend or its run-ons come near filled for it and cut again
/// where they may be opened ([`crate::Voids::Open`], [`crate::past_voids`]). One that stays, asked to be kept
/// or holding a solid of its own, is asked of what the blend takes ([`keeps_walls`]).
fn past_cavities(
    body: &Brep,
    asks: &[BlendAsk],
    (opts, checked): (&BlendOptions, &Checked),
    ends: &[(BlendEnd, EndStyle)],
    first: &BlendEnd,
    since: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let work = |m: &Blended| m.done.report.work;
    if opts.voids == crate::Voids::Open {
        let runs: Vec<(EdgeId, Vec3)> = ends
            .iter()
            .filter(|(_, s)| *s == EndStyle::RunOn)
            .map(|(x, _)| (x.edge, x.direction))
            .collect();
        let near = reading(since, cx, |b, cx| {
            crate::past_voids::ahead_along(body, asks, &runs, b, cx.stop)
        })?;
        if let Some(reached) = near {
            let on =
                |on: &Brep, cx: &mut Cx<'_>| on_planes(on, asks, (opts, checked), ends, first, cx);
            let blend = |cx: &mut Cx<'_>| crate::past_voids::blend_past(body, &reached, on, cx);
            return noted(since, cx, blend, work);
        }
    }
    noted(
        since,
        cx,
        |cx| on_planes(body, asks, (opts, checked), ends, first, cx),
        work,
    )
}

/// Refuses a run-on whose `piece` of `body` holds some of a wall of other air than its pick's: a closed
/// cavity's, or, for a pick inside one, the part's outside. The piece is all that the blend takes, its
/// run-ons with it. No size is named.
///
/// # Errors
///
/// [`InsertError::BreaksThrough`], at the corner of that wall nearest the pick's line.
fn keeps_walls(
    body: &Brep,
    run: &Run,
    (piece, changes): (&Brep, &Changes),
) -> Result<(), InsertError> {
    let p = &run.out;
    let airs = |f: FaceId| -> Vec<scx_brep::RegionId> {
        let sides = body.face(f).into_iter();
        sides
            .flat_map(|f| FaceSide::BOTH.map(|side| f.shell(side).region()))
            .filter(|r| !r.is_solid())
            .map(scx_brep::Region::id)
            .collect()
    };
    let own: Vec<scx_brep::RegionId> = p.faces.iter().flat_map(|&f| airs(f)).collect();
    let along = p.x.cross(p.y);
    let off = |q: Point3| {
        let d = q - p.origin;
        (d - along * d.dot(along)).length()
    };
    let walls = piece.faces().filter(|f| {
        let from: Vec<FaceId> = match changes.faces.origins(f.id()) {
            None => vec![f.id()],
            Some(from) => from
                .iter()
                .filter_map(|o| match o {
                    Origin::Face(f) => Some(*f),
                    _ => None,
                })
                .collect(),
        };
        let mut over = from.into_iter().flat_map(airs);
        over.any(|r| !own.contains(&r))
    });
    let corners = walls.flat_map(|f| f.uses().map(|u| u.start().point()).collect::<Vec<_>>());
    let Some(at) = corners.min_by(|a, b| off(*a).total_cmp(&off(*b))) else {
        return Ok(());
    };
    Err(crate::room::reached(p.edge, run.ask, at))
}

/// The round of `asks` run on into the rounds `earlier` that earlier passes of the same blend made,
/// where one of them cuts it off aslant: at an end of a picked edge that goes on along such a round,
/// the face the two share ends on it at another than a right angle, so the rail there leaves the face
/// before or past the end, and no plane square to the edge ends the round. The two are the corner of one blend, which is
/// what both leave of the part, so the later one goes straight on through the earlier. `None` where
/// no end is such a one: the traced round meets the earlier one there.
///
/// Convex rounds of one radius on straight edges between planes.
///
/// # Errors
///
/// As [`blend`].
// perf: the edges at both ends of each picked edge, by their directions; nothing where no pass went before
pub(crate) fn into_earlier(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    earlier: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if earlier.is_empty() {
        return Ok(None);
    }
    let tol = cx.doc.resolution().approx().mm();
    let mut end_at = Vec::new();
    for ask in asks {
        if ask.section != Section::Circle || !matches!(ask.size, crate::Size::Radius(_)) {
            return Ok(None);
        }
        for &e in &ask.edges {
            let Some((edge, _, faces)) = crate::carry_on::straight(body, e, tol) else {
                return Ok(None);
            };
            let plane = |f: FaceId| {
                body.face(f)
                    .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
            };
            if !faces.iter().all(|&f| plane(f)) {
                return Ok(None);
            }
            for v in [edge.start().id(), edge.end().id()] {
                if cut_aslant(body, (e, v), faces, earlier) {
                    end_at.push(crate::EndAt {
                        edge: e,
                        vertex: v,
                        style: EndStyle::RunOn,
                    });
                }
            }
        }
    }
    if end_at.is_empty() {
        return Ok(None);
    }
    let since = cx.scratch.charged();
    let convex = reading(since, cx, |b, cx| {
        for ask in asks {
            for &e in &ask.edges {
                let bend = crate::plan::character(body, e, ask.size.scale().mm(), b, cx.stop)
                    .map_err(InsertError::Plan)?;
                if bend != crate::plan::Character::Sharp(crate::plan::Bend::Convex) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    })?;
    if !convex {
        return Ok(None);
    }
    let mut opts = BlendOptions {
        ends: EndStyle::Square,
        end_at,
        ..opts.clone()
    };
    let ends = reading(since, cx, |b, cx| {
        // straight on through the earlier round, whatever an opening there does
        crate::ends::asked(body, asks, &opts, crate::ends::Openings::Unread, b, cx)
    })?;
    let Some((first, _)) = ends.iter().find(|(_, s)| *s == EndStyle::RunOn) else {
        return Ok(None);
    };
    // listed as picked
    opts.end_at = reading(since, cx, |b, cx| {
        Ok(crate::ends::in_order(&opts.end_at, b, cx.stop)?.into_owned())
    })?;
    // a pass of a blend whose request is checked already
    let checked = Checked::default();
    blend(body, asks, (&opts, &checked), &ends, first, since, cx).map(Some)
}

/// Whether at the end `v` of `e`, between `faces`, an edge of a face of `earlier` carries `e` on, and
/// the edge one of `faces` shares with such a face stands at another than a right angle to `e`.
fn cut_aslant(
    body: &Brep,
    (e, v): (EdgeId, VertexId),
    faces: [FaceId; 2],
    earlier: &[FaceId],
) -> bool {
    let (Some(vertex), Some(back)) = (body.vertex(v), crate::runout::leaving(body, e, v)) else {
        return false;
    };
    let made: Vec<EdgeId> = vertex
        .edges()
        .filter(|o| {
            o.id() != e
                && o.fins().any(|f| faces.contains(&f.face))
                && o.fins().any(|f| earlier.contains(&f.face))
        })
        .map(scx_brep::Edge::id)
        .collect();
    let (on, across): (Vec<EdgeId>, Vec<EdgeId>) = made
        .into_iter()
        .partition(|&o| crate::plan::continues_at(body, e, o, v));
    let aslant = |o: EdgeId| {
        crate::runout::leaving(body, o, v)
            .is_some_and(|way| way.dot(back).abs() > OUT * way.length() * back.length())
    };
    !on.is_empty() && across.into_iter().any(aslant)
}

const fn refused(end: &BlendEnd, why: RunOnWhy) -> InsertError {
    InsertError::RunOn {
        edge: end.edge,
        vertex: end.vertex,
        why,
    }
}

/// [`blend`] on a body whose faces about the edges are planes where they are flat.
fn on_planes(
    body: &Brep,
    asks: &[BlendAsk],
    (opts, checked): (&BlendOptions, &Checked),
    ends: &[(BlendEnd, EndStyle)],
    first: &BlendEnd,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mark = cx.scratch.owed_mark();
    let since = cx.scratch.charged();
    let picked: usize = asks.iter().map(|a| a.edges.len()).sum();
    let mut runs = Vec::with_capacity(picked);
    // whether every pick runs on and meets no other, and no corner of theirs reads a setback
    let mut alone = !checked.set_back;
    let planned_runs = reading(since, cx, |budget, cx| {
        for (i, ask) in asks.iter().enumerate() {
            for &e in &ask.edges {
                let of: Vec<&(BlendEnd, EndStyle)> =
                    ends.iter().filter(|(x, _)| x.edge == e).collect();
                let Some((end, _)) = of.iter().find(|(_, s)| *s == EndStyle::RunOn) else {
                    alone = false;
                    continue;
                };
                alone &= of.len() == 2;
                let keep = opts.edge_overflow == EdgeOverflow::KeepEdges && picked == 1;
                let laid = planned(body, ask, (e, i), &of, (end, keep, opts), budget, cx)?;
                runs.push((end, laid));
            }
        }
        // whether the request only takes material: the body cut below then holds nothing the given one
        // does not
        let mut takes = true;
        for ask in asks {
            for &e in &ask.edges {
                let size = ask.size.scale().mm();
                takes &= crate::carry_on::concave_edge(body, e, size, budget, cx)? == Some(false);
            }
        }
        Ok(takes)
    });
    let takes = planned_runs?;
    let size = body
        .bounding_box()
        .map_or(0.0, |b| (b.max() - b.min()).length());
    // every piece is found on the body as given, before any is cut
    let mut pieces = Vec::with_capacity(runs.len());
    for (k, (end, run)) in runs.iter_mut().enumerate() {
        let end = &At { end, since };
        let piece = if run.out.concave {
            filled(body, run, size, end, cx)?
        } else {
            let of = taken(body, run, (size, opts.wall_foot), end, cx)?;
            // where the piece is all the prism holds, the prism takes the same, and shares no trimmed
            // face with the part, whose traces a second Boolean would have to find again
            of.prism.filter(|_| takes).unwrap_or(of.piece)
        };
        if alone {
            pieces.push((k, piece));
            continue;
        }
        for (at, out) in run.past() {
            let block = beyond_plane(&run.out, (at, out), 8.0 * run.far(size), end, cx)?;
            let met = counted(since, cx, |cx| {
                boolean(&piece, &block, BooleanOp::Intersect, cx)
            });
            pieces.push((k, step(met, end, RunOnWhy::NotCut, cx)?.body));
        }
    }
    // picks that meet, or that stop, are one blend, and what the run-ons take past their ends goes
    // from it
    let mut passes = crate::made_corner::Passes::default();
    let mut out = body.clone();
    // what is said of an entity used up (a pick) stands; the rest goes on to what later cuts make of it
    let (mut said, mut of_body) = (Vec::new(), Vec::new());
    reading(since, cx, |budget, cx| {
        fills_apart(body, asks, &runs, &pieces, budget, cx)
    })?;
    if alone {
        said.clone_from(&checked.said);
    } else {
        let first = noted(
            since,
            cx,
            |cx| crate::insert::blend_unplaced(body, asks, opts, cx),
            |m| m.done.report.work,
        )?;
        out = first.done.body;
        passes.end(
            first.done.changes,
            first.made,
            first.corners,
            Vec::new(),
            &out,
        );
        (said, of_body) = first
            .done
            .report
            .warnings
            .into_iter()
            .partition(|w| crate::split_back::gone(&out, w.entity));
    }
    let tolerance = cx.doc.resolution().approx();
    for (k, piece) in &pieces {
        let Some((end, run)) = runs.get(*k) else {
            continue;
        };
        let end = &At { end, since };
        let how = if run.out.concave {
            BooleanOp::Union
        } else {
            BooleanOp::Subtract
        };
        // where an edge of the part ends within the zone of the section, the Boolean samples its foot:
        // `Owed::NurbsEdgeFoot` on the ribs, which the traced route proved (row PF9873)
        let cut = counted(since, cx, |cx| boolean(&out, piece, how, cx));
        let done = step(cut, end, RunOnWhy::NotCut, cx)?;
        of_body = carried(&of_body, None, &done.changes, &done.body);
        of_body.extend(done.report.warnings);
        passes.cut(&done.changes, &done.body);
        // the faces on the blend's own surface, among those the piece left
        let blend = run
            .definition(body, cx)
            .ok_or_else(|| refused(end, RunOnWhy::NotCut))?;
        let mut made: Vec<MadeFace> = Vec::new();
        reading(since, cx, |budget, cx| {
            for f in done.body.faces().map(scx_brep::Face::id) {
                let new = done.changes.faces.origins(f).is_some_and(|from| {
                    from.iter().next().is_some()
                        && from.iter().all(|o| matches!(o, Origin::Operand(..)))
                });
                if !new {
                    continue;
                }
                match scx_bodyq::face_uv(&done.body, f, run.out.face_point, budget, cx.stop) {
                    Ok(foot) if foot.gap <= tolerance => made.push(MadeFace {
                        wedge: None,
                        face: f,
                        edge: run.out.edge,
                        chain: *k,
                        ask: run.ask,
                        blend: blend.clone(),
                    }),
                    Ok(_) => {}
                    Err(e) => failure(e, end.edge, cx)?,
                }
            }
            Ok(())
        })?;
        // a stretch taken from a finished blend may only make one of its faces longer
        if made.is_empty() && alone {
            return Err(refused(end, RunOnWhy::NotCut));
        }
        out = done.body;
        passes.end(done.changes, made, Vec::new(), Vec::new(), &out);
    }
    let (Some(changes), made, corners) = passes.into_parts() else {
        return Err(refused(first, RunOnWhy::NotCut));
    };
    let changes = own(changes, &made);
    said.append(&mut of_body);
    said.extend(settle(&mut out, cx.scratch, mark));
    said.sort();
    said.dedup();
    within_budget(since, cx)?;
    let work = cx.scratch.charged().saturating_sub(since);
    let report = Report::new(said, Vec::new(), Vec::new(), work);
    Ok(Blended::new(Done::new(out, changes, report), made, corners))
}

/// The run of the edge `e` of `ask`, both its ends read, or why it can't be built.
fn planned(
    body: &Brep,
    ask: &BlendAsk,
    (e, at): (EdgeId, usize),
    of: &[&(BlendEnd, EndStyle)],
    (end, keep, opts): (&BlendEnd, bool, &BlendOptions),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Run, InsertError> {
    let kind = match (&ask.size, ask.section) {
        (crate::Size::Radius(_), Section::Circle) => Kind::Round,
        (crate::Size::Chamfer(_), Section::Chord) => Kind::Chamfer,
        _ => return Err(refused(end, RunOnWhy::Section)),
    };
    let size = ask.size.scale().mm();
    let Some(w) = wedge_on_line(body, e, size, budget, cx)? else {
        return Err(refused(end, RunOnWhy::NotStraight));
    };
    // between two flat faces every chamfer is two distances back from the edge, however it was measured
    let (laid, by_face) = match kind {
        Kind::Round => (one(&w, kind, size), ask.clone()),
        Kind::Chamfer => {
            let Some(backs) = crate::round_into_wall::backs_of(&w, &ask.size) else {
                return Err(refused(end, RunOnWhy::Section));
            };
            let [first, second] = backs.map(Length::from_mm);
            let [along, _] = w.faces;
            let size = crate::Size::Chamfer(crate::Chamfer::Distances {
                first,
                second,
                along,
            });
            let by_face = BlendAsk {
                edges: ask.edges.clone(),
                size,
                section: ask.section,
            };
            (one_apart(&w, backs), by_face)
        }
    };
    let Some(mut out) = laid else {
        return Err(refused(end, RunOnWhy::Section));
    };
    // where a side stands across the band the blend stops at its foot, a section of its own
    let mut kept = None;
    if opts.wall_foot == WallFoot::Stop
        && let Some(far) = crate::outline::foot_beside(body, &by_face, (e, &[]), budget, cx.stop)?
        && !far.outer
    {
        return Err(refused(end, RunOnWhy::MeetsWall));
    }
    if kind == Kind::Round
        && keep
        && !w.concave
        && let Some(rim) = far_rim(body, &out, (w.end - w.start).length(), size, budget, cx)?
        && crate::insert::keeps_far_edge(body, ask, opts, budget, cx)?
    {
        kept = Some(
            rest_on(body, &mut out, rim, size).ok_or_else(|| refused(end, RunOnWhy::Section))?,
        );
    }
    let ending = |v: VertexId| {
        let Some((x, style)) = of.iter().find(|(x, _)| x.vertex == v) else {
            // another pick meets it there: the two are one blend, which this end is not
            return Ok(Ending::Square);
        };
        Ok(match (style, &x.default, &x.choice) {
            (EndStyle::RunOn, ..) => Ending::On,
            (_, EndsNow::Square, _) => Ending::Square,
            (_, _, EndChoice::None(NoChoice::EndsOnFace)) => Ending::Out,
            (_, EndsNow::OnFace { plane: Some(p) }, _) => Ending::At(*p),
            _ => return Err(refused(end, RunOnWhy::OtherEnd)),
        })
    };
    // the section's normal runs from the edge's start to its end
    let ends = [ending(w.vertices[0])?, ending(w.vertices[1])?];
    let length = (w.end - w.start).length();
    // a blend that ends on a face across, a curved one, may end short of the plane through the edge's end:
    // what is taken past the end then starts in the pick's own stretch (row PF13367), which the blend takes
    // anyway: all of it, or beside a joint with another pick, whose corner is the blend's to shape, all
    // but the blend's own reach, and half at least
    let corner = out.reach;
    let own = |v: VertexId| of.iter().find(|(x, _)| x.vertex == v);
    let start = |v: VertexId, other: VertexId| match own(v) {
        Some((x, EndStyle::RunOn)) if matches!(x.default, EndsNow::OnFace { .. }) => {
            if own(other).is_none() {
                (0.5 * length).max(length - corner)
            } else {
                length
            }
        }
        _ => 0.0,
    };
    let [first, last] = w.vertices;
    let back = [start(first, last), start(last, first)];
    Ok(Run {
        out,
        ask: at,
        length,
        kept,
        ends,
        back,
        flush: [false; 2],
    })
}

/// The far edge of one of the faces of `out` that its ball rolls past, where the ball rests on it
/// instead (Brett D134's outer edges, as [`crate::outline`] keeps them): a sharp convex line along
/// the whole of the pick, `length` long, nearer than the ball's contact on that face.
// perf: the ends of the two faces' edges against the pick's line
pub(crate) fn far_rim(
    body: &Brep,
    out: &RunOut,
    length: f64,
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<EdgeId>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let along = out.x.cross(out.y);
    for f in out.faces {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            crate::opening::pay(budget, cx.stop)?;
            let x = u.edge();
            let EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } = x.shape()
            else {
                continue;
            };
            let at = [x.start().point(), x.end().point()].map(|p| {
                let d = p - out.origin;
                let run = d.dot(along);
                (run, d - along * run)
            });
            let near = at[0].1.length();
            let level = (at[0].1 - at[1].1).length() <= tol;
            let spans = at[0].0.min(at[1].0) <= tol && at[0].0.max(at[1].0) >= length - tol;
            if x.id() == out.edge || !level || !spans || near >= out.reach - tol {
                continue;
            }
            crate::on_edge::walk(x.fins().len() as u64, budget, cx.stop)?;
            let bend = crate::plan::character(body, x.id(), size, budget, cx.stop)
                .map_err(InsertError::Plan)?;
            if bend == crate::plan::Character::Sharp(crate::plan::Bend::Convex) {
                return Ok(Some(x.id()));
            }
        }
    }
    Ok(None)
}

/// The section of `out` as the ball of `r` that touches the far edge `rim` of one of its faces and
/// the other face ([`crate::outline`]'s), its points told anew; `None` where there is no such ball.
pub(crate) fn rest_on(body: &Brep, out: &mut RunOut, rim: EdgeId, r: f64) -> Option<Kept> {
    let on = body.edge(rim)?;
    let p = on.start().point() - out.origin;
    let p = [p.dot(out.x), p.dot(out.y)];
    let Cut::Round { t0, t1, .. } = out.section else {
        return None;
    };
    let reach = fmath::hypot(t0[0], t0[1]);
    let dirs = [t0, t1].map(|t| [t[0] / reach, t[1] / reach]);
    let faces: Vec<FaceId> = on.fins().map(|f| f.face).collect();
    let narrow = out.faces.iter().position(|f| faces.contains(f))?;
    let u = *dirs.get(1 - narrow)?;
    let other = *dirs.get(narrow)?;
    // into the corner, square to the face the ball stays on
    let sin = u[0] * other[1] - u[1] * other[0];
    let n = if sin > 0.0 {
        [-u[1], u[0]]
    } else {
        [u[1], -u[0]]
    };
    let dot = |a: [f64; 2], b: [f64; 2]| a[0] * b[0] + a[1] * b[1];
    let along = dot(u, p);
    let under = along * along - dot(p, p) + 2.0 * r * dot(n, p);
    if under.is_nan() || under <= 0.0 {
        return None;
    }
    let t = along + under.sqrt();
    let centre = [t * u[0] + r * n[0], t * u[1] + r * n[1]];
    let rail = [t * u[0], t * u[1]];
    let feet = if narrow == 0 { [p, rail] } else { [rail, p] };
    let angle = |q: [f64; 2]| fmath::atan2(q[1] - centre[1], q[0] - centre[0]);
    let mut sweep = angle(feet[1]) - angle(feet[0]);
    if sweep > core::f64::consts::PI {
        sweep -= core::f64::consts::TAU;
    } else if sweep < -core::f64::consts::PI {
        sweep += core::f64::consts::TAU;
    }
    // from the edge along the bisector to the ball
    let (_, bisector) = (Vec3::new(dirs[0][0], dirs[0][1], 0.0)
        + Vec3::new(dirs[1][0], dirs[1][1], 0.0))
    .length_and_unit()?;
    let bis = [bisector.x, bisector.y];
    let m = dot(bis, centre);
    let gap = m * m - dot(centre, centre) + r * r;
    let face_at = m - gap.max(0.0).sqrt();
    if face_at.is_nan() || face_at <= 0.0 {
        return None;
    }
    let old = (out.face_point - out.inside) * 2.0;
    let mid = out.face_point - old;
    let way = out.x * bis[0] + out.y * bis[1];
    out.inside = mid + way * (face_at / 2.0);
    out.face_point = mid + way * face_at;
    let Cut::Round { behind, .. } = out.section else {
        return None;
    };
    out.section = Cut::Round {
        t0: feet[0],
        t1: feet[1],
        centre,
        sweep,
        behind,
    };
    Some(Kept {
        rim,
        centre,
        radius: r,
    })
}

impl Run {
    /// How far past the ends of a part `size` across its prism goes.
    fn far(&self, size: f64) -> f64 {
        2.0 * (size + self.out.reach + self.length)
    }

    /// Where its prism starts and ends along the edge, `far` past an end it does not stop at.
    fn reach_along(&self, far: f64) -> [f64; 2] {
        let past = |e: Ending| match e {
            Ending::Square => 0.0,
            Ending::On | Ending::Out | Ending::At(_) => far,
        };
        [-past(self.ends[0]), self.length + past(self.ends[1])]
    }

    /// Where what is taken past its ends starts, each with the way it goes: at the end, or as far back in the
    /// pick's own stretch as [`Run::back`] says.
    fn past(&self) -> Vec<(Point3, Vec3)> {
        let along = self.out.x.cross(self.out.y);
        let ends = [
            (self.out.origin + along * self.back[0], -along),
            (
                self.out.origin + along * (self.length - self.back[1]),
                along,
            ),
        ];
        self.ends
            .iter()
            .zip(ends)
            .filter(|(e, _)| matches!(e, Ending::On))
            .map(|(_, at)| at)
            .collect()
    }

    /// The prism's section, `far` out past each face's plane that is not [`Run::flush`].
    fn outline(&self, far: f64) -> Option<Vec<Segment>> {
        let p = |c: [f64; 2]| Point2::new(c[0], c[1]);
        let line = |a: [f64; 2], b: [f64; 2]| Segment::Line {
            start: p(a),
            end: p(b),
        };
        let go = |a: [f64; 2], d: [f64; 2], by: f64| [a[0] + d[0] * by, a[1] + d[1] * by];
        let unit = |d: [f64; 2]| {
            let len = fmath::hypot(d[0], d[1]);
            (len > 0.0).then(|| [d[0] / len, d[1] / len])
        };
        if self.flush != [false; 2] {
            return self.flush_outline(far);
        }
        match self.out.section {
            Cut::Triangle([_, a, b]) => {
                // all of the outer side of the chamfer's plane; the section runs edge, a, b
                let along = unit([b[0] - a[0], b[1] - a[1]])?;
                let out = [-along[1], along[0]];
                let (a, b) = (go(a, along, -far), go(b, along, far));
                let (c, d) = (go(b, out, far), go(a, out, far));
                Some(vec![line(a, b), line(b, c), line(c, d), line(d, a)])
            }
            Cut::Round {
                t0,
                t1,
                centre,
                sweep,
                ..
            } => {
                let n = self
                    .out
                    .normals
                    .map(|n| [n.dot(self.out.x), n.dot(self.out.y)]);
                let mid = unit([n[0][0] + n[1][0], n[0][1] + n[1][1]])?;
                let (b, c) = (go(t1, n[1], far), go(t0, n[0], far));
                let corner = go([0.0, 0.0], mid, 2.0 * far);
                Some(vec![
                    Segment::Arc {
                        centre: p(centre),
                        start: p(t0),
                        end: p(t1),
                        sense: if sweep >= 0.0 {
                            Sense::Forward
                        } else {
                            Sense::Reversed
                        },
                    },
                    line(t1, b),
                    line(b, corner),
                    line(corner, c),
                    line(c, t0),
                ])
            }
        }
    }

    /// [`Run::outline`] where a face's plane ends the section: from its contact on that face back to
    /// the edge, or `far` out where the other side is open.
    fn flush_outline(&self, far: f64) -> Option<Vec<Segment>> {
        let p = |c: [f64; 2]| Point2::new(c[0], c[1]);
        let line = |a: [f64; 2], b: [f64; 2]| Segment::Line {
            start: p(a),
            end: p(b),
        };
        let unit = |d: [f64; 2]| {
            let len = fmath::hypot(d[0], d[1]);
            (len > 0.0).then(|| [d[0] / len, d[1] / len])
        };
        // the section's contacts, and which way it goes out past each face
        let (t, open, first) = match self.out.section {
            Cut::Triangle([_, a, b]) => {
                let u = unit([b[0] - a[0], b[1] - a[1]])?;
                ([a, b], [[-u[0], -u[1]], u], line(a, b))
            }
            Cut::Round {
                t0,
                t1,
                centre,
                sweep,
                ..
            } => {
                let n = self
                    .out
                    .normals
                    .map(|n| [n.dot(self.out.x), n.dot(self.out.y)]);
                let arc = Segment::Arc {
                    centre: p(centre),
                    start: p(t0),
                    end: p(t1),
                    sense: if sweep >= 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                };
                ([t0, t1], n, arc)
            }
        };
        // the contact on the plane the section ends at, and the other with its way out
        let ([a, b], [u, v]) = (t, open);
        let (held, from, out) = match self.flush {
            [true, true] => {
                return Some(vec![first, line(b, [0.0; 2]), line([0.0; 2], a)]);
            }
            [true, false] => (a, b, v),
            _ => (b, a, u),
        };
        // back along the flush plane past the edge, and out past the other face
        let back = unit([-held[0], -held[1]])?;
        let sin = out[0] * back[1] - out[1] * back[0];
        let meet = (back[1] * -from[0] + back[0] * from[1]) / sin;
        let mut way = vec![from];
        if sin.abs() > f64::EPSILON && meet > 0.0 && meet < far {
            // the way out comes down on the flush plane
            way.push([from[0] + out[0] * meet, from[1] + out[1] * meet]);
        } else {
            let mid = unit([out[0] + back[0], out[1] + back[1]])?;
            way.push([from[0] + out[0] * far, from[1] + out[1] * far]);
            way.push([mid[0] * 2.0 * far, mid[1] * 2.0 * far]);
            way.push([back[0] * far, back[1] * far]);
        }
        way.push(held);
        if !self.flush[0] {
            way.reverse();
        }
        // from the second contact round to the first
        let mut all = vec![first];
        all.extend(
            way.iter()
                .zip(way.iter().skip(1))
                .map(|(a, b)| line(*a, *b)),
        );
        Some(all)
    }

    /// The blend's definition: the ball or the chord between the two faces' planes, or the ball
    /// on one of them and the far edge kept.
    fn definition(&self, body: &Brep, cx: &Cx<'_>) -> Option<MadeBlend> {
        let Some(kept) = &self.kept else {
            return self.out.blend(body, cx).map(MadeBlend::Rolled);
        };
        let along = self.out.x.cross(self.out.y);
        let rim = body.edge(kept.rim)?;
        let EdgeShape::Curve { curve, .. } = rim.shape() else {
            return None;
        };
        let rests = self
            .out
            .faces
            .into_iter()
            .find(|f| rim.fins().all(|x| x.face != *f))?;
        let foot = self.out.foot(rests)?;
        let face = body.face(rests)?;
        let line = |p: Point3| {
            Line::through(p, p + along * self.length)
                .ok()
                .map(Curve::Line)
        };
        let over = Extent1d::new(0.0, 1.0)?;
        let surface = face.surface().clone();
        let rail = pcurve_of(&line(foot)?, &surface, over, cx.doc.resolution()).ok()?;
        let side = if face.shell(FaceSide::Front).region().is_solid() {
            Side::Front
        } else {
            Side::Back
        };
        let radius = Length::from_mm(kept.radius);
        let centre = self.out.origin + self.out.x * kept.centre[0] + self.out.y * kept.centre[1];
        let round = Cylinder::new(
            Frame::new(centre, along, self.out.x)?,
            radius,
            Sense::Forward,
        )
        .ok()?;
        Some(MadeBlend::OnEdge(EdgeRoll {
            support: Support::new(Arc::new(surface), side, rail),
            rim: kept.rim,
            rim_curve: curve.clone(),
            spine: line(self.out.origin)?,
            size: DefSize::Constant(radius),
            section: Section::Circle,
            round: Some(ExactRound::Cylinder(round)),
        }))
    }
}

/// `made`, a failure of it an answer: a stop, a spent budget or a defect its own, any other the
/// refusal `why` of the run-on at `end`.
fn step<T, E: Into<RunOutWhy>>(
    made: Result<T, E>,
    end: &At<'_>,
    why: RunOnWhy,
    cx: &Cx<'_>,
) -> Result<T, InsertError> {
    made.or_else(|e| {
        failure(e, end.edge, cx)?;
        Err(refused(end, why))
    })
}

fn failure(e: impl Into<RunOutWhy>, edge: EdgeId, cx: &Cx<'_>) -> Result<(), InsertError> {
    let cause = e.into();
    match cause.kind() {
        kind if stops(kind) => Err(stopped(kind, cx)),
        ErrorKind::Defect => Err(InsertError::RunOutDefect {
            edge,
            cause: Box::new(cause),
        }),
        _ => Ok(()),
    }
}

/// The piece of `body`, `size` across, that `run` takes: its material in the prism joined to the
/// pick's corner. A wall it would take under [`WallFoot::CutUnder`] makes `run` flush with the face it
/// stands on.
// perf: a second pair of Booleans where a wall stands there and is cut under
fn taken(
    body: &Brep,
    run: &mut Run,
    (size, wall_foot): (f64, WallFoot),
    end: &At<'_>,
    cx: &mut Cx<'_>,
) -> Result<Taken, InsertError> {
    let (of, changes) = met(body, run, size, end, cx)?;
    let walls = beyond(body, &of.piece, &changes, run, end, cx)?;
    if walls == [false; 2] {
        keeps_walls(body, run, (&of.piece, &changes))?;
        return Ok(of);
    }
    if wall_foot != WallFoot::CutUnder {
        return Err(refused(end, RunOnWhy::MeetsWall));
    }
    run.flush = walls;
    let (of, changes) = met(body, run, size, end, cx)?;
    if beyond(body, &of.piece, &changes, run, end, cx)? != [false; 2] {
        return Err(refused(end, RunOnWhy::MeetsWall));
    }
    keeps_walls(body, run, (&of.piece, &changes))?;
    Ok(of)
}

/// What a run takes of the part.
struct Taken {
    /// The piece of the part in the prism that holds the pick's own corner.
    piece: Brep,
    /// The prism, where that piece is all of the part in it.
    prism: Option<Brep>,
}

/// The piece of `body` in the prism of `run` that holds the pick's own corner, and the cut's changes.
fn met(
    body: &Brep,
    run: &Run,
    size: f64,
    end: &At<'_>,
    cx: &mut Cx<'_>,
) -> Result<(Taken, Changes), InsertError> {
    let far = run.far(size);
    let outline = run
        .outline(far)
        .ok_or_else(|| refused(end, RunOnWhy::Section))?;
    let tool = tool(run, outline, far, end, cx)?;
    let met = counted(end.since, cx, |cx| {
        boolean(body, &tool, BooleanOp::Intersect, cx)
    });
    let met = step(met, end, RunOnWhy::NotCut, cx)?;
    let Some(piece) = reading(end.since, cx, |budget, cx| {
        piece_holding(&met.body, run.out.inside, run.out.edge, budget, cx)
    })?
    else {
        return Err(refused(end, RunOnWhy::NotCut));
    };
    let solids = met.body.regions().filter(|r| r.is_solid()).count();
    let prism = (solids == 1).then_some(tool);
    Ok((Taken { piece, prism }, met.changes))
}

/// The prism of `run` with the section `outline`: to each of its ends, or `far` past it.
fn tool(
    run: &Run,
    outline: Vec<Segment>,
    far: f64,
    end: &At<'_>,
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    let p = &run.out;
    let along = p.x.cross(p.y);
    let shape = || refused(end, RunOnWhy::Section);
    let frame = Frame::new(p.origin, along, p.x).ok_or_else(shape)?;
    let region = Region::new(outline, Vec::new(), cx.doc.resolution()).map_err(|_| shape())?;
    let [a, z] = run.reach_along(far);
    let span = Span::new(Length::from_mm(a), Length::from_mm(z));
    let made = noted(
        end.since,
        cx,
        |cx| scx_make::extrude(&region, &frame, span, cx),
        |_| 0,
    );
    let mut tool = step(made, end, RunOnWhy::NotCut, cx)?.body;
    for (e, out) in run.ends.iter().zip([-along, along]) {
        let Ending::At(plane) = e else { continue };
        let z = Vec3::from(plane.frame().z());
        let z = if z.dot(out) < 0.0 { -z } else { z };
        let block = beyond_plane(p, (plane.frame().origin(), z), 4.0 * far, end, cx)?;
        let cut = counted(end.since, cx, |cx| {
            boolean(&tool, &block, BooleanOp::Subtract, cx)
        });
        tool = step(cut, end, RunOnWhy::NotCut, cx)?.body;
    }
    Ok(tool)
}

/// The air an inside pick's run fills: its section between the parts standing behind the two faces
/// ([`backing`]), less the part itself, the piece joined to the pick.
fn filled(
    body: &Brep,
    run: &Run,
    size: f64,
    end: &At<'_>,
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    let p = &run.out;
    let far = run.far(size);
    let air = tool(run, p.outline(), far, end, cx)?;
    let left = counted(end.since, cx, |cx| {
        boolean(&air, body, BooleanOp::Subtract, cx)
    });
    let left = step(left, end, RunOnWhy::NotCut, cx)?.body;
    let missed = || refused(end, RunOnWhy::NotCut);
    let mut left = reading(end.since, cx, |budget, cx| {
        piece_holding(&left, p.inside, p.edge, budget, cx)
    })?
    .ok_or_else(missed)?;
    let all = run.reach_along(far);
    let behind = [
        slab_behind(body, run, (0, all), end, cx)?,
        slab_behind(body, run, (1, all), end, cx)?,
    ];
    // the fill ends where the part or either face's stock ends it: only up to there must that stock
    // be whole and square
    let mut stretch = all;
    for b in core::iter::once(&left).chain(behind.iter().map(|b| &b.0)) {
        let [a, z] = reach_of(b, p, end, cx)?;
        stretch = [stretch[0].max(a), stretch[1].min(z)];
    }
    let clear = 0.01 * p.reach;
    let mut stretch = [
        all[0].max(stretch[0] - clear),
        all[1].min(stretch[1] + clear),
    ];
    let zone = cx.doc.resolution().zone().mm();
    let mut held = Vec::new();
    for (k, of) in behind.iter().enumerate() {
        let own = reach_of(&of.0, p, end, cx)?;
        held.push((own, stock(body, run, (k, of), (own, stretch), end, cx)?));
    }
    // an end that leans out carries the fill past where the stock behind that face ends
    let within = stretch;
    for (_, b) in &held {
        let [a, z] = reach_of(b, p, end, cx)?;
        stretch = [stretch[0].min(a.max(all[0])), stretch[1].max(z.min(all[1]))];
    }
    for (k, (of, (own, held))) in behind.iter().zip(held).enumerate() {
        let short = (own[0] < within[0] && stretch[0] < within[0] - zone)
            || (own[1] > within[1] && stretch[1] > within[1] + zone);
        // perf: the other face's stock is cut and carried out again, only beside an end that leans out
        let held = if short {
            stock(body, run, (k, of), (own, stretch), end, cx)?
        } else {
            held
        };
        let met = counted(end.since, cx, |cx| {
            boolean(&left, &held, BooleanOp::Intersect, cx)
        });
        left = step(met, end, RunOnWhy::NotCut, cx)?.body;
    }
    reading(end.since, cx, |budget, cx| {
        piece_holding(&left, p.inside, p.edge, budget, cx)
    })?
    .ok_or_else(missed)
}

/// What stands behind the `k`th face of `run` ([`backing`]), `of` all of it there and `own` how far that
/// reaches along the edge, cut to `stretch`.
fn stock(
    body: &Brep,
    run: &Run,
    (k, of): (usize, &(Brep, Behind)),
    (own, stretch): ([f64; 2], [f64; 2]),
    end: &At<'_>,
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    // perf: one Boolean more for a face whose stock goes on past the fill
    if own[0] < stretch[0] || own[1] > stretch[1] {
        let cut = slab_behind(body, run, (k, stretch), end, cx)?;
        backing(&cut, run, end, cx)
    } else {
        backing(of, run, end, cx)
    }
}

/// How far `b` reaches along the edge of `p`, from its start.
fn reach_of(b: &Brep, p: &RunOut, end: &At<'_>, cx: &mut Cx<'_>) -> Result<[f64; 2], InsertError> {
    let shape = || refused(end, RunOnWhy::Section);
    let frame = Frame::new(p.origin, p.x.cross(p.y), p.x).ok_or_else(shape)?;
    let map = frame.to_affine().inverse().ok_or_else(shape)?;
    let mut draft = b.edit();
    let placed = draft.transform(&map, cx.doc);
    step(placed, end, RunOnWhy::NotCut, cx)?;
    let (placed, _) = draft.finish(cx.doc).map_err(|_| shape())?;
    let of = scx_bodyq::tight_body_box(&placed, cx);
    let of = step(of, end, RunOnWhy::NotCut, cx)?;
    Ok([of.z_min(), of.z_max()])
}

/// The part right behind the `k`th face of `run`, a hundredth of the reach deep, over the band the
/// section covers and from `a` to `z` along the edge: the piece of it at the pick, and the slab.
fn slab_behind(
    body: &Brep,
    run: &Run,
    (k, [a, z]): (usize, [f64; 2]),
    end: &At<'_>,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Behind), InsertError> {
    let p = &run.out;
    let bare = || refused(end, RunOnWhy::Unbacked);
    let along = p.x.cross(p.y);
    let contact = match p.section {
        Cut::Triangle([_, a, b]) => [a, b],
        Cut::Round { t0, t1, .. } => [t0, t1],
    };
    let to = contact.get(k).ok_or_else(bare)?;
    let (band, into) = (p.x * to[0] + p.y * to[1])
        .length_and_unit()
        .ok_or_else(bare)?;
    let into = Vec3::from(into);
    let n = *p.normals.get(k).ok_or_else(bare)?;
    let depth = 0.01 * p.reach;
    // x along the edge and y square to it in the face, the normal out
    let side = n.cross(along);
    let y = into.dot(side) * band;
    let corners = if y < 0.0 {
        [[a, y], [z, y], [z, 0.0], [a, 0.0]]
    } else {
        [[a, 0.0], [z, 0.0], [z, y], [a, y]]
    };
    let sides: Vec<Segment> = (0..4)
        .filter_map(|i| {
            let (a, b) = (corners.get(i)?, corners.get((i + 1) % 4)?);
            Some(Segment::Line {
                start: Point2::new(a[0], a[1]),
                end: Point2::new(b[0], b[1]),
            })
        })
        .collect();
    let frame = Frame::new(p.origin, n, along).ok_or_else(bare)?;
    let region = Region::new(sides, Vec::new(), cx.doc.resolution())
        .map_err(|_| refused(end, RunOnWhy::Section))?;
    let span = Span::new(Length::from_mm(-depth), Length::from_mm(0.0));
    let slab = noted(
        end.since,
        cx,
        |cx| scx_make::extrude(&region, &frame, span, cx),
        |_| 0,
    );
    let slab = step(slab, end, RunOnWhy::NotCut, cx)?.body;
    let met = counted(end.since, cx, |cx| {
        boolean(body, &slab, BooleanOp::Intersect, cx)
    });
    let met = step(met, end, RunOnWhy::NotCut, cx)?.body;
    let under = p.origin + along * (0.5 * run.length) + into * (0.5 * band) - n * (0.5 * depth);
    let behind = reading(end.since, cx, |budget, cx| {
        piece_holding(&met, under, p.edge, budget, cx)
    })?
    .ok_or_else(bare)?;
    let slab = Slab {
        origin: p.origin,
        x: along,
        y: side,
        rect: corners,
        levels: [-depth, 0.0],
        shift: n * depth,
    };
    Ok((
        behind,
        Behind {
            slab,
            n,
            band: (into, band),
        },
    ))
}

/// The slab of [`slab_behind`]: its shape, the face's normal, and the way into the face with the
/// band's width.
struct Behind {
    slab: Slab,
    n: Vec3,
    band: (Vec3, f64),
}

/// The part right behind the `k`th face of `run` ([`slab_behind`]) and all that lies over it out to
/// twice the section's reach: where a fill stands on that face or on what goes on in its plane.
/// Joined to the pick, so that nothing starts again past a gap, and whole across the band from end
/// to end; else [`RunOnWhy::Unbacked`]. Each side goes on in its own plane, so an end that leans ends
/// the fill where it leans to. Refused too where the part is thinner than the slab, or a side there is
/// neither square to the face nor flat ([`flat_sided`]).
fn backing(
    (behind, of): &(Brep, Behind),
    run: &Run,
    end: &At<'_>,
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    let p = &run.out;
    let bare = || refused(end, RunOnWhy::Unbacked);
    let zone = cx.doc.resolution().approx().mm();
    let prism = reading(end.since, cx, |budget, cx| {
        slab_is_prism(behind, &of.slab, p.edge, budget, cx)
    })?;
    let [a, b] = p.normals;
    // Where the faces open wider than square, the slab square to one dips under the other.
    // perf: one Boolean more beside such an edge
    let own;
    let behind = if a.dot(b) > OUT {
        own = apart(behind, of, run, end, cx)?;
        &own
    } else {
        behind
    };
    if !prism && !flat_sided(behind, of, cx)? {
        return Err(bare());
    }
    let top = whole_band(behind, (p.origin, of.n), of.band, zone).ok_or_else(bare)?;
    let up = scx_local::Motion::Translate(of.n * (2.0 * p.reach));
    let moved = counted(end.since, cx, |cx| {
        scx_local::move_faces_unread(behind, &[top], up, cx)
    });
    Ok(step(moved, end, RunOnWhy::NotCut, cx)?.body)
}

/// `behind` without what lies under the run's other face. The slab is square to its own face, so where the
/// two open wider than square its foot dips under the other's plane. That takes in a sliver of the part
/// there, which goes on where this stock has ended (a base past the end of a drafted gusset on it), and
/// carried out square it would miss the wedge of the fill beside the edge. Cut off at the other's plane,
/// it goes on along it.
fn apart(
    behind: &Brep,
    of: &Behind,
    run: &Run,
    end: &At<'_>,
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    let p = &run.out;
    let bare = || refused(end, RunOnWhy::Unbacked);
    let other = p.normals.iter().min_by(|a, b| {
        let along = |n: &Vec3| n.dot(of.n);
        along(a).total_cmp(&along(b))
    });
    let other = *other.ok_or_else(bare)?;
    let half = 2.0
        * of.slab
            .rect
            .as_flattened()
            .iter()
            .fold(0.0, |m: f64, x| m.max(x.abs()));
    let under = beyond_plane(p, (p.origin, -other), half, end, cx)?;
    let left = counted(end.since, cx, |cx| {
        boolean(behind, &under, BooleanOp::Subtract, cx)
    });
    let left = step(left, end, RunOnWhy::NotCut, cx)?.body;
    let (into, band) = of.band;
    let along = of.slab.x * (0.5 * run.length);
    let middle = p.origin + along + into * (0.5 * band) - of.slab.shift * 0.5;
    reading(end.since, cx, |budget, cx| {
        piece_holding(&left, middle, p.edge, budget, cx)
    })?
    .ok_or_else(bare)
}

/// Whether `behind` is all of planes, each a cap on one level of its slab or a side with an edge on
/// both, nearer to square to the face than to its plane: its top moved out, every side goes on in its
/// own plane, whichever way it leans (a gusset's slope beside its drafted side). One that leans further
/// is no end of the face but its neighbour turned back.
fn flat_sided(behind: &Brep, of: &Behind, cx: &mut Cx<'_>) -> Result<bool, InsertError> {
    let zone = cx.doc.resolution().zone().mm();
    let level = |q: Point3| {
        let h = (q - of.slab.origin).dot(of.n);
        of.slab.levels.iter().position(|l| (h - l).abs() <= zone)
    };
    let mut budget = cx.budget();
    let mut flat = true;
    for f in behind.faces() {
        // the level each edge runs on, `None` for one from level to level
        let mut on: Vec<Option<usize>> = Vec::new();
        for u in f.uses() {
            let ends = [u.edge().start().point(), u.edge().end().point()].map(level);
            let [Some(a), Some(b)] = ends else {
                return Ok(false);
            };
            on.push((a == b).then_some(a));
        }
        let cap = |l: usize| on.iter().all(|x| *x == Some(l));
        let side = [0, 1].iter().all(|l| on.contains(&Some(*l)));
        if !(cap(0) || cap(1) || side) {
            return Ok(false);
        }
        // a NURBS face is proved a plane, a plane read as it is
        let plane = crate::flat::Flats::default().plane(behind, f.id(), 0, &mut budget, cx)?;
        let stands = |p: Plane| {
            let n = Vec3::from(p.frame().z());
            // one along the edge is no end: the band's own sides, or the other face's plane
            n.dot(of.slab.x).abs() <= OUT || n.dot(of.n).abs() <= FRAC_1_SQRT_2
        };
        if !plane.is_some_and(|p| !side || stands(p)) {
            flat = false;
            break;
        }
    }
    cx.scratch.note_charged(budget.uncounted());
    Ok(flat)
}

/// The face of `behind` on the plane through the point and square to the unit of `plane`, where it
/// is one piece whole across the band along the edge, `band` wide from the point `into` the face: one
/// loop, which leaves each long side of the band once. `None` for any other.
fn whole_band(
    behind: &Brep,
    (origin, n): (Point3, Vec3),
    (into, band): (Vec3, f64),
    zone: f64,
) -> Option<FaceId> {
    let mut top = behind.faces().filter(|f| {
        f.uses()
            .all(|u| (u.edge().start().point() - origin).dot(n).abs() <= zone)
    });
    let (Some(top), None) = (top.next(), top.next()) else {
        return None;
    };
    let mut loops = top.loops();
    let (Some(rim), None) = (loops.next(), loops.next()) else {
        return None;
    };
    // which long side each edge runs along
    let on: Vec<Option<bool>> = rim
        .uses()
        .map(|u| {
            let e = u.edge();
            let straight = matches!(e.shape(), EdgeShape::Curve { curve, .. }
                if curve.as_line().is_some() || matches!(curve, Curve::Line(_)));
            let at = [e.start().point(), e.end().point()].map(|q| (q - origin).dot(into));
            let on = |d: f64| straight && at.iter().all(|x| (x - d).abs() <= zone);
            if on(0.0) {
                Some(false)
            } else {
                on(band).then_some(true)
            }
        })
        .collect();
    let once = |side: bool| {
        let before = on.iter().rev().take(1).chain(&on);
        before
            .zip(&on)
            .filter(|(before, now)| **now == Some(side) && before != now)
            .count()
            == 1
    };
    (once(false) && once(true)).then(|| top.id())
}

/// All that lies past the plane through `at` square to the unit `out`, a block `half` high standing
/// on it, about the section of `p`.
fn beyond_plane(
    p: &RunOut,
    (at, out): (Point3, Vec3),
    half: f64,
    end: &At<'_>,
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    let shape = || refused(end, RunOnWhy::Section);
    let foot = p.origin - out * (p.origin - at).dot(out);
    let x = p.x - out * p.x.dot(out);
    let x = if x.length() > 0.5 {
        x
    } else {
        p.y - out * p.y.dot(out)
    };
    let frame = Frame::new(foot, out, x).ok_or_else(shape)?;
    let corner = [[-half, -half], [half, -half], [half, half], [-half, half]];
    let sides = (0..4)
        .filter_map(|i| {
            let (a, b) = (corner.get(i)?, corner.get((i + 1) % 4)?);
            Some(Segment::Line {
                start: Point2::new(a[0], a[1]),
                end: Point2::new(b[0], b[1]),
            })
        })
        .collect();
    let region = Region::new(sides, Vec::new(), cx.doc.resolution()).map_err(|_| shape())?;
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(half));
    let made = noted(
        end.since,
        cx,
        |cx| scx_make::extrude(&region, &frame, span, cx),
        |_| 0,
    );
    Ok(step(made, end, RunOnWhy::NotCut, cx)?.body)
}

/// Whether nothing of the request is filled where one of the `pieces` is taken, nor taken where one
/// is filled: which goes first would else decide the body ([`RunOnWhy::MeetsOtherBlend`]). By their
/// boxes, a pick's four sizes about its edge.
fn fills_apart(
    body: &Brep,
    asks: &[BlendAsk],
    runs: &[(&BlendEnd, Run)],
    pieces: &[(usize, Brep)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    let zone = cx.doc.resolution().approx().mm();
    let fills = |k: &usize| runs.get(*k).is_some_and(|(_, r)| r.out.concave);
    let apart = |a: Option<scx_num::extent3d::Extent3d>, piece: &Brep| {
        a.zip(piece.bounding_box())
            .is_some_and(|(a, b)| a.are_disjoint(&b, zone))
    };
    let meets = |k: usize| {
        runs.get(k).map_or(Ok(()), |(end, _)| {
            Err(refused(end, RunOnWhy::MeetsOtherBlend))
        })
    };
    for (i, (k, a)) in pieces.iter().enumerate() {
        for (other, b) in pieces.iter().skip(i + 1) {
            if fills(k) != fills(other) && !apart(a.bounding_box(), b) {
                return meets(*k);
            }
        }
    }
    for ask in asks {
        let size = ask.size.scale().mm();
        for &e in &ask.edges {
            let concave = crate::carry_on::concave_edge(body, e, size, budget, cx)?;
            let about = body
                .edge(e)
                .and_then(scx_brep::Edge::bounding_box)
                .and_then(|b| b.expanded(4.0 * size));
            for (k, piece) in pieces {
                if concave != Some(fills(k)) && !apart(about, piece) {
                    return meets(*k);
                }
            }
        }
    }
    Ok(())
}

/// How far a face goes along a direction.
#[derive(Clone, Copy)]
struct Reach {
    /// Out past the plane of one of the pick's faces.
    out: f64,
    /// The least and the greatest place along the edge's line, from its start.
    along: [f64; 2],
    /// How far off the bounds may be: the greatest accuracy recorded on the face and about it.
    within: f64,
}

/// How far each face of `piece` reaches along the outward normal `n` and along `along`, from
/// `origin`: the ends of a flat face between straight edges, else the certified box of the face in
/// the frame of the two.
// perf: the tight box of each face with a curve about it, on a copy of the piece in that frame
fn reaches(
    piece: &Brep,
    (origin, along, n): (Point3, Vec3, Vec3),
    end: &At<'_>,
    cx: &mut Cx<'_>,
) -> Result<Vec<Reach>, InsertError> {
    let unread = || refused(end, RunOnWhy::NoOuterSide);
    let polygon = |face: &scx_brep::Face<'_>| {
        matches!(face.surface(), Surface::Plane(_))
            && face.uses().all(|u| {
                matches!(
                    u.edge().shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            })
    };
    let moved = if piece.faces().all(|f| polygon(&f)) {
        None
    } else {
        // x along the edge, z out
        let to = Affine::into_plane_frame(origin, along, n.cross(along)).map_err(|_| unread())?;
        let mut draft = piece.edit();
        draft.transform(&to, cx.doc).map_err(|_| unread())?;
        let (moved, _) = draft
            .finish(cx.doc)
            .map_err(crate::pole_fault::unfinished(cx.doc.resolution()))?;
        Some(moved)
    };
    let mut all = Vec::new();
    for face in piece.faces() {
        let mut r = Reach {
            out: f64::NEG_INFINITY,
            along: [f64::INFINITY, f64::NEG_INFINITY],
            within: face
                .uses()
                .flat_map(|u| {
                    let e = u.edge();
                    [e.accuracy(), e.start().accuracy(), e.end().accuracy()]
                })
                .flatten()
                .map(|r| r.acc.length().mm())
                .fold(face.accuracy().map_or(0.0, |a| a.length().mm()), f64::max),
        };
        let mut take = |out: f64, [from, to]: [f64; 2]| {
            r.out = r.out.max(out);
            r.along = [r.along[0].min(from), r.along[1].max(to)];
        };
        match &moved {
            Some(moved) if !polygon(&face) => {
                let read = scx_bodyq::tight_box(moved, Entity::Face(face.id()), cx);
                let b = step(read, end, RunOnWhy::NoOuterSide, cx)?;
                take(b.max().z, [b.min().x, b.max().x]);
            }
            _ => {
                for u in face.uses() {
                    for q in [u.edge().start().point(), u.edge().end().point()] {
                        let at = (q - origin).dot(along);
                        take((q - origin).dot(n), [at, at]);
                    }
                }
            }
        }
        all.push(r);
    }
    Ok(all)
}

/// Over which of the pick's faces a wall stands: every face of `body` on `piece` that reaches out
/// past the plane of one, if it is no side a run-on may go out to (D168): one past the end it is run
/// on from, and seen from outside, so that nothing is taken across a gap or out of a wall standing
/// there.
///
/// A side the end itself stands at that goes out over the same face as a wall is refused: the
/// section can't go out there and stop there.
///
/// The bounds are the face's certified box and its normals' cone: a face they don't settle is
/// refused.
// perf: two boxes and one normal cone for each face of the piece
#[allow(clippy::too_many_lines)] // one reading of each face
fn beyond(
    body: &Brep,
    piece: &Brep,
    changes: &Changes,
    run: &Run,
    end: &At<'_>,
    cx: &mut Cx<'_>,
) -> Result<[bool; 2], InsertError> {
    let p = &run.out;
    let along = p.x.cross(p.y);
    let zone = cx.doc.resolution().approx().mm();
    // the faces that go on from an end run on from, and whether one goes out over each of the pick's
    let at_ends = body.edge(p.edge).map_or_else(Vec::new, |e| {
        let start = (e.start().point() - p.origin).dot(along).abs() <= zone;
        let (a, z) = if start {
            (e.start(), e.end())
        } else {
            (e.end(), e.start())
        };
        [a, z]
            .into_iter()
            .zip(run.ends)
            .filter(|(_, e)| matches!(e, Ending::On))
            .map(|(v, _)| v)
            .collect()
    });
    let mut beside: BTreeSet<FaceId> = at_ends
        .iter()
        .flat_map(|v| v.edges())
        .flat_map(|o| o.fins().map(|f| f.face).collect::<Vec<_>>())
        .collect();
    for f in p.faces {
        beside.remove(&f);
    }
    let (mut walls, mut goes_out) = ([false; 2], [false; 2]);
    let mut read = Vec::with_capacity(2);
    for n in p.normals {
        read.push(reaches(piece, (p.origin, along, n), end, cx)?);
    }
    let on = run.ends.map(|e| matches!(e, Ending::On));
    for (k, face) in piece.faces().enumerate() {
        let tools = changes
            .faces
            .origins(face.id())
            .is_some_and(|from| from.iter().any(|o| matches!(o, Origin::Operand(..))));
        let of: Vec<(Vec3, Reach)> = p
            .normals
            .into_iter()
            .zip(read.iter().filter_map(|r| r.get(k).copied()))
            .collect();
        // a box is wider than its face by the accuracies recorded there on each side, and by its
        // search's
        let tol = 3.0 * of.iter().fold(zone, |m, (_, r)| m.max(r.within));
        let out: Vec<Vec3> = of
            .iter()
            .filter(|(_, r)| r.out > tol)
            .map(|(n, _)| *n)
            .collect();
        // one of the pick's own faces goes out past the other only as far as the sides it ends at
        let own = p.normals.iter().any(|n| {
            matches!(face.surface(), Surface::Plane(q)
                if Vec3::from(q.frame().z()).cross(*n).length() <= OUT
                    && (q.frame().origin() - p.origin).dot(*n).abs() <= tol)
        });
        if tools || own || out.is_empty() {
            continue;
        }
        let over: Vec<bool> = of.iter().map(|(_, r)| r.out > tol).collect();
        let mark = |all: &mut [bool; 2]| {
            for (w, o) in all.iter_mut().zip(&over) {
                *w |= *o;
            }
        };
        let from_body: Vec<FaceId> = changes.faces.origins(face.id()).map_or_else(
            || vec![face.id()],
            |from| {
                from.iter()
                    .filter_map(|o| match o {
                        Origin::Face(f) => Some(*f),
                        _ => None,
                    })
                    .collect()
            },
        );
        if from_body.iter().any(|f| beside.contains(f)) {
            mark(&mut goes_out);
        }
        let from = of
            .iter()
            .fold(f64::NEG_INFINITY, |m, (_, r)| m.max(r.along[0]));
        let to = of.iter().fold(f64::INFINITY, |m, (_, r)| m.min(r.along[1]));
        // on the end's own plane it is where the side leaves
        if to - from <= tol
            && ((from.abs() <= tol && on[0]) || ((from - run.length).abs() <= tol && on[1]))
        {
            continue;
        }
        let after = from >= run.length - tol;
        if !(on[1] && after || on[0] && to <= tol) {
            mark(&mut walls);
            continue;
        }
        let (axis, half) = face
            .uv_box()
            .and_then(|uv| face.surface().normal_cone_over(uv))
            .and_then(|(axis, half)| Some((Vec3::from(axis.normalized()?), half)))
            .ok_or_else(|| refused(end, RunOnWhy::NoOuterSide))?;
        let axis = if face.shell(FaceSide::Front).region().is_solid() {
            -axis
        } else {
            axis
        };
        // the least cosine of the face's outward normals with `d`
        let least = |d: Vec3| {
            let turn = fmath::atan2(axis.cross(d).length(), axis.dot(d)) + half;
            fmath::cos(turn.min(core::f64::consts::PI))
        };
        let sides: Vec<f64> = out.into_iter().map(least).collect();
        if sides.iter().any(|c| *c < -OUT) {
            return Err(refused(end, RunOnWhy::NoOuterSide));
        }
        let away = if after { along } else { -along };
        if !(sides.iter().any(|c| *c > OUT) || least(away) > OUT) {
            mark(&mut walls);
        }
    }
    if walls.iter().zip(goes_out).any(|(w, g)| *w && g) {
        return Err(refused(end, RunOnWhy::MeetsWall));
    }
    Ok(walls)
}
