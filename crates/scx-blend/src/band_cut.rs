// Written for solidcorex. Apache-2.0.
//! Row `PF1258`, the pin's `BandCutsThePart` (fork #21937, `refuse_blends_cutting_the_part`):
//! a convex round or chamfer that would take all of the part between its rails somewhere
//! along its edge, cutting the part into pieces (a chamfer through the bridge over a slot),
//! is normally refused before the build as [`InsertError::TooLarge`], naming the largest size that
//! keeps the part whole less the fit margin. On a closed circular rim of a spherical
//! pocket, the built boundary can instead establish connectivity ([`closed_mouth`]).
//!
//! **The sections.** At the middles of the pin's 32 equal steps of each asked convex edge
//! ([`STEPS`]), the ball's section ([`crate::trace::sections_along`]: its centre and its feet
//! on the two faces' surfaces, Newton's root without its proof, as the pin's `ball_section_at`
//! solves it; row `PF3811`) keeps material behind it ([`Station::keeps`]) where its middle
//! lies in the part or on its boundary, a body edge crosses the station's plane inside the
//! region between the section and the centre, or the section crosses a face's surface inside
//! the face. A section with none of these takes all of the part between its rails there.
//!
//! **The cut.** A run of such sections cuts the part only where sections either side of it
//! along the edge keep material: a run that reaches an end of the edge blends that end away
//! and leaves the part whole, unless the band runs on past that end along the one asked
//! convex edge going on smoothly from it there, onto sections that keep material
//! ([`kept_beyond`], #21937). At each section of a cutting run the size is halved until the
//! section keeps material, then bisected 40 times ([`BISECTIONS`]); the least over the
//! sections is the fit.
//!
//! **Basis.** Sampled, as the pin's ([`BAND_CUT_BASIS`]): a bridge narrower than a step is
//! not seen. The judgement decides only between this refusal and the build; a section the
//! method cannot read counts as keeping material, so the doubt never refuses a blend.
//! And a station found a cut is judged again by the ball grown from the edge there
//! ([`Judge::edges_own_keeps`], row `PF6158`): its plane can hold another ball, on the faces'
//! extensions, that the solve found instead.
//! The run-on chain's tangents agree within the pin's [`RUNS_ON`].
//!
//! **The sections, read two ways** (row `PF3746`, the decision site
//! [`DecisionSite::BandSectionSolve`]): under `Proofs::Prove` and `Proofs::Defer` each
//! station's section is the trace's first station there, read anew at each station without
//! its proof (row `PF3811`); under `Proofs::Sample` it is the pin's `f64` section solve on the
//! one blend the trace builds for the edge ([`sampled`]).

#![allow(clippy::neg_cmp_op_on_partial_ord)] // `!(a > b)` is NaN-safe

use scx_bodyq::PointClass;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, Fin, UvSide, VertexId};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, DecisionSite, Licence, Owed};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::Boundary;
use scx_surface::blend::{Blend, FeetNear, Section, Size as DefSize};
use scx_surface::{CurveSurfaceHit, Plane, Surface, SurfaceError, intersect_curve};

use crate::plan::FIT_MARGIN;
use crate::trace::SectionNear;

mod sampled;
use crate::{BlendAsk, Chamfer, InsertError, PlanError, Size, TraceError};

/// A loss of material between two stations need not separate the part on a
/// closed rim. The surviving arc can run through the parameter seam; even
/// several arcs can be joined below the cut. For a single circular mouth
/// on a plane, let the ordinary chamfer build settle that question.
/// The rim, where the asks are such a chamfer.
pub(crate) fn closed_mouth(body: &Brep, asks: &[BlendAsk]) -> Option<EdgeId> {
    let [ask] = asks else { return None };
    let [id] = ask.edges.as_slice() else {
        return None;
    };
    if !matches!(ask.size, Size::Chamfer(Chamfer::Equal(_)))
        || !matches!(ask.section, Section::Chord)
        || !single_skin(body)
    {
        return None;
    }
    let edge = body.edge(*id)?;
    let [a, b] = edge.ends();
    if a != b
        || !matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }
        )
    {
        return None;
    }
    let mut uses = edge.uses();
    let (Some(first), Some(second), None) = (uses.next(), uses.next(), uses.next()) else {
        return None;
    };
    let cap = match (first.face().surface(), second.face().surface()) {
        (Surface::Plane(_), Surface::Sphere(_)) => first,
        (Surface::Sphere(_), Surface::Plane(_)) => second,
        _ => return None,
    };
    (cap.lp().uses().len() == 1 && cap.lp().record().is_outer(cap.face().surface()) == Some(false))
        .then_some(*id)
}

fn single_skin(body: &Brep) -> bool {
    body.regions().len() == 2
        && body.shells().len() == 2
        && body.regions().filter(|r| r.is_solid()).count() == 1
}

/// The answer for the chamfer of [`closed_mouth`]'s `rim` on `given`: what was `built`, `cut` the
/// sampled check's refusal, if it made one.
///
/// A lower rail that just reaches a wall leaves the boundary touching itself at a point. Where the
/// stock joins the part elsewhere the body is what was asked for and stands ([`touches_said`] names
/// the point), whether or not the sampled check called some other place a cut. Where the faces fall
/// in more pieces than `given`'s, no edge joining one to the next ([`Pieces`]), the chamfer cuts the
/// part: `cut`, or where the check saw none [`InsertError::RimPinch`] at the point that alone holds
/// two of them together, or [`InsertError::TooLarge`] with no size named where no point does.
///
/// This reads the boundary returned. It does not show that nothing was cut off before that.
pub(crate) fn whole_mouth(
    given: &Brep,
    rim: EdgeId,
    built: Result<crate::Blended, InsertError>,
    cut: Option<InsertError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<crate::Blended, InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    let blend = match built {
        // A build that fails leaves the sampled answer standing, unless its error is final
        // ([`InsertError::is_final`]): that is an answer of its own.
        Err(e) if !e.is_final() => {
            return Err(cut.unwrap_or(e));
        }
        other => other?,
    };
    let body = &blend.done.body;
    if let Some(refused) = cut {
        if !single_skin(body)
            || blend.made.is_empty()
            || !whole_boundary(&blend, budget, stop)?
            || parted(given, rim, body, budget, stop)?.is_some()
        {
            return Err(refused);
        }
        return Ok(blend);
    }
    match parted(given, rim, body, budget, stop)? {
        Some(refused) => Err(refused),
        None => Ok(blend),
    }
}

/// The refusal of `body`, a chamfer of `given`'s `rim`, where its faces fall in more pieces than
/// `given`'s; `None` where they do not, so a separation `given` had is not blamed on the chamfer.
/// Read from the faces and edges, whatever the check would find.
fn parted(
    given: &Brep,
    rim: EdgeId,
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<InsertError>, InsertError> {
    let mut charge = |n: usize| {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(n as u64).map_err(InsertError::Exhausted)
    };
    let now = Pieces::of(body, &mut charge)?;
    if now.count <= 1 {
        return Ok(None);
    }
    let had = Pieces::of(given, &mut charge)?;
    if now.count <= had.count {
        return Ok(None);
    }
    let old = had.held_at(given, &mut charge)?;
    let zone = body.resolution().zone().mm();
    'touch: for at in now.held_at(body, &mut charge)? {
        for was in &old {
            charge(1)?;
            if was.distance(at) <= zone {
                continue 'touch;
            }
        }
        return Ok(Some(InsertError::RimPinch { edge: rim, at }));
    }
    Ok(Some(InsertError::too_large(rim, 0.0)))
}

/// Whether `asks` are three to six whole circles, as the crease trim cuts together (#649): from both ends
/// of a low disc and of its bore the cuts may leave the thin wall between them holding at one point.
fn many_rims(body: &Brep, asks: &[BlendAsk]) -> bool {
    let whole = |e: &EdgeId| {
        body.edge(*e).is_some_and(|e| {
            let [a, b] = e.ends();
            a == b
                && matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                )
        })
    };
    let most = crate::crease::MOST_RIMS;
    asks.len() <= most
        && (3..=most).contains(&asks.iter().map(|a| a.edges.len()).sum::<usize>())
        && asks.iter().flat_map(|a| &a.edges).all(whole)
}

/// `made`, the chamfer of [`closed_mouth`]'s rim on `given` or the blends of [`many_rims`], each point at
/// which it touches itself and `given` did not said
/// ([`WarningKind::Pinched`](scx_brep::op::WarningKind::Pinched)). Asked of
/// the finished operation, as a route that edits the body first drops what its steps say. `spent` is
/// the operation's work before this.
pub(crate) fn touches_said(
    given: &Brep,
    asks: &[BlendAsk],
    mut made: crate::Blended,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<crate::Blended, InsertError> {
    if closed_mouth(given, asks).is_none() && !many_rims(given, asks) {
        return Ok(made);
    }
    let mut budget = cx.budget();
    budget.record(spent);
    let stop = cx.stop;
    let said = made.done.say_pinched_charged(&[given], |n| {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(n as u64).map_err(InsertError::Exhausted)
    });
    let work = budget.used().saturating_sub(spent);
    cx.scratch.note_charged(work);
    made.done = said?;
    made.done.report.work += work;
    Ok(made)
}

/// The faces of a body in the pieces its edges join them in. Two pieces hold together at points at
/// most. A collapsed edge joins nothing: it is a point.
struct Pieces {
    /// The piece of each face.
    of: BTreeMap<FaceId, usize>,
    count: usize,
}

impl Pieces {
    /// `charge` is asked for one before each edge of each face is read, and for the fins of an edge
    /// of more than two as [`fan`] says.
    fn of(
        body: &Brep,
        charge: &mut dyn FnMut(usize) -> Result<(), InsertError>,
    ) -> Result<Self, InsertError> {
        let mut of = BTreeMap::new();
        let mut count = 0;
        let mut expanded = BTreeSet::new();
        for first in body.faces() {
            charge(1)?;
            if of.contains_key(&first.id()) {
                continue;
            }
            of.insert(first.id(), count);
            let mut left = vec![first];
            while let Some(face) = left.pop() {
                for u in face.uses() {
                    charge(1)?;
                    if matches!(u.edge().shape(), EdgeShape::Collapsed) {
                        continue;
                    }
                    let edge = u.edge();
                    fan(edge.id(), edge.fins(), &mut expanded, charge, |f| {
                        if let Entry::Vacant(new) = of.entry(f) {
                            new.insert(count);
                            left.extend(body.face(f));
                        }
                    })?;
                }
            }
            count += 1;
        }
        Ok(Self { of, count })
    }

    /// The points of `body` at which two of its pieces meet, in vertex order: a point loop inside a
    /// face counts, as the face touches there.
    fn held_at(
        &self,
        body: &Brep,
        charge: &mut dyn FnMut(usize) -> Result<(), InsertError>,
    ) -> Result<Vec<Point3>, InsertError> {
        let mut first = BTreeMap::new();
        let mut held = BTreeSet::new();
        for face in body.faces() {
            let Some(&piece) = self.of.get(&face.id()) else {
                continue;
            };
            for u in face.uses() {
                charge(1)?;
                let v = u.start().id();
                if *first.entry(v).or_insert(piece) != piece {
                    held.insert(v);
                }
            }
        }
        let points = held.into_iter().filter_map(|v| body.vertex(v));
        Ok(points.map(scx_brep::Vertex::point).collect())
    }
}

/// The fins of one edge read between two askings of the allowance ([`fan`]).
const FAN: usize = 64;

/// `visit` on the face of each of `edge`'s `fins`, met at one of its uses. The two fins of an
/// ordinary edge are read at each use, within the use's own unit. A longer list would be read once a
/// fin, the square of its length: it is read at the first use only (`expanded` holds the edges done),
/// `charge` asked for each block of [`FAN`] before that block is read.
fn fan(
    edge: EdgeId,
    mut fins: impl ExactSizeIterator<Item = Fin>,
    expanded: &mut BTreeSet<EdgeId>,
    charge: &mut dyn FnMut(usize) -> Result<(), InsertError>,
    mut visit: impl FnMut(FaceId),
) -> Result<(), InsertError> {
    let mut left = fins.len();
    if left <= 2 {
        fins.for_each(|fin| visit(fin.face));
        return Ok(());
    }
    if !expanded.insert(edge) {
        return Ok(());
    }
    while left > 0 {
        let block = left.min(FAN);
        charge(block)?;
        fins.by_ref().take(block).for_each(|fin| visit(fin.face));
        left -= block;
    }
    Ok(())
}

/// Each face bounds the solid on one side, each ordinary edge has two fins (a face on both sides of
/// its own seam gives both) and each old face has an image.
/// A trimmed support can get a fresh id when its seam moves: follow
/// its recorded images before deciding a face was lost.
fn whole_boundary(
    blend: &crate::Blended,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    use scx_brep::FaceSide;
    let body = &blend.done.body;
    let mut charge = |n: usize| {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(n as u64).map_err(InsertError::Exhausted)
    };
    for face in body.faces() {
        charge(1)?;
        let solid = |side| face.shell(side).region().is_solid();
        if solid(FaceSide::Front) == solid(FaceSide::Back) {
            return Ok(false);
        }
    }
    for edge in body.edges() {
        charge(1)?;
        if edge.fins().len() != 2 && !matches!(edge.shape(), EdgeShape::Collapsed) {
            return Ok(false);
        }
    }
    let changes = &blend.done.changes.faces;
    let images = changes.kept_index(&mut charge)?;
    for &old in &changes.removed {
        charge(1)?;
        if images.of(old).next().is_none() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The pin's `STEPS`: the sections lie at the middles of this many equal steps of the edge.
const STEPS: u32 = 32;

/// The pin's `BISECTIONS` of the size at a cutting section, after the halving.
const BISECTIONS: u32 = 40;

/// The halvings of a cutting station's size its edge's own ball is grown from ([`grown`]).
const HALVINGS: u32 = 10;

/// The pin's `RUNS_ON`: the least cosine between an edge's direction into a vertex and the
/// next edge's out of it for the band to run on (about half a degree).
const RUNS_ON: f64 = 0.99996;

/// The pin's `EFF_ZERO` share below which a section's rails are taken as together or
/// opposite: no region to judge, kept.
const EFF_ZERO: f64 = 1.0e-12;

/// The basis of the cut judgement: the pin's 32 sections and its point classification
/// (row `PF1258`; [`Owed::BandCutSections`]).
pub const BAND_CUT_BASIS: Basis = Basis::Sampled {
    owed: Owed::BandCutSections,
};

/// The refusal for a convex blend of `asks` that cuts the part in pieces, before the build:
/// the least fit over the cutting edges (the pin's `refuse_blends_cutting_the_part`), `None`
/// where none cuts. A section the pin finds none at (its `ball_section_at` answering
/// none, a section not judged) is a decided outcome of the sampled check, not a retry: the
/// judgement then owes [`Owed::BandCutSections`] on `cx`, as a refusal it makes does.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
///
/// The sections' middles are classified at the decision site [`DecisionSite::PointClass`]
/// (row PF3769), and the stations' sections read at the decision site
/// [`DecisionSite::BandSectionSolve`] (row PF3746, module docs) inside either of its arms
/// ([`sections_read`]): two forks, one licence each, so each site keeps its own mark. The
/// sampled arms run only where an ask is a constant ball, as only those are judged.
pub(crate) fn cuts_the_part(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let d = cx.fork_decision_when(
        DecisionSite::PointClass,
        (),
        |_, ()| Ok(asks.iter().any(judged)),
        |cx, ()| sections_read(body, asks, cx, None),
        |cx, licence, ()| sampled::classified(licence, body, asks, cx),
    )?;
    Ok(cx.settle(d, None))
}

/// Whether ask `a` is judged: a constant ball on some edge.
fn judged(a: &BlendAsk) -> bool {
    scaled(&a.size, 1.0).is_some() && !a.edges.is_empty()
}

/// [`cuts_the_part`] with the middles classified under `class` (the licence of the sampled
/// arm of [`DecisionSite::PointClass`], else certified): the stations' sections read by the
/// pin's section solve under the sampled arm of [`DecisionSite::BandSectionSolve`], else by
/// the trace's first station at each (row `PF3811`).
fn sections_read(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
    class: Option<&Licence<'_>>,
) -> Result<Option<InsertError>, InsertError> {
    let d = cx.fork_decision_when(
        DecisionSite::BandSectionSolve,
        (),
        |_, ()| Ok(asks.iter().any(judged)),
        |cx, ()| judge(body, asks, cx, (class, None)),
        |cx, licence, ()| sampled::cuts_the_part(licence, class, body, asks, cx),
    )?;
    Ok(cx.settle(d, None))
}

/// [`cuts_the_part`] with the licences `(class, solve)`: the sections' middles classified by
/// the pin's ray fire where `class` is given (the sampled arm of [`DecisionSite::PointClass`],
/// row PF3769), else by the certified classification; the sections read by the pin's section
/// solve where `solve` is given (the sampled arm of [`DecisionSite::BandSectionSolve`]), else
/// by the trace's first station at each (row `PF3811`).
fn judge(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
    licences: (Option<&Licence<'_>>, Option<&Licence<'_>>),
) -> Result<Option<InsertError>, InsertError> {
    let mut budget = cx.budget();
    crate::balance::noted(&mut budget, cx, |budget, cx| {
        judge_on(body, asks, budget, cx, licences)
    })
}

/// [`judge`] on `budget`, to which it charges all it does.
fn judge_on(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    (licence, solve): (Option<&Licence<'_>>, Option<&Licence<'_>>),
) -> Result<Option<InsertError>, InsertError> {
    // perf: 32 station solves and judgements per asked convex edge on every convex blend,
    // as the pin's check (instructions:u, check on vs off, same binary, 12-09): fillets corpus
    // +0.8%, blend-track +3.7%, pin tests within noise; per case up to 4-7x on small cases
    // (blend-track 3374 second bore +1.2e11 to +1.8e11, pin test 54a25f72 4.5e7 -> 3.4e8).
    // SD266. PF3811 (12-13): sections are Newton's roots without the station proofs, as
    // the pin solves them; the floor + top-front round pair FF10+TF5 (op only, release)
    // 22.4M -> 6.9M against the pin's 7.8M, one round 11.4M -> 3.6M (pin 4.5M). Not yet
    // tried: one solve per chain instead of per station, crossings against the edges near
    // the band only.
    let tolerance = cx.doc.resolution().approx();
    let mut asked: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
    for (a, ask) in asks.iter().enumerate() {
        for &e in &ask.edges {
            asked.entry(e).or_default().push(a);
        }
    }
    let mut j = Judge {
        body,
        asks,
        asked,
        tolerance,
        stop: cx.stop,
        rims: crate::closed::Rims::new(body),
        unjudged: false,
        retried: false,
        licence,
        solve,
    };
    let mut all: Vec<Sections> = Vec::new();
    for (a, ask) in asks.iter().enumerate() {
        for &e in &ask.edges {
            if let Some(s) = j.sections(a, e, budget)? {
                all.push(s);
            }
        }
    }
    // the band's own sections only, judged across the tangent chain (ruled 12-09, PF1258)
    let across: Vec<[Option<f64>; 2]> = all.iter().map(|s| kept_across(body, s, &all)).collect();
    for (s, across) in all.iter_mut().zip(across) {
        leave_foreign_unjudged(&mut s.stations, across);
    }
    let mut worst: Option<(EdgeId, f64)> = None;
    for mut s in all {
        let e = s.edge;
        let mut beyond = [false; 2];
        for (end, open) in s.open_ends().into_iter().enumerate() {
            if open
                && let Some(v) = end_vertex(body, e, end)
                && let Some(kept) = beyond.get_mut(end)
            {
                *kept = j.kept_beyond(e, v, budget)?;
            }
        }
        if let Some(fits) = j.cut_of(&mut s, beyond, budget)?
            && worst.is_none_or(|(_, w)| fits < w)
        {
            worst = Some((e, fits));
        }
    }
    // sampled (Owed::BandCutSections): the pin's 32 sections, each judged by its middle's
    // class and its crossings. Proof owed: the band's region bounded in closed form along
    // each span between stations and proved to meet the part's material or not, with the
    // cutting size solved where the section first touches it. Pin method:
    // solidcore::blend::fillet_executive::session::band_cuts::band_cuts_the_part_cached
    if j.unjudged || worst.is_some() {
        cx.scratch.owe(Owed::BandCutSections, None);
    }
    // the pin's retry (RD93, row PF3837): declared where it found a section
    if j.retried {
        cx.scratch.owe(Owed::PinRetry, None);
    }
    Ok(worst.map(|(e, fits)| {
        let accuracy = body
            .edge(e)
            .map_or(0.0, |x| crate::chain::accuracy(body, x));
        InsertError::too_large(e, (fits - FIT_MARGIN * accuracy).max(0.0))
    }))
}

/// How many times farther from the edge's point than the band's sections either side of it a
/// section's ball centre may lie and still be the band's own: the pin's `FOREIGN_REACH`
/// (T-4812, measured there: the band's centres step at most 1.19 times between stations, the
/// foreign solutions lay 4.9 and 5.1 times out).
const FOREIGN_REACH: f64 = 2.0;

/// The pin's `leave_foreign_sections_unjudged` (T-4812): a cutting section whose ball centre
/// lies more than [`FOREIGN_REACH`] times as far from the edge as the centres of the nearest
/// sections either side of it that keep material is another solution of the station's solve
/// (a ball on the faces' far extensions), not the band's: it is left not judged. A run of
/// them is judged against the band either side of the run; a real cut (a section through a
/// bridge, as far out as its neighbours) keeps its verdict.
///
/// Not the pin's (ruled 12-09, PF1258): where no section of the edge keeps material on a
/// side, the neighbour on that side is the kept section of the link the tangent chain runs
/// on into at that end of the edge (`across`, [`kept_across`]), as the band runs on
/// unbroken there. The pin leaves such a run unchecked, and on #21937 judges a cut from
/// balls 3.3 to 3.6 off the round's edge, on the faces' far extensions
/// (`docs/12-solidcore-bugs.md`, `band-cut-foreign-sections`).
fn leave_foreign_unjudged(stations: &mut [Station], across: [Option<f64>; 2]) {
    let states: Vec<Option<bool>> = stations.iter().map(|s| s.keeps).collect();
    let reaches: Vec<f64> = stations.iter().map(|s| s.reach).collect();
    for i in foreign(&states, &reaches, across) {
        if let Some(s) = stations.get_mut(i) {
            s.keeps = None;
        }
    }
}

/// The stations [`leave_foreign_unjudged`] leaves not judged, from each station's state
/// (kept `Some(true)`, cut `Some(false)`, not judged `None`) and reach, and the reach of the
/// kept section across the chain before the first station and after the last (`across`).
fn foreign(states: &[Option<bool>], reaches: &[f64], across: [Option<f64>; 2]) -> Vec<usize> {
    let kept = |i: usize| states.get(i) == Some(&Some(true));
    let mut out = Vec::new();
    for (i, (&state, &reach)) in states.iter().zip(reaches).enumerate() {
        if state != Some(false) {
            continue;
        }
        let before = (0..i)
            .rev()
            .find(|&j| kept(j))
            .and_then(|j| reaches.get(j).copied())
            .or(across[0]);
        let after = (i + 1..states.len())
            .find(|&j| kept(j))
            .and_then(|j| reaches.get(j).copied())
            .or(across[1]);
        let near = match (before, after) {
            (Some(a), Some(b)) => a.max(b),
            (Some(a), None) | (None, Some(a)) => a,
            (None, None) => continue,
        };
        if near > 0.0 && reach > FOREIGN_REACH * near {
            out.push(i);
        }
    }
    out
}

/// The reach of the kept section nearest each end of `s`'s edge (`[0]` its curve's start,
/// `[1]` its end) on the link of its tangent chain that meets it there, among the sections
/// judged in `all`; `None` where no link goes on there or it keeps nothing.
fn kept_across(body: &Brep, s: &Sections, all: &[Sections]) -> [Option<f64>; 2] {
    [0, 1].map(|end| {
        let v = end_vertex(body, s.edge, end)?;
        let at = body.vertex(v)?.point();
        let link = all.iter().find(|o| {
            o.edge != s.edge
                && s.chain.contains(&o.edge)
                && (end_vertex(body, o.edge, 0) == Some(v)
                    || end_vertex(body, o.edge, 1) == Some(v))
        })?;
        link.stations
            .iter()
            .filter(|x| x.keeps == Some(true))
            .filter_map(|x| x.plane.map(|(p, _)| (p.distance(at), x.reach)))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, r)| r)
    })
}

/// Whether a foot of `c` lies past a pole of its face's surface: past an end of the domain
/// where that end's iso line collapses to a point ([`Surface::pole_lines`]: a sphere's
/// poles, a cone's apex, a revolution's generator ends on its axis; on a NURBS surface any
/// side of its net that is one point, [`Surface::collapsed_side`], row `PF7787`). Past a pole
/// the parameters do not run on into an extension of the face. On a sphere or a revolution they
/// run back over the surface from the far side of its axis, so the foot names a point the
/// domain already names, reached as another root of the ball's equations (on the knife-tip
/// loop, the ball on the sphere's far side, its centre `R + r` from the sphere's centre where
/// the round's balls stand at `R - r`). On a cone they run past the apex onto the other
/// nappe, a separate sheet the face never reaches. Either way the ball is not one of the face's.
/// Of a net, that a side is one point does not say how its pieces run on past it, nor that the
/// normal turns over there: a solve that ends past that side is unreliable evidence for a cut,
/// and the section is left unjudged ([`Owed::BandCutSections`]). Ends that do not collapse (a
/// NURBS patch's edge) are not read: past them the surface's continuation is a fair extension
/// of the face, as T-4812's reach test reads it.
fn foot_past_a_pole(body: &Brep, c: &Ball) -> bool {
    c.faces.iter().zip(c.uv).any(|(&f, uv)| {
        body.face(f)
            .is_some_and(|face| past_a_pole(face.surface(), uv))
    })
}

/// Whether `uv` lies past an end of `surface`'s domain that is one point ([`foot_past_a_pole`]).
fn past_a_pole(surface: &Surface, uv: Point2) -> bool {
    let ends = |over: ParamDomain| match over {
        ParamDomain::Bounded(r) => (Some(r.min()), Some(r.max())),
        ParamDomain::AtLeast { from, .. } => (Some(from), None),
        ParamDomain::AtMost { to, .. } => (None, Some(to)),
        _ => (None, None),
    };
    let domain = surface.domain();
    if matches!(surface, Surface::Nurbs(_)) {
        let past = |over: ParamDomain, x: f64, [low, high]: [Boundary; 2]| {
            let (lo, hi) = ends(over);
            (lo.is_some_and(|lo| x < lo) && surface.collapsed_side(low))
                || (hi.is_some_and(|hi| x > hi) && surface.collapsed_side(high))
        };
        return past(domain.u, uv.x, [Boundary::UMin, Boundary::UMax])
            || past(domain.v, uv.y, [Boundary::VMin, Boundary::VMax]);
    }
    let (lo, hi) = ends(domain.v);
    surface
        .pole_lines()
        .into_iter()
        .flatten()
        .any(|p| (lo == Some(p.v) && uv.y < p.v) || (hi == Some(p.v) && uv.y > p.v))
}

/// The vertex at the start (`0`) or end (`1`) of edge `e`'s curve.
fn end_vertex(body: &Brep, e: EdgeId, end: usize) -> Option<VertexId> {
    let edge = body.edge(e)?;
    Some(if end == 0 { edge.start() } else { edge.end() }.id())
}

/// The size `ask` with its scale times `f`: a ball's radius or an equal chamfer's setback
/// (the pin's constant ball); `None` for any other size.
fn scaled(size: &Size, f: f64) -> Option<Size> {
    match size {
        Size::Radius(r) => Some(Size::Radius(Length::from_mm(r.mm() * f))),
        Size::Chamfer(Chamfer::Equal(d)) => {
            Some(Size::Chamfer(Chamfer::Equal(Length::from_mm(d.mm() * f))))
        }
        _ => None,
    }
}

/// `blend` with its size times `f`; `None` for a size with no scale of its own.
fn shrunk(blend: &Blend, f: f64) -> Option<Blend> {
    let times = |l: Length| Length::from_mm(l.mm() * f);
    let size = match *blend.size() {
        DefSize::Constant(l) => DefSize::Constant(times(l)),
        DefSize::ChordWidth(l) => DefSize::ChordWidth(times(l)),
        DefSize::Offsets(o) => DefSize::Offsets(o.map(times)),
        DefSize::Setbacks(o) => DefSize::Setbacks(o.map(times)),
        DefSize::Chords(o) => DefSize::Chords(o.map(times)),
        DefSize::Angled {
            distance,
            angle,
            on,
        } => DefSize::Angled {
            distance: times(distance),
            angle,
            on,
        },
        _ => return None,
    };
    Blend::new(
        blend.supports().clone(),
        blend.spine().clone(),
        size,
        blend.section(),
    )
    .ok()
    .map(|b| b.narrowing_to(blend.narrows()))
}

/// The ball of `blend` at station `t` grown from the edge ([`Judge::edges_own_keeps`]), its feet
/// at size nothing at `near`: solved at `1/2^10` of the size and on up by the root of 2, each
/// from the last one's feet, settled to the trace's share of `tol`. `None` where a size has no
/// section, or one whose centre leaps: from one size to the next the ball's centre goes on from
/// the edge's point `at` by about the growth, and a step of more than half its distance is
/// onto another ball.
fn grown(
    blend: &Blend,
    (t, at): (f64, Point3),
    mut near: [Point2; 2],
    tol: f64,
) -> Option<FeetNear> {
    let mut last: Option<FeetNear> = None;
    for i in (0..=2 * HALVINGS).rev() {
        let n = shrunk(blend, fmath::exp2(-0.5 * f64::from(i)))?
            .feet_settled_from(t, near)
            .ok()
            .filter(|n| n.residual <= crate::trace::SETTLED * tol)?;
        if last.is_some_and(|l| n.centre.distance(l.centre) > 0.5 * n.centre.distance(at)) {
            return None;
        }
        near = n.uv;
        last = Some(n);
    }
    last
}

/// What a section is judged in: the body, the asks, the trace's tolerance and the stop, and
/// the rims every station reads the body's faces through, which keep what one station reads
/// for the next (row `PF2412`).
struct Judge<'a, 'f, 's> {
    body: &'a Brep,
    asks: &'a [BlendAsk],
    /// The asks naming each edge, one for each time it is named.
    asked: BTreeMap<EdgeId, Vec<usize>>,
    tolerance: Length,
    stop: &'a Stop,
    rims: crate::closed::Rims<'a>,
    /// A section was not judged: the pin finds none there.
    unjudged: bool,
    /// A section was found only by the pin's second solve, from the section before, after
    /// the one from the dropped seeds found none (its retry, RD93: owed as `PinRetry`).
    retried: bool,
    /// The licence of the sampled arm of [`DecisionSite::PointClass`] (row PF3769): the
    /// sections' middles are classified by the pin's ray fire
    /// ([`scx_bodyq::classify_point_sampled`]).
    licence: Option<&'a Licence<'f>>,
    /// The licence of the sampled arm of [`DecisionSite::BandSectionSolve`] (module docs): the
    /// sections are the pin's section solve's.
    solve: Option<&'a Licence<'s>>,
}

/// The ball's section at a station, as [`Judge::keeps`] judges it: the faces of its feet,
/// the feet's parameters on their surfaces, the feet and the ball's centre.
#[derive(Debug, Clone, Copy)]
struct Ball {
    faces: [FaceId; 2],
    uv: [Point2; 2],
    feet: [Point3; 2],
    centre: Point3,
}

impl Ball {
    /// The trace's first station's section read without its proof (row `PF3811`), at the
    /// edge's point `at`.
    fn of(c: &SectionNear, at: Point3) -> Self {
        Self::read(c.faces, &c.near, c.held, at)
    }

    /// The section `near` at the edge's point `at`. A chamfer `held` from its edge has no ball:
    /// its centre is the edge's own point, whichever curve its feet are held from. The faces'
    /// meeting that they are ([`crate::trace`], row `PF5548`) runs within the edge's accuracy of
    /// the curve the edge carries, which the part's crossings here are read on, so its point
    /// would put the edge itself to either side of the section's corner by rounding.
    fn read(faces: [FaceId; 2], near: &FeetNear, held: bool, at: Point3) -> Self {
        Self {
            faces,
            uv: near.uv,
            feet: near.feet,
            centre: if held { at } else { near.centre },
        }
    }
}

/// One section along an edge, as [`Judge::sections`] read it.
struct Station {
    /// The edge's parameter.
    t: f64,
    /// The section's plane: the edge's point and unit tangent there.
    plane: Option<(Point3, Vec3)>,
    /// Where the body's edges cross the plane, once found.
    crossings: Option<Vec<Point3>>,
    /// Kept (`Some(true)`), cut (`Some(false)`), or not judged (`None`).
    keeps: Option<bool>,
    /// The distance from the edge's point to the ball's centre (0 where no section): which
    /// section is the band's own ([`leave_foreign_unjudged`]).
    reach: f64,
    /// The section's feet's parameters, where read by the pin's section solve: the guess of
    /// a trial size's section here (the pin's `nears`, [`sampled`]).
    near: Option<[Point2; 2]>,
}

/// The sections of one asked edge (the pin's `BandSections`).
struct Sections {
    ask: usize,
    edge: EdgeId,
    /// The tangent chain of the ask's edges the edge lies on ([`Judge::chain_of`]).
    chain: Vec<EdgeId>,
    stations: Vec<Station>,
    /// The blend the sections were solved on, where read by the pin's section solve
    /// ([`sampled`]): a trial size's is this one at that size.
    blend: Option<sampled::Built>,
}

impl Sections {
    fn state(&self, i: usize) -> Option<bool> {
        self.stations.get(i).and_then(|s| s.keeps)
    }

    /// Whether a run of cutting sections reaches the edge's curve's start (`[0]`) or end
    /// (`[1]`) with no section keeping material between it and that end.
    fn open_ends(&self) -> [bool; 2] {
        let n = self.stations.len();
        let first = (0..n).find(|&i| self.state(i) == Some(false));
        let last = (0..n).rev().find(|&i| self.state(i) == Some(false));
        [
            first.is_some_and(|f| !(0..f).any(|i| self.state(i) == Some(true))),
            last.is_some_and(|l| !(l + 1..n).any(|i| self.state(i) == Some(true))),
        ]
    }

    fn keeps_somewhere(&self) -> bool {
        self.stations.iter().any(|s| s.keeps == Some(true))
    }
}

impl Judge<'_, '_, '_> {
    /// The sections of the blend of ask `a` on edge `e` (the pin's `band_sections`): `None`
    /// for an edge that is not convex or a size that is not a constant ball.
    fn sections(
        &mut self,
        a: usize,
        e: EdgeId,
        budget: &mut Budget,
    ) -> Result<Option<Sections>, InsertError> {
        let Some(ask) = self.asks.get(a) else {
            return Ok(None);
        };
        if scaled(&ask.size, 1.0).is_none() {
            return Ok(None);
        }
        let EdgeShape::Curve { curve, interval } = self
            .body
            .edge(e)
            .map(scx_brep::Edge::shape)
            .ok_or(InsertError::Plan(PlanError::Read {
                edge: e,
                cause: TraceError::NoEdge { edge: e },
            }))?
        else {
            return Ok(None);
        };
        match crate::plan::convex(self.body, e, ask.size.scale().mm(), budget, self.stop) {
            Ok(true) => {}
            Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            Ok(false) | Err(_) => return Ok(None),
        }
        let mut stations: Vec<Station> = (0..STEPS)
            .map(|j| {
                let t =
                    interval.min() + interval.length() * (f64::from(j) + 0.5) / f64::from(STEPS);
                let plane = curve
                    .tangent_dir(t, scx_nurbs::Approach::Above)
                    .map(|d| (curve.point(t), Vec3::from(d)));
                Station {
                    t,
                    plane,
                    crossings: None,
                    keeps: None,
                    reach: 0.0,
                    near: None,
                }
            })
            .collect();
        let at: Vec<Option<f64>> = stations
            .iter()
            .map(|s| s.plane.is_some().then_some(s.t))
            .collect();
        let chain = self.chain_of(a, e);
        let chord = ask.section == Section::Chord;
        if let Some(licence) = self.solve {
            let ask = (&ask.size, ask.section);
            let blend = sampled::sections(licence, self, &chain, e, ask, &mut stations, budget)?;
            return Ok(Some(Sections {
                ask: a,
                edge: e,
                chain,
                stations,
                blend,
            }));
        }
        let contacts = self.contacts(&chain, e, &ask.size, ask.section, &at, budget)?;
        for (s, c) in stations.iter_mut().zip(contacts) {
            if let (Some(c), Some((at, _))) = (c, s.plane) {
                let c = Ball::of(&c, at);
                s.reach = at.distance(c.centre);
                // row PF2688: a foot past a pole of its surface is another root of the
                // ball's equations, not a ball of this band (`foot_past_a_pole`): the section
                // is not judged, as T-4812's foreign sections are not
                if foot_past_a_pole(self.body, &c) {
                    self.unjudged = true;
                    continue;
                }
                s.keeps = Some(self.keeps(s, &c, chord, budget)?);
            }
        }
        Ok(Some(Sections {
            ask: a,
            edge: e,
            chain,
            stations,
            blend: None,
        }))
    }

    /// The ball's sections of `size` on edge `e`, a link of the chain of `chain`, at the
    /// edge parameters of `at` (`None` there for none).
    fn contacts(
        &mut self,
        chain: &[EdgeId],
        e: EdgeId,
        size: &Size,
        section: Section,
        at: &[Option<f64>],
        budget: &mut Budget,
    ) -> Result<Vec<Option<SectionNear>>, InsertError> {
        let asked: Vec<Option<f64>> = at.iter().filter_map(|t| t.map(Some)).collect();
        let mut got = Vec::with_capacity(asked.len());
        let read = crate::trace::sections_along(
            self.body,
            chain,
            e,
            size,
            section,
            self.tolerance,
            &asked,
            budget,
            self.stop,
            &self.rims,
            |c| {
                got.push(match c {
                    crate::trace::At::Contact(c) => Some(c),
                    crate::trace::At::None | crate::trace::At::Unsolved => None,
                });
                true
            },
        );
        if !self.read(read)? {
            return Ok(vec![None; at.len()]);
        }
        let mut got = got.into_iter();
        Ok(at
            .iter()
            .map(|t| t.and_then(|_| got.next().flatten()))
            .collect())
    }

    /// Whether the trace's `read` of an edge's stations answered: `false` where it refuses
    /// them all, the judgement then unjudged; a retried read leaves it unjudged too.
    ///
    /// # Errors
    ///
    /// The read's [`InsertError::Exhausted`] and [`InsertError::Stopped`].
    fn read(&mut self, read: Result<Option<Owed>, TraceError>) -> Result<bool, InsertError> {
        // a station the trace refuses is one the pin's `ball_section_at` finds none at:
        // not judged, the sampled check's decided outcome (ruled 12-06, not a retry)
        match read {
            Ok(none) => {
                self.unjudged |= none.is_some();
                Ok(true)
            }
            Err(TraceError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
            Err(TraceError::Stopped) => Err(InsertError::Stopped),
            Err(_) => {
                self.unjudged = true;
                Ok(false)
            }
        }
    }

    /// Whether the part keeps material behind section `c` at station `s` (the pin's
    /// `sm_KeepsMaterialBehind`): its middle in the part or on its boundary, a body edge
    /// crossing the station's plane inside the region between the section and the ball's
    /// centre, or the section crossing a face inside the face. Anything the method cannot
    /// read keeps material, and the judgement then owes [`Owed::BandCutSections`] (the pin's
    /// own: a read it cannot make keeps material, a decided outcome, not a retry).
    fn keeps(
        &mut self,
        s: &mut Station,
        c: &Ball,
        chord: bool,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        let centre = c.centre;
        let [rail1, rail2] = c.feet;
        let (a, b) = (rail1 - centre, rail2 - centre);
        let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
        let det = aa * bb - ab * ab;
        if !(det > EFF_ZERO * aa * bb) {
            return Ok(true); // rails opposite or together: no region to judge
        }
        // the section as an exact curve (the chord, or the arc from the first rail to the
        // second the short way), and its middle
        let rho = aa.sqrt();
        let e1 = a / rho;
        let Some(e2) = (b - a * (ab / aa)).normalized().map(Vec3::from) else {
            return Ok(true);
        };
        let phi = fmath::atan2(b.dot(e2), b.dot(e1));
        let (section, over, middle) = if chord {
            let Ok(line) = Line::through(rail1, rail2) else {
                return Ok(true);
            };
            (
                Curve::Line(line),
                Extent1d::new(0.0, 1.0),
                rail1 + (rail2 - rail1) * 0.5,
            )
        } else {
            let circle = Frame::new(centre, e1.cross(e2), e1)
                .and_then(|frame| Circle::new(frame, Length::from_mm(rho), Sense::Forward).ok());
            let Some(circle) = circle else {
                return Ok(true);
            };
            let middle =
                centre + e1 * (rho * fmath::cos(0.5 * phi)) + e2 * (rho * fmath::sin(0.5 * phi));
            (Curve::Circle(circle), Extent1d::new(0.0, phi), middle)
        };
        let Some(over) = over else {
            return Ok(true);
        };
        let class = match self.licence {
            // the arm's own reading: its answer is the arm's, marked by its fork
            Some(licence) => {
                // the pin's `keeps_material_behind` reads the middle by its ray alone first
                // and takes a solid region as the answer (row PF3955): the full reading
                // gives the same region off the boundary, and keeps material on it too. Every
                // other answer, a ray that reads nothing or errs among them, is the full
                // reading's below, as before; only its boundary test is saved
                match scx_bodyq::ray_region_sampled(licence, self.body, middle, budget, self.stop) {
                    Ok(Some(r)) if self.body.region(r).is_some_and(scx_brep::Region::is_solid) => {
                        return Ok(true);
                    }
                    Err(err) if matches!(err.kind(), ErrorKind::Cancelled) => {
                        return Err(InsertError::Stopped);
                    }
                    Err(err) if matches!(err.kind(), ErrorKind::Exhausted) => {
                        return Err(InsertError::Exhausted(Exhausted {
                            limit: budget.limit(),
                        }));
                    }
                    Ok(_) | Err(_) => {}
                }
                scx_bodyq::classify_witness_sampled(licence, self.body, middle, budget, self.stop)
            }
            None => scx_bodyq::classify_witness_under(
                self.body,
                middle,
                scx_num::cert::Proofs::Prove,
                budget,
                self.stop,
            ),
        };
        match class {
            Ok(PointClass::In(r)) => {
                if self.body.region(r).is_some_and(scx_brep::Region::is_solid) {
                    return Ok(true);
                }
            }
            Ok(_) => return Ok(true), // on the boundary
            Err(err) => {
                return match err.kind() {
                    ErrorKind::Cancelled => Err(InsertError::Stopped),
                    ErrorKind::Exhausted => Err(InsertError::Exhausted(Exhausted {
                        limit: budget.limit(),
                    })),
                    _ => {
                        self.unjudged = true;
                        Ok(true)
                    }
                };
            }
        }
        // the middle is outside the part: material is kept only where the section, or the
        // region behind it, meets the part elsewhere
        let r = aa.max(bb).sqrt();
        let tol = 1.0e-9 * r;
        let Some(crossings) = self.crossings(s, budget)? else {
            self.unjudged = true;
            return Ok(true);
        };
        for x in crossings.iter().map(|&p| p - centre) {
            let (xa, xb) = (x.dot(a), x.dot(b));
            let alpha = (xa * bb - xb * ab) / det;
            let beta = (xb * aa - xa * ab) / det;
            if alpha < -1.0e-12 || beta < -1.0e-12 {
                continue;
            }
            let inside = if chord {
                alpha + beta <= 1.0 + 1.0e-12
            } else {
                x.length() <= r + tol
            };
            if inside {
                return Ok(true);
            }
        }
        let ends = self.tolerance.mm();
        // the section's box: the chord's ends, or the arc at eight equal turns grown by the
        // sagitta between them
        let pad = if chord {
            ends
        } else {
            ends + rho * (1.0 - fmath::cos(phi / 16.0))
        };
        let along = (0..=8).map(|i| {
            if chord {
                rail1 + (rail2 - rail1) * (f64::from(i) / 8.0)
            } else {
                let w = phi * f64::from(i) / 8.0;
                centre + e1 * (rho * fmath::cos(w)) + e2 * (rho * fmath::sin(w))
            }
        });
        let Some(reach) = Extent3d::hull(along).and_then(|b| b.expanded(pad)) else {
            return Ok(true);
        };
        for face in self.body.faces_meeting(reach) {
            let Some(uv) = face.uv_box() else {
                self.unjudged = true;
                return Ok(true);
            };
            let hits = match intersect_curve(
                &section,
                &over,
                face.surface(),
                &uv.expanded(ends).unwrap_or(uv),
                self.body.resolution(),
                budget,
                self.stop,
            ) {
                Ok(h) => h,
                Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => {
                    self.unjudged = true;
                    return Ok(true);
                }
            };
            for hit in hits {
                let CurveSurfaceHit::Point { uv, point, .. } = hit else {
                    return Ok(true); // the section runs along the face's surface
                };
                if point.distance(rail1) <= ends || point.distance(rail2) <= ends {
                    continue; // the section's own ends, on the blended faces
                }
                match crate::trace::side_on(face, uv, None) {
                    Ok(UvSide::Outside) => {}
                    _ => return Ok(true), // crosses the part's boundary inside a face
                }
            }
        }
        // no crossing, and its middle outside the part: wholly outside it
        Ok(false)
    }

    /// Where the body's edges cross station `s`'s plane, found the first time asked (the
    /// pin's `PlaneCrossings`); `None` where an intersection cannot be read.
    fn crossings<'s>(
        &self,
        s: &'s mut Station,
        budget: &mut Budget,
    ) -> Result<Option<&'s [Point3]>, InsertError> {
        if s.crossings.is_none() {
            let Some((origin, normal)) = s.plane else {
                return Ok(None);
            };
            let Some(found) = self.edges_crossing(origin, normal, budget)? else {
                return Ok(None);
            };
            s.crossings = Some(found);
        }
        Ok(s.crossings.as_deref())
    }

    /// The points where the body's edges cross the plane through `origin` square to
    /// `normal` (the pin's `sm_EdgesCrossingPlane`): both ends of a piece lying in it.
    fn edges_crossing(
        &self,
        origin: Point3,
        normal: Vec3,
        budget: &mut Budget,
    ) -> Result<Option<Vec<Point3>>, InsertError> {
        let hint = if normal.x.abs() < 0.9 {
            Vec3::X
        } else {
            Vec3::Y
        };
        let Some(frame) = Frame::new(origin, normal, hint) else {
            return Ok(None);
        };
        let plane = Surface::Plane(Plane::new(frame));
        let Some(size) = self.body.bounding_box().map(|b| 2.0 * b.max_length() + 1.0) else {
            return Ok(Some(Vec::new()));
        };
        let Some(over) = Extent2d::from_bounds(-size, -size, size, size) else {
            return Ok(None);
        };
        let near = self.tolerance.mm().max(1.0e-4);
        let mut out = Vec::new();
        for edge in self.body.edges() {
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            if let Some(b) = edge.bounding_box() {
                let [lo, hi] = b.span_along(origin, normal);
                if lo > near || hi < -near {
                    continue;
                }
            }
            let hits = match intersect_curve(
                curve,
                interval,
                &plane,
                &over,
                self.body.resolution(),
                budget,
                self.stop,
            ) {
                Ok(h) => h,
                Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return Ok(None),
            };
            for hit in hits {
                match hit {
                    CurveSurfaceHit::Point { point, .. } => out.push(point),
                    CurveSurfaceHit::Overlap { t } => {
                        out.push(curve.point(t.min()));
                        out.push(curve.point(t.max()));
                    }
                }
            }
        }
        Ok(Some(out))
    }

    /// Whether the ball grown from the edge at station `m` of `s`, whose solved section takes
    /// all of the part, keeps material at the asked size (row `PF6158`). The band's ball is
    /// the one that stands on the edge's point at size nothing: grown from `1/2^10` of the
    /// size ([`grown`]), each size solved from the last one's feet. A station's plane can
    /// hold others (one across a small round's cylinder from the edge, on the faces' far
    /// extensions), which the solve at the full size alone cannot tell from it. `false` where
    /// the edge's ball does not reach the asked size (it is too large there, and the section
    /// found stands as the pin judges it) or takes all of the part itself.
    ///
    /// perf: 20 section solves at each station found a cut, beside the fit's 40 and more; none
    /// where nothing is.
    fn edges_own_keeps(
        &mut self,
        s: &mut Sections,
        m: usize,
        size: &Size,
        section: Section,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        let Some((at, t)) = s
            .stations
            .get(m)
            .and_then(|x| x.plane.map(|(at, _)| (at, x.t)))
        else {
            return Ok(false);
        };
        // the sampled arm's blend, else the trace's at the station
        let blend = if let Some((blend, faces, near)) = s.blend.as_ref() {
            Some((blend.clone(), *faces, *near))
        } else {
            let mut found = None;
            let read = crate::trace::blends_along(
                self.body,
                &s.chain,
                s.edge,
                size,
                section,
                self.tolerance,
                &[Some(t)],
                budget,
                self.stop,
                &self.rims,
                |c| {
                    if let crate::trace::At::Contact(c) = c {
                        found = Some((c.blend, c.section.faces, c.section.near.uv));
                    }
                    false
                },
            );
            if !self.read(read)? {
                return Ok(false);
            }
            found
        };
        let Some((blend, faces, mut near)) = blend else {
            return Ok(false);
        };
        // the edge's point on each support
        for (s, slot) in blend.supports().iter().zip(&mut near) {
            budget.charge(1).map_err(InsertError::Exhausted)?;
            match s.surface().invert(at, Some(*slot), None, budget, self.stop) {
                Ok(f) => *slot = f.foot().at,
                Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return Ok(false),
            }
        }
        budget
            .charge(2 * u64::from(HALVINGS))
            .map_err(InsertError::Exhausted)?;
        let Some(own) = grown(&blend, (t, at), near, self.tolerance.mm()) else {
            return Ok(false);
        };
        let held = blend.size().from_edge();
        let ball = Ball::read(faces, &own, held, at);
        if foot_past_a_pole(self.body, &ball) {
            return Ok(false);
        }
        match s.stations.get_mut(m) {
            Some(station) => self.keeps(station, &ball, section == Section::Chord, budget),
            None => Ok(false),
        }
    }

    /// The fit of the blend whose sections are `s` (the pin's `band_cut_of`): the largest
    /// size keeping material at every section of a run that takes all of the part between
    /// the rails with material kept on both sides of it along the edge, or `beyond` an end
    /// (`[0]` the curve's start, `[1]` its end). `None` where no run cuts.
    fn cut_of(
        &mut self,
        s: &mut Sections,
        beyond: [bool; 2],
        budget: &mut Budget,
    ) -> Result<Option<f64>, InsertError> {
        let Some(ask) = self.asks.get(s.ask) else {
            return Ok(None);
        };
        let (size, section, chord) = (&ask.size, ask.section, ask.section == Section::Chord);
        let own = size.scale().mm();
        let n = s.stations.len();
        let mut cut: Option<f64> = None;
        let mut j = 0;
        while j < n {
            if s.state(j) != Some(false) {
                j += 1;
                continue;
            }
            let first = j;
            let mut last = j;
            while last + 1 < n && s.state(last + 1) != Some(true) {
                last += 1;
            }
            j = last + 1;
            let before = beyond[0] || (0..first).any(|i| s.state(i) == Some(true));
            let after = beyond[1] || (last + 1..n).any(|i| s.state(i) == Some(true));
            if !before || !after {
                continue;
            }
            for m in first..=last {
                if s.state(m) != Some(false) {
                    continue;
                }
                // the station's plane can hold another ball than the band's (row PF6158): the
                // one grown from the edge is the band's, and where it keeps material here
                // nothing is cut
                if self.edges_own_keeps(s, m, size, section, budget)? {
                    if let Some(station) = s.stations.get_mut(m) {
                        station.keeps = Some(true);
                    }
                    continue;
                }
                // the largest share of the size keeping material behind its section here
                let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
                let mut f = 0.5;
                while f > 1.0e-6 {
                    if self.keeps_at(s, m, size, section, chord, f, budget)? {
                        lo = f;
                        break;
                    }
                    hi = f;
                    f *= 0.5;
                }
                let mut i = 0;
                while i < BISECTIONS && lo > 0.0 {
                    let mid = 0.5 * (lo + hi);
                    if self.keeps_at(s, m, size, section, chord, mid, budget)? {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                    i += 1;
                }
                let fits = lo * own;
                if cut.is_none_or(|c| fits < c) {
                    cut = Some(fits);
                }
            }
        }
        Ok(cut)
    }

    /// Whether the section of the size times `f` at station `m` of `s` is found and keeps
    /// material (the pin's `keeps` at a trial radius).
    #[allow(clippy::too_many_arguments)] // the station, the ask's size and section, the trial
    fn keeps_at(
        &mut self,
        s: &mut Sections,
        m: usize,
        size: &Size,
        section: Section,
        chord: bool,
        f: f64,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        let (Some(trial), Some(t)) = (scaled(size, f), s.stations.get(m).map(|x| x.t)) else {
            return Ok(false);
        };
        if let Some(licence) = self.solve {
            let (Some(built), Some(station)) = (s.blend.as_ref(), s.stations.get_mut(m)) else {
                return Ok(false);
            };
            return sampled::keeps_at(licence, self, built, s.edge, f, station, budget);
        }
        let c = self.contacts(&s.chain, s.edge, &trial, section, &[Some(t)], budget)?;
        let (Some(Some(c)), Some(station)) = (c.into_iter().next(), s.stations.get_mut(m)) else {
            return Ok(false);
        };
        let Some((at, _)) = station.plane else {
            return Ok(false);
        };
        self.keeps(station, &Ball::of(&c, at), chord, budget)
    }

    /// Whether the band of edge `e` runs on past its end at `at` onto material it keeps
    /// (#21937, the pin's `band_kept_beyond`): along the chain of asked convex edges going
    /// on smoothly from it there (one at each vertex; none where two do), the first whose
    /// sections keep material somewhere. A chain that ends, closes or turns concave keeps
    /// none.
    fn kept_beyond(
        &mut self,
        e: EdgeId,
        at: VertexId,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        let mut visited = BTreeSet::from([e]);
        let (mut edge, mut at) = (e, at);
        // each turn visits an asked edge more
        loop {
            let Some((a, x)) = self.goes_on(edge, at, |x| visited.contains(&x), |_| true) else {
                return Ok(false);
            };
            let Some(sections) = self.sections(a, x, budget)? else {
                return Ok(false); // not convex, or not a constant ball
            };
            if sections.keeps_somewhere() {
                return Ok(true);
            }
            visited.insert(x);
            let Some(far) = self.body.edge(x).map(|x| {
                if x.start().id() == at {
                    x.end().id()
                } else {
                    x.start().id()
                }
            }) else {
                return Ok(false);
            };
            (edge, at) = (x, far);
        }
    }

    /// The one asked edge going on smoothly at `at` from `edge`, with its ask: of the asks
    /// `of`, and no edge `had`. `None` where there is none, or more than one (an edge named
    /// twice is two).
    fn goes_on(
        &self,
        edge: EdgeId,
        at: VertexId,
        had: impl Fn(EdgeId) -> bool,
        of: impl Fn(usize) -> bool,
    ) -> Option<(usize, EdgeId)> {
        let mut next = self
            .body
            .vertex(at)?
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&x| self.asked.contains_key(&x) && !had(x) && self.runs_on(edge, x, at))
            .flat_map(|x| {
                self.asked
                    .get(&x)
                    .into_iter()
                    .flatten()
                    .map(move |&a| (a, x))
            })
            .filter(|&(a, _)| of(a));
        let found = next.next()?;
        next.next().is_none().then_some(found)
    }

    /// The tangent chain of ask `a`'s edges that `e` lies on, in order (`e` alone where none
    /// goes on from it): the blend's one solver along it, whose size the pin's band check
    /// takes on every link (#21937). Walked with [`Judge::runs_on`], one edge at each
    /// vertex (none where two do), stopping where it closes.
    fn chain_of(&self, a: usize, e: EdgeId) -> Vec<EdgeId> {
        let mut chain = std::collections::VecDeque::from([e]);
        let mut held = BTreeSet::from([e]);
        for end in [1, 0] {
            let (mut edge, mut at) = (e, end_vertex(self.body, e, end));
            while let Some(v) = at {
                let Some((_, x)) = self.goes_on(edge, v, |x| held.contains(&x), |b| b == a) else {
                    break;
                };
                held.insert(x);
                if end == 1 {
                    chain.push_back(x);
                } else {
                    chain.push_front(x);
                }
                at = self.body.edge(x).map(|x| {
                    if x.start().id() == v {
                        x.end().id()
                    } else {
                        x.start().id()
                    }
                });
                edge = x;
            }
        }
        chain.into()
    }

    /// Whether edge `to` goes on smoothly from edge `from` at vertex `at` (the pin's
    /// `runs_on_smoothly`): `from`'s direction into `at` and `to`'s out of it agree within
    /// [`RUNS_ON`].
    fn runs_on(&self, from: EdgeId, to: EdgeId, at: VertexId) -> bool {
        if from == to {
            return false;
        }
        match (
            crate::runout::leaving(self.body, from, at),
            crate::runout::leaving(self.body, to, at),
        ) {
            (Some(a), Some(b)) => -a.dot(b) >= RUNS_ON,
            _ => false,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::collections::BTreeSet;
    use std::sync::Arc;

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, Fin};
    use scx_curve::{Circle, Circle2, Curve, Curve2, Line2};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Frame2, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::blend::{Blend, Section, Side, Size, Support};
    use scx_surface::{Cylinder, Plane, Sphere, Surface};

    use scx_num::budget::{Budget, Stop};
    use scx_testkit::bodies::made;

    use super::{FAN, Pieces, fan, foreign, grown, parted, past_a_pole, whole_mouth};
    use crate::{BlendAsk, Chamfer, InsertError};

    /// Row `PF7787`: a point past either pole of a sphere is told so on its exact NURBS net too,
    /// whichever way the net runs; one inside, or past the net's own seam, is not. A cylinder's
    /// net has no pole: past any side of it is a fair extension of the face.
    #[test]
    fn a_point_past_a_net_s_pole_is_past_the_sphere_s() {
        let mm = Length::from_mm;
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let sphere = Surface::Sphere(Sphere::new(frame, mm(25.0), Sense::Forward).unwrap());
        let whole = Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)).unwrap();
        let net = sphere.to_nurbs(&whole).unwrap();
        let turned = Surface::Nurbs(Arc::new(net.swapped()));
        let net = Surface::Nurbs(Arc::new(net));
        for (u, v, past) in [
            (0.3, 0.5, false),
            (0.3, 0.0, false),
            (0.3, 1.0, false),
            (0.3, -0.2, true),
            (0.3, 1.2, true),
            (-0.2, 0.5, false),
            (1.2, 0.5, false),
        ] {
            assert_eq!(past_a_pole(&sphere, Point2::new(u, v)), past, "{u} {v}");
            assert_eq!(past_a_pole(&net, Point2::new(u, v)), past, "net {u} {v}");
            assert_eq!(
                past_a_pole(&turned, Point2::new(v, u)),
                past,
                "turned {u} {v}"
            );
        }
        let bar = Surface::Cylinder(Cylinder::new(frame, mm(15.0), Sense::Forward).unwrap());
        let over = Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(20.0, 60.0)).unwrap();
        let bar = Surface::Nurbs(Arc::new(bar.to_nurbs(&over).unwrap()));
        for (u, v) in [(-1.0, 30.0), (21.0, 30.0), (10.0, -1.0), (10.0, 61.0)] {
            assert!(!past_a_pole(&bar, Point2::new(u, v)), "bar {u} {v}");
        }
    }

    fn block(at: [f64; 3], side: f64) -> Brep {
        let frame = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        made::block(&frame, [Length::from_mm(side); 3], &Document::default())
            .unwrap()
            .body
    }

    fn ball(at: [f64; 3]) -> Brep {
        let frame = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        made::sphere(&frame, Length::from_mm(1.0), &Document::default())
            .unwrap()
            .body
    }

    fn union(a: &Brep, b: &Brep) -> Brep {
        let doc = Document::default();
        let cx = &mut PlainCx::new();
        boolean(a, b, BooleanOp::Union, &mut cx.cx(&doc))
            .unwrap()
            .body
    }

    /// What [`whole_mouth`] answers for `body` as the chamfer of an edge of `given`, with a size
    /// refused by the sampled check before (`cut`) or not. The refusal stands in for that check's.
    fn answer(given: &Brep, body: &Brep, cut: bool) -> Result<(), InsertError> {
        let one = block([0.0; 3], 2.0);
        let rim = one.edges().next().unwrap().id();
        let ask = BlendAsk {
            edges: vec![rim],
            size: crate::Size::Chamfer(Chamfer::Equal(Length::from_mm(0.5))),
            section: Section::Chord,
        };
        let doc = Document::default();
        let mut built = crate::blend(&one, &[ask], &mut PlainCx::new().cx(&doc)).unwrap();
        built.done.body = body.clone();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let cut = cut.then_some(InsertError::OtherDocument);
        whole_mouth(given, rim, Ok(built), cut, &mut budget, &stop).map(|_| ())
    }

    /// The point a cut is named by with no size refused before; with one, that refusal stands.
    fn parted_at(given: &Brep, body: &Brep) -> Option<Point3> {
        assert!(matches!(
            answer(given, body, true),
            Err(InsertError::OtherDocument)
        ));
        match answer(given, body, false) {
            Err(InsertError::RimPinch { at, .. }) => Some(at),
            Err(InsertError::TooLarge { fits, .. }) => {
                assert!(fits == 0.0, "{fits}");
                None
            }
            other => panic!("one part: {other:?}"),
        }
    }

    /// Two solids that share a corner of each, or a point inside a face of one, where the check of
    /// the finished body finds nothing, are no part: a cut, named by that point.
    #[test]
    fn solids_that_share_a_point_are_not_one_part() {
        let one = block([0.0; 3], 2.0);
        for (other, x, y, z, found) in [
            (block([2.0; 3], 2.0), 2.0, 2.0, 2.0, 1),
            (ball([1.0, 3.0, 1.0]), 1.0, 2.0, 1.0, 0),
            (ball([1.0, 1.0, 3.0]), 1.0, 1.0, 2.0, 0),
        ] {
            let two = union(&one, &other);
            assert_eq!(scx_check::pinched(&two).len(), found);
            let at = parted_at(&one, &two).unwrap();
            assert!(at.distance(Point3::new(x, y, z)) < 1e-9, "{at:?}");
        }
        for cut in [false, true] {
            answer(&one, &one, cut).unwrap();
        }
    }

    /// Two solids that share nothing: a cut, with no point made up for it.
    #[test]
    fn solids_apart_are_a_cut_without_a_point() {
        let one = block([0.0; 3], 2.0);
        let two = union(&one, &block([5.0; 3], 2.0));
        assert!(parted_at(&one, &two).is_none());
    }

    /// The body given holds together at a point already: that is not the chamfer's doing, and a
    /// further separation is named by its own point, not by the first the body has.
    #[test]
    fn a_separation_the_body_had_is_not_blamed() {
        let two = union(&block([0.0; 3], 2.0), &block([2.0; 3], 2.0));
        assert!(answer(&two, &two, false).is_ok());
        for at in [[1.0, 3.0, 1.0], [3.0, 5.0, 3.0]] {
            let three = union(&two, &ball(at));
            let named = parted_at(&two, &three).unwrap();
            let want = Point3::new(at[0], at[1] - 1.0, at[2]);
            assert!(named.distance(want) < 1e-9, "{named:?}");
        }
    }

    /// An edge of a thousand fins is read once however many of its uses are met, no fin before its
    /// block is paid for: a short grant or a stop ends it within the blocks paid. An ordinary edge's
    /// two are read at each use, at no cost of their own.
    #[test]
    fn a_long_fan_is_read_once_and_paid_for_by_the_block() {
        let one = block([0.0; 3], 2.0);
        let edge = one.edges().next().unwrap().id();
        let faces: Vec<_> = one.faces().map(scx_brep::Face::id).collect();
        let fins = |n: usize| -> Vec<Fin> {
            let around = faces.iter().cycle().take(n);
            around.map(|&f| Fin::new(f, Sense::Forward)).collect()
        };
        // what was read and asked for over `uses` of the edge, ended at the first refusal
        let run = |n: usize, uses: usize, grant: usize| {
            let (mut seen, mut asked, mut calls) = (0, 0, 0);
            let mut expanded = BTreeSet::new();
            let mut done = true;
            for _ in 0..uses {
                let read = fan(
                    edge,
                    fins(n).into_iter(),
                    &mut expanded,
                    &mut |units| {
                        assert!(units <= FAN);
                        calls += 1;
                        if asked + units > grant {
                            return Err(InsertError::Stopped);
                        }
                        asked += units;
                        Ok(())
                    },
                    |_| seen += 1,
                );
                if read.is_err() {
                    done = false;
                    break;
                }
            }
            (done, seen, asked, calls)
        };
        assert_eq!(run(2, 2, 0), (true, 4, 0, 0));
        assert_eq!(run(3, 3, 3), (true, 3, 3, 1));
        assert_eq!(run(1000, 1000, 1000), (true, 1000, 1000, 16));
        for grant in 0..1000 {
            let whole = grant / FAN * FAN;
            assert_eq!(run(1000, 1, grant), (false, whole, whole, grant / FAN + 1));
        }
    }

    /// Two blocks along one edge are one piece by it. Its four fins are paid for once, besides one
    /// for each face and each use.
    #[test]
    fn an_edge_of_four_fins_is_read_once_in_a_body() {
        let two = union(&block([0.0; 3], 2.0), &block([2.0, 2.0, 0.0], 2.0));
        let most = two.edges().map(|e| e.fins().len()).max();
        assert_eq!(most, Some(4));
        let mut asked = 0;
        let pieces = Pieces::of(&two, &mut |units| {
            asked += units;
            Ok(())
        })
        .unwrap();
        assert_eq!(pieces.count, 1);
        let uses: usize = two.faces().map(|f| f.uses().count()).sum();
        assert_eq!(asked, two.faces().len() + uses + 4);
    }

    /// Every unit asked for is paid before the read it is for: short of the whole there is no answer.
    #[test]
    fn a_parted_body_is_read_within_the_allowance() {
        let one = block([0.0; 3], 2.0);
        let two = union(&one, &ball([1.0, 3.0, 1.0]));
        let rim = one.edges().next().unwrap().id();
        let stop = Stop::new();
        let mut whole = Budget::unlimited();
        assert!(
            parted(&one, rim, &two, &mut whole, &stop)
                .unwrap()
                .is_some()
        );
        for grant in 0..whole.used() {
            let read = parted(&one, rim, &two, &mut Budget::new(grant), &stop);
            assert!(matches!(read, Err(InsertError::Exhausted(_))), "{grant}");
        }
    }

    /// Row `PF6158`: a post of radius 0.25 on a floor and a ball of 0.5 round its foot. The
    /// station's plane holds two such balls, one beside the edge's point and one across the
    /// post from it; the one grown from the edge is the first, its centre `(0.75, 0, 0.5)`.
    #[test]
    fn the_ball_grown_from_a_small_post_s_foot_is_the_one_beside_it() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let flat = Frame2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let ring = Circle2::new(flat, mm(0.25), Sense::Forward).unwrap();
        let foot = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let blend = Blend::new(
            [
                Support::new(
                    Arc::new(Surface::Plane(Plane::new(frame))),
                    Side::Front,
                    Curve2::Circle(ring),
                ),
                Support::new(
                    Arc::new(Surface::Cylinder(
                        Cylinder::new(frame, mm(0.25), Sense::Forward).unwrap(),
                    )),
                    Side::Front,
                    Curve2::Line(foot),
                ),
            ],
            Curve::Circle(Circle::new(frame, mm(0.25), Sense::Forward).unwrap()),
            Size::Constant(mm(0.5)),
            Section::Circle,
        )
        .unwrap();
        // the cylinder's `u` is its arc length: half way round is `pi / 4`
        let half = core::f64::consts::FRAC_PI_4;
        for (x, turn) in [(0.75, 0.0), (-0.75, half)] {
            let near = [Point2::new(x, 0.0), Point2::new(turn, 0.5)];
            let n = blend.feet_settled_from(0.0, near).unwrap();
            assert!(
                (n.centre - Point3::new(x, 0.0, 0.5)).length() < 1e-9,
                "{n:?}"
            );
        }
        let edge = [Point2::new(0.25, 0.0), Point2::new(0.0, 0.0)];
        let own = grown(&blend, (0.0, Point3::new(0.25, 0.0, 0.0)), edge, 1e-6).unwrap();
        assert!(
            (own.centre - Point3::new(0.75, 0.0, 0.5)).length() < 1e-9,
            "{own:?}"
        );
    }

    /// The pin's states as `Option<bool>`: 0 kept, 1 cut, 2 not judged.
    fn states(s: &[u8]) -> Vec<Option<bool>> {
        s.iter()
            .map(|&x| match x {
                0 => Some(true),
                1 => Some(false),
                _ => None,
            })
            .collect()
    }

    /// The pin's `a_section_far_past_both_neighbours_is_not_judged_a_cut` (T-4812's sliver
    /// rim, rounded 2 along a round 10; the reaches measured there): the section at station 26
    /// solved to a ball 31.8 out, wholly outside the part, is not the band's: not judged.
    #[test]
    fn a_section_far_past_both_neighbours_is_not_judged_a_cut() {
        let mut reaches = vec![
            4.81, 4.87, 4.94, 5.03, 5.12, 5.21, 5.27, 5.29, 5.30, 5.28, 5.21, 5.10, 5.00, 4.94,
            4.95, 5.05, 5.27, 5.66, 6.41, 6.05, 6.33, 6.59, 7.12, 6.78, 7.47, 6.49, 6.27, 5.86,
            5.57, 6.27, 5.27, 4.75,
        ];
        reaches[26] = 31.78;
        let mut s = vec![0_u8; 32];
        s[26] = 1;
        assert_eq!(foreign(&states(&s), &reaches, [None; 2]), vec![26]);
    }

    /// The pin's `foreign_sections_side_by_side_are_judged_against_the_band_around_them`.
    #[test]
    fn foreign_sections_side_by_side_are_judged_against_the_band_around_them() {
        let mut reaches = vec![5.0; 8];
        reaches[3] = 30.0;
        reaches[4] = 29.0;
        let s = states(&[0, 0, 0, 1, 1, 0, 0, 0]);
        assert_eq!(foreign(&s, &reaches, [None; 2]), vec![3, 4]);
    }

    /// The pin's `a_cutting_run_as_far_out_as_its_neighbours_stays_a_cut`: a run through a
    /// bridge as far out as its neighbours, one under twice as far, and a run with no section
    /// kept to judge against all stay cuts.
    #[test]
    fn a_cutting_run_as_far_out_as_its_neighbours_stays_a_cut() {
        assert!(foreign(&states(&[0, 0, 1, 1, 1, 0, 0, 1]), &[12.7; 8], [None; 2]).is_empty());
        let mut reaches = vec![5.0; 6];
        reaches[2] = 9.9;
        assert!(foreign(&states(&[0, 0, 1, 0, 0, 0]), &reaches, [None; 2]).is_empty());
        assert!(foreign(&states(&[1; 4]), &[5.0, 50.0, 5.0, 5.0], [None; 2]).is_empty());
    }

    /// Not the pin's (ruled 12-09, PF1258; #21937's round edge, reaches as the pin solves
    /// them): an edge with no kept section, its last six sections cut by balls 3.3 to 3.6 off
    /// it, whose tangent chain runs on at its end into a link kept at reach 1.25. Judged
    /// against that link they are foreign: none stays a cut. With no link kept beyond, they
    /// stay cuts (the pin's rule alone).
    #[test]
    fn a_run_with_no_kept_section_is_judged_against_the_kept_link_across_the_chain() {
        let mut s = vec![2_u8; 32];
        let mut reaches = vec![0.0; 32];
        for (i, r) in (26..32).zip([3.31, 3.36, 3.42, 3.47, 3.53, 3.58]) {
            s[i] = 1;
            reaches[i] = r;
        }
        let st = states(&s);
        assert_eq!(
            foreign(&st, &reaches, [None, Some(1.25)]),
            (26..32).collect::<Vec<_>>()
        );
        assert!(foreign(&st, &reaches, [None; 2]).is_empty());
        // a cut as far out as the link across: the band's own, kept a cut
        let near: Vec<f64> = reaches
            .iter()
            .map(|&r| if r > 0.0 { 1.3 } else { 0.0 })
            .collect();
        assert!(foreign(&st, &near, [None, Some(1.25)]).is_empty());
    }
}
