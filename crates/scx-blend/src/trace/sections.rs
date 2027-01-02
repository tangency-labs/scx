// Written for solidcorex. Apache-2.0.

//! The sections of a traced chain at sampled stations (row `BL63c`, the crease trim of a
//! chain whose section changes along it): at each station the ball touching both supports,
//! solved on the face its foot actually lies on.
//!
//! The pin's order of work (`fillet_executive::session::trim_at_creases`, over the sheet
//! `fillet_overflow` builds): the round's sheet is the ball rolled along the chain, its
//! supports swapped across each smooth seam a foot crosses (the pin's `Recovery`, the
//! roll-over of a spring curve past a smooth edge), and run on past the chain's ends on
//! the supports continued. Here a run of the trace is sampled at given parameters of its
//! spine, marched outward from the middle of its rails; a station whose foot lies off its
//! face is solved again on each face across a smooth seam of that face, seeded at the foot,
//! and the first whose foot is on its face is kept, with that face's support used from
//! there on. A foot off its face with no such neighbour (past the chain's ends) stays on
//! the support continued.
//!
//! The stations are solved by the blend's own station system; the sheet between them is
//! the loft's interpolant, so the sections are sampled, not certified.
//!
//! **Seam sections** ([`chords_and_seams`]). Where a foot crosses a seam between two
//! stations, its rail has a corner there (a ball rolled over a seam where the support's
//! curvature jumps turns its rail by a jump of its tangent), which the loft's interpolant
//! would round off. The section where the foot is on the seam is solved on the support the
//! foot leaves, by false position on the foot's signed distance from the seam's curve across
//! the face, so the sheet can turn its corner there: the pin's sheet is one piece per pair of
//! supports, split where its rail rolls over a seam (`Recovery::split_rail`).

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, UvSide};
use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::blend::{Blend, FeetNear, Station, Support};

use super::neighbour::{led_across, side_across, smooth_neighbours, smooth_seams};
use super::{AfterExit, Run, TraceEnd, Tracer, placeholder};
use crate::TraceError;
use crate::chain::{accuracy, curve_of, fin_sense};

/// One sampled section: the ball's centre and its feet, in the run's support order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Chord {
    pub(crate) centre: Point3,
    pub(crate) feet: [Point3; 2],
    /// Whether `centre` is the edge's own point, on the other side of the chord from a ball's: a
    /// chamfer held from the edge ([`scx_surface::blend::Size::from_edge`]) rolls no ball.
    pub(crate) on_edge: bool,
}

/// The stations of a run as sampled: its blend on the current supports and faces.
struct Rolling<'a> {
    body: &'a Brep,
    run: &'a Run,
    faces: [FaceId; 2],
    blend: Blend,
    /// The seams between the two faces of the last swap ([`Rolling::swap`]).
    seams: Option<Vec<EdgeId>>,
    /// Whether the last swap was over a seam's line run on past its end ([`Over::RunOn`]).
    run_on: bool,
    /// The feet already found on a neighbour.
    known: &'a mut FeetFound,
}

/// The feet found on the faces across smooth seams ([`Rolling::swap`]), by the face and the point asked for,
/// for one body. The search over a whole net is most of the work of a march that leaves its faces, and the
/// same points are asked for again: over a seam and then past its end, and at the ends of a run each time it is
/// marched. The search starts from nothing but the point, so a foot kept is the one it would find.
#[derive(Debug, Default)]
pub(crate) struct FeetFound(BTreeMap<(FaceId, [u64; 3]), Point2>);

impl FeetFound {
    /// Where `p`'s foot on the face `onto` of `body` is; `None` where there is no such face or the search
    /// does not end. Only a search that did is kept.
    fn foot(
        &mut self,
        body: &Brep,
        onto: FaceId,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Point2> {
        let key = (onto, p.to_array().map(f64::to_bits));
        if let Some(&at) = self.0.get(&key) {
            return Some(at);
        }
        let inv = (body.face(onto)?.surface()).invert(p, None, None, budget, stop);
        let at = inv.ok()?.foot().at;
        self.0.insert(key, at);
        Some(at)
    }
}

/// Where a foot off its face is taken by a neighbour across a smooth seam ([`Rolling::swap`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Over {
    /// Over the seam: its foot is on the neighbour.
    Seam,
    /// Past the seam's end, off the body: its foot is across the seam's line or conic run on,
    /// where both faces run on as they are (#2724). The support changes there as it does
    /// on the seam.
    RunOn,
}

/// A section solved where a foot lies on a seam: its parameter and section (the module docs).
pub(crate) type SeamSection = (f64, Chord);

/// A support swap the march made ([`Rolling::swap`]): the seam section where the foot
/// crosses, and the blend and faces it rolls on past it, away from the middle of the rails.
struct Swapped {
    at: SeamSection,
    blend: Blend,
    faces: [FaceId; 2],
    /// Whether the march met it going up the run (the blend holds above `at`), else down.
    up: bool,
    /// The sections the march solved on that blend past it, in the order met.
    met: Vec<Met>,
}

/// A solved section: its parameter and its feet's parameters on the two supports.
pub(crate) type Met = (f64, [Point2; 2]);

/// One piece of a run's sheet between support swaps (the pin's `Recovery::split_rail`): the
/// blend on the pair of supports its feet roll on, their faces, and its run of spine
/// parameters, from a seam section or the run's reach ([`span`]) to the next.
#[derive(Debug, Clone)]
pub(crate) struct Piece {
    pub(crate) blend: Blend,
    pub(crate) faces: [FaceId; 2],
    pub(crate) over: [f64; 2],
    /// Whether it rolls on the run's own supports, which the run's joints are read on.
    pub(crate) own: bool,
    /// The sections the march solved on it past its swap, in increasing parameter; none for the
    /// run's own piece, whose supports have its traced rails.
    pub(crate) met: Vec<Met>,
}

impl Piece {
    /// Its blend with each support's rail through the feet the march solved ([`Piece::met`]), where
    /// a station's Newton starts: a swapped support has the one foot it was swapped at, from which
    /// the sections of a piece a good way round a rim do not settle. The blend as it is where the
    /// march solved fewer than two.
    pub(crate) fn on_its_rails(&self) -> Blend {
        let mut knots: Vec<f64> = Vec::with_capacity(self.met.len() + 2);
        let mut on: [Vec<[f64; 2]>; 2] = [Vec::new(), Vec::new()];
        // held at the nearest section's feet as far as the piece's own ends
        let ends = [self.met.first(), self.met.last()].map(|m| m.map(|m| m.1));
        let first = ends[0].map(|uv| (self.over[0], uv));
        let last = ends[1].map(|uv| (self.over[1], uv));
        for (t, uv) in first
            .into_iter()
            .chain(self.met.iter().copied())
            .chain(last)
        {
            if !(self.over[0] <= t && t <= self.over[1]) || knots.last().is_some_and(|k| *k >= t) {
                continue;
            }
            knots.push(t);
            for (row, p) in on.iter_mut().zip(uv) {
                row.push([p.x, p.y]);
            }
        }
        let (Some(&a), Some(&b)) = (knots.first(), knots.last()) else {
            return self.blend.clone();
        };
        let all: Vec<f64> = core::iter::once(a).chain(knots).chain([b]).collect();
        let Ok(knots) = KnotVector::new(1, all) else {
            return self.blend.clone();
        };
        let rails = on.map(|row| NurbsCurve::new(knots.clone(), row, None).ok());
        let [Some(r0), Some(r1)] = rails else {
            return self.blend.clone();
        };
        let [s0, s1] = self.blend.supports();
        let pair = [
            s0.with_rail(Curve2::Nurbs(Arc::new(r0))),
            s1.with_rail(Curve2::Nurbs(Arc::new(r1))),
        ];
        let own = &self.blend;
        Blend::new(pair, own.spine().clone(), own.size().clone(), own.section())
            .map_or_else(|_| own.clone(), |b| b.narrowing_as(own))
    }
}

/// The most false-position steps of a seam section's solve.
const SEAM_STEPS: usize = 40;

/// The parameters a run's stations may take: from the least to the greatest end of its
/// rails (so past the chain's ends where a rail runs on).
pub(crate) fn span(run: &Run) -> [f64; 2] {
    let rails = run.rails();
    [rails[0][0].min(rails[1][0]), rails[0][1].max(rails[1][1])]
}

/// [`span`], run on to the link's end where the run stops short of its join. Row `PF1992`: a
/// run led over a seam from its edge's own face ends for both rails where its foot comes back
/// over that seam, since the led support has no section past it; the link goes on there on the
/// face the lead came from ([`Rolling::back_over`]), to the end vertex the run's other rail is
/// joined at; at an open end, on past the vertex as any run's sheet goes (the chain beside a
/// window: the slope link's foot stands on the round for 1.21 of its 2.05 and on the slope for
/// the rest, and the sheet ended where it rolls back).
///
/// # Errors
///
/// Those of reading the link's edge.
pub(crate) fn reach(body: &Brep, run: &Run) -> Result<[f64; 2], TraceError> {
    let mut out = span(run);
    if run.blend().supports().iter().all(|s| s.leads().is_empty()) {
        return Ok(out);
    }
    let along = run.along(body)?;
    let (_, over) = along.curve(body)?;
    let ends = along.ends(body)?;
    for (i, (end, slot)) in ends.into_iter().zip(out.iter_mut()).enumerate() {
        let at = run.ends().map(|e| pick(e, i == 0));
        let joined = at
            .iter()
            .any(|e| matches!(e, TraceEnd::Join { vertex } if *vertex == end));
        let left = at.iter().any(|e| matches!(e, TraceEnd::Boundary { .. }));
        let t = pick(over, i == 0);
        if joined && left {
            *slot = if i == 0 { slot.min(t) } else { slot.max(t) };
        } else if left_neighbour(body, run, i) {
            // an open end: past it as far as the run may go, by at most half its edge
            let [a, b] = over;
            let half = 0.5 * (b - a);
            let [lo, hi] = run.reach();
            *slot = if i == 0 {
                slot.min(lo.max(t - half).min(t))
            } else {
                slot.max(hi.min(t + half).max(t))
            };
        }
    }
    Ok(out)
}

/// Whether at `end` of `run` a rail leaves a face that is not its edge's own: the smooth
/// neighbour the run lay on there, from which it rolls back.
fn left_neighbour(body: &Brep, run: &Run, end: usize) -> bool {
    let own: Vec<FaceId> = run.pieces().faces(body).collect();
    !own.is_empty()
        && run.faces().iter().zip(run.ends()).any(|(f, ends)| {
            matches!(pick(ends, end == 0), TraceEnd::Boundary { .. }) && !own.contains(f)
        })
}

/// The sections of `run` at the parameters `ts` (ascending, within [`span`]), each solved
/// on the face its foot lies on: marched from the middle of the rails' common span outward
/// both ways, so each support swap is seen in order (the module docs). Where `proved` is
/// false the sections are only compared with, and one whose feet are on its faces takes the
/// same root without the station's proof ([`Blend::feet_from`]), if no more than
/// [`SETTLED`] of `tol` is left of its system.
///
/// # Errors
///
/// [`TraceError::Station`] where a station on the run's own supports does not solve, the
/// budget's and the stop's.
pub(crate) fn chords_at(
    body: &Brep,
    run: &Run,
    ts: &[f64],
    proved: bool,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Chord>, TraceError> {
    let known = &mut FeetFound::default();
    marched(
        body, run, ts, proved, tol, None, &mut 0, known, budget, stop,
    )
}

/// [`chords_at`] proved, with the seam sections between them: for each pair of neighbouring
/// sections (the middle of the rails' common span among them) whose foot has moved onto
/// another face across a seam, the section where it crosses ([`seam_section`]), in increasing
/// parameter. A crossing whose section does not solve or bracket is left out.
///
/// # Errors
///
/// As [`chords_at`].
pub(crate) fn chords_and_seams(
    body: &Brep,
    run: &Run,
    ts: &[f64],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Chord>, Vec<SeamSection>), TraceError> {
    let known = &mut FeetFound::default();
    chords_seams_lost(body, run, ts, tol, known, budget, stop).map(|(at, seams, _)| (at, seams))
}

/// [`chords_and_seams`], and whether a crossing was left out.
///
/// # Errors
///
/// As [`chords_at`].
#[allow(clippy::type_complexity)]
pub(crate) fn chords_seams_lost(
    body: &Brep,
    run: &Run,
    ts: &[f64],
    tol: f64,
    known: &mut FeetFound,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Chord>, Vec<SeamSection>, bool), TraceError> {
    let mut swapped = 0;
    let mut swaps = Vec::new();
    let chords = marched(
        body,
        run,
        ts,
        true,
        tol,
        Some(&mut swaps),
        &mut swapped,
        known,
        budget,
        stop,
    )?;
    let lost = swaps.len() != swapped;
    let mut seams: Vec<SeamSection> = swaps.into_iter().map(|s| s.at).collect();
    seams.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok((chords, seams, lost))
}

/// The pieces of `run`'s sheet from `lo` to `hi` (its whole reach, [`reach`], or on past an end
/// of the chain), in increasing parameter: the
/// run marched at `ts` as [`chords_and_seams`] does, split at each support swap's seam
/// section, each piece on the blend the march rolls on there. `None` where a swap's seam
/// section does not solve or bracket (where the piece would end is not known), or two swaps
/// fall out of order (a piece of no length, a swap at the reach, is in order).
///
/// # Errors
///
/// As [`chords_at`].
#[allow(clippy::too_many_arguments)] // as `marched`
pub(crate) fn pieces(
    body: &Brep,
    run: &Run,
    [lo, hi]: [f64; 2],
    ts: &[f64],
    tol: f64,
    known: &mut FeetFound,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Piece>>, TraceError> {
    let mut swaps = Vec::new();
    let mut swapped = 0;
    marched(
        body,
        run,
        ts,
        true,
        tol,
        Some(&mut swaps),
        &mut swapped,
        known,
        budget,
        stop,
    )?;
    if swaps.len() != swapped {
        return Ok(None);
    }
    let (mut up, mut down): (Vec<Swapped>, Vec<Swapped>) = swaps.into_iter().partition(|s| s.up);
    up.sort_by(|a, b| a.at.0.total_cmp(&b.at.0));
    down.sort_by(|a, b| b.at.0.total_cmp(&a.at.0));
    // the middle piece on the run's own supports, then outward both ways
    let from = down.first().map_or(lo, |s| s.at.0);
    let to = up.first().map_or(hi, |s| s.at.0);
    let mut below: Vec<Piece> = Vec::with_capacity(down.len());
    for (k, s) in down.iter().enumerate() {
        let end = down.get(k + 1).map_or(lo, |n| n.at.0);
        below.push(Piece {
            blend: s.blend.clone(),
            faces: s.faces,
            over: [end, s.at.0],
            own: false,
            met: s.met.iter().rev().copied().collect(),
        });
    }
    below.reverse();
    let mut out = below;
    out.push(Piece {
        blend: run.blend().clone(),
        faces: run.faces(),
        over: [from, to],
        own: true,
        met: Vec::new(),
    });
    for (k, s) in up.iter().enumerate() {
        let end = up.get(k + 1).map_or(hi, |n| n.at.0);
        out.push(Piece {
            blend: s.blend.clone(),
            faces: s.faces,
            over: [s.at.0, end],
            own: false,
            met: s.met.clone(),
        });
    }
    // a swap at the run's reach itself leaves a piece of no length there, which the sheet
    // drops (row PF5366: a closed rim's top rail rolls onto the round at the link's end)
    if out.iter().any(|p| !(p.over[0] <= p.over[1])) {
        return Ok(None);
    }
    Ok(Some(out))
}

/// [`chords_at`], collecting the swaps into `seams` where given (each with its seam section,
/// where that solves) and counting every swap made in `swapped`.
#[allow(clippy::too_many_arguments)]
fn marched(
    body: &Brep,
    run: &Run,
    ts: &[f64],
    proved: bool,
    tol: f64,
    mut seams: Option<&mut Vec<Swapped>>,
    swapped: &mut usize,
    known: &mut FeetFound,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Chord>, TraceError> {
    let rails = run.rails();
    // the first station where both rails stand, then outward both ways
    let a = rails[0][0].max(rails[1][0]);
    let b = rails[0][1].min(rails[1][1]);
    let start = 0.5 * (a + b);
    let [s0, s1] = run.blend().supports();
    let station_err = |cause| TraceError::Station {
        edge: run.lead(),
        cause,
    };
    budget.charge(1)?;
    let first = run
        .blend()
        .station_from(start, [s0.rail().point(start), s1.rail().point(start)])
        .map_err(station_err)?;
    let mut out: Vec<Chord> = Vec::with_capacity(ts.len());
    let split = ts.partition_point(|t| *t < start);
    let (below, above) = ts.split_at(split);
    let mut downward: Vec<Chord> = Vec::with_capacity(below.len());
    for (part, into_out) in [(below, false), (above, true)] {
        let mut r = Rolling {
            body,
            run,
            faces: run.faces(),
            blend: run.blend().clone(),
            seams: None,
            run_on: false,
            known: &mut *known,
        };
        let mut seed = first.uv();
        let mut last = start;
        // the last section that solved, for a led foot's way back
        let mut was = first;
        // the swap the march is past, whose sections are kept
        let mut past: Option<usize> = None;
        let order: Vec<f64> = if into_out {
            part.to_vec()
        } else {
            part.iter().rev().copied().collect()
        };
        for t in order {
            stop.check()?;
            budget.charge(1)?;
            seed = r.start(t, (last, seed), budget, stop)?;
            let near = if proved {
                None
            } else {
                r.near(t, seed, tol, budget, stop)?
            };
            let c = if let Some(n) = near {
                seed = n.uv;
                Chord {
                    centre: n.centre,
                    feet: n.feet,
                    on_edge: r.blend.size().from_edge(),
                }
            } else {
                let before = r.faces;
                let (faces, blend) = (r.faces, seams.is_some().then(|| r.blend.clone()));
                let (s, back) = match r.blend.station_from(t, seed) {
                    Ok(s) => (r.on_faces(t, s, tol, budget, stop)?, false),
                    Err(cause) => match r.back_over(t, &was, tol, budget, stop)? {
                        Some(s) => (s, true),
                        None => return Err(station_err(cause)),
                    },
                };
                // the seam's section is solved on the support that has sections on both sides
                // of it: the one left, or, for a led foot's way back, the one come back to
                let (faces, blend) = if back {
                    (r.faces, blend.map(|_| r.blend.clone()))
                } else {
                    (faces, blend)
                };
                let crossed = r.seams.take();
                if crossed.is_some() {
                    *swapped += 1;
                    past = None;
                }
                if let (Some(out), Some(blend), Some(crossed)) =
                    (seams.as_deref_mut(), blend, crossed)
                    && let Some(first) = [true, false]
                        .into_iter()
                        .find(|&f| pick(before, f) != pick(r.faces, f))
                    && let Some(found) = crossing(
                        body,
                        &blend,
                        &crossed,
                        Crossing {
                            first,
                            face: pick(faces, first),
                            between: [last, t],
                            seed: if back { s.uv() } else { seed },
                            run_on: r.run_on,
                        },
                        tol,
                        budget,
                        stop,
                    )?
                {
                    out.push(Swapped {
                        at: found,
                        blend: r.blend.clone(),
                        faces: r.faces,
                        up: into_out,
                        met: Vec::new(),
                    });
                    past = Some(out.len() - 1);
                }
                if let (Some(out), Some(i)) = (seams.as_deref_mut(), past)
                    && let Some(at) = out.get_mut(i)
                {
                    at.met.push((t, s.uv()));
                }
                seed = s.uv();
                was = s;
                Chord {
                    centre: s.centre(),
                    feet: s.feet(),
                    on_edge: r.blend.size().from_edge(),
                }
            };
            last = t;
            if into_out {
                out.push(c);
            } else {
                downward.push(c);
            }
        }
    }
    downward.reverse();
    downward.extend(out);
    Ok(downward)
}

/// The share of the tolerance that may be left of an unproved section's system.
pub(crate) const SETTLED: f64 = 1e-3;

impl Rolling<'_> {
    /// Where Newton starts for the section at `t`: at the feet `last` of the section at `from`,
    /// or, for a chamfer held along its faces' sections ([`Blend::held_along`]) still on the
    /// run's own supports, on the run's traced rails there. Its distances are read along the
    /// faces from the edge, and from feet a sixteenth of a whole rim away its Newton does not
    /// settle, or settles on the mirror root across the edge (row `PF8635`). A foot past its
    /// rail's end is moved from the last section's as the edge itself moves on its support.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn start(
        &self,
        t: f64,
        (from, last): (f64, [Point2; 2]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[Point2; 2], TraceError> {
        if self.faces != self.run.faces() || !self.blend.held_along() {
            return Ok(last);
        }
        let mut out = last;
        let supports = self.blend.supports();
        for ((s, over), at) in supports.iter().zip(self.run.rails()).zip(&mut out) {
            if over[0] <= t && t <= over[1] {
                *at = s.rail().point(t);
                continue;
            }
            let surface = s.surface();
            let mut edge = [Point2::new(0.0, 0.0); 2];
            let mut read = true;
            for (e, x) in edge.iter_mut().zip([from, t]) {
                budget.charge(1)?;
                stop.check()?;
                match surface.invert(self.blend.spine().point(x), None, None, budget, stop) {
                    Ok(on) => *e = on.foot().at,
                    Err(_) => read = false,
                }
            }
            if !read {
                continue;
            }
            // the shorter way round a period
            let d = surface.domain();
            let step = |by: f64, period: Option<f64>| match period {
                Some(p) => by - p * (by / p).round(),
                None => by,
            };
            *at = Point2::new(
                at.x + step(edge[1].x - edge[0].x, d.u.period()),
                at.y + step(edge[1].y - edge[0].y, d.v.period()),
            );
        }
        Ok(out)
    }

    /// The unproved section at `t`; `None` where it does not settle or a foot of it is off
    /// its face.
    fn near(
        &self,
        t: f64,
        seed: [Point2; 2],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FeetNear>, TraceError> {
        let Ok(n) = self.blend.feet_from(t, seed) else {
            return Ok(None);
        };
        if n.residual > SETTLED * tol {
            return Ok(None);
        }
        for first in [true, false] {
            if !pick(self.run.past(), first)
                && on_face(
                    self.body,
                    pick(self.faces, first),
                    pick(n.feet, first),
                    budget,
                    stop,
                )? == UvSide::Outside
            {
                return Ok(None);
            }
        }
        Ok(Some(n))
    }

    /// `s` at `t`, or the station solved on the face across a smooth seam where a foot of
    /// `s` is off its face and on that neighbour (the module docs).
    fn on_faces(
        &mut self,
        t: f64,
        s: Station,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Station, TraceError> {
        for first in [true, false] {
            if pick(self.run.past(), first) {
                continue;
            }
            let foot = pick(s.feet(), first);
            if on_face(self.body, pick(self.faces, first), foot, budget, stop)? != UvSide::Outside {
                continue;
            }
            for over in [Over::Seam, Over::RunOn] {
                if let Some(found) = self.swap(first, t, &s, over, tol, budget, stop)? {
                    return Ok(found);
                }
            }
        }
        Ok(s)
    }

    /// The station at `t` on the face a led foot comes back to: past the station where a foot
    /// led over a seam comes back over it, its own support has no section, and the face the
    /// lead came from has. `s` is the last section that solved. `None` where neither support
    /// is led, or no neighbour of a led one has the foot.
    fn back_over(
        &mut self,
        t: f64,
        s: &Station,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Station>, TraceError> {
        for first in [true, false] {
            let [a, b] = self.blend.supports();
            let led = !(if first { a } else { b }).leads().is_empty();
            if led
                && !pick(self.run.past(), first)
                && let Some(found) = self.swap(first, t, s, Over::Seam, tol, budget, stop)?
            {
                return Ok(Some(found));
            }
        }
        Ok(None)
    }

    /// The station at `t` with the first slot's support (the second's where `first` is
    /// false) swapped for a smooth neighbour of its face whose foot lies on it, or past the end
    /// of their seam as `over` says; the swap is kept.
    #[allow(clippy::too_many_arguments)]
    fn swap(
        &mut self,
        first: bool,
        t: f64,
        s: &Station,
        over: Over,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Station>, TraceError> {
        let edge = self.run.along(self.body)?;
        let (_, edge_t) = edge.curve(self.body)?;
        let tracer = Tracer {
            held: Arc::default(),
            sides: super::Sides::default(),
            inward: [scx_num::vector2d::Vec2::default(); 2],
            body: self.body,
            edge,
            faces: self.faces,
            blend: self.blend.clone(),
            edge_t,
            tol,
            scale: s.offsets().into_iter().fold(0.0, |m, o| m.max(o.abs())),
            entry: None,
            vanish: [None, None],
            zeros: [None, None],
            runs_out: [false; 2],
            extension: [scx_surface::blend::SURFACE_EXTENSION; 2],
            proved: [None, None],
            carries: None,
            settles: false,
            passes_side: [false; 2],
            past: self.run.past(),
            stops: self.run.stops(),
            cut: self.run.cut(),
            unrolled: [None, None],
            swapped: [None, None],
            ruled: self.run.ruled,
            continued: self.run.continued,
            sampled: None,
            exits: None,
            exit_past_end: None,
            to_crossing: [super::Past::default(); 2],
            fold: None,
            rim: self.run.rim(),
            on_meeting: self.run.on_meeting,
            proofs: self.run.proofs(),
            grown: None,
            stretch: super::Stretch::Edge,
            flat_past: [[None; 2]; 2],
            ring_rail: None,
            planned: None,
            far_edge: [None; 2],
            after_exit: AfterExit::RollsOn,
            creased: None,
            scanned: None,
        };
        let face = pick(self.faces, first);
        let other = pick(self.faces, !first);
        let foot = pick(s.feet(), first);
        let [a, b] = self.blend.supports();
        let own_side = if first { a.side() } else { b.side() };
        for (seam, onto) in smooth_neighbours(&tracer, face, other, budget, stop)? {
            if over == Over::RunOn && !past_line(self.body, seam, face, foot, budget, stop)? {
                continue;
            }
            let Some(side) = side_across(self.body, seam, face, onto, own_side, budget, stop)?
            else {
                continue;
            };
            let Some(f) = self.body.face(onto) else {
                continue;
            };
            budget.charge(1)?;
            let Some(at) = self.known.foot(self.body, onto, foot, budget, stop) else {
                continue;
            };
            let [u0, u1] = s.uv();
            let seeds = if first { [at, u1] } else { [u0, at] };
            let (left, kept) = if first { (a, b) } else { (b, a) };
            let moved = Support::new(Arc::new(f.surface().clone()), side, placeholder(at)?);
            // row PF1992: a chamfer held from the edge measures over the face it leaves, and
            // the side kept over the faces it was led over, as the runs' own pieces do
            // (also where the run kept constant offsets between straight sections, which end
            // at the seam: [`super::neighbour::Start::held`])
            let size = self
                .run
                .held_at()
                .map_or_else(|| self.blend.size().clone(), |h| h.law.size());
            let moved = if size.from_edge() {
                led_across(
                    self.body,
                    &edge,
                    left,
                    (face, seam, onto),
                    pick(s.uv(), first),
                    moved,
                )?
            } else {
                moved
            };
            let held = kept.with_rail(placeholder(pick(seeds, !first))?);
            let pair = if first { [moved, held] } else { [held, moved] };
            let own = &self.blend;
            let Ok(blend) = Blend::new(pair, own.spine().clone(), size.clone(), own.section())
            else {
                continue;
            };
            let blend = blend.narrowing_as(own);
            budget.charge(1)?;
            let Ok(next) = blend.station_from(t, seeds) else {
                continue;
            };
            let landed = pick(next.feet(), first);
            let held = match over {
                Over::Seam => on_face(self.body, onto, landed, budget, stop)? != UvSide::Outside,
                Over::RunOn => !past_line(self.body, seam, onto, landed, budget, stop)?,
            };
            if !held {
                continue;
            }
            self.blend = blend;
            self.seams = Some(match over {
                Over::Seam => smooth_seams(&tracer, [face, onto], seam, budget, stop)?,
                Over::RunOn => vec![seam],
            });
            self.run_on = over == Over::RunOn;
            let [f0, f1] = &mut self.faces;
            *(if first { f0 } else { f1 }) = onto;
            return Ok(Some(next));
        }
        Ok(None)
    }
}

/// A foot's crossing of a seam between two neighbouring sections.
#[derive(Clone, Copy)]
struct Crossing {
    /// Which foot: the first support's, or the second's.
    first: bool,
    /// The face the foot leaves, whose support the blend holds.
    face: FaceId,
    /// The parameters of the sections on either side.
    between: [f64; 2],
    /// The roots of the section before.
    seed: [Point2; 2],
    /// Whether it crosses the seam's line run on past its end ([`Over::RunOn`]).
    run_on: bool,
}

/// The section of `x` on the one of `seams`, the edges its two faces share, that the foot
/// crosses ([`seam_section`]): the joint may be cut in several (by a hole through it), along
/// one line or not, and each is asked between its own ends. `None` where the foot crosses
/// none, or the sections found on two of them differ ([`one_section`]).
fn crossing(
    body: &Brep,
    blend: &Blend,
    seams: &[EdgeId],
    x: Crossing,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SeamSection>, TraceError> {
    let mut found: Vec<SeamSection> = Vec::new();
    for &seam in seams {
        found.extend(seam_section(body, blend, seam, x, tol, budget, stop)?);
    }
    Ok(one_section(&found, tol))
}

/// The section all of `found` are within `tol`: the centre and both feet of every two of them,
/// since a foot nearly at rest on the seam stands at one place in sections that differ. `None`
/// where two differ, or there is none.
fn one_section(found: &[SeamSection], tol: f64) -> Option<SeamSection> {
    let same = |a: &Chord, b: &Chord| {
        let ([a0, a1], [b0, b1]) = (a.feet, b.feet);
        a.centre.distance(b.centre) <= tol && a0.distance(b0) <= tol && a1.distance(b1) <= tol
    };
    let apart = found
        .iter()
        .enumerate()
        .any(|(i, (_, a))| found.iter().skip(i + 1).any(|(_, b)| !same(a, b)));
    if apart { None } else { found.first().copied() }
}

/// The section of `blend` (on the support the foot leaves) whose foot lies on `seam`
/// within [`SETTLED`] of `tol`: false position (Illinois) on the foot's signed distance
/// from the seam's curve across the face, `(foot - q) . (n x T)` with `q` the foot's nearest
/// point of the seam, `T` the seam's tangent and `n` the face's normal there, which changes
/// sign across the seam. That distance is blind along the seam, so a section's foot must also
/// stand within the seam's own accuracy of the seam between its ends: past them it is on the
/// seam's continuation, not on the seam, and crosses it only where that is asked
/// ([`Crossing::run_on`]). One end already on the seam is
/// the section itself; with both the foot runs along the seam and crosses it nowhere that the
/// two tell. `None` there, and where a section does not solve, the seam's curve has no foot
/// or the face no normal there, the two ends do not bracket a crossing, or the steps run out.
fn seam_section(
    body: &Brep,
    blend: &Blend,
    seam: EdgeId,
    x: Crossing,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SeamSection>, TraceError> {
    let (curve, [c0, c1]) = if x.run_on {
        match run_on_curve(body, seam, budget, stop)? {
            Some(of) => of,
            None => return Ok(None),
        }
    } else {
        let (curve, over) = curve_of(body, seam)?;
        (Cow::Borrowed(curve), over)
    };
    let Some(edge) = body.edge(seam) else {
        return Ok(None);
    };
    let near = accuracy(body, edge) + SETTLED * tol;
    let Some(over) = Extent1d::new(c0, c1) else {
        return Ok(None);
    };
    let Some(face) = body.face(x.face) else {
        return Ok(None);
    };
    let surface = face.surface();
    let across = |t: f64,
                  seed: [Point2; 2],
                  budget: &mut Budget|
     -> Result<Option<(f64, bool, Station)>, TraceError> {
        stop.check()?;
        budget.charge(1)?;
        let Ok(s) = blend.station_from(t, seed) else {
            return Ok(None);
        };
        let foot = pick(s.feet(), x.first);
        let Ok(inv) = curve.invert_within(foot, Some(&over), budget, stop) else {
            return Ok(None);
        };
        let q = inv.foot();
        let tangent = curve.jet::<1>(q.at, Approach::Above).d[0];
        let Ok(on) = surface.invert(q.point, None, None, budget, stop) else {
            return Ok(None);
        };
        let Some(n) = surface.normal(on.foot().at, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let w = n.as_vec().cross(tangent);
        let len = w.length();
        if len.is_nan() || len <= 0.0 {
            return Ok(None);
        }
        let g = (foot - q.point).dot(w) / len;
        // `q` may lie past the seam's ends, on its line or conic run on
        let on = g.abs() <= SETTLED * tol
            && (x.run_on || curve.foot_within(&over, foot, inv).distance <= near);
        Ok(Some((g, on, s)))
    };
    let [ta, tb] = x.between;
    let (Some((ga, on_a, sa)), Some((gb, on_b, sb))) =
        (across(ta, x.seed, budget)?, across(tb, x.seed, budget)?)
    else {
        return Ok(None);
    };
    let section = |t: f64, s: &Station| {
        let (centre, feet) = (s.centre(), s.feet());
        let on_edge = blend.size().from_edge();
        Some((
            t,
            Chord {
                centre,
                feet,
                on_edge,
            },
        ))
    };
    // An end whose foot is on the seam as near as the steps below take one to be is the
    // crossing: a foot that comes to the seam almost at rest at the run's reach stands off it
    // by a rounding, on either side, and the two ends need not bracket it (PF7148).
    match (on_a, on_b) {
        (true, true) => return Ok(None),
        (true, false) => return Ok(section(ta, &sa)),
        (false, true) => return Ok(section(tb, &sb)),
        (false, false) => {}
    }
    if ga * gb > 0.0 {
        return Ok(None);
    }
    let (mut lo, mut hi) = ((ta, ga), (tb, gb));
    // the parameter each end was solved at, and its feet: a step is solved from the nearer end,
    // as a section far along the edge is no start for one beside the other end (row PF1992)
    let mut from = [(ta, sa.uv()), (tb, sb.uv())];
    for _ in 0..SEAM_STEPS {
        let t = lo.0 + (hi.0 - lo.0) * lo.1 / (lo.1 - hi.1);
        if !t.is_finite() {
            return Ok(None);
        }
        let [a, b] = from;
        let (_, seed) = if (t - a.0).abs() <= (t - b.0).abs() {
            a
        } else {
            b
        };
        let Some((g, on, s)) = across(t, seed, budget)? else {
            return Ok(None);
        };
        if on {
            return Ok(section(t, &s));
        }
        if g.abs() <= SETTLED * tol {
            return Ok(None); // across the seam's line, past its end
        }
        // the end kept twice is halved (Illinois), or one end could stay for good
        if g * lo.1 > 0.0 {
            lo = (t, g);
            from = [(t, s.uv()), b];
            hi.1 *= 0.5;
        } else {
            hi = (t, g);
            from = [a, (t, s.uv())];
            lo.1 *= 0.5;
        }
    }
    Ok(None)
}

/// The curve `seam` runs on along past its ends, and the seam's own range on it: its line, circle or
/// ellipse, or the line a spline is within the body's zone, from its start to its end. `None` for any
/// other curve, which has no run-on of its own.
///
/// # Errors
///
/// A spent budget or a stop: each pole of a spline is paid for.
#[allow(clippy::type_complexity)]
fn run_on_curve<'a>(
    body: &'a Brep,
    seam: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Cow<'a, Curve>, [f64; 2])>, TraceError> {
    let (curve, [a, b]) = curve_of(body, seam)?;
    if matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)) {
        return Ok(Some((Cow::Borrowed(curve), [a, b])));
    }
    let Some(over) = Extent1d::new(a, b) else {
        return Ok(None);
    };
    let within = body.resolution().zone().mm();
    let line = curve.line_within_paid(over, within, || {
        stop.check()?;
        budget.charge(1)?;
        Ok::<_, TraceError>(())
    })?;
    let Some((from, along)) = line else {
        return Ok(None);
    };
    let length = curve.point(a).distance(curve.point(b));
    Ok(Line::new(from, along)
        .ok()
        .map(|l| (Cow::Owned(Curve::Line(l)), [0.0, length])))
}

/// Whether `foot` stands on the far side of `seam`'s curve run on ([`run_on_curve`]), seen from
/// `face`: past the end of the seam, where neither of its faces holds the foot. `false` for a seam
/// that has no run-on of its own, and where a side is not read.
fn past_line(
    body: &Brep,
    seam: EdgeId,
    face: FaceId,
    foot: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Some((curve, _)) = run_on_curve(body, seam, budget, stop)? else {
        return Ok(false);
    };
    let (Some(f), Ok(sense)) = (body.face(face), fin_sense(body, seam, face)) else {
        return Ok(false);
    };
    stop.check()?;
    budget.charge(2)?;
    let Ok(inv) = curve.invert_within(foot, None, budget, stop) else {
        return Ok(false);
    };
    let q = inv.foot();
    let Ok(on) = f.surface().invert(q.point, None, None, budget, stop) else {
        return Ok(false);
    };
    let Some(n) = f.surface().normal(on.foot().at, [Approach::Above; 2]) else {
        return Ok(false);
    };
    // a face lies to the left of its fin, seen down its surface's normal
    let left = n.as_vec().cross(curve.jet::<1>(q.at, Approach::Above).d[0]);
    let side = (foot - q.point).dot(left);
    Ok(match sense {
        Sense::Forward => side < 0.0,
        Sense::Reversed => side > 0.0,
    })
}

/// The first of `pair`, or the second where `first` is false.
fn pick<T: Copy>(pair: [T; 2], first: bool) -> T {
    let [a, b] = pair;
    if first { a } else { b }
}

/// Where `p` (on `face`'s surface) lies against the face: its foot's parameters read
/// against the face's region; [`UvSide::Near`] where the region cannot tell.
fn on_face(
    body: &Brep,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<UvSide, TraceError> {
    let Some(f) = body.face(face) else {
        return Ok(UvSide::Outside);
    };
    budget.charge(1)?;
    let Ok(inv) = f.surface().invert(p, None, None, budget, stop) else {
        return Ok(UvSide::Near);
    };
    let uv: Point2 = inv.foot().at;
    Ok(f.contains_uv(uv).unwrap_or(UvSide::Near))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EdgeShape};
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_num::vector3d::Vec3;
    use scx_surface::blend::{Section, Side, Size};

    use super::*;

    const TOL: f64 = 1e-6;

    /// A foot asked for again is the same to the bit and searched for once; another point, another face
    /// and a search that ran out of budget are searched for.
    #[test]
    fn a_foot_asked_for_again_is_not_searched_for() {
        let doc = Document::default();
        let size = [10.0; 3].map(Length::from_mm);
        let block = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc));
        let body = scx_bodyq::nurbs_twin(&block.unwrap().body, &[])
            .unwrap()
            .body;
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let stop = Stop::new();
        let mut known = FeetFound::default();
        let mut ask = |f: FaceId, p: Point3, grant: u64| {
            let mut budget = Budget::new(grant);
            let at = known.foot(&body, f, p, &mut budget, &stop);
            (at.map(|q| [q.x.to_bits(), q.y.to_bits()]), budget.used())
        };
        let (p, q) = (Point3::new(3.1, 4.2, 5.3), Point3::new(3.1, 4.2, 5.4));
        assert_eq!(ask(faces[0], p, 1).0, None);
        let (first, paid) = ask(faces[0], p, u64::MAX);
        assert!(first.is_some() && paid > 1, "{paid}");
        assert_eq!(ask(faces[0], p, 0), (first, 0));
        for (f, p) in [(faces[0], q), (faces[1], p)] {
            let (at, paid) = ask(f, p, u64::MAX);
            assert!(at.is_some() && paid > 0);
            assert_eq!(ask(f, p, 0), (at, 0));
        }
    }

    /// The seam section between the spine's `between` of the round of radius 4 along the edge
    /// `x = 0, z = 10` of the block `[0, wide] x [0, 10] x [0, 10]`, whose foot on the top runs
    /// up the line `x = 4`, across the top's edge through `at`.
    fn crossed(wide: f64, at: Point3, between: [f64; 2]) -> Option<SeamSection> {
        let doc = Document::default();
        let size = [wide, 10.0, 10.0].map(Length::from_mm);
        let body = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let seam = body
            .edges()
            .find(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                curve.point(interval.mid()).distance(at) < 1e-9
            })
            .unwrap()
            .id();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        // the face through `p` whose way out of the block is `out`, with the ball inside
        let mut support = |p: Point3, out: Vec3| {
            let (face, uv, n) = body
                .faces()
                .find_map(|f| {
                    let on = f.surface();
                    let inv = on.invert(p, None, None, &mut budget, &stop).ok()?;
                    let foot = inv.foot();
                    let n = on.normal(foot.at, [Approach::Above; 2])?.as_vec();
                    (foot.point.distance(p) < 1e-9 && n.dot(out).abs() > 0.5).then_some((
                        f,
                        foot.at,
                        n.dot(out),
                    ))
                })
                .unwrap();
            let side = if n > 0.0 { Side::Back } else { Side::Front };
            let rail = Curve2::Line(Line2::new(uv, Vec2::new(1.0, 0.0)).unwrap());
            let on = Support::new(Arc::new(face.surface().clone()), side, rail);
            (face.id(), uv, on)
        };
        let (top, on_top, a) = support(Point3::new(1.0, 5.0, 10.0), Vec3::new(0.0, 0.0, 1.0));
        let (_, on_side, b) = support(Point3::new(0.0, 5.0, 9.0), Vec3::new(-1.0, 0.0, 0.0));
        let spine = Line::new(Point3::new(0.0, 0.0, 10.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
        let blend = Blend::new(
            [a, b],
            Curve::Line(spine),
            Size::Constant(Length::from_mm(4.0)),
            Section::Circle,
        )
        .unwrap();
        let x = Crossing {
            first: true,
            face: top,
            between,
            seed: [on_top, on_side],
            run_on: false,
        };
        let found = seam_section(&body, &blend, seam, x, TOL, &mut budget, &stop).unwrap();
        // asked of every edge of the block, the foot crosses the same one
        let seams: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
        let among = crossing(&body, &blend, &seams, x, TOL, &mut budget, &stop).unwrap();
        assert_eq!(among.map(|(t, _)| t), found.as_ref().map(|(t, _)| *t));
        found
    }

    /// The top's edge at `y = 10`, crossed by the foot at (4, 10, 10) where the block is 8 wide.
    #[test]
    fn a_foot_on_the_seam_is_its_crossing_from_either_end() {
        let at = Point3::new(4.0, 10.0, 10.0);
        for between in [
            [9.0, 11.0],
            [11.0, 9.5],
            [9.0, 10.0],
            [10.0, 9.0],
            [11.0, 10.0],
        ] {
            let (t, chord) = crossed(8.0, at, between).unwrap();
            assert!((t - 10.0).abs() < 1e-8, "{between:?}: {t}");
            assert!(chord.feet[0].distance(at) < 1e-8, "{between:?}");
        }
        assert!(crossed(8.0, at, [8.0, 9.0]).is_none());
    }

    /// On a block 3 wide the foot passes the same line 1 past the edge's end: no crossing of the
    /// edge, though its distance across the line is 0 there.
    #[test]
    fn a_foot_on_the_seams_continuation_is_no_crossing() {
        let at = Point3::new(1.5, 10.0, 10.0);
        for between in [
            [9.0, 11.0],
            [11.0, 9.5],
            [9.0, 10.0],
            [10.0, 9.0],
            [10.0, 11.0],
        ] {
            assert!(crossed(3.0, at, between).is_none(), "{between:?}");
        }
    }

    /// On a block 4 wide the foot runs along the top's far edge: neither end is where it crosses.
    #[test]
    fn a_foot_along_the_seam_is_no_crossing() {
        let at = Point3::new(4.0, 5.0, 10.0);
        assert!(crossed(4.0, at, [4.0, 6.0]).is_none());
    }

    /// Sections whose first feet stand together are one only where the centre and the other foot
    /// do too, whichever seam was asked first.
    #[test]
    fn sections_that_share_one_foot_are_not_one_section() {
        let chord = |centre: [f64; 3], feet: [[f64; 3]; 2]| {
            let p = |[x, y, z]: [f64; 3]| Point3::new(x, y, z);
            (
                1.0,
                Chord {
                    centre: p(centre),
                    feet: feet.map(p),
                    on_edge: false,
                },
            )
        };
        let near = 0.4 * TOL;
        let a = chord([4.0, 0.0, 6.0], [[4.0, 0.0, 10.0], [0.0, 0.0, 6.0]]);
        let same = chord([4.0, near, 6.0], [[4.0, near, 10.0], [0.0, near, 6.0]]);
        let foot = chord([4.0, 0.0, 6.0], [[4.0, 0.0, 10.0], [0.0, 0.1, 6.0]]);
        let centre = chord([4.0, 0.1, 6.0], [[4.0, 0.0, 10.0], [0.0, 0.0, 6.0]]);
        assert_eq!(one_section(&[], TOL), None);
        assert_eq!(one_section(&[a], TOL), Some(a));
        assert_eq!(one_section(&[a, same], TOL), Some(a));
        assert_eq!(one_section(&[same, a], TOL), Some(same));
        for other in [foot, centre] {
            for found in [[a, other], [other, a]] {
                assert_eq!(one_section(&found, TOL), None);
            }
        }
        // each within the tolerance of the middle one, and not of each other: in no order
        let far = chord([4.0, 1.6 * TOL, 6.0], [[4.0, 0.0, 10.0], [0.0, 0.0, 6.0]]);
        let mid = chord([4.0, 0.8 * TOL, 6.0], [[4.0, 0.0, 10.0], [0.0, 0.0, 6.0]]);
        for found in [[mid, a, far], [a, mid, far], [far, a, mid]] {
            assert_eq!(one_section(&found, TOL), None);
        }
    }
}
