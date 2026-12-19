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

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, FeetNear, Station, Support};

use super::neighbour::{side_across, smooth_neighbours};
use super::{Run, Tracer, placeholder};
use crate::TraceError;
use crate::chain::curve_of;

/// One sampled section: the ball's centre and its feet, in the run's support order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Chord {
    pub(crate) centre: Point3,
    pub(crate) feet: [Point3; 2],
}

/// The stations of a run as sampled: its blend on the current supports and faces.
struct Rolling<'a> {
    body: &'a Brep,
    run: &'a Run,
    faces: [FaceId; 2],
    blend: Blend,
    /// The seam of the last swap ([`Rolling::swap`]).
    seam: Option<EdgeId>,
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
}

/// One piece of a run's sheet between support swaps (the pin's `Recovery::split_rail`): the
/// blend on the pair of supports its feet roll on, their faces, and its run of spine
/// parameters, from a seam section or the run's reach ([`span`]) to the next.
#[derive(Debug, Clone)]
pub(crate) struct Piece {
    pub(crate) blend: Blend,
    pub(crate) faces: [FaceId; 2],
    pub(crate) over: [f64; 2],
}

/// The most false-position steps of a seam section's solve.
const SEAM_STEPS: usize = 40;

/// The parameters a run's stations may take: from the least to the greatest end of its
/// rails (so past the chain's ends where a rail runs on).
pub(crate) fn span(run: &Run) -> [f64; 2] {
    let rails = run.rails();
    [rails[0][0].min(rails[1][0]), rails[0][1].max(rails[1][1])]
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
    marched(body, run, ts, proved, tol, None, &mut 0, budget, stop)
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
    let mut swaps = Vec::new();
    let chords = marched(
        body,
        run,
        ts,
        true,
        tol,
        Some(&mut swaps),
        &mut 0,
        budget,
        stop,
    )?;
    let mut seams: Vec<SeamSection> = swaps.into_iter().map(|s| s.at).collect();
    seams.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok((chords, seams))
}

/// The pieces of `run`'s sheet over its whole reach ([`span`]), in increasing parameter: the
/// run marched at `ts` as [`chords_and_seams`] does, split at each support swap's seam
/// section, each piece on the blend the march rolls on there. `None` where a swap's seam
/// section does not solve or bracket (where the piece would end is not known), or two swaps
/// fall out of order (a piece of no length, a swap at the reach, is in order).
///
/// # Errors
///
/// As [`chords_at`].
pub(crate) fn pieces(
    body: &Brep,
    run: &Run,
    ts: &[f64],
    tol: f64,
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
        budget,
        stop,
    )?;
    if swaps.len() != swapped {
        return Ok(None);
    }
    let [lo, hi] = span(run);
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
        });
    }
    below.reverse();
    let mut out = below;
    out.push(Piece {
        blend: run.blend().clone(),
        faces: run.faces(),
        over: [from, to],
    });
    for (k, s) in up.iter().enumerate() {
        let end = up.get(k + 1).map_or(hi, |n| n.at.0);
        out.push(Piece {
            blend: s.blend.clone(),
            faces: s.faces,
            over: [s.at.0, end],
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
        edge: run.edge(),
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
            seam: None,
        };
        let mut seed = first.uv();
        let mut last = start;
        let order: Vec<f64> = if into_out {
            part.to_vec()
        } else {
            part.iter().rev().copied().collect()
        };
        for t in order {
            stop.check()?;
            budget.charge(1)?;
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
                }
            } else {
                let s = r.blend.station_from(t, seed).map_err(station_err)?;
                let (faces, blend) = (r.faces, seams.is_some().then(|| r.blend.clone()));
                let s = r.on_faces(t, s, tol, budget, stop)?;
                let seam = r.seam.take();
                if seam.is_some() {
                    *swapped += 1;
                }
                if let (Some(out), Some(blend), Some(seam)) = (seams.as_deref_mut(), blend, seam)
                    && let Some(first) = [true, false]
                        .into_iter()
                        .find(|&f| pick(faces, f) != pick(r.faces, f))
                    && let Some(found) = seam_section(
                        body,
                        &blend,
                        Crossing {
                            first,
                            seam,
                            face: pick(faces, first),
                            between: [last, t],
                            seed,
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
                    });
                }
                seed = s.uv();
                Chord {
                    centre: s.centre(),
                    feet: s.feet(),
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
            if let Some(found) = self.swap(first, t, &s, tol, budget, stop)? {
                return Ok(found);
            }
        }
        Ok(s)
    }

    /// The station at `t` with the first slot's support (the second's where `first` is
    /// false) swapped for a smooth neighbour of its face whose foot lies on it; the swap is
    /// kept.
    fn swap(
        &mut self,
        first: bool,
        t: f64,
        s: &Station,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Station>, TraceError> {
        let edge = self.run.edge();
        let (_, edge_t) = curve_of(self.body, edge)?;
        let tracer = Tracer {
            sides: super::Sides::default(),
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
            settles: false,
            past: self.run.past(),
            unrolled: [None, None],
            swapped: [None, None],
            ruled: self.run.ruled,
            continued: self.run.continued,
            sampled: None,
            exits: None,
            exit_past_end: None,
            proofs: self.run.proofs(),
        };
        let face = pick(self.faces, first);
        let other = pick(self.faces, !first);
        let foot = pick(s.feet(), first);
        let [a, b] = self.blend.supports();
        let own_side = if first { a.side() } else { b.side() };
        for (seam, onto) in smooth_neighbours(&tracer, face, other, budget, stop)? {
            let Some(side) = side_across(self.body, seam, face, onto, own_side, budget, stop)?
            else {
                continue;
            };
            let Some(f) = self.body.face(onto) else {
                continue;
            };
            budget.charge(1)?;
            let Ok(inv) = f.surface().invert(foot, None, None, budget, stop) else {
                continue;
            };
            let at = inv.foot().at;
            let [u0, u1] = s.uv();
            let seeds = if first { [at, u1] } else { [u0, at] };
            let kept = if first { b } else { a };
            let moved = Support::new(Arc::new(f.surface().clone()), side, placeholder(at)?);
            let held = Support::new(
                kept.shared().clone(),
                kept.side(),
                placeholder(pick(seeds, !first))?,
            );
            let pair = if first { [moved, held] } else { [held, moved] };
            let own = &self.blend;
            let Ok(blend) = Blend::new(pair, own.spine().clone(), own.size(), own.section()) else {
                continue;
            };
            budget.charge(1)?;
            let Ok(next) = blend.station_from(t, seeds) else {
                continue;
            };
            if on_face(self.body, onto, pick(next.feet(), first), budget, stop)? == UvSide::Outside
            {
                continue;
            }
            self.blend = blend;
            self.seam = Some(seam);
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
    /// The seam.
    seam: EdgeId,
    /// The face the foot leaves, whose support the blend holds.
    face: FaceId,
    /// The parameters of the sections on either side.
    between: [f64; 2],
    /// The roots of the section before.
    seed: [Point2; 2],
}

/// The section of `blend` (on the support the foot leaves) whose foot lies on the seam of
/// `x` within [`SETTLED`] of `tol`: false position (Illinois) on the foot's signed distance
/// from the seam's curve across the face, `(foot - q) . (n x T)` with `q` the foot's nearest
/// point of the seam, `T` the seam's tangent and `n` the face's normal there, which changes
/// sign across the seam. `None` where a section does not solve, the seam's curve has no foot
/// or the face no normal there, the two ends do not bracket a crossing, or the steps run out.
fn seam_section(
    body: &Brep,
    blend: &Blend,
    x: Crossing,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SeamSection>, TraceError> {
    let (curve, [c0, c1]) = curve_of(body, x.seam)?;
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
     -> Result<Option<(f64, Station)>, TraceError> {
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
        Ok(Some(((foot - q.point).dot(w) / len, s)))
    };
    let [ta, tb] = x.between;
    let (Some((ga, sa)), Some((gb, _))) =
        (across(ta, x.seed, budget)?, across(tb, x.seed, budget)?)
    else {
        return Ok(None);
    };
    if ga * gb > 0.0 {
        return Ok(None);
    }
    let (mut lo, mut hi) = ((ta, ga), (tb, gb));
    let mut seed = sa.uv();
    for _ in 0..SEAM_STEPS {
        let t = lo.0 + (hi.0 - lo.0) * lo.1 / (lo.1 - hi.1);
        if !t.is_finite() {
            return Ok(None);
        }
        let Some((g, s)) = across(t, seed, budget)? else {
            return Ok(None);
        };
        if g.abs() <= SETTLED * tol {
            let chord = Chord {
                centre: s.centre(),
                feet: s.feet(),
            };
            return Ok(Some((t, chord)));
        }
        seed = s.uv();
        // the end kept twice is halved (Illinois), or one end could stay for good
        if g * lo.1 > 0.0 {
            lo = (t, g);
            hi.1 *= 0.5;
        } else {
            hi = (t, g);
            lo.1 *= 0.5;
        }
    }
    Ok(None)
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
