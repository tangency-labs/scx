// Written for solidcorex. Apache-2.0.
//! A use whose pcurve runs a hair past a closed direction's seam, put on the seam (the pin's
//! `onto_seam`, `solidcore_step::assembly`).
//!
//! A closed spline restarted at a vertex that stands off its closing point (a vertex a hair
//! off a tube's seam, SolidCraft's `step_spline_tube_seam`) has its exact pcurve on the face
//! start and end that hair past the seam, while the seam's own uses end on it: the loop then
//! spans a period and that hair, and the check refuses the face as covering the stretch twice
//! (`FaceWraps`). Its control points past the seam are moved onto it, as the pin moves them,
//! where they lie past it by no more than the use misses the uses beside it that end on the
//! seam, at its own vertices. A B-spline is a convex combination of its control points, so the
//! pcurve then lies within the period and moves by no more than its points did. The moved
//! pcurve's gap from its edge's curve is certified and recorded on the use: the file's
//! measured gap, not a widened tolerance.
//!
//! The seam is where the loop's own seam edge lies, the edge it runs along twice, a period
//! apart: a loop may be written a whole period from the surface's base period, or round a
//! seam edge half a turn from it (PF4226: a tube written a turn below its base, cylinders whose
//! file seam is at half a turn). Without such an edge the base period is the seam, as in the
//! pin.
//!
//! A closed-form pcurve has no control points to move (the pin's pcurves are all splines). A
//! use beside the seam edge that runs past it at a vertex standing off the seam (a rim circle,
//! a cylinder's oblique section or a piece of either, its vertex a hair round from the seam's
//! ruling: PF4226) is left exact, and the seam edge's two uses are tilted at that vertex onto
//! the uses beside them instead: their coordinate along the closed direction stays affine in
//! the edge's parameter (the same kind, a line), each now meeting its neighbour, so every row
//! of the face covers one period. The tilted uses' gaps from the seam edge are certified, and
//! recorded: the vertex's standoff bounds the gap at the tilt's ends, but between them it is
//! read on the surface (a sphere's band, a torus's half: the size across the closed direction
//! is not affine along the seam, so the gap inside can pass the standoff).
//!
//! A seam edge that cannot be tilted (an exporter's spline arc, kept as written where its
//! vertex stands past the spline's end, its pcurve read through the surface's chart: PF8032,
//! SolidCraft's #36732) leaves the whole rim beside it to be turned round onto the seam
//! ([`turned`]).
//!
//! A gap past the file's stated accuracy is kept too, as the pin keeps its clamped rim
//! (PF4265): the pin covers the gap with the edge's tolerance, raised and named in a warning
//! (`raise_edges`, `cover_edge`); scx records the certified gap on the use, and the caller
//! reports it as a raise past the allowance, as for every other raised gap. The pin's 1 mm
//! cap on a raised tolerance is SMLib's limit, not ported (ruling 12-05, io slice 16): a
//! recorded accuracy that encloses the gap is true to its record. A tilt opens no band between
//! faces (the face still covers one period, its own seam edge the gap's other side), so the
//! body's volume does not depend on it.
//!
//! The check reads each use from its start and leaves its end to the next use's start (its
//! gap to the vertex held by the vertex's and edges' recorded accuracies). A neighbour that
//! runs past the seam only at its end, the seam use after it starting on the seam, is read as
//! covering one period, and the loop imports as written (as on main); the tilt is taken only
//! at a vertex where the neighbour past the period starts there.

use scx_brep::{Draft, EdgeId, EdgeShape, LoopRecord, UseGeom};
use scx_curve::{AngleAxis, AngleLine2, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Claim, Method, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::NurbsCurve;
use scx_surface::{GapError, Surface, pcurve_edge_gap};
use std::collections::BTreeMap;
use std::sync::Arc;

use super::{Assembler, Reach, Result};
use crate::GapKind;
use crate::import::BuildError;

/// The share of a period a pcurve may run past its seam and still be taken as on it (the
/// pin's `1e-9 * period`, `round` in `onto_seam`: the base period holds a trim that far past,
/// so such a use is left as it is, and a neighbour's end that near the seam ends on it).
const SEAM_ROUND: f64 = 1e-9;

/// A use moved onto the seam: its edge and the certified gap of its moved pcurve from the
/// edge's curve (mm; `None` within the zone).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct OntoSeam {
    pub(super) edge: EdgeId,
    pub(super) bound: Option<f64>,
}

/// A closed direction: its index (0 for `u`), where one period starts, and the period.
#[derive(Debug, Clone, Copy)]
struct Closed {
    k: usize,
    lo: f64,
    period: f64,
}

/// The coordinate `k` of `p`.
fn co(p: Point2, k: usize) -> f64 {
    if k == 0 { p.x } else { p.y }
}

/// The unit step along coordinate `k`.
fn along(k: usize) -> Vec2 {
    if k == 0 {
        Vec2::new(1.0, 0.0)
    } else {
        Vec2::new(0.0, 1.0)
    }
}

/// For each of a loop's uses (by their edges), the index of the loop's other use of the same
/// edge, if it has one.
fn twins(edges: &[EdgeId]) -> Vec<Option<usize>> {
    let mut at: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
    for (i, e) in edges.iter().enumerate() {
        at.entry(*e).or_default().push(i);
    }
    edges
        .iter()
        .enumerate()
        .map(|(i, e)| at.get(e)?.iter().copied().find(|&j| j != i))
        .collect()
}

/// Moves onto the seam, in each closed direction of `surface`, the uses of `records` whose
/// pcurves run past it by more than [`SEAM_ROUND`] of the period but by no more than they miss
/// the uses beside them that end on the seam, or tilts the seam edge's uses onto a closed form
/// beside them that starts past it, its chord past `zone` ([`seated`]), and records each moved
/// use's certified gap from its edge's curve as its bound (past the file's accuracy too, as the
/// pin raises its edge: PF4265). `entities` names each edge's source entity for a refusal. With `old`
/// only what 0.8.0 moved is; the flag given says whether a use it left was ([`Tilted::late`]).
///
/// # Errors
///
/// [`BuildError::Undecided`] or [`BuildError::Gap`] where a moved pcurve's gap cannot be
/// certified.
pub(super) fn onto_seam(
    draft: &Draft,
    surface: &Surface,
    records: &mut [LoopRecord],
    zone: f64,
    entities: &BTreeMap<EdgeId, u64>,
    old: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<OntoSeam>, bool)> {
    let mut since_0_8 = false;
    let dom = surface.domain();
    let closed: Vec<Closed> = [dom.u, dom.v]
        .iter()
        .enumerate()
        .filter_map(|(k, d)| match *d {
            ParamDomain::Periodic { period, base, .. } => Some(Closed {
                k,
                lo: base,
                period,
            }),
            _ => None,
        })
        .collect();
    let mut out = Vec::new();
    if closed.is_empty() {
        return Ok((out, since_0_8));
    }
    // How far apart two places of the surface are.
    let chord = |a: Point2, b: Point2| (surface.point(a) - surface.point(b)).length();
    for record in records.iter_mut() {
        let mut geoms: Vec<(Sense, UseGeom)> = record
            .uses
            .iter()
            .map(|u| (u.sense, u.geom.clone()))
            .collect();
        let edges: Vec<EdgeId> = record.uses.iter().map(|u| u.edge).collect();
        let twin = twins(&edges);
        let Seated {
            moved,
            mut tilts,
            late,
        } = seated(&mut geoms, &twin, &closed, &chord, zone);
        if old {
            let mut at = 0..;
            tilts.retain(|_| at.next().is_some_and(|i| !late.contains(&i)));
        } else {
            since_0_8 |= !late.is_empty();
        }
        // Each moved use's certified gap; a tilt's group is kept whole where each of its
        // uses has a pcurve and curve to read, else its uses stay as written.
        let mut kept: Vec<(usize, Option<f64>)> = Vec::with_capacity(moved.len());
        for i in moved {
            if let Some(c) = moved_gap(
                draft, surface, record, &geoms, i, zone, entities, budget, stop,
            )? {
                kept.push((i, c.bound));
            }
        }
        for group in tilts {
            let mut gaps = Vec::with_capacity(group.len());
            for &i in &group {
                if let Some(c) = moved_gap(
                    draft, surface, record, &geoms, i, zone, entities, budget, stop,
                )? {
                    gaps.push((i, c.bound));
                }
            }
            if gaps.len() == group.len() {
                kept.extend(gaps);
            }
        }
        kept.sort_by_key(|&(i, _)| i);
        for (i, bound) in kept {
            let (Some(u), Some((_, geom))) = (record.uses.get_mut(i), geoms.get(i)) else {
                continue;
            };
            let entity = entities.get(&u.edge).copied().unwrap_or(0);
            u.bound = match bound {
                Some(b) => {
                    let rec = Recorded::certified(
                        Claim::PcurveOnSurface,
                        Method::Interval,
                        Length::from_mm(b),
                    )
                    .ok_or(BuildError::Gap {
                        entity,
                        cause: GapError::NotFinite,
                    })?;
                    Some(Arc::new(rec))
                }
                None => None,
            };
            u.geom = geom.clone();
            out.push(OntoSeam {
                edge: u.edge,
                bound,
            });
        }
    }
    Ok((out, since_0_8))
}

/// The certified gap of the use `i` of `record`, its pcurve moved to `geoms[i]`, from its
/// edge's curve; `Ok(None)` for a use with no pcurve or curve to read.
fn moved_gap(
    draft: &Draft,
    surface: &Surface,
    record: &LoopRecord,
    geoms: &[(Sense, UseGeom)],
    i: usize,
    zone: f64,
    entities: &BTreeMap<EdgeId, u64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Certified>> {
    let (
        Some(u),
        Some((
            _,
            UseGeom::Pcurve {
                curve: moved,
                interval,
            },
        )),
    ) = (record.uses.get(i), geoms.get(i))
    else {
        return Ok(None);
    };
    let Some(view) = draft.edge(u.edge) else {
        return Ok(None);
    };
    let Some(EdgeShape::Curve { curve, .. }) = view.shape() else {
        return Ok(None);
    };
    let entity = entities.get(&u.edge).copied().unwrap_or(0);
    let bound = Assembler::gap(
        Reach::document(zone),
        entity,
        GapKind::PcurveToEdge,
        |(aim, then, carry_on)| {
            let a = pcurve_edge_gap(surface, moved, curve, interval, aim, budget, stop)?;
            let b = carry_on(a)
                .then(|| pcurve_edge_gap(surface, moved, curve, interval, then, budget, stop))
                .transpose()?;
            Ok((a, b))
        },
    )?;
    Ok(Some(Certified { bound }))
}

/// A moved use's certified gap from its edge's curve (mm; `None` within the zone).
#[derive(Debug, Clone, Copy)]
struct Certified {
    bound: Option<f64>,
}

/// The pin's `onto_seam` over one loop's uses (each its sense and its geometry, in the loop's
/// order; `twin` each use's other use of the same edge), in each `closed` direction.
///
/// The period is the loop's own ([`window`]): where its seam edge lies, else the base period.
/// A use's NURBS pcurve whose control points run past that period by more than [`SEAM_ROUND`]
/// of it, but by no more than the use misses the uses beside it that end on the seam at its
/// own two vertices, has those points put on the period's ends. The miss is taken round the
/// period (the seam's two sides are one place), and counts only neighbours ending on the seam:
/// with none, the use stays (a loop lifted past the seam, whose next use starts a turn back, is
/// no rounding). A loop of one use has no neighbour.
///
/// A closed-form pcurve past the seam has no points to move: the seam edge's two uses are
/// tilted onto it instead ([`tilted`]), where its chord at the tilt's ends, `chord` between
/// places on the surface, is past `zone` (within it the check takes the loop as one period, as
/// on main). Returns the uses moved: the NURBS ones and each tilt's group (whose uses the caller
/// keeps all or none).
fn seated(
    uses: &mut [(Sense, UseGeom)],
    twin: &[Option<usize>],
    closed: &[Closed],
    chord: &dyn Fn(Point2, Point2) -> f64,
    zone: f64,
) -> Seated {
    let n = uses.len();
    let mut out = Seated::default();
    if n < 2 {
        return out;
    }
    // Where each use starts and ends, in the loop's direction, as written.
    let ends: Vec<(Point2, Point2)> = uses
        .iter()
        .map(|(sense, g)| match g {
            UseGeom::Pcurve { curve, interval } => {
                let (s, e) = (curve.point(interval.min()), curve.point(interval.max()));
                if *sense == Sense::Forward {
                    (s, e)
                } else {
                    (e, s)
                }
            }
            UseGeom::Point(p) => (*p, *p),
        })
        .collect();
    for &c in closed {
        let Closed { k, period, .. } = c;
        let round = SEAM_ROUND * period;
        let seam = window(&ends, twin, c, round);
        let lo = seam.map_or(c.lo, |s| s.lo);
        let hi = lo + period;
        if !(round > 0.0 && lo.is_finite() && hi.is_finite()) {
            continue;
        }
        let on_end = |x: f64| (x - lo).abs() <= round || (x - hi).abs() <= round;
        let apart = |a: f64, b: f64| {
            let r = (a - b).rem_euclid(period);
            r.min(period - r)
        };
        for i in 0..n {
            let (Some(&(start, end)), Some(&(_, prev_end)), Some(&(next, _))) = (
                ends.get(i),
                ends.get((i + n - 1) % n),
                ends.get((i + 1) % n),
            ) else {
                continue;
            };
            let Some(miss) = [(co(start, k), co(prev_end, k)), (co(end, k), co(next, k))]
                .into_iter()
                .filter(|&(_, beside)| on_end(beside))
                .map(|(own, beside)| apart(own, beside))
                .reduce(f64::max)
            else {
                continue;
            };
            let Some((_, UseGeom::Pcurve { curve, .. })) = uses.get_mut(i) else {
                continue;
            };
            let Curve2::Nurbs(pc) = curve else { continue };
            let past = pc
                .points()
                .iter()
                .filter_map(|p| p.get(k).copied())
                .fold(0.0f64, |m, x| m.max(lo - x).max(x - hi));
            if !(past > round && past <= miss) {
                continue;
            }
            let points: Vec<[f64; 2]> = pc
                .points()
                .iter()
                .map(|p| {
                    let mut q = *p;
                    if let Some(x) = q.get_mut(k) {
                        *x = x.clamp(lo, hi);
                    }
                    q
                })
                .collect();
            // The same knots and weights, and points within the old points' hull: valid as
            // the old curve was.
            let Ok(c) = NurbsCurve::new(
                pc.knot_vector().clone(),
                points,
                pc.weights().map(<[f64]>::to_vec),
            ) else {
                continue;
            };
            *curve = Curve2::Nurbs(Arc::new(c));
            if !out.moved.contains(&i) {
                out.moved.push(i);
            }
        }
        if let Some(seam) = seam {
            // Told from the seam edge's own form: a line's place along `k` can be tilted; a
            // spline's or a chart's cannot, and the rims beside it are turned onto it.
            if [seam.a, seam.b].iter().all(|&i| tilts(uses.get(i), k)) {
                let Tilted {
                    uses: mut group,
                    late,
                } = tilted(uses, &ends, seam, k, lo, hi, round, chord, zone, &out.moved);
                group.sort_unstable();
                if !group.is_empty() {
                    if late {
                        out.late.push(out.tilts.len());
                    }
                    out.tilts.push(group);
                }
            } else {
                for rim in turned(uses, &ends, seam, k, lo, hi, round, chord, zone) {
                    out.tilts.push(vec![rim]);
                }
            }
        }
    }
    out.moved.sort_unstable();
    out
}

/// The uses [`seated`] moved: NURBS pcurves put on the seam, and each tilt's group of seam
/// uses (its uses' indices), or a rim turned onto the seam alone, kept only where every use's
/// gap can be read.
#[derive(Debug, Default, PartialEq)]
struct Seated {
    moved: Vec<usize>,
    tilts: Vec<Vec<usize>>,
    /// Which of `tilts` 0.8.0 did not make ([`Tilted::late`]).
    late: Vec<usize>,
}

/// What [`tilted`] did.
#[derive(Debug, Default)]
struct Tilted {
    /// The uses tilted.
    uses: Vec<usize>,
    /// Whether it took a neighbour that is a spline, or two neighbours at one vertex that a fit read
    /// a hair apart, be it at the vertex that stays: 0.8.0 left the seam edge as it was there.
    late: bool,
}

/// A loop's seam edge in one closed direction: its two uses (`a` the one at `lo`, `b` the one
/// at `lo + period`), each of one place along the direction.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Seam {
    a: usize,
    b: usize,
    lo: f64,
}

/// The loop's seam edge in the closed direction `c` (`ends` its uses' ends in the loop's
/// order, `twin` each use's other use of the same edge): the first edge the loop runs along
/// twice whose two uses each keep one place along the direction (within `round`) a period
/// apart. Its lower use's place starts the loop's own period. `None` where the loop has no
/// such edge.
fn window(
    ends: &[(Point2, Point2)],
    twin: &[Option<usize>],
    c: Closed,
    round: f64,
) -> Option<Seam> {
    let Closed { k, period, .. } = c;
    let place = |i: usize| {
        let &(s, e) = ends.get(i)?;
        let (s, e) = (co(s, k), co(e, k));
        ((s - e).abs() <= round).then_some(s)
    };
    twin.iter().enumerate().find_map(|(i, t)| {
        let j = (*t)?;
        let (x, y) = (place(i)?, place(j)?);
        if i > j || ((x - y).abs() - period).abs() > round {
            return None;
        }
        Some(if x < y {
            Seam { a: i, b: j, lo: x }
        } else {
            Seam { a: j, b: i, lo: y }
        })
    })
}

/// Tilts the uses of `seam` (the loop's seam edge, its uses `uses` with their loop-order ends
/// `ends`, in the closed direction `k` of the loop's period `[lo, hi]`) onto the closed-form
/// uses beside them that run past the period at the seam's vertices. Returns the uses tilted.
///
/// At each of the seam edge's two vertices the use at `lo` and the use at `hi` meet their
/// neighbours; where the vertex stands off the seam by more than `round`, the two neighbours lie
/// that far off along `k`, the same amount on both sides (one place; two fitted neighbours may each
/// end a little beside it), and one of them past the period. The offsets are taken as written,
/// under half a period: a neighbour written a turn off is not a hair off, and is left as it is.
/// Where the one past the period starts at the vertex (the check reads it from there), and is no
/// NURBS one of `moved` (the pin's, its points put on the seam above; one that runs farther past
/// the seam than its vertex is not), both seam uses' ends there move along `k` onto their
/// neighbours; where it only ends there, the next use's start on the seam is where the check reads
/// the vertex, the loop covers one period as written, and that vertex stays. A use's place along
/// `k` must be affine in its parameter (a line, or an angle line whose angle runs the other way):
/// it stays so, through its two new ends. The tilt is taken only where some use's chord at its ends
/// (the vertex's standoff) is past `zone` (within it nothing needs moving). Between its ends the
/// gap can be larger (a sphere's band): the caller certifies and records each use's gap.
fn tilted(
    uses: &mut [(Sense, UseGeom)],
    ends: &[(Point2, Point2)],
    seam: Seam,
    k: usize,
    lo: f64,
    hi: f64,
    round: f64,
    chord: &dyn Fn(Point2, Point2) -> f64,
    zone: f64,
    moved: &[usize],
) -> Tilted {
    let n = uses.len();
    let Seam { a, b, .. } = seam;
    let mut late = false;
    let at = |i: usize| ends.get(i % n).copied();
    let kind = |i: usize| match uses.get(i % n) {
        Some((_, UseGeom::Pcurve { curve, .. })) => Some(curve),
        _ => None,
    };
    let spline = |i: usize| matches!(kind(i), Some(Curve2::Nurbs(_)));
    // A curve read through the surface's chart ends where the curve does, which a spline's does a
    // little off the vertex, as a fitted pcurve does.
    let read = |i: usize| spline(i) || matches!(kind(i), Some(Curve2::OnChart(_)));
    // The shift along `k` of each seam use's (start, end), in the loop's direction.
    let mut shift = [(0.0f64, 0.0f64); 2];
    // The seam edge's vertices: `a`'s end is `b`'s start, and `a`'s start is `b`'s end.
    let joints = [
        // (use a's end, its next) and (use b's start, its previous)
        (true, a + 1, b + n - 1),
        // (use a's start, its previous) and (use b's end, its next)
        (false, a + n - 1, b + 1),
    ];
    for (a_end, na, nb) in joints {
        let (Some(ea), Some(eb), Some(ra), Some(rb)) = (at(a), at(b), at(na), at(nb)) else {
            return Tilted::default();
        };
        // The seam uses' places at this vertex and their neighbours'.
        let (sa, sb, wa, wb) = if a_end {
            (co(ea.1, k), co(eb.0, k), co(ra.0, k), co(rb.1, k))
        } else {
            (co(ea.0, k), co(eb.1, k), co(ra.1, k), co(rb.0, k))
        };
        let (da, db) = (wa - sa, wb - sb);
        if da.abs() <= round && db.abs() <= round {
            continue;
        }
        // A hair off, not a turn: a neighbour written a period away is no standoff.
        let half = 0.5 * (hi - lo);
        if !(da.abs() < half && db.abs() < half) {
            return Tilted::default();
        }
        // One vertex: both sides are off the seam by the same amount, but for a neighbour fitted or
        // read from a spline, which ends beside it. Two closed forms that differ are no vertex,
        // and nothing is tilted, at the other vertex either. 0.8.0 took no two that differ, also
        // where this vertex stays as it is.
        let apart = (da - db).abs() > round;
        if apart && !read(na) && !read(nb) {
            return Tilted::default();
        }
        late |= apart;
        // Which neighbours are past the period, and which of them starts at the vertex: at `a`'s
        // end, `na` (next) starts there and `nb` (before `b`) ends there; at `a`'s start, the other
        // way round. Where only the one that ends there is past, the vertex is read as on the seam.
        // Both can be past where the two agree too, each by a rounding of the seam uses' own places:
        // there the one at `lo` is asked alone, as 0.8.0 did.
        let (past_a, past_b) = (wa < lo - round, wb > hi + round);
        if !(past_a || past_b) {
            return Tilted::default();
        }
        let (past, starts) = match (a_end, apart) {
            (true, _) => (na, past_a),
            (false, true) => (nb, past_b),
            (false, false) => (nb, !past_a),
        };
        if !starts {
            continue;
        }
        // A point (a collapsed edge) is nothing to tilt onto.
        if kind(past).is_none() || moved.contains(&(past % n)) {
            return Tilted::default();
        }
        late |= spline(past);
        // The check reads the vertex where the one that starts there does, so both seam uses take
        // its amount, and stay a period apart.
        let (da, db) = match (apart, a_end) {
            (false, _) => (da, db),
            (true, true) => (da, da),
            (true, false) => (db, db),
        };
        let [(a_start, a_end_shift), (b_start, b_end_shift)] = &mut shift;
        if a_end {
            (*a_end_shift, *b_start) = (da, db);
        } else {
            (*a_start, *b_end_shift) = (da, db);
        }
    }
    if shift.iter().all(|&(s, e)| s == 0.0 && e == 0.0) {
        return Tilted::default();
    }
    // Each seam use, tilted; all or none.
    let mut out: Vec<(usize, Curve2)> = Vec::with_capacity(2);
    let mut farthest = 0.0f64;
    for (i, (ds, de)) in [a, b].into_iter().zip(shift) {
        let Some((sense, UseGeom::Pcurve { curve, interval })) = uses.get(i) else {
            return Tilted::default();
        };
        // The shifts at the curve's own `min` and `max`.
        let (d0, d1) = if *sense == Sense::Forward {
            (ds, de)
        } else {
            (de, ds)
        };
        let (t0, t1) = (interval.min(), interval.max());
        let (p0, p1) = (curve.point(t0), curve.point(t1));
        let step = along(k);
        let most = d0.abs().max(d1.abs());
        let reach = [p0, p1]
            .into_iter()
            .map(|p| chord(p, p + step * most))
            .fold(0.0f64, f64::max);
        if t1 <= t0 {
            return Tilted::default();
        }
        farthest = farthest.max(reach);
        let Some(c) = affine_along(curve, k, t0, t1, d0, d1) else {
            return Tilted::default();
        };
        out.push((i, c));
    }
    if farthest <= zone {
        return Tilted::default();
    }
    let mut done = Vec::with_capacity(out.len());
    for (i, c) in out {
        if let Some((_, UseGeom::Pcurve { curve, .. })) = uses.get_mut(i) {
            *curve = c;
            done.push(i);
        }
    }
    Tilted { uses: done, late }
}

/// Whether the place of `u` along `k` can be shifted affinely ([`affine_along`]).
fn tilts(u: Option<&(Sense, UseGeom)>, k: usize) -> bool {
    let Some((_, UseGeom::Pcurve { curve, interval })) = u else {
        return false;
    };
    affine_along(curve, k, interval.min(), interval.max(), 0.0, 0.0).is_some()
}

/// Turns onto the seam each whole rim that starts past the period beside a seam edge that
/// cannot be tilted (an exporter's spline arc, read through the surface's chart).
///
/// The rim is one use between the seam edge's two, a circle whose angle runs along `k`. Both
/// its ends stand off the seam by the vertex's standoff round the rim, and its start angle is
/// turned back by that angle: its two ends are then the seam uses' ends, so each row of the
/// face covers one period. The circle is the same set of points; each is off its place at one
/// parameter by the standoff's chord at most, which the caller certifies and records. As in
/// [`tilted`], a standoff within `zone`, a rim that only ends past the period, and one written
/// a turn off stay as written. Returns the uses turned.
fn turned(
    uses: &mut [(Sense, UseGeom)],
    ends: &[(Point2, Point2)],
    Seam { a, b, .. }: Seam,
    k: usize,
    lo: f64,
    hi: f64,
    round: f64,
    chord: &dyn Fn(Point2, Point2) -> f64,
    zone: f64,
) -> Vec<usize> {
    let n = uses.len();
    let mut out = Vec::new();
    for (before, after) in [(a, b), (b, a)] {
        let rim = (before + 1) % n;
        if (rim + 1) % n != after {
            continue;
        }
        let (Some(&(_, from)), Some(&(start, end)), Some(&(to, _))) =
            (ends.get(before), ends.get(rim), ends.get(after))
        else {
            continue;
        };
        let (ds, de) = (co(start, k) - co(from, k), co(end, k) - co(to, k));
        let past = co(start, k) < lo - round || co(start, k) > hi + round;
        if !past || ds.abs() >= 0.5 * (hi - lo) || (ds - de).abs() > round {
            continue;
        }
        if chord(start, start + along(k) * -ds) <= zone {
            continue;
        }
        let Some((_, UseGeom::Pcurve { curve, .. })) = uses.get_mut(rim) else {
            continue;
        };
        let Curve2::AngleLine(l) = &*curve else {
            continue;
        };
        let angle_k = match l.axis() {
            AngleAxis::U => 0,
            AngleAxis::V => 1,
        };
        if angle_k != k || l.arcs().is_mobius() {
            continue;
        }
        let back = l.arcs().angle(co(from, k)) - l.arcs().angle(co(start, k));
        if let Ok(line) = AngleLine2::new(
            l.arcs(),
            l.axis(),
            l.start() + back,
            l.sense(),
            l.other(),
            l.rate(),
        ) {
            *curve = Curve2::AngleLine(line);
            out.push(rim);
        }
    }
    out
}

/// `curve` with its coordinate `k` shifted by `d0` at `t0` and `d1` at `t1` and affinely
/// between: a line through its two new ends, or an angle line whose angle runs in the other
/// coordinate with its `k` coordinate (the affine one) through them. `None` for any other
/// kind.
fn affine_along(curve: &Curve2, k: usize, t0: f64, t1: f64, d0: f64, d1: f64) -> Option<Curve2> {
    let rate = (d1 - d0) / (t1 - t0);
    match curve {
        Curve2::Line(l) => {
            let origin = l.origin() + along(k) * (d0 - rate * t0);
            let direction = l.direction() + along(k) * rate;
            Line2::new(origin, direction).ok().map(Curve2::Line)
        }
        Curve2::AngleLine(l) => {
            let angle_k = match l.axis() {
                AngleAxis::U => 0,
                AngleAxis::V => 1,
            };
            if angle_k == k || l.arcs().is_mobius() {
                return None;
            }
            AngleLine2::new(
                l.arcs(),
                l.axis(),
                l.start(),
                l.sense(),
                l.other() + d0 - rate * t0,
                l.rate() + rate,
            )
            .ok()
            .map(Curve2::AngleLine)
        }
        _ => None,
    }
}

#[cfg(test)]
mod tests;
