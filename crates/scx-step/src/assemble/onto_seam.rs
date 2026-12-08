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

use scx_brep::{Draft, EdgeId, EdgeShape, LoopRecord, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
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

/// Moves onto the seam, in each closed direction of `surface`, the uses of `records` whose
/// pcurves run past it by more than [`SEAM_ROUND`] of the period but by no more than they miss
/// the uses beside them that end on the seam ([`seated`]), and records each moved use's
/// certified gap from its edge's curve as its bound. `entities` names each edge's source
/// entity for a refusal.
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
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<OntoSeam>> {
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
        return Ok(out);
    }
    for record in records.iter_mut() {
        let mut geoms: Vec<(Sense, UseGeom)> = record
            .uses
            .iter()
            .map(|u| (u.sense, u.geom.clone()))
            .collect();
        for i in seated(&mut geoms, &closed) {
            let (Some(u), Some((_, geom))) = (record.uses.get_mut(i), geoms.get(i)) else {
                continue;
            };
            let UseGeom::Pcurve {
                curve: moved,
                interval,
            } = geom
            else {
                continue;
            };
            let Some(view) = draft.edge(u.edge) else {
                continue;
            };
            let Some(EdgeShape::Curve { curve, .. }) = view.shape() else {
                continue;
            };
            let entity = entities.get(&u.edge).copied().unwrap_or(0);
            let bound = Assembler::gap(
                Reach::document(zone),
                entity,
                GapKind::PcurveToEdge,
                |(aim, then, carry_on)| {
                    let a = pcurve_edge_gap(surface, moved, curve, interval, aim, budget, stop)?;
                    let b = carry_on(a)
                        .then(|| {
                            pcurve_edge_gap(surface, moved, curve, interval, then, budget, stop)
                        })
                        .transpose()?;
                    Ok((a, b))
                },
            )?;
            u.bound = match bound {
                Some(b) => {
                    let acc = Accuracy::new(Length::from_mm(b)).ok_or(BuildError::Gap {
                        entity,
                        cause: GapError::NotFinite,
                    })?;
                    let cert = Cert {
                        claim: Claim::PcurveOnSurface,
                        bound: Length::from_mm(b),
                        method: Method::Interval,
                        reads: Reads::NONE,
                    };
                    Some(Arc::new(Recorded {
                        acc,
                        basis: Basis::Certified(cert),
                    }))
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
    Ok(out)
}

/// The pin's `onto_seam` over one loop's uses (each its sense and its geometry, in the loop's
/// order): in each `closed` direction, a use's NURBS pcurve whose control points run past the
/// period `[lo, lo + period]` by more than [`SEAM_ROUND`] of it, but by no more than the use
/// misses the uses beside it that end on the seam at its own two vertices, has those points
/// put on the period's ends. The miss is taken round the period (the seam's two sides are one
/// place), and counts only neighbours ending on the seam: with none, the use stays (a loop
/// lifted past the seam, whose next use starts a turn back, is no rounding). A loop of one use
/// has no neighbour. Only a NURBS pcurve is moved (the pin's pcurves are all splines; a closed
/// form past the seam stays as written). Returns the indices of the uses moved, in order, once
/// each.
fn seated(uses: &mut [(Sense, UseGeom)], closed: &[Closed]) -> Vec<usize> {
    let n = uses.len();
    let mut moved: Vec<usize> = Vec::new();
    if n < 2 {
        return moved;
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
    for &Closed { k, lo, period } in closed {
        let hi = lo + period;
        let round = SEAM_ROUND * period;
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
            if !moved.contains(&i) {
                moved.push(i);
            }
        }
    }
    moved
}

#[cfg(test)]
mod tests;
