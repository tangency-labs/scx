// Written for solidcorex. Apache-2.0.
//! A rail handed from one support face to the next at a plain join (row `BL9o`).
//!
//! Where a chain runs on smoothly through a vertex ([`JoinKind::Plain`]) and the vertex's
//! other edge `x` parts two faces of one surface (a cylinder split along a line), the rail
//! on the face the edge `x` bounds may cross `x` before the join: the trace stops at the
//! face's boundary while the other rail runs to the join. The rail is the same curve on
//! the same surface past `x`, so it runs on to the join on the face across `x`; the join
//! section then closes the round as it does where both rails reach it.
//!
//! The pin continues the side-edge search across the vertex from face to face; here the
//! rail's run is extended only where its certified cells prove the stretch past the trace's
//! bracket lies in the face across, or straddles `x` itself away from `x`'s ends
//! ([`extend`]). The insertion then puts the rail's piece past `x`'s crossing in that face
//! ([`split_off`]).

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_brep::{Brep, Draft, EdgeId, EdgeShape, EdgeUse, FaceId, UvSide, VertexId};
use scx_curve::{Curve, Curve2, Inversion};
use scx_num::budget::Budget;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::RailKnot;

use crate::{CornerKind, FaceRail, GeomError, JoinKind, Plan, Run, TraceEnd};

/// The halvings of a span whose cell the faces cannot place.
const DEPTH: u32 = 10;

/// The edge at plain join `v` that parts `face` from another face of the same surface, and
/// that other face.
fn across_edge<'b>(
    plan: &Plan,
    v: VertexId,
    face: FaceId,
    edge: impl Fn(EdgeId) -> Option<([VertexId; 2], [FaceId; 2])>,
    surface: impl Fn(FaceId) -> Option<&'b Surface>,
) -> Option<(EdgeId, FaceId)> {
    let corner = plan.corner(v)?;
    if corner.kind() != CornerKind::Join(JoinKind::Plain) {
        return None;
    }
    let own = surface(face)?;
    corner.others().iter().find_map(|&x| {
        let (ends, fins) = edge(x)?;
        let g = match fins {
            [a, b] if a == face && b != face => b,
            [a, b] if b == face && a != face => a,
            _ => return None,
        };
        (ends.contains(&v) && surface(g)? == own).then_some((x, g))
    })
}

/// Runs rail `j` of `run` on to the join at each end where it left its face across a
/// same-surface edge at a plain join, once its cells prove the stretch past the trace's
/// bracket lies in the face across (or on the edge, away from its ends). An end the plan rolls
/// on over a seam (`rolled_on`) is left as it is: its rails stop at the crossing, and the piece
/// past it is traced on the face across in that face's own parameters. A net without a period
/// has no others there: past its start its first span runs on, not its last (row `PF8771`).
///
/// # Errors
///
/// [`GeomError::HandOff`] where such an edge is found but the proof fails;
/// [`GeomError::Exhausted`] when the budget runs out.
pub(crate) fn extend(
    body: &Brep,
    plan: &Plan,
    run: &Run,
    verts: [VertexId; 2],
    runs: &mut [[f64; 2]; 2],
    rolled_on: [bool; 2],
    reach: f64,
    budget: &mut Budget,
) -> Result<(), GeomError> {
    let faces = run.faces();
    let ends = run.ends();
    for (end, (&v, seamed)) in verts.iter().zip(rolled_on).enumerate() {
        if seamed {
            continue;
        }
        for j in 0..2 {
            let (Some(TraceEnd::Boundary { bracket }), Some(TraceEnd::Join { .. })) = (
                ends.get(j).and_then(|e| e.get(end)),
                ends.get(1 - j).and_then(|e| e.get(end)),
            ) else {
                continue;
            };
            let (Some(&face), Some(&t_join), Some(&t_own)) = (
                faces.get(j),
                runs.get(1 - j).and_then(|r| r.get(end)),
                runs.get(j).and_then(|r| r.get(end)),
            ) else {
                continue;
            };
            let edge = |x: EdgeId| {
                let e = body.edge(x)?;
                let mut fins = e.fins().map(|f| f.face);
                Some((e.ends(), [fins.next()?, fins.next()?]))
            };
            let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
            let Some((x, g)) = across_edge(plan, v, face, edge, surface) else {
                continue;
            };
            let out = if end == 0 { -1.0 } else { 1.0 };
            if !(out * (t_join - t_own) > 0.0) {
                continue;
            }
            let [a, b] = *bracket;
            let region = if end == 0 { [t_join, b] } else { [a, t_join] };
            let shown = Proof {
                body,
                run,
                j,
                own: face,
                across: g,
                x,
                bracket: [a, b],
                reach,
            }
            .holds(region, budget)?;
            if !shown {
                return Err(GeomError::HandOff {
                    edge: run.lead(),
                    face: g,
                });
            }
            if let Some(slot) = runs.get_mut(j).and_then(|r| r.get_mut(end)) {
                *slot = t_join;
            }
        }
    }
    Ok(())
}

/// The proof that rail `j` over a stretch lies in face `across`, or in face `own` within
/// the trace's bracket, or on edge `x` away from its ends.
struct Proof<'a> {
    body: &'a Brep,
    run: &'a Run,
    j: usize,
    own: FaceId,
    across: FaceId,
    x: EdgeId,
    bracket: [f64; 2],
    reach: f64,
}

impl Proof<'_> {
    fn holds(&self, region: [f64; 2], budget: &mut Budget) -> Result<bool, GeomError> {
        let [lo, hi] = region;
        let mut covered = lo;
        let mut spans: Vec<_> = self
            .run
            .spans()
            .iter()
            .filter(|s| s.t()[0] < hi && lo < s.t()[1])
            .collect();
        spans.sort_by(|p, q| p.t()[0].total_cmp(&q.t()[0]));
        for s in spans {
            let [a, b] = s.t();
            if a > covered {
                return Ok(false);
            }
            covered = covered.max(b);
            let Some(&cell) = s.cells().get(self.j) else {
                return Ok(false);
            };
            let sub = [a.max(lo), b.min(hi)];
            budget.charge(1).map_err(GeomError::Exhausted)?;
            match self.place(cell, sub) {
                Some(true) => continue,
                Some(false) => return Ok(false),
                None => {}
            }
            // the faces cannot place the span's cell: halve it on the exact rail
            let blend = self.run.blend();
            let [c0, c1] = s.controls();
            let knot = |t: f64, k: usize, side: Approach| -> Option<RailKnot> {
                let seed = [*c0.get(k)?, *c1.get(k)?];
                let st = blend.station_from(t, seed).ok()?;
                blend.rail_knot_at_end(&st, side).ok()
            };
            let (Some(ka), Some(kb)) = (knot(a, 0, Approach::Above), knot(b, 3, Approach::Below))
            else {
                return Ok(false);
            };
            if !self.halve(&ka, &kb, sub, DEPTH, budget)? {
                return Ok(false);
            }
        }
        Ok(covered >= hi)
    }

    fn halve(
        &self,
        ka: &RailKnot,
        kb: &RailKnot,
        sub: [f64; 2],
        depth: u32,
        budget: &mut Budget,
    ) -> Result<bool, GeomError> {
        budget.charge(1).map_err(GeomError::Exhausted)?;
        let blend = self.run.blend();
        // row PF6732: a held chamfer's cells are sampled, as its spans are (the run owes it)
        let cells = if blend.held_along() {
            blend.rail_cells_sampled(ka, kb, sub)
        } else {
            blend.rail_cells(ka, kb, sub)
        };
        let Some(cell) = cells.and_then(|c| c.get(self.j).copied()) else {
            return Ok(false);
        };
        match self.place(cell, sub) {
            Some(shown) => Ok(shown),
            None if depth == 0 => Ok(false),
            None => {
                let [lo, hi] = sub;
                let mid = 0.5 * (lo + hi);
                if !(lo < mid && mid < hi) {
                    return Ok(false);
                }
                Ok(self.halve(ka, kb, [lo, mid], depth - 1, budget)?
                    && self.halve(ka, kb, [mid, hi], depth - 1, budget)?)
            }
        }
    }

    /// Whether `cell` (rail `j` over `sub`) is shown placed: `Some(true)` placed, `Some(false)`
    /// refuted (outside both faces), `None` not yet told.
    fn place(&self, cell: Extent2d, sub: [f64; 2]) -> Option<bool> {
        let side = |f: FaceId| {
            let face = self.body.face(f)?;
            face.side_of_cell(wrap(face.uv_box(), face.surface(), cell))
        };
        let [a, b] = self.bracket;
        let in_bracket = sub[0] < b && a < sub[1];
        let across = side(self.across);
        let own = if in_bracket { side(self.own) } else { None };
        match (across, own) {
            (Some(UvSide::Inside), _) | (_, Some(UvSide::Inside)) => return Some(true),
            (Some(UvSide::Outside), None | Some(UvSide::Outside)) => return Some(false),
            _ => {}
        }
        self.on_edge(cell).then_some(true)
    }

    /// Whether the surface over `cell` lies within the reach of edge `x`'s box and clear
    /// of `x`'s ends.
    fn on_edge(&self, cell: Extent2d) -> bool {
        let (Some(face), Some(e)) = (self.body.face(self.across), self.body.edge(self.x)) else {
            return false;
        };
        let cell = wrap(face.uv_box(), face.surface(), cell);
        let (Some(over), Some(eb)) = (face.surface().box_over(cell), e.bounding_box()) else {
            return false;
        };
        let clear = |p: Point3| !over.contains_point(p, self.reach);
        let ends = [e.start().point(), e.end().point()];
        over.min_distance(&eb) <= self.reach && ends.into_iter().all(clear)
    }
}

/// `cell` moved by whole periods of `surface` towards `window`.
fn wrap(window: Option<Extent2d>, surface: &Surface, cell: Extent2d) -> Extent2d {
    let Some(window) = window else {
        return cell;
    };
    let domain = surface.domain();
    let shift = |d: ParamDomain, mid: f64, lo: f64| -> f64 {
        d.period().map_or(0.0, |p| -((mid - lo) / p).floor() * p)
    };
    let m = cell.mid();
    let du = shift(domain.u, m.x, window.x_min());
    let dv = shift(domain.v, m.y, window.y_min());
    Extent2d::from_bounds(
        cell.x_min() + du,
        cell.y_min() + dv,
        cell.x_max() + du,
        cell.y_max() + dv,
    )
    .unwrap_or(cell)
}

/// The pieces of rail `r` (its uses `news`, its pieces `slot`) that lie past a
/// same-surface edge at a plain join at either end `ends`: taken out of `news`, each with
/// the face across it, which takes them in its loop.
pub(crate) fn split_off(
    draft: &Draft,
    plan: &Plan,
    ends: [VertexId; 2],
    r: &FaceRail,
    news: &mut Vec<EdgeUse>,
    slot: &[(EdgeId, [VertexId; 2], Extent1d)],
    reach: f64,
) -> Vec<(FaceId, (EdgeId, Curve2, Extent1d))> {
    let mut out = Vec::new();
    if slot.len() < 2 || news.len() != slot.len() {
        return out;
    }
    let edge = |x: EdgeId| {
        let e = draft.edge(x)?;
        let mut fins = e.fins().map(|f| f.face);
        Some((e.ends(), [fins.next()?, fins.next()?]))
    };
    let surface = |f: FaceId| draft.face(f).map(scx_brep::Face::surface);
    let on = |x: EdgeId, t: f64| {
        let Some(e) = draft.edge(x) else { return false };
        let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
            return false;
        };
        on_curve(curve, interval, r.curve().point(t), reach)
    };
    // the first piece ends at the cut by the edge at ends[0]; the last starts at ends[1]'s
    let picks = [
        (ends[0], 0, slot.first().map(|p| p.2.max())),
        (ends[1], slot.len() - 1, slot.last().map(|p| p.2.min())),
    ];
    let mut taken = Vec::new();
    for (v, k, cut) in picks {
        let Some(cut) = cut else { continue };
        let Some((x, g)) = across_edge(plan, v, r.face(), edge, surface) else {
            continue;
        };
        if !on(x, cut) || taken.contains(&k) {
            continue;
        }
        if let Some(&(id, _, over)) = slot.get(k) {
            taken.push(k);
            out.push((g, (id, r.on_support().clone(), over)));
        }
    }
    taken.sort_unstable();
    for k in taken.into_iter().rev() {
        news.remove(k);
    }
    out
}

fn on_curve(curve: &Curve, interval: &Extent1d, p: Point3, reach: f64) -> bool {
    match curve.invert(p, Some(interval)) {
        Ok(Inversion::Inside(foot)) => foot.distance <= reach,
        _ => false,
    }
}
