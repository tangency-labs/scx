// Written for solidcorex. Apache-2.0.
//! The record of a corner made on a loose edge (row `PF12829`).
//!
//! An edge of the body may be recorded off its faces past the zone, as an import's may be. A corner the
//! blend makes there stands on the faces and the edge's curve does not, so without a record of its own only
//! the edge's would reach across, which the step's check takes for a raise (09 §6). The corner records how
//! far the curve ends from it, as built: never the edge's figure.
//!
//! **Which gap is the old one.** The rule of 09 §6 for a trimmed edge's end: the edge still runs on the curve
//! it had, over its stretch or a part of it, and the curve ends beside the corner, square to itself, by no
//! more than the edge recorded. A gap along the curve past the zone is a cut in the wrong place, and the
//! step's. One record at the corner is an allowance for every edge there, so where any of them ends off it
//! in another way nothing is written, and the check finds what is there.
//!
//! perf: PF12829: a blend pays a unit for each edge slot, once. Only where an edge that was loose ends at a
//! new corner are the uses of the made faces read, a unit each, and then the curves that end there.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::{Brep, Draft, Drafting, Edge, EdgeId, EdgeShape, FaceId, Vertex, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_nurbs::Approach;

use super::InsertError;
use crate::foot::off_faces;
use crate::past_wall::pay_edge;

/// The edge slots read from one payment, and poll of the stop, to the next.
const BLOCK: u32 = 256;

/// How an edge ends at a corner.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Ends {
    /// On it, within the zone.
    On,
    /// Beside it by this much, square to the curve the body had there: the old gap.
    Beside(f64),
    /// Off it in another way.
    Off,
}

/// Gives each corner of the faces `made` that `body` has not, and that has no record, the greatest distance
/// at which an old loose edge ends beside it (module docs).
///
/// # Errors
///
/// A spent budget and a stop.
pub(super) fn corners_on_loose(
    draft: &mut Draft,
    body: &Brep,
    made: impl IntoIterator<Item = FaceId>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let mut pay = |n: u64| {
        stop.check()?;
        budget.charge(n).map_err(InsertError::Exhausted)
    };
    // the draft keeps no edges by vertex: one walk of its slots, those left empty too
    let new =
        |v: &Vertex<'_, Drafting<'_>>| body.vertex(v.id()).is_none() && v.accuracy().is_none();
    let slots = u32::try_from(draft.edge_slots()).unwrap_or(u32::MAX);
    let mut at: Vec<(VertexId, EdgeId, bool)> = Vec::new();
    let mut loose = false;
    for from in (0..slots).step_by(BLOCK as usize) {
        let block = from..slots.min(from.saturating_add(BLOCK));
        pay(u64::from(block.end - block.start))?;
        for e in block.filter_map(|i| draft.edge(EdgeId::from_raw(i))) {
            for (v, last) in [(e.start(), false), (e.end(), true)] {
                let Some(v) = v.filter(new) else {
                    continue;
                };
                loose |= body.edge(e.id()).is_some_and(|e| off_faces(&e) > zone);
                at.push((v.id(), e.id(), last));
            }
        }
    }
    if !loose {
        return Ok(());
    }
    let mut corners: BTreeSet<VertexId> = BTreeSet::new();
    for f in made {
        for u in (draft.face(f).into_iter()).flat_map(|f| f.loops().flat_map(scx_brep::Loop::uses))
        {
            pay(1)?;
            let ends = draft.edge(u.record().edge).map(|e| [e.start(), e.end()]);
            corners.extend(ends.into_iter().flatten().flatten().map(Vertex::id));
        }
    }
    at.retain(|(v, ..)| corners.contains(v));
    at.sort_unstable();
    for ends in at.chunk_by(|a, b| a.0 == b.0) {
        let mut most: Option<f64> = Some(0.0);
        for &(v, e, last) in ends {
            stop.check()?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let (Some(now), Some(p)) = (draft.edge(e), draft.vertex(v).map(Vertex::point)) else {
                continue;
            };
            most = match (ended(now, last, p, body, zone, budget, stop)?, most) {
                (Ends::On, m) => m,
                (Ends::Beside(gap), Some(m)) => Some(m.max(gap)),
                (Ends::Off, _) | (_, None) => None,
            };
        }
        if let (Some(gap), Some(&(v, ..))) = (most.filter(|&m| m > 0.0), ends.first())
            && let Some(rec) = Recorded::measured(Length::from_mm(gap))
            && let Some(v) = draft.vertex_mut(v)
        {
            v.accuracy = Some(Arc::new(rec));
        }
    }
    Ok(())
}

/// How `now` ends, at its `last` end or its first, at the corner `p`.
fn ended(
    now: Edge<'_, Drafting<'_>>,
    last: bool,
    p: Point3,
    body: &Brep,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Ends, InsertError> {
    let Some(EdgeShape::Curve { curve, interval }) = now.shape() else {
        return Ok(Ends::On);
    };
    let (t, side) = if last {
        (interval.max(), Approach::Below)
    } else {
        (interval.min(), Approach::Above)
    };
    let jet = curve.jet::<1>(t, side);
    let ([along], gap) = (jet.d, p - jet.point);
    let off = gap.length();
    let near = zone + gamma(64) * p.x.abs().max(p.y.abs()).max(p.z.abs());
    if off <= near {
        return Ok(Ends::On);
    }
    let Some(was) = body.edge(now.id()).filter(|was| off <= off_faces(was)) else {
        return Ok(Ends::Off);
    };
    // The derivative has any length, as the parameter has any scale: its square may leave the numbers.
    let square = |(_, way): (f64, UnitVec3)| gap.dot(way.as_vec()).abs() <= near;
    if !along.length_and_unit().is_some_and(square) {
        return Ok(Ends::Off);
    }
    pay_edge(was, budget, stop)?;
    let part = |of: Extent1d| of.min() <= interval.min() && interval.max() <= of.max();
    Ok(match was.shape() {
        EdgeShape::Curve {
            curve: old,
            interval: whole,
        } if part(*whole) && old == curve => Ends::Beside(off),
        _ => Ends::Off,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EntityKind, Face, UseGeom, VertexRecord};
    use scx_check::{Finding, Findings, Scope, check_edit};
    use scx_curve::{Curve, Line};
    use scx_num::cert::Basis;
    use scx_num::frame::Frame;
    use scx_num::units::Accuracy;
    use scx_num::vector3d::Vec3;
    use scx_testkit::bodies::made::{block, edge_over};

    use super::*;

    const ZONE: f64 = 1e-5;

    fn stated(off: f64, basis: Basis) -> Arc<Recorded> {
        let acc = Accuracy::new(Length::from_mm(off)).unwrap();
        Arc::new(Recorded { acc, basis })
    }

    /// A block whose edges at the end of its first are recorded, in id order, `off` their faces, and that
    /// corner's edges.
    fn part(off: &[f64]) -> (Brep, Vec<EdgeId>) {
        let size = [40.0, 30.0, 20.0].map(Length::from_mm);
        let body = block(&Frame::WORLD, size, &Document::default());
        let body = body.unwrap().body;
        let corner = body.edges().next().unwrap().end().id();
        let there = |e: &Edge<'_>| [e.start().id(), e.end().id()].contains(&corner);
        let edges: Vec<EdgeId> = body.edges().filter(there).map(Edge::id).collect();
        let mut draft = body.edit();
        for (&e, &off) in edges.iter().zip(off) {
            bound(&mut draft, e, &stated(off, Basis::Stated));
        }
        let body = draft.finish(&Document::default()).unwrap().0;
        (body, edges)
    }

    /// Records `edge` and its uses `rec`.
    fn bound(draft: &mut Draft, edge: EdgeId, rec: &Arc<Recorded>) {
        draft.edge_mut(edge).unwrap().accuracy = Some(rec.clone());
        let faces: Vec<FaceId> = draft.faces().map(Face::id).collect();
        for f in faces {
            for l in &mut draft.face_mut(f).unwrap().loops {
                for u in l.uses.iter_mut().filter(|u| u.edge == edge) {
                    u.bound = Some(rec.clone());
                }
            }
        }
    }

    /// `body` in a draft with its first edge's last corner given a new id, moved by `by`; the first edge
    /// ends `short` mm of where it did.
    fn rekeyed(body: &Brep, by: Vec3, short: f64) -> (Draft, VertexId) {
        let first = body.edges().next().unwrap();
        let (id, old) = (first.id(), first.end());
        let mut draft = body.edit();
        let new = draft
            .add_vertex(VertexRecord::new(old.point() + by))
            .unwrap();
        for e in body.edges() {
            for end in &mut draft.edge_mut(e.id()).unwrap().ends {
                if *end == old.id() {
                    *end = new;
                }
            }
        }
        draft.remove_vertex(old.id()).unwrap();
        if short > 0.0 {
            let long = first.start().point().distance(old.point());
            let cut = |x: &mut Extent1d| {
                let end = x.max() - (x.max() - x.min()) * short / long;
                *x = Extent1d::new(x.min(), end).unwrap();
            };
            if let EdgeShape::Curve { interval, .. } = &mut draft.edge_mut(id).unwrap().shape {
                cut(interval);
            }
            for f in body.faces() {
                for l in &mut draft.face_mut(f.id()).unwrap().loops {
                    for u in l.uses.iter_mut().filter(|u| u.edge == id) {
                        if let UseGeom::Pcurve { interval, .. } = &mut u.geom {
                            cut(interval);
                        }
                    }
                }
            }
        }
        (draft, new)
    }

    fn told(draft: &mut Draft, body: &Brep) -> Result<(), InsertError> {
        let made: Vec<FaceId> = body.faces().map(Face::id).collect();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        corners_on_loose(draft, body, made, ZONE, &mut budget, &stop)
    }

    fn record(draft: &Draft, v: VertexId) -> Option<f64> {
        let rec = draft.vertex(v).unwrap().accuracy();
        rec.map(|r| r.acc.length().mm())
    }

    fn edited(draft: Draft, base: &Brep) -> Findings {
        let doc = Document::default();
        let now = draft.finish(&doc).unwrap().0;
        check_edit(&now, base, None, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap()
    }

    /// The step's own cut, 0.0004 short of the corner along the edge, is no gap of the import's: it is not
    /// recorded, and the check names it.
    #[test]
    fn a_gap_along_the_old_curve_stays_a_finding() {
        for off in [0.003, 0.015] {
            let (body, edges) = part(&[off]);
            let (mut draft, v) = rekeyed(&body, Vec3::ZERO, 4e-4);
            bound(&mut draft, edges[0], &stated(off, Basis::Measured));
            told(&mut draft, &body).unwrap();
            assert_eq!(record(&draft, v), None, "{off}");
            let found = edited(draft, &body);
            let named = |f: &Finding| match f {
                Finding::LooseEdge { edge, .. } | Finding::WideEdge { edge, .. } => {
                    *edge == edges[0]
                }
                _ => false,
            };
            assert!(found.list.iter().any(named), "{off}: {found:?}");
        }
    }

    /// Beside the curve, square to it, the corner records the gap; past what the edge recorded, on another
    /// curve, or beyond the old stretch, it does not.
    #[test]
    fn only_the_old_gap_beside_the_old_curve_is_recorded() {
        let (body, edges) = part(&[0.003]);
        let first = body.edge(edges[0]).unwrap();
        let way = first.end().point() - first.start().point();
        let way = way * (1.0 / way.length());
        // square to the first edge, and along another at that corner, which ends on it still
        let other = body.edge(edges[1]).unwrap();
        let far = [other.start(), other.end()].map(Vertex::point);
        let aside = (far[1] - far[0]) * (1.0 / far[1].distance(far[0]));
        assert!(aside.dot(way).abs() < 1e-12);
        let gap = |by: Vec3, short: f64, change: &dyn Fn(&mut Draft)| {
            let (mut draft, v) = rekeyed(&body, by, short);
            change(&mut draft);
            told(&mut draft, &body).unwrap();
            record(&draft, v)
        };
        let still = |_: &mut Draft| {};
        // the corner's other two edges are moved with it: only the first stays where it was
        let follow = |d: &mut Draft| {
            for &e in &edges[1..] {
                if let EdgeShape::Curve {
                    curve: Curve::Line(l),
                    ..
                } = &mut d.edge_mut(e).unwrap().shape
                {
                    *l = Line::new(l.origin() + aside * 0.001, l.direction()).unwrap();
                }
            }
        };
        let got = gap(aside * 0.001, 0.0, &follow).unwrap();
        assert!((got - 0.001).abs() < 1e-12, "{got}");
        // an edge there that ends off the corner and is not loose bars it
        assert_eq!(gap(aside * 0.001, 0.0, &still), None);
        assert_eq!(gap(aside * 0.001, 4e-4, &follow), None);
        assert_eq!(gap(aside * 5e-6, 0.0, &still), None);
        let moved = |d: &mut Draft| {
            follow(d);
            if let EdgeShape::Curve {
                curve: Curve::Line(l),
                ..
            } = &mut d.edge_mut(edges[0]).unwrap().shape
            {
                *l = Line::new(l.origin() - aside * 0.001, l.direction()).unwrap();
            }
        };
        assert_eq!(gap(aside * 0.001, 0.0, &moved), None);
        let narrow = part(&[0.0005]).0;
        let (mut draft, v) = rekeyed(&narrow, aside * 0.001, 0.0);
        follow(&mut draft);
        told(&mut draft, &narrow).unwrap();
        assert_eq!(record(&draft, v), None);
    }

    /// The scale of the edge's parameter decides nothing, though the square of the derivative overflows below 1e-153
    /// and underflows above 1e162: a gap along the curve is not recorded, one square to it is.
    #[test]
    fn the_scale_of_the_parameter_decides_nothing() {
        let (body, edges) = part(&[0.003]);
        let other = body.edge(edges[1]).unwrap();
        let far = [other.start(), other.end()].map(Vertex::point);
        let aside = (far[1] - far[0]) * (0.001 / far[1].distance(far[0]));
        let gap = |body: &Brep, by: Vec3, short: f64| {
            let (mut draft, v) = rekeyed(body, by, short);
            // the corner's other two edges go with it
            for &e in &edges[1..] {
                if let EdgeShape::Curve {
                    curve: Curve::Line(l),
                    ..
                } = &mut draft.edge_mut(e).unwrap().shape
                {
                    *l = Line::new(l.origin() + by, l.direction()).unwrap();
                }
            }
            told(&mut draft, body).unwrap();
            record(&draft, v)
        };
        for s in [1.0, 1e-300, 1e-150, 1e-156, 1e-160, 1e150, 1e165, 1e300] {
            let body = edge_over(&body, edges[0], s, false).unwrap();
            assert_eq!(gap(&body, Vec3::ZERO, 4e-4), None, "{s:e}");
            let got = gap(&body, aside, 0.0);
            assert!(
                got.is_some_and(|g| (g - 0.001).abs() < 1e-12),
                "{s:e}: {got:?}"
            );
        }
        // a derivative of 0 at the end has no direction, and one past the numbers is in no body
        let first = body.edge(edges[0]).unwrap();
        let along = first.end().point() - first.start().point();
        let along = along * (4e-4 / along.length());
        let rests = edge_over(&body, edges[0], 1.0, true).unwrap();
        assert_eq!(gap(&rests, along, 0.0), None);
        assert_eq!(gap(&rests, aside, 0.0), None);
        assert!(edge_over(&body, edges[0], 1e-307, false).is_none());
    }

    /// The edges are walked once, their empty slots paid for and the stop heard before each block; a budget
    /// one short is spent.
    #[test]
    fn the_walk_is_paid_for_and_stops() {
        for off in [0.0, 0.003] {
            let (body, _) = part(&[off]);
            let run = |holes: u32, limit: u64, stop: &Stop| {
                let (mut draft, _) = rekeyed(&body, Vec3::ZERO, 0.0);
                draft.skip(EntityKind::Edge, holes).unwrap();
                let made: Vec<FaceId> = body.faces().map(Face::id).collect();
                let mut budget = Budget::new(limit);
                let got = corners_on_loose(&mut draft, &body, made, ZONE, &mut budget, stop);
                (got, budget.used())
            };
            let (got, dense) = run(0, u64::MAX, &Stop::new());
            got.unwrap();
            let (got, all) = run(32_768, u64::MAX, &Stop::new());
            got.unwrap();
            assert_eq!(all, dense + 32_768);
            // 12 slots, and where one is loose the 24 uses and the three ends at the corner
            assert_eq!(dense, if off > 0.0 { 39 } else { 12 });
            for limit in [0, 11, 12, dense, all - 1] {
                let got = run(32_768, limit, &Stop::new()).0;
                assert!(matches!(got, Err(InsertError::Exhausted(_))), "{limit}");
            }
            let stop = Stop::new();
            stop.set();
            let (got, used) = run(32_768, u64::MAX, &stop);
            assert!(matches!(got, Err(InsertError::Stopped)));
            assert_eq!(used, 0);
        }
    }
}
