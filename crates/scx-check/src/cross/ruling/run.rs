// Written for solidcorex. Apache-2.0.
//! A contact proof may see one trim divided into several topological edges.
//! Keep the actual edges for all gap and incidence tests. Only the range in
//! the analytic witness is joined, after exact agreement of the 3D curve,
//! both pcurves, their parameter intervals and both oriented loop walks.
use scx_brep::{EdgeId, EdgeShape, Face, Use, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::{
    budget::{Budget, Stop},
    extent1d::Extent1d,
    frame::Sense,
};

pub(super) struct Run<'a> {
    ids: &'a [EdgeId],
    pub(super) range: Extent1d,
}
fn shape(u: Use<'_>) -> Option<(&Curve, &Curve2, Extent1d)> {
    let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
        return None;
    };
    let UseGeom::Pcurve {
        curve: pc,
        interval: uv,
    } = u.geom()
    else {
        return None;
    };
    (interval == uv && interval.min() < interval.max()).then_some((curve, pc, *interval))
}
fn follows(u: Use<'_>, v: Use<'_>) -> bool {
    let next = if u.sense() == Sense::Forward {
        u.next()
    } else {
        u.prev()
    };
    u.sense() == v.sense()
        && next.edge().id() == v.edge().id()
        && u.edge().end().id() == v.edge().start().id()
}
impl<'a> Run<'a> {
    // A witness that looks up the first shared edge must see exactly
    // this run, even if a caller omitted a use from its acceleration map.
    pub(super) fn common(
        a: Face<'_>,
        b: Face<'_>,
        ids: &'a [EdgeId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Self> {
        let run = Self::read(a, b, ids, budget, stop)?;
        if a.uses()
            .any(|u| !run.contains(u.edge().id()) && u.edge().fins().any(|f| f.face == b.id()))
        {
            return None;
        }
        Some(run)
    }
    fn read(
        a: Face<'_>,
        b: Face<'_>,
        ids: &'a [EdgeId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Self> {
        if ids.len() < 2 {
            return None;
        }
        let mut pieces = Vec::new();
        for u in a.uses() {
            if !ids.contains(&u.edge().id()) {
                continue;
            }
            stop.check().ok()?;
            budget.charge(1).ok()?;
            if u.edge().fins().len() != 2 {
                return None;
            }
            let v = b.uses().find(|q| q.edge().id() == u.edge().id())?;
            if u.face().id() == v.face().id() {
                return None;
            }
            let (c, p, t) = shape(u)?;
            let (_, q, _) = shape(v)?;
            pieces.push((u, v, c, p, q, t));
        }
        if pieces.len() != ids.len() {
            return None;
        }
        pieces.sort_by(|x, y| x.5.min().total_cmp(&y.5.min()));
        for pair in pieces.windows(2) {
            let [(a, b, c, p, q, t), (u, v, d, h, k, r)] = pair else {
                return None;
            };
            if t.max() != r.min()
                || c != d
                || p != h
                || q != k
                || !follows(*a, *u)
                || !follows(*b, *v)
            {
                return None;
            }
        }
        let range = Extent1d::new(pieces.first()?.5.min(), pieces.last()?.5.max())?;
        Some(Self { ids, range })
    }
    pub(super) fn contains(&self, id: EdgeId) -> bool {
        self.ids.contains(&id)
    }
}

/// Only for reading a complete UV boundary, never for inferring which
/// parts of it are shared. Walk the loop both ways to the exact ends.
pub(super) fn whole(u: Use<'_>) -> Option<bool> {
    cover(u, |_| Some(()))
}
fn cover(u: Use<'_>, mut visit: impl FnMut(EdgeId) -> Option<()>) -> Option<bool> {
    let (_, Curve2::Nurbs(p), trim) = shape(u)? else {
        return None;
    };
    let d = p.domain();
    if trim.min() < d.min() || trim.max() > d.max() {
        return None;
    }
    for forward in [true, false] {
        let mut current = u;
        let mut span = trim;
        while if forward {
            span.max() < d.max()
        } else {
            span.min() > d.min()
        } {
            let neighbor = if (current.sense() == Sense::Forward) == forward {
                current.next()
            } else {
                current.prev()
            };
            let (_, Curve2::Nurbs(q), sub) = shape(neighbor)? else {
                return None;
            };
            if p != q || sub.min() < d.min() || sub.max() > d.max() {
                return None;
            }
            if forward {
                if sub.min() != span.max() || !follows(current, neighbor) {
                    return None;
                }
            } else if sub.max() != span.min() || !follows(neighbor, current) {
                return None;
            }
            visit(neighbor.edge().id())?;
            current = neighbor;
            span = sub;
        }
    }
    Some(trim.min() == d.min())
}

/// A shared meridian can be made up of more than one independent chart.
/// Only join the exact subdivisions of this one chart. Other charts and
/// gaps between them stay separate in the meridional proof.
pub(super) fn coverage(
    u: Use<'_>,
    mate: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Vec<EdgeId>> {
    let mut ids = vec![u.edge().id()];
    cover(u, |edge| {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        ids.push(edge);
        Some(())
    })?;
    Run::read(u.face(), mate, &ids, budget, stop)?;
    Some(ids)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::{
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };
    use scx_testkit::bodies::made::block;
    #[test]
    fn exact_chain_requires_a_complete_shared_range_on_both_loops() {
        let doc = scx_brep::Document::default();
        for offset in [0., 100000.] {
            let frame = Frame::new(
                Point3::new(offset, -offset, 0.),
                Vec3::new(1., 2., 3.),
                Vec3::new(0., 1., 0.),
            )
            .unwrap();
            let b = block(&frame, [4., 5., 3.].map(Length::from_mm), &doc)
                .unwrap()
                .body;
            let edge = b.edges().next().unwrap();
            let EdgeShape::Curve { interval, .. } = edge.shape() else {
                panic!()
            };
            let faces = edge.uses().map(|u| u.face().id()).collect::<Vec<_>>();
            let mut d = b.edit();
            let t = |a: f64| interval.min() + a * (interval.max() - interval.min());
            let (_, last) = d.split_edge(edge.id(), t(0.7)).unwrap();
            let (_, middle) = d.split_edge(edge.id(), t(0.25)).unwrap();
            let (body, _) = d.finish(&doc).unwrap();
            let a = body.face(faces[0]).unwrap();
            let m = body.face(faces[1]).unwrap();
            let stop = Stop::new();
            for ids in [
                [middle, last, edge.id()],
                [edge.id(), middle, last],
                [last, middle, edge.id()],
            ] {
                for (x, y) in [(a, m), (m, a)] {
                    let mut b = Budget::new(3);
                    let run = Run::common(x, y, &ids, &mut b, &stop).unwrap();
                    assert_eq!(run.range, *interval);
                    assert_eq!(b.used(), 3);
                    assert!(Run::read(x, y, &ids, &mut Budget::new(2), &stop).is_none());
                }
            }
            assert!(Run::read(a, m, &[edge.id(), last], &mut Budget::unlimited(), &stop).is_none());
            assert!(
                Run::read(a, a, &[edge.id(), middle], &mut Budget::unlimited(), &stop).is_none()
            );
            let partial = [edge.id(), middle];
            assert!(Run::common(a, m, &partial, &mut Budget::unlimited(), &stop).is_none());
            let sub = Run::read(a, m, &partial, &mut Budget::unlimited(), &stop).unwrap();
            assert_eq!(sub.range.max(), t(0.7));
            assert_ne!(sub.range, *interval);
            // Changing one pcurve strictly inside a piece keeps its endpoints
            // and the graph of vertex incidence intact. Neither is sufficient
            // to extend a witness from the old endpoints over the new curve.
            for face in &faces {
                let mut bad = body.edit();
                bad.edit_face(*face, |record| {
                    let u = record
                        .loops
                        .iter_mut()
                        .flat_map(|lp| lp.uses.iter_mut())
                        .find(|u| u.edge == middle)
                        .unwrap();
                    let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                        panic!()
                    };
                    let (lo, hi) = (interval.min(), interval.max());
                    let x = curve.point(lo).to_array();
                    let z = curve.point(hi).to_array();
                    let y = curve.point(lo.midpoint(hi)).to_array();
                    let knots =
                        scx_nurbs::KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap();
                    let bent = scx_nurbs::NurbsCurve::new(
                        knots,
                        vec![x, [y[0] + 1e-8, y[1] - 2e-8], z],
                        None,
                    )
                    .unwrap();
                    *curve = Curve2::Nurbs(bent.into());
                })
                .unwrap();
                let (bad, _) = bad.finish(&doc).unwrap();
                let x = bad.face(faces[0]).unwrap();
                let y = bad.face(faces[1]).unwrap();
                assert!(
                    Run::read(
                        x,
                        y,
                        &[edge.id(), middle, last],
                        &mut Budget::unlimited(),
                        &stop
                    )
                    .is_none()
                );
            }
            stop.set();
            assert!(Run::read(a, m, &partial, &mut Budget::unlimited(), &stop).is_none());
        }
    }
}
