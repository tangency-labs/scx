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

/// Read both loops independently. An edge occurring twice on a face
/// (including a seam) cannot represent one interval on each of them.
pub(super) fn span(
    w: Face<'_>,
    f: Face<'_>,
    ids: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Extent1d> {
    let count = u64::try_from(ids.len()).ok()?;
    stop.check().ok()?;
    budget.charge(count).ok()?;
    let mut pieces = std::collections::BTreeMap::new();
    for &id in ids {
        if pieces.insert(id, [None, None]).is_some() {
            return None;
        }
    }
    for (face, other, side) in [(w, f, 0), (f, w, 1)] {
        for u in face.uses() {
            stop.check().ok()?;
            budget.charge(1).ok()?;
            if let Some(pair) = pieces.get_mut(&u.edge().id()) {
                if u.edge().fins().len() != 2 || pair.get_mut(side)?.replace(u).is_some() {
                    return None;
                }
            } else if u.edge().fins().any(|fin| fin.face == other.id()) {
                return None;
            }
        }
    }
    let mut spans = Vec::with_capacity(ids.len());
    for pair in pieces.into_values() {
        let [Some(a), Some(b)] = pair else {
            return None;
        };
        if a.sense() == b.sense() {
            return None;
        }
        let (c, p, t) = shape(a)?;
        let (_, q, _) = shape(b)?;
        // Both faces' pcurves were charged when reading their trims.
        // Comparing the space curves can also visit every knot.
        let Curve::Nurbs(n) = c else { return None };
        stop.check().ok()?;
        budget.charge(n.knots().len() as u64).ok()?;
        spans.push((a, b, c, p, q, t));
    }
    spans.sort_unstable_by(|a, b| a.5.min().total_cmp(&b.5.min()));
    for pair in spans.windows(2) {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        let [(a, b, c, p, q, t), (u, v, d, h, k, r)] = pair else {
            return None;
        };
        if t.max() != r.min() || c != d || p != h || q != k || !follows(*a, *u) || !follows(*b, *v)
        {
            return None;
        }
    }
    Extent1d::new(spans.first()?.5.min(), spans.last()?.5.max())
}
