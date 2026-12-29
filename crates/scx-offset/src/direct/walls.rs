// Written for solidcorex. Apache-2.0.
//! A cap may have been cut by a cylinder represented as a finite
//! rational strip. Read a circular wall from its own edges and net
//! before retrimming it, not by extrapolating the last spline span.
use super::{BTreeMap, BTreeSet, Brep, Cx, Done, FaceId, OffsetError, Surface};
use scx_brep::{Dissolve, DissolveScope, EdgeShape, op::Report};
use scx_curve::Curve;
use scx_num::budget::Budget;

// Continue a wall only across a circular end. A straight shared
// edge is a ruling, possibly the rail of a round or a returning lip.
// Its neighbour must retain its own support and continuation rules.
fn across_rims(body: &Brep, id: FaceId) -> impl Iterator<Item = FaceId> + '_ {
    body.face(id)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .filter_map(move |u| {
            if !matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) {
                return None;
            }
            let [a, b] = body.edge_face_pair(u.edge().id())?;
            (a != b).then_some(if a == id { b } else { a })
        })
}

// Only the unpicked wall touching the moved cap (possibly through its
// rolling-ball corner) may change chart. No global repair or cleanup.
pub(super) fn prepare<C>(
    body: &Brep,
    picked: &[FaceId],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Done<C>>, OffsetError> {
    if !cx.promotes() {
        return Ok(None);
    }
    let mut walls = BTreeMap::<FaceId, BTreeSet<FaceId>>::new();
    let mut note = |id, via| {
        if body
            .face(id)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
            && !picked.contains(&id)
        {
            walls.entry(id).or_default().extend(via);
        }
    };
    for &pick in picked {
        for near in across_rims(body, pick) {
            note(near, None::<FaceId>);
            if body
                .face(near)
                .is_some_and(|f| matches!(f.surface(), Surface::Torus(_)))
            {
                for under in across_rims(body, near) {
                    note(under, Some(near));
                }
            }
        }
    }
    if walls.is_empty() {
        return Ok(None);
    }
    let before = budget.used();
    let mut proved = BTreeMap::new();
    for &id in walls.keys() {
        if let Some(c) = body.circular_wall(id, budget, cx.stop) {
            proved.insert(id, c);
        }
    }
    cx.scratch.note_charged(budget.used() - before);
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    budget.charge(0).map_err(|_| OffsetError::Exhausted)?;
    if proved.is_empty() {
        return Ok(None);
    }
    let mut draft = body.edit();
    for (&id, &c) in &proved {
        super::tick(cx, budget)?;
        draft.edit_face(id, |f| {
            f.surface = Surface::Cylinder(c);
            f.made_over = None;
        });
        if draft.write_pcurves(id, cx.doc).is_err() {
            return Ok(None);
        }
        let (Some(a), Some(b)) = (body.face(id), draft.face(id)) else {
            return Ok(None);
        };
        if a.record()
            .loops
            .iter()
            .zip(&b.record().loops)
            .any(|(x, y)| {
                let Some(old) = x.is_outer(a.surface()) else {
                    return true;
                };
                y.is_outer(b.surface()) != Some(old)
            })
        {
            return Ok(None);
        }
    }
    let Ok((stock, history)) = draft.finish(cx.doc) else {
        return Ok(None);
    };
    let mut done = Done::new(stock, history, Report::empty(0));

    // A single toroidal round can straddle the cut of its supporting
    // net. Its circular rail then lands on two apparent supports. Join
    // only the cut under that very round, never another intentional
    // division of the wall, and keep both origins in the edit history.
    let mut cuts = BTreeSet::new();
    for &a in proved.keys() {
        let Some(via) = walls.get(&a).filter(|s| !s.is_empty()) else {
            continue;
        };
        let Some(f) = body.face(a) else { continue };
        for u in f.uses() {
            let edge = u.edge().id();
            let Some([x, y]) = body.edge_face_pair(edge) else {
                continue;
            };
            let b = if x == a { y } else { x };
            if a < b
                && proved.contains_key(&b)
                && walls.get(&b).is_some_and(|s| !via.is_disjoint(s))
                && body.is_nurbs_cut(edge)
            {
                cuts.insert(edge);
            }
        }
    }
    if !cuts.is_empty() {
        let ask = Dissolve {
            scope: DissolveScope::Edges(&cuts),
            ..Dissolve::default()
        };
        if let Ok(result) = done.body.dissolve(&ask, cx.doc)
            && let Some((next, changes)) = result.result
        {
            done = done.then(Done::new(next, changes, Report::empty(0)));
        }
    }
    Ok(Some(done))
}
