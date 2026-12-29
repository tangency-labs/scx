// Written for solidcorex. Apache-2.0.
//! Close an open two-rail strip. Its free end has no third face. The two
//! surviving straight trims must actually meet on their forward extensions.
//! Do not extrapolate a virtual end face, or guess a corner from a normal.
use super::{Curve, EdgeShape, Extent1d, FaceId, FaceSide, Ins, Plan, Sense, Surface, Work};

pub(super) fn plan(work: &Work<'_, '_>, id: FaceId) -> Option<Plan> {
    let b = work.body;
    let face = b.face(id)?;
    let [lp] = face.record().loops.as_slice() else {
        return None;
    };
    if lp.uses.len() != 4 || face.shell(FaceSide::Front).id() != face.shell(FaceSide::Back).id() {
        return None;
    }
    let free = lp
        .uses
        .iter()
        .position(|u| b.edge(u.edge).is_some_and(|e| e.fins().len() == 1))?;
    let edge = |i: usize| b.edge(lp.uses.get((i + free) % 4)?.edge);
    let rails = [edge(1)?, edge(3)?];
    let wall = |e: scx_brep::Edge<'_>| {
        if e.fins().len() != 2 {
            return None;
        }
        let f = e.fins().find(|f| f.face != id)?.face;
        matches!(b.face(f)?.surface(), Surface::Plane(_)).then_some(f)
    };
    let walls = [wall(rails[0])?, wall(rails[1])?];
    if walls[0] == walls[1]
        || !rails.iter().all(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
    {
        return None;
    }
    let mut plan = Plan {
        verify_strip: true,
        ..Plan::default()
    };
    let mut tips = Vec::new();
    for end in [edge(0)?, edge(2)?] {
        let cap = match end.fins().len() {
            1 => None,
            2 => Some(wall(end)?),
            _ => return None,
        };
        if cap.is_some_and(|f| walls.contains(&f)) {
            return None;
        }
        let spoke = |rail: scx_brep::Edge<'_>, side: FaceId| {
            let v = rail.ends().into_iter().find(|v| end.ends().contains(v))?;
            let at = b.vertex(v)?;
            let mut other = at
                .edges()
                .filter(|e| e.id() != rail.id() && e.id() != end.id());
            let e = other.next()?;
            if other.next().is_some()
                || e.fins().len() != end.fins().len()
                || !e.fins().any(|u| u.face == side)
                || cap.is_some_and(|f| !e.fins().any(|u| u.face == f))
                || !matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            {
                return None;
            }
            let far = b.vertex(e.ends().into_iter().find(|&x| x != v)?)?.point();
            let dir = (at.point() - far).length_and_unit()?.1.as_vec();
            Some((v, e, at.point(), dir, far))
        };
        let a = spoke(rails[0], walls[0])?;
        let c = spoke(rails[1], walls[1])?;
        let n = a.3.cross(c.3);
        let q = c.2 - a.2;
        let s = q.cross(c.3).dot(n) / n.dot(n);
        let t = q.cross(a.3).dot(n) / n.dot(n);
        if !(s > work.tol && t > work.tol && s.is_finite() && t.is_finite()) {
            return None;
        }
        let at = a.2 + a.3 * s;
        if (at - (c.2 + c.3 * t)).length() > work.tol {
            return None;
        }
        plan.merges.insert(c.0, a.0);
        plan.points.insert(a.0, at);
        tips.push((a.0, at));
        for (v, e, _, _, far) in [a, c] {
            let [p, r] = if e.start().id() == v {
                [at, far]
            } else {
                [far, at]
            };
            plan.spokes.insert(
                e.id(),
                (
                    scx_curve::Line::through(p, r).ok()?.into(),
                    Extent1d::new(0., 1.)?,
                ),
            );
        }
    }
    let &[(start, p), (stop, q)] = tips.as_slice() else {
        return None;
    };
    if (p - q).length() <= work.tol {
        return None;
    }
    plan.edges.push((
        scx_curve::Line::through(p, q).ok()?.into(),
        Extent1d::new(0., 1.)?,
        [start, stop],
    ));
    for u in &lp.uses {
        let e = b.edge(u.edge)?;
        if e.fins().len() == 1 {
            continue;
        }
        let f = wall(e)?;
        let mut found = false;
        for (i, l) in b.face(f)?.record().loops.iter().enumerate() {
            for (j, h) in l.uses.iter().enumerate().filter(|(_, h)| h.edge == e.id()) {
                if found {
                    return None;
                }
                found = true;
                let ed = plan.edits.entry((f, i)).or_default();
                ed.out.insert(j);
                if rails.iter().any(|r| r.id() == e.id()) {
                    let v = if h.sense == Sense::Forward {
                        e.start()
                    } else {
                        e.end()
                    }
                    .id();
                    let sense = if v == start || plan.merges.get(&v) == Some(&start) {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    ed.new.insert(j, vec![(Ins::New(0), sense)]);
                }
                plan.touched.insert(f);
                plan.apart.insert(f, None);
            }
        }
        if !found {
            return None;
        }
    }
    Some(plan)
}
