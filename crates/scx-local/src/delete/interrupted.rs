// Written for solidcorex. Apache-2.0.
//! Part of a circular rim is missing. The cap meets one support, which
//! may have been stored as several patches. Keep the standing rim and
//! intersect the dividers with the cap. A standing arc lies on *all*
//! of the wall patches' supports and has no isolated hit with them.

use super::{
    BTreeMap, BTreeSet, Curve, EdgeShape, FaceId, Ins, LocalError, Plan, Reach, Run, Sense,
    Surface, Work, absent, extend, nth, one_surface, parallel, placed, put_run, shared_ok, span_of,
};

pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    if runs.len() < 3 {
        return Ok(None);
    }

    let Some(i) = runs.iter().position(|r| {
        matches!(
            body.face(r.face).map(scx_brep::Face::surface),
            Some(Surface::Plane(_))
        )
    }) else {
        return Ok(None);
    };
    let cap = nth(runs, i)?;
    let Surface::Plane(p) = work.surface_of(cap.face)?.clone() else {
        return Ok(None);
    };
    let mut walls = Vec::new();
    let mut spokes = Vec::new();
    let mut moved = BTreeMap::new();
    let mut tip = cap.junction;
    let mut rim = None;
    let mut last = None;
    let mut side = None;
    let mut current = Vec::new();
    let mut corners = None;
    let gone: BTreeSet<_> = faces.iter().copied().collect();
    for r in runs.iter().cycle().skip(i + 1).take(runs.len() - 1) {
        let s = work.surface_of(r.face)?;
        let axis = match s {
            Surface::Cylinder(c) => c.frame(),
            Surface::Cone(c) => c.frame(),
            _ => return Ok(None),
        };
        if !parallel(axis, p.frame()) {
            return Ok(None);
        }
        if let Some(f) = side {
            if !one_surface(work, f, r.face)? {
                return Ok(None);
            }
        } else {
            side = Some(r.face);
        }
        charge(work, r.bounds.len())?;
        for b in &r.bounds {
            if b.from != tip {
                return Ok(None);
            }
            let v = body.vertex(tip).ok_or_else(|| absent(tip.into()))?;
            let mut off = v
                .edges()
                .filter(|e| !e.fins().any(|f| gone.contains(&f.face)));
            if let Some(e) = off.next() {
                if off.next().is_some() || !shared_ok(body, plan, e.id(), tip)? {
                    return Ok(None);
                }
                let EdgeShape::Curve { curve, .. } = e.shape() else {
                    return Ok(None);
                };
                let prev = last.unwrap_or(cap.face);
                let fins = work.fins(e.id())?;
                if fins != [prev, r.face] && fins != [r.face, prev] {
                    return Ok(None);
                }
                if let Some(ref circle) = rim {
                    if !matches!(curve, Curve::Line(_)) {
                        return Ok(None);
                    }
                    let hits = work.hits(
                        curve,
                        &Surface::Plane(p),
                        v.point(),
                        corners.as_ref().ok_or(super::LocalDefect::NoBox)?,
                    )?;
                    let [q] = hits[..] else { return Ok(None) };
                    if work.foot_on(circle, q)?.foot().distance > work.tol {
                        return Ok(None);
                    }
                    moved.insert(tip, q);
                    spokes.push((e.id(), curve.clone()));
                    walls.push(Run {
                        face: prev,
                        bounds: std::mem::take(&mut current),
                        junction: tip,
                    });
                } else {
                    let Curve::Circle(c) = curve else {
                        return Ok(None);
                    };
                    // Use the section of the supports for the missing part.
                    // Even an exact circular trim can have its own frame.
                    let bounds = work.work_box(&BTreeSet::new())?;
                    let super::NewCurve::Pieces(pieces, _) =
                        work.section(e.id(), cap.face, r.face, &bounds)?
                    else {
                        return Ok(None);
                    };
                    let [piece] = pieces.as_slice() else {
                        return Ok(None);
                    };
                    let Curve::Circle(section) = &piece.curve else {
                        return Ok(None);
                    };
                    let same = direction(c).dot(direction(section)) > 0.;
                    corners = Some(bounds);
                    let arc = if (e.end().id() == tip) == same {
                        piece.curve.clone()
                    } else {
                        piece.curve.reversed()
                    };
                    rim = Some(arc);
                }
            } else if last != Some(r.face) {
                return Ok(None);
            }
            current.push(*b);
            tip = b.to;
            last = Some(r.face);
        }
    }
    let Some(circle) = rim else { return Ok(None) };
    let Some(f) = last else { return Ok(None) };
    let end = body.vertex(tip).ok_or_else(|| absent(tip.into()))?;
    if end
        .edges()
        .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
        .count()
        != 1
    {
        return Ok(None);
    }
    let Some(len) = standing(work, cap, &circle, plan)? else {
        return Ok(None);
    };
    walls.push(Run {
        face: f,
        bounds: current,
        junction: tip,
    });
    if cap.bounds.iter().skip(1).any(|b| {
        body.vertex(b.from)
            .is_none_or(|v| v.edges().any(|e| !e.fins().any(|f| gone.contains(&f.face))))
    }) {
        return Ok(None);
    }
    let Some(trimmed) = extend(work, &spokes, &moved, &placed(plan))? else {
        return Ok(None);
    };
    let mut edges: Vec<Option<(Curve, super::Extent1d, [super::VertexId; 2])>> = Vec::new();
    let mut a = cap.junction;
    let mut q = body.vertex(a).ok_or_else(|| absent(a.into()))?.point();
    let mut turn = len;
    let mut merges = BTreeMap::new();
    for (i, wall) in walls.iter().enumerate() {
        let b = wall.junction;
        let to = moved.get(&b).copied().unwrap_or_else(|| end.point());
        // A divider can already line up with the end of the rim.
        // Move only its lower vertex and leave no zero-length arc.
        if q.distance(to) <= work.res.zone().mm() {
            if i == 0 && walls.len() > 1 {
                merges.insert(b, a);
            } else if i + 1 == walls.len() && walls.len() > 1 {
                merges.insert(a, b);
                let Some(Some((_, _, ends))) = edges.last_mut() else {
                    return Ok(None);
                };
                ends[1] = b;
            } else {
                return Ok(None);
            }
            edges.push(None);
            continue;
        }
        let Some(ivl) = span_of(work, &circle, q, to)? else {
            return Ok(None);
        };
        turn += ivl.length();
        edges.push(Some((circle.clone(), ivl, [a, b])));
        q = to;
        a = b;
    }
    let Some(period) = circle.domain().period() else {
        return Ok(None);
    };
    if !super::whole_turn(&circle, 0., turn, period, work.tol)? {
        return Ok(None);
    }
    let mut patch = work.held.curve(&circle, 0., period)?;
    for (id, (curve, ivl)) in &trimmed {
        let prior = super::taken_before(plan, *id, curve);
        if let Some(part) = super::spoke_growth(body, work.held, *id, curve, *ivl, prior)? {
            patch = patch.union(part);
        }
    }
    for &f in faces {
        patch = patch.union(super::gap_box(body, work.held, f)?);
    }
    let mut top = Vec::new();
    for (r, edge) in walls.iter().zip(edges) {
        let Some(edge) = edge else {
            put_run(plan, r, Vec::new())?;
            continue;
        };
        let ins = Ins::New(plan.edges.len());
        plan.edges.push(edge);
        put_run(plan, r, vec![(ins, Sense::Forward)])?;
        top.push((ins, Sense::Reversed));
    }
    top.reverse();
    put_run(plan, cap, top)?;
    plan.points
        .extend(moved.into_iter().filter(|(v, _)| !merges.contains_key(v)));
    plan.merges.extend(merges);

    plan.spokes.extend(trimmed);
    Ok(Some(Reach::fine(vec![patch])))
}

// The boundary of the change consists of the deleted faces, the new
// wall and the patch on the cap. A line parallel to the axis missing
// the former two cannot enter and leave through the cap alone.
// On a transverse floor not containing the axis the minimum radius
// occurs at an edge, hence on a wall. Do not infer this from vertices.
fn core(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    side: FaceId,
) -> Result<Option<super::mouths::Core>, LocalError> {
    let Surface::Cylinder(c) = work.surface_of(side)? else {
        return Ok(None);
    };
    let axis = *c.frame();
    let mut lo = c.radius().mm();
    let axis_point = work
        .held
        .hull([axis.origin()])
        .ok_or(super::LocalDefect::NoBox)?;
    let radial = super::Held::along([axis.x().as_vec(), axis.y().as_vec(), axis.z().as_vec()]);
    let o = radial.point(axis.origin());
    for &id in faces {
        let face = work.body.face(id).ok_or_else(|| absent(id.into()))?;
        let r = match face.surface() {
            Surface::Cylinder(c) if parallel(c.frame(), &axis) => ((c.frame().origin()
                - axis.origin())
            .cross(axis.z().as_vec())
            .length()
                - c.radius().mm())
            .abs(),
            Surface::Plane(p) if parallel(p.frame(), &axis) => {
                if !super::outside_trim(work,id,work.held,&axis_point)? || face.uses().any(|u| {
                    let mut other=u.edge().fins().filter(|f| f.face!=id);
                    let Some(f)=other.next() else{return true};
                    other.next().is_some() || work.body.face(f.face).is_none_or(|f|matches!(f.surface(),Surface::Plane(p) if parallel(p.frame(),&axis)))
                }) {return Ok(None)}
                continue;
            }
            _ => {
                let Some(b) = radial.face(face, work.res.zone().mm()) else {
                    return Ok(None);
                };
                (b.x_min() - o.x)
                    .max(o.x - b.x_max())
                    .max(b.y_min() - o.y)
                    .max(o.y - b.y_max())
            }
        };
        lo = lo.min(r - face.rim_accuracy().map_or(0., |a| a.length().mm()));
        if lo <= work.tol {
            return Ok(None);
        }
    }
    Ok(Some(super::mouths::Core::cylinder(&axis, lo)))
}

pub(super) fn charge(work: &mut Work<'_, '_>, n: usize) -> Result<(), LocalError> {
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    work.budget
        .charge(n as u64)
        .map_err(super::CurveError::Exhausted)?;
    Ok(())
}

// The remaining arc can itself cross several wall partitions.
// Walk the complement of the cap run in its loop. It must follow
// one circle in the opposite direction to the replacement edges.
fn standing(
    work: &mut Work<'_, '_>,
    cap: &Run,
    circle: &Curve,
    plan: &Plan,
) -> Result<Option<f64>, LocalError> {
    let body = work.body;
    let Curve::Circle(section) = circle else {
        return Ok(None);
    };
    let b = nth(&cap.bounds, 0)?;
    let f = body.face(cap.face).ok_or_else(|| absent(cap.face.into()))?;
    let lp = nth(&f.record().loops, b.lp)?;
    if cap.bounds.iter().any(|x| x.lp != b.lp) {
        return Ok(None);
    }
    charge(work, lp.uses.len())?;
    let skip: BTreeSet<_> = cap.bounds.iter().map(|x| x.pos).collect();
    let flip = super::out_reversed(body, cap.face)? || plan.sheet_turn.contains(&cap.face);
    let z = direction(section);
    let mut length = 0.;
    for (pos, u) in lp.uses.iter().enumerate() {
        if skip.contains(&pos) {
            continue;
        }
        let e = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = e.shape()
        else {
            return Ok(None);
        };
        let axis = direction(c);
        let same = axis.dot(z) > 0.;
        if ((u.sense == Sense::Forward) ^ flip) == same {
            return Ok(None);
        }
        // Align the planes by the shortest rotation. Its displacement
        // anywhere on the circle is at most r times the chord between
        // the normals. Check the entire carrier in the existing tolerance.
        let normal = if same { axis - z } else { axis + z };
        let error = c.frame().origin().distance(section.frame().origin())
            + (c.radius().mm() - section.radius().mm()).abs()
            + normal.length() * c.radius().mm();
        if !error.is_finite() || error > work.tol {
            return Ok(None);
        }
        length += interval.length();
    }
    Ok(Some(length))
}

fn direction(c: &scx_curve::Circle) -> super::Vec3 {
    let z = c.frame().z().as_vec();
    if c.sense() == Sense::Forward { z } else { -z }
}
// An open sheet has void on both sides. A hole cut with a Boolean
// can have its wall facing the same way as the tool. Orient the
// neighbours relative to the cap, walking across the removed faces.
// Only the reading and writing of the trims changes.
pub(super) fn orient(
    body: &super::Brep,
    gone: &BTreeSet<FaceId>,
    bounds: &mut [super::Bound],
) -> Option<BTreeSet<FaceId>> {
    let mut cap = None;
    let mut sides = BTreeSet::new();
    for b in bounds.iter() {
        let f = body.face(b.face)?;
        let [a, z] = f.record().sides;
        if a != z {
            return None;
        }
        match f.surface() {
            Surface::Plane(_) if cap.is_none() || cap == Some(b.face) => cap = Some(b.face),
            Surface::Cylinder(_) | Surface::Cone(_) => {
                sides.insert(b.face);
            }
            _ => return None,
        }
    }
    let top = cap?;
    if sides.is_empty() {
        return None;
    }
    let mut flips = BTreeMap::from([(top, false)]);
    let mut pending = vec![top];
    while let Some(id) = pending.pop() {
        let flip = *flips.get(&id)?;
        for u in body.face(id)?.uses() {
            let e = u.edge();
            if e.fins().len() != 2 {
                continue;
            }
            let Some(other) = e.fins().find(|f| f.face != id) else {
                continue;
            };
            if !gone.contains(&other.face) && !sides.contains(&other.face) && other.face != top {
                continue;
            }
            let required = flip ^ (other.sense == u.record().sense);
            match flips.insert(other.face, required) {
                Some(s) if s != required => return None,
                Some(_) => (),
                None => pending.push(other.face),
            }
        }
    }
    if !sides.iter().all(|f| flips.contains_key(f)) || !gone.iter().all(|f| flips.contains_key(f)) {
        return None;
    }
    let reversed: BTreeSet<_> = sides
        .into_iter()
        .filter(|f| flips.get(f) == Some(&true))
        .collect();
    for b in bounds {
        if reversed.contains(&b.face) {
            b.sense = b.sense.reversed();
            std::mem::swap(&mut b.from, &mut b.to);
        }
    }
    Some(reversed)
}

// Full and interrupted rims have the same neighbours. Protect a
// partition only if the two faces on it are continuing the same
// wall up to the cap. A deliberate fuse is a different closure.
pub(super) fn rim(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<super::Bound>],
    plan: &mut Plan,
    added: &mut Reach,
) -> Result<(), LocalError> {
    let mut cap = None;
    let mut side = None;
    let mut walls = BTreeSet::new();
    for b in cycles.iter().flatten() {
        match work.surface_of(b.face)? {
            Surface::Plane(_) if cap.is_none() || cap == Some(b.face) => cap = Some(b.face),
            Surface::Cylinder(_) | Surface::Cone(_) => {
                if let Some(id) = side {
                    if walls.insert(b.face) && !one_surface(work, id, b.face)? {
                        return Ok(());
                    }
                } else {
                    side = Some(b.face);
                    walls.insert(b.face);
                }
            }
            _ => return Ok(()),
        }
    }
    let (Some(id), Some(f)) = (side, cap) else {
        return Ok(());
    };
    let Surface::Plane(p) = work.surface_of(f)? else {
        return Ok(());
    };
    let axis = match work.surface_of(id)? {
        Surface::Cylinder(c) => c.frame(),
        Surface::Cone(c) => c.frame(),
        _ => return Ok(()),
    };
    if !parallel(axis, p.frame()) {
        return Ok(());
    }
    if walls.len() > 1 {
        for &e in plan.spokes.keys() {
            let [a, b] = work.fins(e)?;
            if a != b && walls.contains(&a) && walls.contains(&b) {
                plan.dividers.insert(e);
            }
        }
    }
    if added.core.is_none() {
        added.core = core(work, faces, id)?;
    }
    Ok(())
}
