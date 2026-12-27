// Written for solidcorex. Apache-2.0.
//! A groove or a spherical recess cuts through one rail of a straight
//! round. Going round the gap visits P, the recess, P again, an end,
//! the other side and the other end. The rim left in P runs from one
//! part of the rail to the other. The meridian seam ends in the gap.
//!
//! Close the four outside runs as usual. Put the rim back as an inner
//! loop of P and take the meridian to it. Only the part added between
//! the two old ends of the rim is new. It lies in the same patch as
//! the heal, provided the recess stays inside the other three planes.

use super::{
    Arc, BTreeMap, BTreeSet, Brep, Contact, Curve, EdgeShape, EdgeUse, Extent1d, FaceId, FaceSide,
    Ins, Ivl, Length, LocalError, NewCurve, NewLoop, Plan, Point3, Reach, Run, Sense, Surface,
    Vec3, Work, absent, bound_use, circle_along, collapse_runs, exact, extend, mouths, nth,
    out_reversed, outer_loop, placed, rail_sense, run_parameters,
};

/// A cut with its generating circle wholly below the top, and every
/// meridian reaching above it. The two rims of a ring then stay apart.
/// Require the whole tool to miss the other three supports, including
/// where a support leans towards the tool.
fn inside(
    body: &Brep,
    surface: &Surface,
    top: (Point3, Vec3),
    supports: [&Run; 3],
    tol: f64,
) -> bool {
    let (frame, major, minor) = match surface {
        Surface::Torus(t) if t.major().mm() > t.minor().mm() => {
            (t.frame(), t.major().mm(), t.minor().mm())
        }
        Surface::Sphere(s) => (s.frame(), 0., s.radius().mm()),
        _ => return false,
    };
    let from = exact(frame.origin().to_vec());
    let offset = |o: Point3, n| (from - exact(o.to_vec())).dot(n);
    let z = exact(top.1);
    let h = offset(top.0, z);
    let width = circle_along(frame, major, z);
    let rise = Ivl::from(minor) * exact(frame.z().as_vec()).dot(z);
    if !((h + width).hi < -tol && (h - width + rise).lo > tol) {
        return false;
    }
    supports.iter().all(|side| {
        let Some((o, n)) = body.face(side.face).and_then(scx_brep::Face::outward_flat) else {
            return false;
        };
        let norm = exact(n);
        let [x, y, z] = [frame.x(), frame.y(), frame.z()].map(|ax| exact(ax.as_vec()).dot(norm));
        let reach = offset(o, norm)
            + circle_along(frame, major, norm)
            + Ivl::from(minor) * Vec3::new(x, y, z).norm();
        reach.is_finite() && reach.hi < -tol
    })
}

/// The old edge may still have the full curve behind its trim. Its
/// unused part is not evidence of intersection. Take just a candidate
/// seam point from it and require a fresh transverse section through
/// that point. Keep the sense on the surviving arc.
fn rim(
    work: &mut Work<'_, '_>,
    u: &EdgeUse,
    top: FaceId,
    cut: FaceId,
    seam: &Curve,
) -> Result<Option<(Curve, Extent1d, Point3)>, LocalError> {
    let edge = work
        .body
        .edge(u.edge)
        .ok_or_else(|| absent(u.edge.into()))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let recess = work.body.face(cut).ok_or_else(|| absent(cut.into()))?;
    let x = match recess.surface() {
        Surface::Torus(t) => t.frame().x(),
        Surface::Sphere(s) => s.frame().x(),
        _ => return Ok(None),
    };
    let p = match curve {
        Curve::Circle(c) => c.frame().origin() + x.as_vec() * c.radius().mm(),
        Curve::Nurbs(n) if curve.point(n.domain().min()) == curve.point(n.domain().max()) => {
            curve.point(n.domain().min())
        }
        _ => return Ok(None),
    };
    if work.foot_on(seam, p)?.foot().distance > work.tol {
        return Ok(None);
    }
    let Some(bx) = work.held.face(recess, work.res.zone().mm()) else {
        return Ok(None);
    };
    let Ok(corners) = <[Point3; 8]>::try_from(work.held.corners(&bx)) else {
        return Ok(None);
    };
    let NewCurve::Pieces(pc, _) = work.section(u.edge, top, cut, &corners)? else {
        return Ok(None);
    };
    if pc.iter().any(|q| q.contact == Contact::Tangent) {
        return Ok(None);
    }
    let fresh = if matches!(curve, Curve::Circle(_)) {
        let Some(q) = super::closed_near(&pc, p)? else {
            return Ok(None);
        };
        q.curve.clone()
    } else {
        let Some(closed) = mouths::closed_from(work, &pc, p)? else {
            return Ok(None);
        };
        closed
    };
    for t in [interval.min(), interval.mid(), interval.max()] {
        if work.foot_on(&fresh, curve.point(t))?.foot().distance > work.tol {
            return Ok(None);
        }
    }
    let foot = work.foot_on(&fresh, edge.start().point())?.foot().at;
    let backwards = rail_sense(work.body, u, foot, &fresh)? != u.sense;
    let (new, domain) = match fresh {
        Curve::Circle(c) => {
            let new = Curve::Circle(if backwards { c.reversed() } else { c });
            let (lo, hi) = run_parameters(work, &new, p, p)?;
            let Some(domain) = Extent1d::new(lo, hi).filter(|s| s.length() > 0.) else {
                return Ok(None);
            };
            (new, domain)
        }
        Curve::Nurbs(n) => {
            let domain = n.domain();
            (
                Curve::Nurbs(if backwards { Arc::new(n.reversed()) } else { n }),
                domain,
            )
        }
        _ => return Ok(None),
    };
    let at = new.point(domain.min());
    if at.distance(new.point(domain.max())) > work.tol
        || at.distance(p) > work.tol
        || work.foot_on(seam, at)?.foot().distance > work.tol
    {
        return Ok(None);
    }
    Ok(Some((new, domain, at)))
}

pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    given: (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    let [gone] = faces else { return Ok(None) };
    let Some(round) = body.face(*gone) else {
        return Ok(None);
    };
    let Surface::Cylinder(cylinder) = round.surface() else {
        return Ok(None);
    };
    let convex = |face: scx_brep::Face<'_>, sense: Sense| {
        let front = face.shell(FaceSide::Front).region().is_solid();
        let back = face.shell(FaceSide::Back).region().is_solid();
        (front != back).then_some(front == (sense == Sense::Reversed))
    };
    if convex(round, cylinder.sense()) != Some(true)
        || round.loops().len() != 1
        || round.uses().count() != 7
    {
        return Ok(None);
    }
    let Some(i) = runs.iter().enumerate().position(|(i, r)| {
        runs.get((i + 2) % runs.len())
            .is_some_and(|s| s.face == r.face)
    }) else {
        return Ok(None);
    };
    let mut rr = runs.to_vec();
    rr.rotate_left(i);
    let [first, cut, second, cap, side, other] = rr.as_slice() else {
        return Ok(None);
    };
    if rr.iter().map(|r| r.face).collect::<BTreeSet<_>>().len() != 5 {
        return Ok(None);
    }
    let ([a], [b, c], [d], [line]) = (
        first.bounds.as_slice(),
        cut.bounds.as_slice(),
        second.bounds.as_slice(),
        side.bounds.as_slice(),
    ) else {
        return Ok(None);
    };
    if a.lp != d.lp || b.lp != c.lp {
        return Ok(None);
    }
    for rail in [a, d, line] {
        let id = bound_use(body, rail)?.edge;
        if !body.edge(id).is_some_and(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        }) {
            return Ok(None);
        }
    }
    let wall = body
        .face(first.face)
        .ok_or_else(|| absent(first.face.into()))?;
    let ring = body.face(cut.face).ok_or_else(|| absent(cut.face.into()))?;
    let sense = match ring.surface() {
        Surface::Torus(t) => t.sense(),
        Surface::Sphere(s) => s.sense(),
        _ => return Ok(None),
    };
    if convex(ring, sense) != Some(false) {
        return Ok(None);
    }
    let Some(top) = wall.outward_flat() else {
        return Ok(None);
    };
    if [first, side, cap, other].iter().any(|r| {
        !body
            .face(r.face)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    }) {
        return Ok(None);
    }
    if !inside(
        body,
        ring.surface(),
        top,
        [side, cap, other],
        work.res.zone().mm(),
    ) || ring.loops().len() != 1
        || ring.uses().count() != 6
        || !outer_loop(body, *a)?
    {
        return Ok(None);
    }
    let lp = nth(&wall.record().loops, a.lp)?;
    let Some((pos, u)) = lp.uses.iter().enumerate().find(|(_, u)| {
        body.edge(u.edge)
            .is_some_and(|e| e.ends().contains(&a.to) && e.ends().contains(&d.from))
    }) else {
        return Ok(None);
    };
    if !work.fins(u.edge)?.contains(&cut.face) {
        return Ok(None);
    }
    let mut seam = None;
    for v in [a.to, b.to, d.from] {
        let Some(vertex) = body.vertex(v) else {
            return Ok(None);
        };
        if vertex.edges().count() != 3 {
            return Ok(None);
        }
        if v == b.to {
            for e in vertex.edges() {
                if work.fins(e.id())? == [cut.face; 2] {
                    seam = Some(e);
                }
            }
        }
    }
    let Some(seam) = seam else { return Ok(None) };
    let EdgeShape::Curve {
        curve: base @ Curve::Circle(_),
        ..
    } = seam.shape()
    else {
        return Ok(None);
    };
    let Some((new, span, p)) = rim(work, u, first.face, cut.face, base)? else {
        return Ok(None);
    };
    let moved = BTreeMap::from([(b.to, p)]);
    let Some(changed) = extend(work, &[(seam.id(), base.clone())], &moved, &placed(plan))? else {
        return Ok(None);
    };
    let outside = rr.iter().skip(2).cloned().collect();
    let result = collapse_runs(
        work,
        faces,
        (outside, false, None),
        given,
        &BTreeSet::new(),
        plan,
    )?;
    plan.spokes.extend(changed);
    plan.spokes.insert(u.edge, (new, span));
    plan.points.extend(moved);
    plan.merges.insert(a.to, b.to);
    plan.merges.insert(d.from, b.to);
    plan.edits
        .entry((first.face, a.lp))
        .or_default()
        .out
        .extend([a.pos, pos]);
    plan.edits
        .entry((cut.face, b.lp))
        .or_default()
        .out
        .extend([b.pos, c.pos]);
    let sense = if out_reversed(body, first.face)? {
        u.sense.reversed()
    } else {
        u.sense
    };
    plan.loops.push(NewLoop {
        face: first.face,
        first: false,
        uses: vec![(Ins::Old(u.edge), sense)],
    });
    plan.touched.insert(cut.face);
    plan.apart.insert(first.face, None);
    Ok(Some(result))
}
