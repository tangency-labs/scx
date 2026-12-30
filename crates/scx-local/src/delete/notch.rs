// Written for solidcorex. Apache-2.0.
//! A groove or a spherical recess cuts through one rail of a straight
//! round. Going round the gap visits P, the recess, P again, an end,
//! the other side and the other end. The rim left in P runs from one
//! part of the rail to the other.
//!
//! Close the four outside runs as usual. Put the rim back as an inner
//! loop of P. Only the part added between the two old ends of the rim
//! is new. It lies in the same patch as the heal, provided the recess
//! stays inside the other three planes.
//!
//! The recess's meridian seam is no feature of the solid. It meets the
//! rim once, or on a ball also twice or not at all, and each time it
//! can end anywhere on it ([`Joint`]). In the gap it is run on up to P;
//! on the part of the rim that is left, or at an end of that part, it
//! stays. The rim is then one closed curve in pieces between those
//! places.

use scx_brep::{EdgeId, VertexId};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;

use super::{
    Approach, Arc, BTreeMap, BTreeSet, Brep, Contact, Curve, EdgeShape, EdgeUse, Extent1d, FaceId,
    FaceSide, Ins, Ivl, Length, LocalDefect, LocalError, NewCurve, NewLoop, Plan, Point3, Reach,
    Run, Sense, Surface, Vec3, Work, absent, bound_use, circle_along, collapse_runs, exact, extend,
    from_on, mouths, nth, out_reversed, outer_loop, run_parameters,
};

/// One step of a walk over a loop's uses, a rim's parts or a vertex's
/// edges, of which a body can have any number.
fn step(budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(budget.charge(1).map_err(CurveError::Exhausted)?)
}

/// Whether the whole tool misses the other three supports, including
/// where a support leans towards the tool, and each rim is one closed
/// curve in the top.
///
/// A ball has one rim, a circle. A ring has two, apart, where its
/// generating circle is wholly below the top and every meridian reaches
/// above it: each meridian then crosses the top once on either side of
/// its highest point, so each rim goes once round the axis. The face's
/// rim can stand `off` its surface, so that is added.
fn inside(
    body: &Brep,
    surface: &Surface,
    top: (Point3, Vec3),
    supports: [&Run; 3],
    (off, tol): (f64, f64),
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
    let rise = Ivl::from(minor) * Ivl::from(exact(frame.z().as_vec()).dot(z).mig());
    let ring = matches!(surface, Surface::Torus(_));
    if ring && !((h + width).hi < -tol && (h - width + rise).lo > tol) {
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
            + Ivl::from(minor) * Vec3::new(x, y, z).norm()
            + Ivl::from(off);
        reach.is_finite() && reach.hi < -tol
    })
}

/// A place on the rim where it is cut in two: where the recess's seam
/// ends on it, or its start where no seam does.
struct Joint {
    vertex: VertexId,
    /// The seam that ends here.
    seam: Option<EdgeId>,
    /// It ends in the gap, below the top: `at` is its new end ([`run_up`]).
    /// Else the vertex is on the top already and stays.
    in_gap: bool,
    at: Point3,
    /// Where the piece of the gap that starts here stands in the recess's
    /// loop, if one does.
    pos: Option<usize>,
}

/// The joint at `v`, `through` the edges there other than a seam; `None`
/// where something else stands on the rim there.
fn joint(
    work: &mut Work<'_, '_>,
    cut: FaceId,
    v: VertexId,
    through: usize,
) -> Result<Option<Joint>, LocalError> {
    let vertex = work.body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let (mut seam, mut others) = (None, 0);
    for e in vertex.edges() {
        step(work.budget, work.stop)?;
        if work.fins(e.id())? != [cut; 2] {
            others += 1;
        } else if seam.replace(e.id()).is_some() {
            return Ok(None);
        }
        if others > through {
            return Ok(None);
        }
    }
    Ok((others == through).then(|| Joint {
        vertex: v,
        seam,
        in_gap: false,
        at: vertex.point(),
        pos: None,
    }))
}

/// Where the seam circle, run on past its end `end`, comes up through
/// the top. The round's face is below the top, and so is the part of the
/// circle the seam keeps; what is below is one arc, so the first
/// crossing past the end is the rim's.
fn run_up(
    body: &Brep,
    seam: EdgeId,
    end: VertexId,
    top: (Point3, Vec3),
    tol: f64,
) -> Result<Option<Point3>, LocalError> {
    let edge = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
    let EdgeShape::Curve {
        curve: curve @ Curve::Circle(c),
        interval,
    } = edge.shape()
    else {
        return Ok(None);
    };
    let (f, r) = (c.frame(), c.radius().mm());
    let [a, b] = [f.x(), f.y()].map(|v| v.as_vec().dot(top.1) * r);
    let below = (top.0 - f.origin()).dot(top.1) / fmath::hypot(a, b);
    if below.is_nan() || below.abs() >= 1. {
        return Ok(None);
    }
    // the height is that amplitude times cos(t - highest)
    let (highest, half) = (fmath::atan2(b, a), fmath::acos(below));
    let [start, stop] = edge.ends();
    let (t, from, way) = if stop == end && start != end {
        (highest - half, interval.max(), 1.)
    } else if start == end && stop != end {
        (highest + half, interval.min(), -1.)
    } else {
        return Ok(None);
    };
    let at = curve.point(t);
    // Beside the rail the old end is hardly below the top, and can read
    // as above it: past the crossing by less than the tolerance.
    let run = from_on(way * (t - from), 0., std::f64::consts::TAU);
    let below = run <= std::f64::consts::TAU - 2. * half;
    Ok((below || curve.point(from).distance(at) <= tol).then_some(at))
}

/// Whether each pole of a ball under the top is on the recess's face
/// still. One the round took would have to be put back with its edge.
fn poles_stand(
    work: &mut Work<'_, '_>,
    ring: scx_brep::Face<'_>,
    top: (Point3, Vec3),
) -> Result<bool, LocalError> {
    let Surface::Sphere(s) = ring.surface() else {
        return Ok(true);
    };
    // each with whether it is under the top, and whether nothing is missing there
    let mut poles = [1., -1.].map(|way| {
        let pole = s.frame().origin() + s.frame().z().as_vec() * (way * s.radius().mm());
        let height = (pole - top.0).dot(top.1);
        (pole, height < -work.tol, height > work.tol)
    });
    for u in ring.uses() {
        step(work.budget, work.stop)?;
        let Some(e) = work.body.edge(u.record().edge) else {
            continue;
        };
        for p in [e.start().point(), e.end().point()] {
            for (pole, under, stands) in &mut poles {
                *stands |= *under && p.distance(*pole) <= work.tol;
            }
        }
    }
    Ok(poles.iter().all(|(.., stands)| *stands))
}

/// The whole rim the top and the recess meet in, a closed curve from `p`
/// round to `p`. It is read from the two surfaces, since the old curves
/// may be cut off at the gap, and has to pass through every part of the
/// `old` rim: a ring's two rims are further apart than the tolerance
/// ([`inside`]), so that tells which.
fn rim(
    work: &mut Work<'_, '_>,
    old: &[EdgeId],
    [top, cut]: [FaceId; 2],
    p: Point3,
) -> Result<Option<Curve>, LocalError> {
    let body = work.body;
    let recess = body.face(cut).ok_or_else(|| absent(cut.into()))?;
    let Some(bx) = work.held.face(recess, work.res.zone().mm()) else {
        return Ok(None);
    };
    let corners = work.held.corners(&bx);
    let NewCurve::Pieces(pc, _) = work.section(*nth(old, 0)?, top, cut, &corners)? else {
        return Ok(None);
    };
    if pc.iter().any(|q| q.contact == Contact::Tangent) {
        return Ok(None);
    }
    let fresh = if let Some(q) = super::closed_near(&pc, p)? {
        q.curve.clone()
    } else if let Some(closed) = mouths::closed_from(work, &pc, p)? {
        closed
    } else {
        return Ok(None);
    };
    if work.foot_on(&fresh, p)?.foot().distance > work.tol {
        return Ok(None);
    }
    for &e in old {
        step(work.budget, work.stop)?;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        for t in [interval.min(), interval.mid(), interval.max()] {
            if work.foot_on(&fresh, curve.point(t))?.foot().distance > work.tol {
                return Ok(None);
            }
        }
    }
    Ok(Some(fresh))
}

/// The closed `c` run the other way.
fn turned(c: &Curve) -> Option<Curve> {
    match c {
        Curve::Circle(c) => Some(Curve::Circle(c.reversed())),
        Curve::Nurbs(n) => Some(Curve::Nurbs(Arc::new(n.reversed()))),
        _ => None,
    }
}

/// The piece of the closed `c` from `from` on to `to`, the whole of it
/// where they are one place. A traced `c` starts at `p`.
fn piece(
    work: &mut Work<'_, '_>,
    c: &Curve,
    [from, to]: [Point3; 2],
    p: Point3,
) -> Result<Option<(Curve, Extent1d)>, LocalError> {
    let (lo, hi) = if let Curve::Nurbs(n) = c {
        let all = [n.domain().min(), n.domain().max()];
        let mut at = |q: Point3, end: f64| -> Result<f64, LocalError> {
            Ok(if q == p {
                end
            } else {
                work.foot_on(c, q)?.foot().at
            })
        };
        (at(from, all[0])?, at(to, all[1])?)
    } else {
        run_parameters(work, c, from, to)?
    };
    let Some(span) = Extent1d::new(lo, hi).filter(|s| s.length() > 0.) else {
        return Ok(None);
    };
    let meets = c.point(lo).distance(from) <= work.tol && c.point(hi).distance(to) <= work.tol;
    Ok(meets.then(|| (c.clone(), span)))
}

/// A part of the rim that is left: its place in the top's loop, its
/// edge, and its ends in the order the walk from the gap's start to its
/// end takes them.
#[derive(Clone, Copy)]
struct Part {
    pos: usize,
    edge: EdgeId,
    ends: [VertexId; 2],
}

/// The rim's parts that are left in the top's loop `uses`, walked from
/// the gap's start to its end.
fn left(
    work: &mut Work<'_, '_>,
    uses: &[EdgeUse],
    cut: FaceId,
    ends: [VertexId; 2],
) -> Result<Option<Vec<Part>>, LocalError> {
    let body = work.body;
    let mut on = Vec::new();
    for (pos, u) in uses.iter().enumerate() {
        step(work.budget, work.stop)?;
        if work.fins(u.edge)?.contains(&cut) {
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            on.push(Part {
                pos,
                edge: u.edge,
                ends: edge.ends(),
            });
        }
    }
    in_order(&on, ends, || step(work.budget, work.stop))
}

/// `parts` in the order of the one way from `from` to `to` that takes
/// each of them once, each turned to run along it. `None` where there is
/// no such way.
// perf: each part is indexed once by its ends and taken once, a `step` each time.
fn in_order(
    parts: &[Part],
    [from, to]: [VertexId; 2],
    mut step: impl FnMut() -> Result<(), LocalError>,
) -> Result<Option<Vec<Part>>, LocalError> {
    let mut beside: BTreeMap<VertexId, [Option<usize>; 2]> = BTreeMap::new();
    for (i, part) in parts.iter().enumerate() {
        step()?;
        for v in part.ends {
            let at = beside.entry(v).or_default();
            let Some(free) = at.iter_mut().find(|x| x.is_none()) else {
                return Ok(None);
            };
            *free = Some(i);
        }
    }
    // One part at either end and two at most between: the way from `from`
    // never comes back on itself, so it takes no part twice.
    let ending = |v| {
        beside
            .get(&v)
            .is_some_and(|x| x.iter().flatten().count() == 1)
    };
    if from == to || !ending(from) || !ending(to) {
        return Ok(None);
    }
    let mut way = Vec::with_capacity(parts.len());
    let (mut at, mut last) = (from, None);
    while way.len() < parts.len() {
        step()?;
        let next = beside
            .get(&at)
            .and_then(|x| x.iter().flatten().find(|&&i| Some(i) != last));
        let Some((&i, part)) = next.and_then(|i| Some((i, parts.get(*i)?))) else {
            return Ok(None);
        };
        let mut part = *part;
        if part.ends[0] != at {
            part.ends.reverse();
        }
        (at, last) = (part.ends[1], Some(i));
        way.push(part);
    }
    Ok((at == to).then_some(way))
}

/// Whether the closed `c` runs along `part` the way the walk does.
fn along(work: &mut Work<'_, '_>, part: &Part, c: &Curve) -> Result<Option<bool>, LocalError> {
    let edge = work
        .body
        .edge(part.edge)
        .ok_or_else(|| absent(part.edge.into()))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let mid = interval.mid();
    let foot = work.foot_on(c, curve.point(mid))?.foot().at;
    let [a, b] = [(curve, mid), (c, foot)].map(|(c, t)| c.jet::<1>(t, Approach::Above).d[0]);
    Ok(Some((a.dot(b) > 0.) == (edge.ends()[0] == part.ends[0])))
}

/// The six runs from the top on, where the cycle goes top, recess, top,
/// end, side, end over five faces, each run but the recess's is one
/// bound, and neither the top nor the recess changes its loop.
// perf: the runs stay where they are; only the recess's can be long, a `step` for each bound.
fn fitting(
    runs: &[Run],
    mut step: impl FnMut() -> Result<(), LocalError>,
) -> Result<Option<[&Run; 6]>, LocalError> {
    let [a, b, c, d, e, f] = runs else {
        return Ok(None);
    };
    let mut rr = [a, b, c, d, e, f];
    let twice = |(x, y): (&&Run, &&Run)| x.face == y.face;
    let Some(i) = rr.iter().zip(rr.iter().cycle().skip(2)).position(twice) else {
        return Ok(None);
    };
    rr.rotate_left(i);
    if rr.iter().map(|r| r.face).collect::<BTreeSet<_>>().len() != 5 {
        return Ok(None);
    }
    let [first, cut, second, rest @ ..] = &rr;
    let ([a], [b, others @ ..], [d]) = (
        first.bounds.as_slice(),
        cut.bounds.as_slice(),
        second.bounds.as_slice(),
    ) else {
        return Ok(None);
    };
    if a.lp != d.lp || rest.iter().any(|r| r.bounds.len() != 1) {
        return Ok(None);
    }
    for x in others {
        step()?;
        if x.lp != b.lp {
            return Ok(None);
        }
    }
    Ok(Some(rr))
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
    if convex(round, cylinder.sense()) != Some(true) || round.loops().len() != 1 {
        return Ok(None);
    }
    let Some(rr) = fitting(runs, || step(work.budget, work.stop))? else {
        return Ok(None);
    };
    let [first, cut, second, cap, side, other] = rr;
    let ([a], [b, ..], [d], [line], [_], [_]) = (
        first.bounds.as_slice(),
        cut.bounds.as_slice(),
        second.bounds.as_slice(),
        side.bounds.as_slice(),
        cap.bounds.as_slice(),
        other.bounds.as_slice(),
    ) else {
        return Ok(None);
    };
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
    // the rim's record is read off every use
    for _ in ring.uses() {
        step(work.budget, work.stop)?;
    }
    if !inside(
        body,
        ring.surface(),
        top,
        [side, cap, other],
        (
            ring.rim_accuracy().map_or(0., |x| x.length().mm()),
            work.res.zone().mm(),
        ),
    ) || !poles_stand(work, ring, top)?
    {
        return Ok(None);
    }
    let lp = nth(&wall.record().loops, a.lp)?;
    let ends = [a.to, d.from];
    let Some(parts) = left(work, &lp.uses, cut.face, ends)? else {
        return Ok(None);
    };
    if !outer_loop(body, *a)? {
        return Ok(None);
    }
    // The joints round the rim: across the gap, then back over the parts
    // that are left. A closed edge's own start in the gap goes.
    let mut joints = Vec::new();
    let [Some(mut start), Some(stop)] = [
        joint(work, cut.face, a.to, 3)?,
        joint(work, cut.face, d.from, 3)?,
    ] else {
        return Ok(None);
    };
    start.pos = Some(b.pos);
    let mut plain = None;
    if start.seam.is_some() {
        joints.push(start);
    } else {
        plain = Some(start);
    }
    for w in cut.bounds.windows(2) {
        let [x, next] = w else { continue };
        let Some(mut j) = joint(work, cut.face, x.to, 2)? else {
            return Ok(None);
        };
        let Some(seam) = j.seam else { continue };
        let Some(up) = run_up(body, seam, x.to, top, work.tol)? else {
            return Ok(None);
        };
        (j.at, j.in_gap, j.pos) = (up, true, Some(next.pos));
        joints.push(j);
    }
    if stop.seam.is_some() {
        joints.push(stop);
    }
    // the first `across` of them close the gap between them
    let across = joints.len();
    for x in parts.iter().rev().take(parts.len() - 1) {
        let Some(j) = joint(work, cut.face, x.ends[0], 2)? else {
            return Ok(None);
        };
        joints.push(j);
    }
    // no seam on the rim and no start: it starts at the gap's own
    let alone = joints.is_empty();
    if let Some(start) = plain.filter(|_| alone) {
        joints.push(start);
    }
    let across = if alone { 1 } else { across };
    // The gap's ends go to the joint next to each: over the gap where one
    // is there, else over the part beyond, and the two outer parts of
    // the rim become one.
    let one = across == 0;
    let (near, far) = if one {
        let beyond = nth(&joints, joints.len() - 1)?;
        (beyond, beyond)
    } else {
        (nth(&joints, 0)?, nth(&joints, across - 1)?)
    };
    let (near, far) = (near.vertex, far.vertex);
    let kept = parts.get(usize::from(one)..).unwrap_or_default();
    let spent = if one { parts.first().copied() } else { None };
    let mut places = BTreeMap::new();
    for j in &joints {
        step(work.budget, work.stop)?;
        places.insert(j.vertex, j.at);
    }
    for (v, to) in [(a.to, near), (d.from, far)] {
        if let Some(&at) = places.get(&to) {
            places.insert(v, at);
        }
    }

    let old: Vec<EdgeId> = parts.iter().map(|x| x.edge).collect();
    let p = nth(&joints, 0)?.at;
    let Some(fresh) = rim(work, &old, [first.face, cut.face], p)? else {
        return Ok(None);
    };
    let Some(back) = turned(&fresh) else {
        return Ok(None);
    };
    let Some(on) = along(work, nth(kept, 0)?, &fresh)? else {
        return Ok(None);
    };
    // as the walk runs, and against it
    let (walk, against) = if on { (fresh, back) } else { (back, fresh) };
    let mut changed = BTreeMap::new();
    for part in kept {
        step(work.budget, work.stop)?;
        let edge = body
            .edge(part.edge)
            .ok_or_else(|| absent(part.edge.into()))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let [Some(&from), Some(&to)] = edge.ends().map(|v| places.get(&v)) else {
            return Ok(None);
        };
        let c = if edge.ends()[0] == part.ends[0] {
            &walk
        } else {
            &against
        };
        let Some((c, span)) = piece(work, c, [from, to], p)? else {
            return Ok(None);
        };
        // the part itself is in its piece, so the joints are in order
        let t = work.foot_on(&c, curve.point(interval.mid()))?.foot().at;
        let t = c
            .domain()
            .period()
            .map_or(t, |per| from_on(t, span.min(), per));
        if !(t > span.min() && t < span.max()) {
            return Ok(None);
        }
        changed.insert(part.edge, (c, span));
    }
    let mut added = Vec::new();
    for w in joints.get(..across).unwrap_or_default().windows(2) {
        let [from, to] = w else { continue };
        let Some((c, span)) = piece(work, &against, [from.at, to.at], p)? else {
            return Ok(None);
        };
        let pos = from.pos.ok_or(LocalDefect::Boundary)?;
        added.push((pos, (c, span, [from.vertex, to.vertex])));
    }
    let raised = || joints.iter().filter(|j| j.in_gap);
    let moved: BTreeMap<_, _> = raised().map(|j| (j.vertex, j.at)).collect();
    let mut seams = Vec::new();
    for id in raised().filter_map(|j| j.seam).collect::<BTreeSet<_>>() {
        let edge = body.edge(id).ok_or_else(|| absent(id.into()))?;
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return Ok(None);
        };
        seams.push((id, curve.clone()));
    }
    let Some(run) = extend(work, &seams, &moved, &*plan)? else {
        return Ok(None);
    };
    changed.extend(run);

    // one bound each
    let outside = [second, cap, side, other].map(Run::clone).to_vec();
    let result = collapse_runs(
        work,
        faces,
        (outside, false, None),
        given,
        &BTreeSet::new(),
        plan,
    )?;
    plan.spokes.extend(changed);
    plan.points.extend(moved);
    for (v, to) in [(a.to, near), (d.from, far)] {
        if v != to {
            plan.merges.insert(v, to);
        }
    }
    // The new loop in the top: the parts as the walk runs, then back
    // over the gap.
    let flip = out_reversed(body, first.face)?;
    let mut uses = Vec::with_capacity(kept.len() + added.len());
    for part in kept {
        let sense = nth(&lp.uses, part.pos)?.sense;
        let sense = if flip { sense.reversed() } else { sense };
        uses.push((Ins::Old(part.edge), sense));
    }
    let base = plan.edges.len();
    uses.extend(
        (0..added.len())
            .rev()
            .map(|i| (Ins::New(base + i), Sense::Reversed)),
    );
    let top_edit = plan.edits.entry((first.face, a.lp)).or_default();
    top_edit.out.extend(parts.iter().map(|x| x.pos));
    top_edit.out.insert(a.pos);
    let cut_edit = plan.edits.entry((cut.face, b.lp)).or_default();
    cut_edit.out.extend(cut.bounds.iter().map(|x| x.pos));
    for (i, (pos, edge)) in added.into_iter().enumerate() {
        plan.edges.push(edge);
        cut_edit
            .new
            .entry(pos)
            .or_default()
            .push((Ins::New(base + i), Sense::Forward));
    }
    // one of the rim's outer parts goes from the recess's loop too
    if let Some(gone) = spent {
        plan.unused.insert(gone.edge);
        for (i, x) in nth(&ring.record().loops, b.lp)?.uses.iter().enumerate() {
            step(work.budget, work.stop)?;
            if x.edge == gone.edge {
                cut_edit.out.insert(i);
            }
        }
    }
    plan.loops.push(NewLoop {
        face: first.face,
        first: false,
        uses,
    });
    plan.touched.insert(cut.face);
    plan.apart.insert(first.face, None);
    Ok(Some(result))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::super::Bound;
    use super::*;

    /// A rim of `n` parts from vertex 0 to vertex `n`, every third one
    /// stored the other way.
    fn split(n: u32) -> (Vec<Part>, [VertexId; 2]) {
        let part = |i: u32| {
            let mut ends = [i, i + 1].map(VertexId::from_raw);
            if i % 3 == 1 {
                ends.reverse();
            }
            Part {
                pos: i as usize,
                edge: EdgeId::from_raw(i),
                ends,
            }
        };
        ((0..n).map(part).collect(), [0, n].map(VertexId::from_raw))
    }

    fn walked(parts: &[Part], ends: [VertexId; 2]) -> (Option<Vec<Part>>, u64) {
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let way = in_order(parts, ends, || step(&mut budget, &stop)).unwrap();
        (way, budget.used())
    }

    #[test]
    fn a_long_split_rim_is_walked_once_in_either_order() {
        for n in [1, 64, 1024, 4096] {
            let (parts, ends) = split(n);
            let back: Vec<_> = parts.iter().rev().copied().collect();
            for given in [&parts, &back] {
                let (way, work) = walked(given, ends);
                let way = way.unwrap();
                assert!(way.iter().map(|x| x.pos).eq(0..n as usize));
                for (x, i) in way.iter().zip(0..) {
                    assert_eq!(x.ends, [i, i + 1].map(VertexId::from_raw));
                }
                assert_eq!(work, 2 * u64::from(n));
            }
            // from the far end too
            let (way, _) = walked(&parts, [ends[1], ends[0]]);
            assert!(way.unwrap().iter().map(|x| x.pos).eq((0..n as usize).rev()));
        }
    }

    #[test]
    fn parts_that_are_no_one_way_between_the_breaks_are_none() {
        let (parts, ends) = split(9);
        let v = VertexId::from_raw;
        let with = |ends: [u32; 2]| {
            let mut all = parts.clone();
            all.push(Part {
                pos: 9,
                edge: EdgeId::from_raw(9),
                ends: ends.map(v),
            });
            all
        };
        // a gap, a wrong end, a part beside the way, a fork, a full turn
        let gap: Vec<_> = parts.iter().filter(|x| x.pos != 4).copied().collect();
        assert!(walked(&gap, ends).0.is_none());
        assert!(walked(&parts, [v(0), v(8)]).0.is_none());
        assert!(walked(&with([20, 21]), ends).0.is_none());
        assert!(walked(&with([4, 20]), ends).0.is_none());
        assert!(walked(&with([9, 0]), ends).0.is_none());
        assert!(walked(&with([9, 0]), [v(0), v(0)]).0.is_none());
        assert!(walked(&[], ends).0.is_none());
    }

    #[test]
    fn a_ring_of_parts_and_one_beside_it_are_no_way() {
        let v = VertexId::from_raw;
        for n in [3, 64, 4096] {
            // n parts round a ring through both breaks, and one apart
            let part = |i: u32, ends: [u32; 2]| Part {
                pos: i as usize,
                edge: EdgeId::from_raw(i),
                ends: ends.map(v),
            };
            let mut parts: Vec<_> = (0..n).map(|i| part(i, [i, (i + 1) % n])).collect();
            parts.push(part(n, [n + 5, n + 6]));
            let back: Vec<_> = parts.iter().rev().copied().collect();
            for given in [&parts, &back] {
                for ends in [[0, 1], [1, 0], [0, n - 1], [0, n / 2]] {
                    let (way, work) = walked(given, ends.map(v));
                    assert!(way.is_none(), "{n} {ends:?}");
                    assert_eq!(work, u64::from(n) + 1);
                }
            }
        }
    }

    /// Runs on the faces A B A C D E, `n` bounds in the recess's, the
    /// one at `odd` on another loop.
    fn cycle(n: usize, odd: Option<usize>) -> Vec<Run> {
        [(0, 1), (1, n), (0, 1), (2, 1), (3, 1), (4, 1)]
            .map(|(f, n)| {
                let (face, v) = (FaceId::from_raw(f), VertexId::from_raw(0));
                let bound = |pos| Bound {
                    face,
                    lp: usize::from(f == 1 && odd == Some(pos)),
                    pos,
                    sense: Sense::Forward,
                    from: v,
                    to: v,
                };
                Run {
                    face,
                    bounds: (0..n).map(bound).collect(),
                    junction: v,
                }
            })
            .to_vec()
    }

    #[test]
    fn a_long_cut_is_read_on_the_budget_and_the_stop() {
        const N: usize = 4096;
        let read = |runs: &[Run], grant, stop_at| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let mut steps = 0;
            let end = fitting(runs, || {
                steps += 1;
                if steps == stop_at {
                    stop.set();
                }
                step(&mut budget, &stop)
            })
            .map(|x| x.is_some());
            (end, budget.used())
        };
        // the loop changes at the last bound but one: N - 2 steps tell
        let late = cycle(N, Some(N - 2));
        let need = N as u64 - 2;
        assert!(matches!(read(&late, need, 0), (Ok(false), used) if used == need));
        let (short, _) = read(&late, need - 1, 0);
        assert!(matches!(&short, Err(e) if e.spent()));
        assert!(!matches!(short, Err(LocalError::Stopped)));
        for at in [1, 2000, need] {
            let (end, used) = read(&late, need, at);
            assert!(matches!(end, Err(LocalError::Stopped)), "{at}");
            assert_eq!(used, at - 1);
        }
        // one loop, from whichever run the cycle starts
        let mut whole = cycle(N, None);
        for _ in 0..6 {
            whole.rotate_left(1);
            let got = fitting(&whole, || Ok(())).unwrap().unwrap();
            assert_eq!(got.map(|r| r.face.raw()), [0, 1, 0, 2, 3, 4]);
        }
        // a long run anywhere else is turned away by its length, unread
        for i in [0, 2, 3, 4, 5] {
            let mut runs = cycle(N, Some(N - 2));
            let long = runs[1].bounds.clone();
            runs[i].bounds = long;
            assert!(matches!(read(&runs, 0, 0), (Ok(false), 0)), "{i}");
        }
    }

    #[test]
    fn a_short_grant_and_a_stop_end_the_walk() {
        let (parts, ends) = split(64);
        let clear = Stop::new();
        // 64 steps index the parts, 64 more take them
        for grant in [0, 63, 64, 127, 128] {
            let mut budget = Budget::new(grant);
            let end = in_order(&parts, ends, || step(&mut budget, &clear));
            if grant < 128 {
                assert!(matches!(&end, Err(e) if e.spent()), "{grant}");
                assert!(!matches!(end, Err(LocalError::Stopped)), "{grant}");
            } else {
                assert!(end.unwrap().is_some());
            }
        }
        for at in [1, 40, 65, 100] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut steps = 0;
            let end = in_order(&parts, ends, || {
                steps += 1;
                if steps == at {
                    stop.set();
                }
                step(&mut budget, &stop)
            });
            assert!(matches!(end, Err(LocalError::Stopped)), "{at}");
            assert_eq!(budget.used(), at - 1);
        }
    }
}
