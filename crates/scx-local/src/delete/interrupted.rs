// Written for solidcorex. Apache-2.0.
//! Part of a circular rim is missing. The cap meets one support, which
//! may have been stored as several patches. Keep the standing rim and
//! intersect the dividers with the cap. A standing arc lies on *all*
//! of the wall patches' supports and has no isolated hit with them.

use super::mouths::lines_apart;
use super::{
    BTreeMap, BTreeSet, Curve, EdgeId, EdgeShape, FaceId, Held, Ins, Ivl, LocalError, Plan, Point3,
    Reach, Run, Sense, Surface, Vec3, VertexId, Work, absent, bound_use, extend, nth, parallel,
    put_run, same_surface, shared_ok, span_of,
};
use core::f64::consts::{PI, TAU};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::tol::{least_apart_along, rounding_along};
use std::collections::btree_map::Entry;

/// The closure, or `None` where the gap is not such a rim. A refusal met on the way is `None`
/// too: `plan` is written only once the rim is complete, and another closure may still take the
/// gap. A stop, a spent budget and a defect go out as they are.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    match closed(work, faces, runs, plan) {
        Err(LocalError::Refused(_) | LocalError::Unsupported(_)) => Ok(None),
        done => done,
    }
}

fn closed(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    if runs.len() < 3 {
        return Ok(None);
    }

    // A gap whose first run is flat pays nothing here.
    let mut i = 0;
    let (cap, p) = loop {
        let Some(r) = runs.get(i) else {
            return Ok(None);
        };
        if let Surface::Plane(p) = work.surface_of(r.face)? {
            break (r, *p);
        }
        pay(work)?;
        i += 1;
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
    let mut boxes = Boxes::new();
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
            if !one_wall(work, &mut boxes, f, r.face)? {
                return Ok(None);
            }
        } else {
            side = Some(r.face);
        }
        for b in &r.bounds {
            pay(work)?;
            if b.from != tip {
                return Ok(None);
            }
            let v = body.vertex(tip).ok_or_else(|| absent(tip.into()))?;
            let [one, more] = standing_at(work, faces, tip)?;
            if let Some(id) = one {
                let e = body.edge(id).ok_or_else(|| absent(id.into()))?;
                if more.is_some() || e.fins().len() != 2 || !shared_ok(body, plan, id, tip)? {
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
    if !matches!(standing_at(work, faces, tip)?, [Some(_), None]) {
        return Ok(None);
    }
    let Curve::Circle(c) = &circle else {
        return Ok(None);
    };
    let radius = c.radius().mm();
    walls.push(Run {
        face: f,
        bounds: current,
        junction: tip,
    });
    let lp = nth(&cap.bounds, 0)?.lp;
    let mut taken = BTreeSet::new();
    for (i, b) in cap.bounds.iter().enumerate() {
        pay(work)?;
        if b.lp != lp || (i > 0 && standing_at(work, faces, b.from)?[0].is_some()) {
            return Ok(None);
        }
        taken.insert(b.pos);
    }
    let rest = standing(work, (cap.face, lp, &taken), f, c, (plan, &mut boxes))?;
    let Some((len, along)) = rest else {
        return Ok(None);
    };
    let Some(trimmed) = extend(work, &spokes, &moved, &*plan)? else {
        return Ok(None);
    };
    let mut edges: Vec<Option<(Curve, super::Extent1d, [VertexId; 2])>> = Vec::new();
    let mut a = cap.junction;
    let mut q = body.vertex(a).ok_or_else(|| absent(a.into()))?.point();
    let mut turn = len;
    let short = work.res.zone().mm();
    let mut merges = BTreeMap::new();
    for (i, wall) in walls.iter().enumerate() {
        let b = wall.junction;
        let to = moved.get(&b).copied().unwrap_or_else(|| end.point());
        // A divider can already line up with the end of the rim.
        // Move only its lower vertex and leave no arc shorter than an
        // edge may be, read as the body reads it: along the curve.
        let ivl = span_of(work, &circle, q, to)?;
        let arc = ivl.map_or(f64::INFINITY, |i| i.length() * radius);
        if q.distance(to) < short || arc < short {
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
        let Some(ivl) = ivl else {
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
    if !once_round(turn, period, radius, work.tol) {
        return Ok(None);
    }
    let start = body
        .vertex(cap.junction)
        .ok_or_else(|| absent(cap.junction.into()))?
        .point();
    let beside = match Missing::new(c, [start, end.point()], turn - len, work.tol) {
        Some(m) => m.clear(work, &walls, along)?,
        None => BTreeSet::new(),
    };
    for &f in faces {
        pay_box(work, f)?;
    }
    // The new arcs alone, not the whole circle: every ruling of the
    // new wall runs from one of them to an edge of the deleted faces,
    // and the new part of the cap lies between them and such edges.
    let mut patch = super::gap_box(body, work.held, *nth(faces, 0)?)?;
    for (curve, ivl, _) in edges.iter().flatten() {
        patch = patch.union(work.held.curve(curve, ivl.min(), ivl.max())?);
    }
    for (id, (curve, ivl)) in &trimmed {
        let prior = super::taken_before(plan, *id, curve);
        if let Some(part) = super::spoke_growth(body, work.held, *id, curve, *ivl, prior)? {
            patch = patch.union(part);
        }
    }
    for &f in faces.iter().skip(1) {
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
    plan.beside = beside;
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
    axis: Frame,
    mut lo: f64,
) -> Result<Option<super::mouths::Core>, LocalError> {
    let zone = work.res.zone().mm();
    let apart = |b: &super::Extent3d, o: Point3| {
        let x = (b.x_min() - o.x).max(o.x - b.x_max()).max(0.);
        let y = (b.y_min() - o.y).max(o.y - b.y_max()).max(0.);
        fmath::hypot(x, y)
    };
    let axis_point = work
        .held
        .hull([axis.origin()])
        .ok_or(super::LocalDefect::NoBox)?;
    let radial = Held::along([axis.x().as_vec(), axis.y().as_vec(), axis.z().as_vec()]);
    let o = radial.point(axis.origin());
    // What the turn into a frame of its own can hide of a distance read in a box there.
    let drift = |own: &Held, b: &super::Extent3d| {
        let size = |p: Point3| p.x.abs() + p.y.abs() + p.z.abs();
        own.drift(4.0 * (size(b.min()) + size(b.max()) + size(axis.origin())))
    };
    for &id in faces {
        let face = work.body.face(id).ok_or_else(|| absent(id.into()))?;
        pay_box(work, id)?;
        let r = match face.surface() {
            // The least it can be for any distance of the axes that the numbers allow.
            Surface::Cylinder(c) if parallel(c.frame(), &axis) => {
                let far = lines_apart(c.frame().origin(), axis.origin(), axis.z().as_vec());
                (far - Ivl::from(c.radius().mm())).mig()
            }
            Surface::Plane(p) if parallel(p.frame(), &axis) => {
                if !super::outside_trim(work, id, work.held, &axis_point)?
                    || face.uses().any(|u| {
                        let e = u.edge();
                        if e.fins().len() != 2 {
                            return true;
                        }
                        let Some(f) = e.fins().find(|f| f.face != id) else {
                            return true;
                        };
                        work.body.face(f.face).is_none_or(
                        |f| matches!(f.surface(), Surface::Plane(p) if parallel(p.frame(), &axis)),
                    )
                    })
                {
                    return Ok(None);
                }
                continue;
            }
            // On the axis its radius is least at one end of its heights.
            Surface::Cone(c) if super::on_axis(&axis, c.frame()).is_some() => {
                let own = Held::along([
                    c.frame().x().as_vec(),
                    c.frame().y().as_vec(),
                    c.frame().z().as_vec(),
                ]);
                let Some(b) = own.face(face, zone) else {
                    return Ok(None);
                };
                let foot = own.point(c.frame().origin()).z;
                let at = |z: f64| c.radius().mm() + c.slope_along_z() * (z - foot);
                at(b.z_min()).min(at(b.z_max())) - (1.0 + c.slope_along_z().abs()) * drift(&own, &b)
            }
            Surface::Torus(t) if super::on_axis(&axis, t.frame()).is_some() => {
                (Ivl::from(t.major().mm()) - Ivl::from(t.minor().mm())).lo
            }
            // An end of the cut is a plane along the axis: its box is tight along the plane, not
            // along the axis's own x and y.
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                let z = axis.z().as_vec();
                let Some(x) = n.cross(z).normalized().map(scx_num::math::UnitVec3::as_vec) else {
                    return Ok(None);
                };
                let own = Held::along([x, z.cross(x), z]);
                let Some(b) = own.face(face, zone) else {
                    return Ok(None);
                };
                apart(&b, own.point(axis.origin())) - drift(&own, &b)
            }
            _ => {
                let Some(b) = radial.face(face, zone) else {
                    return Ok(None);
                };
                apart(&b, o) - drift(&radial, &b)
            }
        };
        let loose = face.rim_accuracy().map_or(0., |a| a.length().mm());
        lo = lo.min((Ivl::from(r) - Ivl::from(loose)).lo);
        // (`!(..)`: no number is no radius)
        if !(r > work.tol && lo > work.tol) {
            return Ok(None);
        }
    }
    Ok(Some(super::mouths::Core::cylinder(&axis, lo)))
}

/// Pays a unit for the next edge or use of a walk and asks whether to stop, before it is read: a
/// spent budget is passed by no more than the unit that ran out.
pub(super) fn pay(work: &mut Work<'_, '_>) -> Result<(), LocalError> {
    #[cfg(test)]
    {
        use super::slide::tests::{Step, enter};
        if enter(work.stop, Step::Paid(work.budget.used())).is_some() {
            work.stop.set();
        }
    }
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    work.budget
        .charge(1)
        .map_err(super::CurveError::Exhausted)?;
    Ok(())
}

/// Pays for the control points of a curve that has any, before all of them are read at once.
fn pay_curve(work: &mut Work<'_, '_>, shape: &EdgeShape) -> Result<(), LocalError> {
    if let EdgeShape::Curve {
        curve: Curve::Nurbs(n),
        ..
    } = shape
    {
        for _ in n.points() {
            pay(work)?;
        }
    }
    Ok(())
}

/// Pays for what a box of the face `f` made for the heal reads: each use, its edge's control
/// points and those of the face's own surface.
pub(super) fn pay_box(work: &mut Work<'_, '_>, f: FaceId) -> Result<(), LocalError> {
    let face = work.body.face(f).ok_or_else(|| absent(f.into()))?;
    pay_face(work, face)
}

/// [`pay_box`] of `face`, which may be of another body than the one `work` is on.
pub(super) fn pay_face(
    work: &mut Work<'_, '_>,
    face: scx_brep::Face<'_>,
) -> Result<(), LocalError> {
    for u in face.uses() {
        pay(work)?;
        pay_curve(work, u.edge().shape())?;
    }
    if let Surface::Nurbs(n) = face.surface() {
        for _ in n.points().points() {
            pay(work)?;
        }
    }
    Ok(())
}

/// The boxes of the conical wall patches a closure compares, each read once.
type Boxes = BTreeMap<FaceId, Option<super::Extent3d>>;

/// [`super::one_surface`] of two patches of a wall. The box of a cone's patch is asked for in a
/// walk of its uses, which are paid for.
fn one_wall(
    work: &mut Work<'_, '_>,
    boxes: &mut Boxes,
    a: FaceId,
    b: FaceId,
) -> Result<bool, LocalError> {
    let body = work.body;
    let face = |f: FaceId| body.face(f).ok_or_else(|| absent(f.into()));
    let (sa, sb) = (face(a)?.surface(), face(b)?.surface());
    let mut of = [None; 2];
    if matches!((sa, sb), (Surface::Cone(_), Surface::Cone(_))) {
        for (f, b) in [a, b].into_iter().zip(&mut of) {
            *b = match boxes.entry(f) {
                Entry::Occupied(known) => *known.get(),
                Entry::Vacant(new) => {
                    for _ in face(f)?.uses() {
                        pay(work)?;
                    }
                    *new.insert(face(f)?.bounding_box())
                }
            };
        }
    }
    Ok(same_surface(sa, sb, work.tol, || Some([of[0]?, of[1]?])))
}

/// The edges at `v` that stand when the faces `gone`, in order, go: the first two of them. An edge
/// of the star is a unit, and so is each of its fins after the second.
fn standing_at(
    work: &mut Work<'_, '_>,
    gone: &[FaceId],
    v: VertexId,
) -> Result<[Option<EdgeId>; 2], LocalError> {
    // (a deletion's faces come out of a map by their ids)
    debug_assert!(gone.is_sorted());
    let body = work.body;
    let mut found = [None; 2];
    for e in body.vertex(v).ok_or_else(|| absent(v.into()))?.edges() {
        pay(work)?;
        let mut goes = false;
        for (i, f) in e.fins().enumerate() {
            if i > 1 {
                pay(work)?;
            }
            goes |= gone.binary_search(&f.face).is_ok();
            if goes {
                break;
            }
        }
        if goes {
            continue;
        }
        if found[0].is_some() {
            found[1] = Some(e.id());
            break;
        }
        found[0] = Some(e.id());
    }
    Ok(found)
}

/// The part of a rim that is missing, seen from its axis: the angles from `x` round to `sweep`.
///
/// **Why a patch clear of it is not in the fill's way.** The patch lies on the wall's surface and
/// ends on the part of the rim that stands. Where none of its edges enters these angles by more
/// than `give`, the middle of them holds no edge of it: the patch has all of that strip of the
/// wall, however far out, or nothing, and a face has bounds. The new part of the wall lies
/// within the same angles where the edges of the gap do, which is asked too, and the new part of
/// the cap touches the wall's surface along the new arcs alone. So what the two can share is
/// `give` wide at the ends. That it ends on a standing arc says nothing by itself: a sheet's
/// patch can go on over the cap and come down through the missing arc.
struct Missing {
    centre: Point3,
    axes: [Vec3; 3],
    radius: f64,
    sweep: f64,
    give: f64,
    /// What the numbers of the two ends can hide of the angles.
    doubt: f64,
}

/// What an edge or a face takes of the angles about the axis: the middle, half of the width, and
/// how far out its farthest point is.
type Span = (f64, f64, f64);

/// What a few sums of angles under a few turns are rounded by, and [`TAU`] stands off a turn.
const SUMS: f64 = 32.0 * f64::EPSILON;

/// The size of the numbers a point is made of.
fn size(p: Point3) -> f64 {
    p.x.abs() + p.y.abs() + p.z.abs()
}

/// `t` less the whole turns nearest to it.
fn wrapped(t: f64) -> f64 {
    t - TAU * (t / TAU).round()
}

impl Missing {
    /// The angles of the circle `c` from the first of `ends` on over `sweep` to the second.
    fn new(c: &scx_curve::Circle, ends: [Point3; 2], sweep: f64, tol: f64) -> Option<Self> {
        let (centre, z) = (c.frame().origin(), direction(c));
        let d = ends[0] - centre;
        let x = (d - z * d.dot(z)).normalized()?.as_vec();
        let radius = c.radius().mm();
        let mut out = Self {
            centre,
            axes: [x, z.cross(x), z],
            radius,
            sweep,
            give: tol.min(0.25 * sweep * radius),
            doubt: 0.0,
        };
        // The sweep is a sum of arcs; where the second end stands is what counts.
        let (first, second) = (out.point(ends[0], 0.0)?, out.point(ends[1], 0.0)?);
        let miss = wrapped(second.0 - sweep);
        out.sweep += miss;
        out.doubt = first.1 + second.1 + SUMS;
        let is = miss.abs() * second.2 <= out.give && out.doubt * radius <= out.give;
        (is && out.sweep > 0.0 && out.sweep < TAU).then_some(out)
    }

    /// The angle of `p`, with what its numbers and those of the axis can hide of it. `made`: the
    /// size of the numbers `p` itself was reckoned from, 0 for a stored point.
    fn point(&self, p: Point3, made: f64) -> Option<Span> {
        let d = p - self.centre;
        let (x, y) = (d.dot(self.axes[0]), d.dot(self.axes[1]));
        let far = fmath::hypot(x, y);
        let off = 32.0 * f64::EPSILON * (size(p) + size(self.centre) + made);
        (off < 0.25 * far).then(|| (fmath::atan2(y, x), 2.0 * off / far, far))
    }

    /// The least span over `parts`, which lie less than half a turn from the first.
    fn over(parts: impl IntoIterator<Item = Option<Span>>) -> Option<Span> {
        let (mut lo, mut hi, mut far) = (0.0_f64, 0.0_f64, 0.0_f64);
        let mut from = None;
        for p in parts {
            let (at, half, out) = p?;
            let from = *from.get_or_insert(at);
            let t = wrapped(at - from);
            lo = lo.min(t - half);
            hi = hi.max(t + half);
            far = far.max(out);
        }
        Some((from? + 0.5 * (lo + hi), 0.5 * (hi - lo), far))
    }

    /// What an edge that lies within `loose` of its curve takes of the angles, or `None` where
    /// that is not read: a line and an arc about the axis by their ends, another curve by its box.
    fn edge(&self, shape: &EdgeShape, loose: f64) -> Option<Span> {
        let EdgeShape::Curve { curve, interval } = shape else {
            return None;
        };
        let (at, half, far, near) = match curve {
            Curve::Line(l) => {
                let way = l.direction().length();
                let end =
                    |t: f64| self.point(curve.point(t), size(l.origin()) + 2.0 * (t * way).abs());
                let [a, b] = [interval.min(), interval.max()].map(end);
                let near = a?.2.min(b?.2);
                let (at, half, far) = Self::over([a, b])?;
                // (between its ends a line comes nearer to the axis than either)
                (at, half, far, near * fmath::cos(half.min(PI)))
            }
            // An arc off the axis, or tilted, by a little: each point within `off` of the arc on
            // the axis that has its parameters.
            Curve::Circle(c) if self.off(c) <= 0.25 * c.radius().mm() => {
                let r = c.radius().mm();
                // How far each end stands from the middle as it is stored: far out in the
                // parameter that is rounded, and half the length reaches neither end for sure.
                let mid = Ivl::from(interval.mid());
                let down = (mid - Ivl::from(interval.min())).hi;
                let up = (Ivl::from(interval.max()) - mid).hi;
                let middle = curve.point(mid.lo);
                let (at, half, _) = self.point(middle, size(c.frame().origin()) + r)?;
                let way = if direction(c).dot(self.axes[2]) > 0.0 {
                    0.5
                } else {
                    -0.5
                };
                let off = 4.0 * self.off(c) / r;
                (at + way * (up - down), 0.5 * (up + down) + half + off, r, r)
            }
            _ => {
                let own = Held::along(self.axes);
                let b = own.curve(curve, interval.min(), interval.max()).ok()?;
                let o = own.point(self.centre);
                let out = |lo: f64, hi: f64, o: f64| (lo - o).max(o - hi).max(0.0);
                let near = fmath::hypot(
                    out(b.x_min(), b.x_max(), o.x),
                    out(b.y_min(), b.y_max(), o.y),
                );
                let corner = |x: f64, y: f64| {
                    let (x, y) = (x - o.x, y - o.y);
                    Some((fmath::atan2(y, x), 0.0, fmath::hypot(x, y)))
                };
                let reach = 4.0 * (size(b.min()) + size(b.max()) + size(o) + size(self.centre));
                let drift = own.drift(reach);
                if drift.partial_cmp(&(0.25 * near)) != Some(std::cmp::Ordering::Less) {
                    return None;
                }
                let (at, half, far) = Self::over([
                    corner(b.x_min(), b.y_min()),
                    corner(b.x_max(), b.y_min()),
                    corner(b.x_max(), b.y_max()),
                    corner(b.x_min(), b.y_max()),
                ])?;
                (at, half + 2.0 * drift / near, far, near)
            }
        };
        let half = half + 2.0 * loose / near + SUMS;
        (loose < 0.25 * near && half < PI).then_some((at, half, far))
    }

    /// How far a point of `c` can lie from the arc about the axis that has its parameters.
    fn off(&self, c: &scx_curve::Circle) -> f64 {
        let (own, z) = (direction(c), self.axes[2]);
        let lean = if own.dot(z) > 0.0 { own - z } else { own + z };
        lines_apart(c.frame().origin(), self.centre, z).hi + lean.length() * c.radius().mm()
    }

    /// How far `s` stands from the middle of the missing angles, less half of their width.
    fn past(&self, s: Span) -> f64 {
        wrapped(s.0 - 0.5 * self.sweep).abs() - 0.5 * self.sweep
    }

    /// Whether `s` keeps out of the missing angles, but for their ends.
    fn misses(&self, s: Span) -> bool {
        (self.past(s) - s.1 - self.doubt) * s.2.max(self.radius) >= -self.give
    }

    /// Whether `s` lies within them.
    fn holds(&self, s: Span) -> bool {
        (self.past(s) + s.1 + self.doubt) * s.2.max(self.radius) <= self.give
    }

    /// [`Self::edge`] of the edge `u` uses, which lies within its own records and those of its ends
    /// of its curve: a unit for it, and one for each control point before a curve is boxed.
    fn used(
        &self,
        work: &mut Work<'_, '_>,
        u: &scx_brep::EdgeUse,
    ) -> Result<Option<Span>, LocalError> {
        pay(work)?;
        let body = work.body;
        let e = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        let of = |r: Option<&scx_num::cert::Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
        let ends = of(e.start().accuracy()).max(of(e.end().accuracy()));
        let loose = of(u.bound.as_deref()).max(of(e.accuracy())).max(ends);
        self.paid(work, e.shape(), loose)
    }

    /// [`Self::edge`], its control points paid for.
    fn paid(
        &self,
        work: &mut Work<'_, '_>,
        shape: &EdgeShape,
        loose: f64,
    ) -> Result<Option<Span>, LocalError> {
        pay_curve(work, shape)?;
        #[cfg(test)]
        tests::read(work.stop);
        Ok(self.edge(shape, loose))
    }

    /// Those of the patches `along` the standing rim that keep out of the missing angles whole,
    /// every edge of theirs; none where the gap in the `walls` is not within the angles.
    fn clear(
        &self,
        work: &mut Work<'_, '_>,
        walls: &[Run],
        mut along: BTreeSet<FaceId>,
    ) -> Result<BTreeSet<FaceId>, LocalError> {
        let body = work.body;
        // The gap's own neighbours are not asked for in any case.
        for r in walls {
            along.remove(&r.face);
        }
        let mut out = BTreeSet::new();
        if along.is_empty() {
            return Ok(out);
        }
        for b in walls.iter().flat_map(|r| &r.bounds) {
            let s = self.used(work, &bound_use(body, b)?)?;
            if !s.is_some_and(|s| self.holds(s)) {
                return Ok(out);
            }
        }
        'patches: for id in along {
            let face = body.face(id).ok_or_else(|| absent(id.into()))?;
            for u in face.uses() {
                let s = self.used(work, u.record())?;
                if !s.is_some_and(|s| self.misses(s)) {
                    continue 'patches;
                }
            }
            out.insert(id);
        }
        Ok(out)
    }
}

// The remaining arc can itself cross several wall partitions.
// Walk the complement of the cap run, whose places are `taken`, in
// its loop. It must follow
// one circle in the opposite direction to the replacement edges.
// Also the wall patches on that chain: [`Missing::clear`] tells which
// of them the fill cannot reach.
fn standing(
    work: &mut Work<'_, '_>,
    (cap, lp, taken): (FaceId, usize, &BTreeSet<usize>),
    side: FaceId,
    section: &scx_curve::Circle,
    (plan, boxes): (&Plan, &mut Boxes),
) -> Result<Option<(f64, BTreeSet<FaceId>)>, LocalError> {
    let body = work.body;
    let top = body.face(cap).ok_or_else(|| absent(cap.into()))?;
    let lp = nth(&top.record().loops, lp)?;
    let flip = super::out_reversed(body, cap)? || plan.sheet_turn.contains(&cap);
    let z = direction(section);
    let mut length = 0.;
    // Each face along the chain, and whether it is of the wall.
    let mut beside = BTreeMap::new();
    for (pos, u) in lp.uses.iter().enumerate() {
        pay(work)?;
        if taken.contains(&pos) {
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
        if e.fins().len() == 2 {
            let [a, b] = work.fins(u.edge)?;
            let wall = if a == cap { b } else { a };
            if let Entry::Vacant(new) = beside.entry(wall) {
                new.insert(one_wall(work, boxes, side, wall)?);
            }
        }
    }
    let beside = beside.into_iter().filter_map(|(f, on)| on.then_some(f));
    Ok(Some((length, beside.collect())))
}

/// Whether arcs of `turn` in all go once round a circle of `radius`, to `tol` along it: neither
/// a gap nor an overlap. A chain that runs round twice is no rim, though none of the first turn
/// is left over.
fn once_round(turn: f64, period: f64, radius: f64, tol: f64) -> bool {
    (turn - period).abs() * radius <= tol
}

fn direction(c: &scx_curve::Circle) -> Vec3 {
    let z = c.frame().z().as_vec();
    if c.sense() == Sense::Forward { z } else { -z }
}
// An open sheet has void on both sides. A hole cut with a Boolean
// can have its wall facing the same way as the tool. Orient the
// neighbours relative to the cap, walking across the removed faces.
// Only the reading and writing of the trims changes.
pub(super) fn orient(
    work: &mut Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    bounds: &mut [super::Bound],
) -> Result<Option<BTreeSet<FaceId>>, LocalError> {
    let body = work.body;
    let mut cap = None;
    let mut sides = BTreeSet::new();
    for b in bounds.iter() {
        pay(work)?;
        let f = body.face(b.face).ok_or_else(|| absent(b.face.into()))?;
        let [a, z] = f.record().sides;
        if a != z {
            return Ok(None);
        }
        match f.surface() {
            Surface::Plane(_) if cap.is_none() || cap == Some(b.face) => cap = Some(b.face),
            Surface::Cylinder(_) | Surface::Cone(_) => {
                sides.insert(b.face);
            }
            _ => return Ok(None),
        }
    }
    let Some(top) = cap.filter(|_| !sides.is_empty()) else {
        return Ok(None);
    };
    let mut flips = BTreeMap::from([(top, false)]);
    let mut pending = vec![top];
    while let Some(id) = pending.pop() {
        let flip = flips.get(&id) == Some(&true);
        for u in body.face(id).ok_or_else(|| absent(id.into()))?.uses() {
            pay(work)?;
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
                Some(s) if s != required => return Ok(None),
                Some(_) => (),
                None => pending.push(other.face),
            }
        }
    }
    if !sides.iter().all(|f| flips.contains_key(f)) || !gone.iter().all(|f| flips.contains_key(f)) {
        return Ok(None);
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
    Ok(Some(reversed))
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
    let mut boxes = Boxes::new();
    for b in cycles.iter().flatten() {
        pay(work)?;
        match work.surface_of(b.face)? {
            Surface::Plane(_) if cap.is_none() || cap == Some(b.face) => cap = Some(b.face),
            Surface::Cylinder(_) | Surface::Cone(_) => {
                if let Some(id) = side {
                    if walls.insert(b.face) && !one_wall(work, &mut boxes, id, b.face)? {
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
        // This piece's own spokes, not the whole plan's: a body can have many such cuts.
        for v in cycles.iter().flatten().map(|b| b.from) {
            let v = work.body.vertex(v).ok_or_else(|| absent(v.into()))?;
            for e in v.edges() {
                pay(work)?;
                if !plan.spokes.contains_key(&e.id()) || e.fins().len() != 2 {
                    continue;
                }
                let [a, b] = work.fins(e.id())?;
                if a != b && walls.contains(&a) && walls.contains(&b) {
                    plan.dividers.insert(e.id());
                }
            }
        }
    }
    if added.core.is_none() {
        let wall = match work.surface_of(id)? {
            Surface::Cylinder(c) => Some((*c.frame(), c.radius().mm())),
            _ => None,
        };
        if let Some((axis, radius)) = wall {
            added.core = core(work, faces, axis, radius)?;
        }
    }
    Ok(())
}

/// The circles of the edges of `cycle`, where they all lie on one: equal radii, and centres no
/// farther apart than the resolution. `None` for any other loop.
fn one_circle(
    work: &Work<'_, '_>,
    cycle: &[super::Bound],
) -> Result<Option<Vec<scx_curve::Circle>>, LocalError> {
    let mut found: Vec<scx_curve::Circle> = Vec::with_capacity(cycle.len());
    for (c, _) in super::bound_curves(work.body, cycle)? {
        let Curve::Circle(c) = c else {
            return Ok(None);
        };
        if let Some(first) = found.first()
            && (first.radius() != c.radius()
                || first.frame().origin().distance(c.frame().origin()) > work.res.zone().mm())
        {
            return Ok(None);
        }
        found.push(c);
    }
    Ok((!found.is_empty()).then_some(found))
}

/// Whether the circle `rim` goes round `lip`, both square to `n`, at least the resolution off it
/// everywhere.
///
/// What is wide enough by the numbers is, wherever it stands. Only a ring that comes out a little
/// under the resolution may be one of exactly that, rounded: by the two radii, and by the places of
/// the two centres as far as those part in the plane. How far out the ring stands along `n` counts for
/// neither, nor does how far out it stands at all where the centres are the same.
fn goes_round(
    res: super::Resolution,
    rim: &scx_curve::Circle,
    lip: &scx_curve::Circle,
    n: Vec3,
) -> bool {
    let (o, m) = (rim.frame().origin(), lip.frame().origin());
    let place = |p: Point3| super::exact(p - Point3::ORIGIN);
    let off = super::off_axis(place(m) - place(o), super::exact(n));
    let width = Ivl::from(rim.radius().mm()) - Ivl::from(lip.radius().mm()) - off;
    let zone = res.zone().mm();
    if width.lo >= zone {
        return true;
    }
    let radii = 2.0 * rounding_along(Vec3::X, [rim.radius().mm(), 0., 0.]).mm();
    // rounding explains no more than the centres part (and none of centres that are the same, whose
    // direction is no number)
    let at = [(o.x, m.x), (o.y, m.y), (o.z, m.z)].map(|(s, t)| s.abs().max(t.abs()));
    let part = m - o;
    let across = part - n * part.dot(n);
    let centres = (2.0 * rounding_along(across, at).mm()).min(off.hi);
    let rounded = radii + centres;
    rounded < zone / 16.0 && width.lo >= zone - rounded
}

/// A closed recess can split a flat into a surrounding face and an island.
/// Replace the surrounding face's hole by the island's outer rim, reversed.
/// The usual same-support merge then removes that divider, retaining the
/// island's other loops, their edges and the provenance of both faces.
pub(super) fn nested(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    hole: &[super::Bound],
    island: &[super::Bound],
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let a = *nth(hole, 0)?;
    let b = *nth(island, 0)?;
    let body = work.body;
    let (Surface::Plane(p), Surface::Plane(q)) =
        (work.surface_of(a.face)?, work.surface_of(b.face)?)
    else {
        return Ok(None);
    };
    // Imported parallel planes may name different points on the same
    // support. Bound the separation exactly along their common normal.
    // A step of exactly the resolution is a step and stays; only what
    // is under it is one plane rounded apart.
    let n = p.frame().z().as_vec();
    let gap = super::dot_from(p.frame(), q.frame().origin());
    if a.face == b.face
        || p.frame().z() != q.frame().z()
        || gap.sign() != 0 && {
            let (o, m) = (p.frame().origin(), q.frame().origin());
            let at = [(o.x, m.x), (o.y, m.y), (o.z, m.z)].map(|(s, t)| s.abs().max(t.abs()));
            let Some(least) = least_apart_along(work.res, n, at) else {
                return Ok(None);
            };
            let least = scx_num::expansion::Expansion::of(least.mm());
            gap.sub(&least).sign() >= 0 || gap.add(&least).sign() <= 0
        }
        || super::out_reversed(body, a.face)? != super::out_reversed(body, b.face)?
    {
        return Ok(None);
    }
    for _ in hole.iter().chain(island) {
        pay(work)?;
    }
    let (Some(rims), Some(lips)) = (one_circle(work, hole)?, one_circle(work, island)?) else {
        return Ok(None);
    };
    // The island's circle keeps inside the hole's. Centres copied apart by a turn or a move
    // count for what they part, and an island off the hole's middle is one too.
    let base = nth(&lips, 0)?;
    let at = |c: &scx_curve::Circle| super::exact(c.frame().origin() - Point3::ORIGIN);
    // The island's wall and its rim may have rounded apart: the axis is the wall's, which the other
    // deleted faces are read about, and the radius what of every rim's disc surely goes round it.
    let edge = bound_use(body, &b)?.edge;
    let edge = body.edge(edge).ok_or_else(|| absent(edge.into()))?;
    let mut side = None;
    for &f in faces {
        pay(work)?;
        if edge.fins().any(|x| x.face == f) {
            side = Some(f);
            break;
        }
    }
    let axis = match work.surface_of(side.ok_or(super::LocalDefect::Boundary)?)? {
        Surface::Cylinder(c) => *c.frame(),
        Surface::Cone(c) => *c.frame(),
        Surface::Torus(t) => *t.frame(),
        _ => *base.frame(),
    };
    let up = super::exact(axis.z().as_vec());
    let mut inner = f64::INFINITY;
    for lip in &lips {
        let off = super::off_axis(at(lip) - super::exact(axis.origin() - Point3::ORIGIN), up)
            + super::radial_error(lip.frame(), &axis, lip.radius().mm());
        inner = inner.min((Ivl::from(lip.radius().mm()) - off).lo);
        for rim in &rims {
            pay(work)?;
            if !goes_round(work.res, rim, lip, n) {
                return Ok(None);
            }
        }
    }
    let rec = body
        .face(a.face)
        .ok_or_else(|| absent(a.face.into()))?
        .record();
    let lp = nth(&rec.loops, a.lp)?;
    let patch = super::loop_cover(body, work.held, &rec.surface, lp)?;
    let mut reach = Reach::whole(patch);
    // What is filled ends at the island's circle on the flats and at the deleted faces below them.
    reach.core = core(work, faces, axis, inner)?;
    let edit = plan.edits.entry((a.face, a.lp)).or_default();
    edit.out.extend(hole.iter().map(|x| x.pos));
    let back = edit.new.entry(a.pos).or_default();
    for x in island.iter().rev() {
        let u = bound_use(body, x)?;
        back.push((Ins::Old(u.edge), u.sense.reversed()));
        plan.kept.insert(u.edge);
    }
    plan.touched.insert(a.face);
    plan.fuse.push((a.face, b.face));
    Ok(Some(reach))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::super::mouths::Core;
    use super::super::slide::tests::{Step, with_errors};
    use super::super::{Bound, Distances, planning};
    use super::*;
    use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
    use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
    use scx_brep::{Brep, Document};
    use scx_curve::Circle;
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_surface::{Cylinder, Plane};
    use std::sync::{Mutex, MutexGuard, PoisonError};

    /// How many edges [`Missing::paid`] has read under a call (its stop, by address).
    static READ: Mutex<BTreeMap<usize, u64>> = Mutex::new(BTreeMap::new());

    fn reads() -> MutexGuard<'static, BTreeMap<usize, u64>> {
        READ.lock().unwrap_or_else(PoisonError::into_inner)
    }

    fn key(stop: &Stop) -> usize {
        std::ptr::from_ref(stop) as usize
    }

    pub(super) fn read(stop: &Stop) {
        *reads().entry(key(stop)).or_default() += 1;
    }

    /// The spans of a rim and what stands of it, added up: once round, short of it, past it, and
    /// twice round, which a divider just behind the cut's end gives.
    #[test]
    fn a_chain_goes_round_once() {
        let (r, tol) = (20.0, 1e-5);
        let is = |turn: f64| once_round(turn, TAU, r, tol);
        assert!(is(TAU));
        assert!(is(TAU - 0.5 * tol / r) && is(TAU + 0.5 * tol / r));
        assert!(!is(TAU - 2.0 * tol / r) && !is(TAU + 2.0 * tol / r));
        assert!(!is(0.0) && !is(2.0 * TAU) && !is(2.0 * TAU - tol / r));
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn upright(z: f64) -> Frame {
        Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
    }

    /// Edges about an axis, `at` the height, over the angles `from` to `to`.
    fn arc(r: f64, at: f64, from: f64, to: f64) -> EdgeShape {
        EdgeShape::Curve {
            curve: Curve::Circle(Circle::new(upright(at), mm(r), Sense::Forward).unwrap()),
            interval: Extent1d::new(from, to).unwrap(),
        }
    }

    fn line(a: Point3, b: Point3) -> EdgeShape {
        let line = scx_curve::Line::new(a, (b - a).normalized().unwrap().as_vec()).unwrap();
        EdgeShape::Curve {
            curve: Curve::Line(line),
            interval: Extent1d::new(0.0, a.distance(b)).unwrap(),
        }
    }

    /// What an edge takes of the angles about the rim, against the missing ones: narrow, past half
    /// a turn and all but a little; the ends may be shared, and the angle zero lies anywhere.
    #[test]
    fn an_edge_keeps_out_of_the_missing_angles_or_does_not() {
        let r = 20.0;
        let at = |t: f64, z: f64| Point3::new(r * fmath::cos(t), r * fmath::sin(t), z);
        for (from, sweep) in [(0.4, 0.3), (5.9, 1.2), (1.0, 3.5), (2.0, 6.2)] {
            let c = Circle::new(upright(10.0), mm(r), Sense::Forward).unwrap();
            let to = from + sweep;
            let gap = Missing::new(&c, [at(from, 10.0), at(to, 10.0)], sweep, 1e-5).unwrap();
            let left = TAU - sweep;
            let misses = |e: &EdgeShape| gap.edge(e, 0.0).is_some_and(|s| gap.misses(s));
            let holds = |e: &EdgeShape| gap.edge(e, 0.0).is_some_and(|s| gap.holds(s));
            for z in [10.0, 12.0] {
                assert!(misses(&arc(r, z, to, from + TAU)));
                assert!(misses(&arc(r, z, to + 0.2 * left, to + 0.5 * left)));
                assert!(!misses(&arc(r, z, to - 1e-3, to + 0.5 * left)));
                assert!(!misses(&arc(r, z, to + 0.5 * left, from + TAU + 1e-3)));
                assert!(!misses(&arc(r, z, to + 0.5 * left, to + 0.5 * left + TAU)));
                assert!(holds(&arc(r, z, from, to)) && !misses(&arc(r, z, from, to)));
                assert!(!holds(&arc(r, z, from - 1e-3, to)));
            }
            for (t, out) in [
                (from, true),
                (to, true),
                (from - 0.01, true),
                (from + 0.01, false),
                (from + 0.5 * sweep, false),
            ] {
                assert_eq!(misses(&line(at(t, 9.0), at(t, 11.0))), out, "{from} {t}");
            }
            // an edge far off its curve is not read as clear
            let near = arc(r, 10.0, to, to + 0.5 * left);
            assert!(!gap.edge(&near, 1e-3).is_some_and(|s| gap.misses(s)));
        }
    }

    /// An arc whose parameters lie 2^26 rad out, where they stand 2^-26 apart (1372I): its middle is
    /// stored a unit off, and half its length does not reach its first end. That end stands
    /// 6.1e-5 mm inside the missing angles, or outside those that would hold it; so does the
    /// other end of the arc run the other way.
    #[test]
    fn an_arc_far_out_in_its_parameter_is_read_to_both_of_its_ends() {
        let (r, a, h) = (16384.0, 67_108_864.0, 1.0 / 67_108_864.0);
        let b = a + 0.25 + 3.0 * h;
        assert_eq!(Extent1d::new(a, b).unwrap().mid(), a + 0.125 + 2.0 * h);
        for sense in [Sense::Forward, Sense::Reversed] {
            let arc = Circle::new(upright(10.0), mm(r), sense).unwrap();
            let way = if sense == Sense::Forward { 1.0 } else { -1.0 };
            let edge = EdgeShape::Curve {
                curve: Curve::Circle(arc),
                interval: Extent1d::new(a, b).unwrap(),
            };
            // `by` on in the parameter from the point at `t`
            let on = |t: f64, by: f64| {
                let p = Curve::Circle(arc).point(t);
                let (y, x) = (fmath::sin(way * by), fmath::cos(way * by));
                Point3::new(p.x * x - p.y * y, p.x * y + p.y * x, p.z)
            };
            let gap = |from: Point3, sweep: f64| {
                let c = Circle::new(upright(10.0), mm(r), sense).unwrap();
                Missing::new(&c, [from, on_from(from, way * sweep)], sweep, 2e-5).unwrap()
            };
            let span = |m: &Missing| m.edge(&edge, 0.0).unwrap();
            // before the first end and after the second: over it by h/4, and short of it
            for (from, out) in [(on(a, -0.25), h / 4.0), (on(b, -h / 4.0), h / 4.0)] {
                let over = gap(from, 0.25 + out);
                assert!(!over.misses(span(&over)), "{sense:?}");
            }
            for from in [on(a, -0.25), on(b, h / 4.0)] {
                let short = gap(from, 0.25 - h / 4.0);
                assert!(short.misses(span(&short)), "{sense:?}");
            }
            // the missing angles start h/4 after the first end, or end h/4 before the second
            for (from, sweep) in [(on(a, h / 4.0), 0.3), (on(b, -0.3), 0.3 - h / 4.0)] {
                let cut = gap(from, sweep);
                assert!(!cut.holds(span(&cut)), "{sense:?}");
            }
            let round = gap(on(a, -h / 4.0), 0.3);
            assert!(round.holds(span(&round)), "{sense:?}");
        }
    }

    /// `p` turned by `t` about the world's z.
    fn on_from(p: Point3, t: f64) -> Point3 {
        let (y, x) = (fmath::sin(t), fmath::cos(t));
        Point3::new(p.x * x - p.y * y, p.x * y + p.y * x, p.z)
    }

    /// A grant ends before the next edge of a patch is read, and before a curve of a thousand
    /// control points is: what was read is never more than what was paid for.
    #[test]
    fn a_short_grant_reads_no_patch_and_no_dense_curve() {
        let doc = Document::default();
        let (body, _) = recess(doc);
        let res = doc.resolution();
        let patch = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == 20.0))
            .max_by_key(|f| f.uses().count())
            .unwrap();
        let uses = patch.uses().count() as u64;
        assert!(uses >= 4);
        let c = Circle::new(upright(10.0), mm(20.0), Sense::Forward).unwrap();
        let at = |t: f64| Point3::new(20.0 * fmath::cos(t), 20.0 * fmath::sin(t), 10.0);
        let mid = patch.bounding_box().unwrap().mid();
        let mid = fmath::atan2(mid.y, mid.x);
        let far = Missing::new(&c, [at(mid + 3.0), at(mid + 3.2)], 0.2, 1e-5).unwrap();
        let here = Missing::new(&c, [at(mid - 2.0), at(mid + 2.0)], 4.0, 1e-5).unwrap();
        let points: Vec<_> = (0..1000)
            .map(|i| {
                let p = at(mid + 1e-3 * f64::from(i));
                [p.x, p.y, p.z]
            })
            .collect();
        let mut knots = vec![0.0];
        knots.extend((0..1000).map(f64::from));
        knots.push(999.0);
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let dense = EdgeShape::Curve {
            curve: Curve::Nurbs(std::sync::Arc::new(
                scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
            )),
            interval: Extent1d::new(0.0, 999.0).unwrap(),
        };
        let run = |limit: u64, f: &dyn Fn(&mut Work<'_, '_>) -> Result<bool, LocalError>| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let of = (res, res.xsect().mm());
            let mut work = planning(&body, of, &mut budget, &stop, Distances::Automatic);
            reads().remove(&key(&stop));
            let out = f(&mut work);
            (out, budget.used(), reads().remove(&key(&stop)).unwrap_or(0))
        };
        let clear = |m: &Missing, work: &mut Work<'_, '_>| {
            let along = BTreeSet::from([patch.id()]);
            Ok(m.clear(work, &[], along)?.contains(&patch.id()))
        };
        for limit in 0..uses {
            let (out, used, read) = run(limit, &|w| clear(&far, w));
            assert!(out.is_err());
            assert_eq!((used, read), (limit + 1, limit));
        }
        assert!(
            matches!(run(uses, &|w| clear(&far, w)), (Ok(true), u, r) if u == uses && r == uses)
        );
        // a patch in the missing angles is given up at its first edge there
        let (out, used, read) = run(uses, &|w| clear(&here, w));
        assert!(!out.unwrap() && used == read && read <= uses);
        let read_dense =
            |w: &mut Work<'_, '_>| Ok(far.paid(w, &dense, 0.0)?.is_some_and(|s| far.misses(s)));
        for limit in [0, 1, 500, 999] {
            let (out, used, read) = run(limit, &read_dense);
            assert!(out.is_err());
            assert_eq!((used, read), (limit + 1, 0));
        }
        assert!(matches!(run(1000, &read_dense), (Ok(true), 1000, 1)));
    }

    /// Two parallel axes 5e12 along from each other: the products as rounded put them 3 mm apart,
    /// and they are 3.0002. A bore of 14 mm there ends past a core of 17.0001, one of 13.9 within.
    #[test]
    fn a_bore_whose_axis_is_placed_far_along_is_not_read_as_nearer() {
        let along = Vec3::new(0.6, 0.8, 0.0);
        let far = Point3::new(5_277_655_813_327.2, 7_036_874_417_764.601, 0.0);
        let own = Frame::new(Point3::ORIGIN, along, Vec3::Z).unwrap();
        assert_eq!(own.z().as_vec(), along);
        assert!((far - Point3::ORIGIN).cross(along).length() <= 3.0);
        let apart = lines_apart(far, Point3::ORIGIN, along);
        assert!(apart.lo <= 3.000_195 && apart.hi >= 3.000_196, "{apart:?}");
        assert!(apart.hi - apart.lo < 0.05);
        // the distance to a round of that radius about it has nothing left over
        assert!((apart - Ivl::from(3.0)).mig() < 1e-9);
        let core = Core::cylinder(&own, 17.0001);
        let bore = |r: f64| {
            let c = Cylinder::new(
                Frame::new(far, along, Vec3::Z).unwrap(),
                mm(r),
                Sense::Forward,
            )
            .unwrap();
            core.clears(&Surface::Cylinder(c), &[Point3::new(0.0, 0.0, 50.0)], 2e-5)
        };
        assert!(!bore(14.0) && bore(13.9));
        let corner = |p: Point3| {
            let round =
                Surface::Sphere(scx_surface::Sphere::new(own, mm(1.0), Sense::Forward).unwrap());
            Core::cylinder(&own, 3.0001).clears(&round, &[p], 2e-5)
        };
        assert!(!corner(far) && corner(Point3::new(6.0, 8.0, 3.0)));
    }

    /// A shaft with a recess round part of its rim, the wall in four patches, and the recess.
    fn recess(doc: Document) -> (Brep, BTreeSet<FaceId>) {
        let make = |at: f64, r: f64, h: f64| {
            scx_make::cylinder(&upright(at), mm(r), mm(h), &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let cut = |a: &Brep, b: &Brep| {
            boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let block = Frame::new(Point3::new(0.0, 5.0, 8.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&block, [mm(30.0); 3], &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let body = cut(&make(0.0, 20.0, 10.0), &cut(&block, &make(7.0, 17.0, 6.0)));
        let planes = [Vec3::X, Vec3::Y]
            .map(|n| Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, n, Vec3::Z).unwrap())));
        let tools: Vec<_> = planes.iter().map(Tool::Surface).collect();
        let is = |s: &Surface, r: f64| matches!(s, Surface::Cylinder(c) if c.radius().mm() == r);
        let wall = body.faces().filter(|f| is(f.surface(), 20.0));
        let wall: Vec<_> = wall.map(scx_brep::Face::id).collect();
        let body = split_faces(&body, &wall, &tools, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let gone = body
            .faces()
            .filter(|f| match f.surface() {
                Surface::Plane(p) => {
                    let o = p.frame().origin().z;
                    p.frame().z().z.abs() < 0.5 || (o - 8.0).abs() < 1e-9
                }
                s => is(s, 17.0),
            })
            .map(scx_brep::Face::id)
            .collect();
        (body, gone)
    }

    /// A deletion that is told to stop at any one step of these walks stops there, with no unit
    /// more: the bounds, the stars, the chain that stands, the patches on it and the core.
    #[test]
    fn a_stop_in_the_middle_of_a_walk_is_heard_at_the_next_step() {
        let doc = Document::default();
        let (body, gone) = recess(doc);
        assert_eq!(gone.len(), 4);
        let gone: Vec<_> = gone.into_iter().collect();
        let run = |at: Option<u64>| {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut budget = Budget::unlimited();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let steps = at.map(|k| (Step::Paid(k), LocalError::Stopped));
            let out = with_errors(&stop, steps.into_iter().collect(), || {
                cx.metered(&mut budget, |cx| crate::delete_faces(&body, &gone, cx))
            });
            (out.map(|_| ()), budget.used())
        };
        let (out, total) = run(None);
        out.unwrap();
        let mut heard = 0;
        // what the deletion charged before it came to plan, on a budget of its own
        let mut before = None;
        for k in 0..total {
            match run(Some(k)) {
                (Ok(()), _) => (),
                (Err(LocalError::Stopped), used) => {
                    assert_eq!(used - k, *before.get_or_insert(used - k), "{k}");
                    heard += 1;
                }
                (e, _) => assert!(e.is_ok(), "{k}: {e:?}"),
            }
        }
        assert!(heard > 60, "{heard} of {total}");
    }

    /// A gap that turns out at its last bound to be no such rim has paid for every bound read, and
    /// a grant or a stop short of it ends the walk where it runs out.
    #[test]
    fn a_miss_late_in_the_walk_is_paid_for_step_by_step() {
        let doc = Document::default();
        let (body, gone) = recess(doc);
        let res = doc.resolution();
        let run = |limit: u64, at: Option<u64>| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let steps = at.map(|k| (Step::Paid(k), LocalError::Stopped));
            let out = with_errors(&stop, steps.into_iter().collect(), || {
                let of = (res, res.xsect().mm());
                let mut work = planning(&body, of, &mut budget, &stop, Distances::Automatic);
                let (bounds, round) = super::super::bounds(&work, &gone).unwrap();
                assert!(round);
                let on = |wall: bool| {
                    let is = |b: &&Bound| {
                        let s = body.face(b.face).unwrap().surface();
                        matches!(s, Surface::Cylinder(_)) == wall
                    };
                    *bounds.iter().find(is).unwrap()
                };
                // the wall a thousand times, the cap, and the block's other flat
                let mut cycle = vec![on(true); 1000];
                cycle.push(on(false));
                let foot = body.faces().find(
                    |f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z == 0.0),
                );
                cycle.push(Bound {
                    face: foot.unwrap().id(),
                    ..on(false)
                });
                let faces: Vec<_> = gone.iter().copied().collect();
                let (mut plan, mut added) = (Plan::default(), Reach::fine(Vec::new()));
                let out = rim(&mut work, &faces, &[cycle], &mut plan, &mut added);
                assert!(added.core.is_none() && plan.dividers.is_empty());
                out
            });
            (out, budget.used())
        };
        assert!(matches!(run(1002, None), (Ok(()), 1002)));
        for limit in [0, 1, 500, 1001] {
            let (out, used) = run(limit, None);
            assert!(format!("{out:?}").contains("Exhausted"), "{out:?}");
            assert_eq!(used, limit + 1);
        }
        for at in [0, 700, 1001] {
            assert!(matches!(run(2000, Some(at)), (Err(LocalError::Stopped), u) if u == at));
        }
    }

    /// A rim goes round an island's where it is the resolution off it. A place far out hides none of a
    /// wide ring, and lends none to a narrow one: only the plane counts, and there only what the centres part.
    #[test]
    fn a_ring_s_width_is_read_in_its_plane() {
        let res = Document::default().resolution();
        let circle = |o: Point3, n: Vec3, r: f64| {
            let f = Frame::new(o, n, n.any_perp().as_vec()).unwrap();
            Circle::new(f, mm(r), Sense::Forward).unwrap()
        };
        let slant = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
        for n in [Vec3::Z, slant] {
            let round = |far: Vec3, by: Vec3, width: f64| {
                let o = Point3::ORIGIN + far;
                let (rim, lip) = (circle(o, n, 3.0 + width), circle(o + by, n, 3.0));
                goes_round(res, &rim, &lip, n)
            };
            let x = n.any_perp().as_vec();
            for far in [0.0, 24.0, 26.0, 27.0, 40.0].map(|e: f64| fmath::exp2(e) - 1.0) {
                for out in [n * far, x * far] {
                    let none = Vec3::new(0.0, 0.0, 0.0);
                    for (width, is) in [
                        (2.0, true),
                        (1.02e-5, true),
                        (1e-5, true),
                        (9.99e-6, false),
                        (9.8e-6, false),
                        (0.0, false),
                    ] {
                        assert_eq!(round(out, none, width), is, "{width:e} at {out:?}");
                    }
                    // an island off the middle: the near side counts
                    assert!(round(out, x * 0.5, 0.6) && !round(out, x * 0.5, 0.4));
                }
            }
        }
        // two centres rounded apart in the plane lend what they part, no more than that
        let far = fmath::exp2(20.0);
        let up = |x: f64, r: f64| circle(Point3::new(x, 0.0, 0.0), Vec3::Z, r);
        let next = far.next_up();
        let lent = next - far;
        assert!(lent > 1e-10 && lent < 1e-9);
        let round = |x: f64, w: f64| goes_round(res, &up(far, 3.0 + w), &up(x, 3.0), Vec3::Z);
        assert!(round(far, 1e-5) && round(next, 1e-5));
        assert!(!round(far, 1e-5 - lent) && !round(next, 1e-5 - 2.0 * lent));
        // and none along the axis
        let high = |z: f64, r: f64| circle(Point3::new(0.0, 0.0, z), Vec3::Z, r);
        assert!(!goes_round(
            res,
            &high(far, 3.0 + 1e-5 - lent),
            &high(next, 3.0),
            Vec3::Z
        ));
    }

    /// The star of a corner is read edge by edge, each paid for, and no farther than the second
    /// edge that stands.
    #[test]
    fn a_star_is_paid_for_as_it_is_read() {
        let doc = Document::default();
        let (body, gone) = recess(doc);
        let res = doc.resolution();
        let (v, star) = body
            .vertices()
            .map(|v| (v.id(), v.edges().count()))
            .max_by_key(|x| x.1)
            .unwrap();
        assert!(star >= 3);
        let run = |limit: u64, gone: &[FaceId]| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let of = (res, res.xsect().mm());
            let mut work = planning(&body, of, &mut budget, &stop, Distances::Automatic);
            let out = standing_at(&mut work, gone, v);
            (out, budget.used())
        };
        assert!(matches!(run(9, &[]), (Ok([Some(_), Some(_)]), 2)));
        assert_eq!(run(1, &[]).1, 2);
        assert!(run(1, &[]).0.is_err());
        let mut all: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
        all.sort_unstable();
        let whole = star as u64;
        assert!(matches!(run(whole, &all), (Ok([None, None]), u) if u == whole));
        assert!(run(whole - 1, &all).0.is_err() && !gone.is_empty());
    }
}
