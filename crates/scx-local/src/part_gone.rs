// Written for solidcorex. Apache-2.0.
//! The parts of a face that go at once when a flat face beside it is moved (row `PF13033`, issue
//! #3743), for the warning [`WarningKind::PartOfFaceGone`].
//!
//! A bore's wall leaves the rim of a flat end through a shallow groove, and past the groove stands a
//! crest. Moved in by less than the groove is deep, the end still meets the wall in the groove and the
//! crest stays. Moved in farther, it meets the wall only past the crest, and the part is cut off flat there.
//! That body is right, and the wall is still a face of it, so neither
//! [`FaceUsedUp`](WarningKind::FaceUsedUp) nor another warning told of the crest.
//!
//! **What is read.** An edge of the body given that starts at a corner of the moved face, and the corner
//! of the finished body that it starts at now. Between the two is what the move took off the edge. Its
//! height is measured along the way the face went. Where that only rises, the face swept over the edge
//! bit by bit. Where it falls back from the highest place so far by the resolution or more and then rises
//! past that place again, the face came to the place, and with the next bit of its way all of the edge up
//! to where it is as high again went at once. That stretch is a part gone: the height of the place is how far the
//! face had gone, and the stretch's lowest point is the crest. A lower fall behind the same place
//! belongs to the same part. Going out instead of in, it is a hollow beside the face that is filled.
//!
//! So nothing depends on which route built the body, on how often the face's plane meets the wall, or on
//! whether the crest stood out past the face as it was: one in a deep groove, lower than the face, goes the
//! same way.
//!
//! **Once for each part.** A drawn wall has an edge at each side, and each shows the same crest. Two
//! edges show one part where both show that they bend with one face, the heights between the crest and the
//! place overlap on both, and each is the other's nearest by how far the face had gone. A flat face joins
//! nothing: the end caps of a drawn part touch every wall of it, and two walls that lose a crest each are
//! two parts. The warning names the bent face that most of the part's edges bound, and its place and
//! distance are those of one edge of that face, the first to go.
//!
//! **Flat or bent.** A plane, a cylinder and its like, and a net that reads as one of them, are known. Of
//! any other surface (an extrusion, an offset) nothing is taken for granted: it bends at an edge where its
//! own points under the edge leave its tangent plane at the crest by half the resolution or more
//! ([`bends`]). The points of a flat face never do, however it is written and however far within its
//! accuracy the edge's curve strays from it. Where a face isn't shown to bend it joins nothing, and it is
//! named only where the edge has no face that is.
//!
//! **How exact.** The distance and the crest's height are read to a 64th of the resolution ([`FINE`]). The
//! place is about there: across the way the curve is level at its crest, so it may be off by far more. A
//! fall of the resolution or more is told always, one under 62/64 of it never, one between may be.
//!
//! **Not told**, and the move is as it was:
//! - what no edge at a corner of the moved face shows: a bump in the middle of a wall;
//! - an edge that is closed, and a moved face that turns or is not flat;
//! - a line, and a conic: it meets a plane twice at most, so no part past a turn is left to come to.
//!
//! Where a face of the edge is moved as well, the corner is taken to stand over the nearest point of the
//! old edge, and how far the face had gone is not given.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Mm, Warning, WarningKind};
use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, Entity, EntityChanges, Face, FaceId, FaceSide, KeptIndex, Use,
    VertexId,
};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::LocalError;
use crate::left_standing::Goes;

/// How many steps over a body's lists one unit of work pays for.
const LONG: u32 = 64;

/// The part of the resolution by which a height read may be off.
const FINE: f64 = 1.0 / 64.0;

/// The caller's budget and stop. A plain step over a list is a 64th of a unit.
struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    steps: u32,
}

impl Meter<'_> {
    /// Pays `work` units before they are done.
    fn pay(&mut self, work: u64) -> Result<(), LocalError> {
        #[cfg(test)]
        crate::crossing::paid::told(self.stop, work);
        self.stop.check().map_err(|_| LocalError::Stopped)?;
        Ok(self.budget.charge(work).map_err(CurveError::Exhausted)?)
    }

    /// One step over a list.
    fn step(&mut self) -> Result<(), LocalError> {
        self.steps += 1;
        if self.steps < LONG {
            return Ok(());
        }
        self.steps = 0;
        self.pay(1)
    }
}

/// A part of an edge that went at once.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Gone {
    /// How far the face had gone.
    after: f64,
    /// The height of its lowest point along the face's way, from where the face was.
    low: f64,
    /// That point.
    at: Point3,
    /// The curve's parameters at the place where the face came to the edge, and at that point.
    on: [f64; 2],
}

fn along(v: Vec3<Ivl>, n: Vec3) -> Ivl {
    v.x * Ivl::from(n.x) + v.y * Ivl::from(n.y) + v.z * Ivl::from(n.z)
}

/// The parts of `c` between the parameters `from` and `to`, in that order, that go at once under a plane
/// that leaves the point at `from` along the unit vector `way` ([module](self)).
///
/// Over a piece the slope along `way` has one sign, or the piece lies within [`FINE`] of `zone`; what is
/// neither is halved. So the places read miss the highest and the lowest by no more than that each, and a
/// fall that comes short of `zone` by no more than twice that counts: none of `zone` is missed.
/// Each piece is paid for before it is read, by the spans of the curve it meets.
fn parts(
    c: &Curve,
    [from, to]: [f64; 2],
    way: Vec3,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Vec<Gone>, LocalError> {
    let start = c.point(from);
    let mut gone = Vec::new();
    let (mut most, mut top) = (0.0, from);
    let mut low: Option<Gone> = None;
    let mut here = from;
    // the ends of the pieces still to read, the next one last
    let mut ends = vec![to];
    while let Some(&end) = ends.last() {
        let (a, b) = (here.min(end), here.max(end));
        if a < b {
            meter.pay(u64::try_from(c.spans_over(a, b)).unwrap_or(u64::MAX))?;
            let over = c.enclose_jet_over(a, b);
            let [d] = over.d;
            let slope = along(d, way);
            let p = over.point;
            let lies = along(Vec3::new(p.x, p.y, p.z), way);
            let middle = 0.5 * (here + end);
            let sure = slope.lo >= 0.0 || slope.hi <= 0.0 || lies.hi - lies.lo <= FINE * zone;
            if !sure && middle > a && middle < b {
                ends.push(middle);
                continue;
            }
        }
        ends.pop();
        here = end;
        let at = c.point(end);
        let h = (at - start).dot(way);
        if h >= most {
            gone.extend(
                low.take()
                    .filter(|l| most - l.after >= (1.0 - 2.0 * FINE) * zone)
                    .map(|l| Gone { after: most, ..l }),
            );
            (most, top) = (h, end);
        } else if low.is_none_or(|l| h < l.after) {
            // until it is known to go, `after` holds its own height
            low = Some(Gone {
                after: h,
                low: h,
                at,
                on: [top, end],
            });
        }
    }
    Ok(gone)
}

/// An edge at a corner of a moved face, in the body given.
struct Side<'b> {
    edge: Edge<'b>,
    curve: &'b Curve,
    run: Extent1d,
    /// The parameter at the corner.
    from: f64,
}

/// The edges at the corners of `face` that are none of its own and may turn back ([module](self)).
fn sides<'b>(
    body: &'b Brep,
    face: FaceId,
    meter: &mut Meter<'_>,
) -> Result<Vec<Side<'b>>, LocalError> {
    let mut sides = Vec::new();
    let Some(face) = body.face(face) else {
        return Ok(sides);
    };
    let (mut own, mut corners) = (BTreeSet::new(), BTreeSet::<VertexId>::new());
    for edge in face.uses().map(Use::edge) {
        meter.step()?;
        own.insert(edge.id());
        corners.extend(edge.ends());
    }
    for v in corners {
        let Some(corner) = body.vertex(v) else {
            continue;
        };
        for edge in corner.edges() {
            meter.step()?;
            let [start, end] = edge.ends();
            if own.contains(&edge.id()) || start == end {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            if !matches!(curve, Curve::Nurbs(_)) || curve.as_line().is_some() {
                continue;
            }
            let from = if start == v {
                interval.min()
            } else {
                interval.max()
            };
            sides.push(Side {
                edge,
                curve,
                run: *interval,
                from,
            });
        }
    }
    Ok(sides)
}

/// A point of the flat face `id` and its normal out of the material; `None` where it is not flat or has
/// material on both sides or none.
fn flat(
    body: &Brep,
    id: FaceId,
    meter: &mut Meter<'_>,
) -> Result<Option<(Point3, Vec3)>, LocalError> {
    let Some(face) = body.face(id) else {
        return Ok(None);
    };
    let [front, back] =
        [FaceSide::Front, FaceSide::Back].map(|s| face.shell(s).region().is_solid());
    if front == back {
        return Ok(None);
    }
    let read = match face.surface() {
        s @ Surface::Nurbs(_) => {
            let res = body.resolution();
            scx_boolean::analytic_reading(s, res, meter.budget, meter.stop)
                .map_err(LocalError::Boolean)?
                .map(|r| r.surface)
        }
        s => Some(s.clone()),
    };
    let Some(Surface::Plane(p)) = read else {
        return Ok(None);
    };
    let z = p.frame().z().as_vec();
    Ok(Some((p.frame().origin(), if back { z } else { -z })))
}

/// What each old edge went to, every change read and paid for once.
fn history(
    changes: &EntityChanges<EdgeId>,
    meter: &mut Meter<'_>,
) -> Result<KeptIndex<EdgeId>, LocalError> {
    changes.kept_index(|n| meter.pay(u64::try_from(n).unwrap_or(u64::MAX)))
}

/// The parameter on the edge of `side` over which the corner of `made` stands that the edge starts at
/// now: of the ends of what is left of the edge the nearest along it. `None` where nothing is left, or
/// where no end lies on the plane through `q` across `way`, and on the edge itself where that is `still`.
fn now<K>(
    (made, edges): (&Done<K>, &KeptIndex<EdgeId>),
    side: &Side<'_>,
    (q, way, still): (Point3, Vec3, bool),
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<f64>, LocalError> {
    let mut nearest: Option<f64> = None;
    for id in edges.of(side.edge.id()) {
        let Some(left) = made.body.edge(id) else {
            continue;
        };
        let off = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
        for v in left.ends() {
            meter.pay(1)?;
            let Some(v) = made.body.vertex(v) else {
                continue;
            };
            let tol = 2.0 * zone + off(left.accuracy()) + off(v.accuracy());
            let p = v.point();
            if (p - q).dot(way).abs() > tol {
                continue;
            }
            let found = side
                .curve
                .invert_within(p, Some(&side.run), meter.budget, meter.stop)?;
            let foot = found.foot();
            if still && foot.distance > tol {
                continue;
            }
            let t = foot.at.clamp(side.run.min(), side.run.max());
            if nearest.is_none_or(|n| (t - side.from).abs() < (n - side.from).abs()) {
                nearest = Some(t);
            }
        }
    }
    Ok(nearest)
}

/// A part gone as one edge shows it.
struct Shown {
    /// Which of the edges.
    edge: usize,
    /// The faces of the edge that bend there; where none is shown to, those not known to be flat, or all.
    walls: BTreeSet<FaceId>,
    /// Whether `walls` bend.
    bent: bool,
    gone: Gone,
    still: bool,
}

/// What a face's surface says of itself.
#[derive(Clone, Copy, PartialEq)]
enum Shape {
    Flat,
    Bent,
    /// Neither is known.
    Open,
}

/// The shape of the face `id`, a net read as what it is. Each is read once.
fn shape(
    body: &Brep,
    id: FaceId,
    known: &mut BTreeMap<FaceId, Shape>,
    meter: &mut Meter<'_>,
) -> Result<Shape, LocalError> {
    meter.step()?;
    if let Some(&is) = known.get(&id) {
        return Ok(is);
    }
    let is = match body.face(id).map(Face::surface) {
        None | Some(Surface::Plane(_)) => Shape::Flat,
        Some(s @ Surface::Nurbs(_)) => {
            meter.pay(1)?;
            let read =
                scx_boolean::analytic_reading(s, body.resolution(), meter.budget, meter.stop)
                    .map_err(LocalError::Boolean)?;
            match read.map(|r| r.surface) {
                None => Shape::Open,
                Some(Surface::Plane(_)) => Shape::Flat,
                Some(_) => Shape::Bent,
            }
        }
        Some(Surface::Procedural(_)) => Shape::Open,
        Some(_) => Shape::Bent,
    };
    known.insert(id, is);
    Ok(is)
}

/// Whether the face `id` bends along `side` at the part `gone`: whether its points under the edge leave its
/// own tangent plane at the crest by half of `zone` or more, at the corner, at the place or at the end `to`.
/// On a wall that is level at its crest they do so by the whole fall, and on a flat face they never do. All
/// points are the face's own: the edge's curve may stray from the face within its accuracy.
fn bends(
    side: &Side<'_>,
    id: FaceId,
    gone: &Gone,
    to: f64,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let [top, low] = gone.on;
    for u in side.edge.uses_on(|f| f.id() == id) {
        // the normal, and four points each with its place on the face
        meter.pay(9)?;
        let surface = u.face().surface();
        let crest = u.uv_at(low);
        let Some(n) = surface.normal(crest, [Approach::Above; 2]) else {
            continue;
        };
        let crest = surface.point(crest);
        let off = |t: f64| (surface.point(u.uv_at(t)) - crest).dot(n.as_vec()).abs();
        if [side.from, top, to]
            .into_iter()
            .any(|t| off(t) >= 0.5 * zone)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The faces to name for the part `gone` that `side` shows, and whether they bend ([`Shown::walls`]).
fn walls(
    side: &Side<'_>,
    faces: &[(FaceId, Shape)],
    gone: &Gone,
    to: f64,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<(BTreeSet<FaceId>, bool), LocalError> {
    let mut bent = BTreeSet::new();
    for &(f, is) in faces {
        meter.step()?;
        if is == Shape::Bent || is == Shape::Open && bends(side, f, gone, to, zone, meter)? {
            bent.insert(f);
        }
    }
    if !bent.is_empty() {
        return Ok((bent, true));
    }
    let all_flat = faces.iter().all(|f| f.1 == Shape::Flat);
    let rest = faces.iter().filter(|f| all_flat || f.1 != Shape::Flat);
    Ok((rest.map(|f| f.0).collect(), false))
}

/// Which of `shown` are one part ([module](self)): a number for each, the same for one part. Only a
/// face that bends at both joins two.
fn parts_of(shown: &[Shown], meter: &mut Meter<'_>) -> Result<Vec<usize>, LocalError> {
    let mut on: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (i, s) in shown.iter().enumerate() {
        for &f in &s.walls {
            meter.step()?;
            if s.bent {
                on.entry(f).or_default().push(i);
            }
        }
    }
    let mut pairs = Vec::new();
    for all in on.values() {
        // for each showing the nearest one on each other edge of the face
        let mut nearest: BTreeMap<(usize, usize), (f64, f64, usize)> = BTreeMap::new();
        for &i in all {
            for &j in all {
                meter.step()?;
                let (Some(a), Some(b)) = (shown.get(i), shown.get(j)) else {
                    continue;
                };
                let (g, h) = (a.gone, b.gone);
                if a.edge == b.edge || g.low > h.after || h.low > g.after {
                    continue;
                }
                let new = ((g.after - h.after).abs(), h.after, j);
                let best = nearest.entry((i, b.edge)).or_insert(new);
                if (new.0, new.1) < (best.0, best.1) {
                    *best = new;
                }
            }
        }
        for (&(i, _), &(off, _, j)) in &nearest {
            meter.step()?;
            let back = shown.get(i).and_then(|a| nearest.get(&(j, a.edge)));
            if i < j && back.is_some_and(|b| b.2 == i) {
                pairs.push((off, i, j));
            }
        }
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
    let mut part: Vec<usize> = (0..shown.len()).collect();
    for (_, i, j) in pairs {
        let (Some(&a), Some(&b)) = (part.get(i), part.get(j)) else {
            continue;
        };
        if a == b {
            continue;
        }
        // one edge shows a part once: two parts that it shows apart stay two
        let (mut of_a, mut of_b) = (BTreeSet::new(), BTreeSet::new());
        for (s, &p) in shown.iter().zip(&part) {
            meter.step()?;
            if p == a {
                of_a.insert(s.edge);
            } else if p == b {
                of_b.insert(s.edge);
            }
        }
        if of_a.is_disjoint(&of_b) {
            for p in &mut part {
                meter.step()?;
                if *p == b {
                    *p = a;
                }
            }
        }
    }
    Ok(part)
}

/// The warnings for the parts that the edges at the face `by` show, one for each part.
fn told(by: FaceId, shown: &[Shown], meter: &mut Meter<'_>) -> Result<Vec<Warning>, LocalError> {
    let mut groups: BTreeMap<usize, Vec<&Shown>> = BTreeMap::new();
    for (s, part) in shown.iter().zip(parts_of(shown, meter)?) {
        meter.step()?;
        groups.entry(part).or_default().push(s);
    }
    let mut out = Vec::new();
    for group in groups.values() {
        let mut bounds: BTreeMap<FaceId, usize> = BTreeMap::new();
        for &f in group.iter().flat_map(|s| &s.walls) {
            meter.step()?;
            *bounds.entry(f).or_default() += 1;
        }
        let most = bounds
            .iter()
            .max_by_key(|&(&f, &n)| (n, core::cmp::Reverse(f)));
        let Some((&face, _)) = most else { continue };
        // what the warning says is what one edge of that face shows: the first to go, and of two that go
        // together the one at the least place
        let on = || group.iter().filter(|s| s.walls.contains(&face));
        let key = |s: &Shown| [s.gone.after, s.gone.at.x, s.gone.at.y, s.gone.at.z];
        let first = on().min_by(|a, b| {
            let pairs = key(a).into_iter().zip(key(b));
            pairs.fold(core::cmp::Ordering::Equal, |o, (a, b)| {
                o.then(a.total_cmp(&b))
            })
        });
        let Some(first) = first else { continue };
        let at = first.gone.at;
        out.push(Warning {
            entity: Entity::Face(face),
            kind: WarningKind::PartOfFaceGone {
                at: [at.x, at.y, at.z].map(Mm::new),
                after: on().all(|s| s.still).then(|| Mm::new(first.gone.after)),
                by,
            },
        });
    }
    Ok(out)
}

/// The warnings of [`say_part_gone`].
fn read<K>(
    made: &Done<K>,
    body: &Brep,
    asks: &[(FaceId, Goes)],
    meter: &mut Meter<'_>,
) -> Result<Vec<Warning>, LocalError> {
    let zone = body.resolution().zone().mm();
    let mut picked: BTreeMap<FaceId, &Goes> = BTreeMap::new();
    let mut together = true;
    for (f, goes) in asks {
        meter.step()?;
        picked.insert(*f, goes);
        together &= match (goes, asks.first()) {
            (Goes::By(a), Some((_, Goes::By(b)))) => a == b,
            _ => false,
        };
    }
    // the body carried whole by one vector leaves nothing behind
    if together && picked.len() == body.faces().len() {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    let mut known = BTreeMap::new();
    let mut edges: Option<KeptIndex<EdgeId>> = None;
    for (&id, goes) in &picked {
        meter.step()?;
        if !body.face(id).is_some_and(|f| goes.may_travel(f, zone)) {
            continue;
        }
        let sides = sides(body, id, meter)?;
        if sides.is_empty() {
            continue;
        }
        meter.pay(1)?;
        let Some((at, normal)) = flat(body, id, meter)? else {
            continue;
        };
        let Some(travel) = goes.travel(at, normal).filter(|t| t.abs() > zone) else {
            continue;
        };
        let way = normal * travel.signum();
        let goal = at + normal * travel;
        let index = match edges.take() {
            Some(index) => index,
            None => history(&made.changes.edges, meter)?,
        };
        let index = edges.insert(index);
        let mut shown = Vec::new();
        for (edge, side) in sides.iter().enumerate() {
            meter.pay(1)?;
            let mut faces = BTreeSet::new();
            for fin in side.edge.fins() {
                meter.step()?;
                faces.insert(fin.face);
            }
            // taken along whole, the edge keeps its corner
            let along = |f: &FaceId| match (picked.get(f), goes) {
                (Some(Goes::By(a)), Goes::By(b)) => a == b,
                _ => false,
            };
            if faces.iter().all(along) {
                continue;
            }
            let still = !faces.iter().any(|f| picked.contains_key(f));
            let Some(to) = now((made, index), side, (goal, way, still), zone, meter)? else {
                continue;
            };
            let gone = parts(side.curve, [side.from, to], way, zone, meter)?;
            if gone.is_empty() {
                continue;
            }
            let mut shapes = Vec::new();
            for &f in &faces {
                shapes.push((f, shape(body, f, &mut known, meter)?));
            }
            for gone in gone {
                let (walls, bent) = walls(side, &shapes, &gone, to, zone, meter)?;
                shown.push(Shown {
                    edge,
                    walls,
                    bent,
                    gone,
                    still,
                });
            }
        }
        out.extend(told(id, &shown, meter)?);
    }
    Ok(out)
}

/// Says on `made` each part of a face of `body` that went at once as a flat face of `asks` was moved, while
/// the rest of it stays ([`WarningKind::PartOfFaceGone`]), for the public entry of an operation. What a step
/// of it said of its own body is taken off: this reads the whole.
///
/// The work is paid from the operation's budget and is in the report. It is none where no spline edge but the
/// face's own comes to a corner of a moved face, save a unit for each 64 edges looked at, and where
/// the whole body is carried by one vector, save one for each 64 faces.
///
/// # Errors
///
/// [`LocalError::Stopped`] and a spent budget.
pub fn say_part_gone<K>(
    mut made: Done<K>,
    body: &Brep,
    asks: &[(FaceId, Goes)],
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let mut budget = cx.budget();
    budget.record(made.report.work);
    let before = budget.used();
    // perf: each spline edge at a corner of a moved flat face is read once over what the move took of it.
    let found = read(
        &made,
        body,
        asks,
        &mut Meter {
            budget: &mut budget,
            stop: cx.stop,
            steps: 0,
        },
    );
    let work = budget.used() - before;
    cx.scratch.note_charged(work);
    let found = found?;
    made.report = made.report.plus_work(work);
    let step = |w: &Warning| matches!(w.kind, WarningKind::PartOfFaceGone { .. });
    made.report.warnings.retain(|w| !step(w));
    if !found.is_empty() {
        made.report.warnings.extend(found);
        made.report.warnings.sort();
    }
    Ok(made)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// A curve that is at the height `heights[i]` over `i`, straight between, or with these for the control
    /// points of one piece.
    fn curve(heights: &[f64], degree: usize) -> Curve {
        let points: Vec<[f64; 3]> = (0_u32..)
            .zip(heights)
            .map(|(i, &h)| [f64::from(i), 0.0, h])
            .collect();
        let last = u32::try_from(heights.len() - degree).unwrap();
        let mut knots = vec![0.0; degree];
        knots.extend((0..=last).map(f64::from));
        knots.extend(vec![f64::from(last); degree]);
        let knots = KnotVector::new(degree, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    fn gone(c: &Curve, way: [f64; 2], up: Vec3) -> Vec<Gone> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut meter = Meter {
            budget: &mut budget,
            stop: &stop,
            steps: 0,
        };
        parts(c, way, up, 1e-5, &mut meter).unwrap()
    }

    /// The same to what the reading may be off, twice.
    fn alike(found: &[(f64, f64)], want: &[(f64, f64)]) {
        assert_eq!(found.len(), want.len(), "{found:?} for {want:?}");
        for (f, w) in found.iter().zip(want) {
            let off = (f.0 - w.0).abs().max((f.1 - w.1).abs());
            assert!(off < 3.2e-7, "{found:?} for {want:?}");
        }
    }

    /// What goes along a curve straight between `heights`, the same from its other end and turned over.
    fn zigzag(heights: &[f64]) -> Vec<(f64, f64)> {
        #[allow(clippy::cast_precision_loss)]
        let last = (heights.len() - 1) as f64;
        let of = |heights: &[f64], way, up| -> Vec<(f64, f64)> {
            let gone = gone(&curve(heights, 1), way, up);
            gone.iter().map(|g| (g.after, g.at.z)).collect()
        };
        let found = of(heights, [0.0, last], Vec3::Z);
        let back: Vec<f64> = heights.iter().rev().copied().collect();
        alike(&of(&back, [last, 0.0], Vec3::Z), &found);
        let down: Vec<f64> = heights.iter().map(|h| -h).collect();
        let down = of(&down, [0.0, last], -Vec3::Z);
        alike(
            &down.iter().map(|&(a, z)| (a, -z)).collect::<Vec<_>>(),
            &found,
        );
        found
    }

    #[test]
    fn a_part_goes_where_the_edge_falls_back_and_rises_again() {
        alike(&zigzag(&[0.0, 1.0, 2.0, 3.0]), &[]);
        alike(&zigzag(&[0.0, 1.0, -2.0, 3.0]), &[(1.0, -2.0)]);
        // lower than the start or not
        alike(&zigzag(&[0.0, 1.0, 0.5, 3.0]), &[(1.0, 0.5)]);
        // a second groove not as deep as the first adds no part, a deeper one does
        let falls = [0.0, 1.0, -2.0, 0.5, -3.0, 3.0];
        alike(&zigzag(&falls), &[(1.0, -3.0)]);
        let falls = [0.0, 1.0, -2.0, 1.5, -1.0, 3.0];
        alike(&zigzag(&falls), &[(1.0, -2.0), (1.5, -1.0)]);
        // it never comes as high again: the face has not passed it
        alike(&zigzag(&[0.0, 1.0, -2.0]), &[]);
        // a fall thinner than the resolution is none, one of just that is
        alike(&zigzag(&[0.0, 1.0, 1.0 - 0.9e-5, 3.0]), &[]);
        for fall in [1e-5, 1.1e-5] {
            alike(&zigzag(&[0.0, 1.0, 1.0 - fall, 3.0]), &[(1.0, 1.0 - fall)]);
        }
    }

    /// The height is `3 t (1 - t) (1 - 2 t) + t^3`, its slope `3 - 18 t + 21 t^2`, zero at
    /// `(9 -+ sqrt 18) / 21`.
    #[test]
    fn a_bent_edge_is_read_to_its_turns() {
        let c = curve(&[0.0, 1.0, -1.0, 1.0], 3);
        let height = |t: f64| 3.0 * t * (1.0 - t) * (1.0 - 2.0 * t) + t * t * t;
        let root = 18.0_f64.sqrt();
        let (top, foot) = ((9.0 - root) / 21.0, (9.0 + root) / 21.0);
        let [one] = gone(&c, [0.0, 1.0], Vec3::Z)[..] else {
            panic!()
        };
        assert!((one.after - height(top)).abs() < 1.6e-7, "{one:?}");
        assert!((one.at.z - height(foot)).abs() < 1.6e-7, "{one:?}");
    }

    #[test]
    fn a_reading_is_paid_for_and_stops() {
        let c = curve(&[0.0, 1.0, -1.0, 1.0], 3);
        let read = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let mut meter = Meter {
                budget: &mut budget,
                stop,
                steps: 0,
            };
            let found = parts(&c, [0.0, 1.0], Vec3::Z, 1e-5, &mut meter);
            (found, budget.used())
        };
        let (whole, used) = read(u64::MAX, &Stop::new());
        assert_eq!(whole.unwrap().len(), 1);
        assert!(read(used, &Stop::new()).0.is_ok());
        for grant in 0..used {
            let spent = read(grant, &Stop::new()).0.unwrap_err();
            assert!(spent.spent(), "{grant} of {used}: {spent}");
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(read(used, &stop).0, Err(LocalError::Stopped)));
    }

    /// Each change is paid for before it is read: four times as many cost four times as much, a grant one
    /// short ends it, and so does a stop set on the way.
    #[test]
    fn the_history_is_paid_for_and_stops() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let size = [scx_num::units::Length::from_mm(1.0); 3];
        let block =
            scx_make::block(&scx_num::frame::Frame::WORLD, size, &mut plain.cx(&doc)).unwrap();
        let edge = block.body.edges().next().unwrap().id();
        let read = |n: usize, grant: u64, stop: &Stop| {
            let mut changes = EntityChanges::<EdgeId>::default();
            changes.removed = vec![edge; n];
            let mut budget = Budget::new(grant);
            let mut meter = Meter {
                budget: &mut budget,
                stop,
                steps: 0,
            };
            let found = history(&changes, &mut meter).map(|k| k.of(edge).count());
            (found, budget.used())
        };
        for n in [50, 200] {
            let units = u64::try_from(n).unwrap();
            let (found, used) = read(n, units, &Stop::new());
            assert_eq!((found.unwrap(), used), (0, units));
            assert!(read(n, units - 1, &Stop::new()).0.unwrap_err().spent());
            let stop = Stop::new();
            let ((found, used), _) =
                crate::crossing::paid::with(&stop, n / 2, || read(n, u64::MAX, &stop));
            assert!(matches!(found, Err(LocalError::Stopped)));
            assert_eq!(used, units / 2);
        }
    }

    /// Two falls of one edge never become one part, and a fall on another edge goes with the nearer.
    #[test]
    fn a_part_is_what_two_edges_of_one_bent_face_show() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let size = [scx_num::units::Length::from_mm(1.0); 3];
        let block =
            scx_make::block(&scx_num::frame::Frame::WORLD, size, &mut plain.cx(&doc)).unwrap();
        let f: Vec<FaceId> = block.body.faces().map(Face::id).collect();
        let shown = |edge: usize, wall: usize, low: f64, after: f64| Shown {
            edge,
            walls: BTreeSet::from([f[wall]]),
            bent: true,
            gone: Gone {
                after,
                low,
                at: Point3::new(0.0, 0.0, low),
                on: [0.0; 2],
            },
            still: true,
        };
        let parts = |list: &[Shown]| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut meter = Meter {
                budget: &mut budget,
                stop: &stop,
                steps: 0,
            };
            parts_of(list, &mut meter).unwrap()
        };
        let mut list = [
            shown(0, 0, -2.0, 1.0),
            shown(0, 0, -1.0, 1.5),
            shown(1, 0, -1.0, 1.4),
            shown(2, 1, -1.0, 1.4),
        ];
        assert_eq!(parts(&list), [0, 1, 1, 3]);
        // the face isn't shown to bend at one of the two
        list[2].bent = false;
        assert_eq!(parts(&list), [0, 1, 2, 3]);
        // the heights do not overlap
        let apart = [shown(0, 0, -2.0, 1.0), shown(1, 0, 1.2, 1.4)];
        assert_eq!(parts(&apart), [0, 1]);
    }
}
