// Written for solidcorex. Apache-2.0.
//! Two loops of a plane face that touch at one point, joined there (the pin's
//! `touches_of_parting_walls`, solidcraft#32232, row PF10293).
//!
//! A side drafted until its top edge just meets a hole's rim leaves the top with two loops that
//! touch. The walls below stay apart, so the body is whole and the top is pinched at that point,
//! as when the hole is drilled after the draft. Both edges are cut at the touch and the two loops
//! become one there, which passes the shared vertex twice (a body has no vertex on two loops of a
//! face).
//!
//! - **A touch** is a nearest approach of two edges, their tangents parallel, whose gap or overlap
//!   is thinner than the resolution. What is exactly the resolution stays: a wall that thick is a
//!   wall, and a cut that deep a cut.
//!   So is one whose edges overlap by less, where the walls lean so little from each other that
//!   they cut each other as deep as the resolution under the face. Each limit is the resolution
//!   less the error of that one comparison.
//! - **A vertex at the touch** (a hole's seam) is the shared vertex: an edge that ends within the
//!   resolution of the touch is not cut, for its piece would be thinner than what a body holds.
//!   The pin refuses a touch there (`LoopCrossing::AtLoopVertex`).
//! - **The walls** across the two edges have to part from the touch on: they leave the face on
//!   opposite sides of it, or on one side with the material between them growing. Their surfaces
//!   are then met over both faces. A part of their meet on both that is not proved to stay whole
//!   within the zone about the face's plane, or a meet not decided, leaves the face as it is, for
//!   the caller to refuse or cut.

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::BoxTree;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Draft, Edge, EdgeId, EdgeShape, Face, FaceId, LoopRecord, VertexId};
use scx_curve::{Curve, CurveError, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{PlanarError, Segment};
use scx_surface::Surface;

use super::{Resolved, absent, merge_into, pay, pay_uses, units};
use crate::error::{LocalDefect, LocalError};
use crate::least_gap::LeastGap;
use crate::loops::{place_error, plane_use_pieces, seg_box};
use crate::replace::LOOP_BOX_PAD;

/// Newton's steps to a nearest approach: quadratic from a start within the resolution of it.
const STEPS: usize = 24;

/// Where a touch stands on one of its edges.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Place {
    /// Inside the edge, at this parameter.
    Inside(EdgeId, f64),
    /// At this vertex of it.
    End(VertexId),
}

/// Two loops' touch on a face.
struct Touch {
    face: FaceId,
    at: Point3,
    places: [Place; 2],
}

/// How deep two walls may meet under a face at their touch and still only touch
/// ([`crate::draft::sections_meet`]): less than `depth` off the plane through `at` square to
/// `normal`, on either side.
#[derive(Clone, Copy, Debug)]
pub(crate) struct AtTouch {
    at: Point3,
    normal: UnitVec3,
    depth: f64,
}

impl AtTouch {
    /// Whether `p`, a point on no curve, is within the touch, by more than the error of its
    /// height: what is as deep as `depth` is not.
    pub(crate) fn holds(&self, p: Point3) -> bool {
        let n = self.normal.as_vec();
        let size = |q: Point3| (q.x * n.x).abs() + (q.y * n.y).abs() + (q.z * n.z).abs();
        let error = 8.0 * f64::EPSILON * (size(p) + size(self.at));
        (p - self.at).dot(n).abs() + error < self.depth
    }

    /// Whether all of `c` from `lo` to `hi` is within the touch: the outer limits of how far it
    /// reaches off the face are, read from what the curve stores, as a place's own coordinates are
    /// rounded already. `false` where it may reach `depth`, or no limits are found.
    ///
    /// # Errors
    ///
    /// The stop flag and an exhausted budget.
    pub(crate) fn holds_all(
        &self,
        c: &Curve,
        (lo, hi): (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LocalError> {
        let n = self.normal.as_vec();
        let reach = c.reach_along_within((lo, hi), n, self.at, budget, stop)?;
        Ok(reach.is_some_and(|[low, high]| low.lo > -self.depth && high.hi < self.depth))
    }
}

/// `body` with the touching loops of each plane face of `faces` joined at their touches (module
/// docs); `None` where there are none. A face where two walls cut each other under edges that
/// overlap by less than the resolution goes to `cut`. All of its work is on `budget`.
///
/// # Errors
///
/// The stop flag, an exhausted budget and the draft's defects.
pub(super) fn joined(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    cut: &mut BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let mut found: Vec<Touch> = Vec::new();
    let mut gaps = LeastGap::new(body);
    for &f in faces {
        // A face of one loop has nothing to read, and nothing to pay for.
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        let Some(face) = body.face(f) else {
            continue;
        };
        touches_of(&mut gaps, body, face, (&mut found, cut), budget, cx.stop)?;
    }
    if found.is_empty() {
        return Ok(None);
    }
    // The body is copied, and gone over once more to finish it: every slot, empty ones too.
    let edges = body.edge_slots();
    let slots =
        body.region_slots() + body.shell_slots() + body.face_slots() + edges + body.vertex_slots();
    pay(budget, cx.stop, units(slots).saturating_mul(2))?;
    let mut draft = body.edit();
    // Each touch splits two edges at most.
    let size = units(edges + 2 * found.len());
    if !join(&mut draft, &found, size, budget, cx.stop)? {
        return Ok(None);
    }
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    Ok(Some(Done::new(made, changes, Report::empty(0))))
}

/// The pairs of uses of `face`, of two loops, with segments whose boxes are within the resolution,
/// each with the least error of their separation ([`scx_planar::separation_error`]; 0 where no
/// place tells it); none where the loops bound a region as they are.
// perf: a face of two loops or more is read into one box tree, and where two loops' boxes meet
// it is read as a region once more, beside [`super::loops_cross_within`].
fn near_uses(
    gaps: &mut LeastGap<'_>,
    face: Face<'_>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<(usize, usize), f64>, LocalError> {
    let none = BTreeMap::new();
    let (Surface::Plane(plane), true) = (face.surface(), face.loops().len() >= 2) else {
        return Ok(none);
    };
    pay_uses(face, budget, stop)?;
    let Some(pieces) = plane_use_pieces(face, None) else {
        return Ok(none);
    };
    let zone = res.zone().mm();
    // Every segment with its loop and its use, counted over the whole face.
    let mut segs: Vec<(usize, usize, Segment)> = Vec::new();
    let mut boxes: Vec<Extent2d> = Vec::new();
    let mut at = 0;
    for (l, lp) in pieces.iter().enumerate() {
        pay(budget, stop, units(lp.len()))?;
        for u in lp {
            for s in u {
                let b = seg_box(s, LOOP_BOX_PAD * zone);
                let Some(b) = Extent2d::from_bounds(b[0], b[2], b[1], b[3]) else {
                    return Ok(none);
                };
                segs.push((l, at, *s));
                boxes.push(b);
            }
            at += 1;
        }
    }
    let met = BoxTree::new(&boxes).self_pairs_until(0.0, || pay(budget, stop, 1))?;
    let error = place_error(plane.frame());
    let mut near: BTreeMap<(usize, usize), Option<f64>> = BTreeMap::new();
    for (i, j) in met {
        let (Some((la, a, sa)), Some((lb, b, sb))) = (segs.get(i), segs.get(j)) else {
            continue;
        };
        if la == lb {
            continue;
        }
        pay(budget, stop, 1)?;
        let (key, [sa, sb]) = if a < b {
            ((*a, *b), [sa, sb])
        } else {
            ((*b, *a), [sb, sa])
        };
        let e = scx_planar::separation_error(sa, sb, zone, &error);
        let least = near.entry(key).or_default();
        *least = match (*least, e) {
            (Some(x), Some(y)) => Some(x.min(y)),
            (x, y) => x.or(y),
        };
    }
    if near.is_empty() {
        return Ok(none);
    }
    let mut loops = pieces
        .into_iter()
        .map(|l| l.into_iter().flatten().collect());
    let outer = loops.next().unwrap_or_default();
    let bound = gaps.bounds_by(face, (outer, loops.collect()), |n| pay(budget, stop, n))?;
    Ok(match bound {
        Err(PlanarError::Crossing { .. } | PlanarError::Touching { .. }) => near
            .into_iter()
            .map(|(k, e)| (k, e.unwrap_or(0.0)))
            .collect(),
        _ => none,
    })
}

/// The touches of `face`'s loops with one another, added to `found`.
fn touches_of(
    gaps: &mut LeastGap<'_>,
    body: &Brep,
    face: Face<'_>,
    (found, cut): (&mut Vec<Touch>, &mut BTreeSet<FaceId>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LocalError> {
    let zone = body.resolution().zone().mm();
    let near = near_uses(gaps, face, body.resolution(), budget, stop)?;
    if near.is_empty() {
        return Ok(());
    }
    // Each edge of the face with its sense there.
    pay_uses(face, budget, stop)?;
    let uses: Vec<(Edge<'_>, Sense)> = face.uses().map(|u| (u.edge(), u.sense())).collect();
    for ((i, j), error) in near {
        let (Some(&(a, sa)), Some(&(b, _))) = (uses.get(i), uses.get(j)) else {
            continue;
        };
        pay(budget, stop, 1)?;
        if a.ends().iter().any(|v| b.ends().contains(v)) {
            continue;
        }
        for near in approaches(a, b, face, zone, budget, stop)? {
            let [Some(x), Some(y)] = [across(a, face.id()), across(b, face.id())] else {
                continue;
            };
            let mut feet = [Point2::ORIGIN; 2];
            for ((foot, wall), p) in feet.iter_mut().zip([x, y]).zip(near.p) {
                let wall = body.face(wall).ok_or_else(|| absent(wall.into()))?;
                *foot = wall
                    .surface()
                    .invert(p, None, None, budget, stop)?
                    .foot()
                    .at;
            }
            let excused = match near.walls_part(body, face, (a, sa), b, (feet, error)) {
                Some(Meets::Touch(at)) => at,
                Some(Meets::Cut) => {
                    cut.insert(face.id());
                    continue;
                }
                None => continue,
            };
            match crate::draft::walls_meet(body, [x, y], &excused, budget, stop) {
                Ok(false) => {}
                // Two nets whose section is not decided: the face is left as it is, for the
                // caller's checks to judge.
                Ok(true) => continue,
                Err(e) if e.kind() == ErrorKind::Unsupported => continue,
                Err(e) => return Err(e),
            }
            let places = near.places(a, b, zone);
            pay(budget, stop, units(found.len()))?;
            let same = |t: &Touch| t.places == places || t.at.distance(near.at()) <= zone;
            if !found.iter().any(same) {
                found.push(Touch {
                    face: face.id(),
                    at: near.at(),
                    places,
                });
            }
        }
    }
    Ok(())
}

/// The one face across `e` from `f`.
fn across(e: Edge<'_>, f: FaceId) -> Option<FaceId> {
    let mut others = e.fins().map(|x| x.face).filter(|&g| g != f);
    let g = others.next()?;
    others.next().is_none().then_some(g)
}

/// How two walls meet at a nearest approach of their edges ([`Approaching::walls_part`]).
enum Meets {
    /// They touch.
    Touch(AtTouch),
    /// Their edges overlap by less than the resolution, but the walls, leaning little from each
    /// other, by as much or more down from the face: they cut each other.
    Cut,
}

/// A nearest approach of two edges: each one's parameter and point.
struct Approaching {
    t: [f64; 2],
    p: [Point3; 2],
}

impl Approaching {
    fn at(&self) -> Point3 {
        self.p[0].midpoint(self.p[1])
    }

    /// Where it stands on its two edges.
    fn places(&self, a: Edge<'_>, b: Edge<'_>, zone: f64) -> [Place; 2] {
        let ([s, t], [p, q]) = (self.t, self.p);
        [(a, s, p), (b, t, q)].map(|(e, t, p)| {
            let ends = [e.start(), e.end()];
            ends.iter()
                .find(|v| v.point().distance(p) <= zone)
                .map_or_else(|| Place::Inside(e.id(), t), |v| Place::End(v.id()))
        })
    }

    /// How the two walls across edges `a` (used with sense `sa` by `face`) and `b` meet here:
    /// `None` where the edges are no nearer than the resolution, or the walls hang on one side
    /// of the face with no more material between them farther down. `feet` are its places on the
    /// walls, `error` that of the edges' separation, by which one exactly the resolution stays.
    fn walls_part(
        &self,
        body: &Brep,
        face: Face<'_>,
        (a, sa): (Edge<'_>, Sense),
        b: Edge<'_>,
        (feet, error): ([Point2; 2], f64),
    ) -> Option<Meets> {
        let Surface::Plane(plane) = face.surface() else {
            return None;
        };
        let zone = body.resolution().zone().mm();
        let square = plane.frame().z();
        let normal = square.as_vec();
        // Into the face from edge `a`: a loop runs with its face on its left.
        let into = normal
            .cross(tangent(a, self.t[0])? * sa.sign())
            .normalized()?
            .as_vec();
        let gap = (self.p[1] - self.p[0]).dot(into);
        if gap.abs() >= zone - error {
            return None;
        }
        // How far each wall runs into the face for each unit it goes off it, and on which side.
        let run = |e: Edge<'_>, t: f64, foot: Point2| {
            let wall = body.face(across(e, face.id())?)?;
            let down = wall_direction(wall, e, t, foot)?;
            let off = down.dot(normal);
            (off.abs() > 1e-9).then(|| (off, down.dot(into) / off.abs()))
        };
        let ((off_a, run_a), (off_b, run_b)) =
            (run(a, self.t[0], feet[0])?, run(b, self.t[1], feet[1])?);
        if off_a * off_b > 0.0 {
            let grows = run_b - run_a;
            if grows <= 1e-9 {
                return None;
            }
            // How deep under the face they cut each other where both run straight down from the
            // edges; a wall that bends is held to the same depth by [`AtTouch`] over the whole
            // of their meet. The overlap's error is as much deeper, and the lean's own is of
            // the rounding of the two runs.
            let deep = (-gap).max(0.0) / grows;
            let lean = 4.0 * f64::EPSILON * (run_a.abs() + run_b.abs()) / grows;
            if deep >= zone - (error / grows + lean * zone) {
                return Some(Meets::Cut);
            }
        }
        Some(Meets::Touch(AtTouch {
            at: self.at(),
            normal: square,
            depth: zone,
        }))
    }
}

/// The unit tangent of edge `e` at `t`.
fn tangent(e: Edge<'_>, t: f64) -> Option<Vec3> {
    let EdgeShape::Curve { curve, .. } = e.shape() else {
        return None;
    };
    let [d] = curve.jet::<1>(t, Approach::Above).d;
    Some(d.normalized()?.as_vec())
}

/// The direction face `wall` leaves its edge `e` in, at the edge's parameter `t` and the wall's
/// `uv`.
fn wall_direction(wall: Face<'_>, e: Edge<'_>, t: f64, uv: Point2) -> Option<Vec3> {
    let used = e.fins().find(|x| x.face == wall.id())?;
    let n = wall.surface().normal(uv, [Approach::Above; 2])?;
    Some(n.as_vec().cross(tangent(e, t)? * used.sense.sign()))
}

/// Where edges `a` and `b` of `face` come nearest each other, their tangents parallel, from each
/// place where they are within the resolution.
fn approaches(
    a: Edge<'_>,
    b: Edge<'_>,
    face: Face<'_>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Approaching>, LocalError> {
    let (
        EdgeShape::Curve {
            curve: ca,
            interval: ia,
        },
        EdgeShape::Curve {
            curve: cb,
            interval: ib,
        },
    ) = (a.shape(), b.shape())
    else {
        return Ok(Vec::new());
    };
    let Surface::Plane(plane) = face.surface() else {
        return Ok(Vec::new());
    };
    let normal = plane.frame().z().as_vec();
    let met = match ca.meetings(*ia, cb, *ib, zone, budget, stop) {
        Ok(m) => m,
        Err(e @ (CurveError::Stopped | CurveError::Exhausted(_))) => return Err(e.into()),
        Err(_) => return Ok(Vec::new()),
    };
    let mut out: Vec<Approaching> = Vec::new();
    for m in &met.meets {
        let start = match m {
            Meeting::Point { t, .. } => *t,
            Meeting::Overlap { over, .. } => [over[0].mid(), over[1].mid()],
        };
        let Some(t) = nearest([ca, cb], start, normal) else {
            continue;
        };
        let (Some(ta), Some(tb)) = (on(ca, *ia, t[0], zone), on(cb, *ib, t[1], zone)) else {
            continue;
        };
        let p = [ca.point(ta), cb.point(tb)];
        if !out.iter().any(|x| x.p[0].distance(p[0]) <= zone) {
            out.push(Approaching { t: [ta, tb], p });
        }
    }
    Ok(out)
}

/// The parameters near `t` where the two plane curves' tangents are parallel and each point is
/// square across from the other: Newton's method. `None` where it does not settle, as for two
/// lines.
fn nearest(curves: [&Curve; 2], t: [f64; 2], normal: Vec3) -> Option<[f64; 2]> {
    let [mut s, mut t] = t;
    for _ in 0..STEPS {
        let (a, b) = (
            curves[0].jet::<2>(s, Approach::Above),
            curves[1].jet::<2>(t, Approach::Above),
        );
        let ([a1, a2], [b1, b2]) = (a.d, b.d);
        let w = curves[1].point(t) - curves[0].point(s);
        let f = [w.dot(a1), normal.dot(a1.cross(b1))];
        let m = [
            [w.dot(a2) - a1.dot(a1), b1.dot(a1)],
            [normal.dot(a2.cross(b1)), normal.dot(a1.cross(b2))],
        ];
        let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
        let step = [
            (f[1] * m[0][1] - f[0] * m[1][1]) / det,
            (f[0] * m[1][0] - f[1] * m[0][0]) / det,
        ];
        if !step.iter().all(|x| x.is_finite()) {
            return None;
        }
        s += step[0];
        t += step[1];
        // The steps shrink by their squares: after one this short the place is as near as it gets.
        let small = |d: f64, x: f64| d.abs() <= 1e-9 * x.abs().max(1.0);
        if small(step[0], s) && small(step[1], t) {
            return Some([s, t]);
        }
    }
    None
}

/// `t` as a parameter of curve `c` over `over`: turned by the curve's period into it, or its end
/// where the point is within the resolution of that; `None` off it.
fn on(c: &Curve, over: Extent1d, t: f64, zone: f64) -> Option<f64> {
    let turned = match c {
        Curve::Circle(_) | Curve::Ellipse(_) => t - TAU * ((t - over.min()) / TAU).floor(),
        _ => t,
    };
    if turned >= over.min() && turned <= over.max() {
        return Some(turned);
    }
    let p = c.point(t);
    [over.min(), over.max()]
        .into_iter()
        .find(|&end| c.point(end).distance(p) <= zone)
}

/// Each touch of `found` made one vertex of both its loops; `false` where an edge does not split.
/// `size` is how many edge slots the body has at the most, which merging two vertices goes over.
fn join(
    draft: &mut Draft,
    found: &[Touch],
    size: u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let mut cuts: BTreeMap<EdgeId, Vec<(f64, usize, usize)>> = BTreeMap::new();
    let mut at: Vec<[Option<VertexId>; 2]> = vec![[None; 2]; found.len()];
    for (k, touch) in found.iter().enumerate() {
        for (side, place) in touch.places.iter().enumerate() {
            match *place {
                Place::Inside(e, t) => cuts.entry(e).or_default().push((t, k, side)),
                Place::End(v) => {
                    if let Some(slot) = at.get_mut(k).and_then(|s| s.get_mut(side)) {
                        *slot = Some(v);
                    }
                }
            }
        }
    }
    for (e, mut here) in cuts {
        here.sort_by(|x, y| x.0.total_cmp(&y.0));
        let ts: Vec<f64> = here.iter().map(|c| c.0).collect();
        // The loops of the faces at the edge are written again with its pieces.
        pay_faces(draft, e, budget, stop)?;
        pay(budget, stop, units(ts.len()))?;
        let Ok(made) = draft.split_edge_at(e, &ts) else {
            return Ok(false);
        };
        for ((_, k, side), (v, _)) in here.into_iter().zip(made) {
            if let Some(slot) = at.get_mut(k).and_then(|s| s.get_mut(side)) {
                *slot = Some(v);
            }
        }
    }
    // A vertex that stood there stays where it is, with the edges that end at it.
    for (touch, vs) in found.iter().zip(at) {
        let [Some(a), Some(b)] = vs else {
            return Ok(false);
        };
        let stood = |p: &Place| matches!(p, Place::End(_));
        let (keep, gone) = if stood(&touch.places[1]) && !stood(&touch.places[0]) {
            (b, a)
        } else {
            (a, b)
        };
        if keep != gone {
            pay(budget, stop, size)?;
            merge_into(draft, [gone, keep], budget, stop)?;
        }
        if !touch.places.iter().any(stood) {
            let v = draft.vertex_mut(keep).ok_or_else(|| absent(keep.into()))?;
            v.point = touch.at;
        }
        if !one_loop(draft, touch.face, keep, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Pays for the uses of every face at edge `e`.
fn pay_faces(draft: &Draft, e: EdgeId, budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    let edge = draft.edge(e).ok_or_else(|| absent(e.into()))?;
    for x in edge.fins() {
        let face = draft.face(x.face).ok_or_else(|| absent(x.face.into()))?;
        for lp in &face.record().loops {
            pay(budget, stop, units(lp.uses.len()))?;
        }
    }
    Ok(())
}

/// The loops of face `f` through `v` made one, run one after the other from there: the first of
/// them keeps its place, so an outer loop stays the first. `false` for a loop with a use that is
/// not of the draft.
fn one_loop(
    draft: &mut Draft,
    f: FaceId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let record = draft.face(f).ok_or_else(|| absent(f.into()))?.record();
    let mut loops: Vec<LoopRecord> = Vec::with_capacity(record.loops.len());
    let mut through: Option<usize> = None;
    for lp in &record.loops {
        pay(budget, stop, units(lp.uses.len()))?;
        let mut starts = None;
        for (i, u) in lp.uses.iter().enumerate() {
            let Some(e) = draft.edge(u.edge) else {
                return Ok(false);
            };
            if e.geometry().start(u.sense) == v {
                starts = Some(i);
                break;
            }
        }
        let Some(i) = starts else {
            loops.push(lp.clone());
            continue;
        };
        let mut uses = lp.uses.clone();
        uses.rotate_left(i);
        if let Some(first) = through.and_then(|k| loops.get_mut(k)) {
            first.uses.extend(uses);
        } else {
            through = Some(loops.len());
            loops.push(LoopRecord::new(uses));
        }
    }
    draft
        .edit_face(f, |rec| rec.loops = loops)
        .ok_or_else(|| absent(f.into()))?;
    Ok(true)
}

#[cfg(test)]
mod tests;
