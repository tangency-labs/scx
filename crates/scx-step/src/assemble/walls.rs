// Written for solidcorex. Apache-2.0.
//! Walls a writer left out of a shallow step, built again (the pin's `assembly::walls`, with
//! the geometry of its `eval::projected_wall`). Some writers leave out the side walls of a step
//! they find too shallow to matter (a pocket, a boss or a flat a fraction of a mm deep): the
//! step's floor is then bounded directly by the edges of the face above it, so each of those
//! edges lies on the face above and the depth of the step off the floor. The shell is still
//! closed (each edge is used once by each face), but the floor's edges lie too far off its
//! surface for any raise to cover ([`BuildError::GapPastBody`]), so the body was refused.
//!
//! Where the floor is a plane and each such edge is a line or a circular arc that the floor's
//! normal moves onto the floor's plane as a curve of the same kind, the wall is the surface that
//! move sweeps: a plane through a line, or through an arc whose plane holds the normal (a flat
//! cut on a cylinder, bounded by the cylinder's arcs), and a cylinder about the normal through
//! an arc about it (a pocket's round corner). The floor takes the moved edge, the wall takes
//! the edge and the moved edge with a straight edge along the normal at each end that moved,
//! and the solid is closed with exact geometry: every edge lies on both its faces. The material
//! the writer meant is unchanged, for a wall along the normal (the step's own) adds nothing to
//! it.
//!
//! Only a floor that would otherwise be refused is touched, and only where each of its edges
//! that lies too far off is one such edge, used by one other face, lying at most
//! [`MAX_WALL_HEIGHT`] off, and the wall it would get stands across that other face at a
//! crease (as a step's wall meets the face above it). A face whose surface only lies off its
//! edges, as a lid written off the rim of its can, would get a wall that carries the can's own
//! wall on past the rim: that is no step, and like any other floor it keeps the refusal.
//!
//! Differs from the pin: an edge is too far off where the gaps step would refuse it (its height
//! past the body's size over [`MAX_ACCURACY_RATIO`], the bound [`BuildError::GapPastBody`]
//! uses), where the pin takes its own largest tolerance over its gap margin (an SMLib cap). So
//! a 0.1 mm pocket in a 40 mm block, which the pin reads with its floor's edges raised to
//! 0.15 mm, gets its walls here, as the deeper ones do in both (the body is exact either way;
//! here no edge is raised).
//!
//! [`BuildError::GapPastBody`]: crate::BuildError::GapPastBody

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};
use std::collections::BTreeMap;

use scx_brep::{EdgeGeom, EdgeId, EdgeShape, VertexId, VertexRecord};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Plane, Surface};

use super::{Assembler, EdgeIn, FaceIn, Result, edge_in_box};
use crate::import::{BuildError, GeomCause, Note};

/// The highest wall (mm) built again between a floor and the edges it was given: a step a few
/// mm deep at most (the pin's `MAX_WALL_HEIGHT`). An edge further off its face is no missing
/// wall, and the face keeps its refusal.
pub(crate) const MAX_WALL_HEIGHT: f64 = 5.0;
/// The cosine of the least angle (45 degrees) a wall built again makes with the face whose edge
/// it starts from: a step's wall meets the face above it at a crease, never carrying on its
/// surface (the pin's `MIN_WALL_ANGLE_COS`).
const MIN_WALL_ANGLE_COS: f64 = FRAC_1_SQRT_2;
/// How many times the body's allowance an edge must lie off its floor to be a step's (the pin's
/// `100.0 * self.tol` in `plan_walls`): nearer, it is no wall left out.
const LEAST_STEP_ALLOWANCES: f64 = 100.0;

/// The geometry a floor's edge sweeps moved along the floor's normal onto it (the pin's
/// `ProjectedWall`).
#[derive(Debug)]
struct Wall {
    /// The surface holding the edge and its moved copy.
    surface: Surface,
    /// The moved circle, or `None` for the line between the moved ends.
    projected: Option<Curve>,
    /// Whether the wall's outward normal is the surface's natural normal where the edge runs
    /// the way its curve does.
    natural_forward: bool,
    /// The edge's point furthest off the floor.
    at: Point3,
    /// The surface's natural unit normal at `at`.
    normal: Vec3,
}

/// One edge of the floor to be given a wall.
struct Planned {
    /// The loop and the place in it of the floor's use.
    bound: usize,
    place: usize,
    edge: EdgeId,
    /// The floor's use's sense about the floor's normal.
    sense: Sense,
    wall: Wall,
    height: f64,
}

impl Assembler<'_> {
    /// Each planar face whose edges lie further off it than the gaps step allows, where every
    /// such edge is a step's edge with its wall left out (see the module's notes), given those
    /// walls, with a [`Note::WallsRebuilt`] each (the pin's `rebuild_missing_walls`).
    pub(super) fn walls(&mut self, budget: &mut Budget, stop: &Stop) -> Result<()> {
        let mut uses: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
        for (fi, f) in self.faces.iter().enumerate() {
            for &(e, _) in f.loops.iter().flatten() {
                uses.entry(e).or_default().push(fi);
            }
        }
        // The body's size as the gaps step takes it: the diagonal of its edges' box.
        let Some(size) = self
            .edges
            .iter()
            .filter_map(edge_in_box)
            .reduce(Extent3d::union)
            .map(|b| b.size().length())
        else {
            return Ok(());
        };
        // Every floor's walls are chosen against the topology as read: competing floors that
        // need walls from the same edge have no one repair, in either face order.
        let mut plans = Vec::new();
        let mut claims: BTreeMap<EdgeId, usize> = BTreeMap::new();
        for fi in 0..self.faces.len() {
            let Some(plan) = self.plan_walls(fi, &uses, size, budget, stop) else {
                continue;
            };
            for p in &plan {
                *claims.entry(p.edge).or_default() += 1;
            }
            plans.push((fi, plan));
        }
        for (fi, plan) in plans {
            if plan.iter().any(|p| claims.get(&p.edge) != Some(&1)) {
                continue;
            }
            let highest = plan.iter().map(|p| p.height).fold(0.0, f64::max);
            let walls = plan.len();
            self.build_walls(fi, plan)?;
            let face = self.faces.get(fi).map_or(0, |f| f.entity);
            self.notes.push(Note::WallsRebuilt {
                face,
                walls,
                highest,
            });
        }
        Ok(())
    }

    /// The edges of face `fi` that lie off it as a step's edges whose walls were left out, when
    /// every edge too far off it is one, the face is a plane, and each vertex those edges move
    /// is moved with all its edges in the face; else `None` (the pin's `plan_walls`).
    fn plan_walls(
        &self,
        fi: usize,
        uses: &BTreeMap<EdgeId, Vec<usize>>,
        size: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Vec<Planned>> {
        let face = self.faces.get(fi)?;
        let Surface::Plane(floor) = &face.surface else {
            return None;
        };
        let (o, n) = (floor.frame().origin(), *floor.frame().z());
        let allowance = self.allowance();
        // Past the body: the gaps step's refusal ([`BuildError::GapPastBody`]).
        let past = |gap: f64| gap * MAX_ACCURACY_RATIO > size;
        let mut plan = Vec::new();
        for (bound, l) in face.loops.iter().enumerate() {
            for (place, &(e, sense)) in l.iter().enumerate() {
                let edge = self.edges.iter().find(|x| x.id == e)?;
                let Some(heights @ [[_, lo], [_, hi]]) =
                    height_extrema(&edge.curve, edge.interval, o, n)
                else {
                    // A kind with no closed form: its hull's heights bound it.
                    let [lo, hi] = height_range(&edge.curve, edge.interval, o, n)?;
                    if past(lo.abs().max(hi.abs())) {
                        return None;
                    }
                    continue;
                };
                let gap = lo.abs().max(hi.abs());
                if !past(gap) {
                    continue;
                }
                let other = match uses.get(&e)?.as_slice() {
                    [a, b] if *a == fi && *b != fi => *b,
                    [a, b] if *b == fi && *a != fi => *a,
                    _ => return None,
                };
                if gap > MAX_WALL_HEIGHT || gap <= LEAST_STEP_ALLOWANCES * allowance {
                    return None;
                }
                // An edge read as a copy of another bounds a wedge of its own ([`Self::wedges`]):
                // no step's edge.
                if self
                    .copies
                    .iter()
                    .any(|c| c.0 == edge.entity || c.1 == edge.entity)
                {
                    return None;
                }
                let wall = wall(&edge.curve, edge.interval, o, n, heights, allowance)?;
                let support = &self.faces.get(other)?.surface;
                if !wall.stands_across(support, size / MAX_ACCURACY_RATIO, budget, stop)? {
                    return None;
                }
                plan.push(Planned {
                    bound,
                    place,
                    edge: e,
                    sense,
                    wall,
                    height: gap,
                });
            }
        }
        if plan.is_empty() {
            return None;
        }
        // A vertex that moves moves for every edge of the face at it: else the face's loop
        // parts.
        let planned_ends: Vec<VertexId> = plan
            .iter()
            .filter_map(|p| self.edges.iter().find(|x| x.id == p.edge))
            .flat_map(|x| x.ends)
            .collect();
        for &(e, _) in face.loops.iter().flatten() {
            if plan.iter().any(|p| p.edge == e) {
                continue;
            }
            let edge = self.edges.iter().find(|x| x.id == e)?;
            for v in edge.ends {
                if planned_ends.contains(&v) && self.moves(v, o, n).is_some() {
                    return None;
                }
            }
        }
        Some(plan)
    }

    /// Where vertex `v` moves along the normal `n` onto the plane through `o`, when it lies off
    /// by more than the body's allowance (`None` where it does not move, or for a vertex the
    /// assembly does not hold).
    fn moves(&self, v: VertexId, o: Point3, n: Vec3) -> Option<Point3> {
        let (q, h) = project(self.vertex_point(v)?, o, n);
        (h.abs() > self.allowance()).then_some(q)
    }

    /// The walls of face `fi` for its planned edges: each edge's moved copy put in the face in
    /// its place, the edge and its copy joined by a wall with a straight edge at each end that
    /// moved (the pin's `build_walls`).
    fn build_walls(&mut self, fi: usize, plan: Vec<Planned>) -> Result<()> {
        let Some(floor) = self.faces.get(fi) else {
            return Ok(());
        };
        let (entity, shell) = (floor.entity, floor.shell);
        let Surface::Plane(plane) = floor.surface else {
            return Ok(());
        };
        let (o, n) = (plane.frame().origin(), *plane.frame().z());
        // A line's span from its start to its end ([`Line::through`]).
        let Some(unit) = Extent1d::new(0.0, 1.0) else {
            return Ok(());
        };
        // Each vertex that moves: its copy on the plane, and the straight edge from it to that
        // where an open edge ends at it (a closed edge's wall is a band, with no edge across).
        let mut copies: BTreeMap<VertexId, VertexId> = BTreeMap::new();
        let mut rises: BTreeMap<VertexId, EdgeId> = BTreeMap::new();
        for p in plan {
            let Some(edge) = self.edges.iter().find(|x| x.id == p.edge) else {
                continue;
            };
            let (key, interval, [v0, v1]) = (edge.entity, edge.interval, edge.ends);
            let refused = |e| BuildError::Geometry {
                entity: key,
                cause: GeomCause::Curve(e),
            };
            let closed = v0 == v1;
            let mut ends = [v0, v1];
            for end in &mut ends {
                let v = *end;
                let Some(at) = self.vertex_point(v) else {
                    continue;
                };
                let copy = if let Some(&c) = copies.get(&v) {
                    c
                } else {
                    let Some(q) = self.moves(v, o, n) else {
                        continue;
                    };
                    let c = self.draft.add_vertex(VertexRecord::new(q))?;
                    let vkey = self.vertices.iter().find(|x| x.1 == v).map_or(key, |x| x.0);
                    // Measured by the gaps step as the file's vertices are.
                    self.vertices.push((vkey, c, q));
                    copies.insert(v, c);
                    c
                };
                if !closed && !rises.contains_key(&v) {
                    let q = self.vertex_point(copy).unwrap_or(at);
                    let line = Line::through(at, q).map_err(refused)?;
                    let rise = self.add_built_edge(key, Curve::Line(line), unit, [v, copy])?;
                    rises.insert(v, rise);
                }
                *end = copy;
            }
            let (a, b) = (
                self.vertex_point(ends[0]).unwrap_or(o),
                self.vertex_point(ends[1]).unwrap_or(o),
            );
            let (curve, span) = match p.wall.projected {
                Some(c) => (c, interval),
                None => (Curve::Line(Line::through(a, b).map_err(refused)?), unit),
            };
            let copy = self.add_built_edge(key, curve, span, ends)?;
            // The floor takes the copy in the edge's place, the same way along.
            if let Some(u) = self
                .faces
                .get_mut(fi)
                .and_then(|f| f.loops.get_mut(p.bound))
                .and_then(|l| l.get_mut(p.place))
            {
                *u = (copy, p.sense);
            }
            // The wall runs along the edge as the floor did (an edge's two faces run along it
            // opposite ways, seen from outside), round by the rise at its end, back along the
            // copy and up the rise at its start: about the wall's outward normal, which is the
            // floor's normal turned by the step's side (the pin's `outward`).
            let s = p.sense;
            let (start, end) = if s == Sense::Forward {
                (v0, v1)
            } else {
                (v1, v0)
            };
            let loops = if closed {
                // A closed edge: the wall is a band between it and its copy, two loops.
                vec![vec![(p.edge, s)], vec![(copy, s.reversed())]]
            } else {
                let mut walk = vec![(p.edge, s)];
                walk.extend(rises.get(&end).map(|&r| (r, Sense::Forward)));
                walk.push((copy, s.reversed()));
                walk.extend(rises.get(&start).map(|&r| (r, Sense::Reversed)));
                vec![walk]
            };
            let natural = p.wall.natural_forward == (s == Sense::Forward);
            let bounded = matches!(p.wall.surface, Surface::Plane(_));
            self.faces.push(FaceIn {
                entity,
                shell,
                surface: p.wall.surface,
                natural,
                bounded,
                marked: false,
                loops,
                points: Vec::new(),
                given: Vec::new(),
                id: None,
            });
        }
        Ok(())
    }

    /// A new edge on `curve` over `interval` between `ends`, which the build adds (not the
    /// file's), under the key `entity`.
    fn add_built_edge(
        &mut self,
        entity: u64,
        curve: Curve,
        interval: Extent1d,
        ends: [VertexId; 2],
    ) -> Result<EdgeId> {
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            },
            ends,
        ))?;
        self.edges.push(EdgeIn {
            entity,
            id,
            curve,
            interval,
            ends,
            file: false,
            owed: None,
        });
        Ok(id)
    }
}

impl Wall {
    /// Whether the wall stands at least `MIN_WALL_ANGLE_COS.acos()` away from `support` at the
    /// edge's point furthest off the floor, with that point within `reach` of the support
    /// (`None` beyond it, or where the support has no foot or normal there).
    fn stands_across(
        &self,
        support: &Surface,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<bool> {
        let foot = support
            .invert(self.at, None, None, budget, stop)
            .ok()?
            .into_foot();
        if foot.distance.is_nan() || foot.distance > reach {
            return None;
        }
        let normal = support.normal(foot.at, [Approach::Above; 2])?;
        Some(normal.dot(self.normal).abs() <= MIN_WALL_ANGLE_COS)
    }
}

/// A point moved along the unit normal `n` onto the plane through `o`, and its signed height
/// above it (the pin's `projected_wall::project`).
fn project(p: Point3, o: Point3, n: Vec3) -> (Point3, f64) {
    let h = (p - o).dot(n);
    (p - n * h, h)
}

/// The least and greatest signed heights over the plane through `o` with unit normal `n` of
/// the curve over `interval`, each as `[parameter, height]`: a line's ends, or a conic's ends
/// and turns (the pin's `height_extrema`). `None` for another kind.
fn height_extrema(curve: &Curve, interval: Extent1d, o: Point3, n: Vec3) -> Option<[[f64; 2]; 2]> {
    let sample = |t: f64| {
        let h = (curve.point(t) - o).dot(n);
        h.is_finite().then_some([t, h])
    };
    let [mut min, mut max] = [sample(interval.min())?, sample(interval.max())?];
    if min[1] > max[1] {
        core::mem::swap(&mut min, &mut max);
    }
    for t in turns(curve, interval, n)?.into_iter().flatten() {
        let point = sample(t)?;
        if point[1] < min[1] {
            min = point;
        }
        if point[1] > max[1] {
            max = point;
        }
    }
    Some([min, max])
}

/// Where the curve's height along `axis` turns inside `interval`: none for a line; for a conic
/// where the derivative of `x cos t + y sin t` vanishes (the pin's `turns`). A turn within
/// rounding of an end is the end. `None` for another kind, or a conic's interval past a turn.
fn turns(curve: &Curve, interval: Extent1d, axis: Vec3) -> Option<[Option<f64>; 2]> {
    let (lo, hi) = (interval.min(), interval.max());
    if !(lo.is_finite() && hi.is_finite() && hi >= lo) {
        return None;
    }
    let (frame, [rx, ry]) = match curve {
        Curve::Line(_) => return Some([None; 2]),
        Curve::Circle(c) => {
            let r = c.radius().mm();
            (c.frame(), [r, r * c.sense().sign()])
        }
        Curve::Ellipse(e) => (
            e.frame(),
            [e.semi_x().mm(), e.semi_y().mm() * e.sense().sign()],
        ),
        _ => return None,
    };
    let slack = 32.0 * f64::EPSILON * (1.0 + lo.abs().max(hi.abs()));
    if hi - lo > TAU + slack {
        return None;
    }
    let x = frame.x().dot(axis) * rx;
    let y = frame.y().dot(axis) * ry;
    if x == 0.0 && y == 0.0 {
        return Some([None; 2]);
    }
    let t = fmath::atan2(y, x);
    Some([t, t + PI].map(|t| {
        let t = t + TAU * ((lo - t) / TAU).ceil();
        (t > lo + slack && t < hi - slack).then_some(t)
    }))
}

/// The least and greatest heights over the plane through `o` with unit normal `n` of the
/// curve over `interval`: [`height_extrema`]'s where the kind has them, else
/// [`height_range`]'s bounds (the pin's `kernel::curve_axis_range`, as its rim ordering reads
/// it).
pub(super) fn heights(curve: &Curve, interval: Extent1d, o: Point3, n: Vec3) -> Option<[f64; 2]> {
    match height_extrema(curve, interval, o, n) {
        Some([[_, lo], [_, hi]]) => Some([lo, hi]),
        None => height_range(curve, interval, o, n),
    }
}

/// Bounds on the heights over the plane through `o` with unit normal `n` of a curve with no
/// closed form for them (the pin's `kernel::curve_axis_range`): a NURBS curve's control points
/// over its own domain (its hull holds it where every weight is positive), else its certified
/// box over `interval`.
fn height_range(curve: &Curve, interval: Extent1d, o: Point3, n: Vec3) -> Option<[f64; 2]> {
    let h = |p: [f64; 3]| (Point3::new(p[0], p[1], p[2]) - o).dot(n);
    let mut range = [f64::INFINITY, f64::NEG_INFINITY];
    if let Curve::Nurbs(c) = curve
        && interval.is_contained_by(&c.domain(), 0.0)
        && c.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0))
    {
        for &p in c.points() {
            let x = h(p);
            range = [range[0].min(x), range[1].max(x)];
        }
    } else {
        let b = curve.enclose_over(interval.min(), interval.max());
        for x in [b.x.lo, b.x.hi] {
            for y in [b.y.lo, b.y.hi] {
                for z in [b.z.lo, b.z.hi] {
                    let x = h([x, y, z]);
                    range = [range[0].min(x), range[1].max(x)];
                }
            }
        }
    }
    (range[0].is_finite() && range[1].is_finite()).then_some(range)
}

/// The wall of a line or circle whose move onto the plane through `o` (unit normal `n`) closes
/// a simple boundary (the pin's `projected_wall::wall`): a cylinder about `n` through a circle
/// about it (within `reach`), else the plane through the edge and its moved chord, where the
/// edge lies in it within `reach` and its move does not turn back along the chord. `heights`
/// are [`height_extrema`]'s for the same input. `None` for an edge crossing the floor, or any
/// other.
fn wall(
    curve: &Curve,
    interval: Extent1d,
    o: Point3,
    n: Vec3,
    heights: [[f64; 2]; 2],
    reach: f64,
) -> Option<Wall> {
    let [[lo_t, lo], [hi_t, hi]] = heights;
    if !reach.is_finite() || reach < 0.0 || lo < -reach && hi > reach {
        return None;
    }
    let (t, height) = if lo.abs() > hi.abs() {
        (lo_t, lo)
    } else {
        (hi_t, hi)
    };
    let jet = curve.jet::<1>(t, Approach::Above);
    let (at, tangent) = (jet.point, jet.d[0]);
    // The wall's outward normal where the edge runs forward (the pin's `outward`).
    let outward = n.cross(tangent) * height.signum();
    if let Curve::Circle(c) = curve {
        let frame = c.frame();
        let (axis, centre, r) = (*frame.z(), frame.origin(), c.radius().mm());
        let (moved, offset) = project(centre, o, n);
        if axis.cross(n).length() * r.max(offset.abs()) <= reach {
            let radial = (at - centre) - axis * (at - centre).dot(axis);
            let normal = *radial.normalized()?;
            let copied = Frame::from_axes(moved, *frame.x(), axis).ok()?;
            return Some(Wall {
                surface: Surface::Cylinder(
                    Cylinder::new(*frame, Length::from_mm(r), Sense::Forward).ok()?,
                ),
                projected: Some(Curve::Circle(
                    Circle::new(copied, Length::from_mm(r), c.sense()).ok()?,
                )),
                natural_forward: outward.dot(normal) > 0.0,
                at,
                normal,
            });
        }
    }
    if !matches!(curve, Curve::Line(_) | Curve::Circle(_)) {
        return None;
    }
    let start = project(curve.point(interval.min()), o, n).0;
    let end = project(curve.point(interval.max()), o, n).0;
    let chord = end - start;
    let length = chord.length();
    if !length.is_finite() || length <= 10.0 * reach {
        return None;
    }
    let x = *chord.normalized()?;
    // A turn in the move would make the moved line leave out part of the edge.
    if turns(curve, interval, x)?.into_iter().any(|t| t.is_some()) {
        return None;
    }
    let z = *x.cross(n).normalized()?;
    let [[_, a], [_, b]] = height_extrema(curve, interval, start, z)?;
    if a.abs().max(b.abs()) > reach {
        return None;
    }
    Some(Wall {
        surface: Surface::Plane(Plane::new(Frame::from_axes(start, x, z).ok()?)),
        projected: None,
        natural_forward: outward.dot(z) > 0.0,
        at,
        normal: z,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::Frame;

    fn over_xy(curve: &Curve, interval: [f64; 2]) -> Option<Wall> {
        let interval = Extent1d::new(interval[0], interval[1])?;
        let (o, n) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let heights = height_extrema(curve, interval, o, n)?;
        wall(curve, interval, o, n, heights, 1e-5)
    }

    fn circle(origin: [f64; 3], x: Vec3, z: Vec3, r: f64) -> Curve {
        let frame = Frame::from_axes(Point3::new(origin[0], origin[1], origin[2]), x, z).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    }

    #[test]
    fn a_wall_may_end_at_the_floor_but_cannot_cross_it() {
        let line = |last: f64| {
            Curve::Line(
                Line::through(Point3::new(-1.0, 0.0, 0.75), Point3::new(1.0, 0.0, last)).unwrap(),
            )
        };
        assert!(over_xy(&line(0.0), [0.0, 1.0]).is_some());
        assert!(over_xy(&line(-0.5), [0.0, 1.0]).is_none());
    }

    #[test]
    fn a_round_wall_checks_lateral_offset_as_well_as_height_variation() {
        let tilted = |tilt: f64| {
            circle(
                [0.0, 0.0, 0.5],
                Vec3::new(fmath::cos(tilt), 0.0, -fmath::sin(tilt)),
                Vec3::new(fmath::sin(tilt), 0.0, fmath::cos(tilt)),
                0.01,
            )
        };
        let aligned = over_xy(&tilted(0.0), [0.0, TAU]).unwrap();
        assert!(matches!(aligned.surface, Surface::Cylinder(_)));
        assert!(over_xy(&tilted(0.0005), [0.0, TAU]).is_none());
    }

    #[test]
    fn a_wall_arc_uses_its_exact_peak_and_cannot_turn_back_in_projection() {
        // The circle in the plane y = 0 about (0, 0, 3), its y axis +z.
        let arc = circle(
            [0.0, 0.0, 3.0],
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            2.0,
        );
        let interval = Extent1d::new(0.02, PI + 0.02).unwrap();
        let (o, n) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let [_, [t, high]] = height_extrema(&arc, interval, o, n).unwrap();
        assert!((t - PI / 2.0).abs() < 1e-14 && (high - 5.0).abs() < 1e-14);
        assert!(over_xy(&arc, [0.02, PI]).is_some());
        assert!(over_xy(&arc, [0.02, PI + 0.02]).is_none());
    }

    /// Two floors at different depths both bounded by one circle have no one repair, so
    /// neither is touched, in either face order (the pin's
    /// `competing_floors_cannot_build_walls_from_the_same_edge`). In the pin each floor plans a
    /// wall (the other face lies within its largest tolerance of the edge) and the claim rule
    /// refuses both; here the wall's other face must hold the edge within the body's bound,
    /// which a face the edge lies past cannot, so neither plans one (the claim rule stays, for
    /// parity, and is not reached by two faces).
    #[test]
    fn competing_floors_cannot_build_walls_from_the_same_edge() {
        use super::super::{BoundSpec, EdgeSpec, FaceSpec, ShellSpec};
        use crate::{ShellRole, SolidOrSheet, Uncertainty};
        use scx_brep::Document;

        let doc = Document::default();
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        for depths in [[0.45, 0.8], [0.8, 0.45]] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let shell = ShellSpec {
                entity: 1,
                role: ShellRole::Outer,
                reversed: false,
            };
            let mut asm = Assembler::new(
                &doc,
                SolidOrSheet::Solid,
                Uncertainty::Stated(1e-5),
                crate::ProvedTo::Document,
                vec![shell],
                None,
            );
            let v = asm.add_vertex(10, Point3::new(2.0, 0.0, 0.0)).unwrap();
            let spec = EdgeSpec {
                entity: 11,
                curve_entity: 12,
                curve: circle([0.0; 3], x, z, 2.0),
                start: v,
                end: v,
                same_sense: true,
            };
            let (edge, _) = asm.add_edge(spec, &mut budget, &stop).unwrap();
            for (slot, depth) in depths.into_iter().enumerate() {
                let frame = Frame::from_axes(Point3::new(0.0, 0.0, -depth), x, z).unwrap();
                let sense = if slot == 0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                asm.add_face(FaceSpec {
                    entity: 20 + slot as u64,
                    shell: 0,
                    surface: Surface::Plane(Plane::new(frame)),
                    natural: true,
                    bounds: vec![BoundSpec {
                        uses: vec![(edge, sense)],
                        outer: true,
                        pcurves: Vec::new(),
                    }],
                    points: Vec::new(),
                });
            }
            let uses = BTreeMap::from([(edge, vec![0, 1])]);
            for fi in [0, 1] {
                let plan = asm.plan_walls(fi, &uses, 5.0, &mut budget, &stop);
                assert!(plan.is_none(), "{depths:?} face {fi}");
            }
            asm.walls(&mut budget, &stop).unwrap();
            assert_eq!(
                (asm.faces.len(), asm.edges.len(), asm.vertices.len()),
                (2, 1, 1),
                "{depths:?}"
            );
            assert!(asm.notes.is_empty(), "{:?}", asm.notes);
        }
    }
}
