// Written for solidcorex. Apache-2.0.
//! Which caps of a pocket's material stay where they are while its walls move out by the wall
//! (`crate::features`, **Caps**; rows `PF9004`, `PF10155`).
//!
//! A cap may stay only where the way from its material out to a point nearest it never leads past
//! the cap's plane. Inside a wall that way is the wall's outward normal. At a join of walls it is
//! any combination of their normals with no negative part, and it may lean far more than each of
//! them: two sides that lean by 1e-6 and meet in a tip of 1e-5 have an edge that leans by a
//! tenth. For unit normals `m_i` and parts `p_i >= 0`, with `n` the cap's normal, `L` the most
//! any `m_i . n` is and `c` a lower bound of `|sum p_i m_i| / sum p_i`, the way leans by a sine
//! of `L / c` at most where `L > 0`, and not at all where `L <= 0`. So each wall is asked for its
//! `L` ([`lean`]) and each join for its `c`: an edge at a greatest angle `w` between the normals
//! has `cos(w / 2)` ([`edge_hold`]), and a vertex the least `m_i . d` of any unit `d`
//! ([`vertex_hold`]). In doubt the cap moves, which covers every point.
//!
//! **Other caps.** A join on a closed cap is on the filled body's boundary, which every point of
//! the cavity is the wall away from, and is not asked. That does not hold on an open cap: the
//! cavity runs through it, and a cap that stays cuts off what grows from it. So an open cap and
//! its joins are asked as walls are, and a level cap moves beside a sloping opening.
//!
//! **Left out** ([`heights`]), with their joins: a face proved to lie wholly outside the plane,
//! from which no way crosses it outwards; one in the very plane that faces the same way
//! ([`same_plane`]), which is a face apart, whose growth stands beside the cap and is not cut off by
//! it, or the cap's own face, whose walls get their thickness by themselves (row `PF11361`,
//! `crate::features`); and an open cap that lies the wall or more behind the plane all over, too far
//! from any point past it. No
//! angle is taken for level: over a long opening the least tilt puts part of the rim well below
//! the plane.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::{Brep, Edge, EdgeShape, Face, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Surface, SurfaceError};

use crate::error::OffsetError;
use crate::features::full_round;

/// The rounding of a dot or cross product of two unit vectors, with room to spare.
const UNIT_ROUNDING: f64 = 16.0 * f64::EPSILON;

/// What the reads of one split's caps may spend, and its stop.
pub(crate) struct Work<'a> {
    pub(crate) budget: &'a mut Budget,
    pub(crate) stop: &'a Stop,
}

impl Work<'_> {
    /// One unit, and a look at the stop.
    fn step(&mut self) -> Result<(), OffsetError> {
        self.stop.check().map_err(|_| OffsetError::Stopped)?;
        self.budget.charge(1).map_err(|_| OffsetError::Exhausted)
    }

    /// The least and greatest angle between the outward normals of `face` and `d`, or `None`
    /// where they are not read.
    fn angles(&mut self, face: Face<'_>, d: Vec3) -> Result<Option<[f64; 2]>, OffsetError> {
        let (Some(sign), Some(over)) = (outward(face), face.uv_cover()) else {
            return Ok(None);
        };
        self.step()?;
        let s = face.surface();
        if let Surface::Cylinder(c) = s {
            return Ok(arc_angles(c, over, d * sign));
        }
        match s.normal_angle_over(over, d * sign, &mut |_| false, self.budget, self.stop) {
            Ok(read) => Ok(read),
            Err(e) => unread(&e),
        }
    }
}

/// The least and greatest angle between the unit vector `d` and the normals of the cylinder `c`
/// over `over`, the rounding included. With `flat` the length of `d` square to the axis, a normal
/// `turn` round from that part of `d` has `flat cos(turn)` of it; so the arc's ends tell, and that
/// part of `d` or its opposite where the arc holds it. The parameter does not run evenly with the
/// angle, so the arc is read by its normals, in eighths, each less than half a turn.
fn arc_angles(c: &Cylinder, over: Extent2d, d: Vec3) -> Option<[f64; 2]> {
    let axis = c.frame().z().as_vec();
    let square = d - axis * d.dot(axis);
    let flat = square.length();
    let (lo, hi) = (over.x_min(), over.x_max());
    let slack = UNIT_ROUNDING * (1.0 + lo.abs().max(hi.abs()) / c.radius().mm());
    let whole = (c.domain().u.period()).is_none_or(|p| hi - lo >= p);
    let (mut nearest, mut furthest) = (0.0, PI);
    if let Some(p) = square.normalized().filter(|_| !whole) {
        let turn = |u: f64| {
            let n = c.normal(Point2::new(u, over.y_min())).as_vec();
            Some((n, n.angle_between(p.as_vec()).ok()?))
        };
        (nearest, furthest) = (PI, 0.0);
        let (mut from, mut a) = turn(lo)?;
        for i in 1..=8 {
            let (to, b) = turn(lo + (hi - lo) * f64::from(i) / 8.0)?;
            let run = from.angle_between(to).ok()? + slack;
            let holds = |a: f64, b: f64| a + b <= run + slack;
            nearest = f64::min(nearest, if holds(a, b) { 0.0 } else { a.min(b) - slack });
            let past = holds(PI - a, PI - b);
            furthest = f64::max(furthest, if past { PI } else { a.max(b) + slack });
            (from, a) = (to, b);
        }
    }
    let angle = |turn: f64, slack: f64| {
        let along = flat * fmath::cos(turn.clamp(0.0, PI)) + slack;
        fmath::acos(along.clamp(-1.0, 1.0))
    };
    Some([
        angle(nearest, UNIT_ROUNDING),
        angle(furthest, -UNIT_ROUNDING),
    ])
}

/// A spent budget and a stop go through; any other cause leaves the question open.
fn unread<T>(e: &SurfaceError) -> Result<Option<T>, OffsetError> {
    match e {
        SurfaceError::Stopped => Err(OffsetError::Stopped),
        SurfaceError::Exhausted { .. } => Err(OffsetError::Exhausted),
        _ => Ok(None),
    }
}

/// The sign that turns `face`'s surface normal out of the material, or `None` with material on
/// both sides or on neither.
pub(crate) fn outward(face: Face<'_>) -> Option<f64> {
    let solid = |side| face.shell(side).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => Some(1.0),
        (true, false) => Some(-1.0),
        _ => None,
    }
}

/// A join of walls: their places in `Walls::faces`, and its `c` (module docs) where it has one.
type Joint = (Vec<usize>, Option<f64>);

/// The walls of a lump and the joins between them, for its caps in turn.
pub(crate) struct Walls<'a> {
    lump: &'a Brep,
    /// The walls and the open caps, and whether each is an open cap.
    faces: Vec<(Face<'a>, bool)>,
    /// Each join of walls alone: its walls by their places in `faces`, and its `c` (module docs),
    /// `None` where it has none. Read once, when a cap first needs them.
    joins: Option<Vec<Joint>>,
}

impl<'a> Walls<'a> {
    /// The faces of `lump` that `wall` picks and the caps `open` picks. Any other face is a
    /// closed cap.
    pub(crate) fn new(
        lump: &'a Brep,
        wall: impl Fn(FaceId) -> bool,
        open: impl Fn(FaceId) -> bool,
    ) -> Self {
        let faces = (lump.faces())
            .filter(|f| wall(f.id()) || open(f.id()))
            .map(|f| (f, !wall(f.id())))
            .collect();
        Self {
            lump,
            faces,
            joins: None,
        }
    }

    /// Whether the cap in the plane through `at` with the outward unit normal `n` may stay while
    /// the walls move out by `wall` millimetres (module docs).
    ///
    /// # Errors
    ///
    /// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
    pub(crate) fn let_stay(
        &mut self,
        (at, n): (Point3, Vec3),
        wall: f64,
        work: &mut Work<'_>,
    ) -> Result<bool, OffsetError> {
        let mut leans = Vec::with_capacity(self.faces.len());
        for &(w, open) in &self.faces {
            let clear = heights(w, (at, n), work)?.is_some_and(|[least, most]| {
                least >= 0.0 || same_plane(w, (at, n)) || open && most <= -wall
            });
            if clear {
                leans.push(f64::NEG_INFINITY);
                continue;
            }
            match lean(w, (at, n), work)? {
                Some(l) if l <= EFF_ZERO_RAD => leans.push(l),
                _ => return Ok(false),
            }
        }
        if leans.iter().all(|&l| l <= 0.0) {
            return Ok(true);
        }
        if self.joins.is_none() {
            self.joins = Some(self.read_joins(work)?);
        }
        let joins = self.joins.as_deref().unwrap_or_default();
        Ok(joins.iter().all(|(of, hold)| {
            let of = || of.iter().filter_map(|&i| leans.get(i));
            // A join on a face left out is on no such way either.
            if of().any(|&l| l == f64::NEG_INFINITY) {
                return true;
            }
            let most = of().fold(f64::NEG_INFINITY, |a, &b| a.max(b));
            // The normals at a join are read where its record is, a rounding from the true one.
            most <= 0.0 || hold.is_some_and(|c| most <= EFF_ZERO_RAD * (c - EFF_ZERO_RAD))
        }))
    }

    fn read_joins(&self, work: &mut Work<'_>) -> Result<Vec<Joint>, OffsetError> {
        let places: BTreeMap<FaceId, usize> = (self.faces.iter().enumerate())
            .map(|(i, (w, _))| (w.id(), i))
            .collect();
        let mut joins = Vec::new();
        // The walls at each vertex, or `None` for one on a cap.
        let mut at: BTreeMap<VertexId, (Point3, Option<BTreeSet<usize>>)> = BTreeMap::new();
        for e in self.lump.edges() {
            let of = (e.fins().map(|f| places.get(&f.face).copied())).collect::<Option<Vec<_>>>();
            for v in [e.start(), e.end()] {
                let (_, on) =
                    (at.entry(v.id())).or_insert_with(|| (v.point(), Some(BTreeSet::new())));
                match (&of, on.as_mut()) {
                    (Some(of), Some(on)) => on.extend(of),
                    _ => *on = None,
                }
            }
            work.step()?;
            let Some(of) = of else {
                continue;
            };
            let hold = match of[..] {
                [i, j] => match (self.faces.get(i), self.faces.get(j)) {
                    (Some(&(a, _)), Some(&(b, _))) => edge_hold(self.lump, e, [a, b], work)?,
                    _ => None,
                },
                _ => None,
            };
            joins.push((of, hold));
        }
        for (at, of) in at.into_values() {
            work.step()?;
            let Some(of) = of else {
                continue;
            };
            let of: Vec<usize> = of.into_iter().collect();
            let faces: Vec<Face<'_>> = (of.iter().filter_map(|&i| self.faces.get(i)))
                .map(|&(f, _)| f)
                .collect();
            let hold = vertex_hold(at, &faces, work)?;
            joins.push((of, hold));
        }
        Ok(joins)
    }
}

/// Whether `face` is flat, in the plane through `at` with the outward unit normal `n`, and faces the
/// same way, exactly: the same normal, and no height between the two origins.
fn same_plane(face: Face<'_>, (at, n): (Point3, Vec3)) -> bool {
    crate::thin::outward_plane(face).is_some_and(|(o, m)| {
        let high = [(n.x, o.x, at.x), (n.y, o.y, at.y), (n.z, o.z, at.z)]
            .iter()
            .fold(Expansion::of(0.0), |a, &(n, o, at)| {
                a.add(&Expansion::of(n).mul(&Expansion::difference(o, at)))
            });
        m.x == n.x && m.y == n.y && m.z == n.z && high.sign() == 0
    })
}

/// Bounds of how far the points of `face` stand outside the plane through `at` with the outward
/// unit normal `n` (below 0 behind it), the rounding of the read included, or `None` where they
/// are not read.
fn heights(
    face: Face<'_>,
    (at, n): (Point3, Vec3),
    work: &mut Work<'_>,
) -> Result<Option<[f64; 2]>, OffsetError> {
    work.step()?;
    let Some(over) = face.uv_cover() else {
        return Ok(None);
    };
    let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut take = |h: f64, size: f64| {
        let slack = UNIT_ROUNDING * (size + at.to_vec().length());
        (least, most) = (least.min(h - slack), most.max(h + slack));
    };
    match face.surface() {
        // A flat's box, at its own corners.
        Surface::Plane(p) => {
            let f = p.frame();
            let (o, x, y) = (f.origin() - at, f.x().as_vec(), f.y().as_vec());
            for u in [over.x_min(), over.x_max()] {
                for v in [over.y_min(), over.y_max()] {
                    let h = o.dot(n) + u * x.dot(n) + v * y.dot(n);
                    take(h, o.length() + u.abs() + v.abs());
                }
            }
        }
        s => {
            let Some(b) = s.box_over(over) else {
                return Ok(None);
            };
            for p in b.corners() {
                take((p - at).dot(n), p.to_vec().length());
            }
        }
    }
    Ok(Some([least, most]))
}

/// The most a point's outward unit normal on the wall `w` behind the plane through `at` with the
/// outward unit normal `n` has along `n`, or `None` where it is not read.
pub(crate) fn lean(
    w: Face<'_>,
    (at, n): (Point3, Vec3),
    work: &mut Work<'_>,
) -> Result<Option<f64>, OffsetError> {
    work.step()?;
    let Some(sign) = outward(w) else {
        return Ok(None);
    };
    match w.surface() {
        Surface::Plane(p) => Ok(Some(sign * p.frame().z().as_vec().dot(n) + UNIT_ROUNDING)),
        Surface::Cylinder(c) => {
            let axis = c.frame().z().as_vec();
            // With the material inside, a point's height over the plane is its axis's there and
            // the radius times the normal's, so behind the plane the normal has no more than the
            // axis is behind it. The axis is lowest at an end of the face's run along it.
            if let Some(over) = w.uv_cover().filter(|_| full_round(w)) {
                let from = c.frame().origin() - at;
                let climb = axis.dot(n);
                let mut deepest = f64::NEG_INFINITY;
                for v in [over.y_min(), over.y_max()] {
                    let size = from.length() + at.to_vec().length() + v.abs();
                    deepest = deepest.max(UNIT_ROUNDING * size - (from.dot(n) + v * climb));
                }
                let most = deepest / c.radius().mm() + UNIT_ROUNDING;
                if most <= EFF_ZERO_RAD {
                    return Ok(Some(most));
                }
            }
            // No radius has more of `n` than `n` square to the axis, and the face's own arc may
            // have less.
            let any = axis.cross(n).length() + UNIT_ROUNDING;
            if any <= EFF_ZERO_RAD {
                return Ok(Some(any));
            }
            let arc = work.angles(w, n)?;
            Ok(Some(arc.map_or(any, |[least, _]| {
                any.min(fmath::cos(least) + UNIT_ROUNDING)
            })))
        }
        _ => Ok(work
            .angles(w, n)?
            .map(|[least, _]| fmath::cos(least) + UNIT_ROUNDING)),
    }
}

/// The outward normal of `face` along all of `edge` where it is the same at each point: a plane's,
/// and a cylinder's along a straight edge, which is one of its rulings.
fn along(face: Face<'_>, edge: Edge<'_>) -> Option<Vec3> {
    let sign = outward(face)?;
    match (face.surface(), edge.shape()) {
        (Surface::Plane(p), _) => Some(p.frame().z().as_vec() * sign),
        (
            Surface::Cylinder(_),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            },
        ) => radial(face, edge.start().point()),
        _ => None,
    }
}

/// The outward normal of a cylinder face at `p` on it.
fn radial(face: Face<'_>, p: Point3) -> Option<Vec3> {
    let Surface::Cylinder(c) = face.surface() else {
        return None;
    };
    let (axis, from) = (c.frame().z().as_vec(), p - c.frame().origin());
    let out = (from - axis * from.dot(axis)).normalized()?.as_vec();
    Some(if full_round(face) { out } else { -out })
}

/// The `c` of the edge between the walls `a` and `b` (module docs), or `None`.
fn edge_hold(
    lump: &Brep,
    edge: Edge<'_>,
    [a, b]: [Face<'_>; 2],
    work: &mut Work<'_>,
) -> Result<Option<f64>, OffsetError> {
    let analytic = !matches!(a.surface(), Surface::Nurbs(_) | Surface::Procedural(_));
    // A seam: one surface, with one normal at each of its points.
    if a.id() == b.id() && analytic {
        return Ok(Some(1.0));
    }
    // One wall's normals all along the edge within `spread` of a direction, the other's within
    // the angle read from there.
    let mut most: Option<f64> = match (along(a, edge), along(b, edge)) {
        (Some(m), Some(n)) => m.angle_between(n).ok(),
        _ => None,
    };
    for (f, g) in [(a, b), (b, a)] {
        if most.is_some() {
            break;
        }
        let near = match along(f, edge) {
            Some(m) => Some((m, 0.0)),
            None => match normal_at(f, edge.start().point(), work)? {
                Some(m) => work.angles(f, m)?.map(|[_, spread]| (m, spread)),
                None => None,
            },
        };
        if let Some((m, spread)) = near.filter(|&(_, spread)| spread < 0.1) {
            most = work.angles(g, m)?.map(|[_, w]| w + spread);
        }
    }
    if let Some(most) = most.filter(|&w| w < PI - 1e-3) {
        return Ok(Some(fmath::cos(0.5 * most) - UNIT_ROUNDING));
    }
    match convex_along(lump, edge.id(), EFF_ZERO_RAD, work.budget, work.stop) {
        // The normals are one, or no point outside is nearest a hollow edge.
        Ok(ConvexAlong::Tangent | ConvexAlong::Concave) => Ok(Some(1.0)),
        Err(BodyqError::Cancelled) => Err(OffsetError::Stopped),
        Err(BodyqError::Exhausted { .. }) => Err(OffsetError::Exhausted),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// The outward normal of `face` at `p` on it, or `None` where it has none or it is not read.
fn normal_at(face: Face<'_>, p: Point3, work: &mut Work<'_>) -> Result<Option<Vec3>, OffsetError> {
    let Some(sign) = outward(face) else {
        return Ok(None);
    };
    match face.surface() {
        Surface::Plane(plane) => Ok(Some(plane.frame().z().as_vec() * sign)),
        Surface::Cylinder(_) => Ok(radial(face, p)),
        s => match s.invert(p, None, None, work.budget, work.stop) {
            Ok(read) => {
                let n = s.normal(read.foot().at, [Approach::Above; 2]);
                Ok(n.map(|n| n.as_vec() * sign))
            }
            Err(e) => unread(&e),
        },
    }
}

/// The `c` of a vertex at `at` between the walls `faces` (module docs), read along the sum of
/// their normals there, or `None`.
fn vertex_hold(
    at: Point3,
    faces: &[Face<'_>],
    work: &mut Work<'_>,
) -> Result<Option<f64>, OffsetError> {
    let mut normals = Vec::with_capacity(faces.len());
    for &f in faces {
        let Some(normal) = normal_at(f, at, work)? else {
            return Ok(None);
        };
        normals.push(normal);
    }
    let sum = normals.iter().fold(Vec3::ZERO, |a, &b| a + b);
    Ok(sum.normalized().map(|d| {
        let d = d.as_vec();
        let least = normals.iter().fold(f64::MAX, |a, m| a.min(m.dot(d)));
        least - UNIT_ROUNDING
    }))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    use super::*;

    const TOP: (Point3, Vec3) = (Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));

    fn mm(v: f64) -> Length {
        Length::from_mm(v)
    }

    /// Whether the cap of `lump` in the plane z = 0 may stay, with `limit` units to spend.
    fn stays(lump: &Brep, limit: u64, stop: &Stop) -> Result<bool, OffsetError> {
        let wall = |f| {
            let f = lump.face(f).unwrap();
            crate::thin::outward_plane(f).is_none_or(|(_, n)| n.dot(TOP.1) < 0.9)
        };
        let budget = &mut Budget::new(limit);
        Walls::new(lump, wall, |_| false).let_stay(TOP, 1.0, &mut Work { budget, stop })
    }

    /// The solid between the ring `top` at z = 0 and the ring `foot` at z = -10, counter-clockwise
    /// from above.
    fn pocket(top: &[[f64; 2]], foot: &[[f64; 2]]) -> Brep {
        let n = top.len();
        let at = |z: f64| move |p: &[f64; 2]| Point3::new(p[0], p[1], z);
        let corners: Vec<Point3> = (top.iter().map(at(0.0)))
            .chain(foot.iter().map(at(-10.0)))
            .collect();
        let mut rings: Vec<Vec<usize>> = vec![(0..n).collect(), (n..2 * n).rev().collect()];
        rings.extend((0..n).map(|i| vec![n + i, n + (i + 1) % n, (i + 1) % n, i]));
        let doc = Document::default();
        scx_make::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// The acute pocket `-10 <= z <= 0`, `x >= -2000`, `x + 0.1 z +- 100000 y <= 0`: each side
    /// leans by 1e-6, less than a wall may, and the edge where they meet, `(0.1 s, 0, -s)`, by a
    /// tenth. The point (1.001, 0, 0.01) is 0.99703 from that edge, so its cap has to move with
    /// a wall of 1. The same lean on a square pocket, and no lean, let the cap stay.
    #[test]
    fn a_cap_moves_where_two_walls_join_in_an_edge_that_leans() {
        let stop = Stop::new();
        let (p, s) = (Point3::new(1.001, 0.0, 0.01), 0.089_207_920_792);
        let near = p.distance(Point3::new(0.1 * s, 0.0, -s));
        assert!((near - 0.997_027_264_59).abs() < 1e-10, "{near}");
        let wedge = |tip: f64| {
            let y = (2000.0 + tip) / 1e5;
            [[tip, 0.0], [-2000.0, y], [-2000.0, -y]]
        };
        let acute = pocket(&wedge(0.0), &wedge(1.0));
        for f in acute.faces() {
            let work = &mut Work {
                budget: &mut Budget::unlimited(),
                stop: &stop,
            };
            let l = lean(f, TOP, work).unwrap().unwrap();
            assert!(l > 0.9 || l < EFF_ZERO_RAD, "{l}");
        }
        assert!(!stays(&acute, u64::MAX, &stop).unwrap());
        let square = |a: f64| [[-a, -a], [a, -a], [a, a], [-a, a]];
        for foot in [5.0, 5.0 + 1e-5, 4.0] {
            let body = pocket(&square(5.0), &square(foot));
            assert!(stays(&body, u64::MAX, &stop).unwrap(), "foot {foot}");
        }
        let body = pocket(&square(5.0), &square(5.0 + 1e-4));
        assert!(!stays(&body, u64::MAX, &stop).unwrap());
    }

    /// A round of radius 1 whose axis starts in the cap's plane and falls 1e-6 a millimetre is
    /// 0.009 below it after 9000, where a normal of the part behind the plane leans by as much.
    /// The same whichever end the frame stands at; an axis along the plane leans nowhere.
    #[test]
    fn a_round_is_read_over_its_whole_run_from_either_end() {
        let stop = Stop::new();
        let run = 9000.0;
        for (fall, leans) in [(1e-6, true), (0.0, false)] {
            let dir = Vec3::new((1.0f64 - fall * fall).sqrt(), 0.0, -fall);
            for (from, dir) in [(Point3::ORIGIN, dir), (Point3::ORIGIN + dir * run, -dir)] {
                let doc = Document::default();
                let frame = Frame::new(from, dir, Vec3::Y).unwrap();
                let body =
                    scx_make::cylinder(&frame, mm(1.0), mm(run), &mut PlainCx::new().cx(&doc))
                        .unwrap()
                        .body;
                let round = body.faces().find(|&f| full_round(f)).unwrap();
                let work = &mut Work {
                    budget: &mut Budget::unlimited(),
                    stop: &stop,
                };
                let got = lean(round, TOP, work).unwrap().unwrap();
                assert_eq!(got > EFF_ZERO_RAD, leans, "fall {fall}: {got}");
            }
        }
    }

    /// The plane of a step's side: x = 0, out along -x. A wall far outside it facing along -x is
    /// no reason to move; the same wall behind it is.
    #[test]
    fn a_wall_outside_the_plane_is_not_asked_how_it_leans() {
        let stop = Stop::new();
        let square = |a: f64, b: f64| [[a, -5.0], [b, -5.0], [b, 5.0], [a, 5.0]];
        for (a, b, want) in [(-9.0, -4.0, true), (4.0, 9.0, false)] {
            let body = pocket(&square(a, b), &square(a, b));
            let work = &mut Work {
                budget: &mut Budget::unlimited(),
                stop: &stop,
            };
            let step = (Point3::ORIGIN, Vec3::new(-1.0, 0.0, 0.0));
            let got = Walls::new(&body, |_| true, |_| false)
                .let_stay(step, 1.0, work)
                .unwrap();
            assert_eq!(got, want, "{a} to {b}");
        }
    }

    fn made(corners: &[[f64; 3]], rings: &[Vec<usize>]) -> Brep {
        let corners: Vec<Point3> = (corners.iter())
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect();
        let doc = Document::default();
        scx_make::polyhedron(&corners, rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// The outline `across`, of x and z, counter-clockwise seen from -y, from y = -6 to y = 6.
    fn prism(across: &[[f64; 2]]) -> Brep {
        let n = across.len();
        let at = |y: f64| move |p: &[f64; 2]| [p[0], y, p[1]];
        let corners: Vec<[f64; 3]> = (across.iter().map(at(-6.0)))
            .chain(across.iter().map(at(6.0)))
            .collect();
        let mut rings: Vec<Vec<usize>> = vec![(0..n).collect(), (n..2 * n).rev().collect()];
        rings.extend((0..n).map(|i| vec![i, n + i, n + (i + 1) % n, (i + 1) % n]));
        made(&corners, &rings)
    }

    /// Whether the cap facing up at z = 0 stays under `wall`. Each up-facing face with a corner at
    /// one of `caps` is a cap, open or closed, and any other face a wall.
    fn stays_beside(lump: &Brep, caps: &[([f64; 3], bool)], wall: f64) -> bool {
        let is = |f: FaceId, open: bool| {
            let f = lump.face(f).unwrap();
            let (_, n) = crate::thin::outward_plane(f).unwrap();
            n.dot(TOP.1) > 0.5
                && f.uses().any(|u| {
                    let e = u.edge();
                    [e.start(), e.end()].iter().any(|v| {
                        caps.iter().any(|&(p, o)| {
                            o == open && v.point().distance(Point3::new(p[0], p[1], p[2])) < 1e-9
                        })
                    })
                })
        };
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let mut walls = Walls::new(lump, |f| !is(f, true) && !is(f, false), |f| is(f, true));
        walls
            .let_stay(TOP, wall, &mut Work { budget, stop })
            .unwrap()
    }

    /// A notch `-4 <= x <= 0`, `-60 <= y <= 60`, `z >= -12`, all times `long`, under a level cap
    /// z = 0 and a sloping one z = `fall` (x + 0.05 y - 0.1 `long`), and the caps' corners.
    fn notch(long: f64, fall: f64) -> (Brep, [[f64; 3]; 2]) {
        let slope = |x: f64, y: f64| [x * long, y * long, fall * (x + 0.05 * y - 0.1) * long];
        let at = |x: f64, y: f64, z: f64| [x * long, y * long, z * long];
        let corners = [
            slope(-4.0, -60.0),
            slope(0.0, -60.0),
            at(0.0, 2.0, 0.0),
            at(-2.9, 60.0, 0.0),
            slope(-4.0, 60.0),
            at(0.0, 60.0, 0.0),
            at(-4.0, -60.0, -12.0),
            at(0.0, -60.0, -12.0),
            at(0.0, 60.0, -12.0),
            at(-4.0, 60.0, -12.0),
        ];
        let rings = [
            vec![0, 1, 2, 3, 4],
            vec![2, 5, 3],
            vec![7, 8, 5, 2, 1],
            vec![8, 9, 4, 3, 5],
            vec![9, 6, 0, 4],
            vec![6, 7, 1, 0],
            vec![6, 9, 8, 7],
        ];
        (made(&corners, &rings), [at(0.0, 60.0, 0.0), corners[0]])
    }

    /// No wall of the notch leans. The point (0.7, -0.015, 0.2) is 0.7617 from (0, 0, -0.1), where
    /// the slope meets a wall, past the level cap and under the slope: with the slope open the
    /// level cap has to move under a wall of 1, with both closed it stays. The same holds for a
    /// slope of 1e-6 over a notch 1000 times as long: (700, 0, 0.0002) is 700 from
    /// (0, 0, -0.0001).
    #[test]
    fn a_cap_moves_that_would_cut_off_a_sloping_openings_growth() {
        for (p, q, far) in [
            ([0.7, -0.015, 0.2], [0.0, 0.0, -0.1], 0.761_725_016),
            ([700.0, 0.0, 2e-4], [0.0, 0.0, -1e-4], 700.0),
        ] {
            let [p, q] = [p, q].map(|p: [f64; 3]| Point3::new(p[0], p[1], p[2]));
            assert!((p.distance(q) - far).abs() < 1e-9);
        }
        for (long, fall) in [
            (1.0, 1.0),
            (1000.0, 1e-6),
            (1000.0, 1.5e-6),
            (1000.0, 2e-6),
            (1000.0, 1e-5),
        ] {
            let (lump, [level, slope]) = notch(long, fall);
            for (open, stays) in [(true, false), (false, true)] {
                let caps = [(level, false), (slope, open)];
                let got = stays_beside(&lump, &caps, long);
                assert_eq!(got, stays, "{fall} over {long}, open: {open}");
            }
        }
    }

    /// Mouths side by side that face the same way: an open one 3 below the cap is out of reach of
    /// a wall of 1 and of 2.9, and would grow past the cap under one of 4; an open one above it or
    /// level with it does not hold it.
    #[test]
    fn a_cap_stays_beside_a_parallel_opening_out_of_reach() {
        let stepped = |left: f64, right: f64| {
            let (l, r) = ([-5.0, -10.0], [5.0, -10.0]);
            prism(&[l, r, [5.0, right], [0.0, right], [0.0, left], [-5.0, left]])
        };
        let below = stepped(0.0, -3.0);
        for (wall, stays) in [(1.0, true), (2.9, true), (4.0, false)] {
            for (open, want) in [(true, stays), (false, true)] {
                let caps = [([-5.0, -6.0, 0.0], false), ([5.0, -6.0, -3.0], open)];
                assert_eq!(stays_beside(&below, &caps, wall), want, "{wall} {open}");
            }
        }
        let above = stepped(3.0, 0.0);
        let level = prism(&[
            [-5.0, -10.0],
            [5.0, -10.0],
            [5.0, 0.0],
            [2.0, 0.0],
            [2.0, -4.0],
            [-2.0, -4.0],
            [-2.0, 0.0],
            [-5.0, 0.0],
        ]);
        for wall in [1.0, 4.0] {
            let caps = [([5.0, -6.0, 0.0], false), ([-5.0, -6.0, 3.0], true)];
            assert!(stays_beside(&above, &caps, wall), "above, {wall}");
            // The groove's floor is a wall that faces up, so it moves the cap of a pocket's lump:
            // it is a cap here, closed.
            let caps = [
                ([5.0, -6.0, 0.0], false),
                ([-5.0, -6.0, 0.0], true),
                ([2.0, -6.0, -4.0], false),
            ];
            assert!(stays_beside(&level, &caps, wall), "level, {wall}");
        }
    }

    /// The closed form over an arc against its normals one by one, either sense, for directions
    /// square to the axis, along it and between.
    #[test]
    fn an_arcs_angles_are_those_of_its_normals() {
        use scx_num::frame::Sense;
        for sense in [Sense::Forward, Sense::Reversed] {
            let c = Cylinder::new(Frame::WORLD, mm(2.5), sense).unwrap();
            for (lo, hi) in [(-1.0, 3.0), (0.0, 7.5), (5.0, 14.0), (0.0, 15.7)] {
                let over = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
                for d in [
                    [1.0, 0.0, 0.0],
                    [0.6, -0.8, 0.0],
                    [0.0, 0.0, 1.0],
                    [-0.48, 0.64, 0.6],
                ] {
                    let d = Vec3::new(d[0], d[1], d[2]);
                    let [least, most] = arc_angles(&c, over, d).unwrap();
                    let (mut a, mut b) = (f64::MAX, f64::MIN);
                    for i in 0..=2000 {
                        let u = lo + (hi - lo) * f64::from(i) / 2000.0;
                        let n = c.normal(Point2::new(u, 0.0)).as_vec();
                        let w = n.angle_between(d).unwrap();
                        (a, b) = (a.min(w), b.max(w));
                    }
                    assert!(
                        least <= a && a - least < 2e-3,
                        "{lo} {hi} {d:?}: {least} {a}"
                    );
                    assert!(most >= b && most - b < 2e-3, "{lo} {hi} {d:?}: {most} {b}");
                }
            }
        }
    }

    #[test]
    fn a_spent_budget_and_a_stop_go_through() {
        let square = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
        let body = pocket(&square, &square);
        let stop = Stop::new();
        // Two reads for each of five walls, then the twelve edges.
        for limit in [0, 1, 9, 10, 21] {
            let got = stays(&body, limit, &stop);
            assert!(
                matches!(got, Err(OffsetError::Exhausted)),
                "{limit}: {got:?}"
            );
        }
        stop.set();
        let got = stays(&body, u64::MAX, &stop);
        assert!(matches!(got, Err(OffsetError::Stopped)), "{got:?}");
    }
}
