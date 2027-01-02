// Written for solidcorex. Apache-2.0.
//! A NURBS face read as a round the pin's way (`blend/identify_fillet.rs`,
//! `SmFace::IdentifyFillet`): the module docs' fourth route, [`Identified::Sampled`].
//!
//! For each parameter direction in turn as the rails' direction, the face's surface's two
//! boundary iso curves across it are the presumed rails, or where the net runs on past the face the iso
//! curves its outermost corners stand on (not the pin's, which reads no such net as a round). They must be distinct (a face
//! closed across its ribs is no round), and each must carry an outer-loop edge of the face
//! that is manifold and proved tangent to the face across it, its midpoint within ten zones
//! of the iso curve. The faces across those edges are the supports. The ribs (the iso curves
//! of constant rail parameter at the domain's ends and at each interior knot) then classify
//! the round: each a fillet cross section of one shape (a point, a line, an arc or a curve
//! within the zone of one, or the G1, G2 or G3 end interpolant), of constant radius when all
//! agree within a zone (the pin's constant chord, `rdDist`, and its solver type are read by
//! no caller of the round and are not kept). A face whose rails are found but whose ribs are
//! of no one shape is still a round, of no shape (the pin's "other"). A face that reads as a
//! round both ways takes the direction of the smaller of two radii, else the one the surface
//! is larger along.
//!
//! **Sampled.** Only the ribs at the knots are read, and each shape test reads its rib at
//! samples (ten for an arc, ten for an interpolant's gap, as the pin's): between them the
//! surface is not shown to be the round. [`Owed::FilletRibs`](scx_num::cert::Owed) names the
//! proof owed.
//!
//! **Not the pin's.** The rails' tangency within the pin's 5 degrees proved
//! ([`tangent`]), not sampled; rails taken manifold, as the pin's one caller
//! (offset) asks; a line rib read by its control points ([`Curve::line_within`]) where the
//! pin also asks constant speed; a point rib read by its control points; feet found by the
//! certified curve search, not from a guess; the radii range of a variable round
//! (`find_fillet_min_max_radii`, `calculate_fillet_radius`) not read: no pin caller asks for
//! it.
//!
//! [`Identified::Sampled`]: super::Identified::Sampled

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, FirstUses};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, NurbsSurfaceError, ParamAxis};
use scx_surface::{GapError, Short, seam_proved_within};
use scx_surface::{Surface, SurfaceError};

use crate::error::LocalError;
use crate::replace::absent;

/// The pin's `SM_EFF_ZERO` (`math.rs`).
const EFF_ZERO: f64 = 1.0e-12;
/// The pin's `SM_EFF_ZERO_SQRT` (`math.rs`).
const EFF_ZERO_SQRT: f64 = 1.0e-6;
/// The pin's reach of a rail edge: its midpoint within ten of its tolerances of the iso
/// curve (`identify_fillet_u_or_v`, `ten_tol`).
const RAIL_REACH: f64 = 10.0;
/// The pin's angle tolerance, degrees, of the circle through a rib's end points and tangents
/// (`test_for_fillet_cross_section`, `crv_angle_tol_deg`).
const CIRCLE_ANGLE_DEG: f64 = 1.0;
/// The pin's tangency of a rail edge, radians: `IdentifyFilletOptions::tangency_tol_deg`, 5
/// degrees, as its offset asks.
const RAIL_TANGENCY: f64 = 5.0 * core::f64::consts::PI / 180.0;
/// The pin's sample counts: an arc's (`IsArc(10, ..)`) and an interpolant's gap
/// (`CurveMaxDistanceBetween(.., 10, ..)`).
const SAMPLES: usize = 10;

/// A rib's shape as a fillet cross section (the pin's `rlFilletCrossSection`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Shape {
    /// A rational arc (`0`).
    Circular,
    /// A polynomial curve within the zone of an arc (`1`).
    NearCircular,
    /// A line (`2`).
    Linear,
    /// The G1 (cubic), G2 (quintic) or G3 (degree 7) end interpolant (`3`, `4`, `5`), by its
    /// degree.
    Blend(u8),
    /// A point (`10`).
    Degenerate,
}

/// A rib read as a fillet cross section (`test_for_fillet_cross_section`).
struct Section {
    shape: Shape,
    /// The arc's radius, or that of the circle through its ends and tangents; `0` without.
    radius: f64,
}

/// A NURBS face read as a round.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct NurbsRound {
    /// The rail edges on the low and the high boundary iso curve.
    pub(super) rails: [Vec<EdgeId>; 2],
    /// The ribs' one shape; none when they have none (the pin's "other", `6`).
    pub(super) shape: Option<Shape>,
    /// The constant radius, when every rib has it.
    pub(super) radius: Option<f64>,
}

/// `f` (on `s`) read as a round (module docs), or `None`. `tangent` proves an edge tangent,
/// charging the budget it is given.
///
/// # Errors
///
/// [`LocalError::Stopped`]; a defect where an iso curve or an interpolant cannot be built.
pub(super) fn read(
    body: &Brep,
    f: FaceId,
    s: &NurbsSurface<3>,
    zone: f64,
    tangent: &mut dyn FnMut(EdgeId, &mut Budget) -> Result<bool, LocalError>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<NurbsRound>, LocalError> {
    if !(s.knot_vector(ParamAxis::U).is_clamped() && s.knot_vector(ParamAxis::V).is_clamped()) {
        // (the boundary iso curves of an unclamped net are not its rows)
        return Ok(None);
    }
    let mut cx = Reading {
        body,
        f,
        s,
        zone,
        tangent,
        budget,
        stop,
    };
    let u = cx.one_way(ParamAxis::U)?;
    let v = cx.one_way(ParamAxis::V)?;
    Ok(match (u, v) {
        (None, None) => None,
        (Some(u), None) => Some(u),
        (None, Some(v)) => Some(v),
        (Some(u), Some(v)) => {
            // A round both ways: the ribs' direction has the smaller of two radii; else the
            // rails run the way the surface is larger.
            let along_u = if let (Some(a), Some(b)) = (u.radius, v.radius) {
                a < b
            } else {
                let [su, sv] = cx.sizes()?;
                su > sv
            };
            Some(if along_u { u } else { v })
        }
    })
}

// A corner can have many transverse seams but no possible rail
// opposite a pole. Count the candidates before proving tangency,
// and stop once either side has lost its last candidate.
#[derive(Default)]
struct Candidates {
    edges: Vec<(EdgeId, [bool; 2])>,
    remaining: [usize; 2],
}

impl Candidates {
    fn push(&mut self, edge: EdgeId, near: [bool; 2]) {
        if near != [false, false] {
            for (left, possible) in self.remaining.iter_mut().zip(near) {
                *left += usize::from(possible);
            }
            self.edges.push((edge, near));
        }
    }

    fn rails(
        mut self,
        mut tangent: impl FnMut(EdgeId) -> Result<bool, LocalError>,
    ) -> Result<Option<[Vec<EdgeId>; 2]>, LocalError> {
        if self.remaining.contains(&0) {
            return Ok(None);
        }
        let mut found = [Vec::new(), Vec::new()];
        // Preserve the outer loop order. A candidate within reach
        // of both sides still needs only one proof.
        for (e, near) in self.edges {
            let smooth = tangent(e)?;
            for ((side, left), possible) in found.iter_mut().zip(&mut self.remaining).zip(near) {
                if possible {
                    *left -= 1;
                    if smooth {
                        side.push(e);
                    } else if *left == 0 && side.is_empty() {
                        return Ok(None);
                    }
                }
            }
        }
        Ok(Some(found))
    }
}

struct Reading<'a, 'b> {
    body: &'a Brep,
    f: FaceId,
    s: &'a NurbsSurface<3>,
    zone: f64,
    tangent: &'b mut dyn FnMut(EdgeId, &mut Budget) -> Result<bool, LocalError>,
    budget: &'b mut Budget,
    stop: &'b Stop,
}

/// The other parameter direction.
const fn other(a: ParamAxis) -> ParamAxis {
    match a {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

const fn point(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

const fn vec(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

impl<'a> Reading<'a, '_> {
    /// The iso curve where `axis` is `t`.
    fn iso(&self, axis: ParamAxis, t: f64) -> Result<Arc<NurbsCurve<3>>, LocalError> {
        Ok(Arc::new(self.s.iso(axis, t).map_err(SurfaceError::from)?))
    }

    /// The distance from `p` to its foot on `c`.
    fn gap(&mut self, c: &Arc<NurbsCurve<3>>, p: Point3) -> Result<f64, LocalError> {
        let c = Curve::Nurbs(Arc::clone(c));
        // A partial scan must not truncate the chain at a neighbour
        // or let an offset proceed as though this face had no rails.
        match c.invert_within(p, None, self.budget, self.stop) {
            Ok(hit) => Ok(hit.foot().distance),
            Err(CurveError::Exhausted(_)) => Err(LocalError::RailProjectionExhausted(self.f)),
            Err(e) => Err(e.into()),
        }
    }

    fn face(&self) -> Result<Face<'a>, LocalError> {
        self.body.face(self.f).ok_or_else(|| absent(self.f.into()))
    }

    /// The two iso curves across `axis` the face ends at: the net's own ends, or where the net runs on
    /// past the face (an image over a box wider than the face, a net of an import) the ones its outermost
    /// corners stand on. A rail runs along an iso curve, so its ends are on it. A net's end less than a rail's
    /// reach beyond the corners is kept; so are both where a corner is written outside the net's domain.
    /// A unit for each use.
    fn boundaries(&mut self, axis: ParamAxis) -> Result<[Arc<NurbsCurve<3>>; 2], LocalError> {
        let (lo, hi) = self.s.knot_vector(axis).ends();
        let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
        for u in self
            .face()?
            .loops()
            .next()
            .into_iter()
            .flat_map(|l| l.uses())
        {
            self.stop.check().map_err(|_| LocalError::Stopped)?;
            self.budget
                .charge(1)
                .map_err(|_| LocalError::RailProjectionExhausted(self.f))?;
            let at = u.start_uv();
            let x = match axis {
                ParamAxis::U => at.x,
                ParamAxis::V => at.y,
            };
            (least, most) = (least.min(x), most.max(x));
        }
        let ends = [self.iso(axis, lo)?, self.iso(axis, hi)?];
        if !(lo <= least && least < most && most <= hi) {
            return Ok(ends);
        }
        let [mut low, mut high] = ends;
        for (end, at) in [(&mut low, least), (&mut high, most)] {
            let inner = self.iso(axis, at)?;
            let mid = |c: &NurbsCurve<3>| c.point(c.domain().mid(), Approach::Above);
            let (a, b) = (
                mid(end).map_err(CurveError::from)?,
                mid(&inner).map_err(CurveError::from)?,
            );
            if point(a).distance(point(b)) > RAIL_REACH * self.zone {
                *end = inner;
            }
        }
        Ok([low, high])
    }

    /// The face read with its rails along `rail` (`identify_fillet_u_or_v`).
    fn one_way(&mut self, rail: ParamAxis) -> Result<Option<NurbsRound>, LocalError> {
        let rails = self.boundaries(other(rail))?;
        // The rails must be distinct: a round is not closed across its ribs.
        let [low, high] = &rails;
        let mid = point(
            low.point(low.domain().mid(), Approach::Above)
                .map_err(CurveError::from)?,
        );
        if self.gap(high, mid)? < self.zone {
            return Ok(None);
        }
        let Some(outer) = self.face()?.loops().next() else {
            return Ok(None);
        };
        let mut candidates = Candidates::default();
        let reach = RAIL_REACH * self.zone;
        for u in outer.uses() {
            let e = u.record().edge;
            let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            let others = edge.fins().filter(|x| x.face != self.f).count();
            if others != 1 || edge.fins().count() != 2 {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let mid = curve.point(interval.mid());
            candidates.push(
                e,
                [self.gap(low, mid)? < reach, self.gap(high, mid)? < reach],
            );
        }
        let Some(found) = candidates.rails(|e| (self.tangent)(e, self.budget))? else {
            return Ok(None);
        };
        let (shape, radius) = match self.ribs(rail)? {
            Some((shape, radius)) => (Some(shape), radius),
            None => (None, None),
        };
        Ok(Some(NurbsRound {
            rails: found,
            shape,
            radius,
        }))
    }

    /// The ribs' one shape and their constant radius, or `None` when they are of no one
    /// shape (`test_for_fillet_surface_u_or_v`).
    fn ribs(&mut self, rail: ParamAxis) -> Result<Option<(Shape, Option<f64>)>, LocalError> {
        let kv = self.s.knot_vector(rail);
        let (lo, hi) = kv.ends();
        let Some(first) = self.section(&self.iso(rail, lo)?)? else {
            return Ok(None);
        };
        let Some(last) = self.section(&self.iso(rail, hi)?)? else {
            return Ok(None);
        };
        if last.shape != first.shape {
            return Ok(None);
        }
        let mut constant = first.radius != 0.0 && (first.radius - last.radius).abs() <= self.zone;
        let knots: Vec<f64> = kv.interior_breakpoints().map(|(t, _)| t).collect();
        for t in knots {
            let Some(rib) = self.section(&self.iso(rail, t)?)? else {
                return Ok(None);
            };
            if rib.shape != first.shape {
                return Ok(None);
            }
            if (first.radius - rib.radius).abs() > self.zone {
                constant = false;
            }
        }
        Ok(Some((first.shape, constant.then_some(first.radius))))
    }

    /// `c` read as a fillet cross section within the zone, or `None`
    /// (`test_for_fillet_cross_section`).
    fn section(&mut self, c: &Arc<NurbsCurve<3>>) -> Result<Option<Section>, LocalError> {
        if degenerate(c) {
            return Ok(Some(Section {
                shape: Shape::Degenerate,
                radius: 0.0,
            }));
        }
        let domain = c.domain();
        let tol = self.zone;
        let a = c
            .derivs::<4>(domain.min(), Approach::Above)
            .map_err(CurveError::from)?;
        let b = c
            .derivs::<4>(domain.max(), Approach::Below)
            .map_err(CurveError::from)?;
        if Curve::Nurbs(Arc::clone(c))
            .line_within(domain, tol)
            .is_some()
        {
            return Ok(Some(Section {
                shape: Shape::Linear,
                radius: 0.0,
            }));
        }
        if let Some(radius) = arc(c, tol) {
            return Ok(Some(Section {
                shape: if c.is_rational() {
                    Shape::Circular
                } else {
                    Shape::NearCircular
                },
                radius,
            }));
        }
        let ends = [point(a[0]), point(b[0])];
        let radius = circle_through(ends, [vec(a[1]), vec(b[1])], CIRCLE_ANGLE_DEG).unwrap_or(0.0);
        let mid = point(
            c.point(domain.mid(), Approach::Above)
                .map_err(CurveError::from)?,
        );
        for degree in [3_u8, 5, 7] {
            let blend = hermite(&a, &b, degree)?;
            let at = |t: f64| -> Result<Point3, LocalError> {
                Ok(point(
                    blend.point(t, Approach::Above).map_err(CurveError::from)?,
                ))
            };
            if mid.distance(at(0.5)?) >= tol {
                continue;
            }
            // The pin's gap: the interpolant at ten samples, each to its foot on the rib.
            let mut far = 0.0_f64;
            for i in 0..SAMPLES {
                let q = at(fraction(i))?;
                far = far.max(self.gap(c, q)?);
            }
            if far < tol {
                return Ok(Some(Section {
                    shape: Shape::Blend(degree),
                    radius,
                }));
            }
        }
        Ok(None)
    }

    /// The surface's size along u and along v: the chord lengths through five points of its
    /// middle iso curves (the pin's `approximate_size`).
    fn sizes(&self) -> Result<[f64; 2], LocalError> {
        let d = self.s.domain();
        let along = |c: &NurbsCurve<3>| -> Result<f64, LocalError> {
            let dom = c.domain();
            let mut last: Option<Point3> = None;
            let mut sum = 0.0;
            for i in 0..5_u32 {
                let t = dom.min() + dom.length() * f64::from(i) / 4.0;
                let p = point(c.point(t, Approach::Above).map_err(CurveError::from)?);
                sum += last.map_or(0.0, |q| q.distance(p));
                last = Some(p);
            }
            Ok(sum)
        };
        let su = along(&*self.iso(ParamAxis::V, d.y_interval().mid())?)?;
        let sv = along(&*self.iso(ParamAxis::U, d.x_interval().mid())?)?;
        Ok([su, sv])
    }
}

/// `i` of [`SAMPLES`] spread over `[0, 1]`, the last at `1` exactly.
fn fraction(i: usize) -> f64 {
    if i + 1 >= SAMPLES {
        1.0
    } else {
        f64::from(u32::try_from(i).unwrap_or(0))
            / f64::from(u32::try_from(SAMPLES - 1).unwrap_or(1))
    }
}

/// Whether `n` is one point: every control point within the pin's zero, scaled to the
/// first's size, of the first (its convex hull is then that small).
fn degenerate(n: &NurbsCurve<3>) -> bool {
    let pts = n.points();
    let Some(&first) = pts.first() else {
        return true;
    };
    let p0 = point(first);
    let scaled = EFF_ZERO * (1.0 + p0.x.abs().max(p0.y.abs()).max(p0.z.abs()));
    pts.iter().all(|&p| point(p).distance(p0) <= scaled)
}

/// The radius of the circle `n` lies on within `tol`, by the pin's samples (`is_arc_base`):
/// the circle through its points at 0, 0.45 and 0.9 of its domain, each of ten samples
/// within `tol` of its radius and of its plane; the mean radius.
fn arc(n: &NurbsCurve<3>, tol: f64) -> Option<f64> {
    let dom = n.domain();
    let at = |f: f64| {
        n.point(dom.min() + dom.length() * f, Approach::Above)
            .ok()
            .map(point)
    };
    let (p1, p2, p3) = (at(0.0)?, at(0.45)?, at(0.9)?);
    let (v1, v2) = (p2 - p1, p3 - p1);
    let approx = p1.distance(p2) + p2.distance(p3);
    let z = v1.cross(v2);
    let zz = z.length_squared();
    if v1.length_squared() < EFF_ZERO * EFF_ZERO || zz < EFF_ZERO * EFF_ZERO {
        return None;
    }
    let centre =
        p1 + (z.cross(v1) * v2.length_squared() + v2.cross(z) * v1.length_squared()) / (2.0 * zz);
    let radius = centre.distance(p1);
    if radius > approx / EFF_ZERO_SQRT {
        return None;
    }
    let unit = z / zz.sqrt();
    let mut sum = radius;
    for i in 1..SAMPLES {
        let p = at(fraction(i))?;
        let r = p.distance(centre);
        if (r - radius).abs() > tol || (p - centre).dot(unit).abs() > tol {
            return None;
        }
        sum += r;
    }
    Some(sum / f64::from(u32::try_from(SAMPLES).unwrap_or(1)))
}

/// The radius of the circle through `p[0]` with tangent `t[0]` and through `p[1]`, when its
/// radius at `p[1]` is square to `t[1]` within `angle_deg` (`circle_from_points_tangents`).
fn circle_through(p: [Point3; 2], t: [Vec3; 2], angle_deg: f64) -> Option<f64> {
    let norm = t[0].cross(t[1]);
    if norm.length_squared() < EFF_ZERO * EFF_ZERO {
        return None;
    }
    let mut line = norm.cross(t[0]);
    if line.dot(p[1] - p[0]) < 0.0 {
        line = -line;
    }
    let line = line / line.length();
    let d = p[0] - p[1];
    // `|p0 + s line - p1| = s`: `s^2 (line.line - 1) + 2 s d.line + d.d = 0`. With a unit
    // `line` the square term is rounding, so the pin's quadratic solve keeps the linear root.
    let (a, b, c) = (line.dot(line) - 1.0, 2.0 * d.dot(line), d.dot(d));
    let s = if a.abs() < EFF_ZERO {
        if b.abs() < EFF_ZERO {
            return None;
        }
        -c / b
    } else {
        let disc = b * b - 4.0 * a * c;
        if disc < 0.0 {
            return None;
        }
        let q = disc.sqrt();
        ((-b - q) / (2.0 * a)).min((-b + q) / (2.0 * a))
    };
    if s.abs() < EFF_ZERO {
        return None;
    }
    let centre = p[0] + line * s;
    let to = p[1] - centre;
    let l = to.length() * t[1].length();
    if l == 0.0 {
        return None;
    }
    let angle = fmath::acos((to.dot(t[1]) / l).clamp(-1.0, 1.0)).to_degrees();
    ((angle - 90.0).abs() <= angle_deg).then_some(s)
}

/// The end interpolant of `degree` (3, 5 or 7) on `[0, 1]` through the jets `a` and `b`
/// (point and derivatives): the pin's `create_interpolating_curve` with two points,
/// uniform, which is one Bezier piece.
fn hermite(a: &[[f64; 3]; 4], b: &[[f64; 3]; 4], degree: u8) -> Result<NurbsCurve<3>, LocalError> {
    let (p0, p1) = (vec(a[0]), vec(b[0]));
    let (t0, t1) = (vec(a[1]), vec(b[1]));
    let (s0, s1) = (vec(a[2]), vec(b[2]));
    let (j0, j1) = (vec(a[3]), vec(b[3]));
    let n = f64::from(degree);
    let (n1, n2) = (n * (n - 1.0), n * (n - 1.0) * (n - 2.0));
    let pts: Vec<Vec3> = match degree {
        3 => vec![p0, p0 + t0 / n, p1 - t1 / n, p1],
        5 => vec![
            p0,
            p0 + t0 / n,
            p0 + t0 * (2.0 / n) + s0 / n1,
            p1 - t1 * (2.0 / n) + s1 / n1,
            p1 - t1 / n,
            p1,
        ],
        _ => vec![
            p0,
            p0 + t0 / n,
            p0 + t0 * (2.0 / n) + s0 / n1,
            p0 + t0 * (3.0 / n) + s0 * (3.0 / n1) + j0 / n2,
            p1 - t1 * (3.0 / n) + s1 * (3.0 / n1) - j1 / n2,
            p1 - t1 * (2.0 / n) + s1 / n1,
            p1 - t1 / n,
            p1,
        ],
    };
    let d = usize::from(degree);
    let mut knots = vec![0.0; d + 1];
    knots.extend(std::iter::repeat_n(1.0, d + 1));
    let kv = KnotVector::new(d, knots).map_err(CurveError::from)?;
    Ok(
        NurbsCurve::new(kv, pts.iter().map(|p| [p.x, p.y, p.z]).collect(), None)
            .map_err(CurveError::from)?,
    )
}

/// What [`tangent`] reads of a face whichever of its edges is asked, kept over all the edges one
/// request asks: where they lie on it and its uv box. Asked anew at each edge, a side split into
/// many is the square of their number.
#[derive(Debug, Default)]
pub(super) struct Sides {
    first: FirstUses,
    boxes: BTreeMap<FaceId, Option<Extent2d>>,
}

impl Sides {
    /// The uv box of `face`, its loops walked the first time it is asked, for the edge `e`: a unit
    /// for each use, with the stop asked at each.
    fn read(
        &mut self,
        face: Face<'_>,
        e: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Extent2d>, LocalError> {
        if let Some(over) = self.boxes.get(&face.id()) {
            return Ok(*over);
        }
        self.first.read(face, || {
            stop.check().map_err(|_| LocalError::Stopped)?;
            let paid = budget.charge(1);
            paid.map_err(|_| LocalError::SeamProofExhausted(e))
        })?;
        let over = face.uv_box();
        self.boxes.insert(face.id(), over);
        Ok(over)
    }
}

/// Whether the faces across `e` are proved tangent along it within the pin's 5 degrees
/// ([`RAIL_TANGENCY`]), by the certified largest angle of their normals
/// (`scx_surface::seam_proved_within`) over their exact NURBS images. An analytic face's image is
/// taken over its box; where the kind is closed (a turned face), the edge is read in two
/// halves, each over an image a turn wide centred on the half, so no image's own seam lies
/// on the piece it is read along. A NURBS face closed across a direction (a round all the
/// way round a boss, row `PF1448`) is read the same way: in two halves, each over the net
/// with its seam moved opposite the half ([`reseamed`]); with its seam on the piece, the
/// feet at the seam end are one or the other side of it, and no bound closes. Not proved
/// (no bound to be had, or none finer in floating point) is not tangent, as the pin skips an
/// edge its test rejects. A proof the budget cut short is no answer: read as not tangent, it
/// would end a chain early or drop a rail. A route by the faces' kinds, decided before any
/// proof: no retry. `known` is the request's, one for all the edges it asks.
///
/// # Errors
///
/// [`LocalError::SeamProofExhausted`] where the budget runs out, in the walk of a face, in the
/// images or in the proof; [`LocalError::Stopped`]; a defect for an edge or face the body does not have.
pub(super) fn tangent(
    body: &Brep,
    e: EdgeId,
    known: &mut Sides,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    let faces: Vec<FaceId> = edge.fins().map(|x| x.face).collect();
    let [a, b] = faces[..] else {
        return Ok(false);
    };
    let mut sides = Vec::with_capacity(2);
    for f in [a, b] {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let Some(over) = known.read(face, e, budget, stop)? else {
            return Ok(false);
        };
        sides.push((face, one_turn(face.surface(), over)));
    }
    let closed = sides.iter().any(|(face, _)| match face.surface() {
        Surface::Nurbs(n) => !closed_axes(n).is_empty(),
        other => periodic(other),
    });
    let pieces = if closed {
        let mid = interval.mid();
        vec![
            Extent1d::new(interval.min(), mid),
            Extent1d::new(mid, interval.max()),
        ]
    } else {
        vec![Some(*interval)]
    };
    for piece in pieces {
        let Some(piece) = piece else {
            return Ok(false);
        };
        let mut images = Vec::with_capacity(2);
        for (face, over) in &sides {
            let at = known.first.uv_on_edge(*face, e, piece.mid());
            let at = at.ok_or_else(|| absent(e.into()))?;
            let image = match face.surface() {
                Surface::Nurbs(n) => {
                    let Some(image) = reseamed(n, at) else {
                        return Ok(false);
                    };
                    image
                }
                other => other.to_nurbs(&centred(other, *over, at))?,
            };
            images.push(image);
        }
        let [sa, sb] = &images[..] else {
            return Ok(false);
        };
        match seam_proved_within(curve, &piece, [sa, sb], RAIL_TANGENCY, budget, stop) {
            Ok(true) => {}
            Err(_) if stop.check().is_err() => return Err(LocalError::Stopped),
            Err(GapError::Undecided {
                why: Short::Exhausted(_),
                ..
            }) => return Err(LocalError::SeamProofExhausted(e)),
            Ok(false) | Err(_) => return Ok(false),
        }
    }
    Ok(true)
}

/// Whether either direction of `s` is closed.
fn periodic(s: &Surface) -> bool {
    let d = s.domain();
    matches!(d.u, ParamDomain::Periodic { .. }) || matches!(d.v, ParamDomain::Periodic { .. })
}

/// The directions `n` is closed across: its period, or [`NurbsSurface::with_period`]'s proof.
fn closed_axes(n: &NurbsSurface<3>) -> Vec<ParamAxis> {
    [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .filter(|&a| n.period(a).is_some() || n.clone().with_period(a).is_ok())
        .collect()
}

/// `n` with its seam across each direction it is closed in moved opposite `at`, a point of its uv
/// ([`NurbsSurface::seam_moved`], the same point set), as [`centred`] holds an analytic face
/// to the turn centred on `at`: to the middle of the knot span holding the point half a turn
/// away, so a piece of a curve on it within a quarter turn of `at` either way meets no seam
/// where the net's spans are under half a turn (a rational circle's quarters). `n` as it is where it is closed in no direction; a
/// direction whose seam is a crease keeps it (a crease is part of the shape, and the edge
/// across it is no rail's piece). `None` where the seam cannot be moved to an exact period: no
/// image to read the edge on, not tangent.
fn reseamed(n: &Arc<NurbsSurface<3>>, at: Point2) -> Option<NurbsSurface<3>> {
    let axes = closed_axes(n);
    let mut out = (**n).clone();
    for axis in axes {
        let (lo, hi) = out.knot_vector(axis).ends();
        let half = 0.5 * (hi - lo);
        let c = match axis {
            ParamAxis::U => at.x,
            ParamAxis::V => at.y,
        };
        // a trim may run whole turns past the net's own
        let c = lo + (c - lo).rem_euclid(hi - lo);
        let t = if c - lo < half { c + half } else { c - half };
        // the seam goes in the middle of the knot span holding `t`, away from every knot:
        // a cut within rounding of a knot leaves the two, once the new domain's length is
        // made exact, as one knot past the net's degree
        let knots = out.knot_vector(axis).knots();
        let below = knots.iter().copied().filter(|&k| k <= t).fold(lo, f64::max);
        let above = knots.iter().copied().filter(|&k| k > t).fold(hi, f64::min);
        let t = 0.5 * (below + above);
        if t <= lo || t >= hi {
            continue;
        }
        match out.seam_moved(axis, t) {
            Ok(moved) => out = moved,
            // a crease stays the seam (doc above)
            Err(NurbsSurfaceError::SeamCrease { .. }) => {}
            Err(_) => return None,
        }
    }
    Some(out)
}

/// `over` with each periodic direction of `s` put as the turn centred on `at`, a point
/// of its uv (the face's box is at most a turn there).
fn centred(s: &Surface, over: Extent2d, at: Point2) -> Extent2d {
    let d = s.domain();
    let turn = |dom: &ParamDomain, e: Extent1d, c: f64| match *dom {
        ParamDomain::Periodic { period, .. } => {
            Extent1d::new(c - 0.5 * period, c + 0.5 * period).unwrap_or(e)
        }
        _ => e,
    };
    Extent2d::from_intervals(
        turn(&d.u, over.x_interval(), at.x),
        turn(&d.v, over.y_interval(), at.y),
    )
}

/// `over` with each periodic direction held to one turn: a face's box passes a whole turn
/// only by the rounding of its ends, which the kind's `to_nurbs` refuses.
pub(crate) fn one_turn(s: &Surface, over: Extent2d) -> Extent2d {
    let d = s.domain();
    let held = |dom: &ParamDomain, e: Extent1d| match *dom {
        ParamDomain::Periodic { period, .. } if e.length() > period => {
            Extent1d::new(e.min(), e.min() + period).unwrap_or(e)
        }
        _ => e,
    };
    Extent2d::from_intervals(held(&d.u, over.x_interval()), held(&d.v, over.y_interval()))
}

/// The faces across `rails` from `f`.
pub(super) fn supports(body: &Brep, f: FaceId, rails: &[Vec<EdgeId>; 2]) -> BTreeSet<FaceId> {
    rails
        .iter()
        .flatten()
        .filter_map(|&e| body.edge(e))
        .flat_map(|e| e.fins().map(|x| x.face).collect::<Vec<_>>())
        .filter(|&g| g != f)
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use core::f64::consts::TAU;

    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    use super::*;

    #[test]
    fn only_a_possible_pair_needs_tangent_proofs() {
        let [a, b, c, d] = [1, 2, 3, 4].map(EdgeId::from_raw);
        let mut one = Candidates::default();
        one.push(a, [true, false]);
        one.push(b, [false, false]);
        assert!(one.rails(|_| Err(LocalError::Stopped)).unwrap().is_none());

        let mut split = Candidates::default();
        split.push(a, [false, true]);
        split.push(b, [true, false]);
        split.push(c, [true, false]);
        let mut called = Vec::new();
        assert!(
            split
                .rails(|e| {
                    called.push(e);
                    Ok(false)
                })
                .unwrap()
                .is_none()
        );
        assert_eq!(called, [a]);

        let mut both = Candidates::default();
        both.push(a, [true, false]);
        both.push(b, [true, true]);
        both.push(c, [false, false]);
        both.push(d, [false, true]);
        let mut called = Vec::new();
        let rails = both
            .rails(|e| {
                called.push(e);
                Ok(e != a)
            })
            .unwrap();
        assert_eq!(called, [a, b, d]);
        assert_eq!(rails, Some([vec![b], vec![b, d]]));
    }

    /// A trim may run whole turns past the net's own: the seam is moved as at the same place
    /// inside it.
    #[test]
    fn a_net_is_reseamed_alike_from_a_place_whole_turns_away() {
        let wall = Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, 10.0 * TAU, 8.0).unwrap();
        let net = Surface::from(wall).to_nurbs(&over).unwrap();
        let net = Arc::new(net.with_period(ParamAxis::U).unwrap());
        let turn = net.period(ParamAxis::U).unwrap();
        for at in [0.1, 0.4, 0.8] {
            let here = Point2::new(at * turn, 3.0);
            let own = reseamed(&net, here).unwrap();
            assert_ne!(own, *net);
            for turns in [-2.0, -1.0, 1.0, 2.0] {
                let away = Point2::new((at + turns) * turn, 3.0);
                assert_eq!(reseamed(&net, away), Some(own.clone()), "{at} {turns}");
            }
        }
    }

    /// A quarter circle's end points and tangents are on one circle, of its radius.
    #[test]
    fn a_quarter_circle_s_ends_and_tangents_give_its_radius() {
        let p = [Point3::new(2.0, 0.0, 0.0), Point3::new(0.0, 2.0, 0.0)];
        let t = [Vec3::new(0.0, 1.0, 0.0), Vec3::new(-1.0, 0.0, 0.0)];
        let r = circle_through(p, t, CIRCLE_ANGLE_DEG).unwrap();
        assert!((r - 2.0).abs() < 1e-12, "{r}");
    }

    /// Tangents whose far end is not square to the circle's radius give no circle.
    #[test]
    fn tangents_off_the_circle_give_none() {
        let p = [Point3::new(2.0, 0.0, 0.0), Point3::new(0.0, 2.0, 0.0)];
        let t = [Vec3::new(0.0, 1.0, 0.0), Vec3::new(-1.0, 0.3, 0.0)];
        assert!(circle_through(p, t, CIRCLE_ANGLE_DEG).is_none());
    }

    /// Each interpolant holds the end jets it is built from.
    #[test]
    fn the_interpolants_hold_their_end_jets() {
        let a = [
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [0.5, -1.0, 0.0],
            [0.1, 0.0, 0.3],
        ];
        let b = [
            [3.0, 1.0, 0.0],
            [0.0, 1.0, 1.0],
            [-0.5, 0.0, 0.2],
            [0.0, 0.4, 0.0],
        ];
        for (degree, order) in [(3_u8, 2), (5, 3), (7, 4)] {
            let h = hermite(&a, &b, degree).unwrap();
            let s = h.derivs::<4>(0.0, Approach::Above).unwrap();
            let e = h.derivs::<4>(1.0, Approach::Below).unwrap();
            for k in 0..order {
                for i in 0..3 {
                    assert!((s[k][i] - a[k][i]).abs() < 1e-12, "{degree} {k}");
                    assert!((e[k][i] - b[k][i]).abs() < 1e-12, "{degree} {k}");
                }
            }
        }
    }

    /// A rational quarter circle is an arc of its radius; a wavy cubic is not.
    #[test]
    fn a_rational_quarter_circle_is_an_arc() {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let q = NurbsCurve::new(
            kv,
            vec![[3.0, 0.0, 1.0], [3.0, 3.0, 1.0], [0.0, 3.0, 1.0]],
            Some(vec![1.0, w, 1.0]),
        )
        .unwrap();
        let r = arc(&q, 1e-9).unwrap();
        assert!((r - 3.0).abs() < 1e-12, "{r}");
        let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::new(
            kv,
            vec![
                [0.0, 0.0, 0.0],
                [1.0, 2.0, 0.0],
                [2.0, -2.0, 0.0],
                [3.0, 0.0, 0.0],
            ],
            None,
        )
        .unwrap();
        assert!(arc(&c, 1e-6).is_none());
    }

    /// A point rib is degenerate; a short segment is not.
    #[test]
    fn a_point_rib_is_degenerate() {
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let p = NurbsCurve::new(kv.clone(), vec![[1.0, 2.0, 3.0]; 2], None).unwrap();
        assert!(degenerate(&p));
        let s = NurbsCurve::new(kv, vec![[1.0, 2.0, 3.0], [1.0, 2.0, 3.001]], None).unwrap();
        assert!(!degenerate(&s));
    }
}
