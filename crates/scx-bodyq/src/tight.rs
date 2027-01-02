// Written for solidcorex. Apache-2.0.
//! [`tight_box`]: a certified box of a finished entity, as tight as its trims allow
//! (research 74 §2.3, §22, BW2).
//!
//! The box of a trimmed face is not the box of its surface over the face's uv hull
//! (`Face::bounding_box`, which is certified but loose where a trim cuts across a bulge). It
//! is found per side, as the largest value of one coordinate over the face. That maximum is
//! at the boundary or at a critical point of the coordinate over the face's interior, so the
//! search is two parts, each outward-rounded and so certified:
//!
//! - **The boundary.** Each edge's curve over its interval is searched in one parameter: a
//!   cell is dropped when its enclosure lies at or below the best end so far, or when the
//!   enclosure of the derivative excludes 0 (a monotone cell's largest value is at an end of
//!   the cell, whose value was read where it was cut); a cell whose range is within the
//!   tolerance is taken whole, else narrowed to its turning point by an interval Newton step
//!   on the derivative (the pin solves for these points), or halved where no step applies.
//!   Across a knot of a NURBS curve the derivative's enclosure holds both sides, so a kink
//!   is a candidate until it is pinned down. A B-spline's spans (rational or not) are first
//!   read by their control hulls, and only those whose hull passes the best known value by
//!   more than the tolerance are searched. A whole rational quadratic span between double
//!   knots (a circle's or a screw path's arc) has its largest in closed form instead
//!   ([`conic_span_max`]), so it is never searched.
//! - **The interior.** The face's uv hull is searched the same way with
//!   [`Surface::along`], which also encloses the two partials of the coordinate. A cell with a
//!   partial that excludes 0 has no critical point, nor a ridge, for one that ends on a line
//!   where a partial may step is read past it ([`Surface::past_steps`]); a cell [`Face::side_of_cell`] proves
//!   outside the face holds no point of it. What is left is halved on the partial whose
//!   enclosure moves the range most, until its range is within the tolerance. A trim that is
//!   itself the maximum (a cut of a cylinder at `z = 0.3`) leaves no cell at all: the
//!   boundary term is the answer.
//! - **Closed forms first** (BW12, the "sure box"). A line, circle or ellipse edge has its
//!   largest at an end or at one interior peak (`c + hypot(p, q)` at `atan2(q, p)`), so it
//!   is boxed from its ends and that peak when `iv` holds it, with no cell. On a face, the
//!   surface's own interior extreme is closed form too (research 74 §55c for the sphere): a
//!   plane and a cylinder have none the boundary does not reach, a cone's is its apex, a
//!   sphere's and a ring torus's one point. A face that holds that point reaches it; one
//!   that proves it outside has its largest on the boundary. A revolution about a world
//!   axis is bounded from its generator: along the axis by the generator's own extreme,
//!   across it by the generator's largest distance from the axis (PF1689, `Run::revolved`);
//!   a face that holds a point reaching the bound within the tolerance takes the bound. An
//!   extrusion, a drafted wall, and a line revolved, screwed or carried along a path are
//!   affine along their `v` lines, so, as a plane, they have no interior extreme the
//!   boundary does not reach (PF1689).
//!   Only a NURBS or other procedural face, a horn torus, or a region test that cannot tell
//!   (the point near the boundary) runs the cells. The search's cells each ask the region, which is what made a sphere's
//!   view cost milliseconds.
//!
//! The tolerance is a thousandth of the body's coincidence zone (and never below the rounding
//! of the entity's coordinates), so the box exceeds the true one by about that and by the
//! entity's accuracy and the zone it is grown by, as `Face::bounding_box` is. It is met with
//! that box, so it is never looser. Every search ends after a set number of cells (`Cells`, `Aim`),
//! at the bound proved by then; how loose that is shows in what was reached ([`TightBox::inner`]).
//!
//! **Memo and work** (04 row 104; R8). The answer for an edge and for a face is kept in the
//! caller's [`Scratch`] with the work it cost, in cells enclosed. The entry holds the full
//! input the answer was computed from (curve and interval; surface and every use's pcurve,
//! sense and edge), and a hit needs it equal, so a hash collision only replaces an entry. A
//! curve or surface held behind an `Arc` is equal at once when it is the entry's own
//! allocation (the entry keeps it alive, and it is never changed in place), so a warm hit on
//! a large polyline does not read its points (74 §55g). A hit charges the recorded work at
//! once, so a budget stops at the same place warm or cold. Only a finished answer is kept.
//! The body is `&Brep` and nothing is written to it.

use core::cmp::Ordering;
use core::f64::consts::{PI, TAU};
use std::collections::{BTreeSet, BinaryHeap};
use std::sync::Arc;

use scx_base::hash::mix;
use scx_brep::op::{Cx, Memo, Scratch, Weigh};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, Face, UseGeom, UvSide};
use scx_curve::arcs::Arcs;
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::math::Affine;
use scx_num::ring::Ring;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{
    Definition, Generator, Motion, PathMotion, RadialLaw, Revolution, Screw, Surface, Sweep,
};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};

/// A revolution's turn and a conic generator's angle in the definition's quarter-arc
/// parameter (`scx_surface`'s `TURN`: four quarter arcs over `[0, 1]`).
const TURN: Arcs = Arcs::turn(1.0);
/// The most halvings of one cell before its range is taken as it is (a certified overshoot of
/// a cell that small, never a silent cut).
const MAX_DEPTH: u32 = 60;
/// The cells one side's search of a face reads depth first ([`Cells`]).
const CELLS: u32 = 4096;
/// The cells it reads in all: so many, and so many more for each piece of its surface
/// ([`pieces`]), as each may have a top of its own.
const MOST_CELLS: u32 = 12_288;
const PIECE_CELLS: u32 = 16;
/// The cells one side's search of an edge reads at its tolerance, and then at each one wider
/// ([`Aim`]).
const SPANS: u32 = 65_536;
const SPANS_MORE: u32 = 4096;
/// How far past an end of its interval a conic's peak parameter still counts as inside
/// ([`conic_peak`], [`turn_conic_max`]): its value there exceeds the end's by less than
/// `r * 1e-18` (`r * 4e-17` in the quarter-arc parameter), below the rounding; counting a
/// peak inside is always safe.
const PEAK_SLOP: f64 = 1e-9;
/// The even samples [`locate`] starts from: a guess's start, checked against a proved bound,
/// so more only finds more of a generator's narrow peaks.
const LOCATE_SAMPLES: usize = 32;
/// The tolerance as a fraction of the coincidence zone.
const TOL_OF_ZONE: f64 = 1e-3;
/// The tolerance's floor as a fraction of the entity's largest coordinate (above the
/// rounding of its enclosures).
const TOL_FLOOR: f64 = 9.1e-13;
/// How far from a turn and a shift a path sweep's placement may be to keep sizes ([`carried_off`]):
/// far above the rounding of a turn's entries.
const RIGID: f64 = 1e-12;

/// A certified box of `e`: the hull of its edges' and faces' tight boxes, each as tight as
/// its trims allow, grown by its accuracy and the body's resolution (so it is within
/// `Face::bounding_box` and `Edge::bounding_box` where those exist). A region's and a shell's
/// box is the hull of its faces' (wire edges and lone vertices of a shell included).
///
/// The answers for edges and faces are kept in `cx.scratch`; a hit charges the work its fill
/// recorded to the call's budget (`cx.budget()`), so the call stops at the same place whether
/// warm or cold.
///
/// # Errors
///
/// [`BodyqRefusal::NoEntity`] for an entity the body does not have;
/// [`BodyqError::Exhausted`] or [`BodyqError::Cancelled`]; [`BodyqDefect::NoFaceBox`],
/// [`BodyqDefect::NoUvBox`], [`BodyqDefect::NoEdgeBox`] or [`BodyqDefect::Surface`] where a
/// face or edge of a finished body cannot be enclosed (a bug in the body or in the query);
/// never a default box.
pub fn tight_box(body: &Brep, e: Entity, cx: &mut Cx<'_>) -> Result<Extent3d, BodyqError> {
    tight_boxes(body, e, cx).map(|b| b.outer)
}

/// The two boxes of one search of `e` (PF1383): the certified outer box [`tight_box`] gives,
/// and the inner box of the values the search reached at points of the entity, as the pin's
/// tight box reports its float extremes (`tight_face_box`, not grown). Each side of `inner`
/// is a coordinate of a point evaluated on the entity, so the true box holds `inner` up to
/// the rounding of that evaluation, and `outer` holds the true box. A side found by the cells
/// is within the search's tolerance of the outer side before growth, or as far inside it as a
/// search ended early left it; a face side whose cells
/// are not proved inside the face's trims keeps the boundary's value, so `inner` is looser
/// there than the true box, never larger.
///
/// # Errors
///
/// As [`tight_box`].
pub fn tight_boxes(body: &Brep, e: Entity, cx: &mut Cx<'_>) -> Result<TightBox, BodyqError> {
    let mut budget = cx.budget();
    let mut run = Run {
        body,
        scratch: cx.scratch,
        budget: &mut budget,
        stop: cx.stop,
        floor: UNSEEDED,
        reads: Vec::new(),
    };
    run.entity(e)
}

/// A tight box with the values it reached ([`tight_boxes`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TightBox {
    /// The box of the values reached at points of the entity (each the float value of a
    /// point's evaluation): within the true box up to that rounding, not grown.
    pub inner: Extent3d,
    /// The certified box, holding the true box: grown by the accuracy and the zone, as
    /// [`tight_box`] gives it.
    pub outer: Extent3d,
    /// Per side ([`slot`]), a value `sign * coordinate` is proved to reach at a point of the
    /// entity: the low end of an enclosure of such a point, or its exact coordinate. `-inf`
    /// where none is known.
    held: [f64; 6],
}

impl TightBox {
    /// The box about both.
    #[must_use]
    pub fn union(self, b: Self) -> Self {
        let mut held = self.held;
        raise(&mut held, b.held);
        Self {
            inner: self.inner.union(b.inner),
            outer: self.outer.union(b.outer),
            held,
        }
    }

    /// How far each coordinate of `inner`'s least and greatest corner may be from the true
    /// box's, rounded up. A side of the true box (that of the entity's curves, surfaces and
    /// points as the body has them) is at most `outer`'s and at least a value proved to be
    /// reached, so the bound holds on both sides of the float value `inner` has: it may be
    /// past the entity by the rounding of a point's evaluation, which cancels for a part far
    /// from its frame's origin. Infinite where no point is proved to reach near the side.
    #[must_use]
    pub fn inner_error(&self) -> [[f64; 3]; 2] {
        let (out, inn) = (signed_sides(self.outer), signed_sides(self.inner));
        let mut off = [f64::INFINITY; 6];
        for (off, ((o, n), h)) in off.iter_mut().zip(out.iter().zip(inn).zip(self.held)) {
            *off = round_up(o - n).max(round_up(n - h)).max(0.0);
        }
        let [hx, lx, hy, ly, hz, lz] = off;
        [[lx, ly, lz], [hx, hy, hz]]
    }
}

/// A box's sides as [`slot`] has them, each the largest `sign * coordinate`.
fn signed_sides(b: Extent3d) -> [f64; 6] {
    let (lo, hi) = (b.min(), b.max());
    [hi.x, -lo.x, hi.y, -lo.y, hi.z, -lo.z]
}

/// Each of `held` raised to that of `by`.
fn raise(held: &mut [f64; 6], by: [f64; 6]) {
    for (h, b) in held.iter_mut().zip(by) {
        *h = h.max(b);
    }
}

/// A value `dir . S` is proved to reach at `at` in uv: the low end of its enclosure there, less
/// [`face_off`]; `-inf` where it has none.
fn proved_at(face: Face<'_>, dir: Vec3, at: Point2) -> f64 {
    Extent2d::from_point(at)
        .and_then(|cell| face.surface().range_along(dir, cell))
        .filter(|r| r.is_finite())
        .map_or(f64::NEG_INFINITY, |r| match face_off(face) {
            Some(0.0) => r.lo,
            Some(off) => round_down(r.lo - off),
            None => f64::NEG_INFINITY,
        })
}

/// How far, bounded above, the points of `curve` over `iv` lie from the curve of its control
/// points. A rational curve's points are read from its stored numerators over its weights
/// ([`Curve::point`], [`Curve::point_over`] at a point), its jets and its loose box from its
/// control points, which those are only near ([`NurbsCurve::numerators_off`]). About a rounding of
/// the points, but for weights so small that their numerators have lost their last places. 0 for
/// any other curve.
pub(crate) fn stored_off(curve: &Curve, iv: Extent1d) -> f64 {
    match curve {
        Curve::Nurbs(n) if n.is_rational() => n.numerators_off(iv.min(), iv.max()),
        _ => 0.0,
    }
}

/// How far, bounded above, the points of the face's surface lie from the surface of its
/// generator's control points ([`stored_off`]): what its loose box and its cells' ranges may miss.
/// `None` where that is not bounded ([`carried_off`]).
fn face_off(face: Face<'_>) -> Option<f64> {
    carried_off(face.surface())
}

/// [`face_off`] of a surface: its generator's own distance times the most the surface scales the
/// generator by. `None` for a rational generator with a distance that is read for its tangent or
/// normal too (a drafted wall, an offset, an image under a volume map, a meridian section): how
/// much further those lie apart is not bounded here. 0 for any other surface; a blend is its net,
/// read as any NURBS surface is.
pub(crate) fn carried_off(surface: &Surface) -> Option<f64> {
    let Surface::Procedural(p) = surface else {
        return Some(0.0);
    };
    let (off, scale) = match p.definition() {
        Definition::Revolution(r) => (profile_off(&r.generator(), r.range()), Some(1.0)),
        Definition::Extrusion(e) => (profile_off(&e.generator(), e.range()), Some(1.0)),
        Definition::Sweep(s) => {
            let scale = match (s.motion(), s.generator()) {
                (_, Generator::Meridian { .. }) => None,
                // A radial law adds the same shift to every point of a turn.
                (Motion::Screw(_), _) => Some(1.0),
                (Motion::Path(m), _) => path_scale(m, p.domain().u),
                _ => None,
            };
            (profile_off(&s.generator(), s.range()), scale)
        }
        Definition::DraftWall(d) => (profile_off(&d.generator(), d.range()), None),
        Definition::Offset(o) => (carried_off(o.base())?, None),
        Definition::InVolume(i) => (carried_off(i.base())?, None),
        Definition::Blend(_) => return Some(0.0),
        _ => return None,
    };
    if off == 0.0 {
        return Some(0.0);
    }
    // A turn's own rounding, and a placement's within [`RIGID`].
    scale.map(|k| round_up(off * k * (1.0 + 8.0 * RIGID)))
}

/// A box that holds `surface` over `uv` where the distance to its generator's control points'
/// surface is not bounded ([`carried_off`]), from its base or generator alone, grown by its own
/// distance: whichever way a normal points, it is a unit long. So an offset is within its distance of
/// its base, a drafted wall within `|v t|` of its generator raised along `up`, and a meridian
/// section is read from its profile's box ([`section_box`]). An image under a volume map is in the map's
/// box of the base's. Far wider than a searched box. `None` where one of these is not finite.
fn plain_box(surface: &Surface, uv: Extent2d) -> Option<Extent3d> {
    if let Some(off) = carried_off(surface) {
        return grown_by_off(surface.box_over(uv)?, off);
    }
    let Surface::Procedural(p) = surface else {
        return None;
    };
    // The base's uv, a direction run against it negated.
    let through = |[fu, fv]: [bool; 2]| {
        let (lo, hi) = (uv.min(), uv.max());
        let on = |f: bool, a: f64, b: f64| if f { (-b, -a) } else { (a, b) };
        let ((u0, u1), (v0, v1)) = (on(fu, lo.x, hi.x), on(fv, lo.y, hi.y));
        Extent2d::from_bounds(u0, v0, u1, v1)
    };
    // Past a unit vector's own rounding.
    let unit = |d: f64| round_up(d.abs() * (1.0 + 8.0 * RIGID));
    match p.definition() {
        Definition::Offset(o) => {
            let base = plain_box(o.base(), through(o.flip())?)?;
            placed_box(o.place(), sides_of(base.grown(unit(o.distance().mm()))?))
        }
        Definition::InVolume(i) => {
            let base = plain_box(i.base(), through(i.flip())?)?;
            placed_box(i.place(), sides_of(i.map().bound(&base)?))
        }
        Definition::DraftWall(d) => {
            let g = profile_box(&d.generator(), uv.x_interval())?;
            let v = Ivl::new(uv.min().y, uv.max().y);
            let lean = unit(d.slope() * v.mag());
            let up = d.up().as_vec().map(Ivl::from);
            let raised = sides_of(g.grown(lean)?) + up * v;
            placed_box(d.place(), raised)
        }
        Definition::Sweep(s) => section_box(s, uv),
        _ => None,
    }
}

/// The box of a meridian section's screw sweep over `uv`, from its profile's box. Both its formulas
/// are read in intervals step by step on the frame as it is stored, so what that frame is off a
/// square one (a radial direction a few roundings along the axis) and each step's rounding are in
/// it: the section `M = O + e r + k (z - lambda a)` of a profile point `O + w`, for `x = w . e`,
/// `y = w . (k x e)`, `z = w . k`, `r = |(x, y)|` and `a` the angle of `(x, y)`; and its turn `O + k
/// ((M - O) . k + lambda theta) + r' cos theta + (k x r') sin theta`, `r'` the part of `M - O` off
/// `k`, by the largest that sum of cosine and sine is. `None` for a screw with a radial law, which
/// no section has, and for a sweep that is not of these.
fn section_box(s: &Sweep, uv: Extent2d) -> Option<Extent3d> {
    let generator = s.generator();
    let (Motion::Screw(m), Generator::Meridian { radial, .. }) = (s.motion(), &generator) else {
        return None;
    };
    if m.law().is_some_and(|l| !l.is_nought()) {
        return None;
    }
    // Past the rounding of a sine, an arctangent and a root.
    let past = |a: Ivl| {
        let by = 8.0 * RIGID * a.mag();
        Ivl::new(round_down(a.lo - by), round_up(a.hi + by))
    };
    let (e, k) = (radial.as_vec(), m.axis().as_vec());
    let f = k.cross(e).map(Ivl::from);
    let (o, e, k) = (
        m.origin().map(Ivl::from),
        e.map(Ivl::from),
        k.map(Ivl::from),
    );
    let lambda = past(Ivl::from(m.pitch()) / Ivl::from(TAU));
    let w = sides_of(profile_box(&generator, uv.y_interval())?) - o;
    let (x, y, z) = (w.dot(e), w.dot(f), w.dot(k));
    let r = past((x.square() + y.square()).sqrt());
    // The angle is no more than its tangent on the radial direction's side, else half a turn.
    let a = if x.lo > 0.0 {
        (Ivl::from(y.mag()) / Ivl::from(x.lo)).hi.min(0.5 * PI)
    } else {
        PI
    };
    let a = past(Ivl::new(-a, a));
    let w = o + e * r + k * (z - lambda * a) - o;
    let along = w.dot(k);
    let off = w - k * along;
    let across = k.cross(off);
    let turned = |a: Ivl, b: Ivl| {
        let most = past((a.square() + b.square()).sqrt()).hi;
        Ivl::new(-most, most)
    };
    let ring = Vec3::new(
        turned(off.x, across.x),
        turned(off.y, across.y),
        turned(off.z, across.z),
    );
    let theta = past(m.turn_over(uv.min().x).hull(m.turn_over(uv.max().x)));
    let b = o + k * (along + lambda * theta) + ring;
    Extent3d::from_bounds(b.x.lo, b.y.lo, b.z.lo, b.x.hi, b.y.hi, b.z.hi)
}

/// The box of a rational generator over `iv`, holding its stored curve ([`stored_off`]).
fn profile_box(generator: &Generator, iv: Extent1d) -> Option<Extent3d> {
    let (Generator::Nurbs(n) | Generator::Meridian { source: n, .. }) = generator else {
        return None;
    };
    let curve = Curve::Nurbs(Arc::clone(n));
    let b = curve.enclose_over(iv.min(), iv.max());
    let b = Extent3d::from_bounds(b.x.lo, b.y.lo, b.z.lo, b.x.hi, b.y.hi, b.z.hi)?;
    grown_by_off(b, stored_off(&curve, iv))
}

/// `b` as a point of intervals.
fn sides_of(b: Extent3d) -> Point3<Ivl> {
    let (lo, hi) = (b.min(), b.max());
    Point3::new(
        Ivl::new(lo.x, hi.x),
        Ivl::new(lo.y, hi.y),
        Ivl::new(lo.z, hi.z),
    )
}

/// The box of the image of `p` under `place`; `None` where it is not finite.
fn placed_box(place: &Affine, p: Point3<Ivl>) -> Option<Extent3d> {
    let q = if *place == Affine::IDENTITY {
        p
    } else {
        let [x, y, z, t] = [
            place.x_axis(),
            place.y_axis(),
            place.z_axis(),
            place.translation_part(),
        ]
        .map(|a| a.map(Ivl::from));
        (t + x * p.x + y * p.y + z * p.z).to_point()
    };
    Extent3d::from_bounds(q.x.lo, q.y.lo, q.z.lo, q.x.hi, q.y.hi, q.z.hi)
}

/// The most a path sweep scales its profile by over its range `u` (its law, 1 at the path's start
/// and [`PathMotion::end_scale`] at its end, runs on past both), and at least 1: what lies along
/// its axis keeps its size. A placement that is no turn and shift stretches by no more than the
/// root of its axes' squares.
fn path_scale(m: &PathMotion, u: ParamDomain) -> Option<f64> {
    let ParamDomain::Bounded(range) = u else {
        return None;
    };
    let place = m.place();
    let placed = if place.is_rigid(RIGID) {
        1.0
    } else {
        let axes = [place.x_axis(), place.y_axis(), place.z_axis()];
        axes.iter().map(|a| a.dot(*a)).sum::<f64>().sqrt()
    };
    let at = |u: f64| {
        let a = if m.flipped() { -u } else { u };
        1.0 + (m.end_scale() - 1.0) * a / m.path().length()
    };
    Some(placed * at(range.min()).max(at(range.max())).max(1.0))
}

/// [`stored_off`] of a generator over its range.
fn profile_off(generator: &Generator, range: Extent1d) -> f64 {
    match generator {
        Generator::Nurbs(n) | Generator::Meridian { source: n, .. } if n.is_rational() => {
            n.numerators_off(range.min(), range.max())
        }
        _ => 0.0,
    }
}

/// `b` grown by `off`; `None`, no bound, where that is not finite.
fn grown_by_off(b: Extent3d, off: f64) -> Option<Extent3d> {
    if off == 0.0 { Some(b) } else { b.grown(off) }
}

/// The edge's loose box ([`Edge::bounding_box`]), holding the stored curve ([`stored_off`]).
fn edge_loose(edge: Edge<'_>) -> Option<Extent3d> {
    let off = match edge.shape() {
        EdgeShape::Curve { curve, interval } => stored_off(curve, *interval),
        EdgeShape::Collapsed => 0.0,
    };
    grown_by_off(edge.bounding_box()?, off)
}

/// The face's loose box ([`Face::bounding_box`]), holding what the surface carries of its
/// stored generator ([`face_off`]); `None`, no bound, where that is not proved.
fn face_loose(face: Face<'_>) -> Option<Extent3d> {
    grown_by_off(face.bounding_box()?, face_off(face)?)
}

/// The range of `sign * coordinate(axis)` of the control point `k` as the curve has it: its
/// stored numerator over its weight. The control point itself where the weight is 1 or there
/// is none.
fn control(n: &NurbsCurve<3>, k: usize, axis: usize, sign: f64) -> Option<Ivl> {
    if let (Some(weights), Some(weighted)) = (n.weights(), n.weighted_points()) {
        let w = *weights.get(k)?;
        if w != 1.0 {
            let h = Ivl::from(*weighted.get(k)?.get(axis)?);
            return Some(signed(h.div_ulp(Ivl::from(w)), sign));
        }
    }
    Some(Ivl::from(sign * *n.points().get(k)?.get(axis)?))
}

/// `sign` along `axis`.
fn along_axis(axis: usize, sign: f64) -> Vec3 {
    match axis {
        0 => Vec3::new(sign, 0.0, 0.0),
        1 => Vec3::new(0.0, sign, 0.0),
        _ => Vec3::new(0.0, 0.0, sign),
    }
}

/// A tight box owns nothing on the heap.
impl Weigh for TightBox {
    fn heap_bytes(&self) -> usize {
        0
    }
}

/// [`tight_box`] charging a budget the caller keeps, for a caller that boxes many entities
/// under one budget.
///
/// # Errors
///
/// As [`tight_box`].
pub fn tight_box_charged(
    body: &Brep,
    e: Entity,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Extent3d, BodyqError> {
    let mut run = Run {
        body,
        scratch,
        budget,
        stop,
        floor: UNSEEDED,
        reads: Vec::new(),
    };
    run.entity(e).map(|b| b.outer)
}

/// [`tight_boxes`] charging a budget the caller keeps (the inner and outer box of one search),
/// for a caller that boxes many entities under one budget ([`wall_scan`](crate::wall_scan)
/// reads the inner box, the pin's tight face box).
///
/// # Errors
///
/// As [`tight_box`].
pub fn tight_boxes_charged(
    body: &Brep,
    e: Entity,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<TightBox, BodyqError> {
    let mut run = Run {
        body,
        scratch,
        budget,
        stop,
        floor: UNSEEDED,
        reads: Vec::new(),
    };
    run.entity(e)
}

/// A certified box of the whole body: every face, wire edge and lone vertex, each as
/// [`tight_box`] gives it. Charged as [`tight_box`] is.
///
/// # Errors
///
/// [`BodyqRefusal::EmptyBody`] for a body with nothing to box, else as [`tight_box`].
pub fn tight_body_box(body: &Brep, cx: &mut Cx<'_>) -> Result<Extent3d, BodyqError> {
    tight_body_boxes(body, cx).map(|b| b.outer)
}

/// [`tight_body_box`] with the values it reached, as [`tight_boxes`] gives them.
///
/// # Errors
///
/// As [`tight_body_box`].
pub fn tight_body_boxes(body: &Brep, cx: &mut Cx<'_>) -> Result<TightBox, BodyqError> {
    let mut budget = cx.budget();
    let mut run = Run {
        body,
        scratch: cx.scratch,
        budget: &mut budget,
        stop: cx.stop,
        floor: UNSEEDED,
        reads: Vec::new(),
    };
    run.whole()
}

type Res<T> = Result<T, BodyqError>;

/// One call's state.
struct Run<'a> {
    body: &'a Brep,
    scratch: &'a mut Scratch,
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// What the box so far already holds, per side ([`slot`]): a search of an edge or face
    /// passes over what lies at or below it ([`Run::whole`]); `-inf` (nothing) for an entity
    /// boxed on its own.
    floor: [f64; 6],
    /// Each edge's reads ([`EdgeRead`]) by its id's index, made the first time the call
    /// asks: a face reads each of its uses' edges and then boxes each edge, and a body's
    /// faces share their edges.
    reads: Vec<Option<EdgeRead>>,
}

/// What one call reads of an edge before its box: its input, the largest coordinate in
/// reach ([`in_reach`]), the tolerance it is searched at and its scratch key's words
/// ([`edge_words`]). Each reads points of the curve, so each is read once per call.
#[derive(Clone)]
struct EdgeRead {
    input: EdgeIn,
    reach: f64,
    tol: f64,
    words: EdgeWords,
}

/// An edge's scratch key words: at most nine (a curve's tag, interval and end points).
#[derive(Clone, Copy, Default)]
struct EdgeWords {
    w: [u64; 9],
    len: usize,
}

impl EdgeWords {
    fn get(&self) -> &[u64] {
        self.w.get(..self.len).unwrap_or(&self.w)
    }
}

/// A floor's bits, as a memo entry keeps them: an answer searched above one floor is not
/// another's.
#[derive(Clone, Copy, PartialEq, Eq)]
struct Floor([u64; 6]);

/// A floor owns nothing on the heap.
impl Weigh for Floor {
    fn heap_bytes(&self) -> usize {
        0
    }
}

/// No floor: every side is searched in full.
const UNSEEDED: [f64; 6] = [f64::NEG_INFINITY; 6];

/// The index of a side in a floor: `axis` and `sign` (`+1` for the largest coordinate, `-1`
/// for the least, as the searches take `sign * coordinate`).
fn slot(axis: usize, sign: f64) -> usize {
    2 * axis + usize::from(sign < 0.0)
}

/// What the body's pass has boxed so far ([`Run::whole`]), per side ([`slot`]) as the
/// largest `sign * coordinate`: the outer side (grown, certified) and the inner one (a
/// value reached at a point of the body), with the value proved to be reached.
struct SoFar {
    outer: [f64; 6],
    inner: [f64; 6],
    held: [f64; 6],
}

impl SoFar {
    /// The floor for an entity grown by `margin`: per side, the least of the inner side and
    /// the outer side less `margin` (rounded down). A point at or below it is in the box so
    /// far once grown by `margin`, and no higher than a value the body reaches, so a search
    /// that passes over it changes neither box.
    fn floor(&self, margin: f64) -> [f64; 6] {
        let mut f = UNSEEDED;
        for (i, x) in f.iter_mut().enumerate() {
            if let (Some(&o), Some(&n)) = (self.outer.get(i), self.inner.get(i)) {
                *x = n.min(round_down(o - margin));
            }
        }
        f
    }

    /// Adds an entity's raw box searched above `floor`, grown by `margin` and met with its
    /// `loose` box: a side whose search found nothing above the floor adds nothing outside
    /// (the box so far holds it); every inner side is a value reached.
    fn add(&mut self, raw: TightBox, floor: [f64; 6], margin: f64, loose: Option<Extent3d>) {
        let (out, inn) = (signed_sides(raw.outer), signed_sides(raw.inner));
        let cap = loose.map_or([f64::INFINITY; 6], signed_sides);
        raise(&mut self.held, raw.held);
        for i in 0..6 {
            let (Some(&o), Some(&n), Some(&f), Some(&c)) =
                (out.get(i), inn.get(i), floor.get(i), cap.get(i))
            else {
                continue;
            };
            if let Some(x) = self.inner.get_mut(i) {
                *x = x.max(n);
            }
            if o > f
                && let Some(x) = self.outer.get_mut(i)
            {
                *x = x.max(round_up(o + margin).min(c));
            }
        }
    }

    fn boxes(&self) -> Option<TightBox> {
        let [ox, nx, oy, ny, oz, nz] = self.outer;
        let [ix, jx, iy, jy, iz, jz] = self.inner;
        Some(TightBox {
            outer: Extent3d::from_bounds(-nx, -ny, -nz, ox, oy, oz)?,
            inner: Extent3d::from_bounds(-jx, -jy, -jz, ix, iy, iz)?,
            held: self.held,
        })
    }
}

/// What an edge's raw box is computed from.
#[derive(Clone)]
enum EdgeIn {
    Curve(Curve, Extent1d),
    Point(Point3),
}

/// What a face's raw box is computed from: its surface and, per loop, each use's sense,
/// pcurve and edge input.
#[derive(Clone)]
struct FaceIn {
    /// How far the entity's box is grown (its accuracy and the zone): the search reads the
    /// loose box, which carries it.
    margin: f64,
    surface: Surface,
    loops: Vec<Vec<(Sense, UseGeom, EdgeIn)>>,
}

/// Equal inputs (the memo's hit test). A NURBS curve, a chart pcurve, a NURBS surface or a
/// procedural surface is shared behind an `Arc` and never changed in place, so one that is the
/// same allocation is equal without reading its points: an entry keeps its input alive, so
/// its allocation cannot be reused by another curve while the entry stands. Anything else is
/// compared in full.
impl PartialEq for EdgeIn {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Curve(a, ia), Self::Curve(b, ib)) => ia == ib && same_curve(a, b),
            (Self::Point(a), Self::Point(b)) => a == b,
            _ => false,
        }
    }
}

/// An edge input owns nothing on the heap: a NURBS curve is shared with the body.
impl Weigh for EdgeIn {
    fn heap_bytes(&self) -> usize {
        0
    }
}

/// A face input owns its loop lists; its surface and curves are shared with the body.
impl Weigh for FaceIn {
    fn heap_bytes(&self) -> usize {
        self.loops.len() * size_of::<Vec<(Sense, UseGeom, EdgeIn)>>()
            + self
                .loops
                .iter()
                .map(|l| l.len() * size_of::<(Sense, UseGeom, EdgeIn)>())
                .sum::<usize>()
    }
}

impl PartialEq for FaceIn {
    fn eq(&self, other: &Self) -> bool {
        self.margin == other.margin
            && same_surface(&self.surface, &other.surface)
            && self.loops.len() == other.loops.len()
            && self.loops.iter().zip(&other.loops).all(|(a, b)| {
                a.len() == b.len()
                    && a.iter().zip(b).all(|((sa, ga, ea), (sb, gb, eb))| {
                        sa == sb && same_use(ga, gb) && ea == eb
                    })
            })
    }
}

/// [`EdgeIn`]'s equality on curves: the same shared NURBS, or equal.
fn same_curve(a: &Curve, b: &Curve) -> bool {
    match (a, b) {
        (Curve::Nurbs(x), Curve::Nurbs(y)) => Arc::ptr_eq(x, y) || x == y,
        _ => a == b,
    }
}

/// [`FaceIn`]'s equality on a use's geometry: the same shared pcurve (a NURBS curve, or a
/// 3-D curve through a chart), or equal.
fn same_use(a: &UseGeom, b: &UseGeom) -> bool {
    match (a, b) {
        (
            UseGeom::Pcurve {
                curve: ca,
                interval: ia,
            },
            UseGeom::Pcurve {
                curve: cb,
                interval: ib,
            },
        ) => {
            ia == ib
                && match (ca, cb) {
                    (Curve2::Nurbs(x), Curve2::Nurbs(y)) => Arc::ptr_eq(x, y) || x == y,
                    (Curve2::OnChart(x), Curve2::OnChart(y)) => Arc::ptr_eq(x, y) || x == y,
                    _ => ca == cb,
                }
        }
        _ => a == b,
    }
}

/// [`FaceIn`]'s equality on surfaces: the same shared NURBS or procedural surface, or equal.
fn same_surface(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Nurbs(x), Surface::Nurbs(y)) => Arc::ptr_eq(x, y) || x == y,
        (Surface::Procedural(x), Surface::Procedural(y)) => Arc::ptr_eq(x, y) || x == y,
        _ => a == b,
    }
}

const TAG_EDGE: u64 = 0x7462_6564;
const TAG_FACE: u64 = 0x7462_6661;

impl Run<'_> {
    /// Charges `n` cells.
    fn charge(&mut self, n: u64) -> Res<()> {
        self.stop.check()?;
        self.budget.charge(n)?;
        Ok(())
    }

    fn entity(&mut self, e: Entity) -> Res<TightBox> {
        let no = BodyqError::Refused(BodyqRefusal::NoEntity { entity: e });
        match e {
            Entity::Vertex(v) => {
                let v = self.body.vertex(v).ok_or(no)?;
                let acc = v.accuracy().map(|r| r.acc.length().mm());
                let no_box = BodyqError::Defect(BodyqDefect::NoNormal { at: e });
                let inner = Extent3d::from_point(v.point()).ok_or(no_box)?;
                let outer = inner.grown(self.margin(acc)).ok_or(no_box)?;
                Ok(TightBox {
                    inner,
                    outer,
                    held: signed_sides(inner),
                })
            }
            Entity::Edge(id) => {
                self.body.edge(id).ok_or(no)?;
                self.edge_box(id)
            }
            Entity::Face(id) => {
                let face = self.body.face(id).ok_or(no)?;
                self.face_box(face)
            }
            Entity::Shell(id) => {
                let shell = self.body.shell(id).ok_or(no)?;
                let mut hull: Option<TightBox> = None;
                let mut seen = BTreeSet::new();
                for (face, _) in shell.faces() {
                    if seen.insert(face.id()) {
                        let b = self.face_box(face)?;
                        hull = Some(hull.map_or(b, |h| h.union(b)));
                    }
                }
                for edge in shell.wires() {
                    let b = self.edge_box(edge.id())?;
                    hull = Some(hull.map_or(b, |h| h.union(b)));
                }
                for v in shell.lone_vertices() {
                    let b = self.entity(Entity::Vertex(v.id()))?;
                    hull = Some(hull.map_or(b, |h| h.union(b)));
                }
                hull.ok_or(BodyqError::Refused(BodyqRefusal::EmptyBody))
            }
            Entity::Region(id) => {
                let region = self.body.region(id).ok_or(no)?;
                let mut hull: Option<TightBox> = None;
                for shell in region.shells() {
                    match self.entity(Entity::Shell(shell.id())) {
                        Ok(b) => hull = Some(hull.map_or(b, |h| h.union(b))),
                        Err(BodyqError::Refused(BodyqRefusal::EmptyBody)) => {}
                        Err(e) => return Err(e),
                    }
                }
                hull.ok_or(BodyqError::Refused(BodyqRefusal::EmptyBody))
            }
        }
    }

    /// The body's box as the pin's pass builds it (`SmBrep::CalculateTightBoundingBox`,
    /// `query/brep.rs`: each face's tight box only where its loose box is not inside the box
    /// so far): each face, wire edge and lone vertex in turn, every search (a face's edges
    /// and interior) passing over what the box so far already holds ([`SoFar::floor`]), so a
    /// face whose sides are all inside it reads its ends and first cells and stops. Per side,
    /// not per box as the pin's: a face inside on five sides is searched on the sixth only.
    /// Each entity's answer is kept with its floor (a warm call reaches the same floors).
    fn whole(&mut self) -> Res<TightBox> {
        let mut so_far = SoFar {
            outer: UNSEEDED,
            inner: UNSEEDED,
            held: UNSEEDED,
        };
        // The defect for a box that does not close, named by the first entity added (each
        // side of a finite search is finite, so only a NaN can leave one open).
        let mut fail: Option<BodyqError> = None;
        let res: Res<()> = (|| {
            for face in self.body.faces() {
                // The face's own accuracy; its edges' and vertices' records are added below,
                // each where it is (research 98, PF2329 S3).
                let margin = self.margin(face.accuracy().map(|a| a.length().mm()));
                self.floor = so_far.floor(margin);
                let raw = self.face_raw(face)?;
                so_far.add(raw, self.floor, margin, face_loose(face));
                self.floor = UNSEEDED;
                fail.get_or_insert_with(|| {
                    BodyqError::Defect(BodyqDefect::NoFaceBox { face: face.id() })
                });
            }
            for edge in self.body.edges() {
                // A wire edge, or a face's edge whose own record grows its box past its faces'
                // (its raw box is the one the face's search read, memoized).
                if edge.is_wire() || edge.accuracy().is_some() {
                    let margin = self.margin(edge.accuracy().map(|r| r.acc.length().mm()));
                    let raw = self.edge_raw(edge.id())?;
                    so_far.add(raw, UNSEEDED, margin, edge_loose(edge));
                    fail.get_or_insert_with(|| {
                        BodyqError::Defect(BodyqDefect::NoEdgeBox { edge: edge.id() })
                    });
                }
            }
            for v in self.body.vertices() {
                // A vertex's own record, where it is.
                if v.edges().next().is_some() && v.accuracy().is_some() {
                    let b = self.entity(Entity::Vertex(v.id()))?;
                    so_far.add(b, UNSEEDED, 0.0, None);
                }
                if v.edges().next().is_none() {
                    let b = self.entity(Entity::Vertex(v.id()))?;
                    so_far.add(b, UNSEEDED, 0.0, None);
                    fail.get_or_insert_with(|| {
                        BodyqError::Defect(BodyqDefect::NoNormal {
                            at: Entity::Vertex(v.id()),
                        })
                    });
                }
            }
            Ok(())
        })();
        self.floor = UNSEEDED;
        res?;
        let fail = fail.ok_or(BodyqError::Refused(BodyqRefusal::EmptyBody))?;
        so_far.boxes().ok_or(fail)
    }

    /// How far a box is grown for an entity of accuracy `acc` (mm), rounded up.
    fn margin(&self, acc: Option<f64>) -> f64 {
        round_up(acc.unwrap_or(0.0) + self.body.resolution().zone().mm())
    }

    /// The tolerance for an entity whose largest coordinate is `scale`.
    fn tol(&self, scale: f64) -> f64 {
        (self.body.resolution().zone().mm() * TOL_OF_ZONE).max(scale * TOL_FLOOR)
    }

    // ----- edges ---------------------------------------------------------------------------

    /// The edge's tight box, grown by its accuracy and the zone.
    fn edge_box(&mut self, id: EdgeId) -> Res<TightBox> {
        let edge = self
            .body
            .edge(id)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Edge(id),
            }))?;
        let acc = edge.accuracy().map(|r| r.acc.length().mm());
        let raw = self.edge_raw(id)?;
        let m = self.margin(acc);
        let out = raw
            .outer
            .grown(m)
            .ok_or(BodyqError::Defect(BodyqDefect::NoEdgeBox { edge: id }))?;
        // The loose box holds the same set, so the two meet.
        Ok(TightBox {
            inner: raw.inner,
            held: raw.held,
            outer: edge_loose(edge)
                .and_then(|b| out.intersect(b))
                .unwrap_or(out),
        })
    }

    /// The edge's input as the memo keeps it, with the tolerance its box is searched at,
    /// its reach and key words: read once per call ([`Run::reads`]).
    fn edge_read(&mut self, id: EdgeId) -> Res<EdgeRead> {
        if let Some(Some(r)) = self.reads.get(id.index()) {
            return Ok(r.clone());
        }
        let edge = self
            .body
            .edge(id)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Edge(id),
            }))?;
        let input = match edge.shape() {
            EdgeShape::Curve { curve, interval } => EdgeIn::Curve(curve.clone(), *interval),
            EdgeShape::Collapsed => EdgeIn::Point(edge.start().point()),
            #[allow(unreachable_patterns)]
            _ => return Err(BodyqError::Defect(BodyqDefect::NoEdgeBox { edge: id })),
        };
        let reach = in_reach(&input);
        let read = EdgeRead {
            tol: self.tol(reach),
            reach,
            words: edge_words(&input),
            input,
        };
        if self.reads.len() <= id.index() {
            self.reads.resize(id.index() + 1, None);
        }
        if let Some(slot) = self.reads.get_mut(id.index()) {
            *slot = Some(read.clone());
        }
        Ok(read)
    }

    /// The edge's box with no growth, memoized: the entry's input is the edge input and the
    /// tolerance's bits.
    fn edge_raw(&mut self, id: EdgeId) -> Res<TightBox> {
        let EdgeRead {
            input, tol, words, ..
        } = self.edge_read(id)?;
        let key = edge_key(&words, tol);
        let miss = match self
            .scratch
            .memo::<(EdgeIn, u64), TightBox>(key, (input, tol.to_bits()))
        {
            Memo::Hit(hit) => return hit.charge(|w| self.charge(w)),
            Memo::Miss(miss) => miss,
        };
        let before = self.budget.used();
        let bx = self.edge_search(id, &miss.input().0, tol)?;
        let work = self.budget.used().saturating_sub(before);
        miss.keep(self.scratch, bx, work);
        Ok(bx)
    }

    fn edge_search(&mut self, id: EdgeId, input: &EdgeIn, tol: f64) -> Res<TightBox> {
        let no = BodyqError::Defect(BodyqDefect::NoEdgeBox { edge: id });
        match input {
            EdgeIn::Point(p) => {
                let b = Extent3d::from_point(*p).ok_or(no)?;
                Ok(TightBox {
                    inner: b,
                    outer: b,
                    held: signed_sides(b),
                })
            }
            EdgeIn::Curve(curve, iv) => {
                let mut sides = Sides::default();
                // The six sides read the same ends and knot points: each evaluated once.
                let mut points = CurvePoints::default();
                for axis in 0..3 {
                    for sign in [1.0, -1.0] {
                        let side = self
                            .curve_max(curve, *iv, axis, sign, tol, &mut points)?
                            .ok_or(no)?;
                        sides.put(axis, sign, side);
                    }
                }
                sides.boxes().ok_or(no)
            }
        }
    }

    /// An upper bound of `sign * coordinate(axis)` over `curve` on `iv`, within about `tol`
    /// of the largest, with the largest value reached at a point of the curve the search
    /// evaluated (the middle of its enclosure, the float value) and one it is proved to
    /// reach (the enclosure's low end); `None` where the curve cannot be enclosed.
    fn curve_max(
        &mut self,
        curve: &Curve,
        iv: Extent1d,
        axis: usize,
        sign: f64,
        tol: f64,
        points: &mut CurvePoints,
    ) -> Res<Option<Side>> {
        let value = |p: Point3<Ivl>| signed(pick(p.x, p.y, p.z, axis), sign);
        let mut best = f64::NEG_INFINITY;
        let mut reached = f64::NEG_INFINITY;
        let mut held = f64::NEG_INFINITY;
        for (end, t) in [iv.min(), iv.max()].into_iter().enumerate() {
            let v = value(points.end(curve, end, t));
            if !v.is_finite() {
                return Ok(None);
            }
            best = best.max(v.hi);
            reached = reached.max(v.mid());
            held = held.max(v.lo);
        }
        // A line, circle or ellipse: its largest is at an end or at the one interior peak,
        // which has a closed form. No cell is searched.
        if let Some(top) = conic_peak(curve, iv, axis, sign) {
            if let Some(at) = top.at {
                let v = value(curve.point_over(Ivl::from(at)));
                if v.is_finite() {
                    reached = reached.max(v.mid());
                    held = held.max(v.lo);
                }
            }
            return Ok(Some(Side {
                outer: best.max(top.top),
                inner: reached,
                held,
            }));
        }
        if let Some((corners, scanned)) = polyline_max(curve, iv, axis, sign) {
            // One unit for the ends and one for every 256 corners read.
            self.charge(1 + scanned / 256)?;
            // The corners are control points the curve passes through: reached exactly.
            return Ok(Some(Side {
                outer: best.max(corners),
                inner: reached.max(corners),
                held: held.max(corners),
            }));
        }
        let (mut stack, cap) = match hull_scan(curve, iv, axis, sign, tol, best, points) {
            Some(scan) => {
                // One unit for every 256 spans read.
                self.charge(1 + scan.scanned / 256)?;
                best = best.max(scan.floor);
                held = held.max(scan.held);
                // The scan's own values are float ones: the best is enclosed once, where it
                // passes what is proved.
                if let Some(t) = scan.at
                    && scan.reached > held
                {
                    let v = value(curve.point_over(Ivl::from(t)));
                    if v.is_finite() {
                        held = held.max(v.lo);
                    }
                }
                reached = reached.max(scan.reached);
                (scan.loose, scan.cap)
            }
            None => (vec![(iv.min(), iv.max(), 0u32)], f64::NEG_INFINITY),
        };
        // The cells' slopes are those of the curve of the control points, which may lie to
        // either side of the stored one ([`stored_off`]): where a cell is dropped or narrowed
        // by them, the stored curve passes the largest found by at most twice that.
        let off = if stack.is_empty() {
            0.0
        } else {
            stored_off(curve, iv)
        };
        let mut aim = Aim::new(tol);
        while let Some((a, b, depth)) = stack.pop() {
            self.charge(1)?;
            let tol = aim.next();
            let cell = Ivl::new(a, b);
            let r = value(curve.point_over(cell));
            let mid = 0.5 * (a + b);
            let can_halve = depth < MAX_DEPTH && a < mid && mid < b;
            if !r.is_finite() {
                // A wide cell a rational curve cannot enclose (its weights not proved
                // positive): halve it.
                if !can_halve {
                    return Ok(None);
                }
                // As below: a cell's end is read where it is cut, and with no value there nothing
                // holds a kink on it.
                let m = value(curve.point_over(Ivl::from(mid)));
                if !m.is_finite() {
                    return Ok(None);
                }
                best = best.max(m.hi);
                reached = reached.max(m.mid());
                held = held.max(m.lo);
                stack.push((mid, b, depth + 1));
                stack.push((a, mid, depth + 1));
                continue;
            }
            let r = hull_met(curve, a, b, axis, sign, r);
            if r.hi <= best {
                continue;
            }
            let d = curve.jet_over::<Ivl, 1>(cell, Approach::Above).d[0];
            let slope = signed(pick(d.x, d.y, d.z, axis), sign);
            if slope.lo > 0.0 || slope.hi < 0.0 {
                // Monotone: the largest is at an end of the cell, which was read when it was
                // cut there, or is an end of the interval or of a scanned span.
                continue;
            }
            // The mean-value form about the middle, met with the natural range: second order
            // in the cell where the slope is small (a constant coordinate of a rational curve
            // has a first-order natural range and a first-order slope enclosure).
            let r = if slope.is_finite() {
                let m = value(curve.point_over(Ivl::from(mid)));
                if m.is_finite() {
                    // A kink at the cut has a slope of one sign in either half, so neither
                    // holds it: the cut's own value does (PF10912).
                    best = best.max(m.hi);
                    reached = reached.max(m.mid());
                    held = held.max(m.lo);
                } else {
                    // no value at the cut: the cell's own bound stands for it
                    best = best.max(r.hi);
                }
                let half = round_up((b - mid).max(mid - a));
                let mean = m + slope * Ivl::new(-half, half);
                let (lo, hi) = (r.lo.max(mean.lo), r.hi.min(mean.hi));
                if m.is_finite() && lo <= hi {
                    hull_met(curve, a, b, axis, sign, Ivl::new(lo, hi))
                } else {
                    r
                }
            } else {
                r
            };
            if r.hi <= best {
                continue;
            }
            if r.hi - r.lo <= tol || !can_halve {
                best = best.max(r.hi);
                if !slope.is_finite() {
                    // perf: one more point per cell taken whole where the slope had no
                    // enclosure (the mean form read the middle otherwise), for `inner`.
                    let m = value(curve.point_over(Ivl::from(mid)));
                    if m.is_finite() {
                        reached = reached.max(m.mid());
                        held = held.max(m.lo);
                    }
                }
                continue;
            }
            match turning_step(curve, a, b, axis, sign) {
                Turning::None => continue,
                Turning::Within(c, d) => {
                    stack.push((c, d, depth + 1));
                    continue;
                }
                Turning::Halve => {}
            }
            if !slope.is_finite() {
                let m = value(curve.point_over(Ivl::from(mid)));
                if !m.is_finite() {
                    best = best.max(r.hi);
                    continue;
                }
                best = best.max(m.hi);
                reached = reached.max(m.mid());
                held = held.max(m.lo);
            }
            stack.push((mid, b, depth + 1));
            stack.push((a, mid, depth + 1));
        }
        let best = if off > 0.0 {
            round_up(best + 2.0 * off)
        } else {
            best
        };
        Ok(Some(Side {
            outer: best.max(cap),
            inner: reached,
            held,
        }))
    }

    // ----- faces ---------------------------------------------------------------------------

    /// The face's tight box, grown by its accuracy and the zone and met with its loose box.
    fn face_box(&mut self, face: Face<'_>) -> Res<TightBox> {
        // The loose box is a bound to meet, where the enclosures give one (a rational patch
        // of many spans may have none); the search does not need it.
        let loose = face_loose(face);
        let raw = self.face_raw(face)?;
        // The face's own accuracy over the whole, then each rim edge and vertex grown by its
        // own record: a record counts where it is (research 98, PF2329 S3).
        let acc = face.accuracy().map(|a| a.length().mm());
        let mut out = raw
            .outer
            .grown(self.margin(acc))
            .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoFaceBox { face: face.id() }))?;
        let mut rim = BTreeSet::new();
        for u in face.uses() {
            let edge = u.edge();
            if !rim.insert(edge.id()) {
                continue;
            }
            if edge.accuracy().is_some() {
                out = out.union(self.edge_box(edge.id())?.outer);
            }
            for v in [edge.start(), edge.end()] {
                if v.accuracy().is_some() {
                    out = out.union(self.entity(Entity::Vertex(v.id()))?.outer);
                }
            }
        }
        Ok(TightBox {
            inner: raw.inner,
            held: raw.held,
            outer: loose.and_then(|l| out.intersect(l)).unwrap_or(out),
        })
    }

    /// The face's input, with the largest reach of its uses' edges and their key words in
    /// use order.
    fn face_input(&mut self, face: Face<'_>) -> Res<(FaceIn, f64, Vec<u64>)> {
        let mut loops = Vec::with_capacity(face.loops().len());
        let mut scale = 0.0_f64;
        let mut words = Vec::new();
        for lp in face.loops() {
            let mut uses = Vec::with_capacity(lp.len());
            words.push(lp.len() as u64);
            for u in lp.uses() {
                let r = self.edge_read(u.record().edge)?;
                scale = scale.max(r.reach);
                words.extend_from_slice(r.words.get());
                uses.push((u.sense(), u.geom().clone(), r.input));
            }
            loops.push(uses);
        }
        let input = FaceIn {
            // The loose box's own growth (`Face::bounding_box` grows by the rim's records):
            // the search's cap takes it back off that box, so it stays the rim's.
            margin: self.margin(face.rim_accuracy().map(|a| a.length().mm())),
            surface: face.surface().clone(),
            loops,
        };
        Ok((input, scale, words))
    }

    /// The face's box with no growth, memoized: the entry's input is the face input and the
    /// tolerance's bits.
    fn face_raw(&mut self, face: Face<'_>) -> Res<TightBox> {
        let (input, scale, words) = self.face_input(face)?;
        let tol = self.tol(scale);
        let floor = self.floor.map(f64::to_bits);
        let key = face_key(&words, tol, &floor);
        let margin = input.margin;
        let miss = match self
            .scratch
            .memo::<((FaceIn, u64), Floor), TightBox>(key, ((input, tol.to_bits()), Floor(floor)))
        {
            Memo::Hit(hit) => return hit.charge(|w| self.charge(w)),
            Memo::Miss(miss) => miss,
        };
        let before = self.budget.used();
        let bx = self.face_search(face, tol, margin)?;
        let work = self.budget.used().saturating_sub(before);
        miss.keep(self.scratch, bx, work);
        Ok(bx)
    }

    fn face_search(&mut self, face: Face<'_>, tol: f64, margin: f64) -> Res<TightBox> {
        let fail = BodyqError::Defect(BodyqDefect::NoFaceBox { face: face.id() });
        // The boundary: each edge once, in id order.
        let mut ids = BTreeSet::new();
        for u in face.uses() {
            ids.insert(u.record().edge);
        }
        let mut edges: Option<TightBox> = None;
        for id in ids {
            let b = self.edge_raw(id)?;
            edges = Some(edges.map_or(b, |h| h.union(b)));
        }
        let TightBox {
            inner: edges_in,
            outer: edges,
            held: edges_held,
        } = edges.ok_or(fail)?;
        let uv = face
            .uv_box()
            .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
        // A revolution about a world axis: its sides in closed form from its generator. A
        // surface affine along `v` needs none: its boundary holds every side ([`interior`]).
        let affine = face.surface().affine_along_v();
        let revolved = if affine {
            None
        } else {
            self.revolved(face, uv, tol)?
        };
        // Past the boundary the sides are read off the surface of the generator's control points.
        // Where the face's own is not proved near it the search only finds what is reached, and
        // the sides are the plain box's.
        let plain = if affine || face_off(face).is_some() {
            None
        } else {
            Some(plain_box(face.surface(), uv).ok_or(fail)?)
        };
        let mut sides = Sides::default();
        for axis in 0..3 {
            for sign in [1.0, -1.0] {
                let side_of = |b: Extent3d| {
                    if sign > 0.0 {
                        pick(b.max().x, b.max().y, b.max().z, axis)
                    } else {
                        -pick(b.min().x, b.min().y, b.min().z, axis)
                    }
                };
                let on_edges = side_of(edges);
                // What the body's box so far holds ([`Run::whole`]; unseeded when the face is
                // boxed alone): an interior at or below it adds nothing, so it is not searched.
                let floor = self.floor.get(slot(axis, sign)).copied();
                let seen = floor.map_or(on_edges, |f| on_edges.max(f));
                let mut reached = side_of(edges_in);
                let mut held =
                    (edges_held.get(slot(axis, sign)).copied()).unwrap_or(f64::NEG_INFINITY);
                // The closed forms first (the "sure box": the boundary's closed forms and the
                // surface's own extreme): a plane or cylinder has no interior extreme to add,
                // a cone's is its apex, a sphere's and torus's one point, a revolution about a
                // world axis its generator's ([`Run::revolved`]). Only where the face's region
                // cannot tell whether it holds that point does the search run.
                let interior = match revolved.as_ref().and_then(|r| r.get(slot(axis, sign))) {
                    Some(&r) => r,
                    None => interior(face, axis, sign),
                };
                let sure = match interior {
                    Interior::Boundary => Some(on_edges),
                    Interior::Peak {
                        top,
                        at,
                        value,
                        foot,
                    } => {
                        if at == Some(UvSide::Inside) {
                            reached = reached.max(value);
                            if let Some(q) = foot
                                && value > held
                            {
                                held = held.max(proved_at(face, along_axis(axis, sign), q));
                            }
                        }
                        if top <= seen + tol {
                            Some(seen.max(top))
                        } else {
                            match at {
                                Some(UvSide::Inside) => Some(top),
                                Some(UvSide::Outside) => Some(on_edges),
                                _ => None,
                            }
                        }
                    }
                    Interior::Search => None,
                };
                let best = if let Some(b) = sure {
                    b
                } else {
                    // The loose box (the surface over the uv hull, grown by `margin`) bounds
                    // the side too: where the edges already reach it, the interior has
                    // nothing to add.
                    let cap = face_loose(face).map(|l| {
                        let side = if sign > 0.0 {
                            pick(l.max().x, l.max().y, l.max().z, axis)
                        } else {
                            -pick(l.min().x, l.min().y, l.min().z, axis)
                        };
                        let raw = round_up(side - margin);
                        raw + 4.0 * f64::EPSILON * raw.abs()
                    });
                    let cap = match (cap, interior) {
                        (Some(c), Interior::Peak { top, .. }) => Some(c.min(top)),
                        (None, Interior::Peak { top, .. }) => Some(top),
                        (c, _) => c,
                    };
                    let cap = plain.map_or(cap, |b| Some(side_of(b)));
                    match cap {
                        Some(c) if c <= seen + tol => seen.max(c),
                        _ => {
                            // A value the face or the body so far reaches: the edges' and
                            // the floor (which is at most the body's reached side).
                            let lower = floor.map_or(reached, |f| reached.max(f));
                            let side = self.interior_max(face, uv, axis, sign, seen, lower, tol)?;
                            reached = reached.max(side.inner);
                            held = held.max(side.held);
                            plain.map_or(side.outer, |b| seen.max(side_of(b)))
                        }
                    }
                };
                sides.put(
                    axis,
                    sign,
                    Side {
                        outer: best,
                        inner: reached,
                        held,
                    },
                );
            }
        }
        sides.boxes().ok_or(fail)
    }

    /// The six sides' interiors (by [`slot`]) of a face on a revolution, or on a screw sweep
    /// with no radial law, about a world axis `k` (PF1689), from the generator `G(v)` over
    /// the face's `v`. The surface turns `G` about the axis through `O` (a screw lifting it by
    /// `pitch / 2 pi` per radian along the axis as it turns), so:
    /// - along `k` its coordinate is `G`'s own plus the lift, which depends on the turn
    ///   alone: the generator's largest `sign * G_k` plus the lift's largest over the face's
    ///   turn (at an end of it) bounds the side;
    /// - along `i != k` it is `O_i` plus a part of the generator's distance from the axis, so
    ///   the side is at most `sign * O_i + hypot(A, B)`, for `A` and `B` the generator's
    ///   largest `|G_i - O_i|` and `|G_j - O_j|` (four 1-D maxima, the same for the four
    ///   sides; exact where the generator lies in a plane through the axis, as a profile
    ///   revolved or screwed does).
    ///
    /// Each bound is proved ([`Run::generator_max`]). A float search ([`locate`]) finds the
    /// generator's best `v` and the turn that carries that point onto the side; the point's
    /// value counts as reached, and the bound as the side, only where it is within `tol` of
    /// the bound and the face's region holds the point (inside, or on its boundary: a
    /// screw's heights are reached at the ends of its turn). Otherwise the face is searched
    /// with the bound as its cap: a turn's largest need not be unique (the circle of `u`
    /// along `k`, two `v` of one height, a screw's many turns), so a point outside proves
    /// nothing. `None` for any other face, or one on a NURBS generator whose `v` is periodic
    /// or leaves its range.
    fn revolved(&mut self, face: Face<'_>, uv: Extent2d, tol: f64) -> Res<Option<[Interior; 6]>> {
        let Surface::Procedural(p) = face.surface() else {
            return Ok(None);
        };
        let (turned, generator, range) = match p.definition() {
            Definition::Revolution(r) => (Turned::Revolution(r), r.generator(), r.range()),
            Definition::Sweep(s) => match s.motion() {
                Motion::Screw(m) if m.law().is_none_or(RadialLaw::is_nought) => {
                    (Turned::Screw(m), s.generator(), s.range())
                }
                _ => return Ok(None),
            },
            _ => return Ok(None),
        };
        let (o, z) = turned.origin_axis();
        let z = z.as_vec();
        let zc = [z.x, z.y, z.z];
        let Some(k) = (0..3).find(|&a| zc.get(a).is_some_and(|c| c.abs() == 1.0)) else {
            return Ok(None);
        };
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        if pick(z.x, z.y, z.z, i) != 0.0 || pick(z.x, z.y, z.z, j) != 0.0 {
            return Ok(None);
        }
        // The face's `v`: its uv box, rounded outward. A line's and a conic's closed forms
        // hold past the range (a conic's turn repeats); a NURBS generator's points lie in
        // its range where that direction is bounded, so the box is met with it.
        let vr = match (&generator, p.domain().v) {
            (Generator::Line { .. } | Generator::Conic { .. }, _) => uv.y_interval(),
            (Generator::Nurbs(_), ParamDomain::Bounded(_)) => {
                match uv.y_interval().intersect(range) {
                    Some(vr) => vr,
                    None => return Ok(None),
                }
            }
            _ => return Ok(None),
        };
        let (u0, u1) = (uv.min().x, uv.max().x);
        // The turn over the face and the lift's largest along `sign * k` (none on a
        // revolution).
        let turn = match turned {
            Turned::Revolution(_) => None,
            Turned::Screw(m) => {
                let (t0, t1) = (m.turn_at(u0), m.turn_at(u1));
                if !(t0.is_finite() && t1.is_finite() && t0 <= t1) {
                    return Ok(None);
                }
                Some((m, t0, t1))
            }
        };
        let lift_max = |sign: f64| -> Option<f64> {
            let Some((m, t0, t1)) = turn else {
                return Some(0.0);
            };
            // `sign * k . z * pitch / 2 pi * theta` at the turn's ends. At a station the
            // angle is the parameter itself (`theta(t_i) = t_i`); elsewhere it is widened
            // past the rounding of `Screw::turn_at`: `m + 2 atan(a (t - m))` with `|m| <=
            // |theta| + pi`, a sum, a product and an arctangent, each within a rounding or
            // two of `|theta| + pi`; eight of `|theta| + 4` hold them.
            let tau = Ivl::from(TAU).join_padded(Ivl::from(TAU), TAU * f64::EPSILON);
            let rate = Ivl::from(sign * pick(z.x, z.y, z.z, k) * m.pitch()) / tau;
            let end = |(u, t): (f64, f64)| {
                if m.stations().binary_search_by(|s| s.total_cmp(&u)).is_ok() {
                    return (rate * Ivl::from(u)).hi;
                }
                let w = round_up(8.0 * f64::EPSILON * (t.abs() + 4.0));
                (rate * Ivl::new(round_down(t - w), round_up(t + w))).hi
            };
            let top = end((u0, t0)).max(end((u1, t1)));
            top.is_finite().then_some(top)
        };
        let mut g = [0.0; 6];
        for axis in 0..3 {
            for sign in [1.0, -1.0] {
                let (Some(t), Some(at)) = (
                    self.generator_max(&generator, vr, axis, sign, tol)?,
                    g.get_mut(slot(axis, sign)),
                ) else {
                    return Ok(None);
                };
                *at = t;
            }
        }
        let oc = |a: usize| pick(o.x, o.y, o.z, a);
        // The generator's largest distance from the axis, proved: `hypot(A, B)`.
        let far = |a: usize| {
            let c = Ivl::from(oc(a));
            let side = |sign| Ivl::from(g.get(slot(a, sign)).copied().unwrap_or(f64::INFINITY));
            let (hi, lo) = (side(1.0), side(-1.0));
            Ivl::from((hi - c).hi.max((lo + c).hi).max(0.0))
        };
        let (fa, fb) = (far(i), far(j));
        let reach = (fa * fa + fb * fb).sqrt().hi;
        // The float search for the points that reach the bounds.
        let at = |v: f64| p.profile_jet::<1>(v, Approach::Above).map(|jet| jet.point);
        let from_axis = |q: Point3| {
            let w = q - o;
            let (a, b) = (pick(w.x, w.y, w.z, i), pick(w.x, w.y, w.z, j));
            a * a + b * b
        };
        let s = face.surface();
        let peak = |top: f64, q: Option<Point2>, axis: usize, sign: f64| {
            let Some(q) = q else {
                return Interior::Peak {
                    top,
                    at: None,
                    value: f64::NEG_INFINITY,
                    foot: None,
                };
            };
            let x = s.point(q);
            let value = sign * pick(x.x, x.y, x.z, axis);
            // A point on the boundary (within the rounding: `Near`) is the face's too, but is
            // not proved to be: what is proved there is the boundary's own.
            let side = (value.is_finite() && top - value <= tol)
                .then(|| face.contains_uv(q))
                .flatten();
            let held = matches!(side, Some(UvSide::Inside | UvSide::Near));
            Interior::Peak {
                top,
                at: held.then_some(UvSide::Inside),
                value,
                foot: (side == Some(UvSide::Inside)).then_some(q),
            }
        };
        let mut out = [Interior::Search; 6];
        for sign in [1.0, -1.0] {
            let (Some(&top), Some(lifted), Some(side)) = (
                g.get(slot(k, sign)),
                lift_max(sign),
                out.get_mut(slot(k, sign)),
            ) else {
                continue;
            };
            let top = widened_up((Ivl::from(top) + Ivl::from(lifted)).hi);
            let v = locate(vr, |v| {
                at(v).map_or(f64::NAN, |q| sign * pick(q.x, q.y, q.z, k))
            });
            // On a revolution every `u` reaches it; on a screw the end of the turn that
            // lifts it most.
            let u = match turn {
                None => 0.5 * (u0 + u1),
                Some(_) if sign * pick(z.x, z.y, z.z, k) * turned.pitch() >= 0.0 => u1,
                Some(_) => u0,
            };
            *side = peak(top, v.map(|v| Point2::new(u, v)), k, sign);
        }
        let v = locate(vr, |v| at(v).map_or(f64::NAN, from_axis));
        let w = v.and_then(|v| at(v).map(|q| (v, q - o)));
        for axis in [i, j] {
            for sign in [1.0, -1.0] {
                let top = widened_up((Ivl::from(sign * oc(axis)) + Ivl::from(reach)).hi);
                // The turn carrying the generator's farthest point onto the side: the angle
                // from its radial part to `sign` along `axis`, about `z`.
                let q = w.and_then(|(v, w)| {
                    let radial = w - z * w.dot(z);
                    let d = along_axis(axis, sign);
                    let (c, sn) = (radial.dot(d), z.cross(radial).dot(d));
                    let u = match turn {
                        // A turn is periodic over `[0, 1]`: the face's copy of it.
                        None => u0 + (TURN.of_direction(c, sn) - u0).rem_euclid(1.0),
                        // The first whole-turn copy of the angle in the face's turn.
                        Some((m, t0, t1)) => {
                            let phi = fmath::atan2(sn, c);
                            let theta = phi + TAU * ((t0 - phi) / TAU).ceil();
                            if theta > t1 {
                                return None;
                            }
                            m.param_at(theta)
                        }
                    };
                    (u.is_finite() && u <= u1).then(|| Point2::new(u, v))
                });
                if let Some(side) = out.get_mut(slot(axis, sign)) {
                    *side = peak(top, q, axis, sign);
                }
            }
        }
        Ok(Some(out))
    }

    /// An upper bound of `sign * G_axis` over `vr` for a revolution's generator `G`, in the
    /// definition's own `v`: a line's at its ends, a conic's in closed form in the
    /// quarter-arc parameter ([`turn_conic_max`]), a NURBS curve's by [`Run::curve_max`]
    /// (within `tol`). `None` where it cannot be bounded.
    fn generator_max(
        &mut self,
        g: &Generator,
        vr: Extent1d,
        axis: usize,
        sign: f64,
        tol: f64,
    ) -> Res<Option<f64>> {
        let top = match g {
            Generator::Line { origin, direction } => {
                let c = Ivl::from(sign * pick(origin.x, origin.y, origin.z, axis));
                let d = Ivl::from(sign * pick(direction.x, direction.y, direction.z, axis));
                let end = |t: f64| (c + d * Ivl::from(t)).hi;
                end(vr.min()).max(end(vr.max()))
            }
            Generator::Conic { origin, a, b } => turn_conic_max(*origin, *a, *b, vr, axis, sign),
            Generator::Nurbs(n) => {
                let curve = Curve::Nurbs(Arc::clone(n));
                match self.curve_max(&curve, vr, axis, sign, tol, &mut CurvePoints::default())? {
                    Some(side) => side.outer,
                    None => return Ok(None),
                }
            }
            _ => return Ok(None),
        };
        Ok(top.is_finite().then_some(top))
    }

    /// An upper bound of `sign * coordinate(axis)` over the face, given `best` as an upper
    /// bound over its boundary: the larger of `best` and the cells of the interior search;
    /// with the largest value reached at the middle of a cell taken whole that the face's
    /// region proves inside it, and what is proved to be reached there (`NEG_INFINITY` where
    /// none is).
    fn interior_max(
        &mut self,
        face: Face<'_>,
        uv: Extent2d,
        axis: usize,
        sign: f64,
        mut best: f64,
        lower: f64,
        tol: f64,
    ) -> Res<Side> {
        let surf = |()| BodyqError::Defect(BodyqDefect::Surface { face: face.id() });
        let dir = along_axis(axis, sign);
        let mut reached = f64::NEG_INFINITY;
        // Where `reached` is.
        let mut at: Option<Point2> = None;
        // A cell taken whole adds its middle's value to `reached` where the region proved
        // the cell inside the face (the test the search makes anyway).
        let reach = |reached: &mut f64, at: &mut Option<Point2>, cell: Extent2d, inside: bool| {
            if inside {
                let (lo, hi) = (cell.min(), cell.max());
                let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
                let q = face.surface().point(mid);
                let v = sign * pick(q.x, q.y, q.z, axis);
                if v.is_finite() && v > *reached {
                    (*reached, *at) = (v, Some(mid));
                }
            }
        };
        let mut cells = Cells::new(uv);
        while let Some(next) = cells.next() {
            let Waiting {
                uv: cell, depth, ..
            } = next;
            if cells.farthest_first() {
                if !cells.counted {
                    self.charge(knots_read(face.surface()))?;
                    cells.allow(pieces(face.surface(), uv));
                }
                // No cell that waits may reach farther than this one.
                let near = next.most <= best || next.most <= lower.max(reached) + tol;
                if near || cells.spent() {
                    if !next.most.is_finite() {
                        return Err(surf(()));
                    }
                    best = best.max(next.most);
                    break;
                }
            }
            self.charge(1)?;
            // A cell that ends on a line where the slope may step is read past it, so a ridge
            // there is in the cell below it (PF10912).
            let read = face.surface().past_steps(cell, uv);
            let Some(a) = face.surface().along(dir, read.uv) else {
                // A cell the surface cannot enclose (a rational patch whose weights are
                // not proved positive): halve it.
                let (lo, hi) = (cell.min(), cell.max());
                let (mx, my) = (0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
                let halves = if hi.x - lo.x >= hi.y - lo.y {
                    [
                        Extent2d::from_bounds(lo.x, lo.y, mx, hi.y),
                        Extent2d::from_bounds(mx, lo.y, hi.x, hi.y),
                    ]
                } else {
                    [
                        Extent2d::from_bounds(lo.x, lo.y, hi.x, my),
                        Extent2d::from_bounds(lo.x, my, hi.x, hi.y),
                    ]
                };
                let (Some(h0), Some(h1)) = (halves[0], halves[1]) else {
                    return Err(surf(()));
                };
                if depth >= MAX_DEPTH || h0 == cell || h1 == cell {
                    return Err(surf(()));
                }
                cells.halved([h0, h1], depth, next.most);
                continue;
            };
            if a.range.hi <= best {
                continue;
            }
            // (at a cut the surface steps at no slope says which side is the higher, PF11373)
            if excludes_zero(read.told(ParamAxis::U, a.du))
                || excludes_zero(read.told(ParamAxis::V, a.dv))
            {
                continue;
            }
            let side = face.side_of_cell(cell);
            if side == Some(UvSide::Outside) {
                continue;
            }
            let inside = side == Some(UvSide::Inside);
            if cells.farthest_first() {
                // The search may end before it takes a cell whole.
                reach(&mut reached, &mut at, cell, inside);
            }
            let (lo, hi) = (cell.min(), cell.max());
            let (w, h) = (hi.x - lo.x, hi.y - lo.y);
            let (su, sv) = (a.du.mag() * w, a.dv.mag() * h);
            // Halve along the side whose slope moves the range most; along the side whose
            // slope has no enclosure where only one has (its part is too wide for it: a
            // drafted wall's turning normal over a wide span of its generator, PF1689); the
            // longer when both are unbounded.
            let along_u = match (su.is_finite(), sv.is_finite()) {
                (true, true) => su >= sv,
                (false, true) => true,
                (true, false) => false,
                (false, false) => w >= h,
            };
            let (c0, c1) = if along_u {
                let m = 0.5 * (lo.x + hi.x);
                (
                    (m > lo.x && m < hi.x)
                        .then(|| Extent2d::from_bounds(lo.x, lo.y, m, hi.y))
                        .flatten(),
                    Extent2d::from_bounds(m, lo.y, hi.x, hi.y),
                )
            } else {
                let m = 0.5 * (lo.y + hi.y);
                (
                    (m > lo.y && m < hi.y)
                        .then(|| Extent2d::from_bounds(lo.x, lo.y, hi.x, m))
                        .flatten(),
                    Extent2d::from_bounds(lo.x, m, hi.x, hi.y),
                )
            };
            let (Some(c0), Some(c1)) = (c0, c1) else {
                best = best.max(a.range.hi);
                reach(&mut reached, &mut at, cell, inside);
                continue;
            };
            // A cell no more than the tolerance above a value reached (the boundary's, the
            // body's so far, or a cell's inside the face) can raise the side by no more than
            // the tolerance past what is reached: taken whole, as a narrow cell is.
            if a.range.hi - a.range.lo <= tol
                || a.range.hi <= lower.max(reached) + tol
                || depth >= MAX_DEPTH
            {
                best = best.max(a.range.hi);
                reach(&mut reached, &mut at, cell, inside);
                continue;
            }
            cells.halved([c0, c1], depth, a.range.hi);
        }
        // Enclosed once, and only where it passes the values known before.
        let held = at
            .filter(|_| reached > lower)
            .map_or(f64::NEG_INFINITY, |q| proved_at(face, dir, q));
        // As for a curve's cells ([`Run::curve_max`]).
        let off = face_off(face).unwrap_or(f64::INFINITY);
        Ok(Side {
            outer: if off > 0.0 {
                round_up(best + 2.0 * off)
            } else {
                best
            },
            inner: reached,
            held,
        })
    }
}

/// The tolerance a search of an edge takes a cell whole at: the search's own for [`SPANS`] cells,
/// then four times as wide, and again after every [`SPANS_MORE`]. An edge whose ranges stay wider
/// than the tolerance however short the cell would be halved all over (#1593); so every search ends.
/// Its outer side is proved at any tolerance.
struct Aim {
    tol: f64,
    left: u32,
}

impl Aim {
    fn new(tol: f64) -> Self {
        Self { tol, left: SPANS }
    }

    /// The tolerance for the next cell.
    fn next(&mut self) -> f64 {
        if self.left == 0 {
            (self.tol, self.left) = (4.0 * self.tol, SPANS_MORE);
        }
        self.left -= 1;
        self.tol
    }
}

/// A cell of a face not read yet.
struct Waiting {
    uv: Extent2d,
    depth: u32,
    /// An upper bound over it: that of the cell it is a half of.
    most: f64,
}

/// By how far each may reach.
impl Ord for Waiting {
    fn cmp(&self, other: &Self) -> Ordering {
        self.most.total_cmp(&other.most)
    }
}

impl PartialOrd for Waiting {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for Waiting {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for Waiting {}

/// The cells of a face a side's search has still to read. Depth first for [`CELLS`] cells, as few
/// wait then. A face whose ranges stay wider than the tolerance however small the cell, or one with
/// very many equal tops, is not done by then (#1593): from there the cell that may reach farthest
/// is next, so that the side is never farther out than that one's bound, and the search can end
/// once it has read [`Cells::most`] with the best bound that much work gives.
struct Cells {
    waiting: Vec<Waiting>,
    /// Those that waited when the order changed, and since.
    by_reach: BinaryHeap<Waiting>,
    /// Wider than `most`, so that no allowance is past its reach.
    read: u64,
    /// The most it may read.
    most: u32,
    /// Whether the surface's [`pieces`] are in it: only a search past [`CELLS`] counts them.
    counted: bool,
}

impl Cells {
    /// Of a face over `uv`.
    fn new(uv: Extent2d) -> Self {
        let most = f64::INFINITY;
        Self {
            waiting: vec![Waiting { uv, depth: 0, most }],
            by_reach: BinaryHeap::new(),
            read: 0,
            most: MOST_CELLS,
            counted: false,
        }
    }

    /// Lets it read as many more as a surface with so many [`pieces`] each way may need.
    fn allow(&mut self, [u, v]: [u32; 2]) {
        let more = u.saturating_mul(v).saturating_mul(PIECE_CELLS);
        self.most = self.most.saturating_add(more);
        self.counted = true;
    }

    /// The halves of a cell of `depth` whose coordinate is at most `most`; the first is read first.
    fn halved(&mut self, halves: [Extent2d; 2], depth: u32, most: f64) {
        let [first, second] = halves;
        for uv in [second, first] {
            let depth = depth + 1;
            self.waiting.push(Waiting { uv, depth, most });
        }
    }

    /// Whether the last cell given is the one that may reach farthest.
    fn farthest_first(&self) -> bool {
        self.read > u64::from(CELLS)
    }

    /// Whether the last cell given is one more than the search may read.
    fn spent(&self) -> bool {
        self.read > u64::from(self.most)
    }

    fn next(&mut self) -> Option<Waiting> {
        self.read = self.read.saturating_add(1);
        if !self.farthest_first() {
            return self.waiting.pop();
        }
        self.by_reach.extend(self.waiting.drain(..));
        self.by_reach.pop()
    }
}

/// The work of counting a surface's [`pieces`], paid before it: one for each knot of its net.
fn knots_read(surface: &Surface) -> u64 {
    if let Surface::Procedural(p) = surface
        && let Definition::Offset(o) = p.definition()
    {
        return knots_read(o.base());
    }
    let Surface::Nurbs(n) = surface else {
        return 2;
    };
    let along = |axis| n.knot_vector(axis).knots().len() as u64;
    along(ParamAxis::U) + along(ParamAxis::V)
}

/// How many pieces with a formula each `surface` has over `uv`, along u and along v: a net's
/// between its knots, and an offset's as its base's. Where they cannot be counted, 1.
fn pieces(surface: &Surface, uv: Extent2d) -> [u32; 2] {
    if let Surface::Procedural(p) = surface
        && let Definition::Offset(o) = p.definition()
    {
        return pieces(o.base(), uv);
    }
    let (lo, hi) = (uv.min(), uv.max());
    let across = |axis, a, b| {
        let breaks = surface
            .piece_breaks(axis, a, b)
            .map_or(0, |cuts| cuts.len());
        u32::try_from(breaks).unwrap_or(u32::MAX).saturating_add(1)
    };
    [
        across(ParamAxis::U, lo.x, hi.x),
        across(ParamAxis::V, lo.y, hi.y),
    ]
}

/// What one interval Newton step on the coordinate's slope says of a cell ([`turning_step`]).
enum Turning {
    /// The cell holds no largest value of its own: the slope has no zero there, or only one
    /// where the coordinate is least.
    None,
    /// The cell's one turning point is within `[c, d]`, at most half the cell.
    Within(f64, f64),
    /// No step: halve the cell.
    Halve,
}

/// One interval Newton step towards the turning point of `sign * coordinate(axis)` in the
/// cell `[a, b]` of one smooth piece of `curve`, where its slope `g = C' . e` may vanish: the
/// pin solves for these points (`curve::curve::turning::add_turning_points`, the roots of
/// `C' . e`), which the halving search would reach in one halving per bit.
///
/// Where the enclosure of `g' = C'' . e` over the cell excludes 0, `g` is strictly monotone
/// there. Rising, any zero is where the coordinate is least, so the cell's largest is at an
/// end, which a neighbour or the interval's end holds ([`Turning::None`]). Falling, the one
/// zero lies in `m - g(m) / g'([a, b])` (`m` the middle), met with the cell: an empty meet
/// means no zero, so the coordinate is monotone over the cell ([`Turning::None`]); else the
/// coordinate rises up to the meet and falls after it, so the cell's largest is in it
/// ([`Turning::Within`]). The step converges quadratically once the cell is narrow. A meet
/// wider than half the cell, a cell across a NURBS knot (where `g'` may jump, or `g` itself
/// at a kink), or a slope enclosure that does not exclude 0 halves instead.
fn turning_step(curve: &Curve, a: f64, b: f64, axis: usize, sign: f64) -> Turning {
    if let Curve::Nurbs(n) = curve {
        let kv = n.knot_vector();
        match (kv.span(a, Approach::Above), kv.span(b, Approach::Below)) {
            (Ok(sa), Ok(sb)) if sa == sb => {}
            _ => return Turning::Halve,
        }
    }
    let d2 = curve.jet_over::<Ivl, 2>(Ivl::new(a, b), Approach::Above).d[1];
    let g2 = signed(pick(d2.x, d2.y, d2.z, axis), sign);
    if g2.lo > 0.0 {
        return Turning::None;
    }
    if g2.hi.is_nan() || g2.hi >= 0.0 {
        return Turning::Halve;
    }
    let m = 0.5 * (a + b);
    let d1 = curve.jet_over::<Ivl, 1>(Ivl::from(m), Approach::Above).d[0];
    let gm = signed(pick(d1.x, d1.y, d1.z, axis), sign);
    let step = Ivl::from(m) - gm / g2;
    if !(step.lo.is_finite() && step.hi.is_finite()) {
        return Turning::Halve;
    }
    let (c, d) = (step.lo.max(a), step.hi.min(b));
    if c > d {
        return Turning::None;
    }
    if d - c > 0.5 * (b - a) {
        return Turning::Halve;
    }
    Turning::Within(c, d)
}

/// `r` met with the range of the coordinate over the control points a NURBS curve's cell
/// `[a, b]` is a convex combination of (the weights are positive, so a point of each span
/// lies in the hull of its `degree + 1` control points): exact for a coordinate that is
/// constant over the cell's spans, where the interval forms are only first order. Both hold
/// the same values, so they meet; were rounding to part them, `r` stands.
fn hull_met(curve: &Curve, a: f64, b: f64, axis: usize, sign: f64, r: Ivl) -> Ivl {
    let Curve::Nurbs(n) = curve else {
        return r;
    };
    let kv = n.knot_vector();
    let (Ok(sa), Ok(sb)) = (kv.span(a, Approach::Above), kv.span(b, Approach::Below)) else {
        return r;
    };
    let p = n.degree();
    let first = sa.saturating_sub(p);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for k in first..=sb.max(sa) {
        let Some(v) = control(n, k, axis, sign) else {
            return r;
        };
        lo = lo.min(v.lo);
        hi = hi.max(v.hi);
    }
    // The control values are rounded; one ulp each way holds the combination's rounding.
    let (lo, hi) = (round_down(lo), round_up(hi));
    let (m_lo, m_hi) = (r.lo.max(lo), r.hi.min(hi));
    if lo.is_finite() && hi.is_finite() && m_lo <= m_hi {
        Ivl::new(m_lo, m_hi)
    } else {
        r
    }
}

/// On a polyline (a NURBS curve of degree 1, not rational),
/// the largest of `sign * coordinate(axis)` over the corners strictly inside `iv`, with the
/// number of knots read; `None` on any other curve, or where `iv` leaves the knot range.
///
/// Each span is the segment between two control points, which the curve passes through at
/// the span's knots (a knot vector holds no interior knot past the degree, so the knots are
/// single and the curve continuous). The coordinate is
/// linear on a segment, so over `iv` its largest value is at a corner inside `iv` or at an
/// end of `iv`: the corners' values are the control points' exact coordinates, and the ends'
/// enclosures the caller holds. The interval search would find the same largest value to
/// within its tolerance, reading every span its cells cover (a joint curve of a Boolean can
/// carry thirty thousand); this reads each knot once.
fn polyline_max(curve: &Curve, iv: Extent1d, axis: usize, sign: f64) -> Option<(f64, u64)> {
    let Curve::Nurbs(n) = curve else {
        return None;
    };
    if n.degree() != 1 || n.is_rational() {
        return None;
    }
    let (a, b) = (iv.min(), iv.max());
    let (lo, hi) = n.knot_vector().ends();
    if !(lo <= a && a < b && b <= hi) {
        return None;
    }
    let knots = n.knots();
    let points = n.points();
    // Degree 1: knot `j` (for `0 < j < len - 1`) is where the curve passes through point
    // `j - 1`.
    let first = knots.partition_point(|&k| k <= a);
    let end = knots.partition_point(|&k| k < b);
    let mut best = f64::NEG_INFINITY;
    for j in first..end {
        let p = points.get(j.checked_sub(1)?)?;
        let v = sign * p.get(axis).copied()?;
        if !v.is_finite() {
            return None;
        }
        best = best.max(v);
    }
    Some((best, (end.saturating_sub(first)) as u64))
}

/// What a face's surface says of the interior of one side (the largest of
/// `sign * coordinate(axis)` over the face), beyond the face's boundary.
#[derive(Clone, Copy)]
enum Interior {
    /// The boundary decides: the surface has no interior extreme that a face's boundary does
    /// not reach (a plane's coordinate is linear; a cylinder's largest is a whole generator
    /// line, which leaves any face across its boundary at the same value; a cone's is its
    /// apex or such a line).
    Boundary,
    /// The surface's one extreme `top`, an upper bound over the whole surface (rounded up),
    /// and where the face lies against the point that reaches it (`None` when its region
    /// cannot tell). The face's largest is `top` where it holds the point and the boundary's
    /// where it proves it outside.
    /// `value` is the float value at that point, which a face holding it reaches, and `foot`
    /// the point in uv where the face is proved to hold it.
    Peak {
        top: f64,
        at: Option<UvSide>,
        value: f64,
        foot: Option<Point2>,
    },
    /// No closed form: the cells decide (a NURBS or procedural surface, a horn torus).
    Search,
}

/// A surface that turns a generator about an axis ([`Run::revolved`]).
#[derive(Clone, Copy)]
enum Turned<'a> {
    /// A revolution: `u` the turn in the quarter-arc parameter ([`TURN`]).
    Revolution(&'a Revolution),
    /// A screw sweep with no radial law: `u` the net's parameter of the turn in radians.
    Screw(&'a Screw),
}

impl Turned<'_> {
    fn origin_axis(self) -> (Point3, UnitVec3) {
        match self {
            Self::Revolution(r) => (r.origin(), r.axis()),
            Self::Screw(m) => (m.origin(), m.axis()),
        }
    }

    /// The rise per whole turn along the axis.
    fn pitch(self) -> f64 {
        match self {
            Self::Revolution(_) => 0.0,
            Self::Screw(m) => m.pitch(),
        }
    }
}

/// The points of one curve over one interval that each of its six sides reads: the
/// interval's ends, each evaluated as an enclosure at the float parameter, and the knots
/// [`hull_scan`] ends its spans at, each a float point; each the first time a side asks.
#[derive(Default)]
struct CurvePoints {
    ends: [Option<Point3<Ivl>>; 2],
    /// By the index of the span the knot ends.
    knots: Vec<Option<Point3>>,
}

impl CurvePoints {
    /// The enclosure of the point at `t`, end `end` (0 the start, 1 the end).
    fn end(&mut self, curve: &Curve, end: usize, t: f64) -> Point3<Ivl> {
        match self.ends.get_mut(end) {
            Some(slot) => *slot.get_or_insert_with(|| curve.point_over(Ivl::from(t))),
            None => curve.point_over(Ivl::from(t)),
        }
    }

    /// The float point at `t`, the knot that ends span `span`: a point the curve reaches,
    /// up to rounding. No bound rests on it ([`HullScan::floor`]), so it needs no enclosure.
    fn knot(&mut self, curve: &Curve, span: usize, t: f64) -> Point3 {
        if self.knots.len() <= span {
            self.knots.resize(span + 1, None);
        }
        match self.knots.get_mut(span) {
            Some(slot) => *slot.get_or_insert_with(|| curve.point(t)),
            None => curve.point(t),
        }
    }
}

/// What [`hull_scan`] reads off a B-spline's spans.
struct HullScan {
    /// The largest float value of the coordinate at the knots strictly inside the
    /// interval: a value the curve reaches, up to rounding. Only a bar for the search: the
    /// side is proved by the spans (each one's hull or closed form in `cap`, or its cells
    /// searched), never by this value, so a float point (a few hundred instructions) serves
    /// where an enclosure cost thousands (PF1689, staper).
    floor: f64,
    /// The largest float value there and at the spans' closed-form peaks: a value the curve
    /// reaches, up to rounding.
    reached: f64,
    /// The parameter `reached` is at; `None` where it is a control point's.
    at: Option<f64>,
    /// The largest coordinate of a control point the curve passes through there, the low end
    /// where it is a quotient ([`control`]).
    held: f64,
    /// The largest top over the spans left out of `loose`: a control hull's, or a conic
    /// span's closed form.
    cap: f64,
    /// The pieces of the interval, one per span, whose hull top passes the largest known
    /// value by more than the tolerance: the interval search's starting cells.
    loose: Vec<(f64, f64, u32)>,
    /// The number of spans read.
    scanned: u64,
}

/// On a B-spline of degree two or more, the spans' control hulls: a span lies in the hull of
/// its `degree + 1` control points (a rational one too, its weights being positive, as
/// `NurbsCurve` holds them), so its largest coordinate is at most theirs. Where that top is within `tol` of the largest value known (`known`, or the
/// curve's value at a knot inside `iv`), the span needs no search; the rest are returned
/// as cells for it. `None` on any other curve, or where `iv` leaves the knot range.
///
/// A degree-2 span that `iv` holds whole and that starts and ends at a knot of multiplicity
/// 2 or more is a rational quadratic Bezier arc through its first and last control points:
/// its top is [`conic_span_max`]'s closed form, within a few roundings of the true largest,
/// so it is never loose, and its end value is the control point's own (no evaluation). A
/// screw path is all such spans (PF1689: 322 a side on the five-turn screw, which the
/// search read at every knot and, on its 24 sides, searched in 1624 cells for 72 loose
/// spans).
///
/// A field-path joint curve is a cubic of tens of thousands of short spans, each within
/// a hundred nanometres of its chord, so nearly every hull is tight and only the spans at a
/// turn of the coordinate are searched: each span is read once, where the halving search
/// reads every span its cells cover at every depth.
fn hull_scan(
    curve: &Curve,
    iv: Extent1d,
    axis: usize,
    sign: f64,
    tol: f64,
    known: f64,
    memo: &mut CurvePoints,
) -> Option<HullScan> {
    let Curve::Nurbs(n) = curve else {
        return None;
    };
    let p = n.degree();
    if p < 2 {
        return None;
    }
    let (a, b) = (iv.min(), iv.max());
    let (lo, hi) = n.knot_vector().ends();
    if !(lo <= a && a < b && b <= hi) {
        return None;
    }
    let knots = n.knots();
    let weights = n.weights();
    // A float value at `t`: only `reached` and the search's bar read it.
    let value = |t: f64| {
        let q = curve.point(t);
        sign * pick(q.x, q.y, q.z, axis)
    };
    // The spans meeting `iv`, each as its piece of `iv` and its hull top.
    let mut spans: Vec<(f64, f64, f64, bool)> = Vec::new();
    let mut floor = f64::NEG_INFINITY;
    let mut reached = f64::NEG_INFINITY;
    let mut at = None;
    let mut held = f64::NEG_INFINITY;
    let first = knots.partition_point(|&k| k <= a).checked_sub(1)?;
    for i in first..knots.len().saturating_sub(1) {
        let (k0, k1) = (*knots.get(i)?, *knots.get(i + 1)?);
        if k0 >= b {
            break;
        }
        if k1 <= k0 {
            continue;
        }
        let at_control = |k: usize| control(n, k, axis, sign);
        let (s0, s1) = (k0.max(a), k1.min(b));
        // A whole conic span: its largest in closed form, decided with no cell.
        let whole = s0 == k0 && s1 == k1;
        let conic =
            if p == 2 && whole && knots.get(i - 1) == Some(&k0) && knots.get(i + 2) == Some(&k1) {
                let w = match weights.map(|w| w.get(i - 2..=i)) {
                    None => Some([1.0; 3]),
                    Some(Some(&[w0, w1, w2])) => Some([w0, w1, w2]),
                    Some(_) => None,
                };
                // The largest rises with each control value, so the values' high ends bound it.
                match ([at_control(i - 2), at_control(i - 1), at_control(i)], w) {
                    ([Some(x0), Some(x1), Some(x2)], Some(w)) => {
                        conic_span_max([x0.hi, x1.hi, x2.hi], w).map(|peak| (peak, x2))
                    }
                    _ => None,
                }
            } else {
                None
            };
        // (`None` only for control values or weights not finite, which the hull below
        // reads as before.)
        if let Some((peak, end)) = conic {
            if let Some(t) = peak.at {
                let t = (k0 + t * (k1 - k0)).clamp(k0, k1);
                let v = value(t);
                if v.is_finite() && v > reached {
                    (reached, at) = (v, Some(t));
                }
            }
            if s1 < b {
                // The span ends at its last control point (a knot of multiplicity 2).
                floor = floor.max(end.mid());
                held = held.max(end.lo);
                if end.mid() > reached {
                    (reached, at) = (end.mid(), None);
                }
            }
            spans.push((s0, s1, peak.top, true));
            continue;
        }
        let mut top = f64::NEG_INFINITY;
        for k in i.checked_sub(p)?..=i {
            let x = at_control(k)?;
            if !x.is_finite() {
                return None;
            }
            top = top.max(x.hi);
        }
        let top = round_up(top);
        if !top.is_finite() {
            return None;
        }
        if s1 < b {
            let q = memo.knot(curve, i, s1);
            let v = sign * pick(q.x, q.y, q.z, axis);
            if !v.is_finite() {
                return None;
            }
            floor = floor.max(v);
            if v > reached {
                (reached, at) = (v, Some(s1));
            }
        }
        spans.push((s0, s1, top, false));
    }
    let known = known.max(floor);
    let mut cap = f64::NEG_INFINITY;
    let mut loose = Vec::new();
    for &(s0, s1, top, exact) in &spans {
        if exact || top - known <= tol {
            cap = cap.max(top);
        } else {
            loose.push((s0, s1, 0));
        }
    }
    Some(HullScan {
        floor,
        reached,
        at,
        held,
        cap,
        loose,
        scanned: spans.len() as u64,
    })
}

/// The largest value over `t` in `[0, 1]` of the rational quadratic Bezier span with control
/// values `x` and positive weights `w` (one coordinate of a conic span of a NURBS curve: a
/// circle's or a screw path's), in closed form: its top rounded up, and the Bezier parameter
/// of an interior peak (`None` where the largest is at an end).
///
/// The span is `N(t) / D(t)` with `D > 0`, so it stays at or below `c` exactly where
/// `N - c D`, the quadratic of Bernstein coefficients `w_j (x_j - c)`, does. With both end
/// coefficients at or below 0 and the middle one above, that holds iff the middle's square
/// is at most the ends' product. Where `x_1` is above both ends, the largest `c` is the root
/// of `w_1^2 s^2 = w_0 w_2 (s - u_0)(s - u_2)` in `s = x_1 - c` between 0 and
/// `min(u_0, u_2)` (`u_j = x_1 - x_j`), which is
/// `s = 2 W u_0 u_2 / (W (u_0 + u_2) + sqrt(W (W (u_0 - u_2)^2 + 4 V u_0 u_2)))`
/// (`W = w_0 w_2`, `V = w_1^2`): every term positive, so its enclosure holds no
/// cancellation and its lower end bounds the top from above to within a few roundings
/// of `x_1`. Elsewhere the largest is the larger end, a control value the span passes
/// through. The peak is where the quadratic's middle meets its ends,
/// `t / (1 - t) = w_1 s / (w_2 (u_2 - s))`.
fn conic_span_max(x: [f64; 3], w: [f64; 3]) -> Option<Peak> {
    let [x0, x1, x2] = x;
    if !(x.iter().chain(&w).all(|v| v.is_finite()) && w.iter().all(|&v| v > 0.0)) {
        return None;
    }
    let ends = x0.max(x2);
    if x1 <= ends {
        return Some(Peak {
            top: ends,
            at: None,
        });
    }
    let (u0, u2) = (Ivl::from(x1) - Ivl::from(x0), Ivl::from(x1) - Ivl::from(x2));
    let ww = Ivl::from(w[0]) * Ivl::from(w[2]);
    let v = Ivl::from(w[1]) * Ivl::from(w[1]);
    let d = u0 - u2;
    let disc = ww * (ww * d * d + Ivl::from(4.0) * v * u0 * u2);
    let s = Ivl::from(2.0) * ww * u0 * u2 / (ww * (u0 + u2) + disc.sqrt());
    if !(s.is_finite() && s.lo >= 0.0) {
        return None;
    }
    let top = (Ivl::from(x1) - Ivl::from(s.lo)).hi.min(x1).max(ends);
    let sm = s.mid();
    let y = w[1] * sm / (w[2] * (u2.mid() - sm));
    let t = y / (1.0 + y);
    Some(Peak {
        top,
        at: (t > 0.0 && t < 1.0).then_some(t),
    })
}

/// The closed form of one side's interior extreme on an analytic surface (research 74, BW12).
///
/// Over a surface the coordinate's critical points are:
/// - a plane: none (linear, or constant when the normal is along the axis);
/// - a procedural surface affine in `v` ([`Surface::affine_along_v`]: an extrusion, a drafted wall,
///   a line revolved, screwed with no law or carried along a path): none the boundary does
///   not reach, as for a plane along each `v` line;
/// - a cylinder: only where its axis is square to the coordinate, and then a whole generator
///   line at the coordinate's top, which a face holding any of it leaves by its boundary;
/// - a cone: its apex, and the generator line where the coordinate is flat (same argument);
/// - a sphere: the centre plus the radius along the axis (§55c);
/// - a ring torus: the one local largest, at the tube's centre circle's point along the axis's
///   shadow in the torus plane, plus the minor radius along the axis, which is a whole circle
///   where the axis is the torus's own (a face holding any point of it reaches the top, and
///   one that holds none but crosses it leaves by its boundary, so a single test point of the
///   circle decides as for a point).
fn interior(face: Face<'_>, axis: usize, sign: f64) -> Interior {
    let pick3 = |p: Point3| pick(p.x, p.y, p.z, axis);
    let up = widened_up;
    let uv = face.uv_box();
    match face.surface() {
        Surface::Plane(_) | Surface::Cylinder(_) => Interior::Boundary,
        // Ruled along `v` ([`Surface::affine_along_v`]): through a point inside the face, the `v` line
        // runs both ways to the face's boundary (its uv region is bounded), and the
        // coordinate is affine along it, so it is no larger inside than at one of those two
        // boundary points.
        Surface::Procedural(_) if face.surface().affine_along_v() => Interior::Boundary,
        Surface::Sphere(s) => {
            let o = s.frame().origin();
            let r = s.radius().mm();
            let top = up(round_up(sign * pick3(o)) + r);
            let p = o + pick(
                Vec3::new(sign * r, 0.0, 0.0),
                Vec3::new(0.0, sign * r, 0.0),
                Vec3::new(0.0, 0.0, sign * r),
                axis,
            );
            let foot = s.invert(p, uv.as_ref()).into_foot().at;
            Interior::Peak {
                top,
                at: face.contains_uv(foot),
                value: sign * pick3(p),
                foot: Some(foot),
            }
        }
        Surface::Cone(c) => {
            let pole = c.pole();
            let top = up(sign * pick3(pole.point));
            let foot = uv.map(|b| Point2::new(0.5 * (b.min().x + b.max().x), pole.v));
            let at = foot.and_then(|foot| face.contains_uv(foot));
            Interior::Peak {
                top,
                at,
                value: sign * pick3(pole.point),
                foot,
            }
        }
        Surface::Torus(t) => {
            if t.pole().is_some() {
                return Interior::Search;
            }
            let f = t.frame();
            let (x, y) = (f.x(), f.y());
            let (xa, ya) = (pick(x.x, x.y, x.z, axis), pick(y.x, y.y, y.z, axis));
            let rho = (Ivl::from(xa) * Ivl::from(xa) + Ivl::from(ya) * Ivl::from(ya)).sqrt();
            let (big, small) = (t.major().mm(), t.minor().mm());
            let o = f.origin();
            let top = up((Ivl::from(sign * pick3(o)) + Ivl::from(big) * rho + Ivl::from(small)).hi);
            // The point: the tube circle's point along the axis's shadow (any point of the
            // circle where the shadow is a point), then the minor radius along the axis.
            let r = rho.hi;
            let (ux, uy) = if r > 1e-9 {
                (sign * xa / r, sign * ya / r)
            } else {
                (1.0, 0.0)
            };
            let along = pick(
                Vec3::new(sign, 0.0, 0.0),
                Vec3::new(0.0, sign, 0.0),
                Vec3::new(0.0, 0.0, sign),
                axis,
            );
            let p = o + (*x * ux + *y * uy) * big + along * small;
            let foot = t.invert(p, uv.as_ref()).into_foot().at;
            Interior::Peak {
                top,
                at: face.contains_uv(foot),
                value: sign * pick3(p),
                foot: Some(foot),
            }
        }
        _ => Interior::Search,
    }
}

/// On a line, circle or ellipse, the largest of `sign * coordinate(axis)` over `iv` strictly
/// inside it, in closed form: `Some(-inf)` where it has none (a line is monotone; a conic's
/// peak parameter is outside `iv`), the peak's value rounded up where `iv` holds it, and
/// `None` on any other curve (the caller searches).
///
/// A conic is `c + a cos t x + b sin t y` (`y` run by its sense), so a coordinate is
/// `c + p cos t + q sin t`, largest at `t = atan2(q, p)` where it is `c + hypot(p, q)`. A peak
/// within `1e-9` of an end of `iv` counts as inside: its value there exceeds the end's by
/// less than `r * 1e-18`, below the rounding.
fn conic_peak(curve: &Curve, iv: Extent1d, axis: usize, sign: f64) -> Option<Peak> {
    let none = Peak {
        top: f64::NEG_INFINITY,
        at: None,
    };
    let (frame, a, b, turn) = match curve {
        Curve::Line(_) => return Some(none),
        Curve::Circle(c) => (
            c.frame(),
            c.radius().mm(),
            c.radius().mm(),
            c.sense().sign(),
        ),
        Curve::Ellipse(e) => (
            e.frame(),
            e.semi_x().mm(),
            e.semi_y().mm(),
            e.sense().sign(),
        ),
        _ => return None,
    };
    let (x, y) = (frame.x(), frame.y());
    let (xa, ya) = (pick(x.x, x.y, x.z, axis), pick(y.x, y.y, y.z, axis));
    let (p, q) = (sign * a * xa, sign * b * turn * ya);
    let t = fmath::atan2(q, p);
    let k = ((iv.min() - PEAK_SLOP - t) / TAU).ceil();
    let at = t + k * TAU;
    if at.is_nan() {
        return None;
    }
    if at > iv.max() + PEAK_SLOP {
        return Some(none);
    }
    let o = frame.origin();
    let c = sign * pick(o.x, o.y, o.z, axis);
    let (pa, qb) = (Ivl::from(a) * Ivl::from(xa), Ivl::from(b) * Ivl::from(ya));
    let top = (Ivl::from(c) + (pa * pa + qb * qb).sqrt()).hi;
    if !top.is_finite() {
        return None;
    }
    // The frame's axes and the curve's own evaluation differ in the last places: widen.
    let top = round_up(top);
    Some(Peak {
        top: top + 4.0 * f64::EPSILON * top.abs(),
        at: Some(at.clamp(iv.min(), iv.max())),
    })
}

/// A conic's interior peak ([`conic_peak`]): its value rounded up, and its parameter (in the
/// interval) where it has one there.
struct Peak {
    top: f64,
    at: Option<f64>,
}

/// `v` rounded up and widened by four roundings of its size: a closed form's top, whose
/// constants and the surface's own evaluation differ in the last places.
fn widened_up(v: f64) -> f64 {
    let v = round_up(v);
    v + 4.0 * f64::EPSILON * v.abs()
}

/// The largest of `sign * coordinate(axis)` over `vr` of the conic `o + a cos w + b sin w`
/// held in the quarter-arc parameter of its angle `w` (a revolution's or extrusion's conic
/// generator, [`TURN`]), rounded up: `c + hypot(p, q)` where `vr` holds the peak's
/// parameter (within [`PEAK_SLOP`], as [`conic_peak`]), else the larger end's enclosure.
fn turn_conic_max(o: Point3, a: Vec3, b: Vec3, vr: Extent1d, axis: usize, sign: f64) -> f64 {
    let c = Ivl::from(sign * pick(o.x, o.y, o.z, axis));
    let (p, q) = (
        sign * pick(a.x, a.y, a.z, axis),
        sign * pick(b.x, b.y, b.z, axis),
    );
    let peak = TURN.of_direction(p, q);
    let inside = [-1.0, 0.0, 1.0].into_iter().any(|m| {
        let t = peak + m;
        vr.min() - PEAK_SLOP <= t && t <= vr.max() + PEAK_SLOP
    });
    let (p, q) = (Ivl::from(p), Ivl::from(q));
    if inside {
        return (c + (p * p + q * q).sqrt()).hi;
    }
    let end = |t: f64| {
        let (cs, sn) = TURN.cos_sin(Ivl::from(t), TURN.piece(t, Approach::Above));
        (c + p * cs + q * sn).hi
    };
    end(vr.min()).max(end(vr.max()))
}

/// The `v` of `vr` where `f` is largest, in floats: the best of [`LOCATE_SAMPLES`] even
/// steps, narrowed by golden-section steps between its neighbours until they stop
/// shrinking. A guess, not a proof: [`Run::revolved`] uses the point only where its value
/// is within the tolerance of a proved bound. `None` where no sample is finite.
fn locate(vr: Extent1d, f: impl Fn(f64) -> f64) -> Option<f64> {
    let (lo, hi) = (vr.min(), vr.max());
    let step = (hi - lo) / LOCATE_SAMPLES as f64;
    let at = |n: usize| {
        if n == LOCATE_SAMPLES {
            hi
        } else {
            lo + step * n as f64
        }
    };
    let mut best: Option<(usize, f64)> = None;
    for n in 0..=LOCATE_SAMPLES {
        let y = f(at(n));
        if y.is_finite() && best.is_none_or(|(_, b)| y > b) {
            best = Some((n, y));
        }
    }
    let (n, _) = best?;
    let (mut a, mut b) = (at(n.saturating_sub(1)), at((n + 1).min(LOCATE_SAMPLES)));
    // 1 / golden ratio
    let r = 0.5 * (5f64.sqrt() - 1.0);
    let (mut c, mut d) = (b - r * (b - a), a + r * (b - a));
    let (mut fc, mut fd) = (f(c), f(d));
    while a < c && c < d && d < b {
        if fc.is_nan() || fd.is_nan() {
            break;
        }
        if fc >= fd {
            (b, d, fd) = (d, c, fc);
            c = b - r * (b - a);
            fc = f(c);
        } else {
            (a, c, fc) = (c, d, fd);
            d = a + r * (b - a);
            fd = f(d);
        }
    }
    let v = 0.5 * (a + b);
    let (y, yn) = (f(v), f(at(n)));
    Some(if y.is_finite() && y >= yn { v } else { at(n) })
}

/// One side of a box: the certified bound, the value reached (`sign * coordinate`) and the
/// value proved to be reached.
#[derive(Clone, Copy)]
struct Side {
    outer: f64,
    inner: f64,
    held: f64,
}

/// The six sides of a box as they are found, by axis and sign.
#[derive(Default)]
struct Sides {
    lo: [(f64, f64); 3],
    hi: [(f64, f64); 3],
    /// As [`TightBox`] has them: all six are put.
    held: [f64; 6],
}

impl Sides {
    fn put(&mut self, axis: usize, sign: f64, side: Side) {
        if let Some(h) = self.held.get_mut(slot(axis, sign)) {
            *h = side.held;
        }
        let slot = if sign > 0.0 {
            self.hi.get_mut(axis)
        } else {
            self.lo.get_mut(axis)
        };
        if let Some(s) = slot {
            *s = if sign > 0.0 {
                (side.outer, side.inner)
            } else {
                (-side.outer, -side.inner)
            };
        }
    }

    /// The outer box of the bounds and the inner box of the values reached; `None` where a
    /// side was not reached (an inner side past its opposite cannot happen: each is a
    /// coordinate of a point of the entity).
    fn boxes(&self) -> Option<TightBox> {
        let (l, h) = (self.lo, self.hi);
        let outer = Extent3d::from_bounds(l[0].0, l[1].0, l[2].0, h[0].0, h[1].0, h[2].0)?;
        let inner = Extent3d::from_bounds(l[0].1, l[1].1, l[2].1, h[0].1, h[1].1, h[2].1)?;
        Some(TightBox {
            inner,
            outer,
            held: self.held,
        })
    }
}

/// `x` of an enclosure triple by axis.
fn pick<T>(x: T, y: T, z: T, axis: usize) -> T {
    match axis {
        0 => x,
        1 => y,
        _ => z,
    }
}

/// `v` or `-v` as `sign` says (exact).
fn signed(v: Ivl, sign: f64) -> Ivl {
    if sign < 0.0 {
        Ivl::new(-v.hi, -v.lo)
    } else {
        v
    }
}

/// Whether the enclosure holds no 0.
fn excludes_zero(v: Ivl) -> bool {
    v.lo > 0.0 || v.hi < 0.0
}

/// The largest coordinate magnitude among an edge's ends and middle: the scale its tolerance
/// floor is taken from (a floor, so a rough value is enough).
fn in_reach(e: &EdgeIn) -> f64 {
    let big = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
    match e {
        EdgeIn::Point(p) => big(*p),
        EdgeIn::Curve(c, iv) => [iv.min(), 0.5 * (iv.min() + iv.max()), iv.max()]
            .into_iter()
            .map(|t| big(c.point(t)))
            .filter(|x| x.is_finite())
            .fold(0.0, f64::max),
    }
}

fn edge_key(words: &EdgeWords, tol: f64) -> u64 {
    let mut w = Vec::with_capacity(2 + words.len);
    w.extend([TAG_EDGE, tol.to_bits()]);
    w.extend_from_slice(words.get());
    mix(&w)
}

/// An edge input's key words: a point's coordinates, or a curve's interval and end points.
fn edge_words(input: &EdgeIn) -> EdgeWords {
    let mut out = EdgeWords::default();
    let mut put = |ws: &[u64]| {
        for &x in ws {
            if let Some(slot) = out.w.get_mut(out.len) {
                *slot = x;
                out.len += 1;
            }
        }
    };
    match input {
        EdgeIn::Point(p) => put(&[1, p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]),
        EdgeIn::Curve(c, iv) => {
            put(&[2, iv.min().to_bits(), iv.max().to_bits()]);
            for t in [iv.min(), iv.max()] {
                let p = c.point(t);
                put(&[p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]);
            }
        }
    }
    out
}

/// A face's scratch key: its tolerance, the floor and each loop's length and its uses' edge
/// words (`words`, from [`Run::face_input`]). The entry holds the full input, so this need
/// only spread faces.
fn face_key(words: &[u64], tol: f64, floor: &[u64; 6]) -> u64 {
    let mut w = Vec::with_capacity(8 + words.len());
    w.extend([TAG_FACE, tol.to_bits()]);
    w.extend(floor);
    w.extend_from_slice(words);
    mix(&w)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    //! How far a face's surface is off that of its generator's control points.

    use scx_num::eft::two_prod;
    use scx_num::frame::Frame;
    use scx_num::units::{Length, Resolution};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::ParamAxis;
    use scx_surface::frames::{Path, Piece};
    use scx_surface::{
        DraftWall, Extrusion, InVolume, Offset, Procedural, Sweep, Twist, VolumeMap, extend,
    };

    use super::*;

    /// #1593: where no cell is ever done, the search reads depth first, then always the cell that
    /// may reach farthest, and is spent after a number of cells that grows with the pieces.
    #[test]
    fn a_search_that_finds_no_end_reads_the_farthest_cell_and_is_spent() {
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        for pieces in [[1, 1], [4, 25]] {
            let mut cells = Cells::new(whole);
            cells.allow(pieces);
            let mut read = 0_u32;
            loop {
                let cell = cells.next().unwrap();
                if cells.spent() {
                    break;
                }
                read += 1;
                if cells.farthest_first() {
                    assert!(cells.by_reach.iter().all(|c| c.most <= cell.most));
                }
                let reach = f64::from(read.wrapping_mul(7919) % 1000);
                cells.halved([whole, whole], cell.depth, reach);
            }
            assert_eq!(read, MOST_CELLS + PIECE_CELLS * pieces[0] * pieces[1]);
        }
    }

    /// #1593: the search of an edge whose ranges stay a hundred tolerances wide however short the
    /// cell ends. It takes cells at its own tolerance for [`SPANS`] of them, and at 4, 16, 64 and
    /// 256 times as wide a one from there, [`SPANS_MORE`] apart.
    #[test]
    fn a_search_of_an_edge_that_is_never_done_ends_at_a_wider_tolerance() {
        let (tol, wide) = (1e-8, 1e-6);
        let (mut aim, mut waiting, mut read) = (Aim::new(tol), 1_u32, 0_u32);
        while waiting > 0 {
            let now = aim.next();
            if read < SPANS {
                assert_eq!(now.to_bits(), tol.to_bits());
            }
            read += 1;
            // Taken whole, or both halves wait.
            waiting = if wide <= now {
                waiting - 1
            } else {
                waiting + 1
            };
            assert!(read < 200_000);
        }
        let wider = SPANS + 3 * SPANS_MORE;
        assert_eq!(read, 2 * wider + 1);
    }

    /// Two arcs that meet at a double knot, at the control point `(h, 2, 0)` of weight 0.7: every
    /// other product `w P` is exact, so the curve's joint is off that point by the rounding of
    /// `0.7 h` over 0.7, along x, and nothing is further off.
    fn joint_at(h: f64) -> NurbsCurve<3> {
        let points = [[0.0, 0.0], [0.5, 1.0], [h, 2.0], [0.5, 3.0], [0.0, 4.0]];
        NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
            points.iter().map(|p| [p[0], p[1], 0.0]).collect(),
            Some(vec![1.0, 1.0, 0.7, 1.0, 1.0]),
        )
        .unwrap()
    }

    /// PF8904 (review 1291W): a path sweep that grows its profile grows the distance between the
    /// stored curve and its control points as much, past the path's end too, whichever side of the
    /// control point the stored joint is on. An extrusion keeps it; a drafted wall, which
    /// reads the tangent, has no bound, but for a curve with no such distance.
    #[test]
    fn a_sweep_s_growth_grows_the_distance_of_its_stored_generator() {
        let res = Resolution::DEFAULT;
        let (range, heights) = (
            Extent1d::new(0.0, 1.0).unwrap(),
            Extent1d::new(0.0, 10.0).unwrap(),
        );
        let z = Vec3::new(0.0, 0.0, 1.0);
        let solid = |p: Procedural| Surface::Procedural(Arc::new(p));
        let swept = |g: &Curve, end: f64| {
            let line = Piece::Line {
                from: Point3::new(0.0, 0.0, 0.0),
                to: Point3::new(0.0, 0.0, 10.0),
            };
            let m = PathMotion::new(Path::new(&[line], res).unwrap(), 0.0, end, res).unwrap();
            Procedural::new(Sweep::new(g, range, m).unwrap()).unwrap()
        };
        // the product's rounding, from either side
        let rest = |h: f64| two_prod(0.7, h).1;
        let joint = |side: f64| {
            (0..100)
                .map(|i| 1.0 + 0.01 * f64::from(i))
                .find(|&h| side * rest(h) > 3e-17)
                .unwrap()
        };
        for h in [joint(1.0), joint(-1.0)] {
            let n = joint_at(h);
            let off = n.numerators_off(0.0, 1.0);
            let apart = rest(h).abs() / 0.7;
            assert!(apart <= off && off < 1.01 * apart, "{h}: {off:e} {apart:e}");
            let g = Curve::Nurbs(Arc::new(n));
            let past = |s: &Surface, u0: f64, u1: f64| {
                let to = Extent2d::from_bounds(u0, 0.0, u1, 1.0).unwrap();
                extend(s, to).unwrap().surface
            };
            let (grown, shrunk) = (swept(&g, 8.0), swept(&g, 0.5));
            let back = solid(grown.reversed(ParamAxis::U).0);
            let (grown, shrunk) = (solid(grown), solid(shrunk));
            let straight = Extrusion::new(&g, range, z, heights).unwrap();
            let straight = solid(Procedural::new(straight).unwrap());
            for (what, surface, by) in [
                ("grown", grown.clone(), 8.0),
                ("grown, run on", past(&grown, 0.0, 12.0), 9.4),
                ("grown, reversed", back, 8.0),
                ("shrunk", shrunk.clone(), 1.0),
                ("shrunk, run on back", past(&shrunk, -5.0, 10.0), 1.25),
                ("carried", solid(swept(&g, 1.0)), 1.0),
                ("extruded", straight, 1.0),
            ] {
                let got = carried_off(&surface).unwrap();
                assert!(
                    by * apart <= got && got < 1.02 * by * apart,
                    "{what} {h}: {got:e} for {by} times {apart:e}"
                );
            }
            // twice the size: the placement's own stretch, by the bound of any map
            let twice = Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), 2.0).unwrap();
            let got = carried_off(&grown.transformed(&twice).unwrap().0).unwrap() / apart;
            assert!((16.0..28.5).contains(&got), "placed {h}: {got}");
            let draft = |g: &Curve| {
                let aim = Length::from_mm(1e-3);
                let d = DraftWall::new(g, range, z, 0.05, heights, aim).unwrap();
                solid(Procedural::new(d).unwrap())
            };
            assert_eq!(carried_off(&draft(&bend(Some(vec![1.0, 0.7, 1.0])))), None);
            assert_eq!(carried_off(&draft(&bend(None))), Some(0.0));
        }
    }

    /// PF8904: over a rational profile the plain box holds an offset wall, an image under a volume
    /// map and a meridian section, turned in space or run the other way too.
    #[test]
    fn a_plain_box_holds_an_offset_a_twisted_wall_and_a_section() {
        let aim = Resolution::DEFAULT.approx();
        let (range, heights) = (
            Extent1d::new(0.0, 1.0).unwrap(),
            Extent1d::new(0.0, 10.0).unwrap(),
        );
        let (o, x, z) = (
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let g = bend(Some(vec![1.0, 0.7, 1.0]));
        let base = Procedural::new(Extrusion::new(&g, range, z, heights).unwrap()).unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 10.0).unwrap();
        let base = Surface::Procedural(Arc::new(base));
        let offset = Offset::new(
            base.clone(),
            Length::from_mm(1.0),
            over,
            aim.mm(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let twist = Twist::new(Frame::new(o, z, x).unwrap(), Length::from_mm(40.0)).unwrap();
        let twisted = InVolume::new(
            base,
            VolumeMap::Twist(twist),
            over,
            aim.mm(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let turn = Extent1d::new(0.0, 5.0).unwrap();
        let tilted = Vec3::new(0.2, -0.1, 1.0);
        let screw = |k: Vec3| Screw::new(o, k, 12.0, turn, None, Resolution::DEFAULT).unwrap();
        let arc = {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[5.1, -1.3, 0.2], [6.3, 0.1, 0.0], [5.1, 1.7, 0.1]];
            NurbsCurve::new(knots, points, Some(vec![1.0, 0.7, 1.0])).unwrap()
        };
        let section = |k: Vec3| {
            let s = screw(k);
            let radial = (x - k * (x.dot(k) / k.dot(k))).normalized().unwrap();
            let made = Sweep::meridian(&arc, range, radial, aim.mm(), 0.01, s).unwrap();
            Procedural::new(made).unwrap()
        };
        let sides = Extent2d::from_bounds(0.0, 0.0, 5.0, 1.0).unwrap();
        let tilt = Affine::rotation(Point3::new(1.0, 2.0, 3.0), tilted, 0.7).unwrap();
        for (what, made, uv, most) in [
            (
                "offset by 1",
                Procedural::new(offset.unwrap()).unwrap(),
                over,
                6.0,
            ),
            (
                "twisted",
                Procedural::new(twisted.unwrap()).unwrap(),
                over,
                6.0,
            ),
            ("section", section(z), sides, 14.0),
            ("section, its axis tilted", section(tilted), sides, 16.0),
        ] {
            let (turned, _) = made.transformed(&tilt).unwrap();
            let (back, _) = made.reversed(ParamAxis::U);
            let (lo, hi) = (uv.min(), uv.max());
            let run_back = Extent2d::from_bounds(-hi.x, lo.y, -lo.x, hi.y).unwrap();
            for (how, made, uv, most) in [
                ("", made, uv, most),
                (", turned", turned, uv, 2.0 * most),
                (", reversed", back, run_back, most),
            ] {
                let s = Surface::Procedural(Arc::new(made));
                assert_eq!(carried_off(&s), None, "{what}{how}");
                let got = signed_sides(plain_box(&s, uv).unwrap());
                let (lo, size) = (uv.min(), uv.size());
                let mut truth = UNSEEDED;
                for i in 0..=12 {
                    for j in 0..=12 {
                        let (a, b) = (f64::from(i) / 12.0, f64::from(j) / 12.0);
                        let q = Point2::new(lo.x + a * size.x, lo.y + b * size.y);
                        let q = Extent3d::from_point(s.point(q)).unwrap();
                        raise(&mut truth, signed_sides(q));
                    }
                }
                for (k, (g, t)) in got.iter().zip(truth).enumerate() {
                    assert!(
                        (0.0..=most).contains(&(g - t)),
                        "{what}{how} side {k}: {g} for {t}"
                    );
                }
            }
        }
    }

    /// PF8904: a section's radial direction may lie a few roundings along the axis, and its points
    /// then stand that times their radius along it. The plain box holds them, either way along
    /// each axis.
    #[test]
    fn a_plain_box_holds_a_section_whose_radial_leans_along_the_axis() {
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        for axis in 0..3 {
            // z to `axis`, x to the next
            let on = |x: f64, z: f64| {
                let mut c = [0.0; 3];
                c[axis] = z;
                c[(axis + 1) % 3] = x;
                c
            };
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![on(5.1, 0.0), on(6.3, 0.0), on(7.1, 0.0)];
            let arc = NurbsCurve::new(knots, points, Some(vec![1.0, 0.7, 1.0])).unwrap();
            for lean in [7.0 * f64::EPSILON, -7.0 * f64::EPSILON] {
                let k = Vec3::from_array(on(0.0, 1.0));
                let o = Point3::new(0.0, 0.0, 0.0);
                let screw = Screw::new(o, k, 1e-15, unit, None, Resolution::DEFAULT).unwrap();
                let radial = Vec3::from_array(on(1.0, lean)).normalized().unwrap();
                let made = Sweep::meridian(&arc, unit, radial, 1e-6, 0.0, screw).unwrap();
                let s = Surface::Procedural(Arc::new(Procedural::new(made).unwrap()));
                assert_eq!(carried_off(&s), None);
                let got = plain_box(&s, whole).unwrap();
                let (lo, hi) = (got.min().to_array(), got.max().to_array());
                let mut most = 0.0_f64;
                for i in 0..=8 {
                    for j in 0..=8 {
                        let q = Point2::new(f64::from(i) / 8.0, f64::from(j) / 8.0);
                        let p = s.point(q).to_array();
                        most = most.max(p[axis].abs());
                        for c in 0..3 {
                            assert!(
                                lo[c] <= p[c] && p[c] <= hi[c],
                                "axis {axis}, {lean:e}, {q:?}: {} outside {}..{} on {c}",
                                p[c],
                                lo[c],
                                hi[c]
                            );
                        }
                    }
                }
                assert!(most > 8e-15 && hi[axis] - lo[axis] < 1e-13, "{most:e}");
            }
        }
    }

    /// One arc with the weights, the middle product `0.7 x 0.3` rounded.
    fn bend(weights: Option<Vec<f64>>) -> Curve {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[0.0, 0.0, 0.0], [0.3, 1.0, 0.0], [0.0, 2.0, 0.0]];
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, weights).unwrap()))
    }
}
