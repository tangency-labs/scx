// Written for solidcorex. Apache-2.0.
//! Where the bands of two chamfers on one planar face meet: the pin's closed form
//! (`blend::fillet_executive::session::planar_bands`, its `contact` and `retained_contact`,
//! with the parts `family`, `interval` and `opposing`), the fit a chamfer's refusal names in
//! place of building the blend again at trial sizes.
//!
//! A band is the strip a chamfer takes of a planar face it rests on, as wide as the
//! chamfer's setback along that face. It keeps that width where the other face is a plane
//! or an extrusion square to the plane: a cylinder, procedural, or a NURBS surface whose net
//! is one (`net_extrusion_axis`). Two bands of edges that share no vertex meet as
//! the chamfers scale up together:
//!
//! - **Parallel lines.** The bands meet where the edges are closest. Every pair of feet
//!   square across is closest, so the pin keeps a pair whose witnesses no neighbouring
//!   chamfer's strip or open end covers. The feet are a family that is affine in one
//!   parameter (`Family`), and each strip or end cap rules out a quadratic interval of that
//!   parameter. Those intervals are subtracted exactly (`retained_parameter`, on real
//!   algebraic endpoints). The scale is the gap over the sum of the widths.
//! - **Opposing lines** (not parallel, inward directions facing). The bands meet on their
//!   weighted bisector, `d_a / w_a = d_b / w_b = s`, which is affine along it. It is cut to
//!   each edge's ends (a planar end cap closes it, an open end does not), neighbouring
//!   strips are taken out, and its first stretch on the face names the scale.
//! - **Other curves** (a circle, or a line and a circle). The bands meet first at the
//!   curves' nearest pair, the pin's global curve solve: here their common normal nearest
//!   apart, with no pair at an interval's end nearer. Concentric circles are a stretch of
//!   such pairs; its middle is taken.
//!
//! Equal offsets name the scale as it is (the pin's `FitKind::Radius`). Unequal ones take
//! the pin's margin first: a thousand of the edges' tolerances off the gap, and a rounding
//! `gamma(7)` off the scale (its `FitKind::Scale`). A fit is a scale of the asks, which the
//! caller names in the size of the edge's own ask.
//!
//! Deviations, each one naming no fit (the trial builds answer instead):
//!
//! - A face boundary that `intersect_curve` cannot cross with the bisector's plane.
//! - The pin's arithmetic-range errors do not arise: [`Expansion`] has no exponent limit.
//!   A parallel contact that loses its clearance is an error in the pin; here it names no
//!   fit, like any other unproved witness.

use std::cmp::Ordering;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::expansion::Expansion as X;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Side;
use scx_surface::{CurveSurfaceHit, Definition, Plane, Surface, SurfaceError, intersect_curve};

use crate::insert::InsertError;

/// The pin's fit margin on an unequal pair, in the edges' tolerances (`planar_bands`'s
/// `1000.0 * tolerance`, the margin of [`crate::plan::FIT_MARGIN`]).
use crate::plan::FIT_MARGIN;

/// The rounding taken off an unequal pair's scale (the pin's `gamma(7)`).
const SCALE_ROUNDING: usize = 7;

/// The roundings a contact's feet may carry: the pin reads a gap against the widths through
/// `gamma(32)` of the largest coordinate.
const FEET_ROUNDING: usize = 32;

/// The binary64 steps of a directed rounding of an algebraic endpoint in `[0, 1]` (the pin's
/// `floor_bits`: 1074 exponents and one more halving).
const FLOOR_STEPS: usize = 1075;

/// An asked chamfer edge: what its bands are read from.
pub(crate) struct Chamfered<'a> {
    /// The edge.
    pub(crate) edge: EdgeId,
    /// Its faces, in the order of its fins.
    pub(crate) faces: [FaceId; 2],
    /// Their surfaces.
    pub(crate) surfaces: [&'a Surface; 2],
    /// The side of each that the chamfer's ball lies on.
    pub(crate) sides: [Side; 2],
    /// The edge's curve and interval.
    pub(crate) curve: &'a Curve,
    pub(crate) interval: [f64; 2],
    /// The chamfer's setbacks along each face.
    pub(crate) setbacks: [f64; 2],
    /// Its offsets from each face.
    pub(crate) offsets: [f64; 2],
    /// The edge's tolerance.
    pub(crate) tol: f64,
}

/// A neighbouring asked edge: a band's witness near one of its ends must lie outside its
/// strip. `line` is its straight band on the shared face, if it has one.
pub(crate) struct CornerBand {
    edge: EdgeId,
    ends: [VertexId; 2],
    line: Option<(Point3, Vec3, f64)>,
}

/// Where two bands meet: the scale of the asks at which they touch, whether they overlap at
/// the asked size, and the point of their face where they touch.
#[derive(Debug, Clone, Copy)]
pub(crate) struct BandContact {
    pub(crate) scale: f64,
    pub(crate) overlapping: bool,
    pub(crate) at: Point3,
}

/// One chamfer's band on a planar face (the pin's `Band`).
struct Band<'a> {
    edge: EdgeId,
    ends: [VertexId; 2],
    face: FaceId,
    other_face: FaceId,
    curve: &'a Curve,
    interval: [f64; 2],
    plane_normal: Vec3,
    other: &'a Surface,
    side: Side,
    width: f64,
    offsets: [f64; 2],
    tol: f64,
}

/// Two feet, one on each band, and the bands' widths.
struct ContactWitness {
    feet: [Point3; 2],
    widths: [f64; 2],
}

/// A stop or a spent budget, the only failures a contact answers with.
fn surface_stop(e: SurfaceError) -> Option<InsertError> {
    match e {
        SurfaceError::Exhausted(x) => Some(InsertError::Exhausted(x)),
        SurfaceError::Stopped => Some(InsertError::Stopped),
        _ => None,
    }
}

/// `v` scaled to unit length, `None` for a vector of no length.
fn unit(v: Vec3) -> Option<Vec3> {
    let len = v.length();
    (len.is_finite() && len > 0.0).then(|| v * (1.0 / len))
}

/// The pin's `parallel_error_is_zero`.
fn parallel_error_is_zero(error: f64) -> bool {
    error.is_finite() && error <= EFF_ZERO
}

/// A plane's unit normal.
fn plane_normal(p: &Plane) -> Vec3 {
    p.frame().z().as_vec()
}

/// The edge's line, where its curve is one.
fn line_of(curve: &Curve) -> Option<(Point3, Vec3)> {
    match curve {
        Curve::Line(l) => Some((l.origin(), l.direction())),
        _ => None,
    }
}

/// The band of `c` on its face `rail` (the pin's `band`): `None` where the face is not a
/// plane, or the other face is not a plane or an extrusion square to it.
fn band<'a>(body: &Brep, c: &Chamfered<'a>, rail: usize) -> Option<Band<'a>> {
    let other_rail = 1 - rail.min(1);
    let (&face, &own) = (c.faces.get(rail)?, c.surfaces.get(rail)?);
    let Surface::Plane(plane) = own else {
        return None;
    };
    let n = plane_normal(plane);
    let other = *c.surfaces.get(other_rail)?;
    match other {
        Surface::Plane(_) => {}
        // an extrusion along its axis: the band keeps its width beside it. The pin's band
        // refuses its cone kind (a hole's wall, an extruded arc), and its chamfers there fall
        // to the ball search; here they meet in closed form as beside any other extrusion
        Surface::Cylinder(cyl) => {
            if !parallel_error_is_zero(cyl.frame().z().as_vec().cross(n).length()) {
                return None;
            }
        }
        Surface::Procedural(p) => match p.definition() {
            Definition::Extrusion(x) => {
                let axis = unit(x.along())?;
                if !parallel_error_is_zero(axis.cross(n).length()) {
                    return None;
                }
            }
            _ => return None,
        },
        Surface::Nurbs(net) => {
            let axis = net.extrusion_axis()?;
            if !parallel_error_is_zero(axis.cross(n).length()) {
                return None;
            }
        }
        _ => return None,
    }
    let width = *c.setbacks.get(rail)?;
    let inward_offset = *c.offsets.get(other_rail)?;
    if !(width.is_finite() && width > 0.0 && inward_offset.is_finite() && inward_offset != 0.0) {
        return None;
    }
    let e = body.edge(c.edge)?;
    Some(Band {
        edge: c.edge,
        ends: e.ends(),
        face,
        other_face: *c.faces.get(other_rail)?,
        curve: c.curve,
        interval: c.interval,
        plane_normal: n,
        other,
        side: *c.sides.get(other_rail)?,
        width,
        offsets: c.offsets,
        tol: c.tol,
    })
}

/// Whether the bands of `a` on face `rails[0]` and `b` on face `rails[1]` are two planar
/// bands on one face (the pin's `supports`).
pub(crate) fn supports(
    body: &Brep,
    a: &Chamfered<'_>,
    b: &Chamfered<'_>,
    rails: [usize; 2],
) -> bool {
    let [ra, rb] = rails;
    match (band(body, a, ra), band(body, b, rb)) {
        (Some(x), Some(y)) => x.face == y.face,
        _ => false,
    }
}

/// A straight band read once before the pair loop (the pin's `PreparedBand` and
/// `prepare_straight_band`): its face, line and width, and for a pair that is not parallel
/// its opposing preparation (`None` where it has none).
pub(crate) struct Straight {
    face: FaceId,
    point: Point3,
    direction: Vec3,
    width: f64,
    opposing: Option<opposing::Prepared>,
}

/// The band of `c` on its face `rail` as a [`Straight`] (the pin's `prepare_straight_band`):
/// `None` where it is not a planar band on a line.
pub(crate) fn straight(
    body: &Brep,
    c: &Chamfered<'_>,
    rail: usize,
    blended: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Straight>, InsertError> {
    let Some(b) = band(body, c, rail) else {
        return Ok(None);
    };
    let Some((point, direction)) = line_of(b.curve) else {
        return Ok(None);
    };
    let opposing = opposing::prepare(body, &b, blended, budget, stop)?;
    Ok(Some(Straight {
        face: b.face,
        point,
        direction,
        width: b.width,
        opposing,
    }))
}

/// Whether two straight bands can overlap at their widths (the pin's `overlap_candidate`), a
/// necessary condition read before [`contact`] so a long outline's pairs cost little (#16645):
/// on one face, parallel lines nearer than the sum of the widths (exactly), or opposing lines
/// whose bisector reaches a scale under 1 (the pin's `overlap_candidate_prepared`).
pub(crate) fn overlap_candidate(a: &Straight, b: &Straight) -> bool {
    if a.face != b.face {
        return false;
    }
    let t = family::vector(a.direction);
    let across = family::cross(&t, &family::vector(b.direction));
    if !across.iter().all(|c| c.sign() == 0) {
        let (Some(oa), Some(ob)) = (a.opposing.as_ref(), b.opposing.as_ref()) else {
            return false;
        };
        return opposing::Bisector::from_prepared(oa, ob).is_some_and(|bisector| {
            let s = bisector.scale_at(bisector.domain.lo);
            s.is_finite() && s < 1.0
        });
    }
    // |(pb - pa) x t|^2 < (wa + wb)^2 |t|^2, exactly
    let d = [
        X::difference(b.point.x, a.point.x),
        X::difference(b.point.y, a.point.y),
        X::difference(b.point.z, a.point.z),
    ];
    let numerator = family::cross(&d, &t)
        .iter()
        .fold(X::default(), |sum, c| sum.add(&c.mul(c)));
    let widths = X::of(a.width).add(&X::of(b.width));
    let length = t.iter().fold(X::default(), |sum, c| sum.add(&c.mul(c)));
    numerator.sub(&widths.mul(&widths).mul(&length)).sign() < 0
}

/// The asked edge `edge` (of `ends`) as a neighbour on `shared`: with its straight band
/// there where `c` is a chamfer with one against a plane (the pin's `corner_band`).
pub(crate) fn corner_band(
    body: &Brep,
    edge: EdgeId,
    ends: [VertexId; 2],
    c: Option<&Chamfered<'_>>,
    shared: FaceId,
) -> CornerBand {
    let mut line = None;
    if let Some(c) = c {
        for rail in 0..2 {
            if c.faces.get(rail) != Some(&shared) {
                continue;
            }
            if let Some(b) = band(body, c, rail)
                && matches!(b.other, Surface::Plane(_))
                && let Some((p, d)) = line_of(b.curve)
            {
                line = Some((p, d, b.width));
            }
        }
    }
    CornerBand { edge, ends, line }
}

/// The band's direction into its face at `foot`, square to the edge in the plane: the other
/// face's normal toward the ball, laid in the plane (the pin's `inward`).
fn inward(
    b: &Band<'_>,
    foot: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, InsertError> {
    let Some(uv) = crate::fit::foot(b.other, foot, None, budget, stop)? else {
        return Ok(None);
    };
    let Some(n) = b.other.normal(uv, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let n = n.as_vec() * b.side.sign();
    Ok(unit(n - b.plane_normal * n.dot(b.plane_normal)))
}

/// The straight curve of edge `e` between its ends, start to end.
fn segment_of(body: &Brep, e: EdgeId) -> Option<(Point3, Point3)> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve {
            curve: c @ Curve::Line(_),
            interval,
        } => Some((c.point(interval.min()), c.point(interval.max()))),
        _ => None,
    }
}

/// Whether the band's end at `vertex` is a fixed planar cap the inward normal `normal` runs
/// along (the pin's `endpoint_cap`): no other asked edge ends there, and an edge of the
/// band's face from the vertex runs along `normal` and is shared with a plane square to the
/// band's face.
fn endpoint_cap(
    body: &Brep,
    b: &Band<'_>,
    vertex: VertexId,
    normal: Vec3,
    blended: &[EdgeId],
) -> bool {
    let Some(v) = body.vertex(vertex) else {
        return false;
    };
    // a selected adjacent edge places a moving corner, not this fixed cap
    if v.edges()
        .any(|e| e.id() != b.edge && blended.contains(&e.id()))
    {
        return false;
    }
    for candidate in v.edges() {
        let id = candidate.id();
        if id == b.edge {
            continue;
        }
        let faces = body.edge_faces(id);
        if !faces.contains(&b.face) {
            continue;
        }
        let Some((p0, p1)) = segment_of(body, id) else {
            continue;
        };
        let Some(direction) = unit(p1 - p0) else {
            continue;
        };
        if !parallel_error_is_zero(direction.cross(normal).length()) {
            continue;
        }
        for face in faces {
            if face == b.face {
                continue;
            }
            if let Some(Surface::Plane(p)) = body.face(face).map(scx_brep::Face::surface)
                && plane_normal(p).dot(normal).abs() <= EFF_ZERO
            {
                return true;
            }
        }
    }
    false
}

/// Whether bands `a` and `b` lie too far apart to overlap: the enclosures of their edges
/// are farther apart than the two widths, past the feet's rounding and `tol`. Their gap is
/// at least that far, so no contact is kept, and the curve solve is not run (the pin solves
/// every pair; its straight bands alone have the O(1) prune, `overlap_candidate`).
fn apart(
    a: &Band<'_>,
    b: &Band<'_>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    use scx_num::interval::Ivl;
    let enclosure = |band: &Band<'_>| {
        let [lo, hi] = band.interval;
        let p = band.curve.enclose_over(lo, hi);
        Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)
    };
    let (Some(ea), Some(eb)) = (enclosure(a), enclosure(b)) else {
        return Ok(false);
    };
    let widths = a.width + b.width;
    let size = ea.union(eb).max_dimension() + widths;
    let reach = widths + gamma(FEET_ROUNDING) * size + tol;
    if !reach.is_finite() {
        return Ok(false);
    }
    if ea.min_distance(&eb) > reach {
        return Ok(true);
    }
    // Keep the existing solve for lines and analytic curves.
    if !matches!((a.curve, b.curve), (Curve::Nurbs(_), Curve::Nurbs(_))) {
        return Ok(false);
    }
    let d = Ivl::from(a.width) + Ivl::from(b.width);
    let scale = Ivl::from(ea.union(eb).max_dimension()) + d;
    let padded = d + Ivl::from(gamma(FEET_ROUNDING)) * scale + Ivl::from(tol);
    halves_apart(
        (a.curve, a.interval),
        (b.curve, b.interval),
        padded.hi,
        budget,
        stop,
    )
}

// Long arcs can have overlapping axis-aligned boxes even when they remain
// well apart. One bisection per trim gives four Cartesian products. Every
// product must prove a strict separation, including both copies of a shared
// endpoint. Keep a single reach for the pair, including its rounding margin.
fn halves_apart(
    (a, [u, v]): (&Curve, [f64; 2]),
    (b, [s, t]): (&Curve, [f64; 2]),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    use scx_num::interval::Ivl;
    use scx_nurbs::Approach;
    let m = u.midpoint(v);
    let n = s.midpoint(t);
    if !(u < m && m < v && s < n && n < t && reach.is_finite() && reach > 0.) {
        return Ok(false);
    }
    let limit = Ivl::from(reach).square().hi;
    // hull_with walks knot indices, including repeated knots between
    // the two active spans. Charge that walk before each of the four
    // reads. A span cut in two is read twice. Outside the knot domain
    // fall back to the usual contact solve without probing either box.
    let mut read = |curve: &Curve, lo: f64, hi: f64| -> Result<_, InsertError> {
        stop.check()?;
        let Curve::Nurbs(c) = curve else {
            return Ok(None);
        };
        let k = c.knot_vector();
        let (Ok(first), Ok(last)) = (k.span(lo, Approach::Above), k.span(hi, Approach::Below))
        else {
            return Ok(None);
        };
        budget.charge(1 + last.saturating_sub(first) as u64)?;
        Ok(Some(curve.enclose_over(lo, hi)))
    };
    let Some(left) = read(a, u, m)? else {
        return Ok(false);
    };
    let Some(right) = read(a, m, v)? else {
        return Ok(false);
    };
    for (lo, hi) in [(s, n), (n, t)] {
        let Some(q) = read(b, lo, hi)? else {
            return Ok(false);
        };
        for p in [&left, &right] {
            let d2 = (p.x - q.x).square() + (p.y - q.y).square() + (p.z - q.z).square();
            if !d2.lo.is_finite() || d2.lo <= limit {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

#[test]
#[allow(clippy::unwrap_used)]
fn a_long_inconclusive_split_pays_for_every_read_and_obeys_stop() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let n = 256_u32;
    let knots = std::iter::once(0.)
        .chain((0..=n).map(f64::from))
        .chain([f64::from(n)])
        .collect();
    let pts = (0..=n)
        .map(|i| [f64::from(i), f64::from(i % 2), 0.])
        .collect();
    let curve = Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::new(
            KnotVector::new(1, knots).unwrap(),
            pts,
            Some(vec![0.75; 257]),
        )
        .unwrap(),
    ));
    let pair = (&curve, [0., f64::from(n)]);
    let stop = Stop::new();
    let probe = |budget: &mut Budget| halves_apart(pair, pair, 0.1, budget, &stop);
    let mut short = Budget::new(383);
    assert!(matches!(probe(&mut short), Err(InsertError::Exhausted(_))));
    let mut exact = Budget::new(384);
    assert!(!probe(&mut exact).unwrap());
    assert_eq!(exact.used(), 384);
    stop.set();
    let mut empty = Budget::new(0);
    assert!(matches!(probe(&mut empty), Err(InsertError::Stopped)));
    assert_eq!(empty.used(), 0);
}

#[test]
#[allow(clippy::unwrap_used)]
fn curved_boxes_need_all_four_half_pairs_to_be_clear() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let strip = |x: f64, y: f64, slope: f64| {
        let c = NurbsCurve::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            vec![
                [x, y, 0.],
                [1. + x, y + slope + 0.1, 0.],
                [2. + x, y + 2. * slope, 0.],
            ],
            Some(vec![1., 0.75, 1.]),
        )
        .unwrap();
        Curve::Nurbs(std::sync::Arc::new(c))
    };
    let a = strip(0., 0., 1.);
    let clear = |b: &Curve| {
        halves_apart(
            (&a, [0., 1.]),
            (b, [0., 1.]),
            0.4,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    // Overlapping whole boxes, disjoint bands. Moving in, crossing,
    // touching at a single endpoint, and touching at a split point.
    assert!(clear(&strip(-1.5, 1.5, 1.)));
    assert!(!clear(&strip(0., 0.1, 1.)));
    assert!(!clear(&strip(0., 2.4, -1.)));
    assert!(!clear(&strip(0., 4., -1.)));
    assert!(!clear(&strip(0., 2., -1.)));
    assert!(
        !halves_apart(
            (&a, [0., 1.]),
            (&strip(0., 1.5, 1.), [0., 1.]),
            1.5,
            &mut Budget::unlimited(),
            &Stop::new()
        )
        .unwrap()
    );
}

#[test]
#[allow(clippy::unwrap_used)]
fn planar_band_clearance_includes_both_widths_tolerance_and_rounding() {
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Extrusion, Procedural};
    use std::sync::Arc;

    // The first half runs along y = 0 from x = 0 to 1. Its second half bends
    // upwards, far enough for the *whole* box to cover the shorter trim.
    // The closest feet are (0.25, 0) and (0.25, 0.375).
    let long = Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.]).unwrap(),
            vec![[0., 0., 0.], [0.5, 0., 0.], [1.5, 0., 0.], [1e6, 1., 0.]],
            None,
        )
        .unwrap(),
    ));
    let short = Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            vec![[0.25, 0.375, 0.], [0.3125, 0.375, 0.], [0.375, 0.5, 0.]],
            Some(vec![1., 0.75, 1.]),
        )
        .unwrap(),
    ));
    let unit = Extent1d::new(0., 1.).unwrap();
    let wall = |curve| {
        let extrusion = Extrusion::new(curve, unit, Vec3::Z, unit).unwrap();
        Surface::from(Arc::new(Procedural::new(extrusion).unwrap()))
    };
    let (a_wall, b_wall) = (wall(&long), wall(&short));
    let tol = 1e-5;
    let strip = |id: u32, curve, other, width, side| Band {
        edge: EdgeId::from_raw(id),
        ends: [2 * id, 2 * id + 1].map(VertexId::from_raw),
        face: FaceId::from_raw(0),
        other_face: FaceId::from_raw(id + 1),
        curve,
        interval: [0., 1.],
        plane_normal: Vec3::Z,
        other,
        side,
        width,
        offsets: [width; 2],
        tol,
    };
    let a = strip(0, &long, &a_wall, 0.125, Side::Back);
    let clear = |width| {
        apart(
            &a,
            &strip(1, &short, &b_wall, width, Side::Front),
            tol,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    assert!(clear(0.25 - 2. * tol));
    // The whole-pair scale is at least 1e6, so even an extra 1e-10 beyond
    // tolerance is inside the feet's rounding margin.
    assert!(!clear(0.25 - tol - 1e-10));
    assert!(!clear(0.25 - 0.5 * tol));
    assert!(!clear(0.25));
    assert!(!clear(0.25 + tol));
}

/// Whether a witness foot of band `b` is kept (the pin's `kept_witness`): at an end of the
/// edge, only where that end is a fixed cap; inside, only outside every neighbour's strip.
/// A closed edge (a hole's rim) has no end: its vertex is a seam the band runs on through,
/// so a foot there is inside. The pin never meets one, its band refusing a cylinder face (a
/// cone kind, not an extrusion) beside it.
#[allow(clippy::too_many_arguments)]
fn kept_witness(
    body: &Brep,
    b: &Band<'_>,
    foot: Point3,
    normal: Vec3,
    blended: &[EdgeId],
    corners: &[CornerBand],
    witness: &ContactWitness,
) -> bool {
    let [lo, hi] = b.interval;
    let closed = b.ends[0] == b.ends[1];
    for (t, vertex) in [(lo, b.ends[0]), (hi, b.ends[1])] {
        if closed {
            break;
        }
        if foot.distance(b.curve.point(t)) <= b.tol {
            return endpoint_cap(body, b, vertex, normal, blended);
        }
    }
    for neighbour in corners {
        if neighbour.edge == b.edge || !b.ends.iter().any(|v| neighbour.ends.contains(v)) {
            continue;
        }
        let Some(line) = neighbour.line else {
            return false;
        };
        if !family::outside_corner_strip(witness, line) {
            return false;
        }
    }
    true
}

/// The gap between two feet and each band's inward direction there, where the feet face
/// each other square across (the pin's `normal_contact`).
fn normal_contact(
    a: &Band<'_>,
    b: &Band<'_>,
    [foot_a, foot_b]: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Vec3, Vec3)>, InsertError> {
    let between = foot_b - foot_a;
    let gap = between.length();
    if !(gap.is_finite() && gap > 0.0) {
        return Ok(None);
    }
    let (Some(normal_a), Some(normal_b)) = (
        inward(a, foot_a, budget, stop)?,
        inward(b, foot_b, budget, stop)?,
    ) else {
        return Ok(None);
    };
    let direction = between * (1.0 / gap);
    let opposing = direction.dot(normal_a) > 0.0
        && direction.dot(normal_b) < 0.0
        && parallel_error_is_zero(direction.cross(normal_a).length())
        && parallel_error_is_zero(direction.cross(normal_b).length());
    Ok(opposing.then_some((gap, normal_a, normal_b)))
}

/// Whether a gap (its exact square) is under the widths by more than `rounding` (the pin's
/// `gap_proved_under`): `gap^2 - widths^2 < -(2 widths - rounding) rounding`, exactly. A
/// rounding that reaches the widths proves no gap under them.
fn gap_proved_under(gap_squared: &X, exact_widths: &X, widths: f64, rounding: f64) -> bool {
    if rounding.is_nan() || rounding >= widths {
        return false;
    }
    let slack = X::of(2.0 * widths - rounding).mul(&X::of(rounding));
    gap_squared
        .sub(&exact_widths.mul(exact_widths))
        .add(&slack)
        .sign()
        < 0
}

/// Whether all four offsets of two bands are the first one's, to `EFF_ZERO` of it (the
/// pin's `equal`): such bands name their scale with no margin.
fn equal_offsets(a: &Band<'_>, b: &Band<'_>) -> Option<f64> {
    let rho = a.offsets.first()?.abs();
    a.offsets
        .iter()
        .chain(&b.offsets)
        .all(|o| (o.abs() - rho).abs() <= EFF_ZERO * (1.0 + rho))
        .then_some(rho)
}

/// The scale a contact names: `exact` where the offsets are equal and the call does not
/// scale (`as_scale`), else the gap less the margin over the widths, less a rounding.
fn named_scale(
    a: &Band<'_>,
    b: &Band<'_>,
    exact: f64,
    gap: f64,
    widths: f64,
    tol: f64,
    as_scale: bool,
) -> f64 {
    if !as_scale && equal_offsets(a, b).is_some() {
        exact
    } else {
        ((gap - FIT_MARGIN * tol) / widths).max(0.0) * (1.0 - gamma(SCALE_ROUNDING))
    }
}

/// The closest feet of two bands (the pin's `closest_feet`). On parallel lines every pair
/// square across is closest, and the pair is one whose witnesses are kept clear of their
/// neighbours ([`family::feet`]). Otherwise it is the pin's global curve solve
/// ([`curve_feet`]).
#[allow(clippy::too_many_arguments)]
fn closest_feet(
    body: &Brep,
    a: &Band<'_>,
    b: &Band<'_>,
    tol: f64,
    blended: &[EdgeId],
    corners: &[CornerBand],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point3; 2]>, InsertError> {
    if let (Some(la), Some(lb)) = (line_of(a.curve), line_of(b.curve)) {
        let parallel = family::cross(&family::vector(la.1), &family::vector(lb.1));
        if parallel.iter().all(|c| c.sign() == 0) {
            return family::feet(body, a, b, [la, lb], blended, corners, budget, stop);
        }
    }
    curve_feet(a, b, tol, budget, stop)
}

/// The nearest points of two band curves over their edges' intervals (the pin's
/// `global_curve_solve` with `Minimize`, its one answer), as the common normal
/// ([`scx_curve::PairEquations::Normal`]) nearest apart, its feet exact: a proved one is
/// polished, and the other foot of a stretch (concentric circles, where every pair square
/// across is nearest) is the foot on the other curve of the first's point at the stretch's
/// middle. `None` where there is no common normal, or where a pair with a point at an end
/// of either interval is nearer by more than `tol` (the nearest pair is then not square
/// across, which [`normal_contact`] refuses as the pin's does).
fn curve_feet(
    a: &Band<'_>,
    b: &Band<'_>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point3; 2]>, InsertError> {
    use scx_curve::{CurveError, PairEquations, PropertyError, Seen};
    use scx_num::extent1d::Extent1d;
    let property = |e: PropertyError| match e {
        PropertyError::Exhausted(x) => Err(InsertError::Exhausted(x)),
        PropertyError::Stopped => Err(InsertError::Stopped),
        _ => Ok(None),
    };
    let curve = |e: CurveError| match e {
        CurveError::Exhausted(x) => Err(InsertError::Exhausted(x)),
        CurveError::Stopped => Err(InsertError::Stopped),
        _ => Ok(None),
    };
    let (Some(over_a), Some(over_b)) = (
        Extent1d::spanning(a.interval[0], a.interval[1]),
        Extent1d::spanning(b.interval[0], b.interval[1]),
    ) else {
        return Ok(None);
    };
    // concentric circles in parallel planes (a tube's two rims): every pair square across is
    // a common normal, all equally far apart, so the middle of `a`'s interval and its foot on
    // `b` are the stretch's answer in closed form; the curve solve finds the same stretch
    // at far greater cost
    if let (Curve::Circle(ca), Curve::Circle(cb)) = (a.curve, b.curve)
        && ca.frame().origin().distance(cb.frame().origin()) <= tol
        && parallel_error_is_zero(
            ca.frame()
                .z()
                .as_vec()
                .cross(cb.frame().z().as_vec())
                .length(),
        )
    {
        let p = a.curve.point(over_a.mid());
        match b.curve.invert_within(p, Some(&over_b), budget, stop) {
            Ok(scx_curve::Inversion::Inside(f)) => {
                return ends_nearer(
                    a,
                    b,
                    [over_a, over_b],
                    (f.point - p).length(),
                    tol,
                    budget,
                    stop,
                )
                .map(|nearer| (!nearer).then_some([p, f.point]));
            }
            Ok(scx_curve::Inversion::Outside(_)) => {}
            Err(e) => return curve(e),
        }
    }
    let zeros = match a.curve.pair_zeros(
        over_a,
        b.curve,
        over_b,
        PairEquations::Normal(Seen::Whole),
        tol,
        budget,
        stop,
    ) {
        Ok(z) => z,
        Err(e) => return property(e),
    };
    let mut best: Option<(f64, [Point3; 2])> = None;
    for z in zeros {
        let feet = match z.to {
            None => {
                let at = match proved_again(a, b, z, tol, budget, stop) {
                    Ok(at) => at,
                    Err(e) => return property(e),
                };
                [a.curve.point(at[0]), b.curve.point(at[1])]
            }
            Some(to) => {
                let p = a.curve.point(0.5 * (z.at[0] + to[0]));
                match b.curve.invert_within(p, Some(&over_b), budget, stop) {
                    Ok(scx_curve::Inversion::Inside(f)) => [p, f.point],
                    Ok(scx_curve::Inversion::Outside(_)) => continue,
                    Err(e) => return curve(e),
                }
            }
        };
        let d = (feet[1] - feet[0]).length();
        if best.is_none_or(|(l, _)| d < l) {
            best = Some((d, feet));
        }
    }
    let Some((least, feet)) = best else {
        return Ok(None);
    };
    let nearer = ends_nearer(a, b, [over_a, over_b], least, tol, budget, stop)?;
    Ok((!nearer).then_some(feet))
}

/// Whether a pair with a point at an end of either band's interval (`over`, `a`'s then
/// `b`'s), each at its nearest on the other band, is nearer than `least` by more than `tol`.
fn ends_nearer(
    a: &Band<'_>,
    b: &Band<'_>,
    over: [scx_num::extent1d::Extent1d; 2],
    least: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    use scx_curve::CurveError;
    let [over_a, over_b] = over;
    for (from, to, over) in [(a, b, over_b), (b, a, over_a)] {
        for t in from.interval {
            let p = from.curve.point(t);
            let foot = match to.curve.invert_within(p, Some(&over), budget, stop) {
                Ok(i) => *i.foot(),
                Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                // a foot not found names no nearer end
                Err(_) => return Ok(true),
            };
            if foot.distance < least - tol {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The parameters of common normal `z`, proved and polished where it was not: a common
/// normal at the seam of a closed edge (a circle's parameter 0) lies on the edge of the
/// edge's interval, so no pair of ranges within it holds it strictly inside and the search
/// leaves it unproved, its feet as far apart along the curves as the tolerance. Its window
/// widened to three times about its middle is searched again, past the interval on an
/// analytic curve (whose parameters run on round the seam) and within its domain on a NURBS
/// curve; a proved answer there is polished. Otherwise `z`'s own middle.
fn proved_again(
    a: &Band<'_>,
    b: &Band<'_>,
    z: scx_curve::PairZero,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[f64; 2], scx_curve::PropertyError> {
    use scx_curve::{PairEquations, Seen};
    use scx_num::extent1d::Extent1d;
    if z.proved {
        return Ok(z.at);
    }
    let widened = |c: &Curve, w: Extent1d| {
        let span = w.max() - w.min();
        let (mut lo, mut hi) = (w.min() - span, w.max() + span);
        if let Curve::Nurbs(n) = c {
            lo = lo.max(n.domain().min());
            hi = hi.min(n.domain().max());
        }
        Extent1d::spanning(lo, hi)
    };
    let [wa, wb] = z.within;
    let (Some(over_a), Some(over_b)) = (widened(a.curve, wa), widened(b.curve, wb)) else {
        return Ok(z.at);
    };
    let again = a.curve.pair_zeros(
        over_a,
        b.curve,
        over_b,
        PairEquations::Normal(Seen::Whole),
        tol,
        budget,
        stop,
    )?;
    Ok(match again.as_slice() {
        [one] if one.proved && one.to.is_none() => one.at,
        _ => z.at,
    })
}

/// Where the bands of `a` on face `rails[0]` and `b` on face `rails[1]` meet (the pin's
/// `contact`): `None` where they are not two planar bands on one face, do not face each
/// other square across, or a witness is not kept or not on the face. `blended` is every
/// asked edge, `corners` the asked edges other than these two; `as_scale` names every
/// scale with the margin (a call of chamfers with no common offset).
#[allow(clippy::too_many_arguments)]
pub(crate) fn contact(
    body: &Brep,
    a: &Chamfered<'_>,
    b: &Chamfered<'_>,
    rails: [usize; 2],
    blended: &[EdgeId],
    corners: &[CornerBand],
    as_scale: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BandContact>, InsertError> {
    let [ra, rb] = rails;
    let (Some(a), Some(b)) = (band(body, a, ra), band(body, b, rb)) else {
        return Ok(None);
    };
    if a.face != b.face {
        return Ok(None);
    }
    if let (Some(la), Some(lb)) = (line_of(a.curve), line_of(b.curve)) {
        let cross = family::cross(&family::vector(la.1), &family::vector(lb.1));
        if !cross.iter().all(|c| c.sign() == 0) {
            let Some(found) =
                opposing::retained_contact(body, &a, &b, blended, corners, as_scale, budget, stop)?
            else {
                return Ok(None);
            };
            return on_face(body, a.face, found, budget, stop);
        }
    }
    let tol = a.tol.max(b.tol);
    if apart(&a, &b, tol, budget, stop)? {
        return Ok(None);
    }
    let Some(feet) = closest_feet(body, &a, &b, tol, blended, corners, budget, stop)? else {
        return Ok(None);
    };
    let [foot_a, foot_b] = feet;
    let Some((gap, normal_a, normal_b)) = normal_contact(&a, &b, feet, budget, stop)? else {
        return Ok(None);
    };
    let widths = a.width + b.width;
    if !(widths.is_finite() && widths > 0.0) {
        return Ok(None);
    }
    let scale = gap / widths;
    if !(scale.is_finite() && scale > 0.0) {
        return Ok(None);
    }
    let at = foot_a + (foot_b - foot_a) * (a.width / widths);
    let witness = ContactWitness {
        feet,
        widths: [a.width, b.width],
    };
    if !kept_witness(body, &a, foot_a, normal_a, blended, corners, &witness)
        || !kept_witness(body, &b, foot_b, normal_b, blended, corners, &witness)
    {
        return Ok(None);
    }
    let gap_squared = [
        X::difference(foot_b.x, foot_a.x),
        X::difference(foot_b.y, foot_a.y),
        X::difference(foot_b.z, foot_a.z),
    ]
    .iter()
    .fold(X::default(), |s, d| s.add(&d.mul(d)));
    let exact_widths = X::of(a.width).add(&X::of(b.width));
    // the feet are the model's own points, a few roundings off the designed ones (#20450):
    // the bands overlap only where the gap is under the widths by more than those
    let size = foot_a.max_dimension().max(foot_b.max_dimension()) + widths;
    let rounding = gamma(FEET_ROUNDING) * size;
    let overlapping = gap_proved_under(&gap_squared, &exact_widths, widths, rounding);
    let named = named_scale(&a, &b, scale, gap, widths, tol, as_scale);
    if !named.is_finite() {
        return Ok(None);
    }
    on_face(
        body,
        a.face,
        BandContact {
            scale: named,
            overlapping,
            at,
        },
        budget,
        stop,
    )
}

/// `found` where its point is on `face` (the pin's `sample_off_face` check of the contact).
fn on_face(
    body: &Brep,
    face: FaceId,
    found: BandContact,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BandContact>, InsertError> {
    Ok(face_holds(body, face, found.at, budget, stop)?.then_some(found))
}

/// Whether `p` is on `face` ([`scx_bodyq::face_contains`]; the pin's `sample_off_face`,
/// negated).
///
/// # Errors
///
/// A stop and a spent budget as themselves; any other answer of the query refuses
/// [`InsertError::BandSample`], as the pin propagates the classification's error.
pub(crate) fn face_holds(
    body: &Brep,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    scx_bodyq::face_contains(body, face, p, budget, stop).map_err(|cause| match cause {
        scx_bodyq::BodyqError::Cancelled => InsertError::Stopped,
        scx_bodyq::BodyqError::Exhausted { limit } => {
            InsertError::Exhausted(scx_num::budget::Exhausted { limit })
        }
        cause => InsertError::BandSample { face, cause },
    })
}

/// Exact real algebraic intervals of the parallel family's parameter (the pin's
/// `planar_bands::interval`).
mod interval {
    use super::{FLOOR_STEPS, Ordering, X};

    /// An exact quotient with a positive denominator.
    pub(super) struct Ratio {
        pub(super) numerator: X,
        pub(super) denominator: X,
    }

    /// `numerator / denominator`, its denominator made positive; `None` for a zero one.
    pub(super) fn ratio(numerator: X, denominator: X) -> Option<Ratio> {
        match denominator.sign() {
            1 => Some(Ratio {
                numerator,
                denominator,
            }),
            -1 => Some(Ratio {
                numerator: numerator.neg(),
                denominator: denominator.neg(),
            }),
            _ => None,
        }
    }

    /// The order of two exact quotients, by their cross products.
    pub(super) fn compare_ratios(a: &Ratio, b: &Ratio) -> Ordering {
        a.numerator
            .mul(&b.denominator)
            .sub(&b.numerator.mul(&a.denominator))
            .sign()
            .cmp(&0)
    }

    /// The sign of `a + b sqrt(d)`, the radical eliminated only across opposite signs;
    /// `None` for `d < 0`.
    fn one_radical(a: &X, b: &X, d: &X) -> Option<i32> {
        let (sa, sb, sd) = (a.sign(), b.sign(), d.sign());
        if sd < 0 {
            return None;
        }
        if sb == 0 || sd == 0 {
            return Some(sa);
        }
        if sa == 0 || sa == sb {
            return Some(if sa == 0 { sb } else { sa });
        }
        Some(sa * a.mul(a).sub(&b.mul(b).mul(d)).sign())
    }

    /// The sign of `a + b sqrt(d) + c sqrt(e)`, by at most two squarings.
    fn two_radicals(a: &X, b: &X, d: &X, c: &X, e: &X) -> Option<i32> {
        let sx = one_radical(a, b, d)?;
        let (sc, se) = (c.sign(), e.sign());
        if se < 0 {
            return None;
        }
        if sc == 0 || se == 0 {
            return Some(sx);
        }
        if sx == 0 || sx == sc {
            return Some(if sx == 0 { sc } else { sx });
        }
        let constant = a.mul(a).add(&b.mul(b).mul(d)).sub(&c.mul(c).mul(e));
        let radical = a.mul(b).mul(&X::of(2.0));
        Some(sx * one_radical(&constant, &radical, d)?)
    }

    /// `(a + b sqrt(d)) / q`, with `q > 0` and `d >= 0`.
    #[derive(Clone)]
    struct Root {
        a: X,
        b: X,
        d: X,
        q: X,
    }

    impl Root {
        fn rational(value: f64) -> Self {
            Self {
                a: X::of(value),
                b: X::default(),
                d: X::default(),
                q: X::of(1.0),
            }
        }

        fn compare(&self, other: &Self) -> Option<Ordering> {
            let a = self.a.mul(&other.q).sub(&other.a.mul(&self.q));
            let b = self.b.mul(&other.q);
            let c = other.b.mul(&self.q).neg();
            Some(two_radicals(&a, &b, &self.d, &c, &other.d)?.cmp(&0))
        }

        /// The greatest double not above this root, which lies in `[0, 1]`.
        fn floor_bits(&self) -> Option<u64> {
            let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
            if self.compare(&Self::rational(1.0))? == Ordering::Equal {
                return Some(hi.to_bits());
            }
            if self.compare(&Self::rational(0.0))? == Ordering::Equal {
                return Some(lo.to_bits());
            }
            // bisect the values, not their bits: bits would first probe near 1e-154
            for _ in 0..FLOOR_STEPS {
                let mid = lo + (hi - lo) * 0.5;
                if mid == lo || mid == hi {
                    return Some(lo.to_bits());
                }
                match self.compare(&Self::rational(mid))? {
                    Ordering::Less => hi = mid,
                    Ordering::Equal => return Some(mid.to_bits()),
                    Ordering::Greater => lo = mid,
                }
            }
            None
        }
    }

    /// A double inside an interval, or none.
    enum Inside {
        At(f64),
        Empty,
    }

    struct Interval {
        lo: Root,
        hi: Root,
    }

    impl Interval {
        /// A double inside, by exactly directed rounding of the ends: `Inside::Empty` where
        /// none is, `None` where an end cannot be ordered.
        fn parameter(&self) -> Option<Inside> {
            let lo = self.lo.floor_bits()?.checked_add(1)?;
            let floor_hi = self.hi.floor_bits()?;
            let hi =
                if self.hi.compare(&Root::rational(f64::from_bits(floor_hi)))? == Ordering::Equal {
                    floor_hi.checked_sub(1)?
                } else {
                    floor_hi
                };
            if lo > hi {
                return Some(Inside::Empty);
            }
            let (lower, upper) = (f64::from_bits(lo), f64::from_bits(hi));
            // the rounded middle can reach an end: clamp its bits inside
            let middle = (lower + (upper - lower) * 0.5).to_bits();
            let offset = middle.saturating_sub(lo).min(hi - lo);
            Some(Inside::At(f64::from_bits(lo.checked_add(offset)?)))
        }
    }

    /// A parameter in `(0, 1)` where every quadratic `[c, b, a]` is above zero (each `a` at
    /// least zero), the closed intervals where one is not subtracted (the pin's
    /// `retained_parameter`): the middle where it survives, else a double inside the first
    /// piece left. `None` where nothing is left, or an endpoint cannot be ordered.
    pub(super) fn retained_parameter(polynomials: &[[X; 3]]) -> Option<f64> {
        if polynomials.iter().any(|[_, _, a]| a.sign() < 0) {
            return None;
        }
        let mut kept = vec![Interval {
            lo: Root::rational(0.0),
            hi: Root::rational(1.0),
        }];
        for [c, b, a] in polynomials {
            let blocked = if a.sign() == 0 {
                let sb = b.sign();
                if sb == 0 {
                    if c.sign() <= 0 {
                        return None;
                    }
                    continue;
                }
                let root = Root {
                    a: if sb > 0 { c.neg() } else { c.clone() },
                    b: X::default(),
                    d: X::default(),
                    q: if sb > 0 { b.clone() } else { b.neg() },
                };
                if sb > 0 {
                    Interval {
                        lo: Root::rational(0.0),
                        hi: root,
                    }
                } else {
                    Interval {
                        lo: root,
                        hi: Root::rational(1.0),
                    }
                }
            } else {
                let discriminant = b.mul(b).sub(&a.mul(c).mul(&X::of(4.0)));
                if discriminant.sign() < 0 {
                    continue;
                }
                let q = a.mul(&X::of(2.0));
                Interval {
                    lo: Root {
                        a: b.neg(),
                        b: X::of(-1.0),
                        d: discriminant.clone(),
                        q: q.clone(),
                    },
                    hi: Root {
                        a: b.neg(),
                        b: X::of(1.0),
                        d: discriminant,
                        q,
                    },
                }
            };
            let mut remainder = Vec::new();
            for interval in kept {
                if blocked.lo.compare(&interval.hi)? != Ordering::Less
                    || blocked.hi.compare(&interval.lo)? != Ordering::Greater
                {
                    remainder.push(interval);
                    continue;
                }
                if interval.lo.compare(&blocked.lo)? == Ordering::Less {
                    remainder.push(Interval {
                        lo: interval.lo.clone(),
                        hi: blocked.lo.clone(),
                    });
                }
                if blocked.hi.compare(&interval.hi)? == Ordering::Less {
                    remainder.push(Interval {
                        lo: blocked.hi.clone(),
                        hi: interval.hi,
                    });
                }
            }
            kept = remainder;
            if kept.is_empty() {
                return None;
            }
        }
        let midpoint = Root::rational(0.5);
        for interval in &kept {
            if interval.lo.compare(&midpoint)? == Ordering::Less
                && midpoint.compare(&interval.hi)? == Ordering::Less
            {
                return Some(0.5);
            }
        }
        for interval in &kept {
            if let Inside::At(parameter) = interval.parameter()? {
                return Some(parameter);
            }
        }
        None
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        fn q(c: f64, b: f64, a: f64) -> [X; 3] {
            [X::of(c), X::of(b), X::of(a)]
        }

        /// The middle survives where no polynomial reaches it; a strip over the middle
        /// leaves a double just past its root `0.5 + sqrt(0.01)`; a covering one leaves none.
        #[test]
        fn the_middle_or_a_double_past_the_strip_is_kept() {
            // (t - 0.2)^2 - 0.01 > 0: blocks [0.1, 0.3]
            assert_eq!(retained_parameter(&[q(0.03, -0.4, 1.0)]), Some(0.5));
            // (t - 0.5)^2 - 0.01 > 0: blocks [0.4, 0.6], the first double past 0.4 is kept
            let t = retained_parameter(&[q(0.24, -1.0, 1.0)]).unwrap();
            assert!(t > 0.0 && t < 0.4, "{t}");
            // t^2 - 4 > 0 holds nowhere in (0, 1)
            assert_eq!(retained_parameter(&[q(-4.0, 0.0, 1.0)]), None);
            // a constant above zero blocks nothing; one at zero blocks all
            assert_eq!(retained_parameter(&[q(1.0, 0.0, 0.0)]), Some(0.5));
            assert_eq!(retained_parameter(&[q(0.0, 0.0, 0.0)]), None);
            // linear: 1 - 2t > 0 keeps [0, 0.5)
            let t = retained_parameter(&[q(1.0, -2.0, 0.0)]).unwrap();
            assert!(t > 0.0 && t < 0.5, "{t}");
        }
    }
}

/// The complete family of closest feet of two bands on parallel lines (the pin's
/// `planar_bands::family`): both feet over one positive denominator, moved by one step.
mod family {
    use super::interval::{Ratio, compare_ratios, ratio, retained_parameter};
    use super::{
        Band, Budget, ContactWitness, CornerBand, EdgeId, InsertError, Point3, Stop, Vec3, X,
        endpoint_cap, inward, kept_witness, normal_contact,
    };
    use scx_brep::Brep;

    pub(super) use scx_num::expansion::{
        ExactVec3 as Vector, add3 as plus, cross3 as cross, dot3 as dot, point3 as point,
        scale3 as times, sub3 as minus, vec3 as vector,
    };

    /// `|origin + t step|^2 - bound`, in ascending powers of `t`.
    fn distance_polynomial(origin: &Vector, step: &Vector, bound: &X) -> [X; 3] {
        [
            dot(origin, origin).sub(bound),
            dot(origin, step).mul(&X::of(2.0)),
            dot(step, step),
        ]
    }

    /// Both feet over one positive denominator, moved by one step.
    struct Family {
        p: Vector,
        q: Vector,
        step: Vector,
        denominator: X,
    }

    impl Family {
        /// Where the contact lies inside a neighbour's strip `line` (its origin, direction
        /// and width), as the quadratic that is at most zero there.
        fn strip(
            &self,
            [wa, wb]: [f64; 2],
            (origin, tangent, width): (Point3, Vec3, f64),
        ) -> [X; 3] {
            let total = X::of(wa).add(&X::of(wb));
            let contact = minus(
                &plus(&times(&self.p, &X::of(wb)), &times(&self.q, &X::of(wa))),
                &times(&point(origin), &self.denominator.mul(&total)),
            );
            let tangent = vector(tangent);
            let gap = minus(&self.q, &self.p);
            let bound = dot(&gap, &gap)
                .mul(&X::of(width).mul(&X::of(width)))
                .mul(&dot(&tangent, &tangent));
            distance_polynomial(
                &cross(&contact, &tangent),
                &cross(&times(&self.step, &total), &tangent),
                &bound,
            )
        }

        /// Where `foot` lies within `tolerance` of an open end `endpoint`.
        fn cap(&self, foot: &Vector, endpoint: Point3, tolerance: f64) -> [X; 3] {
            let origin = minus(foot, &times(&point(endpoint), &self.denominator));
            let radius = self.denominator.mul(&X::of(tolerance));
            distance_polynomial(&origin, &self.step, &radius.mul(&radius))
        }

        /// The feet at `t`, each on its own edge's line.
        fn points(
            &self,
            a: &Band<'_>,
            b: &Band<'_>,
            lines: [(Point3, Vec3); 2],
            t: f64,
        ) -> [Point3; 2] {
            let [la, lb] = lines;
            [
                a.curve.point(self.parameter(&self.p, la, t)),
                b.curve.point(self.parameter(&self.q, lb, t)),
            ]
        }

        /// The line's parameter of `foot` moved by `t` steps: its projection on the line.
        fn parameter(&self, foot: &Vector, (origin, direction): (Point3, Vec3), t: f64) -> f64 {
            let position = plus(foot, &times(&self.step, &X::of(t)));
            let direction = vector(direction);
            let displacement = minus(&position, &times(&point(origin), &self.denominator));
            dot(&displacement, &direction)
                .quotient(&self.denominator.mul(&dot(&direction, &direction)))
        }
    }

    /// Whether a witness lies outside a neighbour's strip `line` (the pin's
    /// `outside_corner_strip`): exactly, on its rounded feet.
    pub(super) fn outside_corner_strip(
        witness: &ContactWitness,
        line: (Point3, Vec3, f64),
    ) -> bool {
        let [p, q] = witness.feet;
        let family = Family {
            p: point(p),
            q: point(q),
            step: vector(Vec3::new(0.0, 0.0, 0.0)),
            denominator: X::of(1.0),
        };
        let [constant, _, _] = family.strip(witness.widths, line);
        constant.sign() > 0
    }

    /// The parameter of a foot at `t` on a line: `t` itself.
    fn coordinate(t: f64) -> Option<Ratio> {
        ratio(X::of(t), X::of(1.0))
    }

    /// The kept pair of closest feet of bands on parallel lines `lines` (the pin's
    /// `family::feet`): the family of feet square across over the stretch both edges
    /// cover, less each neighbour's strip and each open end's tolerance, the middle kept
    /// where it survives.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn feet(
        body: &Brep,
        a: &Band<'_>,
        b: &Band<'_>,
        lines: [(Point3, Vec3); 2],
        blended: &[EdgeId],
        corners: &[CornerBand],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Point3; 2]>, InsertError> {
        let [(oa, da), (ob, db)] = lines;
        let (pa, pb, va, vb) = (point(oa), point(ob), vector(da), vector(db));
        let direction_squared = dot(&va, &va);
        let projection = dot(&minus(&pb, &pa), &va);
        let vb_va = dot(&vb, &va);
        let project_b = |t: f64| -> Option<Ratio> {
            let s = coordinate(t)?;
            ratio(
                projection.mul(&s.denominator).add(&vb_va.mul(&s.numerator)),
                direction_squared.mul(&s.denominator),
            )
        };
        let order = |x: Ratio, y: Ratio| {
            if compare_ratios(&x, &y).is_gt() {
                (y, x)
            } else {
                (x, y)
            }
        };
        let (Some(a_lo), Some(a_hi), Some(b_lo), Some(b_hi)) = (
            coordinate(a.interval[0]),
            coordinate(a.interval[1]),
            project_b(b.interval[0]),
            project_b(b.interval[1]),
        ) else {
            return Ok(None);
        };
        let (mut lo, mut hi) = order(a_lo, a_hi);
        let (b_lo, b_hi) = order(b_lo, b_hi);
        if compare_ratios(&b_lo, &lo).is_gt() {
            lo = b_lo;
        }
        if compare_ratios(&b_hi, &hi).is_lt() {
            hi = b_hi;
        }
        if compare_ratios(&lo, &hi).is_gt() {
            return Ok(None);
        }
        // u = (u0 + du t) / K over the overlapping stretch, t in [0, 1]
        let denominator_u = lo.denominator.mul(&hi.denominator);
        let u0 = lo.numerator.mul(&hi.denominator);
        let du = hi.numerator.mul(&lo.denominator).sub(&u0);
        let denominator = direction_squared.mul(&denominator_u);
        let p = plus(
            &times(&pa, &denominator),
            &times(&va, &direction_squared.mul(&u0)),
        );
        let q = plus(
            &times(&pb, &denominator),
            &times(
                &va,
                &direction_squared
                    .mul(&u0)
                    .sub(&denominator_u.mul(&projection)),
            ),
        );
        let family = Family {
            p,
            q,
            step: times(&va, &direction_squared.mul(&du)),
            denominator,
        };
        // straight supports have constant inward normals: their facing is decided once
        let middle = family.points(a, b, lines, 0.5);
        if normal_contact(a, b, middle, budget, stop)?.is_none() {
            return Ok(None);
        }
        if du.sign() == 0 {
            // a single pair: its ends' caps decide it
            let [p, q] = middle;
            let witness = ContactWitness {
                feet: middle,
                widths: [a.width, b.width],
            };
            let (Some(np), Some(nq)) = (inward(a, p, budget, stop)?, inward(b, q, budget, stop)?)
            else {
                return Ok(None);
            };
            if !kept_witness(body, a, p, np, blended, corners, &witness)
                || !kept_witness(body, b, q, nq, blended, corners, &witness)
            {
                return Ok(None);
            }
            return Ok(Some(middle));
        }
        let mut forbidden = Vec::new();
        let ends = [a.ends[0], a.ends[1], b.ends[0], b.ends[1]];
        for corner in corners {
            if corner.edge == a.edge
                || corner.edge == b.edge
                || !ends.iter().any(|v| corner.ends.contains(v))
            {
                continue;
            }
            let Some(line) = corner.line else {
                return Ok(None);
            };
            forbidden.push(family.strip([a.width, b.width], line));
        }
        for (band, foot) in [(a, &family.p), (b, &family.q)] {
            for (t, vertex) in [
                (band.interval[0], band.ends[0]),
                (band.interval[1], band.ends[1]),
            ] {
                let endpoint = band.curve.point(t);
                let Some(normal) = inward(band, endpoint, budget, stop)? else {
                    return Ok(None);
                };
                if !endpoint_cap(body, band, vertex, normal, blended) {
                    forbidden.push(family.cap(foot, endpoint, band.tol));
                }
            }
        }
        let Some(t) = retained_parameter(&forbidden) else {
            return Ok(None);
        };
        Ok(Some(family.points(a, b, lines, t)))
    }
}

/// Two bands on lines that are not parallel and face each other (the pin's
/// `planar_bands::opposing`): they meet along their weighted bisector.
mod opposing {
    use super::{
        Band, BandContact, Budget, CornerBand, CurveSurfaceHit, EFF_ZERO, EdgeId, Extent2d,
        FEET_ROUNDING, FaceId, Frame, InsertError, Plane, Point3, Stop, Surface, Vec3, VertexId,
        face_holds, gamma, intersect_curve, line_of, named_scale, plane_normal, segment_of,
        surface_stop, unit,
    };
    use scx_brep::{Brep, EdgeShape};

    /// An interval of the bisector's parameter, each end open or closed.
    #[derive(Clone, Copy, Debug)]
    pub(super) struct Interval {
        pub(super) lo: f64,
        pub(super) hi: f64,
        pub(super) lo_closed: bool,
        pub(super) hi_closed: bool,
    }

    impl Interval {
        pub(super) const fn all() -> Self {
            Self {
                lo: f64::NEG_INFINITY,
                hi: f64::INFINITY,
                lo_closed: false,
                hi_closed: false,
            }
        }

        fn is_empty(&self) -> bool {
            if self.lo.is_nan() || self.hi.is_nan() {
                return true;
            }
            self.lo > self.hi || (self.lo == self.hi && !(self.lo_closed && self.hi_closed))
        }

        /// With `c0 + c1 u >= 0` (`closed`) or `> 0`.
        pub(super) fn clip_linear(mut self, c0: f64, c1: f64, closed: bool) -> Option<Self> {
            if !(c0.is_finite() && c1.is_finite()) {
                return None;
            }
            if c1 == 0.0 {
                let ok = if closed { c0 >= 0.0 } else { c0 > 0.0 };
                return ok.then_some(self);
            }
            let bound = -c0 / c1;
            if !bound.is_finite() {
                return None;
            }
            if c1 > 0.0 {
                if bound > self.lo {
                    self.lo = bound;
                    self.lo_closed = closed;
                } else if bound == self.lo {
                    self.lo_closed = self.lo_closed && closed;
                }
            } else if bound < self.hi {
                self.hi = bound;
                self.hi_closed = closed;
            } else if bound == self.hi {
                self.hi_closed = self.hi_closed && closed;
            }
            (!self.is_empty()).then_some(self)
        }

        /// The pieces left of `self` past the closed `[cut_lo, cut_hi]`, open at the cut.
        pub(super) fn subtract_closed(self, cut_lo: f64, cut_hi: f64, out: &mut Vec<Self>) {
            if cut_lo > cut_hi
                || cut_hi < self.lo
                || cut_lo > self.hi
                || (cut_lo == self.hi && !self.hi_closed)
                || (cut_hi == self.lo && !self.lo_closed)
            {
                out.push(self);
                return;
            }
            if cut_lo > self.lo {
                let left = Self {
                    lo: self.lo,
                    hi: cut_lo,
                    lo_closed: self.lo_closed,
                    hi_closed: false,
                };
                if !left.is_empty() {
                    out.push(left);
                }
            }
            if cut_hi < self.hi {
                let right = Self {
                    lo: cut_hi,
                    hi: self.hi,
                    lo_closed: false,
                    hi_closed: self.hi_closed,
                };
                if !right.is_empty() {
                    out.push(right);
                }
            }
        }
    }

    /// One end of a straight band: a planar cap (closed) or the edge's open end.
    #[derive(Clone, Copy)]
    pub(super) struct EndBoundary {
        pub(super) origin: Point3,
        /// In the plane, into the band's side of the end.
        pub(super) inward: Vec3,
        /// How far past `origin` along `inward` the open end excludes (0 for a cap).
        pub(super) offset: f64,
        pub(super) edge_tol: f64,
        pub(super) closed: bool,
        /// A convex cap's edge running into the band: its direction and length, past
        /// which a crossing of the cap's line is excluded and not met.
        pub(super) convex_cap: Option<(Vec3, f64)>,
    }

    /// A straight band's line, inward direction and ends (the pin's `PreparedOpposing`).
    #[derive(Clone, Copy)]
    pub(super) struct Prepared {
        pub(super) face: FaceId,
        pub(super) plane_normal: Vec3,
        pub(super) p0: Point3,
        pub(super) p1: Point3,
        pub(super) inward: Vec3,
        pub(super) width: f64,
        pub(super) boundaries: [EndBoundary; 2],
    }

    /// The band's constant inward direction square to its line (the pin's
    /// `straight_inward`): from a planar other face's normal, else read at `mid`.
    fn straight_inward(
        b: &Band<'_>,
        mid: Point3,
        tangent: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec3>, InsertError> {
        let raw = match b.other {
            Surface::Plane(p) => {
                let n = plane_normal(p) * b.side.sign();
                let projected = n - b.plane_normal * n.dot(b.plane_normal);
                if projected.length() <= EFF_ZERO {
                    return Ok(None);
                }
                unit(projected)
            }
            _ => super::inward(b, mid, budget, stop)?,
        };
        let Some(raw) = raw else {
            return Ok(None);
        };
        if raw.dot(tangent).abs() > EFF_ZERO {
            return Ok(None);
        }
        let perp = b.plane_normal.cross(tangent);
        if perp.length() <= EFF_ZERO {
            return Ok(None);
        }
        let Some(u) = unit(perp) else {
            return Ok(None);
        };
        Ok(Some(if u.dot(raw) >= 0.0 { u } else { u * -1.0 }))
    }

    /// Whether some edge at `v` lies on both faces.
    fn faces_share_edge_at_vertex(body: &Brep, v: VertexId, fa: FaceId, fb: FaceId) -> bool {
        body.vertex(v).is_some_and(|x| {
            x.edges().any(|e| {
                let faces = body.edge_faces(e.id());
                faces.contains(&fa) && faces.contains(&fb)
            })
        })
    }

    /// One end of a straight band (the pin's `end_boundary`): a planar end face meeting the
    /// band's face on a straight edge across it closes the end; otherwise the end is open,
    /// its tolerance excluded.
    #[allow(clippy::too_many_arguments)]
    fn end_boundary(
        body: &Brep,
        b: &Band<'_>,
        vertex: VertexId,
        end_pt: Point3,
        other_pt: Point3,
        band_inward: Vec3,
        blended: &[EdgeId],
    ) -> Option<EndBoundary> {
        let edge_tol = b.tol;
        let from_end = unit(other_pt - end_pt)?;
        let open = EndBoundary {
            origin: end_pt,
            inward: from_end,
            offset: edge_tol,
            edge_tol,
            closed: false,
            convex_cap: None,
        };
        let Some(v) = body.vertex(vertex) else {
            return Some(open);
        };
        // a selected adjacent edge places a moving corner, not a fixed cap
        if v.edges()
            .any(|e| e.id() != b.edge && blended.contains(&e.id()))
        {
            return Some(open);
        }
        let on_face: Vec<_> = v
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&e| e != b.edge && body.edge_faces(e).contains(&b.face))
            .collect();
        let [cap_edge] = on_face.as_slice() else {
            return Some(open);
        };
        let Some((p0, p1)) = segment_of(body, *cap_edge) else {
            return Some(open);
        };
        let (near, far) = if p0.distance(end_pt) <= p1.distance(end_pt) {
            (p0, p1)
        } else {
            (p1, p0)
        };
        let cap_vec = far - near;
        let cap_len = cap_vec.length();
        if !(cap_len.is_finite() && cap_len > EFF_ZERO) {
            return Some(open);
        }
        let cap_dir = cap_vec * (1.0 / cap_len);
        let others: Vec<FaceId> = body
            .edge_faces(*cap_edge)
            .into_iter()
            .filter(|&f| f != b.face)
            .collect();
        let [end_face] = others.as_slice() else {
            return Some(open);
        };
        if !matches!(
            body.face(*end_face).map(scx_brep::Face::surface),
            Some(Surface::Plane(_))
        ) {
            return Some(open);
        }
        if !faces_share_edge_at_vertex(body, vertex, b.other_face, *end_face) {
            return Some(open);
        }
        let perp = b.plane_normal.cross(cap_dir);
        if perp.length() <= EFF_ZERO {
            return Some(open);
        }
        let mut cap_inward = unit(perp)?;
        let align = from_end.dot(cap_inward);
        if align.abs() <= EFF_ZERO {
            return Some(open);
        }
        if align < 0.0 {
            cap_inward *= -1.0;
        }
        let convex_cap = (cap_dir.dot(band_inward) > 0.0).then_some((cap_dir, cap_len));
        Some(EndBoundary {
            origin: end_pt,
            inward: cap_inward,
            offset: 0.0,
            edge_tol,
            closed: true,
            convex_cap,
        })
    }

    /// A straight band's bisector data (the pin's `prepare`): `None` where its line leaves
    /// the plane or it has no constant inward direction.
    pub(super) fn prepare(
        body: &Brep,
        b: &Band<'_>,
        blended: &[EdgeId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Prepared>, InsertError> {
        if line_of(b.curve).is_none() {
            return Ok(None);
        }
        let [lo, hi] = b.interval;
        let (p0, p1) = (b.curve.point(lo), b.curve.point(hi));
        let span = p1 - p0;
        let length = span.length();
        if !(length.is_finite() && length > EFF_ZERO) {
            return Ok(None);
        }
        let tangent = span * (1.0 / length);
        if tangent.dot(b.plane_normal).abs() > EFF_ZERO {
            return Ok(None);
        }
        let mid = p0 + span * 0.5;
        let Some(band_inward) = straight_inward(b, mid, tangent, budget, stop)? else {
            return Ok(None);
        };
        let (Some(start), Some(end)) = (
            end_boundary(body, b, b.ends[0], p0, p1, band_inward, blended),
            end_boundary(body, b, b.ends[1], p1, p0, band_inward, blended),
        ) else {
            return Ok(None);
        };
        Ok(Some(Prepared {
            face: b.face,
            plane_normal: b.plane_normal,
            p0,
            p1,
            inward: band_inward,
            width: b.width,
            boundaries: [start, end],
        }))
    }

    /// The weighted bisector of two opposing bands: `x0 + u u_dir`, where the scale is
    /// `s0 + s_slope u` (at least 0 along it), cut to the bands' ends.
    pub(super) struct Bisector {
        pub(super) a0: Point3,
        pub(super) a1: Point3,
        pub(super) b0: Point3,
        pub(super) b1: Point3,
        pub(super) na: Vec3,
        pub(super) nb: Vec3,
        pub(super) x0: Point3,
        pub(super) u_dir: Vec3,
        pub(super) s0: f64,
        pub(super) s_slope: f64,
        pub(super) domain: Interval,
    }

    impl Bisector {
        /// The bisector of `a` and `b` (the pin's `OpposingBisector::from_prepared`):
        /// `None` where they do not face each other or nothing of it is left.
        pub(super) fn from_prepared(a: &Prepared, b: &Prepared) -> Option<Self> {
            if a.face != b.face {
                return None;
            }
            let (na, nb) = (a.inward, b.inward);
            let cos = na.dot(nb);
            if !cos.is_finite() || cos >= 0.0 {
                return None;
            }
            let m = na * b.width - nb * a.width;
            let m_len_sq = m.dot(m);
            let m_len = m_len_sq.sqrt();
            if !(m_len_sq.is_finite() && m_len.is_finite() && m_len > 0.0) {
                return None;
            }
            let mut u_dir = a.plane_normal.cross(m) * (1.0 / m_len);
            let mut s_slope = a.plane_normal.dot(na.cross(nb)) / m_len;
            if !(u_dir.x.is_finite()
                && u_dir.y.is_finite()
                && u_dir.z.is_finite()
                && s_slope.is_finite())
            {
                return None;
            }
            if s_slope < 0.0 {
                u_dir *= -1.0;
                s_slope = -s_slope;
            }
            let mid_a = a.p0 + (a.p1 - a.p0) * 0.5;
            let mid_b = b.p0 + (b.p1 - b.p0) * 0.5;
            let seed = mid_a + (mid_b - mid_a) * 0.5;
            let mut x0 = seed - a.plane_normal * (seed - a.p0).dot(a.plane_normal);
            for _ in 0..2 {
                let residual = b.width * (x0 - a.p0).dot(na) - a.width * (x0 - b.p0).dot(nb);
                x0 -= m * (residual / m_len_sq);
            }
            let da0 = (x0 - a.p0).dot(na);
            let db0 = (x0 - b.p0).dot(nb);
            let s0 = 0.5 * (da0 / a.width + db0 / b.width);
            if !s0.is_finite() {
                return None;
            }
            let [a_start, a_end] = a.boundaries;
            let [b_start, b_end] = b.boundaries;
            let mut domain = Interval::all().clip_linear(s0, s_slope, false)?;
            for bound in [a_start, a_end, b_start, b_end] {
                let c0 = (x0 - bound.origin).dot(bound.inward) - bound.offset;
                let c1 = u_dir.dot(bound.inward);
                // a crossing of a convex cap's line past the cap edge's far end is
                // excluded (open), so points farther from the cap stay kept
                let mut closed = bound.closed;
                if closed
                    && c1 != 0.0
                    && let Some((cap_dir, cap_len)) = bound.convex_cap
                {
                    let u_cap = -c0 / c1;
                    if u_cap.is_finite() {
                        let p_cap = x0 + u_dir * u_cap;
                        if (p_cap - bound.origin).dot(cap_dir) > cap_len + bound.edge_tol {
                            closed = false;
                        }
                    }
                }
                domain = domain.clip_linear(c0, c1, closed)?;
            }
            if !(domain.lo.is_finite() && domain.hi.is_finite()) {
                return None;
            }
            Some(Self {
                a0: a.p0,
                a1: a.p1,
                b0: b.p0,
                b1: b.p1,
                na,
                nb,
                x0,
                u_dir,
                s0,
                s_slope,
                domain,
            })
        }

        pub(super) fn point(&self, u: f64) -> Point3 {
            self.x0 + self.u_dir * u
        }

        /// The scale the bands reach at `u` along it (the pin's `scale_at`).
        pub(super) fn scale_at(&self, u: f64) -> f64 {
            self.s0 + self.s_slope * u
        }
    }

    /// `kept` less the closed strip `|(X(u) - origin) . n_c| <= width_c s(u)` of a
    /// neighbour's band `line` (the pin's `subtract_corner_strip`).
    fn subtract_corner_strip(
        kept: &mut Vec<Interval>,
        bisector: &Bisector,
        plane_normal: Vec3,
        (origin, tangent, width_c): (Point3, Vec3, f64),
    ) {
        let perp = plane_normal.cross(tangent);
        if perp.length() <= EFF_ZERO {
            return;
        }
        let Some(nc) = unit(perp) else {
            return;
        };
        let f0 = (bisector.x0 - origin).dot(nc);
        let f1 = bisector.u_dir.dot(nc);
        let g0 = width_c * bisector.s0;
        let g1 = width_c * bisector.s_slope;
        // -g(u) <= f(u) <= g(u)
        let Some(cut) = Interval::all()
            .clip_linear(f0 + g0, f1 + g1, true)
            .and_then(|iv| iv.clip_linear(g0 - f0, g1 - f1, true))
        else {
            return;
        };
        let mut next = Vec::new();
        for interval in core::mem::take(kept) {
            interval.subtract_closed(cut.lo, cut.hi, &mut next);
        }
        *kept = next;
    }

    /// Where the bisector's line crosses the edges of `face`: the bisector's parameters,
    /// read where the edges meet the plane through the line square to the face. `None`
    /// where an edge's crossings cannot be found.
    fn boundary_cuts(
        body: &Brep,
        face: FaceId,
        bisector: &Bisector,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<f64>>, InsertError> {
        let Some(f) = body.face(face) else {
            return Ok(None);
        };
        let Some(Surface::Plane(own)) = Some(f.surface()) else {
            return Ok(None);
        };
        let n = plane_normal(own);
        let Some(frame) = Frame::new(bisector.x0, n.cross(bisector.u_dir), n) else {
            return Ok(None);
        };
        let cut = Surface::Plane(Plane::new(frame));
        let Some(over) = Extent2d::from_bounds(-reach, -reach, reach, reach) else {
            return Ok(None);
        };
        let mut out = Vec::new();
        for u in f.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let hits = match intersect_curve(
                curve,
                interval,
                &cut,
                &over,
                body.resolution(),
                budget,
                stop,
            ) {
                Ok(h) => h,
                Err(e) => return surface_stop(e).map_or(Ok(None), Err),
            };
            for hit in hits {
                if let CurveSurfaceHit::Point { point, .. } = hit {
                    out.push((point - bisector.x0).dot(bisector.u_dir));
                }
            }
        }
        Ok(Some(out))
    }

    /// The first stretch of the bisector on the face (the pin's
    /// `first_on_face_parameter`): its least parameter, where the scale is least, and a
    /// point of it on the face. `kept` is split where the line crosses the face's edges and
    /// each piece tried at its middle, in order.
    fn first_on_face_parameter(
        body: &Brep,
        face: FaceId,
        bisector: &Bisector,
        kept: &[Interval],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, f64)>, InsertError> {
        let far = kept
            .iter()
            .flat_map(|iv| [bisector.point(iv.lo), bisector.point(iv.hi)])
            .fold(bisector.x0.max_dimension(), |m, p| m.max(p.max_dimension()));
        let reach = 4.0 * far + 1.0;
        let Some(all_cuts) = boundary_cuts(body, face, bisector, reach, budget, stop)? else {
            return Ok(None);
        };
        for &iv in kept {
            if iv.lo == iv.hi {
                if iv.lo_closed
                    && iv.hi_closed
                    && face_holds(body, face, bisector.point(iv.lo), budget, stop)?
                {
                    return Ok(Some((iv.lo, iv.lo)));
                }
                continue;
            }
            let mut cuts: Vec<f64> = all_cuts
                .iter()
                .copied()
                .filter(|&u| u.is_finite() && u > iv.lo && u < iv.hi)
                .collect();
            cuts.sort_by(f64::total_cmp);
            cuts.push(iv.hi);
            let mut sub_lo = iv.lo;
            let mut sub_lo_is_iv_lo = true;
            for sub_hi in cuts {
                if sub_hi <= sub_lo {
                    continue;
                }
                let mid = 0.5 * (sub_lo + sub_hi);
                if face_holds(body, face, bisector.point(mid), budget, stop)? {
                    if bisector.s_slope == 0.0 {
                        return Ok(Some((mid, mid)));
                    }
                    let can_use_sub_lo = !sub_lo_is_iv_lo || iv.lo_closed;
                    let witness = if can_use_sub_lo
                        && face_holds(body, face, bisector.point(sub_lo), budget, stop)?
                    {
                        sub_lo
                    } else {
                        mid
                    };
                    return Ok(Some((sub_lo, witness)));
                }
                sub_lo = sub_hi;
                sub_lo_is_iv_lo = false;
            }
            if iv.hi_closed && face_holds(body, face, bisector.point(iv.hi), budget, stop)? {
                return Ok(Some((iv.hi, iv.hi)));
            }
        }
        Ok(None)
    }

    /// Where two opposing straight bands meet on their face (the pin's
    /// `opposing::retained_contact`), at the point its witness lies at.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn retained_contact(
        body: &Brep,
        a: &Band<'_>,
        b: &Band<'_>,
        blended: &[EdgeId],
        corners: &[CornerBand],
        as_scale: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<BandContact>, InsertError> {
        let (Some(prep_a), Some(prep_b)) = (
            prepare(body, a, blended, budget, stop)?,
            prepare(body, b, blended, budget, stop)?,
        ) else {
            return Ok(None);
        };
        let Some(bisector) = Bisector::from_prepared(&prep_a, &prep_b) else {
            return Ok(None);
        };
        let ends = [a.ends[0], a.ends[1], b.ends[0], b.ends[1]];
        let mut kept = vec![bisector.domain];
        for corner in corners {
            if corner.edge == a.edge
                || corner.edge == b.edge
                || !ends.iter().any(|v| corner.ends.contains(v))
            {
                continue;
            }
            let Some(line) = corner.line else {
                return Ok(None);
            };
            subtract_corner_strip(&mut kept, &bisector, a.plane_normal, line);
            if kept.is_empty() {
                return Ok(None);
            }
        }
        let tol = a.tol.max(b.tol);
        let Some((u_min, u_witness)) =
            first_on_face_parameter(body, a.face, &bisector, &kept, budget, stop)?
        else {
            return Ok(None);
        };
        let at_min = bisector.point(u_min);
        let at = bisector.point(u_witness);
        let da = (at_min - bisector.a0).dot(bisector.na);
        let db = (at_min - bisector.b0).dot(bisector.nb);
        if !(da.is_finite() && db.is_finite() && da > 0.0 && db > 0.0) {
            return Ok(None);
        }
        let widths = a.width + b.width;
        if !(widths.is_finite() && widths > 0.0) {
            return Ok(None);
        }
        let total_gap = da + db;
        let scale = (da / a.width).max(db / b.width);
        if !(scale.is_finite() && scale > 0.0 && total_gap.is_finite()) {
            return Ok(None);
        }
        let coord_scale = at_min
            .max_dimension()
            .max(bisector.a0.max_dimension())
            .max(bisector.a1.max_dimension())
            .max(bisector.b0.max_dimension())
            .max(bisector.b1.max_dimension())
            + widths;
        let rounding = gamma(FEET_ROUNDING) * coord_scale;
        let overlapping =
            rounding.is_finite() && rounding < widths && (widths - total_gap) > rounding;
        let named = named_scale(a, b, scale, total_gap, widths, tol, as_scale);
        if !named.is_finite() {
            return Ok(None);
        }
        Ok(Some(BandContact {
            scale: named,
            overlapping,
            at,
        }))
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        /// Clipping keeps `[0, 10]` closed; taking `[0, 3]` and `[5, 7]` out leaves `(3, 5)`
        /// and `(7, 10]`, open at the cuts.
        #[test]
        fn a_closed_cut_leaves_open_ends() {
            let base = Interval::all()
                .clip_linear(0.0, 1.0, true)
                .and_then(|iv| iv.clip_linear(10.0, -1.0, true))
                .unwrap();
            assert_eq!((base.lo, base.hi), (0.0, 10.0));
            assert!(base.lo_closed && base.hi_closed);
            let mut kept = Vec::new();
            base.subtract_closed(0.0, 3.0, &mut kept);
            let mut split = Vec::new();
            for iv in kept {
                iv.subtract_closed(5.0, 7.0, &mut split);
            }
            let ends: Vec<_> = split
                .iter()
                .map(|iv| (iv.lo, iv.hi, iv.lo_closed, iv.hi_closed))
                .collect();
            assert_eq!(ends, [(3.0, 5.0, false, false), (7.0, 10.0, false, true)]);
        }

        /// Open and closed bounds that touch leave nothing, and two closed ones leave the
        /// point, which a closed cut of it takes.
        #[test]
        fn touching_bounds_leave_a_point_only_when_closed() {
            assert!(
                Interval::all()
                    .clip_linear(0.0, 1.0, false)
                    .and_then(|iv| iv.clip_linear(0.0, -1.0, true))
                    .is_none()
            );
            let single = Interval::all()
                .clip_linear(0.0, 1.0, true)
                .and_then(|iv| iv.clip_linear(0.0, -1.0, true))
                .unwrap();
            assert_eq!((single.lo, single.hi), (0.0, 0.0));
            let mut out = Vec::new();
            single.subtract_closed(0.0, 0.0, &mut out);
            assert!(out.is_empty());
        }

        fn end(origin: Point3, inward: Vec3, convex_cap: Option<(Vec3, f64)>) -> EndBoundary {
            EndBoundary {
                origin,
                inward,
                offset: 0.0,
                edge_tol: 1e-5,
                closed: true,
                convex_cap,
            }
        }

        /// A bisector crossing a short convex cap's line past its end (`y ~ 1 > 0.25`)
        /// keeps the open interior: its lower end turns open, the rest stays.
        #[test]
        fn a_crossing_past_a_short_convex_cap_keeps_the_interior() {
            let face = FaceId::from_raw(1);
            let z = Vec3::new(0.0, 0.0, 1.0);
            let x = Vec3::new(1.0, 0.0, 0.0);
            let a = Prepared {
                face,
                plane_normal: z,
                p0: Point3::new(0.0, 0.0, 0.0),
                p1: Point3::new(10.0, 0.0, 0.0),
                inward: Vec3::new(0.0, 1.0, 0.0),
                width: 1.5,
                boundaries: [
                    end(
                        Point3::new(0.0, 0.0, 0.0),
                        x,
                        Some((Vec3::new(0.0, 1.0, 0.0), 0.25)),
                    ),
                    end(Point3::new(10.0, 0.0, 0.0), x * -1.0, None),
                ],
            };
            let eb = unit(Vec3::new(10.0, 0.1, 0.0)).unwrap();
            let b = Prepared {
                face,
                plane_normal: z,
                p0: Point3::new(0.0, 2.0, 0.0),
                p1: Point3::new(10.0, 2.1, 0.0),
                inward: Vec3::new(eb.y, -eb.x, 0.0),
                width: 1.5,
                boundaries: [
                    end(Point3::new(0.0, 2.0, 0.0), x, None),
                    end(Point3::new(10.0, 2.1, 0.0), x * -1.0, None),
                ],
            };
            let bisector = Bisector::from_prepared(&a, &b).unwrap();
            assert!(!bisector.domain.lo_closed);
            assert!(bisector.domain.hi_closed);
            let s_min = bisector.scale_at(bisector.domain.lo);
            assert!(s_min < 1.0, "{s_min}");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `gap < widths - rounding`, for a gap `g` and two widths of 1.
    fn proved(g: f64, rounding: f64) -> bool {
        let squared = X::of(g).mul(&X::of(g));
        let widths = X::of(1.0).add(&X::of(1.0));
        gap_proved_under(&squared, &widths, 2.0, rounding)
    }

    /// Bands overlap where the gap is under their widths by more than the rounding of the
    /// coordinates it was read on (the pin's test): an exact meeting, the 9e-16 shortfall of
    /// #20450 and one of exactly the rounding are no overlap; one past it is. A rounding that
    /// reaches the widths proves none.
    #[test]
    fn a_gap_is_under_the_widths_only_past_its_rounding() {
        let rounding = gamma(32) * 10.0;
        assert!(!proved(2.0, rounding));
        assert!(!proved(1.999_999_999_999_999_1, rounding));
        assert!(!proved(2.0 - rounding, rounding));
        assert!(proved(2.0 - 4.0 * rounding, rounding));
        assert!(proved(1.98, rounding));
        assert!(!proved(2.0, 0.0));
        assert!(proved(1.999_999_999_999_999_1, 0.0));
        for rounding in [2.0, 2.5, 3.0, 5.0, f64::INFINITY, f64::NAN] {
            for g in [1e-9, 0.5, 1.0, 1.9, 2.0, 3.0] {
                assert!(!proved(g, rounding), "{g} {rounding}");
            }
        }
    }
}
