// Written for solidcorex. Apache-2.0.
//! The plane area a solid is swept from: a `CURVE_BOUNDED_SURFACE` or a `FACE_SURFACE` on a
//! `PLANE`, read into the region its curves or edges bound.
//!
//! The curves and edges are made into bounded pieces as the free curves of a set are
//! ([`curves::pieces`]), and `scx-planar` chains the pieces and nests the loops. What a file says
//! of which boundary is the outer one and of the way each runs is not needed for that.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::error::{Counted, EntityCause, InvalidValue, Limit};
use scx_p21::part42::geom::{Axis1, Surface, Swept};
use scx_p21::part42::read::Reader;
use scx_p21::{Exchange, P21Error, Param};
use scx_planar::{CurveRegion, Segment, regions_in_frame, regions_in_frame_paid};

use crate::curves::{self, Bound, MAX_CURVES};
use crate::geom::bounded::Drawn;
use crate::geom::{frame, point, vec};
use crate::import::{AreaFault, BuildError};
use crate::skeleton::{REFS_AT_ONCE, boolean, fail, get, reference, refs_while, wrong};
use crate::units::Resolved;

use super::tree::Count;

/// The most loops an area is read with: they are nested two by two.
pub(crate) const MAX_LOOPS: usize = 2_000;
/// The most bounds an area may list. Far more than [`MAX_LOOPS`], as not every bound is a loop here
/// (a curve of the boundary, one vertex): a face of a body may list more
/// ([`MAX_BOUNDS`](crate::MAX_BOUNDS)), an area gains nothing by it.
const MAX_LISTED: usize = 10_000;

/// The sine of the least angle between a direction and a plane it leads out of.
const ALONG: f64 = 1e-9;

/// The sine of the greatest angle between an axis and the plane it lies in: one of the file's
/// rounded directions. How large the area may be for its angle is [`Area::off_plane`]'s to say.
const LEANING: f64 = 1e-6;

/// How close, relative to it, the distance of a segment's farthest point is told ([`farthest`]).
const CLOSE: f64 = 1e-3;
/// How often a segment is halved for that: a whole circle about the origin needs eight.
const HALVINGS: u32 = 10;

/// An area as the file gives it.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Area {
    /// The `CURVE_BOUNDED_SURFACE` or the face (entity id).
    pub entity: u64,
    /// A frame in whose x, y plane it is read: its plane's own, unless it is turned.
    pub frame: Frame,
    /// What bounds it, in the file's order.
    bounds: Vec<Bound>,
    /// Whether it is only tried: what its curves are followed for is work of the build too
    /// ([`curves::pieces`]), and so are the segments, which the constructors go through again.
    pub priced: bool,
    /// How the axis it is turned about lay to its plane before it was moved there: how far off it
    /// the axis's point was (mm), and the sine of the angle between the two. Both zero for an area
    /// that is not turned.
    off: [f64; 2],
    /// The axis's point as the file has it; the frame's origin is moved into the plane.
    pub axis: Point3,
    /// The directions of the axis and of the plane's normal, as the file has them.
    pub turns: [Vec3; 2],
}

/// How far an area reaches from the axis it is turned about.
#[derive(Clone, Copy, Debug)]
pub(super) struct Reach {
    /// From the axis (mm), at least as far as any point of it.
    pub radius: f64,
    /// From the axis's point (mm), as well, and no more than a thousandth farther than that.
    pub far: f64,
}

/// Goes through all that `#root` is made of, each entity once, and has `each` count the entries of
/// every list before they are looked at: whoever pays for them has paid for a read of the lists and
/// curves, which decodes each of them once, also for one that fails at its last entry. What is
/// wrong with an entity, or that it is not there, is the read's to say.
///
/// # Errors
///
/// That of `each`.
pub(crate) fn ahead(
    ex: &Exchange,
    root: u64,
    each: &mut dyn FnMut(usize) -> Result<(), P21Error>,
) -> Result<(), P21Error> {
    let (mut met, mut todo) = (BTreeSet::from([root]), vec![root]);
    while let Some(id) = todo.pop() {
        let Some(e) = ex.get(id) else { continue };
        each(e.records().len())?;
        let mut lists: Vec<&[Param]> = e.records().iter().map(|r| &r.params[..]).collect();
        while let Some(list) = lists.pop() {
            for some in list.chunks(REFS_AT_ONCE) {
                each(some.len())?;
                for p in some {
                    match p {
                        Param::Ref(id) if met.insert(*id) => todo.push(*id),
                        Param::List(of) => lists.push(of),
                        Param::Typed { value, .. } => lists.push(std::slice::from_ref(value)),
                        _ => {}
                    }
                }
            }
        }
    }
    Ok(())
}

/// The area `swept`, its plane a frame. Each list that it is read from is counted before that.
///
/// # Errors
///
/// What the data has wrong, at the entity that has it: a surface that is no `PLANE`, no
/// boundary, a composite curve made of itself; and that of `count`.
pub(super) fn read(
    ex: &Exchange,
    swept: Swept,
    reader: &mut Reader,
    count: &mut Count<'_>,
) -> Result<Area, P21Error> {
    let (Swept::Area(id) | Swept::Face(id)) = swept;
    let e = get(ex, id)?;
    let own = |name: &'static str| e.record(name).filter(|_| !e.is_complex());
    let (surface, bounds) = if matches!(swept, Swept::Area(_)) {
        // (name, basis_surface, boundaries, implicit_outer)
        let p =
            own("CURVE_BOUNDED_SURFACE").ok_or_else(|| wrong(e, id, "CURVE_BOUNDED_SURFACE"))?;
        (reference(id, p, 1)?, of_surface(ex, id, p, count)?)
    } else {
        // (name, bounds, face_geometry, same_sense)
        let p = own("FACE_SURFACE").or_else(|| own("ADVANCED_FACE"));
        let p = p.ok_or_else(|| wrong(e, id, "a face with a surface"))?;
        (reference(id, p, 2)?, of_face(ex, id, p, count)?)
    };
    if bounds.is_empty() {
        return Err(fail(id, EntityCause::Invalid(InvalidValue::SolidBoundary)));
    }
    let of = get(ex, surface)?;
    if of.name() != "PLANE" {
        return Err(wrong(of, surface, "PLANE").within(id));
    }
    let plane = reader.surface(surface).map_err(|e| e.within(id))?;
    let Surface::Plane { position } = &*plane else {
        return Err(wrong(of, surface, "PLANE").within(id));
    };
    let frame = frame(position).ok_or_else(|| {
        let why = EntityCause::Invalid(InvalidValue::SolidPlacement);
        fail(surface, why).within(id)
    })?;
    Ok(Area {
        entity: id,
        frame,
        bounds,
        priced: false,
        off: [0.0; 2],
        axis: frame.origin(),
        turns: [Vec3::Z, position.axis.map_or(Vec3::Z, vec)],
    })
}

/// The boundaries of the `CURVE_BOUNDED_SURFACE` `id` of the attributes `p`.
fn of_surface(
    ex: &Exchange,
    id: u64,
    p: &[Param],
    count: &mut Count<'_>,
) -> Result<Vec<Bound>, P21Error> {
    let curves = listed(id, p, 2, count)?;
    let mut outer = 0;
    for &id in &curves {
        count.go_on()?;
        outer += usize::from(ex.get(id).is_some_and(|e| e.has("OUTER_BOUNDARY_CURVE")));
    }
    // A plane has no boundary to be the outer one of what lies on it.
    if boolean(id, p, 3)? || outer > 1 {
        return Err(fail(id, EntityCause::Invalid(InvalidValue::SolidBoundary)));
    }
    let mut counted = |id, segments| match segments {
        Some(segments) => count.list(id, segments),
        None => count.go_on(),
    };
    curves::check(ex, &curves, &mut counted).map_err(|e| e.within(id))?;
    let bound = |entity| Bound { entity, up: true };
    Ok(curves.into_iter().map(bound).collect())
}

/// The edges and polygons round the face `id` of the attributes `p`.
fn of_face(
    ex: &Exchange,
    id: u64,
    p: &[Param],
    count: &mut Count<'_>,
) -> Result<Vec<Bound>, P21Error> {
    let mut out = Vec::new();
    for bound in listed(id, p, 1, count)? {
        of_loop(ex, bound, &mut out, count).map_err(|e| e.within(id))?;
    }
    Ok(out)
}

/// Lists in `out` what the loop of the face bound `id` is made of. A loop of one vertex bounds
/// nothing of a plane.
///
/// A face can list one long loop in many bounds, so a loop is counted before it is read: a face of
/// more than [`MAX_CURVES`] in all, which is not built ([`curves::pieces`]), takes no memory for
/// them. Many faces can list it too, which `count` has the limit of.
fn of_loop(
    ex: &Exchange,
    id: u64,
    out: &mut Vec<Bound>,
    count: &mut Count<'_>,
) -> Result<(), P21Error> {
    let e = get(ex, id)?;
    let p = e
        .record("FACE_BOUND")
        .or_else(|| e.record("FACE_OUTER_BOUND"));
    let entity = reference(id, p.ok_or_else(|| wrong(e, id, "a face bound"))?, 1)?;
    let e = get(ex, entity)?;
    if e.has("POLY_LOOP") {
        out.push(Bound { entity, up: true });
        return Ok(());
    }
    if e.has("VERTEX_LOOP") {
        return Ok(());
    }
    let p = e
        .record("EDGE_LOOP")
        .ok_or_else(|| wrong(e, entity, "EDGE_LOOP").within(id))?;
    let own = p.get(1).and_then(Param::as_list).map_or(0, <[_]>::len);
    let all = out.len().saturating_add(own);
    if all > MAX_CURVES {
        return Err(too_many(entity, Counted::Uses, all, MAX_CURVES));
    }
    count.list(entity, own).map_err(|e| e.within(id))?;
    for oriented in refs_while(entity, p, 1, || count.go_on())? {
        count.go_on()?;
        let e = get(ex, oriented)?;
        // (name, edge_start, edge_end, edge_element, orientation)
        let p = e
            .record("ORIENTED_EDGE")
            .or_else(|| e.record("SEAM_EDGE"))
            .ok_or_else(|| wrong(e, oriented, "ORIENTED_EDGE").within(entity))?;
        out.push(Bound {
            entity: reference(oriented, p, 3)?,
            up: boolean(oriented, p, 4)?,
        });
    }
    Ok(())
}

/// The references of the list at `index` of `#id`, of no more than [`MAX_LISTED`].
fn listed(id: u64, p: &[Param], index: usize, count: &mut Count<'_>) -> Result<Vec<u64>, P21Error> {
    let own = p.get(index).and_then(Param::as_list).map_or(0, <[_]>::len);
    if own > MAX_LISTED {
        return Err(too_many(id, Counted::Bounds, own, MAX_LISTED));
    }
    count.list(id, own)?;
    refs_while(id, p, index, || count.go_on())
}

fn too_many(id: u64, what: Counted, count: usize, limit: usize) -> P21Error {
    P21Error::Exhausted(Limit::TooManyItems {
        id,
        what,
        count,
        limit,
    })
}

impl Area {
    /// How far `depth` along `direction` moves the area. `None` where that is along its plane, or
    /// the direction has no length.
    pub(super) fn moved(&self, direction: [f64; 3], depth: f64) -> Option<Vec3> {
        let d = vec(direction).normalized()?;
        (d.dot(self.frame.z().as_vec()).abs() > ALONG).then(|| d.as_vec() * depth)
    }

    /// The area in the frame whose y axis is `axis`, moved into the area's plane: its point no
    /// farther than `near` (mm), and leaning no more than a rounded direction. `None` for one
    /// farther off. How far it was moved all along the area is [`off_plane`](Self::off_plane)'s to
    /// say.
    pub(super) fn about(self, axis: &Axis1, near: f64) -> Option<Self> {
        let n = self.frame.z().as_vec();
        let written = axis.direction.map_or(Vec3::Z, vec);
        let along = written.normalized()?.as_vec();
        let (at, lean) = (point(axis.origin), along.dot(n));
        let off = (at - self.frame.origin()).dot(n);
        // `NaN` is neither.
        if !(lean.abs() <= LEANING && off.abs() <= near) {
            return None;
        }
        let along = along - n * lean;
        let frame = Frame::new(at - n * off, n, along.cross(n))?;
        let off = [off.abs(), lean.abs()];
        Some(Self {
            frame,
            off,
            axis: at,
            turns: [written, self.turns[1]],
            ..self
        })
    }

    /// How far `region`, the area's, reaches from the axis it is turned about, on what is left of
    /// `work`: past any where that is not known.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] past the budget, and [`BuildError::Cancelled`] once `stop` is set.
    pub(super) fn reach(
        region: &CurveRegion,
        stop: &Stop,
        work: &mut Budget,
    ) -> Result<Reach, BuildError> {
        let mut most = Reach {
            radius: 0.0,
            far: 0.0,
        };
        for s in region.region.outer().segments() {
            let radius = s.bounds().map_or(f64::INFINITY, |of| {
                let (a, b) = (of.min(), of.max());
                a.x.abs().max(b.x.abs())
            });
            most.radius = most.radius.max(radius);
            most.far = most.far.max(farthest(s, stop, work)?);
        }
        Ok(most)
    }

    /// How far (mm) the axis was from the area's plane, at most, as far out as the area reaches. No
    /// point of the solid is farther than twice that from where the axis as the file writes it has
    /// it.
    pub(super) fn off_plane(&self, reach: Reach) -> f64 {
        let [off, lean] = self.off;
        // An axis in the plane is in it however far the area reaches.
        if lean > 0.0 {
            off + lean * reach.far
        } else {
            off
        }
    }

    /// The region of the area's plane, on what is left of `work`, and the curves of the file it is
    /// made of.
    ///
    /// # Errors
    ///
    /// The fault of a curve or an edge; [`Limit::TooManyItems`] for more than [`MAX_CURVES`] segments
    /// or [`MAX_LOOPS`] loops of them; or [`BuildError::Area`] where they bound no region or more than
    /// one: an area is connected.
    pub(super) fn region(
        &self,
        ex: &Exchange,
        context: &Resolved,
        cx: &mut Cx<'_>,
        work: &mut Budget,
    ) -> Result<(CurveRegion, Vec<Drawn>), BuildError> {
        let pieces = curves::pieces(ex, context, &self.bounds, self.priced, cx, work)?;
        let zone = cx.doc.resolution().zone().mm();
        // As the regions join them: in whatever order they stand, each from knot to knot. No more
        // loops than those, and one long polyline may stand there many times.
        let mut segments = 0;
        for _ in pieces.iter().flat_map(|d| curves::between_knots(&d.piece)) {
            cx.stop.check().map_err(|_| BuildError::Cancelled)?;
            work.charge(1).map_err(BuildError::Exhausted)?;
            segments += 1;
            if segments > MAX_CURVES {
                let (of, what) = (self.entity, Counted::Curves);
                return Err(too_many(of, what, segments, MAX_CURVES).into());
            }
        }
        if self.priced || segments > MAX_LOOPS {
            let ends = || {
                pieces.iter().map(|d| &d.piece).flat_map(|p| {
                    curves::between_knots(p)
                        .map(|range| [range.min(), range.max()].map(|t| p.curve.point(t)))
                })
            };
            let loops = curves::loops(ends(), zone, cx.stop)?;
            if loops > MAX_LOOPS {
                return Err(too_many(self.entity, Counted::Bounds, loops, MAX_LOOPS).into());
            }
            if self.priced {
                // Each loop is held against each other one, all their segments gone through.
                let pairs = (loops as u64).saturating_mul(segments as u64);
                work.charge(pairs).map_err(BuildError::Exhausted)?;
            }
        }
        let drawn: Vec<(Curve, Extent1d)> = pieces
            .iter()
            .map(|d| (d.piece.curve.clone(), d.piece.range))
            .collect();
        let fault = |cause| BuildError::Area {
            entity: self.entity,
            cause,
        };
        let res = cx.doc.resolution();
        let regions = if self.priced {
            regions_in_frame_paid
        } else {
            regions_in_frame
        };
        let mut found = regions(&drawn, &self.frame, res, work, cx.stop).map_err(|cause| {
            if cause.kind() == ErrorKind::Cancelled {
                return BuildError::Cancelled;
            }
            fault(AreaFault::Curves(cause))
        })?;
        match (found.pop(), found.len()) {
            (Some(region), 0) => {
                let loops = std::iter::once(region.region.outer()).chain(region.region.holes());
                for l in loops.filter(|_| self.priced) {
                    cx.stop.check().map_err(|_| BuildError::Cancelled)?;
                    work.charge(l.segments().len() as u64)
                        .map_err(BuildError::Exhausted)?;
                }
                Ok((region, pieces))
            }
            (_, others) => Err(fault(AreaFault::Parts(others + 1))),
        }
    }
}

/// How far the farthest point of `segment` is from the origin: no less, and more by no more than
/// [`CLOSE`] of it. Past any where that is not known.
///
/// A point is no farther than the box of the part of the segment that it is on, nor than the middle
/// of that part by more than the distance can change along half of it. The parts are halved until
/// one of the two is close to a point that is known. Each part, a line whole, is a unit of `work`.
fn farthest(segment: &Segment, stop: &Stop, work: &mut Budget) -> Result<f64, BuildError> {
    let mut part = || {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        work.charge(1).map_err(BuildError::Exhausted)
    };
    part()?;
    let from_origin = |p: Point2| hypot(p.x, p.y);
    // The ends of a line, whatever is between them.
    let mut known = from_origin(segment.start()).max(from_origin(segment.end()));
    if matches!(segment, Segment::Line { .. }) {
        return Ok(known);
    }
    let (mut most, mut parts) = (known, vec![(0.0, 1.0, 0)]);
    while let Some((from, to, halved)) = parts.pop() {
        part()?;
        let (p, along) = segment.enclose_over(from, to);
        let middle = 0.5 * (from + to);
        let at = from_origin(segment.point_at(middle));
        known = known.max(at);
        // The square of the distance changes by twice this along the parameter.
        let change = (p.x * along.x + p.y * along.y).mag();
        let by_middle = (at * at + (to - from) * change).sqrt();
        let bound = by_middle.min(hypot(p.x.mag(), p.y.mag()));
        if bound.is_nan() {
            return Ok(f64::INFINITY);
        }
        if halved == HALVINGS || bound <= known * (1.0 + CLOSE) {
            most = most.max(bound);
        } else {
            parts.extend([(from, middle, halved + 1), (middle, to, halved + 1)]);
        }
    }
    Ok(most)
}

#[cfg(test)]
mod tests {
    use scx_num::frame::Sense;
    use scx_num::vector2d::UnitVec2;

    use super::*;

    /// What is asked of a curve is work of the build: it ends where the budget does, and once the
    /// caller stops it.
    #[test]
    fn how_far_a_curve_reaches_is_work() {
        let circle = Segment::Circle {
            centre: Point2::new(3.0, 4.0),
            radius: 2.0,
            seam: UnitVec2::X,
            sense: Sense::Forward,
        };
        let line = Segment::Line {
            start: Point2::new(0.0, 1.0),
            end: Point2::new(3.0, 4.0),
        };
        let asked = |of: &Segment, limit| {
            let mut work = Budget::new(limit);
            let far = farthest(of, &Stop::new(), &mut work);
            (far, work.used())
        };
        assert_eq!(asked(&line, u64::MAX), (Ok(5.0), 1));
        let (far, all) = asked(&circle, u64::MAX);
        let far = far.unwrap();
        assert!((7.0..=7.0 * (1.0 + CLOSE)).contains(&far), "{far}");
        assert!(all > 2, "{all}");
        assert_eq!(asked(&circle, all).0, Ok(far));
        for limit in [0, 1, all - 1] {
            let why = asked(&circle, limit).0.unwrap_err();
            assert_eq!(why.kind(), ErrorKind::Exhausted, "{limit}: {why}");
        }
        let stop = Stop::new();
        stop.set();
        for of in [&line, &circle] {
            let far = farthest(of, &stop, &mut Budget::unlimited());
            assert_eq!(far, Err(BuildError::Cancelled));
        }
    }
}
