// Written for solidcorex. Apache-2.0.
//! The physical split between two pieces of one offset screw flank: the pin's
//! `offset_geometry_creation::thread_separator` (`extend_thread_separator` and the readers it
//! calls, #27927), in scx's shape (row PF4481).
//!
//! A thread flank swept as several screw sweeps of one line, each over its own stretch of
//! turn (SolidCraft's thread cut in half-turn pieces), has an edge between two pieces at a
//! station they share. Offset alike, the two pieces' offsets are one smooth surface there:
//! they touch along the edge and have no transverse section to meet. The pin carries the
//! edge to the fixed meridian of the offset flank at that station
//! ([`scx_surface::meridian_rail`], the pin's `build_meridian_separator`), between the two
//! moved cylinders the edge's ends lie on, and gives it to both faces. So does this: each
//! such edge's rail is given to the replacement ([`separators`]), with its certified bound.
//!
//! **Which edges** (the pin's `extend_thread_separator`). Both faces are asked and read as
//! screw sweeps of one line ([`scx_surface::screw_line`]: the same points, parameters and
//! motion to the reads' rounding, `common`), one's turn ending at the station where the
//! other's begins (`span_station`); the line lies on a cardinal half-plane through the axis;
//! each use's curve runs on the station's turn parameter (`source_uses_station`) and the edge
//! lies in the station's meridian (`edge_is_in_meridian`); each end vertex lies on coaxial
//! cylinders of one radius, every other face there asked (`cylindrical_end`), the two ends'
//! new radii apart. The rail is built on the common screw over each piece's stations (the
//! offsets keep them).
//!
//! Deviations: the pin runs this only when the operation has a certified thread reach
//! (`refines_thread_corners`), which it sets for every local offset that moves a screw-swept
//! line, which is what both faces are here. A rail the pin refuses to build (its
//! `invalid_input`) fails the pin's operation; here the edge is left to the replacement's
//! section, which refuses where the faces touch (the same refusal, by another name). The pin
//! installs the rail with both faces' `uv` trims; here each face's curve is the
//! replacement's of the given rail (`scx_surface::meridian`'s module docs). The pin's faces
//! go on their refined nets (`refined_normal_support`, within half the tolerance), whose
//! bound its rail's budget holds; scx's go on the screw's lift on the source's stations
//! (`crate::meets`), so the rail is built against the screw sweeps, its budget holding their
//! fit to the exact offset, and the nets' own gap from them is added to its record
//! ([`Stored`]). The pieces' coaxial cylinders are read with an eighth of the tolerance
//! across the axis (`coaxial_radius`), the axis being read back from a net.

use core::f64::consts::TAU;
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom, Vertex};
use scx_curve::{Curve, Curve2};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Screw, ScrewLine, Separator, Surface, controls_in_meridian, meridian_rail, screw_line,
};

/// The station two screws share: one's last where the other's first (the pin's
/// `span_station`).
fn span_station(a: &[f64], b: &[f64]) -> Option<f64> {
    match (a.first(), a.last(), b.first(), b.last()) {
        (_, Some(&end), Some(&start), _) if end == start => Some(end),
        (Some(&start), _, _, Some(&end)) if end == start => Some(end),
        _ => None,
    }
}

/// Whether the use's curve runs on the turn parameter `station` within `slack`: every
/// control point of a spline with positive weights, a line's two ends (the pin's
/// `source_uses_station`, which reads the trim's control points; the net's turn parameter is
/// the angle at a station).
fn source_uses_station(geom: &UseGeom, station: f64, slack: f64) -> bool {
    let UseGeom::Pcurve { curve, interval } = geom else {
        return false;
    };
    let near = |u: f64| u.is_finite() && (Ivl::from(u) - Ivl::from(station)).mag() <= slack;
    match curve {
        Curve2::Line(l) => [interval.min(), interval.max()]
            .into_iter()
            .all(|t| near(l.point(t).x)),
        Curve2::Nurbs(n) => {
            n.weights()
                .is_none_or(|w| w.iter().all(|&w| w.is_finite() && w > 0.0))
                && !n.points().is_empty()
                && n.points().iter().all(|p| near(p[0]))
        }
        _ => false,
    }
}

/// Whether the edge lies within `tolerance` of the meridian at `station` (the pin's
/// `edge_is_in_meridian`): a line's ends over the edge's interval, or a spline with positive
/// weights cut to the interval, by its control points ([`controls_in_meridian`]).
fn edge_is_in_meridian(shape: &EdgeShape, frame: [Vec3; 3], station: f64, tolerance: f64) -> bool {
    let EdgeShape::Curve { curve, interval } = shape else {
        return false;
    };
    let points = match curve {
        Curve::Line(l) => vec![l.point(interval.min()), l.point(interval.max())],
        Curve::Nurbs(n) => {
            let inside = interval.intersect(n.domain());
            let Some(c) = inside.and_then(|over| n.trimmed(over).ok()) else {
                return false;
            };
            if !c
                .weights()
                .is_none_or(|w| w.iter().all(|&w| w.is_finite() && w > 0.0))
            {
                return false;
            }
            c.points().iter().map(|p| Point3::from_array(*p)).collect()
        }
        _ => return false,
    };
    controls_in_meridian(&points, frame, station, tolerance)
}

/// The new radius of the coaxial cylinders every face at `vertex` other than the flanks
/// lies on, each asked, where the vertex lies on the old one within half the tolerance (the
/// pin's `cylindrical_end`); `None` otherwise.
fn cylindrical_end(
    vertex: Vertex<'_>,
    flanks: [FaceId; 2],
    new: &BTreeMap<FaceId, &Surface>,
    (origin, axis): (Point3, Vec3),
    tolerance: f64,
) -> Option<Ivl> {
    let mut old_radius: Option<Ivl> = None;
    let mut radius: Option<Ivl> = None;
    let apart = |a: Ivl, b: Ivl| a.hi < b.lo || b.hi < a.lo;
    for edge in vertex.edges() {
        for u in edge.uses() {
            let face = u.face();
            if flanks.contains(&face.id()) {
                continue;
            }
            // every other face there is asked: the pin's `incident.len() != faces.len()`
            let target = new.get(&face.id())?;
            let was = coaxial_radius(face.surface(), origin, axis, tolerance)?;
            if old_radius.is_some_and(|r| apart(r, was)) {
                return None;
            }
            old_radius = Some(old_radius.map_or(was, |r| r.hull(was)));
            let now = coaxial_radius(target, origin, axis, tolerance)?;
            if radius.is_some_and(|r| apart(r, now)) {
                return None;
            }
            radius = Some(radius.map_or(now, |r| r.hull(now)));
        }
    }
    let old_radius = old_radius?;
    let p = vertex.point();
    let mut square = Ivl::from(0.0);
    for ((p, o), k) in [p.x, p.y, p.z]
        .into_iter()
        .zip([origin.x, origin.y, origin.z])
        .zip([axis.x, axis.y, axis.z])
    {
        if k == 0.0 {
            let v = Ivl::from(p) - Ivl::from(o);
            square = square + v * v;
        }
    }
    if (square.sqrt() - old_radius).mag() > tolerance * 0.5 {
        return None;
    }
    radius
}

/// The radius of a cylinder about the cardinal `axis` through `origin`, enclosed (the pin's
/// `coaxial_cylinder_radius`): its axis along `axis` exactly, its centre within an eighth of
/// `tolerance` of the axis line across it, the radius widened by that distance (the pin's
/// `parallel_cylinder_band` with that centre budget; the pin's own call has none, its
/// `origin` exact where scx's is the screw read back from a net, `common`).
fn coaxial_radius(s: &Surface, origin: Point3, axis: Vec3, tolerance: f64) -> Option<Ivl> {
    let Surface::Cylinder(c) = s else {
        return None;
    };
    let f = c.frame();
    let z = f.z().as_vec();
    if z != axis && z != -axis {
        return None;
    }
    let w = f.origin() - origin;
    let shift = (w - axis * w.dot(axis)).length();
    let r = c.radius().mm();
    if !(shift <= tolerance / 8.0 && r > 0.0 && r.is_finite()) {
        return None;
    }
    let shift = Ivl::from(shift).hi;
    Some(Ivl::from(r) + Ivl::new(-shift, shift))
}

/// The two pieces' common screw line (the pin's one affine screw source of both), with the
/// cardinal direction of its half-plane from the axis and how far each piece's surface may
/// stand from the common one's, offsets by `d` included; `None` where they are not one.
///
/// The pin reads each piece's exact source, the same line on the same motion, its axis and
/// half-plane cardinal. scx opens a recorded sweep as its net and reads the definition back
/// ([`scx_surface::as_screw`]), so the two reads, and their axis and half-plane, agree only to
/// rounding. The common line is the first piece's read: its axis set to the nearest cardinal
/// one and its points moved onto the nearest cardinal half-plane; each piece's distance from
/// it is bounded (`moved`: the origin's shift across the axis, the axis's turn over the
/// reach of the turn, the pitch's rise and the points', with the normal's turn times `d` for
/// the offsets) and added to its target's stored bound. A piece past an eighth of the
/// tolerance (the pin's endpoint budget) is not one. The input net's gap from its read sweep
/// is not added: each target is the offset of its piece's read sweep, and that gap stays with
/// the input (`scx_surface::ScrewedOffset::recognised`); the new net's gap from its sweep is
/// the record's ([`Stored::lift`]).
fn common(
    reads: [&ScrewLine; 2],
    turns: [&[f64]; 2],
    d: f64,
    tolerance: f64,
) -> Option<(ScrewLine, Vec3, [f64; 2])> {
    let [a, b] = reads;
    if a.parameters != b.parameters {
        return None;
    }
    let cardinals = [Vec3::X, -Vec3::X, Vec3::Y, -Vec3::Y, Vec3::Z, -Vec3::Z];
    let nearest = |v: Vec3| {
        cardinals
            .into_iter()
            .min_by(|x, y| (v - *x).length().total_cmp(&(v - *y).length()))
    };
    let axis = nearest(a.screw.axis().as_vec())?;
    let origin = a.screw.origin();
    let pitch = a.screw.pitch();
    // the half-plane: the cardinal radial nearest the first point's direction off the axis
    let off = |p: Point3| {
        let w = p - origin;
        w - axis * w.dot(axis)
    };
    let radial = nearest(off(a.points[0]).normalized()?.as_vec())?;
    if axis.dot(radial) != 0.0 {
        return None;
    }
    let normal = axis.cross(radial);
    let onto = |p: Point3| p - normal * (p - origin).dot(normal);
    let points = a.points.map(onto);
    let up = |x: f64| Ivl::from(x).hi;
    let theta = turns
        .iter()
        .flat_map(|t| t.iter())
        .fold(0.0_f64, |m, t| m.max(t.abs()));
    let lambda = (Ivl::from(pitch) / Ivl::new(TAU, TAU)).mag();
    let reach = a
        .points
        .iter()
        .chain(&b.points)
        .map(|p| (*p - origin).length())
        .fold(0.0_f64, f64::max)
        + up(lambda * theta);
    let least = points
        .iter()
        .map(|p| off(*p).length())
        .fold(f64::INFINITY, f64::min);
    if !(least > 0.0 && reach.is_finite()) {
        return None;
    }
    let moved = |x: &ScrewLine| {
        let turn = (x.screw.axis().as_vec() - axis).length();
        // the origin's shift along the axis moves no point of a screw (the turn fixes the
        // axis); only its shift across it counts
        let shift = off(x.screw.origin()).length();
        let rise = (Ivl::from(x.screw.pitch() - pitch) / Ivl::new(TAU, TAU)).mag();
        let ends = x
            .points
            .iter()
            .zip(&points)
            .map(|(p, q)| (*p - *q).length())
            .fold(0.0_f64, f64::max);
        // a point of the sweep moves by the origin's shift, the axis's turn (twice its chord)
        // over its reach from the origin, the rise over the turn and the line's ends; its
        // normal turns by at most the same over the least radius, which the offset's `d`
        // carries
        let place = up(shift + 2.0 * turn * reach + rise * theta + ends);
        let normal = up(2.0 * turn + (shift + rise * theta + ends) / least);
        up(place + d.abs() * normal)
    };
    let moved = [moved(a), moved(b)];
    if !moved.iter().all(|m| m.is_finite() && *m <= tolerance / 8.0) {
        return None;
    }
    let screw = Screw::stationed(
        origin,
        axis.normalized()?,
        pitch,
        None,
        a.screw.stations().to_vec(),
    )
    .ok()?;
    Some((
        ScrewLine {
            points,
            parameters: a.parameters,
            screw,
        },
        radial,
        moved,
    ))
}

/// A new surface's distance from the exact offset of its piece: `fit` in all (the fit's
/// bound), of it `lift` the net's own gap from its screw sweep (the screw's quadratic lift on
/// the source's stations, where the pin's face is its refined net, `refined_normal_support`,
/// within half the tolerance), with the fit's deferred basis where `fit` is its estimate.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Stored {
    pub(crate) fit: f64,
    pub(crate) lift: f64,
    pub(crate) deferred: Option<Basis>,
}

/// The given rails of `body`'s edges between two pieces of one asked screw flank (module
/// docs), with their records: `alongs` each asked face's offset, `new` its new surface,
/// `stored` each new surface's distance from its exact offset ([`Stored`]: the rail is
/// built against the screw sweeps, the nets' gaps added to its record's bound; a deferred
/// fit's record is deferred as the face is), `reach` how far past its source generator each is
/// continued.
pub(crate) fn separators(
    body: &Brep,
    alongs: &BTreeMap<FaceId, f64>,
    new: &BTreeMap<FaceId, &Surface>,
    (stored, reach): (&BTreeMap<FaceId, Stored>, &BTreeMap<FaceId, f64>),
    stop: &Stop,
) -> BTreeMap<EdgeId, (Curve, Arc<Recorded>)> {
    let tolerance = body.resolution().zone().mm();
    let mut out = BTreeMap::new();
    for edge in body.edges() {
        let uses: Vec<_> = edge.uses().collect();
        let [left, right] = uses[..] else {
            continue;
        };
        let flanks = [left.face().id(), right.face().id()];
        let [a, b] = flanks;
        if a == b {
            continue;
        }
        let (Some(&d), Some(&db)) = (alongs.get(&a), alongs.get(&b)) else {
            continue;
        };
        if d != db {
            continue;
        }
        let (Some(old_a), Some(old_b)) = (
            screw_line(left.face().surface()),
            screw_line(right.face().surface()),
        ) else {
            continue;
        };
        let Some(station) = span_station(old_a.screw.stations(), old_b.screw.stations()) else {
            continue;
        };
        let Some((source, radial, moved)) = common(
            [&old_a, &old_b],
            [old_a.screw.stations(), old_b.screw.stations()],
            d,
            tolerance,
        ) else {
            continue;
        };
        let (origin, axis) = (source.screw.origin(), source.screw.axis().as_vec());
        let [p, q] = source.points;
        // a straight radial profile: a rational polar span turns at no more than twice its
        // angular parameter rate here
        let speed =
            2.0 * ((p - origin).length().max((q - origin).length()) + source.screw.pitch().abs());
        let slack = tolerance / (8.0 * speed);
        if !source_uses_station(left.geom(), station, slack)
            || !source_uses_station(right.geom(), station, slack)
            || !edge_is_in_meridian(
                edge.shape(),
                [origin.to_vec(), axis, radial],
                station,
                tolerance * 0.25,
            )
        {
            continue;
        }
        let (Some(start), Some(end)) = (
            cylindrical_end(edge.start(), flanks, new, (origin, axis), tolerance),
            cylindrical_end(edge.end(), flanks, new, (origin, axis), tolerance),
        ) else {
            continue;
        };
        if !(start.hi < end.lo || end.hi < start.lo) {
            continue;
        }
        // the targets: the common motion over each piece's stations, which its offset keeps
        // (`scx_surface::offset_screwed`)
        let target = |l: &ScrewLine| {
            let m = &source.screw;
            Screw::stationed(
                m.origin(),
                m.axis(),
                m.pitch(),
                None,
                l.screw.stations().to_vec(),
            )
            .ok()
        };
        let (Some(ta), Some(tb)) = (target(&old_a), target(&old_b)) else {
            continue;
        };
        let bound = |f: FaceId, moved: f64| {
            stored.get(&f).map_or(f64::INFINITY, |s| {
                (Ivl::from(s.fit) - Ivl::from(s.lift) + Ivl::from(moved)).hi
            })
        };
        let sep = Separator {
            targets: [&ta, &tb],
            stored: [bound(a, moved[0]), bound(b, moved[1])],
            radial,
            station,
            radii: [start, end],
            tolerance: tolerance * 0.5,
            reach: reach
                .get(&a)
                .copied()
                .unwrap_or(0.0)
                .min(reach.get(&b).copied().unwrap_or(0.0)),
        };
        let Ok(Some(rail)) = meridian_rail(&source, d, &sep, stop) else {
            continue;
        };
        // the rail runs from the first radius's root: as the edge runs from its start
        let curve = rail.curve;
        let Some(&first) = curve.points().first() else {
            continue;
        };
        let first = Point3::from_array(first);
        let w = first - origin;
        let at = |r: Ivl| ((w - axis * w.dot(axis)).length() - r.mid()).abs();
        let curve = if at(start) <= at(end) {
            curve
        } else {
            curve.reversed()
        };
        let lift = |f: FaceId| stored.get(&f).map_or(f64::INFINITY, |s| s.lift);
        let total = (Ivl::from(rail.bound)
            + Ivl::from(sep.stored[0].max(sep.stored[1]))
            + Ivl::from(lift(a).max(lift(b))))
        .hi;
        let Some(acc) = Accuracy::new(Length::from_mm(total)) else {
            continue;
        };
        let deferred = [a, b]
            .iter()
            .find_map(|f| stored.get(f).and_then(|s| s.deferred));
        let basis = deferred.unwrap_or_else(|| {
            Basis::Certified(Cert {
                claim: Claim::CurveOnSurfaces,
                bound: Length::from_mm(total),
                method: Method::Interval,
                reads: Reads::NONE,
            })
        });
        let record = Recorded { acc, basis };
        out.insert(edge.id(), (Curve::Nurbs(Arc::new(curve)), Arc::new(record)));
    }
    out
}
