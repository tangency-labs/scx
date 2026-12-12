// Written for solidcorex. Apache-2.0.
//! A rail that rests on another edge of its face (row PF835): the round is exactly as wide
//! as the face there, so what is left of the face beyond the rail has no width.
//!
//! Which side of the edge such a rail's first foot falls on is rounding. Traced on, it draws
//! a second edge on top of the one it rests on, and the face keeps a strip of no width
//! between the two. So the round is read as off the face ([`TraceError::StartsOutside`]),
//! as it is where the foot falls outside, and the roll-over or the crease trim ends it on
//! the edge.
//!
//! A face that the rail uses up, with nothing left beside it either, is not read so: the
//! blend takes such a face whole. Except where another asked edge of the face meets the
//! rail's own edge at a vertex (row `PF2782`: a block's front edge rounded at the block's
//! height with the upright at its corner): the other round stands on the face too, and their
//! corner, a mitre, has no room on a face of no width (the upright's rail there would have
//! none). The round is read as off the face, as just past that size, so the two build the
//! same body on either side of it (the two single rounds' `A ∩ B`). So too where an asked
//! edge off the face ends at one of the face's far vertices (row `PF3151`: the block's floor
//! front edge at its height with the left face's top edge): that round ends on the face, and
//! its end there has no room either; and where the face's own far edge is asked along the
//! rail's whole length (row `PF3185`: the floor front edge at the height with the top front
//! edge), whose round has no face to stand on. A far edge over only part of the rail (the
//! upper edge of a stepped front) leaves the rest of the face beside it, and does not count.
//! A face that runs on past the rail's ends along the edge is not used up, however narrow
//! across (row `PF989`: an L-shaped face, the wall's front above the base's).
//!
//! A rail that touches a curved edge of its face where the edge bends into the face (row
//! `PF1891`: a fin whose far side is a cylinder, rounded at exactly its thickness) is read
//! the same way: past the touch, where the edge is within the zone of the rail, the face
//! beyond the rail has no width, and elsewhere the rail is off the face. The pin rolls such
//! a rail fully over (`process_full_roll_over`). Only a touch at the first station (the
//! edge's middle) is read here; one elsewhere along the rail is not.
//!
//! Read for a straight edge and its rail on a plane, against the plane's other edges, within
//! the model's zone; a circular rail on a circular edge is not read.

use scx_brep::EdgeShape;
use scx_curve::{Curve, CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::tol::zone_reach_3d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::Tracer;
use crate::TraceError;
use crate::chain::{curve_of, read, tangent};
use crate::flat::line_of;

/// The support (0 or 1) whose rail, through `feet` at the edge's middle, lies within the
/// zone of another sharp straight edge of its face over a length more than the zone, or
/// touches a sharp curved edge of its face bending into the face ([`touches`]).
///
/// The stretch is the part of the rail that the other edge runs beside; past the end of either
/// there is nothing to rest on. Both are straight, so their distance over the stretch is
/// largest at one of its two ends, and the two ends decide it.
pub(super) fn rests(
    tracer: &Tracer<'_>,
    middle: &crate::chain::Reading,
    feet: [Point3; 2],
    rims: &crate::closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, TraceError> {
    let body = tracer.body;
    let zone = body.resolution().zone().mm();
    let (curve, [ta, tb]) = curve_of(body, tracer.edge)?;
    let Some(edge) = body.edge(tracer.edge) else {
        return Ok(None);
    };
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Ok(None);
    };
    let Some((_, d)) = line_of(curve, *interval, tracer.tol) else {
        return Ok(None);
    };
    let [from, to] = [ta, tb].map(|t| (curve.point(t) - middle.p).dot(d));
    for (k, (face, foot)) in tracer.faces.iter().zip(feet).enumerate() {
        let Some(f) = body.face(*face) else {
            continue;
        };
        if tracer.past.get(k) != Some(&false) || !matches!(f.surface(), Surface::Plane(_)) {
            continue;
        }
        // a face that ends at the rail all over, across it and along it, is used up, and the blend takes it whole; its
        // edges are lines, so its vertices bound it (an arc between two of them may not be)
        let over = foot - middle.p;
        let width = over.length();
        let used_up = f.uses().all(|u| {
            body.edge(u.record().edge).is_some_and(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                line_of(curve, *interval, tracer.tol).is_some()
                    && [e.start(), e.end()].iter().all(|v| {
                        let h = (v.point() - middle.p).dot(over);
                        let s = (v.point() - middle.p).dot(d);
                        (-zone * width..=(width + zone) * width).contains(&h)
                            && (from - zone..=to + zone).contains(&s)
                    })
            })
        });
        // row PF2782: another asked edge of the face at one of this edge's vertices; row
        // PF3151: or an asked edge off the face at one of the face's other vertices, whose
        // round ends on the face; row PF3185: or the face's own edge there (its far edge)
        let ends = edge.ends();
        let meets_asked = || {
            f.uses().any(|u| {
                let Some(e) = body.edge(u.record().edge) else {
                    return false;
                };
                e.ends().iter().filter_map(|v| body.vertex(*v)).any(|v| {
                    v.edges().any(|o| {
                        let x = o.id();
                        let at_end = ends.contains(&v.id());
                        let of_face = f.uses().any(|w| w.record().edge == x);
                        // row PF3185: the face's own far edge counts only where it runs the
                        // rail's whole length (its ends, read along the rail, reach both of
                        // the rail's within the zone), so the rail rests on it all along; a
                        // far edge over part of the rail (a stepped face's upper edge) does not
                        let covers = || {
                            let [p, q] =
                                [o.start(), o.end()].map(|w| (w.point() - middle.p).dot(d));
                            p.min(q) <= from.min(to) + zone && p.max(q) >= from.max(to) - zone
                        };
                        // of the face at this edge's vertex, or off the face at another, or
                        // the face's own far edge along the whole rail
                        x != tracer.edge
                            && rims.is_asked(x)
                            && (at_end == of_face || (of_face && !at_end && covers()))
                    })
                })
            })
        };
        if used_up && !meets_asked() {
            continue;
        }
        for u in f.uses() {
            let x = u.record().edge;
            let Some(EdgeShape::Curve { curve, interval }) =
                body.edge(x).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            if x == tracer.edge {
                continue;
            }
            let beside = if line_of(curve, *interval, tracer.tol).is_some() {
                // where the two run side by side, along the rail from its foot
                let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t) - foot);
                let (p, q) = (a.dot(d), b.dot(d));
                let (lo, hi) = (p.min(q).max(from), p.max(q).min(to));
                let off = |s: f64| (a + (b - a) * ((s - p) / (q - p)) - d * s).length();
                hi - lo > zone && off(lo).max(off(hi)) <= zone
            } else {
                touches(
                    curve,
                    *interval,
                    foot,
                    d,
                    middle.p - foot,
                    zone,
                    budget,
                    stop,
                )?
            };
            if !beside {
                continue;
            }
            // the rail is a line at that distance only where the wedge holds along the edge,
            // and across a smooth edge the round rolls on
            let mut holds = !tangent(body, x, tracer.scale, budget, stop)?;
            for t in [ta, tb] {
                budget.charge(1)?;
                let end = read(body, tracer.edge, t, budget, stop)?;
                for (n, m) in end.n.iter().zip(middle.n) {
                    holds &= n.cross(m).length() * (foot - middle.p).length()
                        <= zone * n.length() * m.length();
                }
            }
            if holds {
                return Ok(Some(k));
            }
        }
    }
    Ok(None)
}

/// Row `PF1891`: whether the curved edge `curve` (over `interval`) of a plane face touches
/// the straight rail through `foot` (along the unit `d`, the face lying toward `inward` from
/// it) from the face's side: the edge passes within the zone of the foot at a point inside
/// its interval, square there to the rail within the zone over the round's width, and bends
/// into the face. The rail then lies outside the face but where it is within the zone of
/// the edge, so what is left of the face beyond it has no width: the round is off the face,
/// as for a rail resting on a straight edge, and the roll-over ends it on the edge (the pin
/// reads such a rail as rolling fully over, `process_full_roll_over`). An edge bending
/// away from the face, or not bending (equal curvature, decided by higher terms), is not
/// read so.
#[allow(clippy::too_many_arguments)]
fn touches(
    curve: &Curve,
    interval: Extent1d,
    foot: Point3,
    d: Vec3,
    inward: Vec3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    // the zone as the coincidence rule reads it: the zone and the rounding of the copies
    // past it (`size` the foot's largest coordinate, the touch point being within the zone)
    let size = [foot.x, foot.y, foot.z]
        .iter()
        .fold(0.0_f64, |m, c| m.max(c.abs()))
        + zone;
    let reach = zone_reach_3d(Length::from_mm(zone), size).mm();
    // an edge whose enclosure is farther than that from the foot does not touch it: no
    // inversion asked (most curved edges of the face)
    let b = curve.enclose_over(interval.min(), interval.max());
    let gap = |i: scx_num::interval::Ivl, c: f64| (i.lo - c).max(c - i.hi).max(0.0);
    let (gx, gy, gz) = (gap(b.x, foot.x), gap(b.y, foot.y), gap(b.z, foot.z));
    if !(gx * gx + gy * gy + gz * gz <= reach * reach) {
        return Ok(false);
    }
    let at = match curve.invert_within(foot, Some(&interval), budget, stop) {
        Ok(Inversion::Inside(f)) => f,
        Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(TraceError::Stopped),
        // a foot outside the interval (the nearest point an end: a vertex, not a touch), or
        // a curve that cannot be inverted: not read as a touch, as before row PF1891
        Ok(Inversion::Outside(_)) | Err(_) => return Ok(false),
    };
    if !(at.distance <= reach) {
        return Ok(false);
    }
    let [d1, d2] = curve.jet::<2>(at.at, Approach::Above).d;
    let speed = d1.length();
    let width = inward.length();
    // along the rail within the zone over the round's width
    if !(speed > 0.0 && d1.cross(d).length() * width <= zone * speed) {
        return Ok(false);
    }
    // the edge's curvature toward the face (its normal part, over the speed squared)
    let bend = (d2 - d1 * (d2.dot(d1) / (speed * speed))).dot(inward);
    Ok(bend > 0.0)
}
