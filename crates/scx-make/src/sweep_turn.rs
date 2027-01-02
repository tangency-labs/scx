// Written for solidcorex. Apache-2.0.
//! The whole-body sweep by a turn about an axis (research 75, the `MK8r` write-up).
//!
//! The body must be a stack of extrusions along the axis: every face is a plane parallel or
//! normal to the axis, or a cylinder whose axis is parallel to it. Between two consecutive
//! heights of its vertices the body's section by a plane normal to the axis is then one
//! fixed region `P`, and a turn moves that slab within itself, so the slab sweeps the
//! extrusion of the region `P` sweeps in the plane.
//!
//! In the plane, a turn by `theta` (right-handed, `0 < theta < 2 pi`) about the origin sweeps
//! `P` united with the region `W(c)` of every **leading** piece `c` of `P`'s boundary: the
//! pieces whose outward normal `n` has `n . v > 0` for the velocity `v(p) = (-p_y, p_x)`.
//! The rim, where `n . v = 0`, is the foot of the perpendicular from the origin on a line,
//! and the two points of a circle on the line through the origin and its centre, so every
//! boundary segment splits into at most three pieces of one lean.
//!
//! - **Cover.** A point `R_t p` outside `P`, `p` in `P`, lies past the last angle `s` where
//!   the arc `R_s p` leaves `P`; the arc leaves across a leading piece, and the rest of the
//!   arc is in that piece's `W`.
//! - **`W(c)` is a region.** Its boundary is `c`, the arc of `c`'s end about the origin by
//!   `theta`, `R_theta c` backwards, and the arc of `c`'s start back. It is simple for any
//!   `theta < 2 pi`: a circle about the origin meets the line or circle of `c` at most twice,
//!   crossing it in opposite directions, so a point of a leading piece never turns into
//!   another point of it.
//! - **Whole turn.** A connected region turned once sweeps the annulus between its least
//!   and greatest distance from the origin (a disc when it holds the origin), which is exact
//!   and needs no Boolean.
//!
//! The regions are united by scx-planar's region Boolean, extruded over the slab, and the
//! slabs united by BO12's [`boolean_all`]. A tilted plane or any other surface would sweep
//! surfaces of revolution of skew lines (hyperboloids) or of curves no surface kind holds:
//! such a body goes to the revolved route (`sweep_revolved`), which builds a body of
//! revolution about a parallel line and refuses the rest as
//! [`SweepSolidUnsupported::Turned`](crate::SweepSolidUnsupported::Turned).

use core::f64::consts::TAU;

use scx_boolean::{BooleanOp, boolean_all, section};
use scx_brep::op::Cx;
use scx_brep::{Brep, FaceSide};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Place, Region, RegionBooleanError, RegionOp, Segment};
use scx_surface::{Plane, Surface};

use crate::extrude::{Span, extrude};
use crate::sweep_revolved::Revolved;
use crate::sweep_solid::{
    Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, face_region,
};

/// Two axes closer than this (the sine of the angle between them) are taken as one.
const PARALLEL: f64 = 1e-9;

/// The solid `body` fills as it turns by `angle` radians, right-handed about the line
/// through `origin` along `axis` (the module docs).
pub(crate) fn sweep_turn(
    body: &Brep,
    origin: Point3,
    axis: Vec3,
    angle: f64,
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    let doc = *cx.doc;
    let res = doc.resolution();
    let zone = res.zone().mm();
    let refused = || {
        SweepSolidError::Refused(SweepSolidRefusal::Turn {
            origin: [origin.x, origin.y, origin.z],
            axis: [axis.x, axis.y, axis.z],
            angle,
        })
    };
    if !(origin.is_finite() && axis.is_finite() && angle.is_finite()) || angle == 0.0 {
        return Err(refused());
    }
    // A negative turn is the positive one about the reversed axis.
    let (axis, angle) = if angle < 0.0 {
        (-axis, -angle)
    } else {
        (axis, angle)
    };
    let k = axis.normalized().ok_or_else(refused)?.as_vec();
    let frame = axis_frame(origin, k, Vec3::X).ok_or(SweepSolidError::Defect {
        why: "the axis has no frame",
    })?;
    // Every face parallel or normal to the axis, bounding material on one side.
    let mut reach: f64 = 0.0;
    for face in body.faces() {
        let id = face.id();
        let front = face.shell(FaceSide::Front).region().is_solid();
        let back = face.shell(FaceSide::Back).region().is_solid();
        if front == back {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::NotSolid {
                face: id,
            }));
        }
        let fits = match face.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                n.dot(k).abs() <= PARALLEL || n.cross(k).length() <= PARALLEL
            }
            Surface::Cylinder(c) => {
                let off = c.frame().origin() - origin;
                reach = reach.max(off.cross(k).length() + c.radius().mm());
                c.frame().z().as_vec().cross(k).length() <= PARALLEL
            }
            _ => false,
        };
        if !fits {
            // Not a slab body: a body bounded by planes goes face by face (the pin's prism
            // route), a body of revolution about a parallel line the revolved route, anything
            // else is refused there as `Turned` at this face.
            if crate::sweep_turn_planes::takes(body) {
                return crate::sweep_turn_planes::turn(body, origin, k, angle, id, cx);
            }
            // Curved faces on planes, quadrics and tori that are not one body of revolution:
            // face by face, the pin's prism route with its curved characteristics.
            let of_revolution = crate::sweep_revolved::of_revolution(body, k, zone);
            if crate::sweep_turn_faces::takes(body, of_revolution) {
                return crate::sweep_turn_faces::turn(body, origin, k, angle, id, cx);
            }
            // A body of revolution: one revolve and a band, or, where its section is not one
            // that route sweeps, face by face as the pin builds every turned body.
            return match crate::sweep_revolved::turn(body, origin, k, angle, id, cx)? {
                Revolved::Swept(swept) => Ok(swept),
                Revolved::Declined(_) if crate::sweep_turn_faces::takes_revolution(body) => {
                    crate::sweep_turn_faces::turn(body, origin, k, angle, id, cx)
                }
                Revolved::Declined(why) => Err(SweepSolidError::Unsupported(why)),
            };
        }
    }
    // The heights of the vertices along the axis, one per resolution.
    let mut levels: Vec<f64> = Vec::new();
    for v in body.vertices() {
        let d = v.point() - origin;
        reach = reach.max(d.cross(k).length());
        levels.push(d.dot(k));
    }
    levels.sort_by(f64::total_cmp);
    levels.dedup_by(|b, a| *b - *a <= zone);
    if levels.len() < 2 {
        return Err(SweepSolidError::Defect {
            why: "the body spans no height along the axis",
        });
    }
    // The turn must move some point by more than the resolution; a turn whose gap to a
    // whole one moves none by that much is the whole turn.
    if angle * reach <= zone {
        return Err(refused());
    }
    let whole = (TAU - angle) * reach <= zone;
    let mut slabs: Vec<Brep> = Vec::new();
    for pair in levels.windows(2) {
        let [lo, hi] = *pair else { continue };
        let at = axis_frame(origin + k * (0.5 * (lo + hi)), k, frame.x().as_vec()).ok_or(
            SweepSolidError::Defect {
                why: "a slab's plane has no frame",
            },
        )?;
        let cut = section(body, &Surface::Plane(Plane::new(at)), cx)?;
        let mut regions = Vec::new();
        for face in cut.body.faces() {
            regions.push(face_region(face, &at, res)?);
        }
        if regions.is_empty() {
            return Err(SweepSolidError::Defect {
                why: "a slab's section is empty",
            });
        }
        let swept = if whole {
            annuli(&regions, res)?
        } else {
            turned(&regions, angle, res, cx)?
        };
        for r in &swept {
            let made = extrude(
                r,
                &frame,
                Span::new(Length::from_mm(lo), Length::from_mm(hi)),
                cx,
            )?;
            slabs.push(made.body);
        }
    }
    let pieces = slabs.len();
    let mut it = slabs.into_iter();
    let first = it.next().ok_or(SweepSolidError::Defect {
        why: "no slab was swept",
    })?;
    let rest: Vec<Brep> = it.collect();
    let (body, warnings) = if rest.is_empty() {
        (first, Vec::new())
    } else {
        let refs: Vec<&Brep> = rest.iter().collect();
        let done = boolean_all(&first, &refs, BooleanOp::Union, cx)?;
        (done.body, done.report.warnings)
    };
    Ok(Swept {
        body,
        route: Route::Turn { whole },
        pieces,
        warnings,
    })
}

/// The frame at `origin` whose z is `k`, with its x as near `hint` as the axes allow.
fn axis_frame(origin: Point3, k: Vec3, hint: Vec3) -> Option<Frame> {
    Frame::toward_first(origin, k, &[hint, Vec3::Y, Vec3::Z])
}

/// The regions `regions` sweep turning by `angle` (below a whole turn) about the origin.
///
/// Each region's boundary is first cut at its rim points, so that where a wedge's arc
/// touches the region's boundary tangentially the touch falls on a shared joint.
pub(crate) fn turned(
    regions: &[Region],
    angle: f64,
    res: Resolution,
    cx: &Cx<'_>,
) -> Result<Vec<Region>, SweepSolidError> {
    let zone = res.zone().mm();
    // Where the section comes nearest the axis its trailing side and its turned copy's
    // leading side are `rho (1 - cos gap)` apart (the turned rim line against the rim
    // point): below the resolution the swept region pinches finer than it can hold.
    let mut near = f64::INFINITY;
    for r in regions {
        for lp in core::iter::once(r.outer()).chain(r.holes()) {
            for seg in lp.segments() {
                near = near.min(radii(seg)?.0);
            }
        }
    }
    if near > zone && near * (1.0 - fmath::cos(TAU - angle)) <= zone {
        return Err(SweepSolidError::Refused(SweepSolidRefusal::Pinch {
            angle,
            at: near,
        }));
    }
    let mut all: Vec<Region> = Vec::new();
    let mut wedges: Vec<Region> = Vec::new();
    for r in regions {
        let mut loops: Vec<Vec<Segment>> = Vec::new();
        for lp in core::iter::once(r.outer()).chain(r.holes()) {
            let mut cut = Vec::new();
            for seg in lp.segments() {
                for (piece, leads) in at_rim(seg, zone)? {
                    if leads {
                        wedges.push(wedge(&piece, angle, res)?);
                    }
                    cut.push(piece);
                }
            }
            loops.push(cut);
        }
        let mut loops = loops.into_iter();
        let outer = loops.next().unwrap_or_default();
        all.push(
            Region::new(outer, loops.collect(), res)
                .map_err(|e| SweepSolidError::Make(e.into()))?,
        );
    }
    all.extend(wedges);
    let refs: Vec<&Region> = all.iter().collect();
    let mut budget = cx.budget();
    let out = scx_planar::boolean(&refs, &[], RegionOp::Union, res, &mut budget, cx.stop)
        .map_err(of_read)?;
    unpinched(out)
}

/// The error of a plane Boolean whose operands were read before as regions without a cubic or a
/// Bézier. One among them is a fault of the sweep, and no limit of it; every other cause is kept.
pub(crate) fn of_read(e: RegionBooleanError) -> SweepSolidError {
    match e {
        RegionBooleanError::GeneralCurve => SweepSolidError::Defect {
            why: "a cubic in a region that was read without one",
        },
        e => SweepSolidError::Planar(e),
    }
}

/// The regions of `pieces`, none of which touches itself at a point: its sweep would touch itself
/// along a curve, and bound no solid.
///
/// # Errors
/// [`SweepSolidError::Planar`] of [`RegionBooleanError::Pinched`].
pub(crate) fn unpinched(
    pieces: Vec<scx_planar::RegionPiece>,
) -> Result<Vec<Region>, SweepSolidError> {
    if pieces.iter().any(|p| !p.region.pinches().is_empty()) {
        return Err(SweepSolidError::Planar(RegionBooleanError::Pinched));
    }
    Ok(pieces.into_iter().map(|p| p.region).collect())
}

/// A circular segment read as its centre, radius, start angle and signed sweep
/// (counter-clockwise positive); `None` for a line.
///
/// # Errors
/// [`SweepSolidUnsupported::Segment`] for a kind other than a line, an arc or a circle.
pub(crate) fn arc_form(seg: &Segment) -> Result<Option<(Point2, f64, f64, f64)>, SweepSolidError> {
    Ok(match *seg {
        Segment::Line { .. } => None,
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let rho = start.distance(centre);
            let a0 = fmath::atan2(start.y - centre.y, start.x - centre.x);
            let a1 = fmath::atan2(end.y - centre.y, end.x - centre.x);
            let ccw = (a1 - a0).rem_euclid(TAU);
            let sweep = match sense {
                Sense::Forward => ccw,
                Sense::Reversed => ccw - TAU,
            };
            Some((centre, rho, a0, sweep))
        }
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => {
            let a0 = if seam == UnitVec2::X {
                0.0
            } else {
                fmath::atan2(seam.y, seam.x)
            };
            Some((centre, radius, a0, TAU * sense.sign()))
        }
        _ => {
            return Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::Segment { kind: seg.kind() },
            ));
        }
    })
}

/// The point at angle `a` on the circle about `c` of radius `rho`.
pub(crate) fn on_circle(c: Point2, rho: f64, a: f64) -> Point2 {
    let (s, co) = fmath::sin_cos(a);
    Point2::new(c.x + rho * co, c.y + rho * s)
}

/// Where the angle `b` falls along an arc from `a0` of signed `sweep`, as a fraction, when
/// it is strictly inside.
pub(crate) fn fraction(a0: f64, sweep: f64, b: f64) -> Option<f64> {
    let along = ((b - a0) * sweep.signum()).rem_euclid(TAU) / sweep.abs();
    (along > 0.0 && along < 1.0).then_some(along)
}

/// `seg` (a boundary segment with the region on its left) cut at its rim points, each
/// piece paired with whether it leads under a counter-clockwise turn about the origin.
fn at_rim(seg: &Segment, zone: f64) -> Result<Vec<(Segment, bool)>, SweepSolidError> {
    // n . v for the outward normal n = (t_y, -t_x) of the tangent t and v = (-p_y, p_x).
    let leads = |t: (f64, f64), p: Point2| -t.0 * p.x - t.1 * p.y > 0.0;
    let mut out = Vec::new();
    match arc_form(seg)? {
        None => {
            let (a, b) = (seg.start(), seg.end());
            let d = (b.x - a.x, b.y - a.y);
            let len = fmath::hypot(d.0, d.1);
            let t = if len > 0.0 {
                (d.0 / len, d.1 / len)
            } else {
                (0.0, 0.0)
            };
            let foot = -(a.x * t.0 + a.y * t.1);
            let mut cuts = vec![a];
            if foot > zone && foot < len - zone {
                cuts.push(Point2::new(a.x + t.0 * foot, a.y + t.1 * foot));
            }
            cuts.push(b);
            for w in cuts.windows(2) {
                if let [p, q] = *w {
                    out.push((Segment::line(p, q), leads(t, p.midpoint(q))));
                }
            }
        }
        Some((c, rho, a0, sweep)) => {
            let off = fmath::hypot(c.x, c.y);
            // A circle about the origin slides along itself.
            if off <= zone {
                out.push((*seg, false));
                return Ok(out);
            }
            let beta = fmath::atan2(c.y, c.x);
            let pi = core::f64::consts::PI;
            // The angles along the circle where it is cut, start and end included.
            let angles: Vec<f64> = if matches!(seg, Segment::Circle { .. }) {
                // A whole circle starts at one rim point and is cut at the other.
                vec![beta, beta + 0.5 * sweep, beta + sweep]
            } else {
                let mut fr: Vec<f64> = [beta, beta + pi]
                    .into_iter()
                    .filter_map(|b| fraction(a0, sweep, b))
                    .filter(|f| {
                        f * sweep.abs() * rho > zone && (1.0 - f) * sweep.abs() * rho > zone
                    })
                    .collect();
                fr.sort_by(f64::total_cmp);
                core::iter::once(a0)
                    .chain(fr.iter().map(|f| a0 + sweep * f))
                    .chain(core::iter::once(a0 + sweep))
                    .collect()
            };
            let sense = if sweep > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let last = angles.len().saturating_sub(1);
            let point = |i: usize, a: f64| match (i, seg) {
                (0, Segment::Arc { start, .. }) => *start,
                (i, Segment::Arc { end, .. }) if i == last => *end,
                _ => on_circle(c, rho, a),
            };
            for (i, w) in angles.windows(2).enumerate() {
                if let [a, b] = *w {
                    let mid = 0.5 * (a + b);
                    let (s, co) = fmath::sin_cos(mid);
                    let t = (-s * sweep.signum(), co * sweep.signum());
                    let piece = Segment::arc(c, point(i, a), point(i + 1, b), sense);
                    out.push((piece, leads(t, on_circle(c, rho, mid))));
                }
            }
        }
    }
    Ok(out)
}

/// `p` turned by `angle` about the origin.
fn rot(p: Point2, angle: f64) -> Point2 {
    let (s, c) = fmath::sin_cos(angle);
    Point2::new(p.x * c - p.y * s, p.x * s + p.y * c)
}

/// The region a leading piece sweeps turning by `angle` about the origin.
fn wedge(piece: &Segment, angle: f64, res: Resolution) -> Result<Region, SweepSolidError> {
    let zone = res.zone().mm();
    let o = Point2::new(0.0, 0.0);
    let (a, b) = (piece.start(), piece.end());
    let moved = match *piece {
        Segment::Line { start, end } => Segment::line(rot(start, angle), rot(end, angle)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(
            rot(centre, angle),
            rot(start, angle),
            rot(end, angle),
            sense,
        ),
        _ => {
            return Err(SweepSolidError::Defect {
                why: "a leading piece is a whole circle",
            });
        }
    };
    let mut segs = vec![*piece];
    if b.distance(o) > zone {
        segs.push(Segment::arc(o, b, rot(b, angle), Sense::Forward));
    }
    segs.push(moved.reversed());
    if a.distance(o) > zone {
        segs.push(Segment::arc(o, rot(a, angle), a, Sense::Reversed));
    }
    Region::new(segs, Vec::new(), res).map_err(|e| SweepSolidError::Make(e.into()))
}

/// The least and greatest distance of `seg`'s points from the origin.
fn radii(seg: &Segment) -> Result<(f64, f64), SweepSolidError> {
    let o = Point2::new(0.0, 0.0);
    let (a, b) = (seg.start(), seg.end());
    let (da, db) = (a.distance(o), b.distance(o));
    Ok(match arc_form(seg)? {
        None => {
            let near = scx_num::line::distance_to_segment_2d(o, a, b);
            (near.min(da).min(db), da.max(db))
        }
        Some((c, rho, a0, sweep)) => {
            let off = fmath::hypot(c.x, c.y);
            let beta = fmath::atan2(c.y, c.x);
            let whole = matches!(seg, Segment::Circle { .. });
            let mut lo = if whole { f64::INFINITY } else { da.min(db) };
            let mut hi = if whole { 0.0 } else { da.max(db) };
            if whole || fraction(a0, sweep, beta).is_some() {
                hi = hi.max(off + rho);
            }
            if whole || fraction(a0, sweep, beta + core::f64::consts::PI).is_some() {
                lo = lo.min((off - rho).abs());
            }
            (lo, hi)
        }
    })
}

/// The annuli (or discs) `regions` sweep in a whole turn about the origin, overlapping ones
/// merged.
fn annuli(regions: &[Region], res: Resolution) -> Result<Vec<Region>, SweepSolidError> {
    let zone = res.zone().mm();
    let o = Point2::new(0.0, 0.0);
    let mut spans: Vec<(f64, f64)> = Vec::new();
    for r in regions {
        let mut hi: f64 = 0.0;
        for seg in r.outer().segments() {
            hi = hi.max(radii(seg)?.1);
        }
        let holds = !matches!(
            r.classify(o).map_err(|e| SweepSolidError::Make(e.into()))?,
            Place::Outside
        );
        let mut lo = f64::INFINITY;
        if holds {
            lo = 0.0;
        } else {
            for lp in core::iter::once(r.outer()).chain(r.holes()) {
                for seg in lp.segments() {
                    lo = lo.min(radii(seg)?.0);
                }
            }
        }
        spans.push((lo, hi));
    }
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut merged: Vec<(f64, f64)> = Vec::new();
    for (lo, hi) in spans {
        match merged.last_mut() {
            Some(last) if lo <= last.1 + zone => last.1 = last.1.max(hi),
            _ => merged.push((lo, hi)),
        }
    }
    merged
        .into_iter()
        .map(|(lo, hi)| {
            let holes = if lo > zone {
                vec![vec![Segment::circle(o, lo, Sense::Reversed)]]
            } else {
                Vec::new()
            };
            Region::new(vec![Segment::circle(o, hi, Sense::Forward)], holes, res)
                .map_err(|e| SweepSolidError::Make(e.into()))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cubic in a region read as lines and arcs is a defect. What a region of those can give is
    /// kept as it is: an outline that touches itself is not supported.
    #[test]
    fn a_cubic_in_a_region_read_without_one_is_a_defect() {
        let e = of_read(RegionBooleanError::GeneralCurve);
        assert!(matches!(e, SweepSolidError::Defect { .. }), "{e:?}");
        for cause in [RegionBooleanError::Undecided, RegionBooleanError::Pinched] {
            assert_eq!(of_read(cause), SweepSolidError::Planar(cause));
        }
    }

    /// PF1260: a section segment the turned route does not read is refused naming its kind,
    /// not as a defect.
    #[test]
    fn arc_form_refuses_a_kind_it_does_not_read_by_name() {
        let p = Point2::new;
        let cubic = Segment::cubic(p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0), p(-1.0, 0.0));
        assert_eq!(
            arc_form(&cubic),
            Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::Segment {
                    kind: scx_planar::SegmentKind::Cubic
                }
            ))
        );
        assert_eq!(arc_form(&Segment::line(p(0.0, 0.0), p(1.0, 0.0))), Ok(None));
    }
}
