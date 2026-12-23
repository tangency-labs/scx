// Written for solidcorex. Apache-2.0. Ports solidcore's coaxial-cylinder separation in
// `query/contact.rs` (#23563).
//! A cylinder that keeps two bodies' interiors apart: a peg seated flush in its bore.
//!
//! A plane cannot separate a peg from the plate whose bore holds it, but the cylinder of the
//! bore can: the peg lies in `r <= R` about its axis and the plate in `r >= R`. Each
//! cylindrical face of either body names a candidate (its axis, its radius, an origin on the
//! axis at the foot of the face box's centre); one body must lie inside it and the other
//! outside, each face proved on its side by a closed form or by its certified box.
//!
//! "Outside the open cylinder" is proved face by face: the open cylinder `r < R` is connected
//! and unbounded and the body bounded, so a boundary that does not enter it leaves the whole
//! body out of it. A plane square to the axis that the axis pierces (the plate's face round
//! the bore) is out when the axis's point on it is outside the face and every edge keeps at
//! least `R` from the axis: the open disc about that point then holds no point of the face.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `candidate_separating_cylinders`, `CylSpec` (origin, axis, cross-section basis, radius, eps) | [`candidates`], [`Cyl`]: a frame on the axis |
//! | `eps`: `min(1e-11 scale, 1e-7)` plus the origin's rounding | the larger body's coincidence plus rounding: the rule [`super`]'s separating plane keeps (apart to within coincidence) |
//! | `face_nurbs_radial_bounds` over the faces' Bezier pieces | [`piece_radii`]: [`box_radii`] over each knot-span piece's certified box ([`Surface::piece_boxes`]) of a NURBS face, the face's certified box for any other, tried first for every face; where those do not prove a NURBS or procedural face, met with [`patch_radii`], each Bézier patch's certified radial range ([`Surface::radius_range`]), exact to rounding on a rational arc about the axis where a piece's box (the pin's too) reaches the arc's control apex (PF1846) |
//! | `body_inside_cylinder`, `body_outside_cylinder`, by face kind (cylinder, plane; lines and ellipses on a plane's edges; a curve's certified box otherwise) | [`inside`], [`outside`], the same cases; a circle edge as an ellipse of equal radii; a NURBS edge's box met with its spans' certified radial range (PF1846: a rational circle rim is its radius, where the pin's box reaches the arcs' apexes) |
//! | `face_classify_uv(..) == Unknown` for the axis's point on a square plane | not [`face_contains`] (on the face's boundary counts as on it) |
//! | `MAX_SEPARATING_CYLINDERS` | none: one candidate per distinct cylinder, every face read once per candidate |

use scx_brep::{Brep, EdgeShape, Face};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::BodyqError;
use crate::reads::face_contains;

use super::ROUND;

/// A candidate cylinder: a point of its axis, the unit axis, a unit basis of its cross
/// section, its radius.
#[derive(Clone, Copy, Debug)]
pub(super) struct Cyl {
    origin: Point3,
    axis: Vec3,
    u: Vec3,
    v: Vec3,
    radius: f64,
}

impl Cyl {
    fn radial_uv(&self, p: Point3) -> [f64; 2] {
        let d = p - self.origin;
        [d.dot(self.u), d.dot(self.v)]
    }

    fn radial_vec(&self, v: Vec3) -> [f64; 2] {
        [v.dot(self.u), v.dot(self.v)]
    }

    fn radial_dist(&self, p: Point3) -> f64 {
        let [x, y] = self.radial_uv(p);
        fmath::hypot(x, y)
    }
}

/// The finite `[min, max]` distance from the axis of the ellipse `c + cos t a + sin t b`
/// (`a`, `b` its semi-axes), less and plus rounding: the ellipse's radii about its own centre
/// in the cross section, then shifted by the centre's distance.
fn ellipse_radii(cyl: &Cyl, c: Point3, a: Vec3, b: Vec3) -> Option<(f64, f64)> {
    let (a2, b2) = (cyl.radial_vec(a), cyl.radial_vec(b));
    let (lo, hi) = ellipse_2d_radius_bounds(a2, b2);
    let d_c = cyl.radial_dist(c);
    let round = ROUND * (a.length() + b.length() + d_c);
    let near = (lo - d_c).max(d_c - hi) - round;
    let far = d_c + hi + round;
    (near.is_finite() && far.is_finite()).then_some((near, far))
}

/// Exact `[min_r, max_r]` of the 2D ellipse `cos(t) a + sin(t) b` about the origin.
fn ellipse_2d_radius_bounds(a: [f64; 2], b: [f64; 2]) -> (f64, f64) {
    let a2 = a[0] * a[0] + a[1] * a[1];
    let b2 = b[0] * b[0] + b[1] * b[1];
    let dot_ab = a[0] * b[0] + a[1] * b[1];
    let half_sum = 0.5 * (a2 + b2);
    let half_diff = 0.5 * (a2 - b2);
    let swing = fmath::hypot(half_diff, dot_ab);
    (
        (half_sum - swing).max(0.0).sqrt(),
        (half_sum + swing).max(0.0).sqrt(),
    )
}

/// The `[min_r, max_r]` about the axis of the box `bx`, padded by `pad`.
fn box_radii(bx: &Extent3d, pad: f64, cyl: &Cyl) -> Option<(f64, f64)> {
    let (lo, hi) = (bx.min(), bx.max());
    let (mut u_lo, mut u_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut r_max = 0.0_f64;
    for x in [lo.x, hi.x] {
        for y in [lo.y, hi.y] {
            for z in [lo.z, hi.z] {
                let [pu, pv] = cyl.radial_uv(Point3::new(x, y, z));
                u_lo = u_lo.min(pu);
                u_hi = u_hi.max(pu);
                v_lo = v_lo.min(pv);
                v_hi = v_hi.max(pv);
                r_max = r_max.max(fmath::hypot(pu, pv));
            }
        }
    }
    let round = pad + ROUND * (bx.size().length() + (bx.mid() - cyl.origin).length());
    let dx = 0.0_f64.max(u_lo).max(-u_hi);
    let dy = 0.0_f64.max(v_lo).max(-v_hi);
    let r_min = (fmath::hypot(dx, dy) - round).max(0.0);
    let r_max = r_max + round;
    (r_min.is_finite() && r_max.is_finite()).then_some((r_min, r_max))
}

/// The two unit directions square to the unit `axis` and to each other.
fn cross_basis(axis: Vec3) -> Option<(Vec3, Vec3)> {
    let hint = if axis.x.abs() <= axis.y.abs() && axis.x.abs() <= axis.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if axis.y.abs() <= axis.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let u = axis.cross(hint).normalized()?.as_vec();
    let v = axis.cross(u).normalized()?.as_vec();
    Some((u, v))
}

/// The distinct cylinders of the cylindrical faces of `a` and `b`, each with its origin at the
/// foot on its axis of its face box's centre. Two are one where their axes are parallel to
/// rounding and their radii and axes agree within `tol`.
pub(super) fn candidates(a: &Brep, b: &Brep, tol: f64) -> Vec<Cyl> {
    let mut out: Vec<Cyl> = Vec::new();
    for body in [a, b] {
        for face in body.faces() {
            let Surface::Cylinder(c) = face.surface() else {
                continue;
            };
            let frame = c.frame();
            let axis = frame.z().as_vec();
            let radius = c.radius().mm();
            let raw = frame.origin();
            if !(raw.is_finite() && radius.is_finite() && radius > 0.0) {
                continue;
            }
            let origin = face
                .bounding_box()
                .map(|bx| raw + axis * (bx.mid() - raw).dot(axis))
                .filter(|p| p.is_finite())
                .unwrap_or(raw);
            let Some((u, v)) = cross_basis(axis) else {
                continue;
            };
            let cyl = Cyl {
                origin,
                axis,
                u,
                v,
                radius,
            };
            let seen = out.iter().any(|o| {
                o.axis.dot(axis).abs() > 1.0 - 1e-12
                    && (o.radius - radius).abs() <= tol
                    && o.radial_dist(origin) <= tol
            });
            if !seen {
                out.push(cyl);
            }
        }
    }
    out
}

/// A cylindrical face's `[min_r, max_r]` about `cyl`'s axis: its own radius, less and plus
/// the distance of its axis from `cyl`'s over the face's box and the tilt between the axes.
fn cylinder_radii(face: Face<'_>, cyl: &Cyl) -> Option<(f64, f64)> {
    let Surface::Cylinder(c) = face.surface() else {
        return None;
    };
    let frame = c.frame();
    let (orig, axis, r) = (frame.origin(), frame.z().as_vec(), c.radius().mm());
    let bx = face.bounding_box()?;
    let span = bx.size().length();
    let q = orig + axis * (bx.mid() - orig).dot(axis);
    let d_axis = cyl.radial_dist(q);
    let tilt = axis.cross(cyl.axis).length();
    let slack = 0.5 * span * tilt + ROUND * (r + span + d_axis);
    let (lo, hi) = (r - d_axis - slack, r + d_axis + slack);
    (lo.is_finite() && hi.is_finite()).then_some((lo, hi))
}

/// The `[min_r, max_r]` of every edge of a face about `cyl`'s axis: a line's from its ends
/// (its least distance from the axis in the cross section, its most at an end), a circle's or
/// ellipse's in closed form, a NURBS curve's from its certified box met with its spans'
/// certified radial range (`NurbsCurve::radial_sq_range`, PF1846), any other curve's from its
/// certified box. `None` for a face with
/// no edge or an edge none of these reads.
fn edge_radii(face: Face<'_>, cyl: &Cyl) -> Option<(f64, f64)> {
    let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
    let mut any = false;
    for u in face.uses() {
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let (near, far) = match curve {
            Curve::Line(_) => {
                let (pa, pb) = (e.start().point(), e.end().point());
                let (a2, b2) = (cyl.radial_uv(pa), cyl.radial_uv(pb));
                let far = cyl.radial_dist(pa).max(cyl.radial_dist(pb));
                let round = ROUND * (far + (pa - cyl.origin).length() + (pb - cyl.origin).length());
                (origin_to_segment_2d(a2, b2) - round, far + round)
            }
            Curve::Circle(c) => {
                let f = c.frame();
                let r = c.radius().mm();
                ellipse_radii(cyl, f.origin(), f.x().as_vec() * r, f.y().as_vec() * r)?
            }
            Curve::Ellipse(el) => {
                let f = el.frame();
                ellipse_radii(
                    cyl,
                    f.origin(),
                    f.x().as_vec() * el.semi_x().mm(),
                    f.y().as_vec() * el.semi_y().mm(),
                )?
            }
            Curve::Nurbs(n) => {
                let bx = e.bounding_box()?;
                let boxed = box_radii(&bx, 0.0, cyl)?;
                // PF1846: the spans' certified radial range, exact to rounding on a
                // rational arc about the axis, where the box takes in the arc's apex
                let round = ROUND * (bx.size().length() + (bx.mid() - cyl.origin).length());
                let spans = n
                    .radial_sq_range(interval.min(), interval.max(), cyl.origin, cyl.u, cyl.v)
                    .map(scx_num::interval::Ivl::sqrt)
                    .filter(|r| r.is_finite());
                spans.map_or(boxed, |r| {
                    (boxed.0.max(r.lo - round), boxed.1.min(r.hi + round))
                })
            }
            _ => box_radii(&e.bounding_box()?, 0.0, cyl)?,
        };
        if !(near.is_finite() && far.is_finite()) {
            return None;
        }
        lo = lo.min(near);
        hi = hi.max(far);
        any = true;
    }
    any.then_some((lo, hi))
}

/// The least and greatest distance from the line through `o` along the unit `d` of the piece
/// `e` of a NURBS curve, in box `bx`: its spans' certified radial range
/// (`NurbsCurve::radial_sq_range`), less and plus rounding. The range is of the squared
/// distance's own Bernstein coefficients, so a curve that keeps its distance from the line
/// reads as narrow as it is however long the piece, where the piece's box reads its chord's
/// sag (PF6170: the rims of a tube coped round another). `None` for any other piece.
pub(super) fn curve_radii(
    e: &super::Piece<'_>,
    bx: &Extent3d,
    o: Point3,
    d: Vec3,
) -> Option<(f64, f64)> {
    let Some((Curve::Nurbs(n), t0, t1)) = e.span else {
        return None;
    };
    let (u, v) = cross_basis(d)?;
    let r = n.radial_sq_range(t0, t1, o, u, v)?.sqrt();
    let round = ROUND * (bx.size().length() + (bx.mid() - o).length());
    let (lo, hi) = ((r.lo - round).max(0.0), r.hi + round);
    (lo.is_finite() && hi.is_finite()).then_some((lo, hi))
}

/// Least distance from the 2D origin to the segment `a..b`.
fn origin_to_segment_2d(a: [f64; 2], b: [f64; 2]) -> f64 {
    super::planar::segment_distance_2d([0.0, 0.0], a, b)
}

/// A face's `[min_r, max_r]` about `cyl`'s axis from boxes: its certified box's, and for a
/// NURBS face met with the union of its knot-span pieces' over its uv box, each read on its
/// own (the pin's per-piece net boxes). Both hold the face, so their meet does. `None` when
/// no box can be had.
fn piece_radii(face: Face<'_>, cyl: &Cyl) -> Option<(f64, f64)> {
    let whole = face.bounding_box().and_then(|bx| box_radii(&bx, 0.0, cyl));
    let pieces = match face.surface() {
        Surface::Nurbs(_) => face
            .uv_box()
            .and_then(|uv| face.surface().piece_boxes(uv))
            .and_then(|boxes| {
                boxes.iter().try_fold(None, |acc: Option<(f64, f64)>, bx| {
                    let (a, b) = box_radii(bx, 0.0, cyl)?;
                    Some(Some(acc.map_or((a, b), |(lo, hi)| (lo.min(a), hi.max(b)))))
                })?
            }),
        _ => None,
    };
    match (whole, pieces) {
        (Some((a, b)), Some((c, d))) => Some((a.max(c), b.min(d))),
        (w, p) => w.or(p),
    }
}

/// A NURBS or procedural face's `[min_r, max_r]` about `cyl`'s axis from its Bézier
/// patches' certified radial ranges ([`Surface::radius_range`]): exact to rounding on a
/// rational arc about the axis, where a piece's box takes in the arc's control apex
/// (PF1846). Plus the rounding of `cyl`'s basis, as [`box_radii`] carries it. `None` for
/// any other face or where no range is certified.
fn patch_radii(face: Face<'_>, cyl: &Cyl) -> Option<(f64, f64)> {
    if !matches!(face.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
        return None;
    }
    let bx = face.bounding_box()?;
    let r = face
        .surface()
        .radius_range(&face.uv_box()?, cyl.origin, cyl.u, cyl.v)?;
    let round = ROUND * (bx.size().length() + (bx.mid() - cyl.origin).length());
    let (lo, hi) = ((r.lo - round).max(0.0), r.hi + round);
    (lo.is_finite() && hi.is_finite()).then_some((lo, hi))
}

/// Whether the face's radial range about `cyl`'s axis is proved to satisfy `holds`: first
/// from boxes ([`piece_radii`]), then, only where they do not prove it, met with its
/// patches' certified ranges ([`patch_radii`], PF1846).
fn radii_hold(face: Face<'_>, cyl: &Cyl, holds: impl Fn((f64, f64)) -> bool) -> bool {
    let boxes = piece_radii(face, cyl);
    if boxes.is_some_and(&holds) {
        return true;
    }
    let Some((c, d)) = patch_radii(face, cyl) else {
        return false;
    };
    holds(boxes.map_or((c, d), |(a, b)| (a.max(c), b.min(d))))
}

/// Whether every face of `body` is proved inside the closed cylinder `r <= R + tol`.
pub(super) fn inside(
    body: &Brep,
    cyl: &Cyl,
    tol: f64,
    budget: &mut Budget,
) -> Result<bool, BodyqError> {
    let limit = cyl.radius + tol;
    for face in body.faces() {
        budget.charge(1)?;
        if radii_hold(face, cyl, |(_, hi)| hi <= limit) {
            continue;
        }
        let far = match face.surface() {
            Surface::Cylinder(_) => cylinder_radii(face, cyl).map(|r| r.1),
            Surface::Plane(_) => edge_radii(face, cyl).map(|r| r.1),
            _ => None,
        };
        if !far.is_some_and(|hi| hi <= limit) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether every face of `body` is proved outside the open cylinder `r < R - tol` (see the
/// module note).
pub(super) fn outside(
    body: &Brep,
    cyl: &Cyl,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let limit = cyl.radius - tol;
    for face in body.faces() {
        budget.charge(1)?;
        if radii_hold(face, cyl, |(lo, _)| lo >= limit) {
            continue;
        }
        let out = match face.surface() {
            Surface::Cylinder(_) => cylinder_radii(face, cyl).is_some_and(|(lo, _)| lo >= limit),
            Surface::Plane(p) => plane_outside(
                body,
                face,
                p.frame().z().as_vec(),
                p.frame().origin(),
                cyl,
                tol,
                limit,
                budget,
                stop,
            )?,
            _ => false,
        };
        if !out {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether a planar face (unit normal `n`, through `o`) is outside the open cylinder: parallel
/// to the axis and at least `limit` from it, or square to it with the axis's point on it
/// outside the face and every edge at least `limit` from the axis.
#[allow(clippy::too_many_arguments)]
fn plane_outside(
    body: &Brep,
    face: Face<'_>,
    n: Vec3,
    o: Point3,
    cyl: &Cyl,
    tol: f64,
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let Some(bx) = face.bounding_box() else {
        return Ok(false);
    };
    let span = bx.size().length();
    // Parallel to the axis (a plate's outer wall).
    let sin_err = n.dot(cyl.axis).abs();
    if sin_err * span <= tol {
        let q_axis = cyl.origin + cyl.axis * (bx.mid() - cyl.origin).dot(cyl.axis);
        let d = (o - q_axis).dot(n).abs()
            - 0.5 * span * sin_err
            - ROUND * (span + (o - q_axis).length());
        return Ok(d.is_finite() && d >= limit);
    }
    // Square to the axis (the plate's face the bore pierces).
    let tilt = n.cross(cyl.axis).length();
    let denom = cyl.axis.dot(n);
    if !(denom.abs() > 1.0 - 1e-12 && cyl.radius * tilt <= tol) {
        return Ok(false);
    }
    let t = (o - cyl.origin).dot(n) / denom;
    let p_axis = cyl.origin + cyl.axis * t;
    if !p_axis.is_finite() || face_contains(body, face.id(), p_axis, budget, stop)? {
        return Ok(false);
    }
    Ok(edge_radii(face, cyl).is_some_and(|(lo, _)| lo >= limit))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_ellipse_s_radii_about_its_centre_are_its_semi_axes() {
        let (lo, hi) = ellipse_2d_radius_bounds([3.0, 0.0], [0.0, 2.0]);
        assert!((lo - 2.0).abs() < 1e-12 && (hi - 3.0).abs() < 1e-12);
        // a circle tilted about its x keeps x and shortens y by the cosine
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let (lo, hi) = ellipse_2d_radius_bounds([2.0, 0.0], [0.0, 2.0 * s]);
        assert!((lo - 2.0 * s).abs() < 1e-12 && (hi - 2.0).abs() < 1e-12);
    }

    #[test]
    fn the_origin_s_distance_to_a_segment_is_at_its_foot_or_an_end() {
        assert!((origin_to_segment_2d([-1.0, 2.0], [1.0, 2.0]) - 2.0).abs() < 1e-15);
        assert!((origin_to_segment_2d([3.0, 4.0], [6.0, 8.0]) - 5.0).abs() < 1e-15);
        assert_eq!(origin_to_segment_2d([3.0, 4.0], [3.0, 4.0]), 5.0);
    }
}
