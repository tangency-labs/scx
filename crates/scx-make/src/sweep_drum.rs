// Written for solidcorex. Apache-2.0.
//! A drum (a circular cylinder closed by two caps square to its axis) slid at an angle to its
//! axis: its swept solid written face by face as the Minkowski sum's boundary, with no
//! Boolean.
//!
//! The pin sweeps it by its prism route (`swept_volume`: the body, its moved copy and the
//! prisms of its front faces' pieces, united), whose cap prisms are oblique cylinders over
//! the cap circles: elliptic walls the union must meet along rulings and arcs. Here the solid
//! is the body slid along `v`, `B + [0, 1] v`, a convex body's sum with a segment, whose
//! boundary is known face by face. With `a` the axis turned so the motion runs along it
//! (`v . a > 0`), the back cap trailing and the front cap leading, and the cylinder's
//! silhouette the two rulings where its normal is square to `v` (azimuths `0` and `pi` from
//! `x = v_perp x a`, the leading half `[0, pi]` towards `v_perp`), the boundary is:
//!
//! - the back cap and the trailing half of the cylinder, where they are;
//! - the front cap and the leading half of the cylinder, moved by `v`;
//! - the two silhouette rulings swept along `v`: planes holding `a` and `v`;
//! - the back circle's leading half and the front circle's trailing half swept along `v`:
//!   halves of elliptic cylinders, each the translational sweep of the arc's rational
//!   quadratic quarter arcs by a line (NURBS, as the pin's extrusion surface is), whose
//!   outward normal is the arc's tangent across `v` (the edge's normal cone meets the plane
//!   square to `v` there).
//!
//! Each wall's quarter arcs run on the azimuth's quarter-arc parameter, so a cap circle's arc
//! (angle-parametrised) has an exact pcurve on it: an [`AngleLine2`] at `w = 0` or `w = 1`.

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, FaceSide, Given, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Circle, Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense::{Forward as F, Reversed as R};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{Cylinder, Plane, Surface};

use crate::MakeError;
use crate::sweep_solid::{PARALLEL, Route, SweepSolidError, Swept};

/// A drum: its axis, cap centres (along the axis) and radius.
struct Drum {
    axis: Vec3,
    centres: [Point3; 2],
    radius: f64,
}

/// `body` as a drum: three faces, one a cylinder with its material inside and two planes
/// square to its axis whose single edges are circles of its radius centred on the axis.
/// `None` for any other body.
fn drum(body: &Brep, zone: f64) -> Option<Drum> {
    let mut cylinder = None;
    let mut caps = Vec::new();
    if body.faces().len() != 3 {
        return None;
    }
    for f in body.faces() {
        match f.surface() {
            Surface::Cylinder(c) => {
                let outside = !f.shell(FaceSide::Front).region().is_solid();
                if outside != (c.sense() == Sense::Forward) || cylinder.is_some() {
                    return None;
                }
                cylinder = Some(*c);
            }
            Surface::Plane(p) => {
                let mut circles =
                    f.loops()
                        .flat_map(scx_brep::Loop::uses)
                        .map(|u| match u.edge().shape() {
                            EdgeShape::Curve {
                                curve: Curve::Circle(k),
                                ..
                            } => Some(*k),
                            _ => None,
                        });
                let (Some(Some(k)), None) = (circles.next(), circles.next()) else {
                    return None;
                };
                caps.push((p.frame().z().as_vec(), k));
            }
            _ => return None,
        }
    }
    let c = cylinder?;
    let [(n0, k0), (n1, k1)] = <[_; 2]>::try_from(caps).ok()?;
    let a = c.frame().z().as_vec();
    let r = c.radius().mm();
    let on_axis = |p: Point3| (p - c.frame().origin()).cross(a).length() <= zone;
    for (n, k) in [(n0, &k0), (n1, &k1)] {
        if n.cross(a).length() > PARALLEL
            || (k.radius().mm() - r).abs() > zone
            || !on_axis(k.frame().origin())
        {
            return None;
        }
    }
    Some(Drum {
        axis: a,
        centres: [k0.frame().origin(), k1.frame().origin()],
        radius: r,
    })
}

/// The swept solid of a drum slid along `v` at an angle to its axis (module docs); `None`
/// for a body that is no drum or a motion along or square to its axis (the routes that
/// take those).
///
/// # Errors
///
/// [`SweepSolidError::Make`] where a face's record or the finished body is refused;
/// [`SweepSolidError::Defect`] for a frame or interval that cannot be made.
pub(crate) fn slide(
    body: &Brep,
    v: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Option<Swept>, SweepSolidError> {
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    let Some(d) = drum(body, zone) else {
        return Ok(None);
    };
    let len = v.length();
    let va = v.dot(d.axis);
    let perp = v - d.axis * va;
    if perp.length() <= PARALLEL * len || va.abs() <= PARALLEL * len {
        return Ok(None);
    }
    let defect = |why| SweepSolidError::Defect { why };
    // the axis along the motion, back cap then front cap
    let along = |c: Point3| (c - d.centres[0]).dot(d.axis);
    let (lo, hi) = if along(d.centres[1]) > 0.0 {
        (d.centres[0], d.centres[1])
    } else {
        (d.centres[1], d.centres[0])
    };
    let (a, back, front) = if va > 0.0 {
        (d.axis, lo, hi)
    } else {
        (-d.axis, hi, lo)
    };
    let y = perp
        .normalized()
        .ok_or_else(|| defect("a slide's part across the axis"))?
        .as_vec();
    let x = y.cross(a);
    let r = d.radius;
    let rr = Length::from_mm(r);
    let frame = |o: Point3, z: Vec3, x: Vec3| {
        Frame::new(o, z, x).ok_or_else(|| defect("a drum's frame has parallel axes"))
    };
    let circle = |o: Point3| -> Result<Curve, SweepSolidError> {
        Ok(Curve::Circle(
            Circle::new(frame(o, a, x)?, rr, Sense::Forward).map_err(MakeError::from)?,
        ))
    };
    let half = |from: f64| Extent1d::new(from, from + PI).ok_or_else(|| defect("a half turn"));
    let (lead, trail) = (half(0.0)?, half(PI)?);
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| defect("the unit interval"))?;

    let mut draft = Draft::new();
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(MakeError::from)?;
    let region = draft.add_region(true).map_err(MakeError::from)?;
    let solid = draft
        .add_shell(ShellRecord::new(region))
        .map_err(MakeError::from)?;
    // every face's surface normal is outward
    let sides = [outside, solid];
    let mut vertex = |p: Point3| -> Result<VertexId, SweepSolidError> {
        Ok(draft
            .add_vertex(VertexRecord::new(p))
            .map_err(MakeError::from)?)
    };
    let (fb, ff) = (back + v, front + v);
    let [b0, bpi, f0, fpi, b0m, bpim, f0m, fpim] = [
        back + x * r,
        back - x * r,
        front + x * r,
        front - x * r,
        fb + x * r,
        fb - x * r,
        ff + x * r,
        ff - x * r,
    ];
    let vb0 = vertex(b0)?;
    let vbpi = vertex(bpi)?;
    let vf0 = vertex(f0)?;
    let vfpi = vertex(fpi)?;
    let vb0m = vertex(b0m)?;
    let vbpim = vertex(bpim)?;
    let vf0m = vertex(f0m)?;
    let vfpim = vertex(fpim)?;
    let edge = |draft: &mut Draft, curve: Curve, interval: Extent1d, ends: [VertexId; 2]| {
        draft
            .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
            .map_err(|e| SweepSolidError::Make(MakeError::from(e)))
    };
    let line = |p: Point3, q: Point3| -> Result<Curve, SweepSolidError> {
        Ok(Curve::Line(Line::new(p, q - p).map_err(MakeError::from)?))
    };
    // the arcs: back leading and trailing, front trailing, moved front both, moved back leading
    let bl = edge(&mut draft, circle(back)?, lead, [vb0, vbpi])?;
    let bt = edge(&mut draft, circle(back)?, trail, [vbpi, vb0])?;
    let ft = edge(&mut draft, circle(front)?, trail, [vfpi, vf0])?;
    let flm = edge(&mut draft, circle(ff)?, lead, [vf0m, vfpim])?;
    let ftm = edge(&mut draft, circle(ff)?, trail, [vfpim, vf0m])?;
    let blm = edge(&mut draft, circle(fb)?, lead, [vb0m, vbpim])?;
    // the rulings at azimuths 0 and pi, back to front, and their moved copies
    let r0 = edge(&mut draft, line(b0, f0)?, unit, [vb0, vf0])?;
    let rpi = edge(&mut draft, line(bpi, fpi)?, unit, [vbpi, vfpi])?;
    let r0m = edge(&mut draft, line(b0m, f0m)?, unit, [vb0m, vf0m])?;
    let rpim = edge(&mut draft, line(bpim, fpim)?, unit, [vbpim, vfpim])?;
    // the four silhouette corners slid along `v`
    let sb0 = edge(&mut draft, line(b0, b0m)?, unit, [vb0, vb0m])?;
    let sbpi = edge(&mut draft, line(bpi, bpim)?, unit, [vbpi, vbpim])?;
    let sf0 = edge(&mut draft, line(f0, f0m)?, unit, [vf0, vf0m])?;
    let sfpi = edge(&mut draft, line(fpi, fpim)?, unit, [vfpi, vfpim])?;

    let face = |draft: &mut Draft, surface: Surface, ring: Vec<(EdgeId, Sense)>| {
        let records = draft
            .exact_loops(&surface, &[ring], &doc)
            .map_err(MakeError::from)?;
        draft
            .add_face(FaceRecord::new(surface, sides, records))
            .map_err(MakeError::from)?;
        Ok::<_, SweepSolidError>(())
    };
    let cylinder = |o: Point3| -> Result<Surface, SweepSolidError> {
        Ok(Surface::Cylinder(
            Cylinder::new(frame(o, a, x)?, rr, Sense::Forward).map_err(MakeError::from)?,
        ))
    };
    let plane = |o: Point3, z: Vec3, xx: Vec3| -> Result<Surface, SweepSolidError> {
        Ok(Surface::Plane(Plane::new(frame(o, z, xx)?)))
    };
    // the back cap, outward -a: clockwise about `a`
    face(&mut draft, plane(back, -a, x)?, vec![(bt, R), (bl, R)])?;
    // the trailing half of the cylinder, azimuths [pi, 2 pi]
    face(
        &mut draft,
        cylinder(back)?,
        vec![(bt, F), (r0, F), (ft, R), (rpi, R)],
    )?;
    // the moved front cap, outward a
    face(&mut draft, plane(ff, a, x)?, vec![(flm, F), (ftm, F)])?;
    // the moved leading half of the cylinder, azimuths [0, pi]
    face(
        &mut draft,
        cylinder(fb)?,
        vec![(blm, F), (rpim, F), (flm, R), (r0m, R)],
    )?;
    // the ruling at 0 swept, outward x; at pi, outward -x
    face(
        &mut draft,
        plane(b0, x, a)?,
        vec![(sb0, F), (r0m, F), (sf0, R), (r0, R)],
    )?;
    face(
        &mut draft,
        plane(bpi, -x, a)?,
        vec![(rpi, F), (sfpi, F), (rpim, R), (sbpi, R)],
    )?;
    // the two elliptic walls
    let arcs = Arcs::turn(TAU);
    let mut budget = cx.budget();
    let trajectory = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(|_| defect("a line's knots"))?,
        vec![[0.0; 3], [v.x, v.y, v.z]],
        None,
    )
    .map_err(|_| defect("the motion is no line"))?;
    for (centre, over, arc, arc_moved, [up_start, up_end]) in [
        (back, lead, bl, blm, [sb0, sbpi]),
        (front, trail, ft, ftm, [sfpi, sf0]),
    ] {
        let g = half_circle(centre, x, a.cross(x), r, over.min())
            .ok_or_else(|| defect("a cap's half circle has no NURBS arcs"))?;
        let net = NurbsSurface::translational(&g, &trajectory)
            .map_err(|_| defect("a wall's net overflows"))?;
        let wall = Surface::Nurbs(Arc::new(net));
        let given = |edge: EdgeId, sense, pcurve: Curve2, interval| Given {
            edge,
            sense,
            pcurve,
            interval,
            bound: None,
        };
        let row = |w: f64| -> Result<Curve2, SweepSolidError> {
            Ok(Curve2::AngleLine(
                AngleLine2::new(arcs, AngleAxis::U, 0.0, Sense::Forward, w, 0.0)
                    .map_err(MakeError::from)?,
            ))
        };
        let column = |u: f64| -> Result<Curve2, SweepSolidError> {
            Ok(Curve2::Line(
                Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)).map_err(MakeError::from)?,
            ))
        };
        let (u0, u1) = (arcs.parameter(over.min()), arcs.parameter(over.max()));
        // counter-clockwise in uv: the arc, up at its end, the moved arc back, down; every
        // pcurve exact and given (the circles' are lines in the walls' quarter-arc parameter)
        let ring = vec![(arc, F), (up_end, F), (arc_moved, R), (up_start, R)];
        let pcurves = [
            given(arc, F, row(0.0)?, over),
            given(up_end, F, column(u1)?, unit),
            given(arc_moved, R, row(1.0)?, over),
            given(up_start, R, column(u0)?, unit),
        ];
        let (records, _) = draft
            .fitted_loops(
                &wall,
                &[ring],
                &pcurves,
                &doc,
                cx.settings.proofs,
                &mut budget,
                cx.stop,
            )
            .map_err(MakeError::from)?;
        draft
            .add_face(FaceRecord::new(wall, sides, records))
            .map_err(MakeError::from)?;
    }
    let (body, _) = draft
        .finish(&doc)
        .map_err(|e| SweepSolidError::Finish(e.cause))?;
    Ok(Some(Swept {
        body,
        route: Route::Drum,
        pieces: 1,
    }))
}

/// The half circle about `o` of radius `r` in the plane of `x` and `y` (a right-handed
/// pair), from azimuth `from` (a whole number of quarter turns) through a half turn, as two
/// rational quadratic quarter arcs on the knots `[from, from + pi/2, from + pi]`: the
/// parameter is [`Arcs::turn`]`(2 pi)`'s of the azimuth, so an arc of the circle in its own
/// angle has a line in it.
fn half_circle(o: Point3, x: Vec3, y: Vec3, r: f64, from: f64) -> Option<NurbsCurve<3>> {
    // the quarter-turn directions: `from` is a whole number of quarters from `x`
    let unit = |k: usize| {
        let q = ((from / FRAC_PI_2).round() as i64 + k as i64).rem_euclid(4);
        match q {
            0 => x,
            1 => y,
            2 => -x,
            _ => -y,
        }
    };
    let p = |v: Vec3| {
        let q = o + v * r;
        [q.x, q.y, q.z]
    };
    let pts = vec![
        p(unit(0)),
        p(unit(0) + unit(1)),
        p(unit(1)),
        p(unit(1) + unit(2)),
        p(unit(2)),
    ];
    let w = FRAC_1_SQRT_2;
    let h = FRAC_PI_2;
    NurbsCurve::new(
        KnotVector::new(
            2,
            vec![
                from,
                from,
                from,
                from + h,
                from + h,
                from + 2.0 * h,
                from + 2.0 * h,
                from + 2.0 * h,
            ],
        )
        .ok()?,
        pts,
        Some(vec![1.0, w, 1.0, w, 1.0]),
    )
    .ok()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use scx_num::fmath;
    use scx_nurbs::Approach;

    /// A wall's half circle carries the azimuth on `Arcs::turn(2 pi)`'s parameter, so the
    /// cap arcs' `AngleLine2` pcurves on it are exact: at every azimuth of either half, the
    /// NURBS point at the arcs' parameter is the circle's point there.
    #[test]
    fn a_half_circle_runs_on_the_turns_quarter_arc_parameter() {
        let (o, x, y, r) = (Point3::new(1.0, -2.0, 0.5), Vec3::Y, -Vec3::X, 2.5);
        let arcs = Arcs::turn(TAU);
        for from in [0.0, PI] {
            let g = half_circle(o, x, y, r, from).unwrap();
            for i in 0..=40 {
                let phi = from + PI * f64::from(i) / 40.0;
                let p = g.point(arcs.parameter(phi), Approach::Above).unwrap();
                let want = o + (x * fmath::cos(phi) + y * fmath::sin(phi)) * r;
                let gap = (Point3::new(p[0], p[1], p[2]) - want).length();
                assert!(gap < 1e-12, "from {from}, phi {phi}: {gap}");
            }
        }
    }
}
