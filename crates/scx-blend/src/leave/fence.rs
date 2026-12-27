// Written for solidcorex. Apache-2.0.
//! A fence across a boundary edge whose crossing the NURBS system cannot prove (row `BL47`).
//!
//! Where a rail on a plane reaches a smooth (G1) seam onto a NURBS round, the round's
//! tangent plane along the edge is the support's own plane: the rail's tangent lies in it,
//! the columns of [`super::patch`]'s system are coplanar at the root (a double root), and
//! the Krawczyk test can never pass ([`crate::TraceError::Undecided`]). The edge is still a
//! curve on the support, and crossing it is crossing any surface that meets the support in
//! that curve. For a line or circle edge lying in a plane support there is one transversal
//! to the plane, analytic, so its sign along the rail is read as the analytic path reads a
//! face across:
//!
//! | support | edge | fence |
//! |---|---|---|
//! | plane | line in the plane | the plane through the line holding the plane's normal |
//! | plane | circle in the plane | the cylinder through the circle, about the plane's normal |
//! | cylinder | circle about its axis (row PF5769) | the plane square to the axis through it |
//! | cone | circle about its axis (row PF1290) | the plane square to the axis through it |
//! | sphere | any circle on it | the circle's own plane |
//! | torus | circle about its axis | the cylinder through the circle about the axis, or the plane square to the axis through it: whichever the torus's normal there is nearer square to |
//! | NURBS extrusion | a ruling (line along the sweep, or a straight spline: row PF2410) | the plane through the line holding the support's normal along it ([`ruling_normal`]) |
//! | plane | spline in the plane | the spline swept along the plane's normal, a NURBS surface ([`swept`], row PF2631) |
//! | any, across a smooth seam onto a plane | spline in the plane across | the same swept spline (row PF2639) |
//!
//! A plane above is any surface that lies in one: a plane, or a NURBS surface proved to lie
//! within the edge's accuracy of one, from its net ([`plane_of`], row `PF4778`: a plane's
//! NURBS twin gets the plane's fence).
//!
//! The fence meets the support exactly in the edge's line or circle, so a certified
//! crossing of the fence by the rail (which lies on the support) is a crossing of that line
//! or circle; the analytic path's step 4 then proves it lies on the edge's own span, to
//! the edge's accuracy, or passes it over. Nothing about the face across is assumed: the
//! fence is sound across a transversal seam too, and is tried only where the NURBS system
//! is undecided, so no other crossing changes.
//!
//! A cylinder support's ruling has the plane through the axis and the ruling for its fence
//! (row `BL16u`), where the caller reads such seams (`seams`; the plan before that row's
//! does not). The same double root comes where the faces meet tangentially folding back onto
//! each other (a cusp, the knife edge of a concave cylinder on a plane, row `BL63b`): the
//! caller reads such an edge across its fence too. A torus support's circle about its own axis
//! (a round's rim along a plane it is tangent to, #24995's notch through a rounded rim) has the
//! coaxial cylinder or plane through it for its fence, where the caller reads seams: each
//! meets the torus in that circle and at most one other about the axis, which step 4 passes
//! over as off the edge's span. A sphere support's circle (a dome's rim on the wall it runs on
//! into) has its own plane for its fence, which meets the sphere in that circle alone. A NURBS
//! support whose net is an extrusion, a lofted wall
//! between two equal sections ([`scx_nurbs_surface::NurbsSurface::extrusion_within`] the
//! edge's accuracy: a loft's rational
//! net carries rounding that the exact test refuses) has one normal all along each of its
//! rulings, `C'(u) x a` for the surface `C(u) + v a`: the
//! plane through a ruling holding that normal meets the support in the ruling and in the
//! rulings where the section crosses the plane again, which step 4 passes over as off the
//! edge's span (row `PF117`, #25646's leaning slot, its end arc's rail crossing the smooth
//! ruling onto the side wall). The caller reads that normal ([`ruling_normal`]) and passes it
//! in. Any other support or edge (another curved support, a NURBS or conic edge) has no fence
//! here and the crossing stays undecided.
//!
//! A plane support's spline edge has no implicit fence, but the spline swept along the
//! plane's normal is a NURBS surface exactly ([`swept`]), square to the plane all along the
//! edge, so the rail (lying in the plane) crosses it transversally wherever it crosses the
//! edge at an angle in the plane. The caller crosses it by the NURBS faces' own system
//! ([`super::patch`]) in place of the face across, which a wall meeting the plane in a G1
//! seam along the spline makes a double root (row `PF2631`: an extended spline wall's
//! sliver rim, the wall's tangent plane within 3e-8 of the plane's at the crossing). A
//! crossing of the swept fence is a point of the plane within the edge's accuracy of the
//! spline; the caller then holds it to the edge's span ([`super::Leaver::offer`]).

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::Point3;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_ssi::general::Implicit;
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

use super::Candidate;
use crate::TraceError;

/// How far from square to the plane's normal (a sine) a line's direction, or from along
/// it a circle's axis, may be and the edge still lie in the plane. The edge's own accuracy
/// bounds its distance from the plane; this only keeps the fence's frame well formed.
const ALONG: f64 = 1e-9;

/// The fence of candidate `c`'s edge on `support` (module docs), or `None` where there is
/// none. `ruling` is a NURBS extrusion support's normal along `c`'s line, where the caller
/// read one ([`ruling_normal`]); it is not read for any other support.
pub(super) fn fence(
    support: &Surface,
    c: &Candidate<'_>,
    seams: bool,
    ruling: Option<Vec3>,
) -> Option<Implicit> {
    if let Surface::Cylinder(k) = support {
        return seams.then(|| ruling_fence(k, c)).flatten();
    }
    if let Surface::Torus(t) = support {
        return seams.then(|| parallel_fence(t, c)).flatten();
    }
    if let Surface::Sphere(k) = support {
        return seams.then(|| circle_fence(k, c)).flatten();
    }
    if let Surface::Cone(k) = support {
        return seams.then(|| cone_fence(k, c)).flatten();
    }
    if let (Surface::Nurbs(_), Some(n)) = (support, ruling) {
        // the plane through the ruling holding the normal, as a plane support's line below
        let (o, d) = straight(c)?;
        let f = Frame::new(o, d.cross(n), n)?;
        return Implicit::of(&Surface::Plane(Plane::new(f)));
    }
    // a plane, or a net lying in one (row PF4778: a plane's NURBS twin)
    let (o, n) = plane_of(support, c.accuracy)?;
    let off = |q: Point3| (q - o).dot(n).abs() <= c.accuracy;
    let surface = match c.curve {
        // a straight spline, as an import writes a line, is one (row PF898); so is a spline
        // of higher degree whose control points lie on its chord to the edge's accuracy and
        // run one way (a blend's rail on a plane, the iso line of its net: row PF2002), as
        // the strong convex hull holds the curve within that of the chord
        Curve::Line(_) | Curve::Nurbs(_) => {
            let (o, d) = if let Some(l) = c.curve.as_line() {
                (l.origin(), l.direction().normalized()?.as_vec())
            } else {
                let over = scx_num::extent1d::Extent1d::new(c.interval[0], c.interval[1])?;
                c.curve.line_within(over, c.accuracy)?
            };
            if d.dot(n).abs() > ALONG || !off(o) {
                return None;
            }
            // the plane through the line holding n: its normal is d x n
            let f = Frame::new(o, d.cross(n), n)?;
            Surface::Plane(Plane::new(f))
        }
        Curve::Circle(k) => {
            let f = k.frame();
            if f.z().as_vec().cross(n).length() > ALONG || !off(f.origin()) {
                return None;
            }
            Surface::Cylinder(Cylinder::new(*f, k.radius(), Sense::Forward).ok()?)
        }
        _ => return None,
    };
    Implicit::of(&surface)
}

/// The swept fence of candidate `c`'s spline edge in `plane` (module docs), the support's
/// plane or the plane across the edge (row `PF2639`): the
/// edge swept along the plane's normal, `S(s, w) = C(s) + (2w - 1) n` for `w` in `[0, 1]`, a
/// NURBS surface exactly (the translational sweep of the edge by a segment, its control
/// points `C_i -/+ n` with the edge's weights). It meets the plane in the edge itself, to the
/// edge's accuracy, where every control point lies in the plane to that accuracy (the curve
/// lies in their convex hull, its weights positive); `None` for any other surface or edge,
/// or a spline that leaves the plane. The segment's length is the parameterisation only: a
/// crossing's point and the root's `t` do not depend on it.
pub(super) fn swept(plane: &Surface, c: &Candidate<'_>) -> Option<Surface> {
    let Curve::Nurbs(edge) = c.curve else {
        return None;
    };
    let (o, n) = plane_of(plane, c.accuracy)?;
    let positive = edge.weights().is_none_or(|w| w.iter().all(|&x| x > 0.0));
    let flat = edge
        .points()
        .iter()
        .all(|&[x, y, z]| (Point3::new(x, y, z) - o).dot(n).abs() <= c.accuracy);
    if !(positive && flat) {
        return None;
    }
    let along = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?,
        vec![[-n.x, -n.y, -n.z], [n.x, n.y, n.z]],
        None,
    )
    .ok()?;
    let s = NurbsSurface::translational(edge, &along).ok()?;
    Some(Surface::Nurbs(Arc::new(s)))
}

/// The plane `support` lies in, a point of it and its unit normal: a plane's own, or that of
/// a NURBS surface proved to lie within `tol` of one plane ([`flat`]). `None` for any other
/// surface.
fn plane_of(support: &Surface, tol: f64) -> Option<(Point3, Vec3)> {
    match support {
        Surface::Plane(p) => {
            let f = p.frame();
            Some((f.origin(), f.z().as_vec()))
        }
        Surface::Nurbs(_) => {
            let (o, n, _) = flat(support, tol)?.plane()?;
            Some((o, n))
        }
        _ => None,
    }
}

/// The plane form of a NURBS surface proved to lie within `tol` of one plane over its whole
/// net ([`Implicit::planar`]: its weights positive and its control points all within that
/// distance of the plane, so the whole surface is, by the convex hull; row `PF4778`, a
/// plane's NURBS twin or a flat net), its shift that distance. The bound is read on the net
/// itself, not on its kind; `tol` is the local error budget (the edge's accuracy), so a net
/// bent by more is not read as its plane (t2 1218y). The one reading of a flat face for the
/// leave's every consumer: the crossing by the plane's form, its fence and its swept fence.
/// `None` for any other surface, or a net bent by more than `tol`.
pub(super) fn flat(s: &Surface, tol: f64) -> Option<Implicit> {
    let Surface::Nurbs(net) = s else {
        return None;
    };
    let form = Implicit::planar(s, &net.domain())?;
    let (_, _, within) = form.plane()?;
    (within <= tol).then_some(form)
}

/// The fence of a sphere support's circle: the circle's plane, which cuts the sphere in it and
/// nowhere else, at the angle whose sine is the circle's radius over the sphere's. A circle off
/// the sphere has none.
fn circle_fence(s: &Sphere, c: &Candidate<'_>) -> Option<Implicit> {
    let Curve::Circle(k) = c.curve else {
        return None;
    };
    let f = k.frame();
    let w = f.origin() - s.frame().origin();
    let h = w.dot(f.z().as_vec());
    let on = (w - f.z().as_vec() * h).length() <= c.accuracy
        && (scx_num::fmath::hypot(k.radius().mm(), h) - s.radius().mm()).abs() <= c.accuracy;
    on.then(|| Implicit::of(&Surface::Plane(Plane::new(*f))))
        .flatten()
}

/// The fence of a torus support's circle about the torus's own axis (a parallel): the
/// cylinder through it about the axis where the torus's normal there is nearer the axis than
/// square to it (as at the top or bottom of the tube), else the plane square to the axis
/// through it (as at the tube's outer or inner equator); each crosses the torus there, the
/// other may touch it. The circle off the axis, tilted to it, or off the torus has none.
fn parallel_fence(t: &Torus, c: &Candidate<'_>) -> Option<Implicit> {
    let Curve::Circle(k) = c.curve else {
        return None;
    };
    let f = t.frame();
    let (a, o) = (f.z().as_vec(), f.origin());
    if k.frame().z().as_vec().cross(a).length() > ALONG {
        return None;
    }
    let w = k.frame().origin() - o;
    let h = w.dot(a);
    if (w - a * h).length() > c.accuracy {
        return None;
    }
    // the circle's place in the tube's section: `rho - R` out from the tube's centre, `h` up
    let (rho, big, small) = (k.radius().mm(), t.major().mm(), t.minor().mm());
    let out = rho - big;
    if !((scx_num::fmath::hypot(out, h) - small).abs() <= c.accuracy) {
        return None;
    }
    let fence = if h.abs() >= out.abs() {
        Surface::Cylinder(Cylinder::new(*k.frame(), k.radius(), Sense::Forward).ok()?)
    } else {
        Surface::Plane(Plane::new(*k.frame()))
    };
    Implicit::of(&fence)
}

/// The fence of a cone support's parallel or ruling (row PF1290, a round on a ruling of a
/// cone whose face is split along a parallel, the pin's chain over two faces of one cone):
/// a circle about the cone's axis, square to it and centred on it, has the plane square to
/// the axis through it; the cone meets that plane in the circle alone on its own nappe (the
/// other nappe's circle, past the apex, is off the edge's span), crossing it transversally as
/// the half-angle is below a right angle. A line through the apex along the cone has the
/// plane through the axis and the line, which holds the cone's normal all along it and meets
/// the cone in that ruling and the one opposite, which step 4 passes over.
fn cone_fence(k: &Cone, c: &Candidate<'_>) -> Option<Implicit> {
    let f = k.frame();
    // the axis `v` runs along: the frame's, turned by the cone's sense (row `PF5769`: a
    // reversed cone's radius shrinks up its frame's axis)
    let (a, o) = (f.z().as_vec() * k.sense().sign(), f.origin());
    let slope = k.slope();
    // the cone's radius at height v along the axis
    let radius_at = |v: f64| k.radius().mm() + slope * v;
    let fence = match c.curve {
        Curve::Circle(circle) => {
            let cf = circle.frame();
            if cf.z().as_vec().cross(a).length() > ALONG {
                return None;
            }
            let w = cf.origin() - o;
            let v = w.dot(a);
            if (w - a * v).length() > c.accuracy
                || !((circle.radius().mm() - radius_at(v).abs()).abs() <= c.accuracy)
                || !(circle.radius().mm() > c.accuracy)
            {
                return None;
            }
            Surface::Plane(Plane::new(*cf))
        }
        Curve::Line(_) => {
            let l = c.curve.as_line()?;
            let d = l.direction().normalized()?.as_vec();
            // the line's point square to it from the axis: on the cone, through the apex
            let w = l.origin() - o;
            let v = w.dot(a);
            let radial = w - a * v;
            let r = radial.length();
            if !((r - radius_at(v).abs()).abs() <= c.accuracy) || !(r > c.accuracy) {
                return None;
            }
            let out = radial / r;
            // a ruling's direction lies in the plane of the axis and the radial direction,
            // rising `slope` out per unit along the axis
            if d.dot(a.cross(out)).abs() > ALONG {
                return None;
            }
            let along = d.dot(a);
            if !(along.abs() > ALONG)
                || ((d.dot(out) / along) - slope * radius_at(v).signum()).abs() > ALONG.sqrt()
            {
                return None;
            }
            let plane = Frame::new(o, a.cross(out), a)?;
            Surface::Plane(Plane::new(plane))
        }
        _ => return None,
    };
    Implicit::of(&fence)
}

/// The fence of a cylinder support's ruling or parallel: a ruling (row `BL16u`) has the
/// plane through the axis and the line, which meets the cylinder in the line and the ruling
/// opposite, a diameter away, which the analytic path's step 4 passes over as off the edge's
/// span. A parallel (row `PF5769`: a circle about the axis, square to it, of the cylinder's
/// radius, the seam of a groove's rim round with the outer wall) has the plane square to the
/// axis through it, as a cone's parallel has (row PF1290): the cylinder meets that plane in
/// the circle alone, crossing it square.
fn ruling_fence(k: &Cylinder, c: &Candidate<'_>) -> Option<Implicit> {
    if let Curve::Circle(circle) = c.curve {
        let f = k.frame();
        let (a, o) = (f.z().as_vec(), f.origin());
        let cf = circle.frame();
        let w = cf.origin() - o;
        if cf.z().as_vec().cross(a).length() > ALONG
            || (w - a * w.dot(a)).length() > c.accuracy
            || !((circle.radius().mm() - k.radius().mm()).abs() <= c.accuracy)
        {
            return None;
        }
        return Implicit::of(&Surface::Plane(Plane::new(*cf)));
    }
    let l = c.curve.as_line()?;
    let f = k.frame();
    let (a, o) = (f.z().as_vec(), f.origin());
    let d = l.direction().normalized()?.as_vec();
    if d.cross(a).length() > ALONG {
        return None;
    }
    // the line's distance from the axis is the radius, to the edge's accuracy
    let w = l.origin() - o;
    let radial = w - a * w.dot(a);
    let r = k.radius().mm();
    if !((radial.length() - r).abs() <= c.accuracy) || !(r > c.accuracy) {
        return None;
    }
    let n = a.cross(radial / radial.length());
    let plane = Frame::new(o, n, a)?;
    Implicit::of(&Surface::Plane(Plane::new(plane)))
}

/// A NURBS support's one normal along candidate `c`'s edge, where the support's net is an
/// extrusion to the edge's accuracy ([`scx_nurbs_surface::NurbsSurface::extrusion_within`]) and the
/// edge is a line
/// along its sweep lying on it to the edge's accuracy: a ruling, along which the normal
/// `C'(u) x a` of the surface `C(u) + v a` does not change (module docs, row `PF117`). Read
/// at the foot of the edge's midpoint, from the side of the section's domain the foot is
/// in; `None` for any other support or edge, or where the foot has no normal.
///
/// # Errors
///
/// [`TraceError::Exhausted`] and [`TraceError::Stopped`] from the foot's search; any other
/// failure of the search is `None` (no fence: the crossing stays undecided).
pub(super) fn ruling_normal(
    support: &Surface,
    c: &Candidate<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, TraceError> {
    let Surface::Nurbs(net) = support else {
        return Ok(None);
    };
    let (Some(a), Some((_, d))) = (net.extrusion_within(c.accuracy), straight(c)) else {
        return Ok(None);
    };
    if d.cross(a).length() > ALONG {
        return Ok(None);
    }
    let [(_, p), (_, q)] = c.ends;
    let mid = p + (q - p) * 0.5;
    // an undecided foot is none, any other failure the step's refusal (row `PF1555`)
    let Some(i) = crate::foot::on_surface(support.invert(mid, None, None, budget, stop))? else {
        return Ok(None);
    };
    let foot = i.into_foot();
    if !(foot.distance <= c.accuracy) {
        return Ok(None);
    }
    let domain = net.domain();
    let side = |x: f64, mid: f64| {
        if x < mid {
            Approach::Above
        } else {
            Approach::Below
        }
    };
    let m = domain.mid();
    let sides = [side(foot.at.x, m.x), side(foot.at.y, m.y)];
    Ok(support
        .normal(foot.at, sides)
        .map(scx_num::math::UnitVec3::as_vec))
}

/// Candidate `c`'s edge as a line, a point on it and its unit direction: a line, or a spline
/// whose control points lie on its chord to the edge's accuracy and run one way, as a
/// blend's rail or seam is (row PF2410; the plane support's reading, rows PF898 and PF2002).
fn straight(c: &Candidate<'_>) -> Option<(Point3, Vec3)> {
    if let Some(l) = c.curve.as_line() {
        return Some((l.origin(), l.direction().normalized()?.as_vec()));
    }
    let Curve::Nurbs(_) = c.curve else {
        return None;
    };
    let over = scx_num::extent1d::Extent1d::new(c.interval[0], c.interval[1])?;
    c.curve.line_within(over, c.accuracy)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_brep::{EdgeId, FaceId, VertexId};
    use scx_num::vector2d::Point2;

    use crate::leave::Across;

    /// A cubic spline in the plane `z = 2` (rational where `weights` are given), each control
    /// point lifted off it by `lift[i]`.
    fn spline(weights: Option<Vec<f64>>, lift: [f64; 4]) -> Curve {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let xy = [[0.0, 0.0], [1.0, 2.0], [3.0, -1.0], [4.0, 1.0]];
        let points = (0..4)
            .map(|i| [xy[i][0], xy[i][1], 2.0 + lift[i]])
            .collect();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, weights).unwrap()))
    }

    fn swept_of(support: &Surface, curve: &Curve) -> Option<Surface> {
        let c = Candidate {
            edge: EdgeId::from_raw(0),
            onto: FaceId::from_raw(1),
            across: Across::Seam,
            curve,
            interval: [0.0, 1.0],
            accuracy: 1e-5,
            ends: [
                (VertexId::from_raw(0), curve.point(0.0)),
                (VertexId::from_raw(1), curve.point(1.0)),
            ],
        };
        swept(support, &c)
    }

    fn plane() -> Surface {
        let f = Frame::new(
            Point3::new(0.0, 0.0, 2.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        Surface::Plane(Plane::new(f))
    }

    /// Row PF2631's fence: `S(s, w) = C(s) + (2w - 1) n` exactly, for a polynomial and a
    /// rational spline, so it meets the plane in the spline itself and stands square to it.
    #[test]
    fn a_spline_in_a_plane_is_fenced_by_its_sweep_along_the_normal() {
        for weights in [None, Some(vec![1.0, 0.5, 2.0, 1.0])] {
            let curve = spline(weights, [0.0; 4]);
            let s = swept_of(&plane(), &curve).unwrap();
            for i in 0..=8 {
                let t = f64::from(i) / 8.0;
                let on = curve.point(t);
                for (w, h) in [(0.0, -1.0), (0.5, 0.0), (1.0, 1.0), (0.25, -0.5)] {
                    let truth = on + Vec3::new(0.0, 0.0, h);
                    let got = s.point(Point2::new(t, w));
                    assert!(
                        (got - truth).length() <= 1e-14,
                        "{t} {w}: {got:?} {truth:?}"
                    );
                }
            }
        }
    }

    /// No fence for a spline off the plane past the edge's accuracy, or on a support that is
    /// not a plane; one for a spline off it within the accuracy.
    #[test]
    fn a_spline_off_the_plane_or_a_curved_support_has_no_swept_fence() {
        assert!(swept_of(&plane(), &spline(None, [0.0, 2e-5, 0.0, 0.0])).is_none());
        assert!(swept_of(&plane(), &spline(None, [0.0, 0.5e-5, -0.5e-5, 0.0])).is_some());
        let cylinder = Surface::Cylinder(
            Cylinder::new(
                Frame::new(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
                scx_num::units::Length::from_mm(3.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        assert!(swept_of(&cylinder, &spline(None, [0.0; 4])).is_none());
    }

    /// t2 1218y: a large net bowed a little, crossed through a small trim at a shallow angle.
    /// A net 1e5 across whose middle row stands `2h` (`h = 1e-7`) off its ends' plane passes
    /// the field path's flatness proof (1e-11 times the net's size), but a flat face across
    /// is read as its plane only within the local error budget, the edge's accuracy: under
    /// it (1e-8) the net is no plane and keeps its own system; over it (1e-6) the plane's form
    /// widened by its shift holds every point of the net in a small trim at the middle, so a
    /// sign read there on the form is the net's, however shallow the rail (the shift widens
    /// the window a shallow rail crosses in, never decides a false sign).
    #[test]
    fn a_large_bowed_net_is_flat_only_within_the_local_budget() {
        let (l, h) = (5e4, 1e-7);
        let points: Vec<[f64; 3]> = [(-l, 0.0), (0.0, 2.0 * h), (l, 0.0)]
            .iter()
            .flat_map(|&(x, z)| [[x, -l, z], [x, l, z]])
            .collect();
        let n = NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            scx_nurbs_surface::Net::new(3, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let s = Surface::Nurbs(Arc::new(n));
        let Surface::Nurbs(net) = &s else {
            unreachable!()
        };
        assert!(Implicit::planar(&s, &net.domain()).is_some());
        assert!(flat(&s, 1e-8).is_none());
        let form = flat(&s, 1e-6).unwrap();
        let (_, normal, within) = form.plane().unwrap();
        assert!(
            within <= 1e-6 && normal.z.abs() > 1.0 - 1e-9,
            "{within} {normal:?}"
        );
        let ivl = |x: f64| scx_num::interval::Ivl::from(x);
        for k in 0..=10 {
            // the trim: 1 mm square at the net's middle
            let t = f64::from(k) / 10.0;
            let uv = Point2::new(0.5 + 1e-5 * (t - 0.5), 0.5 + 1e-5 * (0.5 - t));
            let q = s.point(uv);
            let x = Vec3::new(ivl(q.x), ivl(q.y), ivl(q.z));
            let d = form.grad(x).norm().hi * form.shift(0.0);
            let g = form.value(x);
            assert!(g.lo - d <= 0.0 && 0.0 <= g.hi + d, "{t}: {g:?} {d}");
        }
    }

    /// Row `PF5769`: a cone's parallel and ruling are fenced whichever way the cone runs. A
    /// Reversed cone's `v` runs down its frame's z, and its radius with it; the fence reads the
    /// radius along the axis turned by the sense (read up the frame's z, a reversed cone's
    /// parallel and ruling were not fenced). The curves are built from the cone's own points,
    /// and each fence's form holds them.
    #[test]
    fn a_cones_parallel_and_ruling_are_fenced_in_either_sense() {
        use scx_num::units::Length;
        let ivl = |x: f64| scx_num::interval::Ivl::from(x);
        let frame = Frame::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            let k = Cone::new(frame, Length::from_mm(10.0), 0.4, sense).unwrap();
            let p = |u: f64, v: f64| k.point(Point2::new(u, v));
            // the parallel at v 2: centred on the axis level with its points
            let (a, b) = (p(0.0, 2.0), p(2.0, 2.0));
            let z = Vec3::new(0.0, 0.0, 1.0);
            let centre = frame.origin() + z * (a - frame.origin()).dot(z);
            let f = Frame::new(centre, Vec3::new(0.0, 0.0, 1.0), a - centre).unwrap();
            let circle = Curve::Circle(
                scx_curve::Circle::new(f, Length::from_mm((a - centre).length()), Sense::Forward)
                    .unwrap(),
            );
            // the ruling at u 0.7, through its points at v -1 and 1
            let (q0, q1) = (p(0.7, -1.0), p(0.7, 1.0));
            let ruling = Curve::Line(scx_curve::Line::new(q0, q1 - q0).unwrap());
            for (curve, on) in [
                (&circle, [a, b, p(4.0, 2.0)]),
                (&ruling, [q0, q1, p(0.7, 0.3)]),
            ] {
                let c = Candidate {
                    edge: EdgeId::from_raw(0),
                    onto: FaceId::from_raw(1),
                    across: Across::Seam,
                    curve,
                    interval: [0.0, 1.0],
                    accuracy: 1e-5,
                    ends: [
                        (VertexId::from_raw(0), on[0]),
                        (VertexId::from_raw(1), on[1]),
                    ],
                };
                let form = cone_fence(&k, &c).unwrap_or_else(|| panic!("{sense:?} {curve:?}"));
                for q in on {
                    let g = form.value(Vec3::new(ivl(q.x), ivl(q.y), ivl(q.z)));
                    assert!(g.lo <= 1e-9 && -1e-9 <= g.hi, "{sense:?} {q:?}: {g:?}");
                }
            }
            // a circle off the cone (radius 1 more) has no fence
            let off = Curve::Circle(
                scx_curve::Circle::new(
                    f,
                    Length::from_mm((a - centre).length() + 1.0),
                    Sense::Forward,
                )
                .unwrap(),
            );
            let c = Candidate {
                edge: EdgeId::from_raw(0),
                onto: FaceId::from_raw(1),
                across: Across::Seam,
                curve: &off,
                interval: [0.0, 1.0],
                accuracy: 1e-5,
                ends: [(VertexId::from_raw(0), a), (VertexId::from_raw(1), b)],
            };
            assert!(cone_fence(&k, &c).is_none(), "{sense:?}");
        }
    }

    /// A sphere's circle has its own plane, whatever its size and place: a great circle, one in
    /// between, a small one near a pole. One moved off the sphere by more than the edge's
    /// accuracy, along its axis, across it or in radius, has none, nor is one given where the
    /// caller does not read seams.
    #[test]
    fn a_circle_on_a_sphere_has_its_own_plane_and_one_off_it_none() {
        use scx_curve::Circle;
        use scx_num::units::Length;
        let (big, tol) = (20.0, 1e-5);
        let at = Point3::new(3.0, -2.0, 7.0);
        let ball = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let ball =
            Surface::Sphere(Sphere::new(ball, Length::from_mm(big), Sense::Forward).unwrap());
        // the circles' axis leans to the ball's own
        let axis = Vec3::new(2.0, -1.0, 2.0) / 3.0;
        let across = Vec3::new(1.0, 2.0, 0.0) / 5f64.sqrt();
        // the fence of the circle at height h along the axis, moved by `off` and grown by `more`
        let of = |h: f64, off: Vec3, more: f64, seams: bool| {
            let f = Frame::new(at + axis * h + off, axis, across).unwrap();
            let r = (big * big - h * h).sqrt() + more;
            let curve = Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap());
            let c = Candidate {
                edge: EdgeId::from_raw(0),
                onto: FaceId::from_raw(1),
                across: Across::Seam,
                curve: &curve,
                interval: [0.0, 1.0],
                accuracy: tol,
                ends: [0.0, 1.0].map(|t| (VertexId::from_raw(0), curve.point(t))),
            };
            fence(&ball, &c, seams, None)
        };
        let none = Vec3::new(0.0, 0.0, 0.0);
        for h in [0.0, 5.0, -12.0, 19.9, -19.999_999] {
            let form = of(h, none, 0.0, true).unwrap();
            let (o, n, _) = form.plane().unwrap();
            assert!(n.cross(axis).length() < 1e-14, "{h}: {n:?}");
            assert!(((o - at).dot(axis) - h).abs() < 1e-13, "{h}: {o:?}");
            assert!(of(h, none, 0.0, false).is_none(), "{h}");
            assert!(of(h, across * (2.0 * tol), 0.0, true).is_none(), "{h}");
        }
        assert!(of(12.0, axis * (2.0 * tol), 0.0, true).is_none());
        assert!(of(5.0, none, 2.0 * tol, true).is_none());
        assert!(of(12.0, axis * (0.5 * tol), 0.0, true).is_some());
    }
}
