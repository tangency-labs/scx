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
//! | torus | circle about its axis | the cylinder through the circle about the axis, or the plane square to the axis through it: whichever the torus's normal there is nearer square to |
//! | NURBS extrusion | a ruling (line along the sweep, or a straight spline: row PF2410) | the plane through the line holding the support's normal along it ([`ruling_normal`]) |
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
//! over as off the edge's span. A NURBS support whose net is an extrusion, a lofted wall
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

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_ssi::general::Implicit;
use scx_surface::{Cone, Cylinder, Plane, Surface, Torus};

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
    if let Surface::Cone(k) = support {
        return seams.then(|| cone_fence(k, c)).flatten();
    }
    if let Surface::Nurbs(_) = support {
        // the plane through the ruling holding the normal, as a plane support's line below
        let n = ruling?;
        let (o, d) = straight(c)?;
        let f = Frame::new(o, d.cross(n), n)?;
        return Implicit::of(&Surface::Plane(Plane::new(f)));
    }
    let Surface::Plane(p) = support else {
        return None;
    };
    let frame = p.frame();
    let n = frame.z().as_vec();
    let o = frame.origin();
    let off = |q: scx_num::vector3d::Point3| (q - o).dot(n).abs() <= c.accuracy;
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
    let (a, o) = (f.z().as_vec(), f.origin());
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

/// The fence of a ruling of a cylinder support (row `BL16u`): the plane through the axis
/// and the line. It meets the cylinder in the line and the ruling opposite, a diameter
/// away, which the analytic path's step 4 passes over as off the edge's span.
fn ruling_fence(k: &Cylinder, c: &Candidate<'_>) -> Option<Implicit> {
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
fn straight(c: &Candidate<'_>) -> Option<(scx_num::vector3d::Point3, Vec3)> {
    if let Some(l) = c.curve.as_line() {
        return Some((l.origin(), l.direction().normalized()?.as_vec()));
    }
    let Curve::Nurbs(_) = c.curve else {
        return None;
    };
    let over = scx_num::extent1d::Extent1d::new(c.interval[0], c.interval[1])?;
    c.curve.line_within(over, c.accuracy)
}
