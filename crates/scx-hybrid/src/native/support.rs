// Written for solidcorex. Apache-2.0.
//! Lower bounds against whole supporting surfaces, independent of trims.
use scx_bodyq::{CylinderFace, Nearest, OutwardPlane};
use scx_num::{
    expansion::Expansion,
    interval::Ivl,
    vector3d::{Point3, Vec3},
};
use scx_nurbs_surface::NurbsSurface;

type WeightedNet<'a> = (&'a [[f64; 3]], &'a [f64]);

/// [`control_hull`] of a whole net. A piece cut from a periodic net's copies is read on that net's
/// formula, and where two copies meet it stores only one of their two end rows: its own controls
/// do not hold the surface, so they prove nothing.
pub(super) fn net_beyond(
    n: &NurbsSurface<3>,
    p: Point3,
    w: Point3,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, scx_field::Error> {
    if !core::ptr::eq(n.formula(), n) {
        return Ok(false);
    }
    // Both accessors borrow the same optional rational net.
    let weighted = n
        .weighted_points()
        .zip(n.weights())
        .map(|(h, r)| (h.points(), r.points()));
    control_hull(n.points().points(), weighted, p, w, budget, stop)
}

// Let w be the boundary witness already found and p the query. If every
// control c satisfies (c - w) · (p - w) <= 0, so does every point of the
// spline surface by convexity. The entire surface is then at least
// |p - w| away. This comparison includes equality and needs no tolerance.
pub(super) fn control_hull(
    points: &[[f64; 3]],
    weighted: Option<WeightedNet<'_>>,
    p: Point3,
    w: Point3,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, scx_field::Error> {
    if points.is_empty() || p == w {
        return Ok(false);
    }
    for &c in points {
        scx_field::charge(budget, stop, 1)?;
        if scx_num::predicates::angle_dot_sign(w, c.into(), p).is_gt() {
            return Ok(false);
        }
    }
    // Cartesian P and homogeneous H = r P can be rounded separately.
    // Check both nets. For positive weights the rational surface is a
    // convex combination of H/r. Multiply the inequality by r so we
    // never round H/r back onto the supporting plane.
    if let Some((numerators, weights)) = weighted {
        if numerators.len() != points.len() || weights.len() != points.len() {
            return Ok(false);
        }
        for (&h, &r) in numerators.iter().zip(weights) {
            scx_field::charge(budget, stop, 1)?;
            if !r.is_finite()
                || r <= 0.
                || !h.iter().all(|x| x.is_finite())
                || scx_num::predicates::homogeneous_angle_dot_sign(w, h.into(), r, p).is_gt()
            {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

// The same supporting half-space test for an entire plane. Use both
// stored parametric directions directly. A rounded normal need not be
// exactly perpendicular to either one. This includes a tie on the rim.
pub(super) fn plane_beyond(frame: &scx_num::frame::Frame, p: Point3, w: Point3) -> bool {
    use scx_num::predicates::{angle_dot_sign, dot_sign};
    p != w
        && dot_sign(w, p, frame.x().as_vec()).is_eq()
        && dot_sign(w, p, frame.y().as_vec()).is_eq()
        && angle_dot_sign(w, frame.origin(), p).is_le()
}

fn offset(p: Point3, origin: Point3) -> [Ivl; 3] {
    let delta = |x, y| Ivl::from(x).sub_ulp(Ivl::from(y));
    [
        delta(p.x, origin.x),
        delta(p.y, origin.y),
        delta(p.z, origin.z),
    ]
}

fn norm([x, y, z]: [Ivl; 3]) -> Ivl {
    x.mul_ulp(x)
        .add_ulp(y.mul_ulp(y))
        .add_ulp(z.mul_ulp(z))
        .sqrt_ulp()
}

fn dot([x, y, z]: [Ivl; 3], [u, v, w]: [Ivl; 3]) -> Ivl {
    x.mul_ulp(u).add_ulp(y.mul_ulp(v)).add_ulp(z.mul_ulp(w))
}

fn cross([x, y, z]: [Ivl; 3], [u, v, w]: [Ivl; 3]) -> [Ivl; 3] {
    [
        y.mul_ulp(w).sub_ulp(z.mul_ulp(v)),
        z.mul_ulp(u).sub_ulp(x.mul_ulp(w)),
        x.mul_ulp(v).sub_ulp(y.mul_ulp(u)),
    ]
}

// Signed distance to the supporting plane, even when the projected
// point is too close to a trim to classify it.
pub(super) fn plane(c: OutwardPlane, p: Point3) -> Ivl {
    let normal = c.outward.to_point().to_array().map(Ivl::from);
    dot(offset(p, c.point), normal).div_ulp(norm(normal))
}

// For any nonzero axis a, rho = |(p - origin) x a| / |a|.
// Every point on the trimmed wall is at least |rho - radius| away.
pub(super) fn cylinder(c: CylinderFace, p: Point3) -> Ivl {
    let axis = c.axis.to_point().to_array().map(Ivl::from);
    let radial = norm(cross(offset(p, c.axis_point), axis)).div_ulp(norm(axis));
    radial.sub_ulp(Ivl::from(c.radius.mm()))
}

// A frame can store slightly non-unit, non-orthogonal axes. For the
// matrix A of its columns, B = adj(A) maps the torus to a circular one
// scaled by det(A), since B A = det(A) I. Reversing the sense changes
// only the parametrisation. In these coordinates a closest point shares
// the query's longitude, including the axis tie and the horn pole.
pub(super) fn torus(
    t: &scx_surface::Torus,
    p: Point3,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Ivl, scx_field::Error> {
    scx_field::charge(budget, stop, 1)?;
    let f = t.frame();
    let [x, y, z] = [f.x(), f.y(), f.z()].map(|a| a.as_vec().to_array().map(Ivl::from));
    let [a, b, c] = [cross(y, z), cross(z, x), cross(x, y)];
    let det = dot(x, a);
    if !det.is_positive() {
        return Ok(Ivl::whole());
    }
    // Every squared length ratio under B lies between the extreme
    // eigenvalues of B B^T. Enclose them by the three Gershgorin discs.
    // The same bounds on lengths apply after minimising over the torus.
    let disc = |r, s, t| {
        let radius = Ivl::from(dot(r, s).mag())
            .add_ulp(Ivl::from(dot(r, t).mag()))
            .hi;
        dot(r, r).add_ulp(Ivl::new(-radius, radius))
    };
    let stretch = disc(a, b, c)
        .hull(disc(b, a, c))
        .hull(disc(c, a, b))
        .sqrt_ulp();
    let delta = offset(p, f.origin());
    let [u, v, h] = [a, b, c].map(|row| dot(row, delta));
    let rho = u.square().add_ulp(v.square()).sqrt_ulp();
    Ok(rho
        .sub_ulp(det.mul_ulp(Ivl::from(t.major().mm())))
        .square()
        .add_ulp(h.square())
        .sqrt_ulp()
        .sub_ulp(det.mul_ulp(Ivl::from(t.minor().mm())))
        .div_ulp(stretch))
}

// Exact squared distance transverse to a coordinate axis. With the
// zero axis include every component, even a subnormal axial offset.
fn squared_offset(p: Point3, q: Point3, axis: Vec3) -> Expansion {
    p.to_array()
        .into_iter()
        .zip(q.to_array())
        .zip(axis.to_array())
        .filter(|&(_, z)| z == 0.)
        .fold(Expansion::default(), |sum, ((a, b), _)| {
            let t = Expansion::difference(a, b);
            sum.add(&t.mul(&t))
        })
}

// A full cylinder can tie a witness on another face along a generator.
// For an exactly coordinate-aligned axis z, x perpendicular to z and
// y = z cross x, the transverse basis scales both directions by |x|.
// Prove |x| >= 1 even if its rounded squared length is exactly one.
// Then any interior point is at least radius - radial_distance from p.
pub(super) fn cylinder_tie(c: &scx_surface::Cylinder, p: Point3, w: Point3, d: f64) -> bool {
    use scx_num::predicates::dot_sign;
    if !p.is_finite() || !w.is_finite() || !d.is_finite() || d < 0. {
        return false;
    }
    let frame = c.frame();
    let (x, z) = (frame.x().as_vec(), frame.z().as_vec());
    let mut nonzero = z.to_array().into_iter().filter(|&a| a != 0.);
    if !nonzero.next().is_some_and(|a| a.abs() == 1.) || nonzero.next().is_some() || x.dot(z) != 0.
    {
        return false;
    }
    // x + z is exact because the vectors have disjoint components.
    if dot_sign(z.to_point(), x.to_point(), x + z).is_lt() {
        return false;
    }
    // Require rho + D <= R, with D the larger of the reported distance
    // and the distance to the stored witness. Squaring gives
    // s = R² - rho² - D² >= 2 rho D. Check its sign before squaring again.
    let rho2 = squared_offset(p, frame.origin(), z);
    let witness2 = squared_offset(p, w, Vec3::ZERO);
    let reported = Expansion::of(d);
    let reported2 = reported.mul(&reported);
    let d2 = if reported2.sub(&witness2).sign() > 0 {
        reported2
    } else {
        witness2
    };
    let r = Expansion::of(c.radius().mm());
    let s = r.mul(&r).sub(&rho2).sub(&d2);
    s.sign() >= 0 && s.mul(&s).sub(&rho2.mul(&d2).mul(&Expansion::of(4.))).sign() >= 0
}

// The entire supporting sphere is a superset of any trim. Preserve
// exact coordinate-axis distances, including the centre and both poles.
pub(super) fn sphere(s: &scx_surface::Sphere, p: Point3) -> Ivl {
    let c = s.frame().origin();
    let r = s.radius().mm();
    let mut nonzero = p
        .to_array()
        .into_iter()
        .zip(c.to_array())
        .filter(|(a, b)| a != b);
    let (x, y) = nonzero.next().unwrap_or((0., 0.));
    if nonzero.next().is_none() {
        let d = Ivl::difference(x.max(y), x.min(y));
        if d.lo == d.hi {
            return Ivl::difference(d.lo, r);
        }
    }
    norm(offset(p, c)).sub_ulp(Ivl::from(r))
}

// A great-circle arc can itself attain the minimum over the complete
// sphere. The kernel already compared its foot with both endpoints.
// Never assume that a removed pole or the rest of that circle is present.
pub(super) fn radial_edge(
    face: scx_brep::Face<'_>,
    s: &scx_surface::Sphere,
    p: Point3,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, scx_field::Error> {
    for use_ in face.uses() {
        scx_field::charge(budget, stop, 1)?;
        let edge = use_.edge();
        if let scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(circle),
            interval,
        } = edge.shape()
            && edge.geometry().accuracy.is_none()
            && circle.frame().origin() == s.frame().origin()
            && circle.radius() == s.radius()
        {
            if circle.covers_radial_foot(p, interval) {
                return Ok(true);
            }
            // STEP can put the retained pole exactly at the start of
            // the meridian. The edge search compares the stored vertex.
            if circle.radial_endpoint_at_zero(p, interval) {
                let vertex = if interval.min() == 0. {
                    edge.start()
                } else {
                    edge.end()
                };
                if vertex.accuracy().is_none() && vertex.point() == circle.point(0.) {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

// At a sphere pole the end arc of its parameterisation continues.
// Bound every point of that continuation over one full longitude turn,
// including the pole itself. The width cap limits the search only.
pub(super) fn pole_band(face: scx_brep::Face<'_>) -> Option<scx_num::extent3d::Extent3d> {
    use scx_num::{extent2d::Extent2d, extent3d::Extent3d};
    use scx_nurbs_surface::ParamAxis::V;
    let mut band: Option<Extent3d> = None;
    for (end, above) in [(0., true), (1., false)] {
        let mut extra = 0_f64;
        for u in face.uses() {
            if u.geom().overrun(V, end, above, 0.).is_none() {
                extra = extra.max(u.geom().overrun(V, end, above, 8. * f64::EPSILON)?);
            }
        }
        if extra > 0. {
            let (lo, hi) = if above {
                (-extra, 0.)
            } else {
                (1., (1. + extra).next_up())
            };
            let strip = face
                .surface()
                .box_over(Extent2d::from_bounds(0., lo, 1., hi)?)?;
            band = Some(band.map_or(strip, |b| b.union(strip)));
        }
    }
    let band = band?;
    band.is_contained_by(&face.surface_box()?, 0.)
        .then_some(band)
}

// Account for the rim's recorded deviation and the coincidence zone.
// Recompute an upper endpoint for distance to the *other* witness from
// its coordinates, also retaining the kernel's distance if larger.
pub(super) fn farther(gap: Ivl, p: Point3, hit: &Nearest, zone: f64, rim: f64) -> bool {
    gap.is_finite() && upper(p, hit, zone, rim).is_some_and(|limit| gap.mig() > limit)
}

pub(super) fn upper(p: Point3, hit: &Nearest, zone: f64, rim: f64) -> Option<f64> {
    let witness = norm(offset(p, hit.point));
    let limit = Ivl::from(witness.hi.max(hit.distance.mm()))
        .add_ulp(Ivl::from(zone))
        .add_ulp(Ivl::from(rim));
    (witness.is_finite() && limit.is_finite()).then_some(limit.hi)
}
