// Written for solidcorex. Apache-2.0.
//! Lower bound against a whole analytic support, independent of trims.
use scx_bodyq::{CylinderFace, Nearest, OutwardPlane};
use scx_num::{interval::Ivl, vector3d::Point3};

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

// Signed distance to the supporting plane, even when the projected
// point is too close to a trim to classify it.
pub(super) fn plane(c: OutwardPlane, p: Point3) -> Ivl {
    let [x, y, z] = offset(p, c.point);
    let normal = c.outward.to_point().to_array().map(Ivl::from);
    let [u, v, w] = normal;
    x.mul_ulp(u)
        .add_ulp(y.mul_ulp(v))
        .add_ulp(z.mul_ulp(w))
        .div_ulp(norm(normal))
}

// For any nonzero axis a, rho = |(p - origin) x a| / |a|.
// Every point on the trimmed wall is at least |rho - radius| away.
pub(super) fn cylinder(c: CylinderFace, p: Point3) -> Ivl {
    let [x, y, z] = offset(p, c.axis_point);
    let axis = c.axis.to_point().to_array().map(Ivl::from);
    let [u, v, w] = axis;
    let cross = [
        y.mul_ulp(w).sub_ulp(z.mul_ulp(v)),
        z.mul_ulp(u).sub_ulp(x.mul_ulp(w)),
        x.mul_ulp(v).sub_ulp(y.mul_ulp(u)),
    ];
    let radial = norm(cross).div_ulp(norm(axis));
    radial.sub_ulp(Ivl::from(c.radius.mm()))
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
            && circle.covers_radial_foot(p, interval)
        {
            return Ok(true);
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
    let witness = norm(offset(p, hit.point));
    let limit = Ivl::from(witness.hi.max(hit.distance.mm()))
        .add_ulp(Ivl::from(zone))
        .add_ulp(Ivl::from(rim));
    gap.is_finite() && witness.is_finite() && limit.is_finite() && gap.mig() > limit.hi
}
