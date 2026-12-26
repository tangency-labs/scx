// Written for solidcorex. Apache-2.0.
//! Lower bound against a whole analytic support, independent of trims.
use scx_bodyq::{CylinderFace, Nearest, OutwardPlane};
use scx_num::{
    expansion::Expansion,
    interval::Ivl,
    vector3d::{Point3, Vec3},
};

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

fn cross_norm([x, y, z]: [Ivl; 3], [u, v, w]: [Ivl; 3]) -> Ivl {
    norm([
        y.mul_ulp(w).sub_ulp(z.mul_ulp(v)),
        z.mul_ulp(u).sub_ulp(x.mul_ulp(w)),
        x.mul_ulp(v).sub_ulp(y.mul_ulp(u)),
    ])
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
    let radial = cross_norm(offset(p, c.axis_point), axis).div_ulp(norm(axis));
    radial.sub_ulp(Ivl::from(c.radius.mm()))
}

// A lower bound for both nappes, even if the face runs past the apex.
// In frame coordinates the residual rho - |r + k h| vanishes on the
// cone and is sqrt(1 + k^2)-Lipschitz. Use the adjugate B of the stored
// frame instead of treating its axes as exactly orthonormal. This scales
// all three coordinates and r by the determinant. The largest absolute
// row sum of B B^T bounds the squared operator norm of B.
pub(super) fn cone(
    c: &scx_surface::Cone,
    p: Point3,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Ivl, scx_field::Error> {
    scx_field::charge(budget, stop, 1)?;
    let f = c.frame();
    let [x, y, z] = [f.x(), f.y(), f.z()].map(|v| v.as_vec().map(Ivl::from));
    let rows = [y.cross(z), z.cross(x), x.cross(y)];
    let mut norm2 = 0_f64;
    for a in rows {
        let sum = rows
            .into_iter()
            .fold(Ivl::from(0.), |s, b| s + Ivl::from(a.dot(b).mag()));
        norm2 = norm2.max(sum.hi);
    }
    let delta = Vec3::from(offset(p, f.origin()));
    let [u, v, h] = rows.map(|a| a.dot(delta));
    let k = Ivl::from(c.slope() * c.sense().sign());
    let radius = Ivl::from(c.radius().mm()) * x.dot(rows[0]) + k * h;
    let rho = (u.square() + v.square()).sqrt();
    let scale = (Ivl::from(norm2) * (Ivl::from(1.) + k.square())).sqrt();
    Ok((rho - Ivl::new(radius.mig(), radius.mag())).div_ulp(scale))
}

// For a ring or horn every parallel has nonnegative radius, so a
// closest point shares the query's longitude (any one on the axis).
// In that meridian the support is a circle centred at (major, 0).
// Its signed gap includes the inside of the tube and the horn pole.
pub(super) fn torus(
    t: &scx_surface::Torus,
    p: Point3,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Ivl, scx_field::Error> {
    scx_field::charge(budget, stop, 1)?;
    let delta = offset(p, t.frame().origin());
    let axis = t.frame().z().as_vec().to_array().map(Ivl::from);
    let length = norm(axis);
    let rho = cross_norm(delta, axis).div_ulp(length);
    let height = dot(delta, axis).div_ulp(length);
    Ok(rho
        .sub_ulp(Ivl::from(t.major().mm()))
        .square()
        .add_ulp(height.square())
        .sqrt_ulp()
        .sub_ulp(Ivl::from(t.minor().mm())))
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
            && circle.covers_radial_foot(p, interval)
        {
            return Ok(true);
        }
    }
    Ok(false)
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
