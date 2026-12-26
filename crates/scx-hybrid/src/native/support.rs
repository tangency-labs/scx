// Written for solidcorex. Apache-2.0.
//! Lower bounds against whole supporting surfaces, independent of trims.
use scx_bodyq::{CylinderFace, Nearest, OutwardPlane};
use scx_num::{interval::Ivl, vector3d::Point3};

type WeightedNet<'a> = (&'a [[f64; 3]], &'a [f64]);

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

// Upper bound on the distance in the coordinates perpendicular to
// a coordinate axis (all coordinates if the axis is zero). Keep an
// exact difference instead of squaring a one-component displacement.
fn one_component(p: Point3, q: Point3, axis: scx_num::vector3d::Vec3) -> Option<f64> {
    let mut components = p
        .to_array()
        .into_iter()
        .zip(q.to_array())
        .zip(axis.to_array())
        .filter(|&((a, b), z)| z == 0. && a != b);
    let ((a, b), _) = components.next().unwrap_or_default();
    let upper = Ivl::difference(a, b).mag();
    (components.next().is_none() && upper.is_finite()).then_some(upper)
}

// A full cylinder can tie a witness on another face along a generator.
// For an exactly coordinate-aligned axis z, x perpendicular to z and
// y = z cross x, the transverse basis scales both directions by |x|.
// Prove |x| >= 1 even if its rounded squared length is exactly one.
// Then any interior point is at least radius - radial_distance from p.
pub(super) fn cylinder_tie(c: &scx_surface::Cylinder, p: Point3, w: Point3, d: f64) -> bool {
    use scx_num::{predicates::dot_sign, vector3d::Vec3};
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
    let Some(radial) = one_component(p, frame.origin(), z) else {
        return false;
    };
    let Some(witness) = one_component(p, w, Vec3::ZERO) else {
        return false;
    };
    let gap = Ivl::difference(c.radius().mm(), radial);
    gap.is_finite() && gap.lo >= d.max(witness)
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

// Enclose the actual trimmed chart, including the pole of a horn.
// Across a broad longitude interval the first box may fill the hole
// of a ring. Narrow it in u only, keeping both copies of every cut.
// The limits bound each enclosure to three turns per axis and the
// search to 31 boxes. Any unresolved strip keeps the question open.
pub(super) fn torus_farther(
    surface: &scx_surface::Surface,
    cover: scx_num::extent2d::Extent2d,
    p: Point3,
    through: f64,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, scx_field::Error> {
    use scx_num::extent2d::Extent2d;
    if !matches!(surface, scx_surface::Surface::Torus(_))
        || cover.x_min() < -1.
        || cover.x_max() > 2.
        || cover.y_min() < -1.
        || cover.y_max() > 2.
    {
        return Ok(false);
    }
    let query = scx_num::vector3d::Vec3::from(p.to_array().map(Ivl::from));
    let mut cells = vec![(cover, 0)];
    while let Some((uv, depth)) = cells.pop() {
        scx_field::charge(budget, stop, 1)?;
        // The jet encloses positions via the analytic formula. The
        // independent arc box can be tighter across an entire turn.
        // Either lower bound suffices, including on the final strip.
        if let Some(jet) = surface.jet1_over(uv) {
            let r = jet.p - query;
            let gap = (r.x.square() + r.y.square() + r.z.square()).sqrt_ulp().lo;
            if gap.is_finite() && gap > through {
                continue;
            }
        }
        scx_field::charge(budget, stop, 1)?;
        if let Some(bounds) = surface.box_over_whole_arcs(uv) {
            let gap = bounds.separation_lower(p);
            if gap.is_finite() && gap > through {
                continue;
            }
        }
        let m = uv.mid().x;
        if depth == 4 || !(uv.x_min() < m && m < uv.x_max()) {
            return Ok(false);
        }
        for (a, b) in [(m, uv.x_max()), (uv.x_min(), m)] {
            let Some(strip) = Extent2d::from_bounds(a, uv.y_min(), b, uv.y_max()) else {
                return Ok(false);
            };
            cells.push((strip, depth + 1));
        }
    }
    Ok(true)
}
