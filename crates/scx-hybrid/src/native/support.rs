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

// A stored frame A can differ slightly from an orthogonal matrix.
// The Gershgorin discs of AᵀA enclose every squared stretch, including
// the effect of non-orthogonal columns. Preserve signed permutations.
fn squared_stretch(f: &scx_num::frame::Frame) -> Ivl {
    if f.signed_axis_offsets(f.origin()).is_some() {
        return Ivl::from(1.);
    }
    let [x, y, z] = [f.x(), f.y(), f.z()].map(|a| a.as_vec().to_array().map(Ivl::from));
    gram_bounds([x, y, z])
}

pub(super) fn gram_bounds([x, y, z]: [[Ivl; 3]; 3]) -> Ivl {
    let disc = |r, s, t| {
        let radius = Ivl::from(dot(r, s).mag())
            .add_ulp(Ivl::from(dot(r, t).mag()))
            .hi;
        dot(r, r).add_ulp(Ivl::new(-radius, radius))
    };
    disc(x, y, z).hull(disc(y, x, z)).hull(disc(z, x, y))
}

// The error a distance may carry beside the body's resolution: the travel
// `BrepSolid::metered_only` admits for a trim past its net.
pub(super) fn admitted(zone: f64) -> f64 {
    zone / 1024.
}

fn within(by: Ivl, zone: f64) -> bool {
    by.is_finite() && by.mag() <= admitted(zone)
}

// For a sphere these are the radii of A(r u), |u| = 1. A cylinder's
// distance to its axis is min_h |A(r u, h)|, |u| = 1 in two dimensions.
// Every height gives the same lower bound and h = 0 gives the upper.
fn radii(f: &scx_num::frame::Frame, radius: f64) -> Ivl {
    let squared = squared_stretch(f);
    if squared == Ivl::from(1.) {
        Ivl::from(radius)
    } else {
        Ivl::from(radius).mul_ulp(squared.sqrt_ulp())
    }
}

// For any nonzero axis a, rho = |(p - origin) x a| / |a|.
fn axis_distance(c: CylinderFace, p: Point3) -> Ivl {
    let axis = c.axis.to_point().to_array().map(Ivl::from);
    norm(cross(offset(p, c.axis_point), axis)).div_ulp(norm(axis))
}

pub(super) fn cylinder(c: CylinderFace, frame: &scx_num::frame::Frame, p: Point3) -> Ivl {
    axis_distance(c, p).sub_ulp(radii(frame, c.radius.mm()))
}

// A frame can store slightly non-unit, non-orthogonal axes. For the
// matrix A of its columns, B = adj(A) maps the query to frame coordinates
// scaled by det(A), since B A = det(A) I. Lengths under B change by a
// factor in stretch. These bounds also apply after minimising distance.
struct Meridian {
    rho: Ivl,
    h: Ivl,
    det: Ivl,
    stretch: Ivl,
}

fn meridian(f: &scx_num::frame::Frame, p: Point3) -> Option<Meridian> {
    let [x, y, z] = [f.x(), f.y(), f.z()].map(|a| a.as_vec().to_array().map(Ivl::from));
    let [a, b, c] = [cross(y, z), cross(z, x), cross(x, y)];
    let det = dot(x, a);
    if !det.is_positive() {
        return None;
    }
    // Every squared length ratio under B lies between the extreme
    // eigenvalues of B B^T. Enclose them by the three Gershgorin discs.
    let stretch = gram_bounds([a, b, c]).sqrt_ulp();
    let delta = offset(p, f.origin());
    let [u, v, h] = [a, b, c].map(|row| dot(row, delta));
    let rho = u.square().add_ulp(v.square()).sqrt_ulp();
    Some(Meridian {
        rho,
        h,
        det,
        stretch,
    })
}

// A lower bound for both nappes, even if the face runs past the apex.
// In scaled frame coordinates the residual rho - |det r + k h| vanishes
// on the cone and is sqrt(1 + k^2)-Lipschitz. The upper end of stretch
// bounds the operator norm of the adjugate.
pub(super) fn cone(
    c: &scx_surface::Cone,
    p: Point3,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Ivl, scx_field::Error> {
    scx_field::charge(budget, stop, 1)?;
    let Some(m) = meridian(c.frame(), p) else {
        return Ok(Ivl::whole());
    };
    let k = Ivl::from(c.slope() * c.sense().sign());
    let radius = m
        .det
        .mul_ulp(Ivl::from(c.radius().mm()))
        .add_ulp(k.mul_ulp(m.h));
    let scale = m
        .stretch
        .mul_ulp(Ivl::from(1.).add_ulp(k.square()).sqrt_ulp());
    Ok(m.rho
        .sub_ulp(Ivl::new(radius.mig(), radius.mag()))
        .div_ulp(scale))
}

// In the scaled frame the torus is circular. Reversing the sense changes
// only the parametrisation. A closest point shares the query's longitude,
// including the axis tie and the horn pole.
pub(super) fn torus(
    t: &scx_surface::Torus,
    p: Point3,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Ivl, scx_field::Error> {
    scx_field::charge(budget, stop, 1)?;
    let Some(m) = meridian(t.frame(), p) else {
        return Ok(Ivl::whole());
    };
    Ok(m.rho
        .sub_ulp(m.det.mul_ulp(Ivl::from(t.major().mm())))
        .square()
        .add_ulp(m.h.square())
        .sqrt_ulp()
        .sub_ulp(m.det.mul_ulp(Ivl::from(t.minor().mm())))
        .div_ulp(m.stretch))
}

// Whether an exterior foot on this ring or horn leaves only the searched rim.
//
// On a round torus T the nearest places form one connected set, so none is
// inside the trim. A signed axis frame stores T itself. Any other frame is
// A = Q P with Q orthogonal and every stretch of P within s of 1 (the polar
// form), so a stored point is within s (R + r) of Q T's. The kernel reads the
// foot through the transpose of A: that is the exact foot on Q T of a point
// within s |p - o| of p. Taking both to Q T and back, no interior
// minimum beats the rim by more than 2 s (R + r + |p - o|). A tied one can
// lie inside the trim.
//
// At a horn's pole every meridian runs along the axis, so a height other than
// zero gives a descent there. A pole on the rim has been searched.
pub(super) fn torus_rim_only(t: &scx_surface::Torus, p: Point3, zone: f64) -> bool {
    let f = t.frame();
    let height = if let Some(d) = f.signed_axis_offsets(p) {
        d.z
    } else {
        let d = offset(p, f.origin());
        let reach = norm(d)
            .add_ulp(Ivl::from(t.major().mm()))
            .add_ulp(Ivl::from(t.minor().mm()));
        let bend = squared_stretch(f).sqrt_ulp().sub_ulp(Ivl::from(1.));
        if !within(Ivl::from(2.).mul_ulp(bend).mul_ulp(reach), zone) {
            return false;
        }
        dot(d, f.z().as_vec().to_array().map(Ivl::from))
    };
    t.major() > t.minor() || (t.pole().is_some() && height.mig() > 0.)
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
// exact coordinate-axis distances, including the centre and both poles,
// only where the radius is exact in world coordinates.
pub(super) fn sphere(s: &scx_surface::Sphere, p: Point3) -> Ivl {
    from_sphere(s, p, radii(s.frame(), s.radius().mm()))
}

fn from_sphere(s: &scx_surface::Sphere, p: Point3, r: Ivl) -> Ivl {
    let c = s.frame().origin();
    let mut nonzero = p
        .to_array()
        .into_iter()
        .zip(c.to_array())
        .filter(|(a, b)| a != b);
    let (x, y) = nonzero.next().unwrap_or((0., 0.));
    if nonzero.next().is_none() {
        let d = Ivl::difference(x.max(y), x.min(y));
        if d.lo == d.hi && r.lo == r.hi {
            return Ivl::difference(d.lo, r.lo);
        }
    }
    norm(offset(p, c)).sub_ulp(r)
}

// Whether the nominal sphere stands for the stored one at the admitted error.
fn round_sphere(s: &scx_surface::Sphere, zone: f64) -> bool {
    let r = s.radius().mm();
    within(radii(s.frame(), r).sub_ulp(Ivl::from(r)), zone)
}

// Whether the entire supporting sphere has no point nearer than `d`. A tie
// with the nominal sphere counts where that stands for the stored one.
pub(super) fn sphere_beyond(s: &scx_surface::Sphere, p: Point3, d: f64, zone: f64) -> bool {
    let gap = if round_sphere(s, zone) {
        from_sphere(s, p, Ivl::from(s.radius().mm()))
    } else {
        sphere(s, p)
    };
    gap.is_finite() && gap.mig() >= d
}

// Write the support as r B u with |u| = 1. For a cylinder first
// project off the free axis, so B is the projected pair of columns.
// As in radii(), the eigenvalues of G = BᵀB stay in [a, b] for both
// shapes. Let x be the query offset, projected the same way.
//
// At an interior minimum Bᵀx = r(G - λI)u. The tangent second
// derivative gives λ <= b. A distinct tie v needs λ >= a: the
// squared distance change is r² (v-u)ᵀ(G-λI)(v-u), plus any squared
// axial displacement. Hence sqrt(a) |x| <= |Bᵀx| <= r (b-a).
// Outside this band a smooth interior minimum cannot have a tie.
fn isolated(frame: &scx_num::frame::Frame, radius: f64, rho: Ivl, zone: f64) -> bool {
    let g = squared_stretch(frame);
    if !g.is_finite() || !g.is_positive() || !rho.is_finite() {
        return false;
    }
    let band = Ivl::difference(g.hi, g.lo)
        .mul_ulp(Ivl::from(radius))
        .div_ulp(g.sqrt_ulp());
    band.is_finite() && rho.lo > zone.max(band.hi)
}

pub(super) fn cylinder_isolated(
    c: CylinderFace,
    frame: &scx_num::frame::Frame,
    p: Point3,
    zone: f64,
) -> bool {
    isolated(frame, c.radius.mm(), axis_distance(c, p), zone)
}

pub(super) fn sphere_isolated(s: &scx_surface::Sphere, p: Point3, zone: f64) -> bool {
    let f = s.frame();
    isolated(f, s.radius().mm(), norm(offset(p, f.origin())), zone)
}

// A great-circle arc can itself attain the minimum over the complete
// sphere. The kernel already compared its foot with both endpoints.
// Never assume that a removed pole or the rest of that circle is present.
pub(super) fn radial_edge(
    face: scx_brep::Face<'_>,
    s: &scx_surface::Sphere,
    p: Point3,
    zone: f64,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, scx_field::Error> {
    // The circle checks prove their own frame. The stored sphere's radii can
    // differ from the circle's by the stretch of its own frame, so the arc's
    // foot is a nearest point of the sphere to within that difference.
    if !round_sphere(s, zone) {
        return Ok(false);
    }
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
