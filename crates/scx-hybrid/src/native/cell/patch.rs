// Written for solidcorex. Apache-2.0.
//! Bounds from retained orthogonal feet on an analytic patch or its rim.
use super::{Aabb, BrepSolid, Extent3d, Ivl, differences, norm_lower, norm3_upper};
use scx_bodyq::cylinder_face;
use scx_brep::{Edge, EdgeShape, Face, FaceSide, UvSide};
use scx_num::{
    extent2d::Extent2d,
    frame::{Frame, Sense},
    vector3d::{Point3, UnitVec3, Vec3},
};
use scx_surface::Surface;

pub(super) struct Patch {
    pub(super) distance: Ivl,
    pub(super) center_upper: f64,
}

fn local(cell: Aabb, frame: &Frame) -> Option<[Ivl; 3]> {
    // Two opposite corners suffice only for a signed permutation.
    let [a, b] = cell.corners();
    let a = frame.signed_axis_offsets(a)?;
    let b = frame.signed_axis_offsets(b)?;
    Some([a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z)])
}

fn oriented(d: Ivl, positive: bool) -> Ivl {
    if positive { d } else { Ivl::new(-d.hi, -d.lo) }
}

// A rounded frame normal need not be exactly perpendicular to the
// stored u and v directions. Form their own normal and dual basis.
fn plane(cell: Aabb, mid: Point3, f: &Frame) -> Option<(Ivl, Ivl, Ivl, f64)> {
    if let Some([x, y, z]) = local(cell, f) {
        return Some((z, x, y, f.signed_axis_offsets(mid)?.z.mag()));
    }
    let basis = |a: UnitVec3| Vec3::from(a.as_vec().to_array().map(Ivl::from));
    let (x, y) = (basis(f.x()), basis(f.y()));
    let n = x.cross(y);
    let square = n.dot(n);
    if n.dot(basis(f.z())).lo <= 0. || square.lo <= 0. {
        return None;
    }
    let length = square.sqrt_ulp();
    let origin = Extent3d::from_point(f.origin())?;
    let q = Vec3::from(differences(cell, origin));
    let p = mid.to_array();
    let c = Vec3::from(differences(Aabb { min: p, max: p }, origin));
    let u = q.dot(y.cross(n)).div_ulp(square);
    let v = q.dot(n.cross(x)).div_ulp(square);
    Some((
        q.dot(n).div_ulp(length),
        u,
        v,
        c.dot(n).div_ulp(length).mag(),
    ))
}

fn radial(x: Ivl, y: Ivl) -> Ivl {
    Ivl::new(
        norm_lower([x.mig(), y.mig(), 0.]),
        norm3_upper([x.mag(), y.mag(), 0.]),
    )
}

// Invert radial directions in the cylindrical chart. As in
// Arcs::of_direction, rotate into each possible quarter, then about its
// diagonal. tan(psi/2) = (y-x)/(sqrt(2)*rho + x + y). This is a rational
// arc parameter, not radius times angle. Keep both sides of any break.
fn arc(x: Ivl, y: Ivl, rho: Ivl, span: f64) -> Option<Ivl> {
    if rho.lo <= 0. {
        return None;
    }
    let root = Ivl::from(2.).sqrt_ulp();
    let rate = root.sub_ulp(Ivl::from(1.)).mul_ulp(Ivl::from(2.));
    let mut all: Option<Ivl> = None;
    let (nx, ny) = (oriented(x, false), oriented(y, false));
    for (a, b, mid) in [(x, y, 0.5), (y, nx, 1.5), (nx, ny, 2.5), (ny, x, 3.5)] {
        if a.hi < 0. || b.hi < 0. {
            continue;
        }
        let a = Ivl::new(a.lo.max(0.), a.hi);
        let b = Ivl::new(b.lo.max(0.), b.hi);
        let denom = rho.mul_ulp(root).add_ulp(a).add_ulp(b);
        let tau = b.sub_ulp(a).div_ulp(denom);
        let u = Ivl::from(mid)
            .add_ulp(tau.div_ulp(rate))
            .mul_ulp(Ivl::from(span));
        if !u.is_finite() {
            return None;
        }
        all = Some(all.map_or(u, |prev| prev.hull(u)));
    }
    all
}

// Upper bound by a whole family of points on the stored rim. Only use
// feet whose entire parameter range lies in the actual edge interval.
pub(super) fn edge_upper(cell: Aabb, edge: Edge<'_>) -> Option<f64> {
    use core::f64::consts::{PI, TAU};
    use scx_curve::Curve;
    use scx_num::trig::Trig;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let covers = |t: Ivl| t.is_finite() && interval.min() <= t.lo && t.hi <= interval.max();
    let (a, b) = match curve {
        Curve::Line(line) => {
            let [x, y, z] = differences(cell, Extent3d::from_point(line.origin())?);
            let (u, v, w, d) = match line.direction().to_array() {
                [s, 0., 0.] => (x, y, z, s),
                [0., s, 0.] => (y, z, x, s),
                [0., 0., s] => (z, x, y, s),
                _ => return None,
            };
            if !covers(u.div_ulp(Ivl::from(d))) {
                return None;
            }
            (v, w)
        }
        Curve::Circle(c) => {
            let [x, y, z] = local(cell, c.frame())?;
            let y = oriented(y, c.sense() == Sense::Forward);
            let rho = radial(x, y);
            if rho.lo <= 0. {
                return None;
            }
            // Avoid the principal angle cut along the negative x axis.
            let angle = if x.hi < 0. {
                Ivl::atan2(oriented(y, false), oriented(x, false))
                    .add_ulp(Ivl::new(PI.next_down(), PI.next_up()))
            } else {
                Ivl::atan2(y, x)
            };
            let turn = Ivl::new(TAU.next_down(), TAU.next_up());
            if ![angle, angle.add_ulp(turn), angle.sub_ulp(turn)]
                .into_iter()
                .any(covers)
            {
                return None;
            }
            (rho.sub_ulp(Ivl::from(c.radius().mm())), z)
        }
        _ => return None,
    };
    Some(norm3_upper([a.mag(), b.mag(), 0.]))
}

// A closed cylindrical face can span its own chart cut. Prove that
// no trim can enter (0, period) x v. Inside at a single meridian then
// proves the whole open strip by connectedness, including every radial
// direction by closure. A vertical trim anywhere inside the turn rules
// this proof out, even if its three-dimensional edge resembles a seam.
fn clear_turn(face: Face<'_>, period: f64, v: Ivl) -> bool {
    face.uses().all(|u| {
        let scx_brep::UseGeom::Pcurve { curve, .. } = u.geom() else {
            return false;
        };
        misses_strip(curve, period, v)
    })
}

fn misses_strip(curve: &scx_curve::Curve2, period: f64, v: Ivl) -> bool {
    use scx_curve::{AngleAxis, Curve2};
    let outside = |h| h < v.lo || h > v.hi;
    match curve {
        Curve2::AngleLine(a) => a.axis() == AngleAxis::U && a.rate() == 0. && outside(a.other()),
        Curve2::Line(l) => {
            let o = l.origin();
            let d = l.direction();
            // Only admit the actual ends. A line beyond them can lift
            // by a period to a meridian strictly inside the strip.
            (d.x == 0. && (o.x == 0. || o.x == period)) || (d.y == 0. && outside(o.y))
        }
        _ => false,
    }
}

// A spatial seam needs no separate exclusion if the entire straight
// line is proved to lie on this very cylinder. Check the stored origin
// and direction in an exact signed coordinate frame.
pub(super) fn on_wall(face: Face<'_>, edge: Edge<'_>) -> bool {
    let Surface::Cylinder(c) = face.surface() else {
        return false;
    };
    let EdgeShape::Curve {
        curve: scx_curve::Curve::Line(line),
        ..
    } = edge.shape()
    else {
        return false;
    };
    let Some(o) = c.frame().signed_axis_offsets(line.origin()) else {
        return false;
    };
    let d = c.frame().dir_to_local(line.direction());
    o.x == Ivl::from(c.radius().mm()) && o.y == Ivl::from(0.) && d.x == 0. && d.y == 0.
}

impl BrepSolid {
    // Retain a full-support range only if every nearest foot is
    // represented by the face. The caller charged the rim before entry.
    pub(super) fn retained_patch(&self, cell: Aabb, face: Face<'_>) -> Option<Patch> {
        let [a, b] = cell.corners();
        let mid = Point3::new(a.x.midpoint(b.x), a.y.midpoint(b.y), a.z.midpoint(b.z));
        let (d, u, v, center) = match face.surface() {
            Surface::Plane(p) => {
                let (z, x, y, d) = plane(cell, mid, p.frame())?;
                let inside = face.shell(FaceSide::Back).region().is_solid();
                (oriented(z, inside), x, y, d)
            }
            Surface::Cylinder(c) => {
                let [x, y, z] = local(cell, c.frame())?;
                let rho = radial(x, y);
                let v = oriented(z, c.sense() == Sense::Forward);
                let u = if clear_turn(face, c.arcs().length(), v) {
                    Ivl::from(c.arcs().span())
                } else {
                    arc(x, y, rho, c.arcs().span())?
                };
                let wall = cylinder_face(&self.body, face.id()).ok()?;
                let d = rho.sub_ulp(Ivl::from(wall.radius.mm()));
                let p = c.frame().signed_axis_offsets(mid)?;
                let center = radial(p.x, p.y).sub_ulp(Ivl::from(wall.radius.mm()));
                (oriented(d, wall.material_toward_axis), u, v, center.mag())
            }
            _ => return None,
        };
        let uv = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
        (d.is_finite() && face.side_of_cell(uv) == Some(UvSide::Inside)).then_some(Patch {
            distance: d,
            center_upper: center,
        })
    }
}

#[test]
fn periodic_meridians_can_cut_the_inner_strip() -> Result<(), scx_curve::CurveError> {
    use scx_curve::{Curve2, Line2};
    use scx_num::vector2d::{Point2, Vec2};
    let misses = |u| {
        let line = Line2::new(Point2::new(u, 0.), Vec2::new(0., 1.))?;
        Ok::<_, scx_curve::CurveError>(misses_strip(&Curve2::Line(line), 8., Ivl::new(1., 2.)))
    };
    assert!(misses(0.)? && misses(8.)?);
    for u in [-4., 4., 12., 8_f64.next_up()] {
        assert!(!misses(u)?);
    }
    Ok(())
}
