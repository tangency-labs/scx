// Written for solidcorex. Apache-2.0.
//! Point queries on finite 3D triangles. Ray classification uses exact signs.
//! Distance bounds refer to the supplied coordinates, in their original units.
use scx_num::{
    interval::Ivl,
    predicates::{orient2d, orient2d_perturbed, orient3d},
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use std::cmp::Ordering::{self, Equal};

fn edges<T: Copy>([a, b, c]: [T; 3]) -> [(T, T); 3] {
    [(a, b), (b, c), (c, a)]
}

// Coplanarity already proved. Any nondegenerate projection preserves membership.
fn on_face(face: [Point3; 3], p: Point3) -> bool {
    let projections: [fn(Point3) -> Point2; 3] = [
        |q| Point2::new(q.y, q.z),
        |q| Point2::new(q.z, q.x),
        |q| Point2::new(q.x, q.y),
    ];
    for project in projections {
        let [a, b, c] = face.map(project);
        let winding = orient2d(a, b, c);
        if winding != Equal {
            return edges([a, b, c])
                .iter()
                .all(|&(u, v)| orient2d(u, v, project(p)) != winding.reverse());
        }
    }
    false
}

/// A positive X ray's contribution to winding around the query point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Crossing {
    /// The query lies on the closed triangle, including its edges.
    Boundary,
    /// The ray crosses toward the normal (`Greater`) or against it (`Less`).
    Hit(Ordering),
    /// No forward crossing.
    Miss,
}

/// Classify the point before breaking ties on shared edges by the same
/// infinitesimal shift of every ray's YZ projection. A triangle with no area
/// contributes no winding. Callers requiring a surface must reject it separately.
#[must_use]
pub fn crossing_x(p: Point3, face: [Point3; 3]) -> Crossing {
    let [a, b, c] = face;
    let side = orient3d(a, b, c, p);
    if side == Equal {
        return if on_face(face, p) {
            Crossing::Boundary
        } else {
            Crossing::Miss
        };
    }
    let yz = |u: Point3| Point2::new(u.y, u.z);
    let projected = face.map(yz);
    let [a, b, c] = projected;
    let turn = orient2d(a, b, c);
    if side == turn
        && edges(projected)
            .into_iter()
            .all(|(u, v)| orient2d_perturbed(u, v, yz(p)) == turn)
    {
        Crossing::Hit(turn)
    } else {
        Crossing::Miss
    }
}

/// The unsigned gap and, for a proven strictly interior foot, the oriented
/// unnormalized area vector. Keeping this vector avoids taking a square root
/// or normalizing for triangles discarded by a nearest-point search.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TriangleDistance {
    /// Enclosure of the shortest distance, possibly unbounded on overflow.
    pub bounds: Ivl,
    /// Cross product of the two sides when the foot is strictly inside.
    pub interior_cross: Option<Vec3<Ivl>>,
}

fn delta(a: Point3, b: Point3) -> Vec3<Ivl> {
    Vec3::new(
        Ivl::difference(a.x, b.x),
        Ivl::difference(a.y, b.y),
        Ivl::difference(a.z, b.z),
    )
}

fn gap(lo: f64, hi: f64) -> Ivl {
    if hi.is_nan() || lo > hi || hi < 0. {
        return Ivl::new(0., f64::INFINITY);
    }
    Ivl::new(lo.max(0.), hi)
}

/// Distance to a closed segment, including a segment of zero length.
#[must_use]
pub fn segment_distance(p: Point3, a: Point3, b: Point3) -> Ivl {
    let d = delta(p, a);
    let e = delta(b, a);
    let to_a = d.norm();
    if a == b {
        return gap(to_a.lo, to_a.hi);
    }
    let to_b = delta(p, b).norm();
    let ee = e.dot(e);
    let de = d.dot(e);
    let past_b = de - ee;
    if de.hi <= 0. {
        return gap(to_a.lo, to_a.hi);
    }
    if past_b.lo >= 0. {
        return gap(to_b.lo, to_b.hi);
    }
    let ends = to_a.hi.min(to_b.hi);
    let line = d.cross(e).norm() / ee.sqrt();
    if de.lo > 0. && past_b.hi < 0. {
        gap(line.lo, line.hi.min(ends))
    } else {
        gap(line.lo, ends)
    }
}

/// Distance to a closed triangle, including its edges. If the plane foot
/// may straddle an edge, use the plane for a lower bound and a boundary
/// witness for the upper bound. An unresolved normal gives no direction.
#[must_use]
pub fn distance(p: Point3, face: [Point3; 3]) -> TriangleDistance {
    let [a, b, c] = face;
    let n = delta(b, a).cross(delta(c, a));
    let sides = edges(face).map(|(u, v)| delta(p, u).dot(n.cross(delta(v, u))));
    let boundary = edges(face)
        .into_iter()
        .map(|(u, v)| segment_distance(p, u, v))
        .fold(Ivl::from(f64::INFINITY), Ivl::pointwise_min);
    if sides.iter().any(|s| s.hi < 0.) {
        return TriangleDistance {
            bounds: boundary,
            interior_cross: None,
        };
    }
    let height = delta(p, a).dot(n);
    let length = n.norm();
    let plane = Ivl::new(height.mig(), height.mag()) / length;
    let interior = sides.iter().all(|s| s.lo > 0.);
    let bounds = if sides.iter().all(|s| s.lo >= 0.) && length.lo > 0. {
        gap(plane.lo, plane.hi.min(boundary.hi))
    } else {
        gap(plane.lo.min(boundary.lo), boundary.hi)
    };
    TriangleDistance {
        bounds,
        interior_cross: interior.then_some(n),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const P: fn(f64, f64, f64) -> Point3 = Point3::new;

    #[test]
    fn projected_diagonal_belongs_to_one_face() {
        let [a, b, c, d] = [P(1., 0., 0.), P(1., 1., 0.), P(1., 1., 1.), P(1., 0., 1.)];
        let q = P(0., 0.5, 0.5);
        let hits = [[a, b, c], [a, c, d]].map(|t| crossing_x(q, t));
        assert_eq!(
            hits.iter()
                .filter(|h| matches!(h, Crossing::Hit(Ordering::Greater)))
                .count(),
            1
        );
        assert_eq!(crossing_x(P(1., 0.5, 0.5), [a, b, c]), Crossing::Boundary);
        assert_eq!(crossing_x(P(2., 0.3, 0.1), [a, b, c]), Crossing::Miss);
        assert_eq!(
            crossing_x(
                P(0., 0., 0.),
                [P(-1., 0., 0.), P(1., 0., 0.), P(0., 0., 1.)]
            ),
            Crossing::Boundary
        );
    }

    #[test]
    fn reversed_face_changes_winding_but_preserves_the_gap() {
        let [a, b, c] = [P(1., 0., 0.), P(1., 1., 0.), P(1., 0., 1.)];
        let p = P(0., 0.25, 0.25);
        assert_eq!(crossing_x(p, [a, b, c]), Crossing::Hit(Ordering::Greater));
        assert_eq!(crossing_x(p, [c, b, a]), Crossing::Hit(Ordering::Less));
        for t in [[a, b, c], [c, b, a]] {
            let d = distance(p, t).bounds;
            assert!(d.lo <= 1. && d.hi >= 1.);
        }
    }

    #[test]
    fn either_diagonal_encloses_the_same_square_distance() {
        let [a, b, c, d] = [P(0., 0., 0.), P(2., 0., 0.), P(2., 2., 0.), P(0., 2., 0.)];
        let outside = |x: f64| x - x.clamp(0., 2.);
        for x in -2..=6 {
            for y in -2..=6 {
                for z in [-1., 0., 0.5] {
                    let p = P(f64::from(x) / 2., f64::from(y) / 2., z);
                    let (u, v) = (outside(p.x), outside(p.y));
                    let expected = (u * u + v * v + z * z).sqrt();
                    for [s, t] in [[[a, b, c], [a, c, d]], [[a, b, d], [b, c, d]]] {
                        let gap = distance(p, s).bounds.pointwise_min(distance(p, t).bounds);
                        assert!(gap.lo <= expected && expected <= gap.hi, "{p:?} {gap:?}");
                        assert!(gap.hi - gap.lo < 1e-10);
                    }
                }
            }
        }
    }

    #[test]
    fn segment_collapse_and_interior_projection() {
        let a = P(0., 0., 0.);
        let d = segment_distance(P(3., 4., 0.), a, a);
        assert!(d.lo <= 5. && d.hi >= 5.);
        let t = [a, P(2., 0., 0.), P(0., 2., 0.)];
        let hit = distance(P(0.25, 0.25, -3.), t);
        assert!(hit.bounds.lo <= 3. && hit.bounds.hi >= 3.);
        assert!(hit.interior_cross.is_some_and(|n| n.z.lo > 0.));
        assert!(distance(P(1., 1., 1.), t).interior_cross.is_none());
        assert!(distance(P(3., 0., 1.), t).interior_cross.is_none());
    }
}
