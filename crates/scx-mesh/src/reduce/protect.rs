// Written for solidcorex. Apache-2.0. Ported from solidcore at
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8, `mesh_reduce/topology.rs` (the protected
// vertices and `same_normal_direction`) and `face_normal` in `mesh_reduce.rs`. Changes: the
// mesh is a `TriMesh`, so the topology checks went to its constructor; two corner normals
// agree in direction exactly (an exact cross product of zero and one sense) rather than
// within `32 * EPSILON` after scaling; a face normal carries a derived bound on its
// rounding in place of the `1e-14` floor, and an angle test passes only when it passes
// with that bound against it.
//! Which vertices reduction keeps: the endpoints of boundary edges, creases and normal
//! seams, and the corners of degenerate triangles.

use core::cmp::Ordering;

use scx_num::predicates::orient2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use crate::mesh::sorted_by_vertex;

/// The cosine of the largest dihedral turn across an edge that is not a crease: 30°.
pub(super) const CREASE_COS: f64 = 0.866_025_403_784_438_6;

/// A bound on the rounding of one face normal's direction, times the inverse of its scaled
/// length (see [`FaceNormal`]).
const CROSS_ROUNDING: f64 = 48.0 * f64::EPSILON;

/// A bound on the rounding of a normalisation and of a dot product of two unit vectors.
const UNIT_ROUNDING: f64 = 4.0 * f64::EPSILON;

/// The least certain distance of a point from a plane that [`FaceNormal::side`] answers for.
const SIDE_FLOOR: f64 = 1.0e-250;

/// A face's unit normal and a bound on its distance from the true unit normal.
///
/// The edges are scaled by their largest component, so each component is at most 1 and
/// carries at most `2ε` (the subtraction and the division). Each cross-product component
/// then errs by at most `8ε` from its inputs and `4ε` from its own two products and
/// subtraction, `12ε`, so the vector by at most `12√3 ε < 21ε`. Normalising a vector of
/// length `L` erring by `e` moves its direction by at most `2e/L`, and the division and
/// square root add at most `4ε`: `error = 48ε / L + 4ε`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct FaceNormal {
    unit: Vec3,
    error: f64,
}

impl FaceNormal {
    /// The normal of the triangle `t`, counter-clockwise; `None` when the arithmetic cannot
    /// tell its corners from three on one line, or its edges overflow. So a normal proves
    /// its triangle has an area: its error is below one, and the true cross product is not
    /// zero.
    pub(super) fn of(t: [Point3; 3]) -> Option<Self> {
        let u = t[1] - t[0];
        let v = t[2] - t[0];
        let scale = [u.x, u.y, u.z, v.x, v.y, v.z]
            .into_iter()
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        if !scale.is_finite() || scale == 0.0 {
            return None;
        }
        let n = u.map(|x| x / scale).cross(v.map(|x| x / scale));
        let length = n.length_squared().sqrt();
        if !(length > 0.0 && length.is_finite()) {
            return None;
        }
        let error = CROSS_ROUNDING / length + UNIT_ROUNDING;
        (error < 1.0).then(|| Self {
            unit: n.map(|x| x / length),
            error,
        })
    }

    /// Which side of the plane through `on` (a point of the triangle) the point `p` is on,
    /// `1` the normal's; `0` when the arithmetic does not prove either.
    ///
    /// With `N` the true unit normal and `D = p - on` the true difference, the computed
    /// `unit · d` differs from `N · D` by at most `error · |d|` (the normal), `ε|d|` (the
    /// rounded difference) and `2ε|d|` (the dot product's three products and two sums), and
    /// `|d|` is at most the sum of its components' sizes. The floor is far above anything an
    /// underflow loses.
    pub(super) fn side(self, on: Point3, p: Point3) -> i8 {
        let d = p - on;
        let s = self.unit.dot(d);
        let bound = (d.x.abs() + d.y.abs() + d.z.abs()) * (self.error + UNIT_ROUNDING) + SIDE_FLOOR;
        i8::from(s > bound) - i8::from(s < -bound)
    }

    /// A direction square to `edge` in the triangle's plane, up to rounding: the interior
    /// side of an edge run counter-clockwise.
    pub(super) fn across(self, edge: Vec3) -> Vec3 {
        self.unit.cross(edge)
    }

    /// Whether the angle between the two normals is certainly below the angle whose cosine
    /// is `cos`: the dot product less both errors and its own rounding exceeds `cos`.
    pub(super) fn within(self, other: Self, cos: f64) -> bool {
        self.unit.dot(other.unit) - self.error - other.error - UNIT_ROUNDING > cos
    }
}

/// Whether `a` and `b` point the same way: both nonzero, their cross product exactly zero
/// (each component by an exact orientation) and their senses agreeing. Magnitude is
/// ignored; a zero vector agrees with nothing.
pub(super) fn same_direction(a: Vec3, b: Vec3) -> bool {
    let origin = Point2::new(0.0, 0.0);
    let parallel = [
        (a.y, a.z, b.y, b.z),
        (a.z, a.x, b.z, b.x),
        (a.x, a.y, b.x, b.y),
    ]
    .into_iter()
    .all(|(p, q, r, s)| orient2d(origin, Point2::new(p, q), Point2::new(r, s)) == Ordering::Equal);
    parallel
        && [(a.x, b.x), (a.y, b.y), (a.z, b.z)]
            .into_iter()
            .find(|&(p, _)| p != 0.0)
            .is_some_and(|(p, q)| (p > 0.0 && q > 0.0) || (p < 0.0 && q < 0.0))
}

/// The protected vertices of a manifold mesh: both endpoints of every edge one face alone
/// uses (a boundary), whose two faces' normals turn by [`CREASE_COS`] or more or cannot be
/// told apart from that (a crease, including at a degenerate face), or whose two faces'
/// corner normals differ in direction at either endpoint (a seam).
///
/// `face_normals` holds each face's [`FaceNormal::of`].
pub(super) fn protected(
    vertices: usize,
    faces: &[[u32; 3]],
    face_normals: &[Option<FaceNormal>],
    normals: Option<&[[Vec3; 3]]>,
) -> Vec<bool> {
    // Each edge as (low vertex, high vertex, face, corner where the face runs it from).
    let mut edges: Vec<(u32, u32, usize, usize)> = Vec::with_capacity(faces.len() * 3);
    for (face, f) in faces.iter().enumerate() {
        for (corner, [a, b, _]) in [[f[0], f[1], f[2]], [f[1], f[2], f[0]], [f[2], f[0], f[1]]]
            .into_iter()
            .enumerate()
        {
            edges.push((a.min(b), a.max(b), face, corner));
        }
    }
    let edges = sorted_by_vertex(edges, vertices, |e| e.0);
    let corner_normal = |face: usize, vertex: u32| -> Option<Vec3> {
        let f = faces.get(face)?;
        let corner = f.iter().position(|&v| v == vertex)?;
        normals?.get(face)?.get(corner).copied()
    };
    let mut keep = vec![false; vertices];
    for group in edges.chunk_by(|x, y| (x.0, x.1) == (y.0, y.1)) {
        let sharp = match *group {
            [(lo, hi, f, _), (_, _, g, _)] => {
                let seam = normals.is_some()
                    && [lo, hi].into_iter().any(|v| {
                        corner_normal(f, v)
                            .zip(corner_normal(g, v))
                            .is_none_or(|(a, b)| !same_direction(a, b))
                    });
                let crease = || {
                    let n = face_normals.get(f).copied().flatten();
                    let m = face_normals.get(g).copied().flatten();
                    n.zip(m).is_none_or(|(n, m)| !n.within(m, CREASE_COS))
                };
                seam || crease()
            }
            _ => true,
        };
        if sharp && let Some(&(lo, hi, _, _)) = group.first() {
            for v in [lo, hi] {
                if let Some(k) = keep.get_mut(v as usize) {
                    *k = true;
                }
            }
        }
    }
    keep
}

#[cfg(test)]
mod tests {
    use super::*;

    fn protected(
        positions: &[Point3],
        faces: &[[u32; 3]],
        normals: Option<&[[Vec3; 3]]>,
    ) -> Vec<bool> {
        let of: Vec<_> = faces
            .iter()
            .map(|f| FaceNormal::of(f.map(|v| positions[v as usize])))
            .collect();
        super::protected(positions.len(), faces, &of, normals)
    }

    fn grid3() -> (Vec<Point3>, Vec<[u32; 3]>) {
        let faces = vec![
            [0, 1, 4],
            [0, 4, 3],
            [1, 2, 5],
            [1, 5, 4],
            [3, 4, 7],
            [3, 7, 6],
            [4, 5, 8],
            [4, 8, 7],
        ];
        let mut positions = Vec::new();
        for y in 0..3 {
            for x in 0..3 {
                positions.push(Point3::new(f64::from(x), f64::from(y), 0.0));
            }
        }
        (positions, faces)
    }

    #[test]
    fn protects_only_boundary_and_sharp_edge_endpoints() {
        let (mut positions, faces) = grid3();
        let boundary = vec![true, true, true, true, false, true, true, true, true];
        assert_eq!(protected(&positions, &faces, None), boundary);
        for y in 0..3 {
            positions[y * 3 + 2].z = 1.0;
        }
        assert_eq!(protected(&positions, &faces, None), vec![true; 9]);
    }

    #[test]
    fn a_degenerate_face_protects_its_corners() {
        let (mut positions, faces) = grid3();
        // Vertex 4 onto the line from 0 to 1: face 0 is degenerate.
        positions[4] = Point3::new(0.5, 0.0, 0.0);
        assert!(protected(&positions, &faces, None)[4]);
    }

    #[test]
    fn normal_directions_ignore_magnitude_but_not_zero_or_opposite_vectors() {
        let v = Vec3::new;
        assert!(same_direction(v(0.0, 0.0, 1.0), v(0.0, 0.0, 2.0)));
        assert!(same_direction(
            v(f64::MAX, f64::MAX, 0.0),
            v(f64::MIN_POSITIVE, f64::MIN_POSITIVE, 0.0),
        ));
        assert!(same_direction(v(0.75, 0.0, 1.0), v(3.0, 0.0, 4.0)));
        // 0.6 and 0.8 are not 3/5 and 4/5 in binary: exactly, another direction (a seam,
        // which keeps a vertex and never makes a wrong mesh).
        assert!(!same_direction(v(0.6, 0.0, 0.8), v(3.0, 0.0, 4.0)));
        assert!(!same_direction(v(0.0, 0.0, 0.0), v(0.0, 0.0, 0.0)));
        assert!(!same_direction(v(0.0, 0.0, 1.0), v(0.0, 0.0, 0.0)));
        assert!(!same_direction(v(0.0, 0.0, 1.0), v(0.0, 0.0, -1.0)));
        // One ulp off parallel is a different direction.
        assert!(!same_direction(
            v(0.0, 1.0, 1.0),
            v(0.0, 1.0, f64::from_bits(1.0_f64.to_bits() + 1))
        ));
    }

    #[test]
    fn a_seam_at_one_edge_endpoint_protects_the_other_endpoint() {
        let positions = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.5, 0.5, 0.0),
        ];
        let faces = [[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]];
        let up = Vec3::new(0.0, 0.0, 1.0);
        let mut normals = [[up; 3]; 4];
        let fan = vec![true, true, true, true, false];
        assert_eq!(protected(&positions, &faces, Some(&normals)), fan);
        normals[0][1] = Vec3::new(0.0, 0.0, 2.0);
        assert_eq!(protected(&positions, &faces, Some(&normals)), fan);
        normals[0][1] = Vec3::new(1.0, 0.0, 0.0);
        assert_eq!(protected(&positions, &faces, Some(&normals)), vec![true; 5]);
    }

    #[test]
    fn a_proven_side_is_the_exact_one() {
        use scx_base::hash::Rng;
        use scx_num::predicates::orient3d;

        let mut rng = Rng::new(Rng::DEFAULT_SEED);
        let (mut proven, mut open) = (0, 0);
        for k in 0..20_000 {
            // Triangles from fat to needle, near and far from the origin, at many scales.
            let scale = [1.0, 1.0e-6, 1.0e7, 1.0e-60][k % 4];
            let offset = [0.0, 1.0, 1.0e5][k % 3] * scale;
            let thin = [1.0, 1.0e-4, 1.0e-9, 1.0e-14][k / 4 % 4];
            let mut v = || {
                Vec3::new(
                    rng.next_signed_unit(),
                    rng.next_signed_unit(),
                    rng.next_signed_unit(),
                )
            };
            let a = Point3::new(offset, -offset, offset) + v() * scale;
            let u = v() * scale;
            let t = [a, a + u, a + u * 0.5 + v() * (scale * thin)];
            let Some(n) = FaceNormal::of(t) else { continue };
            // Points on the plane up to rounding, then off it by ever more.
            let (w, off) = (v(), v() * scale);
            let on = a + (t[1] - a) * (3.0 * w.x) + (t[2] - a) * (3.0 * w.y);
            for lift in [0.0, 1.0e-16, 1.0e-15, 1.0e-13, 1.0e-9, 1.0] {
                let p = on + off * lift;
                let side = n.side(t[k % 3], p);
                if side == 0 {
                    open += 1;
                    continue;
                }
                proven += 1;
                // `orient3d` is positive below the plane of a counter-clockwise triangle.
                let exact = match orient3d(t[0], t[1], t[2], p) {
                    Ordering::Less => 1,
                    Ordering::Equal => 0,
                    Ordering::Greater => -1,
                };
                assert_eq!(side, exact, "{t:?} {p:?}");
            }
        }
        assert!(proven > 20_000 && open > 20_000, "{proven} {open}");
    }

    #[test]
    fn face_normal_angles_count_their_rounding() {
        let p = Point3::new;
        let flat = FaceNormal::of([p(0., 0., 0.), p(1., 0., 0.), p(0., 1., 0.)]).unwrap();
        let tilted = FaceNormal::of([p(0., 0., 0.), p(1., 0., 0.), p(0., 1., 1.)]).unwrap();
        assert!(flat.within(flat, CREASE_COS));
        // 45° is a crease.
        assert!(!flat.within(tilted, CREASE_COS));
        assert!(FaceNormal::of([p(0., 0., 0.), p(1., 1., 1.), p(2., 2., 2.)]).is_none());
        // A sliver whose normal would be all rounding has none.
        assert!(FaceNormal::of([p(0., 0., 0.), p(1., 0., 0.), p(0.5, 1.0e-17, 0.)]).is_none());
    }
}
