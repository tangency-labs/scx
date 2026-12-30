// Written for solidcorex. Apache-2.0.
// After solidcore at commit ba1011fe0d: `solidcore-kernel/src/query/walls_square.rs`
// (`walls_square`, `walls_draft`, #27653 and #27691) and `solidcore-ops/src/face_surface.rs`
// (`walls_draft_to`).
// Upstream record (verbatim from there): Upstream: none (not in SMLib).
// Changes: one query on the body, typed: the face and the walls beside it are read from the
// body's own surfaces (the pin read them off a record into its `Wall` and `WallAt`); a face that
// is not a plane is refused by name, not `None`; an extrusion along the face's normal held as a
// procedural surface counts as the NURBS one does.

//! [`walls_draft`]: how the walls beside a planar face lean, for a loft end that leaves the
//! face along them.
//!
//! A loft end square to a planar face meets the straight extrusion of the face's outline with
//! G1, G2 and G3 exactly; one drafted by an angle meets the outline's extrusion drafted by
//! that angle (`scx_make::loft::LoftEnd`). So a body's face is a fit section for such an end
//! only where the faces beside it are those walls:
//!
//! - **square walls**: planes square to the face, cylinders whose axis runs along its normal,
//!   and NURBS surfaces (or extrusions) that are a straight extrusion along it: each row of the
//!   net, along u or along v, the first row moved by one vector along the normal at the same
//!   weights, within `1e-9` of the net's size;
//! - **drafted walls**: planes, and cones whose axis runs along the face's normal, all leaning
//!   by one angle from square (within `1e-9` radians, at most [`MOST_DRAFT`]).
//!
//! A wall's lean is read where it meets the face, at the middle of each edge they share, off
//! its normal out of the material `ν` against the face's `n`: `sin a = -ν·n`, positive where
//! the wall leans outward from the face on the way out of the material past the face, negative
//! where it leans in over it. On a plane and on a cone about the normal that reading is the
//! same everywhere along the edge. Directions count as square or along within a sine of `1e-9`.

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{Definition, Surface};

use crate::comb::edge_middle;
use crate::error::{BodyqError, BodyqRefusal};
use crate::face_pair::outward_plane;
use crate::measure::face_normal_at;

/// The largest draft [`walls_draft`] finds: 85 degrees, in radians (a wall leaning further
/// nearly lies in the face).
pub const MOST_DRAFT: f64 = 85.0 * core::f64::consts::PI / 180.0;

/// The sine of the largest angle a direction may be off square, or off along, and still count.
const SQUARE_SINE: f64 = 1e-9;

/// How a loft end on a planar face follows the walls beside it ([`walls_draft`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Draft {
    /// Along walls drafted by `angle` (radians, 0 for square walls): leaning outward from the
    /// face (positive) or in over it (negative) on the way out of the material, past the
    /// face. A loft end leaving the face along the drafted extrusion of its outline at that
    /// angle meets them with G1, G2 and G3 exactly.
    Along {
        /// The draft, radians, within [`MOST_DRAFT`] either way.
        angle: f64,
    },
    /// Some wall is neither a straight wall square to the face nor drafted at one angle with
    /// the rest: no loft end follows them exactly.
    Other,
}

/// How the walls beside the planar face `face` of `body` lean ([module](self)): every face
/// that shares an edge with it, read at the middle of each edge they share. A wall whose
/// normal there is not given (it has no normal there, or the edge has no middle: collapsed)
/// makes it [`Draft::Other`]. A face with no wall beside it is [`Draft::Along`] at 0.
///
/// # Errors
///
/// Refused for a face the body does not have, a face that is not a plane
/// ([`WrongSurface`](BodyqRefusal::WrongSurface)), and a face or wall with material on both
/// sides or neither ([`NoMaterialSide`](BodyqRefusal::NoMaterialSide)); those of the walls'
/// feet, within `budget` and `stop`.
pub fn walls_draft(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Draft, BodyqError> {
    let n = outward_plane(body, face)?.outward;
    let f = body
        .face(face)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: scx_brep::Entity::Face(face),
        }))?;
    let edges: Vec<EdgeId> = f.uses().map(|u| u.edge().id()).collect();
    let mut found: Option<f64> = None;
    for edge in edges {
        let Some(e) = body.edge(edge) else {
            return Ok(Draft::Other);
        };
        let walls: Vec<FaceId> = e
            .fins()
            .map(|fin| fin.face)
            .filter(|g| *g != face)
            .collect();
        if walls.is_empty() {
            continue;
        }
        let Some(p) = edge_middle(body, edge) else {
            return Ok(Draft::Other);
        };
        for g in walls {
            let Some(nu) = face_normal_at(body, g, p, budget, stop)? else {
                return Ok(Draft::Other);
            };
            let w = body
                .face(g)
                .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                    entity: scx_brep::Entity::Face(g),
                }))?;
            let Some(a) = lean(w.surface(), nu, n) else {
                return Ok(Draft::Other);
            };
            if a.is_nan() || a.abs() > MOST_DRAFT {
                return Ok(Draft::Other);
            }
            match found {
                None => found = Some(a),
                Some(b) if (a - b).abs() <= 1e-9 => {}
                Some(_) => return Ok(Draft::Other),
            }
        }
    }
    Ok(Draft::Along {
        angle: found.unwrap_or(0.0),
    })
}

/// The lean of the wall `surface` from square to the face whose unit outward normal is `n`,
/// read off the wall's unit outward normal `nu` where they meet; `None` for a wall that is
/// neither a plane, a cone about `n`, nor a straight wall along `n`.
fn lean(surface: &Surface, nu: Vec3, n: Vec3) -> Option<f64> {
    let rise = nu.dot(n);
    let across = (nu - n * rise).length();
    let leaning = fmath::atan2(-rise, across);
    let about_n = |axis: Vec3| axis.cross(n).length() <= SQUARE_SINE * axis.length();
    match surface {
        Surface::Plane(_) => Some(leaning),
        Surface::Cone(c) => about_n(c.frame().z().as_vec()).then_some(leaning),
        Surface::Cylinder(c) => about_n(c.frame().z().as_vec()).then_some(0.0),
        Surface::Nurbs(net) => extruded_along(net, n).then_some(0.0),
        Surface::Procedural(p) => match p.definition() {
            Definition::Extrusion(e) => about_n(e.along()).then_some(0.0),
            _ => None,
        },
        _ => None,
    }
}

/// Whether `net` is a straight extrusion along the unit `n`: along u or along v, each row its
/// first row moved by one vector along `n`, at the same weights.
fn extruded_along(net: &NurbsSurface<3>, n: Vec3) -> bool {
    let points = net.points();
    let (rows, cols) = (points.nrows(), points.ncols());
    if rows < 2 || cols < 2 {
        return false;
    }
    let weight = |i: usize, j: usize| net.weights().map_or(Some(1.0), |w| w.get(i, j).copied());
    let at = |i: usize, j: usize| -> Option<(Vec3, f64)> {
        let p = points.get(i, j)?;
        Some((Vec3::new(p[0], p[1], p[2]), weight(i, j)?))
    };
    let by_rows: Option<Vec<Vec<(Vec3, f64)>>> = (0..rows)
        .map(|i| (0..cols).map(|j| at(i, j)).collect())
        .collect();
    let by_cols: Option<Vec<Vec<(Vec3, f64)>>> = (0..cols)
        .map(|j| (0..rows).map(|i| at(i, j)).collect())
        .collect();
    by_rows.is_some_and(|r| rows_moved_along(&r, n))
        || by_cols.is_some_and(|c| rows_moved_along(&c, n))
}

/// Whether every row of `net` (points and weights) is its first row moved by one vector along
/// the unit `n`, at the same weights, within `1e-9` of the first row's size (at least 1).
fn rows_moved_along(net: &[Vec<(Vec3, f64)>], n: Vec3) -> bool {
    let Some(first) = net.first() else {
        return false;
    };
    let size = first
        .iter()
        .map(|(p, _)| p.x.abs().max(p.y.abs()).max(p.z.abs()))
        .fold(1.0_f64, f64::max);
    let tol = 1e-9 * size;
    net.iter().skip(1).all(|row| {
        let (Some((a, _)), Some((b, _))) = (row.first(), first.first()) else {
            return false;
        };
        let d = *a - *b;
        row.len() == first.len()
            && d.cross(n).length() <= tol
            && row.iter().zip(first).all(|((p, w), (q, v))| {
                (*w - *v).abs() <= 1e-12 * v.abs().max(1.0) && (*p - *q - d).length() <= tol
            })
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_curve::{Circle, Curve};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::{Cone, Cylinder, Extrusion, Plane, Procedural, Sphere, Torus};

    use super::*;

    /// A plane may lie any way. A cone, a cylinder and an extrusion are read only where they run along the face's
    /// normal, either way round.
    #[test]
    fn a_curved_wall_is_read_only_where_its_axis_is_the_faces_normal() {
        let angle = 0.3;
        let nu = Vec3::new(fmath::cos(angle), 0.0, -fmath::sin(angle));
        let read = |s: &Surface| lean(s, nu, Vec3::Z);
        let mm = Length::from_mm;
        let about = |axis: Vec3| {
            let frame = Frame::new(Point3::new(1.0, -2.0, 0.5), axis, Vec3::X).unwrap();
            let rim = Curve::Circle(Circle::new(frame, mm(2.0), Sense::Forward).unwrap());
            let turn = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
            let up = Extent1d::new(0.0, 1.0).unwrap();
            let extrusion = Extrusion::new(&rim, turn, axis * 30.0, up).unwrap();
            [
                Surface::Cone(Cone::new(frame, mm(2.0), angle, Sense::Forward).unwrap()),
                Surface::Cylinder(Cylinder::new(frame, mm(2.0), Sense::Forward).unwrap()),
                Surface::from(Procedural::new(extrusion).unwrap()),
            ]
        };
        for along in [Vec3::Z, -Vec3::Z, Vec3::new(0.0, 1e-10, 1.0)] {
            let [cone, cylinder, extrusion] = about(along).map(|s| read(&s));
            assert!((cone.unwrap() - angle).abs() < 1e-15, "{cone:?}");
            assert_eq!([cylinder, extrusion], [Some(0.0); 2], "{along:?}");
        }
        for off in [
            Vec3::Y,
            Vec3::new(0.0, 1e-7, 1.0),
            Vec3::new(0.0, 0.5, -1.0),
        ] {
            assert_eq!(about(off).map(|s| read(&s)), [None; 3], "{off:?}");
        }
        let frame = Frame::WORLD;
        let ball = Sphere::new(frame, mm(2.0), Sense::Forward).unwrap();
        let ring = Torus::new(frame, mm(5.0), mm(2.0), Sense::Forward).unwrap();
        assert_eq!(read(&Surface::Sphere(ball)), None);
        assert_eq!(read(&Surface::Torus(ring)), None);
        let flat = read(&Surface::Plane(Plane::new(frame))).unwrap();
        assert!((flat - angle).abs() < 1e-15, "{flat}");
    }

    /// A net of a wall's control points, bottom row first, with the points' weights.
    #[derive(Clone)]
    struct Rows(Vec<[([f64; 3], f64); 3]>);

    impl Rows {
        /// A curved outline at the heights `z`.
        fn up(z: &[f64]) -> Self {
            let row = |&z: &f64| {
                [
                    ([4.0, 0.0, z], 1.0),
                    ([4.0, 3.0, z], 0.8),
                    ([0.0, 3.0, z], 1.0),
                ]
            };
            Self(z.iter().map(row).collect())
        }

        fn with(&self, row: usize, col: usize, change: impl Fn(&mut ([f64; 3], f64))) -> Self {
            let mut rows = self.clone();
            change(&mut rows.0[row][col]);
            rows
        }

        fn moved(&self, row: usize, by: [f64; 3]) -> Self {
            (0..3).fold(self.clone(), |rows, col| {
                rows.with(row, col, |(p, _)| (0..3).for_each(|k| p[k] += by[k]))
            })
        }

        /// Whether the wall runs straight along `n`: the same with its rows along u as along v.
        fn straight(&self, n: Vec3) -> bool {
            let rows = self.0.len();
            let along = |n: usize| {
                let inner = (1..n - 1).map(|i| f64::from(u32::try_from(i).unwrap()));
                let last = f64::from(u32::try_from(n - 1).unwrap());
                let knots = [0.0, 0.0].into_iter().chain(inner).chain([last, last]);
                KnotVector::new(1, knots.collect()).unwrap()
            };
            let net = |by_u: bool| {
                let [m, n] = if by_u { [rows, 3] } else { [3, rows] };
                let at = |i: usize, j: usize| if by_u { self.0[i][j] } else { self.0[j][i] };
                let all: Vec<_> = (0..m).flat_map(|i| (0..n).map(move |j| (i, j))).collect();
                let points = all.iter().map(|&(i, j)| at(i, j).0).collect();
                let weights = all.iter().map(|&(i, j)| at(i, j).1).collect();
                let points = Net::new(m, n, points).unwrap();
                let weights = Net::new(m, n, weights).unwrap();
                NurbsSurface::new(along(m), along(n), points, Some(weights)).unwrap()
            };
            let [by_u, by_v] = [true, false].map(|by_u| extruded_along(&net(by_u), n));
            assert_eq!(by_u, by_v);
            by_u
        }
    }

    #[test]
    fn a_net_is_a_straight_wall_where_each_row_is_the_first_moved_along_the_normal() {
        let n = Vec3::Z;
        for z in [
            &[0.0, 5.0][..],
            &[5.0, 0.0],
            &[0.0, 1.0, 5.0],
            &[0.0, 5.0, 2.0],
        ] {
            assert!(Rows::up(z).straight(n), "{z:?}");
            assert!(Rows::up(z).straight(-n), "{z:?}");
            // along the wall's outline and across it
            assert!(!Rows::up(z).straight(Vec3::X) && !Rows::up(z).straight(Vec3::Y));
        }
        let wall = Rows::up(&[0.0, 2.0, 5.0]);
        for row in [0, 1, 2] {
            // leaning, or bowed where it is the middle row; within the rounding it is neither
            assert!(!wall.moved(row, [1e-7, 0.0, 0.0]).straight(n), "row {row}");
            assert!(wall.moved(row, [1e-10, 0.0, 0.0]).straight(n), "row {row}");
            for col in [0, 1, 2] {
                // narrower at one end, or not level
                for k in [0, 1, 2] {
                    let off = |by: f64| wall.with(row, col, |(p, _)| p[k] += by);
                    assert!(!off(1e-7).straight(n), "row {row}, column {col}, {k}");
                    assert!(off(1e-10).straight(n), "row {row}, column {col}, {k}");
                }
                let weighed = |by: f64| wall.with(row, col, |(_, w)| *w += by);
                assert!(!weighed(1e-9).straight(n), "row {row}, column {col}");
                assert!(weighed(1e-14).straight(n), "row {row}, column {col}");
            }
        }
    }
}
