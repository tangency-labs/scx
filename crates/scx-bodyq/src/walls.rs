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
//! A loft end square to a planar face runs on along the straight extrusion of the face's
//! outline; one drafted by an angle along the outline's extrusion drafted by that angle
//! (`scx_make::loft::LoftEnd`). So a body's face is a fit section for such an end only where the
//! faces beside it are those walls, within the limits here:
//!
//! - **square walls**: planes square to the face, cylinders whose axis runs along its normal,
//!   and NURBS surfaces (or extrusions) that are a straight extrusion along it: each row of the
//!   net, along u or along v, the first row moved by one vector along the normal at the same
//!   weights, within `1e-9` of the first row's size (half its longest side along the coordinate
//!   axes, at least 1) and the rounding of the net's coordinates. A net written with six
//!   decimals is off by more: one whose every column of points stands within [`WRITTEN`] of a
//!   line along the normal counts too, as long as no part of it leans by more than
//!   [`MOST_LEAN`]. That angle limits this last allowance alone: the size and the rounding let
//!   a wall through whatever the angle;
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
use scx_num::extent3d::Extent3d;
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

/// How far the rounding of a net's points can move a row off its first row, over the largest
/// coordinate. A point drawn in a frame, `o + x X + y Y + z Z`, is rounded at three additions,
/// each by half an epsilon of the largest coordinate at most. Four points make up the departure:
/// 6 epsilons on each axis, less than 11 over the three.
const ROUNDING: f64 = 11.0 * f64::EPSILON;

/// How far (mm) the points above each other in a straight wall's net may stand off a line along
/// the face's normal, whatever the wall's size: the rounding of a file with six decimals. Two
/// points that differ along the normal alone, each rounded by half of 1e-6 at most on each axis,
/// stand off by the root of 3 times 1e-6 at most, 1.74e-6.
const WRITTEN: f64 = 2e-6;

/// How far two weights may differ, over the smaller, and still count as one: rounding.
const WEIGHT_ROUNDING: f64 = 1e-12;

/// The points of a net read between two looks at the stop.
const BLOCK: usize = 256;

/// The tangent of the largest angle a net let through by [`WRITTEN`] alone may lean by from one
/// row to the next: 2e-4, that of `WRITTEN` over 0.01 mm. It keeps `WRITTEN` from letting a
/// real lean through on a low wall.
const MOST_LEAN: f64 = 2e-4;

/// How a loft end on a planar face follows the walls beside it ([`walls_draft`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Draft {
    /// Along walls drafted by `angle` (radians, 0 for square walls): leaning outward from the
    /// face (positive) or in over it (negative) on the way out of the material, past the
    /// face. A loft end leaving the face along the drafted extrusion of its outline at that
    /// angle runs on along them. How smoothly depends on the walls: a spline wall told as 0 may
    /// be off square by the limits of the [module](self), and an end carried on past it is then
    /// off its line, by 0.02 mm after 100 mm at a lean of 2e-4. Nothing is said about how closely
    /// the curvatures agree.
    Along {
        /// The draft, radians, within [`MOST_DRAFT`] either way.
        angle: f64,
    },
    /// Some wall is neither a straight wall square to the face nor drafted at one angle with
    /// the rest, within the limits of the [module](self).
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
/// feet, within `budget` and `stop`. A wall held as a net costs a unit for each of its points too.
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
            // `lean` reads a whole net.
            if let Surface::Nurbs(net) = w.surface() {
                stop.check()?;
                budget.charge(net.points().points().len() as u64)?;
            }
            let Some(a) = lean(w.surface(), nu, n, stop)? else {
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
fn lean(surface: &Surface, nu: Vec3, n: Vec3, stop: &Stop) -> Result<Option<f64>, BodyqError> {
    let rise = nu.dot(n);
    let across = (nu - n * rise).length();
    let leaning = fmath::atan2(-rise, across);
    let about_n = |axis: Vec3| axis.cross(n).length() <= SQUARE_SINE * axis.length();
    Ok(match surface {
        Surface::Plane(_) => Some(leaning),
        Surface::Cone(c) => about_n(c.frame().z().as_vec()).then_some(leaning),
        Surface::Cylinder(c) => about_n(c.frame().z().as_vec()).then_some(0.0),
        Surface::Nurbs(net) => extruded_along(net, n, stop)?.then_some(0.0),
        Surface::Procedural(p) => match p.definition() {
            Definition::Extrusion(e) => about_n(e.along()).then_some(0.0),
            _ => None,
        },
        _ => None,
    })
}

/// Whether `net` is a straight extrusion along the unit `n`, its rows running along u or along v:
/// [`rows_moved_along`] or [`columns_stand_along`]. The stop is asked at every [`BLOCK`] points
/// that are copied and between the two tests. The first test starts at once after the copy, and neither
/// asks the stop while it runs.
fn extruded_along(net: &NurbsSurface<3>, n: Vec3, stop: &Stop) -> Result<bool, BodyqError> {
    let points = net.points();
    let (rows, cols) = (points.nrows(), points.ncols());
    if rows < 2 || cols < 2 {
        return Ok(false);
    }
    let weight = |i: usize, j: usize| net.weights().map_or(Some(1.0), |w| w.get(i, j).copied());
    let at = |i: usize, j: usize| -> Option<(Vec3, f64)> {
        let p = points.get(i, j)?;
        Some((Vec3::new(p[0], p[1], p[2]), weight(i, j)?))
    };
    for by_u in [true, false] {
        let (m, k) = if by_u { (rows, cols) } else { (cols, rows) };
        let mut lines: Vec<Vec<(Vec3, f64)>> = Vec::with_capacity(m);
        let mut read = 0_usize;
        for i in 0..m {
            let mut line = Vec::with_capacity(k);
            for j in 0..k {
                if read.is_multiple_of(BLOCK) {
                    stop.check()?;
                }
                read += 1;
                let Some(point) = (if by_u { at(i, j) } else { at(j, i) }) else {
                    return Ok(false);
                };
                line.push(point);
            }
            lines.push(line);
        }
        if rows_moved_along(&lines, n) {
            return Ok(true);
        }
        stop.check()?;
        if columns_stand_along(&lines, n) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether every column of `net` (points of equal weight) stands along the unit `n`: no two of
/// its points further than [`WRITTEN`] apart across `n`, and every row above the one before it,
/// or every row below, by a step that leans by [`MOST_LEAN`] at most. The line may lean by
/// [`SQUARE_SINE`] itself, as a cylinder's axis may, which makes no room for a bow.
///
/// Where the weights are the same down each column, the surface's derivative along the columns is
/// a sum of those steps with factors that are not negative, so the wall leans by no more than the
/// steps do anywhere, not only at its points. The heights may differ along a row: that moves
/// points along the wall and does not bend it. With other weights both are false: a column that
/// weighs more halfway up draws the outline to itself there.
///
/// Weights that differ by rounding, by a part `e` of the smallest of their column, move the
/// surface by at most `e` times the net's length across, and change each step's share of the
/// derivative by at most twice that. So twice that is taken off every limit.
fn columns_stand_along(net: &[Vec<(Vec3, f64)>], n: Vec3) -> bool {
    let Some(first) = net.first() else {
        return false;
    };
    let across = |v: Vec3| v - n * v.dot(n);
    if net.iter().any(|row| row.len() != first.len()) {
        return false;
    }
    let mut apart = 0.0_f64;
    for (j, (_, w)) in first.iter().enumerate() {
        let column = net.iter().filter_map(|row| row.get(j));
        let (least, most) = column.fold((*w, *w), |(a, b), (_, w)| (a.min(*w), b.max(*w)));
        apart = apart.max((most - least) / least);
    }
    let Some(all) = Extent3d::hull(net.iter().flatten().map(|(p, _)| p.to_point())) else {
        return false;
    };
    let slack = 2.0 * apart * diagonal(&all);
    let steps = |up: Vec3| {
        net.iter().zip(net.iter().skip(1)).all(|(low, high)| {
            low.iter().zip(high).all(|((p, _), (q, _))| {
                let step = *q - *p;
                across(step).length() + slack <= MOST_LEAN * (step.dot(up) - slack)
            })
        })
    };
    apart <= WEIGHT_ROUNDING
        && (steps(n) || steps(-n))
        && first.iter().enumerate().all(|(j, (base, _))| {
            let column = || {
                let points = net.iter().filter_map(|row| row.get(j));
                points.map(|(p, _)| *p - *base)
            };
            // how the column leans from end to end, as far as a direction may
            let whole = column().next_back().unwrap_or(Vec3::ZERO);
            let lean = across(whole) / whole.dot(n);
            let slope = lean.length();
            let lean = if slope > 0.0 && slope.is_finite() {
                lean * (SQUARE_SINE / slope).min(1.0)
            } else {
                Vec3::ZERO
            };
            let off = column().map(|d| (across(d) - lean * d.dot(n)).to_point());
            Extent3d::hull(off).is_some_and(|off| diagonal(&off) + slack <= WRITTEN)
        })
}

/// The length of a box's diagonal.
fn diagonal(of: &Extent3d) -> f64 {
    Vec3::new(of.x_length(), of.y_length(), of.z_length()).length()
}

/// Whether every row of `net` (points and weights) is its first row moved by one vector along
/// the unit `n`, at the same weights, within `1e-9` of the first row's size (half its
/// longest side along the coordinate axes, at least 1) and the rounding of the net's coordinates.
fn rows_moved_along(net: &[Vec<(Vec3, f64)>], n: Vec3) -> bool {
    let Some(first) = net.first() else {
        return false;
    };
    let Some(outline) = Extent3d::hull(first.iter().map(|(p, _)| p.to_point())) else {
        return false;
    };
    // Half a side is never more than the largest coordinate at its ends, wherever the net lies.
    let size = (outline.max_length() / 2.0).max(1.0);
    let far = net
        .iter()
        .flatten()
        .map(|(p, _)| p.max_dimension())
        .fold(0.0, f64::max);
    let tol = 1e-9 * size + ROUNDING * far;
    net.iter().skip(1).all(|row| {
        let (Some((a, _)), Some((b, _))) = (row.first(), first.first()) else {
            return false;
        };
        let d = *a - *b;
        row.len() == first.len()
            && d.cross(n).length() <= tol
            && row.iter().zip(first).all(|((p, w), (q, v))| {
                (*w - *v).abs() <= WEIGHT_ROUNDING * w.min(*v) && (*p - *q - d).length() <= tol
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
        let read = |s: &Surface| lean(s, nu, Vec3::Z, &Stop::new()).unwrap();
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

        /// The wall drawn in `frame`.
        fn placed(&self, frame: &Frame) -> Self {
            let mut rows = self.clone();
            for (p, _) in rows.0.iter_mut().flatten() {
                *p = frame.to_world(Point3::from_array(*p)).to_array();
            }
            rows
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
            let [by_u, by_v] = [true, false].map(|by_u| {
                let net = net(by_u);
                let stopped = Stop::new();
                stopped.set();
                assert!(extruded_along(&net, n, &stopped).is_err());
                extruded_along(&net, n, &Stop::new()).unwrap()
            });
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
            // leaning, or bowed where it is the middle row; as written with six decimals it is neither
            assert!(
                !wall.moved(row, [2.1e-6, 0.0, 0.0]).straight(n),
                "row {row}"
            );
            assert!(wall.moved(row, [1.9e-6, 0.0, 0.0]).straight(n), "row {row}");
            for col in [0, 1, 2] {
                // narrower at one end
                for k in [0, 1] {
                    let off = |by: f64| wall.with(row, col, |(p, _)| p[k] += by);
                    assert!(!off(2.1e-6).straight(n), "row {row}, column {col}, {k}");
                    assert!(off(1.9e-6).straight(n), "row {row}, column {col}, {k}");
                }
                // a row that isn't level leaves the wall the same surface
                let slanted = wall.with(row, col, |(p, _)| p[2] += 0.5);
                assert!(slanted.straight(n), "row {row}, column {col}");
                let weighed = |by: f64| wall.with(row, col, |(_, w)| *w += by);
                assert!(!weighed(1e-9).straight(n), "row {row}, column {col}");
                assert!(weighed(1e-14).straight(n), "row {row}, column {col}");
            }
        }
    }

    /// A wall is judged by its shape, not by where it lies: only the rounding of the
    /// coordinates themselves is let through on top.
    #[test]
    fn a_net_is_judged_the_same_wherever_it_lies() {
        let wall = Rows::up(&[0.0, 2.0, 5.0]);
        let turned = [Vec3::new(0.3, -0.5, 0.81), Vec3::new(1.0, 0.2, 0.0)];
        for [z, x] in [[Vec3::Z, Vec3::X], [Vec3::Y, Vec3::Z], turned] {
            for toward in [Vec3::X, Vec3::Y, Vec3::Z, Vec3::new(-0.6, 0.48, 0.64)] {
                let placed = |rows: &Rows, far: f64| {
                    let frame = Frame::new(Point3::ORIGIN + toward * far, z, x).unwrap();
                    rows.placed(&frame).straight(frame.z().as_vec())
                };
                for far in [0.0, 1e2, 1e4, 1e6] {
                    for by in [2.1e-6, 1e-3] {
                        for (row, by) in [(1, [by, 0.0, 0.0]), (2, [0.0, by, 0.0])] {
                            let off = wall.moved(row, by);
                            assert!(!placed(&off, far), "{by:?} at {far:e} {toward:?}");
                        }
                    }
                    assert!(placed(&wall.moved(1, [1.9e-6, 0.0, 0.0]), far), "{far:e}");
                }
                for far in [0.0, 1e2, 1e4, 1e6, 1e8, 1e10] {
                    assert!(placed(&wall, far), "at {far:e} {toward:?}");
                }
            }
        }
    }

    /// Every coordinate of a wall written with six decimals, wherever it lies: still straight, down to
    /// a height of 0.01, by either end and with any of its columns first.
    #[test]
    fn a_wall_written_with_six_decimals_is_straight() {
        let written = |x: f64| (x * 1e6).round() / 1e6;
        for high in [0.01, 0.1, 1.0, 10.0, 1e4] {
            let wall = Rows::up(&[0.0, high]);
            for far in [0.0, 1e2, 1e4, 1e6] {
                for k in 0..50 {
                    let k = f64::from(k);
                    let z = Vec3::new(fmath::sin(k), 0.3 + 0.01 * k, fmath::cos(k));
                    let at = Point3::ORIGIN + Vec3::new(-0.6, 0.48, 0.64) * (far + 0.037 * k);
                    let frame = Frame::new(at, z, Vec3::new(1.0, 0.2, 0.0)).unwrap();
                    let mut rows = wall.placed(&frame);
                    for (p, _) in rows.0.iter_mut().flatten() {
                        *p = p.map(written);
                    }
                    let n = frame.z().as_vec();
                    for _ in 0..3 {
                        assert!(
                            rows.straight(n) && rows.straight(-n),
                            "{high} at {far:e}, {k}"
                        );
                        let mut turned = rows.clone();
                        turned.0.reverse();
                        assert!(turned.straight(n), "{high} at {far:e}, {k}, reversed");
                        rows.0.iter_mut().for_each(|row| row.rotate_left(1));
                    }
                }
            }
        }
    }

    /// On a low wall the angle rules and not the 2e-6: 2e-4, whichever row or column comes first.
    #[test]
    fn a_low_wall_may_lean_by_2e_4_at_most() {
        for (high, angle, straight) in [
            (0.001, 1.9e-4, true),
            (0.001, 2.1e-4, false),
            (0.009, 1.9e-4, true),
            (0.009, 2.1e-4, false),
            // from 0.01 on the 2e-6 rules
            (0.1, 1.9e-5, true),
            (0.1, 2.1e-5, false),
            (10.0, 1.9e-7, true),
            (10.0, 2.1e-7, false),
        ] {
            let wall = Rows::up(&[0.0, high]);
            for by in [[1.0, 0.0], [0.0, -1.0], [0.6, 0.8]] {
                let by = by.map(|x| x * high * angle);
                let mut leaning = vec![wall.moved(1, [by[0], by[1], 0.0])];
                leaning.extend((0..3).map(|col| {
                    wall.with(1, col, |(p, _)| {
                        p[0] += by[0];
                        p[1] += by[1];
                    })
                }));
                for mut rows in leaning {
                    for _ in 0..2 {
                        let read = [Vec3::Z, -Vec3::Z].map(|n| rows.straight(n));
                        assert_eq!(read, [straight; 2], "{high} high, {angle:e}, {by:?}");
                        rows.0.reverse();
                    }
                }
            }
        }
    }

    /// A direction may be off by a sine of 1e-9, on a net as on a cylinder: over a long wall that is more than
    /// the 2e-6, and a bow gets none of it.
    #[test]
    fn a_long_wall_may_lean_as_a_cylinder_may() {
        let wall = Rows::up(&[0.0, 5e3, 1e4]);
        for (lean, bow, straight) in [
            (0.9e-9, 0.0, true),
            (0.9e-9, 1.9e-6, true),
            (0.9e-9, 2.1e-6, false),
            (0.0, 2.1e-6, false),
            (1.3e-9, 0.0, false),
        ] {
            let mut rows = wall.moved(2, [0.0, lean * 1e4, 0.0]);
            rows = rows.moved(1, [bow, lean * 5e3, 0.0]);
            assert_eq!(rows.straight(Vec3::Z), straight, "{lean:e} {bow:e}");
            rows.0.reverse();
            assert_eq!(
                rows.straight(Vec3::Z),
                straight,
                "{lean:e} {bow:e} reversed"
            );
        }
    }

    /// Only the ratios of the weights shape a wall. One whose middle row weighs more in one column bows
    /// there, whatever factor all of them share and whether its rows are level or not.
    #[test]
    fn a_wall_bowed_by_its_weights_is_not_straight() {
        for slant in [0.0, 0.1] {
            for factor in [1.0, 2.0, 1.0 + 1e-9, 0.5] {
                for common in [1.0, 1e-14, 1e14, 1.0 / 1024.0, 1e-200] {
                    let mut rows = Rows::up(&[0.0, 0.5, 1.0]);
                    rows = rows.with(1, 1, |(p, w)| {
                        p[2] += slant;
                        *w *= factor;
                    });
                    rows.0.iter_mut().flatten().for_each(|(_, w)| *w *= common);
                    for n in [Vec3::Z, -Vec3::Z] {
                        let read = rows.straight(n);
                        assert_eq!(read, factor == 1.0, "{slant} {factor} {common:e}");
                    }
                }
            }
        }
    }

    /// Weights that differ by rounding let a wall through only where they can't lean it: over a short step
    /// the same rounding is refused.
    #[test]
    fn the_rounding_of_weights_counts_against_the_lean() {
        for (step, off, straight) in [
            (0.5, 1e-15, true),
            (0.5, 5e-13, true),
            (0.5, 5e-12, false),
            (1e-9, 0.0, true),
            (1e-9, 5e-13, false),
        ] {
            let rows = Rows::up(&[0.0, step, 1.0]);
            // not level, so that only the test of the columns can let it through
            let rows = rows.with(2, 0, |(p, _)| p[2] += 0.1);
            let rows = rows.with(1, 1, |(_, w)| *w *= 1.0 + off);
            assert_eq!(rows.straight(Vec3::Z), straight, "{step:e} {off:e}");
        }
    }

    /// A bow is measured from side to side and from row to row, so that a wall gets the same answer from
    /// either end, and a lean between two near rows isn't hidden by the wall's height.
    #[test]
    fn a_bow_is_judged_the_same_from_either_end() {
        for (z, offs, straight) in [
            ([0.0, 1.0, 2.0], [0.0, 0.9e-6, -0.9e-6], true),
            // 1.2e-6 to either side of the first row, 2.4e-6 across
            ([0.0, 1.0, 2.0], [0.0, 1.2e-6, -1.2e-6], false),
            // 1e-6 off, over a step of 0.01 and one of 0.001
            ([0.0, 0.01, 5.0], [0.0, 1e-6, 0.0], true),
            ([0.0, 0.001, 5.0], [0.0, 1e-6, 0.0], false),
            // the rows go up and down again
            ([0.0, 5.0, 2.0], [0.0, 1e-6, 0.0], false),
        ] {
            let mut rows = Rows::up(&z);
            for (row, off) in offs.into_iter().enumerate() {
                rows = rows.moved(row, [off, 0.0, 0.0]);
            }
            assert_eq!(rows.straight(Vec3::Z), straight, "{z:?} {offs:?}");
            rows.0.reverse();
            assert_eq!(rows.straight(Vec3::Z), straight, "{z:?} {offs:?} reversed");
        }
    }
}
