// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_cage/projection.rs` (pin 08ddd4cd09), which has no upstream.
// Changes: points and the origin are `Point3`, the direction a `Vec3`; the covariance
// eigensystem is `scx_num::matrix::Matrix::eigen_system_jacobi` (the pin's `geom::matrix`), its
// errors kept as `CageError::Num`.
//! Orthogonal projection onto authored or least-squares line and plane axes.
//!
//! | pin (`geom::form_cage::projection`) | here |
//! |---|---|
//! | `Projection`, `project` | [`Projection`], [`project`] |
//! | `bounded`, `principal_axis` | private, same names |

use scx_num::matrix::Matrix;
use scx_num::vector3d::{Point3, Vec3};

use super::{COORDINATE_LIMIT, MAX_POINTS, bad, unit};
use crate::error::Result;

/// The pin's least spread of a selection that has a best-fit direction (`1e-10`).
const MIN_SPREAD: f64 = 1e-10;
/// The pin's least relative gap between the chosen and the next covariance axis (`1e-10`).
const AXIS_GAP: f64 = 1e-10;
/// The pin's floor on the largest covariance value the gap is relative to (`1e-14`).
const AXIS_GAP_FLOOR: f64 = 1e-14;

/// Geometric target for the projection.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Projection {
    /// Project onto a line.
    Line,
    /// Project onto a plane.
    Plane,
}

/// Project onto a line direction or plane normal through the supplied origin. An omitted
/// direction fits the corresponding principal axis. An omitted origin uses the selection
/// centroid.
pub fn project(
    points: &[Point3],
    tool: Projection,
    direction: Option<Vec3>,
    origin: Option<Point3>,
) -> Result<Vec<Point3>> {
    let minimum = match tool {
        Projection::Line => 2,
        Projection::Plane => 3,
    };
    if !(minimum..=MAX_POINTS).contains(&points.len())
        || points.iter().any(|&point| !bounded(point))
        || origin.is_some_and(|point| !bounded(point))
    {
        return Err(bad(
            "select enough finite points within the Form coordinate budget",
        ));
    }
    let center = (points
        .iter()
        .fold(Vec3::ZERO, |sum, point| sum + point.to_vec())
        / points.len() as f64)
        .to_point();
    let axis = match direction {
        Some(direction) => {
            unit(direction).ok_or_else(|| bad("projection direction must be finite and nonzero"))?
        }
        None => principal_axis(points, center, tool)?,
    };
    let origin = origin.unwrap_or(center);
    points
        .iter()
        .map(|&point| {
            let component = axis * (point - origin).dot(axis);
            let projected = match tool {
                Projection::Line => origin + component,
                Projection::Plane => point - component,
            };
            if !bounded(projected) {
                return Err(bad("projected points exceed the Form coordinate budget"));
            }
            Ok(projected)
        })
        .collect()
}

fn bounded(point: Point3) -> bool {
    point.is_finite() && point.max_dimension() <= COORDINATE_LIMIT
}

fn principal_axis(points: &[Point3], center: Point3, tool: Projection) -> Result<Vec3> {
    let scale = points
        .iter()
        .map(|&point| (point - center).length())
        .fold(0.0_f64, f64::max);
    if scale < MIN_SPREAD {
        return Err(bad("coincident points do not define a best-fit direction"));
    }
    let mut covariance = Matrix::new(3, 3);
    for &point in points {
        let q = ((point - center) / scale).to_array();
        for (i, a) in q.into_iter().enumerate() {
            for (j, b) in q.into_iter().enumerate() {
                covariance.add_to(i, j, a * b / points.len() as f64)?;
            }
        }
    }
    let eigen = covariance.eigen_system_jacobi()?;
    let [smallest, middle, largest] = eigen.values.as_slice() else {
        return Err(bad("missing covariance axes"));
    };
    let (column, gap) = match tool {
        Projection::Line => (2, largest - middle),
        Projection::Plane => (0, middle - smallest),
    };
    if gap.abs() < AXIS_GAP * largest.abs().max(AXIS_GAP_FLOOR) {
        return Err(bad(
            "selection has no unique best-fit direction; specify an axis",
        ));
    }
    let axis = Vec3::new(
        eigen.vectors.at(0, column)?,
        eigen.vectors.at(1, column)?,
        eigen.vectors.at(2, column)?,
    );
    unit(axis).ok_or_else(|| bad("invalid best-fit direction"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fits_tilted_axes_and_rejects_ambiguous_fits() {
        let axis = unit(Vec3::X + Vec3::Z).unwrap();
        let perpendicular = unit(Vec3::X - Vec3::Z).unwrap();
        let center = Point3::new(7.0, -3.0, 2.0);
        let line = [
            center - axis * 4.0,
            center + axis * 4.0,
            center + perpendicular,
            center - perpendicular,
        ];
        let fitted = project(&line, Projection::Line, None, None).unwrap();
        for (actual, expected) in fitted.into_iter().zip([line[0], line[1], center, center]) {
            assert!((actual - expected).length() < 1e-12);
        }
        let plane = [
            center - axis * 4.0,
            center + axis * 4.0,
            center + Vec3::Y * 3.0,
            center - Vec3::Y * 3.0,
            center + perpendicular,
            center - perpendicular,
        ];
        let fitted = project(&plane, Projection::Plane, None, None).unwrap();
        for (actual, expected) in fitted
            .into_iter()
            .zip([plane[0], plane[1], plane[2], plane[3], center, center])
        {
            assert!((actual - expected).length() < 1e-12);
        }
        assert!(project(&line[..2], Projection::Plane, None, None).is_err());
        assert!(
            project(
                &[
                    center - axis,
                    center + axis,
                    center - perpendicular,
                    center + perpendicular
                ],
                Projection::Line,
                None,
                None
            )
            .is_err()
        );
    }
}
