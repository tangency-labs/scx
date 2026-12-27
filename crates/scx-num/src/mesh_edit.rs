// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/mesh_edit.rs` (pin
// 08ddd4cd09, #8877), which has no upstream.
// Changes: the placement is scx's [`Affine`]: the pin's row `m[axis]` (the image of an axis)
// is the affine's axis image, and its column `m[0..3][axis]` is the `axis` coordinate of
// each axis image. `crossing` refuses each point not finite (the pin only a result not
// finite), and holds where a difference of coordinates overflows.
//! Point operations for editing and importing the polygon cages of Forms: a weighted shape
//! move, a placement's winding and units, and the snap, crossing and mirror of a coordinate
//! plane.
//!
//! | Rust | solidcore (`geom::mesh_edit`) |
//! |---|---|
//! | [`deform`], [`reverses_winding`], [`placed_point`] | the same |
//! | [`snap_to_plane`], [`crossing`], [`mirror`] | the same |
//! | [`mirror_seam_limit`], [`plane_snap_limit`] | the same |

use crate::math::Affine;
use crate::vector3d::{Point3, Vec3};

/// `point` moved by `weight` of the shape's offset `shape - reference`; `None` where that is
/// not finite.
#[must_use]
pub fn deform(point: Point3, shape: Point3, reference: Point3, weight: f64) -> Option<Point3> {
    let result = point + (shape - reference) * weight;
    result.is_finite().then_some(result)
}

/// Whether the placement `frame` reverses the winding of a polygon (its determinant is
/// negative); `None` where the determinant is not finite or smaller in size than `minimum`,
/// the importer's least scale.
#[must_use]
pub fn reverses_winding(frame: &Affine, minimum: f64) -> Option<bool> {
    let det = frame.x_axis().dot(frame.y_axis().cross(frame.z_axis()));
    (det.is_finite() && det.abs() >= minimum).then_some(det < 0.0)
}

/// `point` placed by `frame`, then given in `unit`; `None` where that is not finite.
#[must_use]
pub fn placed_point(frame: &Affine, point: Point3, unit: f64) -> Option<Point3> {
    let placed = (frame.apply(point).to_vec() * unit).to_point();
    placed.is_finite().then_some(placed)
}

/// `point` with its `axis` coordinate snapped to zero where it is within `tolerance` of the
/// coordinate plane, on either side.
#[must_use]
pub fn snap_to_plane(mut point: [f64; 3], axis: usize, tolerance: f64) -> [f64; 3] {
    if let Some(value) = point.get_mut(axis).filter(|value| value.abs() <= tolerance) {
        *value = 0.0;
    }
    point
}

/// Where the segment from `a` to `b` crosses the coordinate plane `axis = 0` (the parameter
/// clamped to the segment, the `axis` coordinate exactly zero); `None` for an axis out of
/// range, a point not finite, or a segment in the plane.
#[must_use]
pub fn crossing(a: [f64; 3], b: [f64; 3], axis: usize) -> Option<[f64; 3]> {
    if !a.iter().chain(&b).all(|x| x.is_finite()) {
        return None;
    }
    // Where a difference overflows, the same at half the size. Each coordinate has its own
    // test: half of a coordinate that is almost zero can be zero.
    let half = |a: f64, b: f64| {
        if (b - a).is_finite() {
            (a, b, 1.0)
        } else {
            (a * 0.5, b * 0.5, 0.5)
        }
    };
    let (&da, &db) = a.get(axis).zip(b.get(axis))?;
    let (da, db, _) = half(da, db);
    let t = (da / (da - db)).clamp(0.0, 1.0);
    let along = |a: f64, b: f64| {
        let (a, b, size) = half(a, b);
        (a + (b - a) * t) / size
    };
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    let mut point = [along(ax, bx), along(ay, by), along(az, bz)];
    *point.get_mut(axis)? = 0.0;
    point.iter().all(|p| p.is_finite()).then_some(point)
}

/// `point` reflected in the coordinate plane `axis = 0`, and whether it lies within
/// `seam_limit` of the plane, where it is put on the plane and merges with its mirror.
#[must_use]
pub fn mirror(mut point: [f64; 3], axis: usize, seam_limit: f64) -> ([f64; 3], bool) {
    let Some(value) = point.get_mut(axis) else {
        return (point, false);
    };
    let merge = value.abs() < seam_limit;
    *value = if merge { 0.0 } else { -*value };
    (point, merge)
}

/// The distance from the coordinate plane `axis = 0` of the placement within which a point
/// and its mirror lie `tolerance` apart in object space: `tolerance / (2 |image of axis|)`.
#[must_use]
pub fn mirror_seam_limit(frame: &Affine, axis: usize, tolerance: f64) -> Option<f64> {
    let image = [frame.x_axis(), frame.y_axis(), frame.z_axis()]
        .get(axis)
        .copied()?;
    let length = image.length();
    (length.is_finite() && length > 0.0).then(|| tolerance / (2.0 * length))
}

/// The bound on the coordinate `axis` of `frame` that is the object-space distance
/// `tolerance` from that coordinate plane. The coordinate is a plane equation in object
/// space, so the length of its normal converts the distance even under a sheared placement.
#[must_use]
pub fn plane_snap_limit(frame: &Affine, axis: usize, tolerance: f64) -> Option<f64> {
    if axis >= 3 || !tolerance.is_finite() || tolerance < 0.0 {
        return None;
    }
    let row = |v: Vec3| v.to_array().get(axis).copied();
    let normal = Vec3::new(
        row(frame.x_axis())?,
        row(frame.y_axis())?,
        row(frame.z_axis())?,
    );
    let length = normal.length();
    let limit = tolerance * length;
    (length.is_finite() && length > 0.0 && limit.is_finite()).then_some(limit)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plane_snap_distance_is_measured_in_object_space() {
        let place = |xx: f64, yx: f64| {
            Affine::from_axes(
                Vec3::new(xx, 0.0, 0.0),
                Vec3::new(yx, 1.0, 0.0),
                Vec3::Z,
                Point3::ORIGIN,
            )
        };
        assert_eq!(plane_snap_limit(&place(1.0, 0.0), 0, 0.001), Some(0.001));
        assert_eq!(plane_snap_limit(&place(0.5, 0.0), 0, 0.001), Some(0.0005));
        let frame = place(0.5, 1.0);
        let limit = plane_snap_limit(&frame, 0, 0.001).expect("a limit");
        assert!((limit - 0.001 * 1.25_f64.sqrt()).abs() < 1e-15);
        assert_eq!(plane_snap_limit(&frame, 3, 0.001), None);
        assert_eq!(plane_snap_limit(&frame, 0, f64::NAN), None);
        assert_eq!(plane_snap_limit(&frame, 0, -1.0), None);
        assert_eq!(plane_snap_limit(&place(0.0, 0.0), 0, 0.001), None);
    }

    #[test]
    fn bisect_snaps_both_sides_of_the_plane_and_pins_crossings() {
        assert_eq!(snap_to_plane([-0.001, 2.0, 3.0], 0, 0.001), [0.0, 2.0, 3.0]);
        assert_eq!(snap_to_plane([0.001, 2.0, 3.0], 0, 0.001), [0.0, 2.0, 3.0]);
        assert_eq!(
            snap_to_plane([0.002, 2.0, 3.0], 0, 0.001),
            [0.002, 2.0, 3.0]
        );
        assert_eq!(
            crossing([-1.0, 2.0, 3.0], [3.0, 6.0, 3.0], 0),
            Some([0.0, 3.0, 3.0])
        );
    }

    /// A point not finite has no crossing, and finite points far apart have theirs.
    #[test]
    fn a_crossing_holds_for_each_pair_of_finite_points() {
        let a = [1.0, 2.0, 3.0];
        for bad in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            for axis in 0..3 {
                for place in 0..3 {
                    let mut b = [-1.0, 6.0, -3.0];
                    b[place] = bad;
                    assert_eq!(crossing(a, b, axis), None, "{b:?} {axis}");
                    assert_eq!(crossing(b, a, axis), None, "{b:?} {axis}");
                }
            }
        }
        // the difference overflows along the axis, then beside it
        assert_eq!(
            crossing([-1e308, 2.0, 3.0], [1e308, 6.0, 3.0], 0),
            Some([0.0, 4.0, 3.0])
        );
        assert_eq!(
            crossing([-1.0, -1e308, 3.0], [1.0, 1e308, 3.0], 0),
            Some([0.0, 0.0, 3.0])
        );
        // the least numbers along the axis keep their place where another difference overflows
        let s = f64::from_bits(1);
        let [x, y, z] = crossing([-s, -1e308, s], [2.0 * s, 1e308, s], 0).expect("a crossing");
        assert_eq!((x, z), (0.0, s));
        assert!((y / (-1e308 / 3.0) - 1.0).abs() < 1e-15, "{y:e}");
        // a segment in the plane has no one crossing
        assert_eq!(crossing([0.0, 2.0, 3.0], [0.0, 6.0, 3.0], 0), None);
    }

    #[test]
    fn shape_delta_and_weight_preserve_the_reference_offset() {
        let point = Point3::new(2.0, 4.0, 6.0);
        let shape = Point3::new(8.0, 2.0, 4.0);
        let reference = Point3::new(4.0, 2.0, 2.0);
        assert_eq!(
            deform(point, shape, reference, 0.5),
            Some(Point3::new(4.0, 4.0, 7.0))
        );
        assert_eq!(
            deform(Point3::ORIGIN, shape, Point3::ORIGIN, 0.5),
            Some(Point3::new(4.0, 1.0, 2.0))
        );
    }

    /// Not in the pin's tests: winding, units, mirror and its seam.
    #[test]
    fn winding_units_and_mirror() {
        let flip = Affine::from_axes(-Vec3::X, Vec3::Y * 2.0, Vec3::Z, Point3::ORIGIN);
        assert_eq!(reverses_winding(&flip, 1e-9), Some(true));
        assert_eq!(reverses_winding(&Affine::IDENTITY, 1e-9), Some(false));
        assert_eq!(reverses_winding(&flip, 3.0), None);
        assert_eq!(
            placed_point(&flip, Point3::new(1.0, 1.0, 1.0), 10.0),
            Some(Point3::new(-10.0, 20.0, 10.0))
        );
        assert_eq!(mirror([0.5, 1.0, 2.0], 0, 0.1), ([-0.5, 1.0, 2.0], false));
        assert_eq!(mirror([0.05, 1.0, 2.0], 0, 0.1), ([0.0, 1.0, 2.0], true));
        assert_eq!(mirror_seam_limit(&flip, 1, 0.4), Some(0.1));
        assert_eq!(mirror_seam_limit(&flip, 3, 0.4), None);
    }
}
