// Written for solidcorex. Apache-2.0.
//! A source extrusion borrowed without copying the profile's rings (the pin's
//! `faceted_exchange::geometry::ProfileExtrusion`).
//!
//! Deviations: a direction with no finite length above `1e-12` is refused
//! ([`SweepRefusal::NoDirection`]) where the pin divides by `1e-12` (a sweep vector up to
//! `1e12` times too long) or measures no volume
//! (`bug:faceted-import-short-vectors`); straightness is a [`Sense`], not a `bool`.

use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::SweepRefusal;
use crate::geometry::{Placement, bounds_of, signed_area};
use crate::mesh::Mesh;
use crate::triangulate::triangulate;

/// A source extrusion borrowed without copying the profile's rings.
#[derive(Clone, Copy, Debug)]
pub struct ProfileExtrusion<'a> {
    /// Outer polygon in placement coordinates.
    pub profile: &'a [[f64; 2]],
    /// Inner polygons in the same frame.
    pub holes: &'a [Vec<[f64; 2]>],
    /// Whether each ring (outer first) came from an analytic circle.
    pub analytic_rings: &'a [bool],
    /// Distance along the sweep direction (mm).
    pub depth_mm: f64,
    /// Sweep direction in the placement frame.
    pub direction: Vec3,
    /// Profile plane and origin.
    pub placement: &'a Placement,
}

impl ProfileExtrusion<'_> {
    /// Vector between corresponding source corners on the two ends of the extrusion.
    ///
    /// # Errors
    ///
    /// [`SweepRefusal::NoDirection`] for a direction with no finite length above `1e-12`.
    pub fn sweep_vector(&self) -> Result<Vec3, SweepRefusal> {
        let length = self.direction.length();
        if !(length.is_finite() && length > 1e-12) {
            return Err(SweepRefusal::NoDirection);
        }
        Ok(self.direction / length * self.depth_mm)
    }

    /// Bounds of the source polygon and its swept image, not its triangulation.
    ///
    /// # Errors
    ///
    /// [`SweepRefusal::NoDirection`] as [`Self::sweep_vector`]; [`SweepRefusal::EmptyProfile`]
    /// for no finite corner.
    pub fn bounds(&self) -> Result<Extent3d, SweepRefusal> {
        let sweep = self.sweep_vector()?;
        let matrix = self.placement.to_affine();
        let corners = self
            .profile
            .iter()
            .chain(self.holes.iter().filter(|h| h.len() >= 3).flatten());
        bounds_of(corners.flat_map(|&[x, y]| {
            let near = Point3::new(x, y, 0.);
            [near, near + sweep].map(|p| matrix.apply(p))
        }))
        .ok_or(SweepRefusal::EmptyProfile)
    }

    /// Polygon area less the voids, multiplied by the perpendicular distance travelled.
    ///
    /// # Errors
    ///
    /// [`SweepRefusal::NoDirection`] for a direction with no finite length above `1e-12`.
    pub fn volume_mm3(&self) -> Result<f64, SweepRefusal> {
        let Vec3 { x, y, z } = self.direction;
        let length = fmath::hypot(fmath::hypot(x, y), z);
        if !length.is_finite() || length <= 1e-12 {
            return Err(SweepRefusal::NoDirection);
        }
        let voids: f64 = self.holes.iter().map(|h| signed_area(h).abs()).sum();
        Ok((signed_area(self.profile).abs() - voids) * self.depth_mm * (z / length).abs())
    }

    /// A straight, non-degenerate sweep: along the profile's normal ([`Sense::Forward`]) or
    /// against it ([`Sense::Reversed`]); `None` for an oblique or degenerate one.
    #[must_use]
    pub fn is_straight(&self) -> Option<Sense> {
        let Vec3 { x, y, z } = self.direction;
        let len = self.direction.length();
        let sense = if z < 0. {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        (len.is_finite() && len > 1e-12 && x == 0. && y == 0. && self.profile.len() >= 3)
            .then_some(sense)
    }

    /// The solid as a closed triangle mesh in parent coordinates, its faces looking outwards.
    ///
    /// # Errors
    ///
    /// [`SweepRefusal::NoDirection`] as [`Self::sweep_vector`].
    pub fn to_mesh(&self) -> Result<Mesh, SweepRefusal> {
        let sweep = self.sweep_vector()?;
        let (points, caps) = triangulate(self.profile, self.holes);
        let n = points.len() as u32;
        let matrix = self.placement.to_affine();
        let mut positions: Vec<Point3> = points
            .iter()
            .map(|&[x, y]| matrix.apply(Point3::new(x, y, 0.)))
            .collect();
        positions.extend(
            points
                .iter()
                .map(|&[x, y]| matrix.apply(Point3::new(x, y, 0.) + sweep)),
        );
        let mut triangles = Vec::new();
        // Caps face away from the solid: the far one keeps the profile's turn, the near one is
        // flipped (and both swap for a sweep down).
        let up = sweep.z >= 0.0;
        for &[a, b, c] in &caps {
            let (near, far) = ([a, c, b], [a + n, b + n, c + n]);
            if up {
                triangles.extend([near, far]);
            } else {
                let flip = |[a, b, c]: [u32; 3]| [a, c, b];
                triangles.extend([flip(near), flip(far)]);
            }
        }
        // Walls: the outer ring runs counter-clockwise, holes clockwise, so one rule turns every
        // wall outwards.
        let mut start = 0u32;
        let holes = self.holes.iter().filter(|h| h.len() >= 3);
        let rings = std::iter::once(self.profile).chain(holes.map(Vec::as_slice));
        for (index, ring) in rings.enumerate() {
            let count = ring.len() as u32;
            let outward = (index == 0) == (signed_area(ring) > 0.0);
            for k in 0..count {
                let (a, b) = (start + k, start + (k + 1) % count.max(1));
                let [p, q, r, s] = if outward == up {
                    [a, b, b + n, a + n]
                } else {
                    [b, a, a + n, b + n]
                };
                triangles.extend([[p, q, r], [p, r, s]]);
            }
            start += count;
        }
        Ok(Mesh::new(positions, triangles))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::boxes_overlap;

    #[test]
    fn oblique_sweep_has_placed_bounds_and_perpendicular_height() {
        let frame = Placement {
            origin: Point3::new(100., 200., 300.),
            x_axis: Vec3::Y,
            ..Placement::default()
        };
        let profile = ProfileExtrusion {
            profile: &[[0., 0.], [10., 0.], [10., 6.], [0., 6.]],
            holes: &[vec![[1., 1.], [1., 3.], [4., 3.], [4., 1.]]],
            analytic_rings: &[],
            direction: Vec3::new(3., 0., -4.),
            depth_mm: 10.,
            placement: &frame,
        };
        // Truth by hand: the sweep is (6, 0, -8); local (x, y, z) lands at (100 - y, 200 + x,
        // 300 + z), so x in [0, 16] and y in [0, 6] give X in [94, 100], Y in [200, 216].
        // Volume: (60 - 6) times the height 10 · 4/5 = 8.
        let bounds = profile.bounds().unwrap();
        assert_eq!(bounds.min(), Point3::new(94., 200., 292.));
        assert_eq!(bounds.max(), Point3::new(100., 216., 300.));
        assert_eq!(profile.volume_mm3(), Ok(432.));
        let box_of =
            |lo: [f64; 3], hi: [f64; 3]| bounds_of([Point3::from(lo), Point3::from(hi)]).unwrap();
        assert!(!boxes_overlap(
            &bounds,
            &box_of([100., 202., 294.], [102., 209., 299.]),
            1e-6
        ));
        assert!(boxes_overlap(
            &bounds,
            &box_of([99., 202., 294.], [102., 209., 299.]),
            1e-6
        ));
    }

    #[test]
    fn an_extrusion_with_a_hole_meshes_to_its_own_volume() {
        // An L-shaped (concave) outline with a square hole, swept up and down.
        let outline = [
            [0.0, 0.0],
            [400.0, 0.0],
            [400.0, 100.0],
            [100.0, 100.0],
            [100.0, 300.0],
            [0.0, 300.0],
        ];
        let holes = [vec![[20.0, 20.0], [60.0, 20.0], [60.0, 60.0], [20.0, 60.0]]];
        let frame = Placement {
            origin: Point3::new(10.0, 20.0, 30.0),
            ..Placement::default()
        };
        for direction in [Vec3::Z, -Vec3::Z] {
            let extrusion = ProfileExtrusion {
                profile: &outline,
                holes: &holes,
                analytic_rings: &[],
                depth_mm: 50.0,
                direction,
                placement: &frame,
            };
            let expected = (400.0 * 100.0 + 100.0 * 200.0 - 40.0 * 40.0) * 50.0;
            assert!((extrusion.volume_mm3().unwrap() - expected).abs() < 1e-6);
            let mesh = extrusion.to_mesh().unwrap();
            assert!(mesh.is_closed());
            assert!(
                (mesh.volume_mm3() - expected).abs() < 1e-6,
                "closed and outward"
            );
        }
    }

    #[test]
    fn a_profile_in_map_coordinates_meshes_as_it_does_at_the_origin() {
        // Written 5500 km out and placed back to the origin; every number here is exact.
        let (east, north) = (450_000_000.0, 5_500_000_000.0);
        let square = |from: f64, to: f64| -> Vec<[f64; 2]> {
            [[from, from], [to, from], [to, to], [from, to]]
                .map(|[x, y]| [east + x, north + y])
                .to_vec()
        };
        let turned = |mut ring: Vec<[f64; 2]>| {
            ring.reverse();
            ring
        };
        let frame = Placement {
            origin: Point3::new(-east, -north, 0.0),
            ..Placement::default()
        };
        let (plate, hole) = (square(0.0, 200.0), square(95.0, 105.0));
        let cases = [
            (plate.clone(), vec![hole.clone()], 39_900.0),
            (plate, vec![turned(hole.clone())], 39_900.0),
            (hole.clone(), vec![], 100.0),
            (turned(hole), vec![], 100.0),
        ];
        for (profile, holes, area) in &cases {
            let extrusion = ProfileExtrusion {
                profile,
                holes,
                analytic_rings: &[],
                depth_mm: 8.0,
                direction: Vec3::Z,
                placement: &frame,
            };
            let mesh = extrusion.to_mesh().unwrap();
            assert!(mesh.is_closed(), "{profile:?} less {holes:?}");
            assert!((mesh.volume_mm3() - area * 8.0).abs() < 1e-6);
            assert_eq!(extrusion.volume_mm3(), Ok(area * 8.0));
        }
    }

    #[test]
    fn a_sweep_with_no_direction_is_refused() {
        let frame = Placement::default();
        let flat = ProfileExtrusion {
            profile: &[[0., 0.], [1., 0.], [0., 1.]],
            holes: &[],
            analytic_rings: &[],
            direction: Vec3::ZERO,
            depth_mm: 1.,
            placement: &frame,
        };
        assert_eq!(flat.volume_mm3(), Err(SweepRefusal::NoDirection));
        assert_eq!(flat.to_mesh(), Err(SweepRefusal::NoDirection));
        assert_eq!(flat.bounds(), Err(SweepRefusal::NoDirection));
        assert_eq!(flat.is_straight(), None);
    }
}
