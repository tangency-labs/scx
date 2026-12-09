// Written for solidcorex. Apache-2.0.
//! The frame the heal's reach is held in (PF808). Every box the heal's gate reads (what a
//! closure adds, the deleted faces' boxes, the boxes of the faces it tests) is an axis box in
//! one frame, picked for each piece up front from all its deleted faces: a surface's own
//! frame along whose axes every deleted face lies. A body turned in space has its rounds,
//! holes and walls along that frame, as the same body unturned has them along the axes, so
//! its boxes are as tight as the unturned body's; along the world axes they are loose (a
//! turned round's box spans its whole rim), and the gate named faces the heal never reaches.
//!
//! Where no frame holds every deleted face (mitred chamfers deleted together), or that frame's
//! axes are the world axes up to order and sign (every body built along
//! the axes), the reach is held in world coordinates and every box is the one it was, bit for
//! bit. Any frame is correct: each box holds what it bounds in its own frame, and every test
//! reads points and boxes in the same frame. The choice only makes the boxes tight.

use scx_brep::{Brep, Face, FaceId, Finished};
use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;

use super::{box_corners, enclose};
use crate::error::{LocalDefect, LocalError};

/// How near each axis of a deleted face's frame must lie to a world axis (its largest
/// component's magnitude within this of one) for the reach to stay in world coordinates.
/// Only the choice of frame rests on it: both frames give certified boxes. A frame made along
/// the axes carries at most the rounding of the rotation that made it, many orders below
/// this; a turned body's lies far from it.
const ALONG_AXES: f64 = 1e-12;

/// The frame the reach is held in: the rotation from world coordinates into it, or none for
/// world coordinates.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Held {
    into: Option<Turn>,
}

/// The first of `frames` (each its x, y and z axes) along whose axes every direction of
/// `dirs` lies, within [`ALONG_AXES`]; `None` where none holds them all.
fn shared(frames: Vec<[Vec3; 3]>, dirs: &[Vec3]) -> Option<[Vec3; 3]> {
    let parallel = |a: &Vec3, b: &Vec3| (1.0 - a.dot(*b).abs()).abs() <= ALONG_AXES;
    frames
        .into_iter()
        .find(|axes| dirs.iter().all(|d| axes.iter().any(|a| parallel(a, d))))
}

/// A rotation about the origin and its inverse.
#[derive(Debug, Clone, Copy)]
struct Turn {
    into: Affine,
    back: Affine,
}

impl Held {
    /// World coordinates.
    pub(crate) const WORLD: Self = Self { into: None };

    /// The frame of the piece whose deleted faces are `faces`, decided from all of them: the
    /// first of their surfaces' frames (a plane, cylinder, cone, sphere or torus), turned about
    /// the origin, along whose axes every face's own direction lies (a plane's normal, a
    /// cylinder's, cone's or torus's axis; a sphere, a NURBS or procedural surface has none).
    /// A surface of revolution is the same turned about its axis, so its frame's other axes
    /// are not its own: they are taken from another face's direction square to the axis where
    /// one is, else from the world where the axis lies along a world axis (a hole whose seam
    /// is turned in a body built along the axes, PF1485), else its frame as made.
    /// World coordinates where no frame holds them all (mitred chamfers deleted together), or
    /// where it lies along the axes: the boxes then are the ones they were, bit for bit.
    pub(crate) fn of(body: &Brep, faces: &[FaceId]) -> Self {
        let along = |v: &Vec3| {
            let m = v.x.abs().max(v.y.abs()).max(v.z.abs());
            (1.0 - m).abs() <= ALONG_AXES
        };
        let mut made = Vec::with_capacity(faces.len());
        let mut dirs = Vec::with_capacity(faces.len());
        for f in faces.iter().filter_map(|&f| body.face(f)) {
            let (frame, dir, round) = match f.surface() {
                Surface::Plane(s) => (s.frame(), Some(*s.frame().z()), false),
                Surface::Cylinder(s) => (s.frame(), Some(*s.frame().z()), true),
                Surface::Cone(s) => (s.frame(), Some(*s.frame().z()), true),
                Surface::Sphere(s) => (s.frame(), None, false),
                Surface::Torus(s) => (s.frame(), Some(*s.frame().z()), true),
                _ => continue,
            };
            made.push(([*frame.x(), *frame.y(), *frame.z()], round));
            dirs.extend(dir);
        }
        let square = |a: &Vec3, b: &Vec3| a.dot(*b).abs() <= ALONG_AXES;
        let mut frames = Vec::with_capacity(made.len());
        for (axes, round) in made {
            if round {
                let z = axes[2];
                // Each made square to the axis, so the three stay a rotation to rounding.
                for d in dirs.iter().filter(|d| square(d, &z)) {
                    if let Some(x) = (*d - z * d.dot(z)).normalized().map(|u| *u) {
                        frames.push([x, z.cross(x), z]);
                    }
                }
                if along(&z) {
                    frames.push([Vec3::X, Vec3::Y, Vec3::Z]);
                }
            }
            frames.push(axes);
        }
        let Some(axes) = shared(frames, &dirs) else {
            return Self::WORLD;
        };
        if axes.iter().all(along) {
            return Self::WORLD;
        }
        let [x, y, z] = axes;
        let back = Affine::from_axes(x, y, z, Point3::ORIGIN);
        // The inverse of a rotation is its transpose.
        let into = Affine::from_axes(
            Vec3::new(x.x, y.x, z.x),
            Vec3::new(x.y, y.y, z.y),
            Vec3::new(x.z, y.z, z.z),
            Point3::ORIGIN,
        );
        Self {
            into: Some(Turn { into, back }),
        }
    }

    /// Whether the reach is held in world coordinates.
    pub(crate) const fn is_world(&self) -> bool {
        self.into.is_none()
    }

    /// `p`, a world point, in the frame.
    pub(crate) fn point(&self, p: Point3) -> Point3 {
        self.into.map_or(p, |t| t.into.apply(p))
    }

    /// `v`, a world vector, in the frame.
    pub(crate) fn vec(&self, v: Vec3) -> Vec3 {
        self.into.map_or(v, |t| t.into.apply_vec(v))
    }

    /// `n`, a world NURBS surface, turned into the frame (its control points turned); `None`
    /// where the turn fails.
    pub(crate) fn net(&self, n: NurbsSurface<3>) -> Option<NurbsSurface<3>> {
        match self.into {
            None => Some(n),
            Some(t) => n.transformed(&t.into).ok(),
        }
    }

    /// `p`, a point of the frame, in world coordinates.
    pub(crate) fn world(&self, p: Point3) -> Point3 {
        self.into.map_or(p, |t| t.back.apply(p))
    }

    /// The box in the frame of the world points `points`.
    pub(crate) fn hull(&self, points: impl IntoIterator<Item = Point3>) -> Option<Extent3d> {
        Extent3d::hull(points.into_iter().map(|p| self.point(p)))
    }

    /// The corners of `b`, a box of the frame, in world coordinates: points whose hull holds
    /// it (a convex distance is greatest at one of them).
    pub(crate) fn corners(&self, b: &Extent3d) -> Vec<Point3> {
        let mut out = box_corners(b);
        if self.into.is_some() {
            for p in &mut out {
                *p = self.world(*p);
            }
        }
        out
    }

    /// Whether the world point `p` lies in `b`, a box of the frame, within `by`.
    pub(crate) fn contains(&self, b: &Extent3d, p: Point3, by: f64) -> bool {
        b.contains_point(self.point(p), by)
    }

    /// The box in the frame of `c` over `[a, b]`: the curve turned into the frame, enclosed
    /// over the turned range.
    pub(crate) fn curve(&self, c: &Curve, a: f64, b: f64) -> Result<Extent3d, LocalError> {
        let Some(t) = self.into else {
            return enclose(c, a, b);
        };
        let (turned, shift) = c.transformed(&t.into).map_err(|_| LocalDefect::NoBox)?;
        let (s, e) = (shift.apply(a), shift.apply(b));
        enclose(&turned, s.min(e), s.max(e))
    }

    /// [`Held::curve`] where `world` is the world box of `c` over `[a, b]` already: that box
    /// itself in world coordinates.
    pub(crate) fn curve_from(
        &self,
        world: Extent3d,
        c: &Curve,
        a: f64,
        b: f64,
    ) -> Result<Extent3d, LocalError> {
        if self.into.is_none() {
            return Ok(world);
        }
        self.curve(c, a, b)
    }

    /// The box in the frame of `s` over the uv box `uv`.
    pub(crate) fn surface(&self, s: &Surface, uv: Extent2d) -> Option<Extent3d> {
        let Some(t) = self.into else {
            return s.box_over(uv);
        };
        let (turned, map) = s.transformed(&t.into).ok()?;
        let (lo, hi) = (uv.min(), uv.max());
        let corners = [
            lo,
            hi,
            scx_num::vector2d::Point2::new(lo.x, hi.y),
            scx_num::vector2d::Point2::new(hi.x, lo.y),
        ];
        let over = Extent2d::hull(corners.map(|p| map.apply(p)))?;
        turned.box_over(over)
    }

    /// The box in the frame of face `face`: its stored box in world coordinates; in a turned
    /// frame, its surface over its uv box grown by the face's own accuracy and `zone` (the
    /// face's surface points; the stored box also holds its rim's records, research 98), met
    /// with the stored box's corners turned.
    pub(crate) fn face(&self, face: Face<'_, Finished>, zone: f64) -> Option<Extent3d> {
        let stored = face.bounding_box()?;
        if self.into.is_none() {
            return Some(stored);
        }
        let loose = self.hull(box_corners(&stored))?;
        let grow = face.accuracy().map_or(0.0, |a| a.length().mm()) + zone;
        let tight = face
            .uv_box()
            .and_then(|uv| self.surface(face.surface(), uv))
            .and_then(|b| b.expanded(grow))
            .and_then(|b| b.intersect(loose));
        Some(tight.unwrap_or(loose))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plane's frame: `z` its unit normal, `x` a unit vector square to it.
    fn plane(x: Vec3, z: Vec3) -> [Vec3; 3] {
        [x, z.cross(x), z]
    }

    /// Four mitred chamfers round a block's top, deleted together: no one frame holds all
    /// four normals, so the piece stays in world coordinates (PF808). Two of them, facing
    /// each other across the top, share the frame of either.
    #[test]
    fn faces_along_different_frames_share_none() {
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let chamfers = [
            plane(Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, s, s)),
            plane(Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, -s, s)),
            plane(Vec3::new(0.0, 1.0, 0.0), Vec3::new(s, 0.0, s)),
            plane(Vec3::new(0.0, 1.0, 0.0), Vec3::new(-s, 0.0, s)),
        ];
        let normals: Vec<Vec3> = chamfers.iter().map(|f| f[2]).collect();
        assert!(shared(chamfers.to_vec(), &normals).is_none());
        assert!(shared(chamfers[..2].to_vec(), &normals[..2]).is_some());
    }
}
