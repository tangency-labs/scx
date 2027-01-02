// Written for solidcorex. Apache-2.0.
//! The frame the heal's reach is held in (PF808). Every box the heal's gate reads (what a
//! closure adds, the deleted faces' boxes, the boxes of the faces it tests) is an axis box in
//! one frame, picked for each piece up front from all its deleted faces: a surface's own
//! frame along whose axes every deleted face lies. A body turned in space has its rounds,
//! holes and walls along that frame, as the same body unturned has them along the axes, so
//! its boxes are as tight as the unturned body's; along the world axes they are loose (a
//! turned round's box spans its whole rim), and the gate named faces the heal never reaches.
//!
//! Where no frame holds every deleted face (mitred chamfers deleted together), a round's axis
//! completed by another deleted face's direction turned square to it is taken (row PF4092);
//! where there is no such round either, or that frame's axes are the world axes up to order and sign (every body built along
//! the axes), the reach is held in world coordinates and every box is the one it was, bit for
//! bit. Any frame is correct: each box holds what it bounds in its own frame, and every test
//! reads points and boxes in the same frame. The choice only makes the boxes tight.
//!
//! A lone round's axis (a hole) is completed by the kept faces nearest it square to it (row
//! PF5621: the first layer of faces, walked out from the hole by shared edges, holding one;
//! there the frame its faces' extents across the axis weigh most), never by the world first,
//! so a body moved rigidly holds its reach in about the same frame moved with it, and deletes
//! as it does unmoved. A heuristic: faces far off can still be in that layer.

use std::collections::BTreeSet;

use scx_brep::{Brep, Face, FaceId, Finished};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::AXIS_TOLERANCE;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{Surface, UvMap};

use super::enclose;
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

/// The frame of a net that is a revolution ([`scx_surface::net_revolution`]) or flat, as the
/// surface it stands for has one, and whether it turns about its `z` (row PF7739: a ring of
/// bores in a drum, every face a net): `z` its axis or its normal, `x` along the net. Only the choice of
/// frame rests on it, so a net read a rounding off its surface costs tightness, never a
/// certificate.
fn net_axes(n: &NurbsSurface<3>) -> Option<([Vec3; 3], bool)> {
    let points: Vec<Point3> = n
        .points()
        .points()
        .iter()
        .map(|p| Point3::from_array(*p))
        .collect();
    let square = |v: Vec3, z: Vec3| (v - z * v.dot(z)).normalized().map(|u| *u);
    let farthest = |from: Point3, z: Vec3| {
        let off = |p: &Point3| (*p - from) - z * (*p - from).dot(z);
        let far = points
            .iter()
            .max_by(|a, b| off(a).length_squared().total_cmp(&off(b).length_squared()))?;
        square(off(far), z)
    };
    if let Some(r) = scx_surface::net_revolution(n) {
        let z = r.axis.normalized().map(|z| *z)?;
        let x = farthest(r.centre, z)?;
        return Some(([x, z.cross(x), z], true));
    }
    let o = *points.first()?;
    // along the first row of the net where it has a length (a side, on a net of four)
    let row = n
        .points()
        .ncols()
        .checked_sub(1)
        .and_then(|k| points.get(k));
    let x = row
        .and_then(|p| (*p - o).normalized().map(|u| *u))
        .or_else(|| farthest(o, Vec3::ZERO))?;
    let y = farthest(o, x)?;
    let z = x.cross(y);
    let size = points.iter().map(|p| (*p - o).length()).fold(0.0, f64::max);
    points
        .iter()
        .all(|p| (*p - o).dot(z).abs() <= ALONG_AXES * size)
        .then_some(([x, y, z], false))
}

/// The direction of a surface's own frame that fixes it: a plane's normal, a cylinder's,
/// cone's or torus's axis, and the same of a net that stands for one ([`net_axes`]); none
/// for a sphere, any other NURBS or a procedural surface.
fn direction(s: &Surface) -> Option<Vec3> {
    match s {
        Surface::Nurbs(n) => net_axes(n).map(|([_, _, z], _)| z),
        Surface::Plane(s) => Some(*s.frame().z()),
        Surface::Cylinder(s) => Some(*s.frame().z()),
        Surface::Cone(s) => Some(*s.frame().z()),
        Surface::Torus(s) => Some(*s.frame().z()),
        _ => None,
    }
}

/// The frame about the axis `z` of a deleted round (row PF5621) given by the kept faces
/// nearest the deleted faces `faces`: its x axis. The faces are walked outwards from the
/// deleted piece by shared edges, each face once, a layer at a time (a layer: the faces one
/// more edge away); the first layer holding a face whose direction ([`direction`]) is square
/// to `z` decides. Each such face is weighed by its extent across `z` ([`across`]: the
/// diagonal of its box's x and y in the frame its own direction gives about `z`); the frame
/// about `z` holding the most weight is taken, on a tie the frame of the first met in the
/// walk. A turn about `z` loosens a face's box by about its extent across `z` times the turn,
/// so a face's extent along `z` does not count: deep pockets turned beside a hole do not
/// outweigh the plate's walls. This is a heuristic for a tight frame, not a bound: the
/// layer can reach far faces on a large carrier, and the frame taken need not keep the boxes
/// tightest. Read from the body alone, so a body moved rigidly takes about the same frame
/// moved with it, and a hole in a block turned in space is held along the block's faces as it
/// is unturned (along the world axes, there the world). `None` where no face reached has a
/// direction square to `z` (a body of revolution about the axis, or one whose faces there are
/// oblique or free-form).
fn body_square(body: &Brep, faces: &[FaceId], z: Vec3) -> Option<Vec3> {
    let square = |a: &Vec3, b: &Vec3| a.dot(*b).abs() <= ALONG_AXES;
    let mut seen: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut layer: Vec<FaceId> = faces.to_vec();
    while !layer.is_empty() {
        let mut next = Vec::new();
        for &f in &layer {
            for n in super::adjacent(body, f) {
                if seen.insert(n) {
                    next.push(n);
                }
            }
        }
        // this layer's directions square to `z`, each a unit vector, with its face's extent
        // across `z`
        let dirs: Vec<(Vec3, f64)> = next
            .iter()
            .filter_map(|&f| body.face(f))
            .filter_map(|f| {
                let d = direction(f.surface()).filter(|d| square(d, &z))?;
                let u = (d - z * d.dot(z)).normalized().map(|u| *u)?;
                Some((u, across(f, u, z)))
            })
            .collect();
        if let Some(x) = most_along(&dirs, z) {
            return Some(x);
        }
        layer = next;
    }
    None
}

/// The extent of face `f` across the axis `z`, in the frame about `z` with x along `u`
/// (the face's own direction projected square to `z`): the diagonal of its box's x and y
/// there. [`Held::face`] bounds the face's curves and may fall back to its stored box moved
/// into the frame, so the weight is not exactly the same however the body is moved.
fn across(f: Face<'_, Finished>, u: Vec3, z: Vec3) -> f64 {
    Held::along([u, z.cross(u), z])
        .face(f, 0.0)
        .map_or(0.0, |b| scx_num::fmath::hypot(b.size().x, b.size().y))
}

/// Of the unit vectors `dirs`, each square to `z` and weighed by its face's extent across
/// `z`, the one whose frame about `z` holds the most weight (a direction counts along the
/// frame's x or y: their turns about `z` equal modulo a quarter turn, within
/// [`ALONG_AXES`]); on a tie (equal to [`ALONG_AXES`] of the weight, so rounding never
/// decides) the first in `dirs`. One sort, so many distinct turns cost `n log n`, not a scan
/// of every frame met for each direction.
fn most_along(dirs: &[(Vec3, f64)], z: Vec3) -> Option<Vec3> {
    let first = dirs.first()?.0;
    let (u, v) = (first, z.cross(first));
    let quarter = core::f64::consts::FRAC_PI_2;
    // each direction's turn from `first` about `z`, modulo a quarter turn, with its place
    let mut turns: Vec<(f64, usize)> = dirs
        .iter()
        .enumerate()
        .map(|(i, (d, _))| {
            (
                scx_num::fmath::atan2(d.dot(v), d.dot(u)).rem_euclid(quarter),
                i,
            )
        })
        .collect();
    turns.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let weight = |i: usize| dirs.get(i).map_or(0.0, |d| d.1);
    // runs of equal turns: (their weight, the first place among them)
    let mut runs: Vec<(f64, usize)> = Vec::new();
    let mut last = f64::NEG_INFINITY;
    for &(t, i) in &turns {
        match runs.last_mut() {
            Some(r) if t - last <= ALONG_AXES => {
                r.0 += weight(i);
                r.1 = r.1.min(i);
            }
            _ => runs.push((weight(i), i)),
        }
        last = t;
    }
    // a turn just under a quarter is one just over none: the last run joins the first
    if runs.len() > 1
        && let (Some(&(t0, _)), Some(&(tn, _))) = (turns.first(), turns.last())
        && t0 + quarter - tn <= ALONG_AXES
        && let Some((w, i)) = runs.pop()
        && let Some(r) = runs.first_mut()
    {
        r.0 += w;
        r.1 = r.1.min(i);
    }
    // the heaviest; within rounding of it, the first place
    let top = runs.iter().map(|r| r.0).fold(f64::NEG_INFINITY, f64::max);
    let best = runs
        .iter()
        .filter(|r| r.0 >= top - ALONG_AXES * top.abs())
        .min_by_key(|r| r.1)?;
    dirs.get(best.1).map(|d| d.0)
}

/// How far the next double lies from each coordinate of `v`, away from zero.
pub(super) fn spacing(v: Vec3) -> Vec3 {
    let of = |x: f64| x.abs().next_up() - x.abs();
    Vec3::new(of(v.x), of(v.y), of(v.z))
}

/// A rotation about a point and its inverse.
#[derive(Debug, Clone, Copy)]
struct Turn {
    /// The point, which is the frame's origin: everything is moved by it before it is turned, one
    /// rounding of the short difference a coordinate. The world's origin for the heal's own frame.
    from: Vec3,
    into: Affine,
    back: Affine,
}

impl Turn {
    /// The move that puts `from` in the origin; `None` where it is there.
    fn nearer(&self) -> Option<Affine> {
        (self.from != Point3::ORIGIN.to_vec()).then(|| Affine::translation(-self.from))
    }

    /// `s` in the frame, and where its parameters lie.
    fn surface(&self, s: &Surface) -> Option<(Surface, UvMap, UvMap)> {
        let Some(by) = self.nearer() else {
            let (s, map) = s.transformed(&self.into).ok()?;
            return Some((s, UvMap::IDENTITY, map));
        };
        let (near, first) = s.transformed(&by).ok()?;
        let (s, map) = near.transformed(&self.into).ok()?;
        Some((s, first, map))
    }
}

impl Held {
    /// World coordinates.
    pub(crate) const WORLD: Self = Self { into: None };

    /// The frame of the piece whose deleted faces are `faces`, decided from all of them: the
    /// first of their surfaces' frames (a plane, cylinder, cone, sphere or torus), turned about
    /// the origin, along whose axes every face's own direction lies (a plane's normal, a
    /// cylinder's, cone's or torus's axis, those of a net that stands for one ([`net_axes`]);
    /// a sphere, any other NURBS or a procedural surface has none).
    /// A surface of revolution is the same turned about its axis, so its frame's other axes
    /// are not its own: they are taken from another deleted face's direction square to the
    /// axis where one is, else from the kept faces nearest the piece ([`body_square`]: a hole
    /// whose seam is turned in a block, however the block is turned, PF1485 and PF5621), else
    /// from the world where the axis lies along a world axis (no face reached is square to
    /// it), else its frame as made. The frame is chosen once, here, before the closure; a
    /// refusal is never tried again in another.
    /// Where no frame holds them all (mitred chamfers deleted together), the first round's axis
    /// completed by another face's direction turned square to it (row PF4092: a chamfer run
    /// round rounded corners, its cones' axis and its strips' normals); world coordinates where
    /// there is none either, or where the frame lies along the axes: the boxes then are the
    /// ones they were, bit for bit.
    pub(crate) fn of(body: &Brep, faces: &[FaceId]) -> Self {
        let along = |v: &Vec3| {
            let m = v.x.abs().max(v.y.abs()).max(v.z.abs());
            (1.0 - m).abs() <= ALONG_AXES
        };
        let mut made = Vec::with_capacity(faces.len());
        let mut dirs = Vec::with_capacity(faces.len());
        for f in faces.iter().filter_map(|&f| body.face(f)) {
            if let Surface::Nurbs(n) = f.surface() {
                if let Some((axes, round)) = net_axes(n) {
                    made.push((axes, round));
                    dirs.push(axes[2]);
                }
                continue;
            }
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
        // Where no frame holds every face: a round's axis completed by another face's direction
        // turned square to it (mitred chamfers round a rounded corner: the cone's axis and a
        // strip's normal give the block's frame, row PF4092).
        let mut leaning = Vec::new();
        // the axes walked by [`body_square`] and what each gave
        let mut walked: Vec<(Vec3, Option<Vec3>)> = Vec::new();
        for (axes, round) in made {
            if round {
                let z = axes[2];
                let parallel = |d: &Vec3| (1.0 - d.dot(z).abs()).abs() <= ALONG_AXES;
                for d in dirs.iter().filter(|d| !square(d, &z) && !parallel(d)) {
                    if let Some(x) = (*d - z * d.dot(z)).normalized().map(|u| *u) {
                        leaning.push([x, z.cross(x), z]);
                    }
                }
                // Each made square to the axis, so the three stay a rotation to rounding.
                for d in dirs.iter().filter(|d| square(d, &z)) {
                    if let Some(x) = (*d - z * d.dot(z)).normalized().map(|u| *u) {
                        frames.push([x, z.cross(x), z]);
                    }
                }
                // No deleted face turns the frame about the axis: the kept faces nearest the
                // piece do (PF5621), so the body turned in space holds its reach as it did
                // unturned.
                // One walk per axis: rounds on one axis (a hole cut in two) share its answer.
                if !dirs.iter().any(|d| square(d, &z)) {
                    let x = if let Some(&(_, x)) = walked.iter().find(|(a, _)| parallel(a)) {
                        x
                    } else {
                        let x = body_square(body, faces, z);
                        walked.push((z, x));
                        x
                    };
                    // A cached x was made square to the axis that walked, which `parallel` lets
                    // differ from this one by ~1.4e-6 rad: made square again to this z, so the
                    // three stay a rotation and the transpose its inverse (t2 1218zzBJ); none
                    // where it cannot be (one frame, chosen before the closure, as ever).
                    if let Some(x) = x.and_then(|x| (x - z * x.dot(z)).normalized().map(|u| *u)) {
                        frames.push([x, z.cross(x), z]);
                    }
                }
                if along(&z) {
                    frames.push([Vec3::X, Vec3::Y, Vec3::Z]);
                }
            }
            frames.push(axes);
        }
        let Some(axes) = shared(frames, &dirs).or_else(|| leaning.first().copied()) else {
            return Self::WORLD;
        };
        if axes.iter().all(along) {
            return Self::WORLD;
        }
        Self::along(axes)
    }

    /// The frame whose axes are `axes` (x, y and z, a rotation).
    pub(super) fn along(axes: [Vec3; 3]) -> Self {
        Self::about(Point3::ORIGIN, axes)
    }

    /// [`Held::along`] with its origin in `from`, so that what stands near `from` is read in the numbers
    /// of its own size, however far out it is.
    pub(super) fn about(from: Point3, axes: [Vec3; 3]) -> Self {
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
            into: Some(Turn {
                from: from.to_vec(),
                into,
                back,
            }),
        }
    }

    /// Whether the reach is held in world coordinates.
    pub(crate) const fn is_world(&self) -> bool {
        self.into.is_none()
    }

    /// `p`, a world point, in the frame.
    pub(crate) fn point(&self, p: Point3) -> Point3 {
        self.into.map_or(p, |t| t.into.apply(p - t.from))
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
            Some(t) => {
                let n = match t.nearer() {
                    Some(by) => n.transformed(&by).ok()?,
                    None => n,
                };
                n.transformed(&t.into).ok()
            }
        }
    }

    /// `p`, a point of the frame, in world coordinates.
    pub(crate) fn world(&self, p: Point3) -> Point3 {
        self.into.map_or(p, |t| t.back.apply(p) + t.from)
    }

    /// An allowance for how far a box of the frame, as this type and [`Extent3d::expanded`] make
    /// it in plain doubles, can stand inside the box that exact arithmetic on the same frame
    /// gives; `reach` is at least the sum of the magnitudes of any world point the box is made
    /// of, plus twice that of the origin of what it bounds. It counts the rounding of places
    /// only: how far round its axis a parameter stands is not in `reach`, and [`Held::surface`]
    /// encloses what the turn does to it.
    ///
    /// Counted by reading, not proved in intervals. In world coordinates the enclosures are
    /// rounded outward already and only the growing of a box is not, twice at most, by half a
    /// unit in the last place each. A turned origin or control point is off by at most four
    /// roundings of the sum of its magnitudes. A turned frame's axes are each unit and square to
    /// [`AXIS_TOLERANCE`] and its lengths scaled within 16 roundings, so a point `d` from the
    /// origin is off by at most `48 EPSILON d` more, and `d` is no more than the point's
    /// magnitudes and the origin's.
    pub(crate) fn drift(&self, reach: f64) -> f64 {
        let roundings = if self.is_world() { 4.0 } else { 64.0 };
        roundings * f64::EPSILON * reach
    }

    /// A box in the frame holding every point within `grow` of `s` over `uv`, proved: `s` is
    /// enclosed on its own parameters and never turned. In a turned frame each side is the range
    /// of `s` along that axis of the frame, taken as it stands ([`Surface::along_form`]), rounded
    /// outward, so neither the turn's rounding nor a parameter many turns round loses a point.
    /// `None` where `s` has no enclosure or `grow` is no finite length.
    pub(crate) fn surface_grown(&self, s: &Surface, uv: Extent2d, grow: f64) -> Option<Extent3d> {
        if !(grow >= 0.0 && grow.is_finite()) {
            return None;
        }
        let ([x, y, z], grow) = if let Some(t) = self.into {
            // moved first where the frame's origin is not the world's
            let moved = match t.nearer() {
                Some(by) => Some(s.transformed(&by).ok()?),
                None => None,
            };
            let (s, uv) = match &moved {
                Some((s, map)) => {
                    let (lo, hi) = (map.apply(uv.min()), map.apply(uv.max()));
                    (s, Extent2d::hull([lo, hi])?)
                }
                None => (s, uv),
            };
            let form = s.along_form(uv)?;
            let along = |axis| form.range_along(axis);
            // An axis is a unit vector to its tolerance, so a step of `grow` may count as a
            // rounding more along it.
            (
                [
                    along(t.back.x_axis())?,
                    along(t.back.y_axis())?,
                    along(t.back.z_axis())?,
                ],
                (Ivl::from(grow) * Ivl::from(1.0 + AXIS_TOLERANCE)).hi,
            )
        } else {
            let b = s.box_over(uv)?;
            let side = |i: Extent1d| Ivl::new(i.min(), i.max());
            (
                [
                    side(b.x_interval()),
                    side(b.y_interval()),
                    side(b.z_interval()),
                ],
                grow,
            )
        };
        let side = |i: Ivl| {
            let i = i + Ivl::new(-grow, grow);
            Extent1d::new(i.lo, i.hi)
        };
        Some(Extent3d::from_intervals(side(x)?, side(y)?, side(z)?))
    }

    /// The box in the frame of the world points `points`.
    pub(crate) fn hull(&self, points: impl IntoIterator<Item = Point3>) -> Option<Extent3d> {
        Extent3d::hull(points.into_iter().map(|p| self.point(p)))
    }

    /// The corners of `b`, a box of the frame, in world coordinates: points whose hull holds
    /// it (a convex distance is greatest at one of them).
    pub(crate) fn corners(&self, b: &Extent3d) -> [Point3; 8] {
        let mut out = b.corners();
        if self.into.is_some() {
            for p in &mut out {
                *p = self.world(*p);
            }
        }
        out
    }

    /// [`Held::corners`] as intervals: each holds every world point whose image in the frame,
    /// as [`Held::point`] rounds it, is that corner. In world coordinates the corner itself;
    /// turned, with the rounding of a turn there and back (each at most a few units in the last
    /// place of the largest coordinate, and as much again for a rotation whose axes are square and
    /// of length 1 to rounding only).
    pub(crate) fn corners_over(&self, b: &Extent3d) -> Vec<Vec3<Ivl>> {
        let turned = self.into.is_some();
        self.corners(b)
            .into_iter()
            .map(|p| {
                let by = if turned {
                    32.0 * f64::EPSILON * (p.x.abs() + p.y.abs() + p.z.abs())
                } else {
                    0.0
                };
                let around = |x: f64| {
                    if by > 0.0 {
                        Ivl::checked(x - by, x + by)
                    } else {
                        Ivl::from(x)
                    }
                };
                Vec3::new(around(p.x), around(p.y), around(p.z))
            })
            .collect()
    }

    /// Whether the world point `p` lies in `b`, a box of the frame, within `by`.
    pub(crate) fn contains(&self, b: &Extent3d, p: Point3, by: f64) -> bool {
        b.contains_point(self.point(p), by)
    }

    /// The box in the frame of `c` over `[a, b]`: the curve turned into the frame, enclosed
    /// over the turned range. A conic's parameter is an angle and a turn keeps it to the bit; where
    /// a spline's control points were moved past the turn's own rounding, the box is grown by as
    /// much.
    pub(crate) fn curve(&self, c: &Curve, a: f64, b: f64) -> Result<Extent3d, LocalError> {
        let Some(t) = self.into else {
            return enclose(c, a, b);
        };
        let near = match t.nearer() {
            Some(by) => Some(c.transformed_within(&by).map_err(|_| LocalDefect::NoBox)?),
            None => None,
        };
        let (c, a, b, first) = match &near {
            Some((c, shift, moved)) => (c, shift.apply(a), shift.apply(b), *moved),
            None => (c, a, b, 0.0),
        };
        let (turned, shift, moved) = c
            .transformed_within(&t.into)
            .map_err(|_| LocalDefect::NoBox)?;
        let moved = moved + first;
        let (s, e) = (shift.apply(a), shift.apply(b));
        let turned = enclose(&turned, s.min(e), s.max(e))?;
        if moved == 0.0 {
            return Ok(turned);
        }
        (moved > 0.0)
            .then(|| turned.expanded(moved))
            .flatten()
            .ok_or_else(|| LocalDefect::NoBox.into())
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
    ///
    /// A cylinder's `u` is a length, scaled with its radius by the turn's own rounding. Many turns
    /// out, the scaled `u` over the scaled period, each rounded once, is another angle: at
    /// `u = 2^40` on a radius of 10 mm by 1.4e-4 mm of arc. So `u` is carried over by the ratio of
    /// the two cylinders' own arcs, rounded outward: the same place on the same arc.
    pub(crate) fn surface(&self, s: &Surface, uv: Extent2d) -> Option<Extent3d> {
        let Some(t) = self.into else {
            return s.box_over(uv);
        };
        let (turned, first, map) = t.surface(s)?;
        let (lo, hi) = (uv.min(), uv.max());
        let corners = [
            lo,
            hi,
            scx_num::vector2d::Point2::new(lo.x, hi.y),
            scx_num::vector2d::Point2::new(hi.x, lo.y),
        ];
        let mut over = Extent2d::hull(corners.map(|p| map.apply(first.apply(p))))?;
        if let (Surface::Cylinder(was), Surface::Cylinder(is)) = (s, &turned) {
            let arcs = Ivl::from(is.arcs().span()) / Ivl::from(was.arcs().span());
            let u = Ivl::new(lo.x, hi.x) * arcs;
            over = Extent2d::from_bounds(u.lo, over.min().y, u.hi, over.max().y)?;
        }
        turned.box_over(over)
    }

    /// `s` in the frame, and the two maps that take a parameter of `s` to it, the first one first; in
    /// plain doubles, so its places are off by roundings. `None` where the turn fails.
    pub(super) fn turned(&self, s: &Surface) -> Option<(Surface, UvMap, UvMap)> {
        match self.into {
            None => Some((s.clone(), UvMap::IDENTITY, UvMap::IDENTITY)),
            Some(t) => t.surface(s),
        }
    }

    /// An allowance, along each axis of a frame [`about`](Held::about) a point, for the rounding of the
    /// places boxes within `reach` of that point are made of: of the numbers that axis is read from and of
    /// no other. `reach` is the greatest size of a coordinate of the frame, axis by axis.
    ///
    /// An axis sums the three parts of a difference from the point, each rounded a few times, so the
    /// sum is off by no more than a few units in the last place of the parts' sizes: 64 are taken. The
    /// stored coordinates are themselves rounded, each by half the spacing of the doubles where it lies:
    /// those of the point, and those of the other place, whose spacings `other` holds. Counted by
    /// reading, as [`Held::drift`].
    pub(super) fn slack(&self, reach: Vec3, other: Vec3) -> [f64; 3] {
        let Some(t) = self.into else {
            return [self.drift(reach.x + reach.y + reach.z); 3];
        };
        let size = |v: Vec3| Vec3::new(v.x.abs(), v.y.abs(), v.z.abs());
        let axes = [t.back.x_axis(), t.back.y_axis(), t.back.z_axis()].map(size);
        let [x, y, z] = axes;
        // the sizes of the world's coordinates of what lies within `reach`, about the point
        let near = x * reach.x + y * reach.y + z * reach.z;
        let stored = (spacing(t.from) + other) * 0.5;
        axes.map(|a| 64.0 * f64::EPSILON * a.dot(near) + a.dot(stored))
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
        let loose = self.hull(stored.corners())?;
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
    /// A unit vector square to z, turned `t` about z from x.
    fn at(t: f64) -> Vec3 {
        Vec3::new(scx_num::fmath::cos(t), scx_num::fmath::sin(t), 0.0)
    }

    /// The frame holding the most weight wins (a direction along its y counts, its turn a
    /// quarter on); on a tie the first met; a turn just under a quarter is one of none.
    #[test]
    fn the_frame_holding_the_largest_faces_wins() {
        let (q, t) = (core::f64::consts::FRAC_PI_2, 0.6131);
        let z = Vec3::Z;
        let one = |v: &[Vec3]| v.iter().map(|d| (*d, 1.0)).collect::<Vec<_>>();
        // two along the world frame (x and -y), three turned
        let dirs = one(&[at(0.0), at(t), at(-q), at(t + q), at(t + 2.0 * q)]);
        let x = most_along(&dirs, z).unwrap();
        assert!((x.dot(at(t)) - 1.0).abs() < 1e-15);
        // the same, the world's two four times the size: the world
        let mut heavy = dirs.clone();
        heavy[0].1 = 4.0;
        heavy[2].1 = 4.0;
        let x = most_along(&heavy, z).unwrap();
        assert!((x.dot(Vec3::X) - 1.0).abs() < 1e-15);
        // a tie: the first met
        let x = most_along(&dirs[..4], z).unwrap();
        assert!((x.dot(Vec3::X) - 1.0).abs() < 1e-15);
        let tied = one(&[at(t), at(0.0), at(t + q), at(q)]);
        let x = most_along(&tied, z).unwrap();
        assert!((x.dot(at(t)) - 1.0).abs() < 1e-15);
        // a turn of a quarter less a rounding is one of none: three each, the first met wins
        let wrap = one(&[
            at(0.0),
            at(q - 1e-14),
            at(t),
            at(t + q),
            at(t + 2.0 * q),
            at(2.0 * q),
        ]);
        let x = most_along(&wrap, z).unwrap();
        assert!(x.dot(Vec3::X).abs() > 1.0 - 1e-12, "{x:?}");
        assert!(most_along(&[], z).is_none());
    }
}
