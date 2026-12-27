// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_cage.rs` (pin 08ddd4cd09), which has no upstream.
// Changes: controls are `Point3` and directions `Vec3`; the pin's `InvalidInput { operation:
// "form cage", .. }` is `CageError::Invalid { op: "cage", .. }` with the pin's reasons, and
// its face and sample caps on a pipe are `CageError::TooLarge`; `det::sin`/`cos` are
// `scx_num::fmath`; `affine_fit::frame` is `scx_num::affine_fit::frame`; the box grid's lattice
// counts are converted once (`i32::try_from`) instead of cast. The pin's `transport` (in
// `form_pipe::sweep`) is [`transport`] here, which scx-forms' pipe sweep shares; the pin's ops
// `fit_cubic_tensor` stays in scx-forms (it builds a NURBS surface).
//! Control-cage coordinates and topology for subdivision primitive families. All sampling
//! counts are bounded before constructing coordinates or faces.
//!
//! | pin (`geom::form_cage`) | here |
//! |---|---|
//! | `MAX_PATH_POINTS`, `MAX_POINTS`, `MAX_FACES` | [`MAX_PATH_POINTS`], [`MAX_POINTS`], [`MAX_FACES`] |
//! | `Primitive`, `CageGeometry` | [`Primitive`], [`CageGeometry`] |
//! | `bad`, `finite`, `unit`, `perpendicular` | `bad`, `finite`, `unit`, `perpendicular` (crate-private) |
//! | `validate`, `build`, `radial_box` | [`validate`], [`build`], [`radial_box`] |
//! | `pipe_section`, `box_grid`, `cylinder`, `sphere`, `torus`, `tube`, `pipe` | private, same names |
//! | `offset_controls`, `ruled_strip` | [`offset_controls`], [`ruled_strip`] |
//! | `control_normals` | `control_normals` (crate-private) |
//! | `pull` (#32523) | [`pull`] |
//! | `extrusion`, `projection` | [`extrusion`], [`projection`] |
//! | `form_pipe::sweep::transport` | [`transport`] |

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

use scx_num::affine_fit;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{CageError, Result, invalid};

pub mod extrusion;
pub mod projection;
pub mod pull;

/// Maximum number of authored path points accepted by a primitive cage (the pin's
/// `MAX_PATH_POINTS`).
pub const MAX_PATH_POINTS: usize = 128;
/// Maximum number of controls accepted by cage operations (the pin's `MAX_POINTS`).
pub const MAX_POINTS: usize = 40_000;
/// Maximum number of faces accepted by cage operations (the pin's `MAX_FACES`).
pub const MAX_FACES: usize = 30_000;

/// The largest coordinate an authored or moved control may have, in mm (the pin's
/// `100_000.0`).
pub const COORDINATE_LIMIT: f64 = 100_000.0;

/// Primitive control-cage topology.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Primitive {
    /// A rectangular solid.
    Box,
    /// An open rectangular grid.
    Plane,
    /// A spherified cube.
    Quadball,
    /// A cylinder with quad end caps.
    Cylinder,
    /// A latitude-longitude sphere with quad poles.
    Sphere,
    /// A periodic torus.
    Torus,
    /// A hollow, closed tube.
    Tube,
    /// A capped pipe on an open sampled path.
    Pipe,
}

/// A generated control cage before authoring creases or hierarchy.
#[derive(Clone, Debug, PartialEq)]
pub struct CageGeometry {
    /// Control coordinates in millimetres.
    pub points: Vec<Point3>,
    /// Oriented quad faces indexing the controls.
    pub faces: Vec<Vec<usize>>,
}

pub(crate) const fn bad(why: &'static str) -> CageError {
    invalid("cage", why)
}

const fn too_large() -> CageError {
    CageError::TooLarge { op: "cage" }
}

pub(crate) fn finite(v: Vec3) -> bool {
    v.is_finite()
}

/// `v / |v|`, or `None` for a vector not finite or too short (the pin's `unit` and
/// `VecExt::normalized`, one implementation with [`crate::segment_direction`]).
pub(crate) use crate::segment_direction as unit;

fn perpendicular(v: Vec3) -> Result<Vec3> {
    let axis = if v.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    unit(v.cross(axis)).ok_or_else(|| bad("pipe frame"))
}

/// `a (1 - t) + b t`, coordinate by coordinate, as the pin rounds it.
fn mix(a: Point3, b: Point3, t: f64) -> Point3 {
    (a.to_vec() * (1.0 - t) + b.to_vec() * t).to_point()
}

/// Check the authored size and sampling metadata independently of cage generation.
pub fn validate(
    dimensions: [f64; 3],
    segments: [usize; 3],
    radii: [f64; 2],
    path: &[Point3],
) -> Result<()> {
    if dimensions.iter().any(|v| !(0.1..=10_000.0).contains(v))
        || segments.iter().any(|n| !(1..=16).contains(n))
    {
        return Err(bad(
            "primitive dimensions must be 0.1..10000 mm and segments 1..16",
        ));
    }
    if radii.iter().any(|r| !(0.0..=10_000.0).contains(r))
        || path.len() > MAX_PATH_POINTS
        || path
            .iter()
            .any(|&p| !finite(p.to_vec()) || p.to_vec().length() > COORDINATE_LIMIT)
    {
        return Err(bad(
            "primitive metadata must contain finite bounded radii and path points",
        ));
    }
    Ok(())
}

/// Generate a bounded cage. Face and vertex ordering are stable across rebuilds.
pub fn build(
    kind: Primitive,
    dimensions: [f64; 3],
    segments: [usize; 3],
    radii: [f64; 2],
    path: &[Point3],
) -> Result<CageGeometry> {
    validate(dimensions, segments, radii, path)?;
    let [width, _, height] = dimensions;
    let [around, along, _] = segments;
    let [outer, inner] = radii;
    let radius = width / 2.0;
    match kind {
        Primitive::Box => box_grid(dimensions, segments, false),
        Primitive::Plane => box_grid(dimensions, segments, true),
        Primitive::Quadball => {
            let mut cage = box_grid([2.0; 3], [around; 3], false)?;
            for p in &mut cage.points {
                let Point3 { x, y, z } = *p;
                let (xx, yy, zz) = (x * x, y * y, z * z);
                *p = (Vec3::new(
                    x * (1.0 - yy / 2.0 - zz / 2.0 + yy * zz / 3.0).max(0.0).sqrt(),
                    y * (1.0 - zz / 2.0 - xx / 2.0 + zz * xx / 3.0).max(0.0).sqrt(),
                    z * (1.0 - xx / 2.0 - yy / 2.0 + xx * yy / 3.0).max(0.0).sqrt(),
                ) * radius)
                    .to_point();
            }
            Ok(cage)
        }
        Primitive::Cylinder => cylinder(radius, height, around, along),
        Primitive::Sphere => Ok(sphere(radius, around, along)),
        Primitive::Torus => torus(outer, inner, around, along),
        Primitive::Tube => tube(outer, inner, height, around, along),
        Primitive::Pipe => pipe(radius, path, around, along, height),
    }
}

/// Legacy radially projected cube grid. It shares Box's stable vertex/face order; this is
/// distinct from the latitude-longitude Sphere primitive.
pub fn radial_box(size: f64, spans: usize) -> Result<CageGeometry> {
    if !size.is_finite() || !(0.1..=10_000.0).contains(&size) || !(1..=4).contains(&spans) {
        return Err(bad("size must be 0.1..10000 mm and spans 1..4"));
    }
    let mut cage = box_grid([size; 3], [spans; 3], false)?;
    for point in &mut cage.points {
        *point = (unit(point.to_vec()).unwrap_or(Vec3::Z) * (size * 0.5)).to_point();
    }
    Ok(cage)
}

fn pipe_section([u0, v0]: [Vec3; 2], [u1, v1]: [Vec3; 2], t: f64) -> Result<[Vec3; 3]> {
    let u = u0 * (1.0 - t) + u1 * t;
    let v = v0 * (1.0 - t) + v1 * t;
    affine_fit::frame(u, v).ok_or_else(|| bad("pipe frame flips"))
}

/// One face grid of a box: its lattice origin, its two lattice steps and its two counts.
type GridFrame = ([i32; 3], [i32; 3], [i32; 3], i32, i32);

fn box_grid(d: [f64; 3], n: [usize; 3], plane: bool) -> Result<CageGeometry> {
    let count = |v: usize| i32::try_from(v).map_err(|_| bad("primitive segment count"));
    let [nx, ny, nz] = [count(n[0])?, count(n[1])?, count(n[2])?];
    let [dx, dy, dz] = d;
    let plane_frame: [GridFrame; 1] = [([0, 0, 0], [1, 0, 0], [0, 1, 0], nx, ny)];
    let box_frames: [GridFrame; 6] = [
        ([0, 0, nz], [1, 0, 0], [0, 1, 0], nx, ny),
        ([0, ny, nz], [1, 0, 0], [0, 0, -1], nx, nz),
        ([nx, 0, 0], [0, 1, 0], [0, 0, 1], ny, nz),
        ([0, 0, 0], [0, 1, 0], [1, 0, 0], ny, nx),
        ([0, 0, 0], [1, 0, 0], [0, 0, 1], nx, nz),
        ([0, 0, 0], [0, 0, 1], [0, 1, 0], nz, ny),
    ];
    let frames = if plane {
        plane_frame.as_slice()
    } else {
        box_frames.as_slice()
    };
    let mut points = Vec::new();
    let mut faces = Vec::new();
    let mut ids = BTreeMap::new();
    for &([ox, oy, oz], [ux, uy, uz], [vx, vy, vz], ns, nt) in frames {
        for t in 0..nt {
            for s in 0..ns {
                let mut face = [0; 4];
                for (slot, (a, b)) in
                    face.iter_mut()
                        .zip([(s, t), (s + 1, t), (s + 1, t + 1), (s, t + 1)])
                {
                    let k = [
                        ox + a * ux + b * vx,
                        oy + a * uy + b * vy,
                        oz + a * uz + b * vz,
                    ];
                    let id = *ids.entry(k).or_insert_with(|| {
                        let id = points.len();
                        let [x, y, z] = k;
                        points.push(Point3::new(
                            (f64::from(x) / f64::from(nx) - 0.5) * dx,
                            (f64::from(y) / f64::from(ny) - 0.5) * dy,
                            if plane {
                                0.0
                            } else {
                                (f64::from(z) / f64::from(nz) - 0.5) * dz
                            },
                        ));
                        id
                    });
                    *slot = id;
                }
                faces.push(face.to_vec());
            }
        }
    }
    Ok(CageGeometry { points, faces })
}

fn cylinder(radius: f64, height: f64, sides: usize, layers: usize) -> Result<CageGeometry> {
    let mut c = box_grid(
        [2.0 * radius, 2.0 * radius, height],
        [2 * sides, 2 * sides, layers],
        false,
    )?;
    for p in &mut c.points {
        let distance = p.x.abs().max(p.y.abs());
        if distance > radius * 1e-12 {
            let (u, v) = (p.x / distance, p.y / distance);
            let angle = if u.abs() >= v.abs() {
                if u >= 0.0 {
                    PI / 4.0 * v
                } else {
                    PI - PI / 4.0 * v
                }
            } else if v >= 0.0 {
                PI / 2.0 - PI / 4.0 * u
            } else {
                -PI / 2.0 + PI / 4.0 * u
            };
            p.x = distance * fmath::cos(angle);
            p.y = distance * fmath::sin(angle);
        }
    }
    Ok(c)
}

fn sphere(radius: f64, longitude: usize, latitude: usize) -> CageGeometry {
    let n = 8 * longitude;
    let rings = 4 * latitude - 1;
    let mut points = vec![Point3::new(0.0, 0.0, radius)];
    for j in 1..=rings {
        let a = PI * j as f64 / (rings + 1) as f64;
        for i in 0..n {
            let b = TAU * i as f64 / n as f64;
            points.push(
                (Vec3::new(
                    fmath::sin(a) * fmath::cos(b),
                    fmath::sin(a) * fmath::sin(b),
                    fmath::cos(a),
                ) * radius)
                    .to_point(),
            );
        }
    }
    let south = points.len();
    points.push((-Vec3::Z * radius).to_point());
    let at = |r: usize, i: usize| 1 + r * n + i.checked_rem(n).unwrap_or(0);
    let mut faces = Vec::new();
    for i in (0..n).step_by(2) {
        faces.push([0, at(0, i), at(0, i + 1), at(0, i + 2)].to_vec());
    }
    for j in 0..rings - 1 {
        for i in 0..n {
            faces.push([at(j, i), at(j + 1, i), at(j + 1, i + 1), at(j, i + 1)].to_vec());
        }
    }
    for i in (0..n).step_by(2) {
        faces.push(
            [
                south,
                at(rings - 1, i + 2),
                at(rings - 1, i + 1),
                at(rings - 1, i),
            ]
            .to_vec(),
        );
    }
    CageGeometry { points, faces }
}

fn torus(major: f64, minor: f64, u: usize, v: usize) -> Result<CageGeometry> {
    if !major.is_finite()
        || !minor.is_finite()
        || minor <= 0.0
        || major <= minor
        || major + minor > 10_000.0
    {
        return Err(bad("torus requires 0 < minor radius < major radius"));
    }
    let (n, m) = (4 * u, 4 * v);
    let mut points = Vec::with_capacity(n * m);
    for i in 0..n {
        let a = TAU * i as f64 / n as f64;
        for j in 0..m {
            let b = TAU * j as f64 / m as f64;
            let r = major + minor * fmath::cos(b);
            points.push(Point3::new(
                r * fmath::cos(a),
                r * fmath::sin(a),
                minor * fmath::sin(b),
            ));
        }
    }
    let at =
        |i: usize, j: usize| (i.checked_rem(n).unwrap_or(0)) * m + j.checked_rem(m).unwrap_or(0);
    let mut faces = Vec::with_capacity(n * m);
    for i in 0..n {
        for j in 0..m {
            faces.push([at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)].to_vec());
        }
    }
    Ok(CageGeometry { points, faces })
}

fn tube(outer: f64, inner: f64, height: f64, sides: usize, layers: usize) -> Result<CageGeometry> {
    if !outer.is_finite()
        || !inner.is_finite()
        || inner <= 0.0
        || outer <= inner
        || outer > 10_000.0
    {
        return Err(bad("tube requires 0 < inner radius < outer radius"));
    }
    let n = 4 * sides;
    let wall = (layers + 1) * n;
    let mut points = Vec::with_capacity(2 * wall);
    for radius in [outer, inner] {
        for j in 0..=layers {
            for i in 0..n {
                let a = TAU * i as f64 / n as f64;
                points.push(Point3::new(
                    radius * fmath::cos(a),
                    radius * fmath::sin(a),
                    height * (j as f64 / layers as f64 - 0.5),
                ));
            }
        }
    }
    let at = |inside: bool, j: usize, i: usize| {
        usize::from(inside) * wall + j * n + i.checked_rem(n).unwrap_or(0)
    };
    let mut faces = Vec::new();
    for j in 0..layers {
        for i in 0..n {
            faces.push(
                [
                    at(false, j, i),
                    at(false, j, i + 1),
                    at(false, j + 1, i + 1),
                    at(false, j + 1, i),
                ]
                .to_vec(),
            );
            faces.push(
                [
                    at(true, j, i),
                    at(true, j + 1, i),
                    at(true, j + 1, i + 1),
                    at(true, j, i + 1),
                ]
                .to_vec(),
            );
        }
    }
    for i in 0..n {
        faces.push(
            [
                at(false, layers, i),
                at(false, layers, i + 1),
                at(true, layers, i + 1),
                at(true, layers, i),
            ]
            .to_vec(),
        );
        faces.push(
            [
                at(false, 0, i + 1),
                at(false, 0, i),
                at(true, 0, i),
                at(true, 0, i + 1),
            ]
            .to_vec(),
        );
    }
    Ok(CageGeometry { points, faces })
}

/// The pin's cap on a primitive pipe's sampled layers (`256`).
const MAX_PIPE_LAYERS: usize = 256;

fn pipe(
    radius: f64,
    input: &[Point3],
    sides: usize,
    samples: usize,
    height: f64,
) -> Result<CageGeometry> {
    let default = [
        Point3::new(0., 0., -height / 2.),
        Point3::ORIGIN,
        Point3::new(height / 3., 0., height / 2.),
    ];
    let path = if input.is_empty() {
        &default[..]
    } else {
        input
    };
    if !(2..=MAX_PATH_POINTS).contains(&path.len()) {
        return Err(bad("pipe requires 2..128 finite path points"));
    }
    let mut directions = Vec::new();
    let mut lengths = Vec::new();
    let mut total = 0.0;
    for edge in path.windows(2) {
        let [a, b] = edge else { continue };
        let delta = *b - *a;
        let len = delta.length();
        let direction = unit(delta).ok_or_else(|| bad("pipe path has coincident points"))?;
        directions.push(direction);
        lengths.push(len);
        total += len;
    }
    let layers = samples * (path.len() - 1);
    if layers > MAX_PIPE_LAYERS {
        return Err(too_large());
    }
    // The capped cylinder has two square quad grids and four side grids.
    let side = 2 * sides;
    let face_count = 2 * side * side + 4 * side * layers;
    if face_count > MAX_FACES {
        return Err(too_large());
    }
    let mut frames = Vec::new();
    let mut previous = *directions.first().ok_or_else(|| bad("empty pipe path"))?;
    let mut u = perpendicular(previous)?;
    for i in 0..path.len() {
        let tangent = match (
            i.checked_sub(1).and_then(|j| directions.get(j)),
            directions.get(i),
        ) {
            (Some(a), Some(b)) => {
                unit(*a + *b).ok_or_else(|| bad("pipe path reverses direction"))?
            }
            (Some(a), None) => *a,
            (None, Some(b)) => *b,
            _ => return Err(bad("pipe frame")),
        };
        // Projection loses the transported direction when u meets the next tangent; the
        // existing minimal rotation stays continuous there.
        u = transport(u, previous, tangent)?;
        previous = tangent;
        frames.push((u, tangent.cross(u)));
    }
    let mut cage = cylinder(radius, total, sides, layers)?;
    for p in &mut cage.points {
        let mut distance = p.z + total / 2.0;
        let mut segment = 0;
        while segment + 1 < lengths.len() && distance > lengths.get(segment).copied().unwrap_or(0.0)
        {
            distance -= lengths.get(segment).copied().unwrap_or(0.0);
            segment += 1;
        }
        let length = lengths
            .get(segment)
            .copied()
            .ok_or_else(|| bad("pipe segment"))?;
        let t = (distance / length).clamp(0.0, 1.0);
        let a = *path.get(segment).ok_or_else(|| bad("pipe segment"))?;
        let b = *path.get(segment + 1).ok_or_else(|| bad("pipe segment"))?;
        let (u0, v0) = *frames.get(segment).ok_or_else(|| bad("pipe frame"))?;
        let (u1, v1) = *frames.get(segment + 1).ok_or_else(|| bad("pipe frame"))?;
        let [up, vp, _] = pipe_section([u0, v0], [u1, v1], t)?;
        *p = mix(a, b, t) + up * p.x + vp * p.y;
    }
    Ok(cage)
}

/// The normal at each control, as long as twice the area of the faces around it: the sum of
/// their vector areas, each taken about the face's first corner so that it keeps its digits far
/// from the origin. Zero for a control no face uses. Faces may have any number of corners, at
/// least three (the pin's `control_normals`, #32523).
pub(crate) fn control_normals(points: &[Point3], faces: &[Vec<usize>]) -> Result<Vec<Vec3>> {
    if points.len() > MAX_POINTS || faces.len() > MAX_FACES {
        return Err(bad("control normal budget exceeded"));
    }
    let mut normals = vec![Vec3::ZERO; points.len()];
    let point = |index: usize| {
        points
            .get(index)
            .copied()
            .filter(|&p| p.is_finite())
            .ok_or_else(|| bad("invalid normal control"))
    };
    for face in faces {
        let &[first, second, _, ..] = face.as_slice() else {
            return Err(bad("control normals need at least three corners"));
        };
        let origin = point(first)?;
        let mut last = point(second)? - origin;
        let mut normal = Vec3::ZERO;
        for &index in face.iter().skip(2) {
            let next = point(index)? - origin;
            normal += last.cross(next);
            last = next;
        }
        for &index in face {
            *normals
                .get_mut(index)
                .ok_or_else(|| bad("invalid normal control"))? += normal;
        }
    }
    Ok(normals)
}

/// Displace each control by a fixed distance along its area-weighted incident face normal.
pub fn offset_controls(
    points: &[Point3],
    faces: &[Vec<usize>],
    distance: f64,
) -> Result<Vec<Point3>> {
    if !distance.is_finite() || faces.iter().any(|face| face.len() != 4) {
        return Err(bad("control offsets need quad faces and a finite distance"));
    }
    points
        .iter()
        .zip(control_normals(points, faces)?)
        .map(|(&p, normal)| {
            let n = unit(normal).ok_or_else(|| bad("undefined vertex normal"))?;
            let moved = p + n * distance;
            if !moved.is_finite() {
                return Err(bad("offset control is not finite"));
            }
            Ok(moved)
        })
        .collect()
}

/// The pin's bound on a trim seam's control count (`16_384`).
const MAX_SEAM: usize = 16_384;
/// The pin's least projected step along the strip's transverse axis (`1e-12`).
const TRANSVERSE_STEP: f64 = 1e-12;

/// Construct the two homogeneous rows of a regular ruled strip on an oriented seam. Positive
/// weights and strictly increasing projected controls certify transversality.
pub fn ruled_strip(seam: &[[f64; 4]], delta: Vec3) -> Result<Vec<[f64; 4]>> {
    let direction =
        unit(delta).ok_or_else(|| bad("trim extrusion requires finite nonzero displacement"))?;
    if !(2..=MAX_SEAM).contains(&seam.len()) {
        return Err(bad("invalid trim extrusion control count"));
    }
    let projected = seam
        .iter()
        .map(|&[x, y, z, w]| {
            let point = Point3::new(x / w, y / w, z / w);
            if w <= f64::MIN_POSITIVE || !w.is_finite() || !point.is_finite() {
                return Err(bad("invalid trim spline weight"));
            }
            Ok(point)
        })
        .collect::<Result<Vec<_>>>()?;
    let start = *projected.first().ok_or_else(|| bad("empty trim spline"))?;
    let end = *projected.last().ok_or_else(|| bad("empty trim spline"))?;
    let chord = end - start;
    let axis = unit(chord - direction * chord.dot(direction))
        .ok_or_else(|| bad("trim extrusion runs along the seam"))?;
    if projected
        .windows(2)
        .any(|pair| matches!(pair, [a, b] if (*b - *a).dot(axis) <= TRANSVERSE_STEP))
    {
        return Err(bad("trim extrusion needs a regular transverse seam"));
    }
    let mut controls = seam.to_vec();
    for (&[x, y, z, w], p) in seam.iter().zip(projected) {
        let q = p + delta;
        if !q.is_finite() || q.max_dimension() > COORDINATE_LIMIT {
            return Err(bad(
                "trim extrusion coordinates must remain within 100000 mm",
            ));
        }
        let moved = Vec3::new(x, y, z) + delta * w;
        if !finite(moved) {
            return Err(bad(
                "trim extrusion homogeneous controls must remain finite",
            ));
        }
        controls.push([moved.x, moved.y, moved.z, w]);
    }
    Ok(controls)
}

/// The pin's slack on a reversal: tangents whose dot is below `-1 + 1e-10` turn back.
const REVERSAL: f64 = 1e-10;

/// Carry `u` from tangent `a` to tangent `b` by the least rotation taking `a` to `b`
/// (`u + k x u + k x (k x u) / (1 + a . b)`, `k = a x b`, the denominator as
/// `|k|^2 / (1 - a . b)` past a quarter turn), then make it unit and perpendicular to `b` (the pin's `form_pipe::sweep::transport`, shared by
/// the primitive pipe here and scx-forms' pipe sweep).
///
/// # Errors
///
/// [`CageError::Invalid`] (op `pipe`) for a reversal (`a . b` near `-1`) or a carried
/// direction that loses its perpendicular part.
pub fn transport(u: Vec3, a: Vec3, b: Vec3) -> Result<Vec3> {
    let bad = |why| invalid("pipe", why);
    let dot = a.dot(b).clamp(-1.0, 1.0);
    if dot < -1.0 + REVERSAL {
        return Err(bad("pipe path reverses direction"));
    }
    let axis = a.cross(b);
    // 1 + a . b, written as |a x b|^2 / (1 - a . b) past a quarter turn (equal for unit
    // tangents), so a tangent just short of reversing keeps its digits and the turn stays a
    // rotation to rounding (the pin's cad_geom::frame::transport, #35400)
    let k = if dot < 0.0 {
        axis.length_squared() / (1.0 - dot)
    } else {
        1.0 + dot
    };
    let rotated = u + axis.cross(u) + axis.cross(axis.cross(u)) / k;
    unit(rotated - b * rotated.dot(b))
        .ok_or_else(|| bad("pipe frame lost a perpendicular direction"))
}

#[cfg(test)]
mod tests;
