// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_subdivision.rs` (pin
// 08ddd4cd09), which has no upstream.
// Changes: positions are `Point3` (the stencils sum their coordinates as `Vec3`s, in the pin's
// order) and directions `Vec3`; the pin's `bad` is `crate::error::invalid`, and its budget
// refusals are `CageError::TooLarge`; a mirror axis is an `Axis` (the pin's index, `None`
// past 2).
//! Coordinate stencils used by an editable Catmull–Clark cage.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::vector3d::{Axis, Point3, Vec3};

use crate::error::{CageError, Result, invalid};
use crate::segment_direction;

const OP: &str = "subdivision";
const TRIM_OP: &str = "subdivision::trim_wall";

/// Numerical edge data in the caller's stable topology order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StepEdge {
    /// Canonical endpoint identities.
    pub vertices: [usize; 2],
    /// One or two adjacent face identities in encounter order.
    pub faces: [Option<usize>; 2],
    /// Authored edge sharpness before decay.
    pub sharpness: f64,
}

/// Evaluation limits also used before portable-coordinate conversion.
pub const MAX_STEP_POINTS: usize = 600_000;
/// Maximum number of source faces in one evaluation step.
pub const MAX_STEP_FACES: usize = 500_000;
/// The sharpness of a crease or corner that never decays (the pin's ten): the limit surface
/// keeps it sharp at every level.
pub const PERMANENT: f64 = 10.0;
/// The most edges at one vertex (the pin's valence 65) and faces in its fan (64).
const MAX_VALENCE: usize = 65;
const MAX_FAN: usize = 64;
/// The shortest displacement (the pin's).
const MIN_DELTA: f64 = 1e-9;
/// The largest trim-wall displacement coordinate (the pin's, mm).
const MAX_WALL_DELTA: f64 = 200_000.0;
/// The largest trim-wall position coordinate (the pin's, mm).
const MAX_WALL_POSITION: f64 = 100_000.0;
/// The most stations of a trim-wall preview (the pin's).
const MAX_WALL_STATIONS: usize = 1_000_000;
/// A semi-sharp corner has converged within this relative change (the pin's).
const CONVERGED: f64 = 1e-12;

/// Coordinate centroid in supplied order; no sorted or parallel reduction.
///
/// # Errors
///
/// [`CageError::TooLarge`] for no point or more than [`MAX_STEP_POINTS`];
/// [`CageError::Invalid`] for a point or a centre not finite.
pub fn centroid(points: impl ExactSizeIterator<Item = Point3>) -> Result<Point3> {
    let count = points.len();
    if !(1..=MAX_STEP_POINTS).contains(&count) {
        return Err(CageError::TooLarge {
            op: "subdivision::centroid",
        });
    }
    let mut sum = Vec3::ZERO;
    for point in points {
        if !point.is_finite() {
            return Err(invalid(OP, "centroid points must be finite"));
        }
        sum += point.to_vec();
    }
    #[expect(clippy::cast_precision_loss, reason = "at most MAX_STEP_POINTS points")]
    let center = sum / count as f64;
    if !center.is_finite() {
        return Err(invalid(OP, "centroid is not finite"));
    }
    Ok(center.to_point())
}

/// Validate the common legacy face/edge extrusion displacement.
#[must_use]
pub fn extrusion_delta(delta: Vec3) -> bool {
    delta.is_finite() && delta.length() >= MIN_DELTA
}

/// Whether a crease or corner can have this sharpness: a number from 0, smooth, to [`PERMANENT`].
/// The one range every check of a sharpness asks ([`step_points`], the cage's stencil levels;
/// the pin's `is_sharpness`, #32523).
pub(crate) fn is_sharpness(sharpness: f64) -> bool {
    (0.0..=PERMANENT).contains(&sharpness)
}

/// Decay one uniform semi-sharp constraint, retaining the permanent value ten.
#[must_use]
pub fn decay_sharpness(sharpness: f64) -> f64 {
    if sharpness >= PERMANENT {
        PERMANENT
    } else {
        (sharpness - 1.0).max(0.0)
    }
}

// Independently validate the numerical API's topology contract without changing
// the caller's reduction order. Each local fan is bounded by valence 65.
fn validate_step_incidence(
    count: usize,
    faces: &[Vec<usize>],
    edges: &[StepEdge],
    incident: &[Vec<usize>],
) -> Result<()> {
    let bad = |why| invalid(OP, why);
    let mut lookup = BTreeMap::new();
    let mut degree = vec![0usize; count];
    for (id, edge) in edges.iter().enumerate() {
        let [a, b] = edge.vertices;
        if a >= b || lookup.insert([a, b], id).is_some() {
            return Err(bad("duplicate or noncanonical subdivision edge"));
        }
        for &vertex in &edge.vertices {
            let degree = degree
                .get_mut(vertex)
                .ok_or_else(|| bad("invalid subdivision endpoint"))?;
            *degree += 1;
            if *degree > MAX_VALENCE {
                return Err(CageError::TooLarge { op: OP });
            }
        }
    }
    let mut uses = vec![0u8; edges.len()];
    let mut forward = vec![None; edges.len()];
    let mut unique_faces = BTreeSet::new();
    for (face_id, face) in faces.iter().enumerate() {
        let distinct: BTreeSet<_> = face.iter().copied().collect();
        if distinct.len() != face.len()
            || distinct.iter().any(|&id| id >= count)
            || !unique_faces.insert(distinct)
        {
            return Err(bad("invalid or duplicate subdivision face"));
        }
        for (&a, &b) in face
            .iter()
            .zip(face.iter().cycle().skip(1))
            .take(face.len())
        {
            let &id = lookup
                .get(&[a.min(b), a.max(b)])
                .ok_or_else(|| bad("face edge missing from subdivision incidence"))?;
            let edge = edges
                .get(id)
                .ok_or_else(|| bad("invalid subdivision edge"))?;
            let seen = uses
                .get_mut(id)
                .ok_or_else(|| bad("invalid subdivision edge count"))?;
            let direction = forward
                .get_mut(id)
                .ok_or_else(|| bad("invalid subdivision edge direction"))?;
            if edge.faces.get(usize::from(*seen)).copied().flatten() != Some(face_id)
                || direction.is_some_and(|first| first == (a < b))
            {
                return Err(bad("inconsistent subdivision face ownership or winding"));
            }
            *seen += 1;
            *direction = Some(a < b);
        }
    }
    if edges
        .iter()
        .zip(uses)
        .any(|(edge, used)| usize::from(used) != edge.faces.iter().flatten().count())
    {
        return Err(bad("subdivision edge has missing face ownership"));
    }
    for (vertex, adjacent) in incident.iter().enumerate() {
        if degree.get(vertex).copied() != Some(adjacent.len()) {
            return Err(bad("subdivision vertex incidence is incomplete"));
        }
        let mut seen = BTreeSet::new();
        for &id in adjacent {
            let edge = edges
                .get(id)
                .ok_or_else(|| bad("invalid subdivision edge"))?;
            if !edge.vertices.contains(&vertex) || !seen.insert(id) {
                return Err(bad("duplicate or unrelated subdivision vertex edge"));
            }
        }
        let fan: BTreeSet<_> = adjacent
            .iter()
            .filter_map(|&id| edges.get(id))
            .flat_map(|edge| edge.faces.into_iter().flatten())
            .collect();
        if fan.is_empty() || fan.len() > MAX_FAN {
            return Err(bad("invalid subdivision vertex fan"));
        }
        let mut reached = BTreeSet::new();
        let mut pending: Vec<_> = fan.first().copied().into_iter().collect();
        while let Some(face) = pending.pop() {
            if !reached.insert(face) {
                continue;
            }
            for &id in adjacent {
                let edge = edges
                    .get(id)
                    .ok_or_else(|| bad("invalid subdivision edge"))?;
                if edge.faces.contains(&Some(face)) {
                    pending.extend(
                        edge.faces
                            .into_iter()
                            .flatten()
                            .filter(|next| !reached.contains(next)),
                    );
                }
            }
        }
        if reached.len() != fan.len() {
            return Err(bad("disconnected subdivision vertex fan"));
        }
    }
    Ok(())
}

/// Whether an edge breaks the step's bounded contract (the pin's per-edge test).
fn bad_edge(edge: &StepEdge, points: usize, faces: usize) -> bool {
    let [a, b] = edge.vertices;
    let [first, second] = edge.faces;
    a == b
        || edge.vertices.iter().any(|&id| id >= points)
        || edge.faces.iter().flatten().any(|&id| id >= faces)
        || first.is_none()
        || first == second
        || !is_sharpness(edge.sharpness)
}

/// Evaluate one Catmull–Clark step, retaining the supplied face/edge incidence
/// and reduction order. Output order is old vertices, edge points, face points.
/// Connectivity and persistent logical identities remain the caller's records.
///
/// # Errors
///
/// [`CageError::TooLarge`] past [`MAX_STEP_POINTS`] outputs, [`MAX_STEP_FACES`] faces or a
/// vertex valence of 65; [`CageError::Invalid`] for an incidence that breaks the contract
/// (faces of 3 to 32 vertices, one or two faces per edge, consistent winding, connected
/// vertex fans) or a coordinate not finite.
pub fn step_points(
    points: &[Point3],
    faces: &[Vec<usize>],
    edges: &[StepEdge],
    incident: &[Vec<usize>],
    corners: &[f64],
) -> Result<Vec<Point3>> {
    let bad = |why| invalid(OP, why);
    let size = points
        .len()
        .checked_add(edges.len())
        .and_then(|n| n.checked_add(faces.len()))
        .ok_or(CageError::TooLarge { op: OP })?;
    if size > MAX_STEP_POINTS || faces.len() > MAX_STEP_FACES {
        return Err(CageError::TooLarge { op: OP });
    }
    if points.is_empty()
        || faces.is_empty()
        || incident.len() != points.len()
        || corners.len() != points.len()
        || points.iter().any(|p| !p.is_finite())
        || corners.iter().any(|&s| !is_sharpness(s))
        || faces.iter().any(|face| !(3..=32).contains(&face.len()))
        || incident
            .iter()
            .any(|row| row.is_empty() || row.len() > MAX_VALENCE)
        || edges
            .iter()
            .any(|edge| bad_edge(edge, points.len(), faces.len()))
    {
        return Err(bad("invalid bounded subdivision incidence"));
    }
    validate_step_incidence(points.len(), faces, edges, incident)?;
    let point = |id: usize| {
        points
            .get(id)
            .map(|p| p.to_vec())
            .ok_or_else(|| bad("invalid subdivision vertex"))
    };
    let centers = faces
        .iter()
        .map(|face| {
            let controls = face
                .iter()
                .map(|&id| point(id).map(Vec3::to_point))
                .collect::<Result<Vec<_>>>()?;
            centroid(controls.into_iter()).map(Point3::to_vec)
        })
        .collect::<Result<Vec<_>>>()?;
    let mut output: Vec<Vec3> = Vec::with_capacity(size);
    for (vertex, (p, adjacent)) in points.iter().zip(incident).enumerate() {
        let p = p.to_vec();
        let mut boundary = Vec::new();
        let mut face_ids = BTreeSet::new();
        let mut midpoint = Vec3::ZERO;
        let mut creases = Vec::new();
        for &id in adjacent {
            let edge = edges
                .get(id)
                .ok_or_else(|| bad("invalid subdivision edge"))?;
            let [a, b] = edge.vertices;
            let other = if a == vertex {
                b
            } else if b == vertex {
                a
            } else {
                return Err(bad("edge does not belong to its incident vertex"));
            };
            let q = point(other)?;
            midpoint += (p + q) / 2.0;
            face_ids.extend(edge.faces.into_iter().flatten());
            let [_, second] = edge.faces;
            let sharpness = if second.is_none() {
                boundary.push(q);
                PERMANENT
            } else {
                edge.sharpness
            };
            if sharpness > 0.0 {
                creases.push((sharpness, other));
            }
        }
        let smooth = if let [a, b] = boundary.as_slice() {
            (p * 6.0 + *a + *b) / 8.0
        } else if boundary.is_empty() {
            if face_ids.is_empty() || face_ids.len() > MAX_FAN {
                return Err(bad("invalid subdivision vertex fan"));
            }
            let mut average = Vec3::ZERO;
            for &id in &face_ids {
                average += *centers
                    .get(id)
                    .ok_or_else(|| bad("invalid subdivision face"))?;
            }
            #[expect(clippy::cast_precision_loss, reason = "a valence of at most 65")]
            let n = adjacent.len() as f64;
            #[expect(clippy::cast_precision_loss, reason = "a fan of at most 64")]
            let fan = face_ids.len() as f64;
            (average / fan + midpoint * (2.0 / n) + p * (n - 3.0)) / n
        } else {
            return Err(bad("nonmanifold subdivision boundary"));
        };
        creases.sort_by(|a, b| b.0.total_cmp(&a.0));
        let corner = *corners
            .get(vertex)
            .ok_or_else(|| bad("invalid corner sharpness"))?;
        let surviving: Vec<_> = creases.iter().copied().filter(|(s, _)| *s > 1.0).collect();
        let rule = |corner: bool, count: usize| if corner { 3 } else { count.min(3) };
        let parent = rule(corner > 0.0, creases.len());
        let child = rule(corner > 1.0, surviving.len());
        let mask = |rule, creases: &[(f64, usize)]| -> Result<Vec3> {
            match rule {
                0 | 1 => Ok(smooth),
                2 => {
                    let (_, a) = creases
                        .first()
                        .ok_or_else(|| bad("missing crease endpoint"))?;
                    let (_, b) = creases
                        .get(1)
                        .ok_or_else(|| bad("missing crease endpoint"))?;
                    Ok((p * 6.0 + point(*a)? + point(*b)?) / 8.0)
                }
                _ => Ok(p),
            }
        };
        let value = if parent < 2 {
            smooth
        } else if parent == child {
            mask(parent, &creases)?
        } else {
            let mut transitions: Vec<_> = creases
                .iter()
                .filter(|(s, _)| *s <= 1.0)
                .map(|(s, _)| *s)
                .collect();
            if corner > 0.0 && corner <= 1.0 {
                transitions.push(corner);
            }
            if transitions.is_empty() {
                return Err(bad("missing crease rule transition"));
            }
            #[expect(clippy::cast_precision_loss, reason = "at most 66 transitions")]
            let weight = transitions.iter().sum::<f64>() / transitions.len() as f64;
            mask(parent, &creases)? * weight + mask(child, &surviving)? * (1.0 - weight)
        };
        output.push(value);
    }
    for edge in edges {
        let [a, b] = edge.vertices;
        let mut p = point(a)? + point(b)?;
        if let [_, Some(_)] = edge.faces {
            for id in edge.faces.into_iter().flatten() {
                p += *centers
                    .get(id)
                    .ok_or_else(|| bad("invalid subdivision face"))?;
            }
            p /= 4.0;
        } else {
            p /= 2.0;
        }
        let s = edge.sharpness.min(1.0);
        output.push(p * (1.0 - s) + (point(a)? + point(b)?) * (s / 2.0));
    }
    output.extend(centers);
    if output.iter().any(|p| !p.is_finite()) {
        return Err(bad("subdivision coordinates are not finite"));
    }
    Ok(output.into_iter().map(Vec3::to_point).collect())
}

/// Area-weighted display normals from an explicitly supplied fan triangulation.
/// Degenerate vertices keep the existing display-only positive-Z fallback.
///
/// # Errors
///
/// [`CageError::TooLarge`] past the step's limits, [`CageError::Invalid`] for a point not
/// finite or a triangle naming a missing point.
pub fn vertex_normals(points: &[Point3], triangles: &[[u32; 3]]) -> Result<Vec<Vec3>> {
    if points.len() > MAX_STEP_POINTS || triangles.len() > 2 * MAX_STEP_FACES {
        return Err(CageError::TooLarge {
            op: "subdivision::vertex_normals",
        });
    }
    if points.iter().any(|p| !p.is_finite()) {
        return Err(invalid(OP, "display normal points must be finite"));
    }
    let slot = |id: u32| usize::try_from(id).ok();
    let mut normals = vec![Vec3::ZERO; points.len()];
    for &[a, b, c] in triangles {
        let at = |id: u32| {
            slot(id)
                .and_then(|id| points.get(id))
                .copied()
                .ok_or_else(|| invalid(OP, "invalid display triangle"))
        };
        let (pa, pb, pc) = (at(a)?, at(b)?, at(c)?);
        let normal = (pb - pa).cross(pc - pa);
        for id in [a, b, c] {
            *slot(id)
                .and_then(|id| normals.get_mut(id))
                .ok_or_else(|| invalid(OP, "invalid normal slot"))? += normal;
        }
    }
    for normal in &mut normals {
        *normal = segment_direction(*normal).unwrap_or(Vec3::Z);
    }
    Ok(normals)
}

/// Limit point of a corner along a boundary or a pair of sharp edges.
#[must_use]
pub fn crease_limit(point: Point3, [a, b]: [Point3; 2]) -> Point3 {
    ((point.to_vec() * 4.0 + a.to_vec() + b.to_vec()) / 6.0).to_point()
}

/// Limit point of a smooth quad fan. Supply radial and opposite vertices
/// in source order so the stencil keeps the evaluator's rounding order.
#[must_use]
pub fn smooth_limit(
    point: Point3,
    neighbors: impl IntoIterator<Item = Point3>,
    diagonals: impl IntoIterator<Item = Point3>,
    valence: usize,
) -> Point3 {
    let neighbors = neighbors
        .into_iter()
        .fold(Vec3::ZERO, |sum, p| sum + p.to_vec());
    let diagonals = diagonals
        .into_iter()
        .fold(Vec3::ZERO, |sum, p| sum + p.to_vec());
    #[expect(clippy::cast_precision_loss, reason = "a vertex valence")]
    let n = valence as f64;
    ((point.to_vec() * (n * n) + neighbors * 4.0 + diagonals) / (n * (n + 5.0))).to_point()
}

/// Whether a semi-sharp corner's successive values have converged.
#[must_use]
pub fn converged_limit(current: Point3, previous: Point3) -> bool {
    current.distance(previous) < CONVERGED * current.to_vec().length().max(1.0)
}

/// The faces of the step [`step_points`] makes of `faces`, in its output order: a quad at each
/// corner of each face, `[v, middle of the side after v, the face's centre, middle of the side
/// before v]` in its winding, from the old vertex. `points` and `edges` count the old ones;
/// `edge` gives the index of the edge between two vertices (the pin's `step_faces`, #32523).
///
/// # Errors
///
/// [`CageError::TooLarge`] for more points, edges and faces together than
/// [`MAX_STEP_POINTS`] or more faces than [`MAX_STEP_FACES`]; [`CageError::Invalid`] for a
/// corner that is not one of the `points`, or a side `edge` gives no index below `edges` for.
pub fn step_faces(
    faces: &[Vec<usize>],
    points: usize,
    edges: usize,
    edge: impl Fn(usize, usize) -> Option<usize>,
) -> Result<Vec<Vec<usize>>> {
    let size = points
        .checked_add(edges)
        .and_then(|n| n.checked_add(faces.len()));
    if size.is_none_or(|size| size > MAX_STEP_POINTS) || faces.len() > MAX_STEP_FACES {
        return Err(CageError::TooLarge { op: OP });
    }
    // (within the budget no sum below overflows)
    let middle = |a, b| {
        edge(a, b)
            .filter(|&id| id < edges)
            .map(|id| points + id)
            .ok_or_else(|| invalid(OP, "a face's side is not an edge"))
    };
    let mut out = Vec::with_capacity(faces.iter().map(Vec::len).sum());
    for (id, face) in faces.iter().enumerate() {
        if face.iter().any(|&v| v >= points) {
            return Err(invalid(OP, "invalid subdivision vertex"));
        }
        let before = face.iter().cycle().skip(face.len().max(1) - 1);
        let after = face.iter().cycle().skip(1);
        let centre = points + edges + id;
        for ((&v, &next), &previous) in face.iter().zip(after).zip(before) {
            out.push(vec![v, middle(v, next)?, centre, middle(previous, v)?]);
        }
    }
    Ok(out)
}

/// The net of 4 x 4 vertices around quad `face` (its first side runs along the faster index)
/// when the surface over it is one bicubic patch, the one [`regular_bezier`] makes of them: four
/// quads at each of its corners, no boundary and no crease. `incident` lists the edges at each
/// vertex, `sharp` tells the creased vertices (the pin's `regular_net`, #32523).
#[must_use]
pub fn regular_net(
    faces: &[Vec<usize>],
    edges: &[StepEdge],
    incident: &[Vec<usize>],
    sharp: impl Fn(usize) -> bool,
    face: usize,
) -> Option<[usize; 16]> {
    let &[a, b, c, d] = faces.get(face)?.as_slice() else {
        return None;
    };
    let fan = |v: usize| -> Option<BTreeSet<usize>> {
        let mut quads = BTreeSet::new();
        let at = incident.get(v)?;
        for &edge in at {
            let edge = edges.get(edge)?;
            if edge.sharpness != 0.0 {
                return None;
            }
            for side in edge.faces {
                quads.insert(side.filter(|&f| faces.get(f).is_some_and(|f| f.len() == 4))?);
            }
        }
        (at.len() == 4 && quads.len() == 4 && !sharp(v)).then_some(quads)
    };
    let fans = [fan(a)?, fan(b)?, fan(c)?, fan(d)?];
    // the quad across the side from `p` to `q`, and its two far corners, next to `p` and `q`
    let across = |p: usize, q: usize| -> Option<(usize, usize, usize)> {
        let mut sides = incident.get(p)?.iter().filter_map(|&edge| edges.get(edge));
        let side = sides.find(|edge| edge.vertices.contains(&q))?;
        let other = side.faces.into_iter().flatten().find(|&f| f != face)?;
        let quad = faces.get(other)?;
        let at = quad.iter().position(|&v| v == q)?;
        let mut cycle = quad.iter().copied().cycle().skip(at + 1);
        (cycle.next()? == p).then_some((other, cycle.next()?, cycle.next()?))
    };
    let (f0, a0, b0) = across(a, b)?;
    let (f1, b1, c1) = across(b, c)?;
    let (f2, c2, d2) = across(c, d)?;
    let (f3, d3, a3) = across(d, a)?;
    let beside = BTreeSet::from([f0, f1, f2, f3]);
    if beside.len() != 4 {
        return None;
    }
    // the far corner of the quad that touches the face only at `v`
    let diagonal = |v: usize, fan: &BTreeSet<usize>| -> Option<usize> {
        let quad = fan.difference(&beside).find(|&&f| f != face)?;
        let quad = faces.get(*quad)?;
        let at = quad.iter().position(|&w| w == v)?;
        quad.iter().copied().cycle().nth(at + 2)
    };
    let [at_a, at_b, at_c, at_d] = &fans;
    Some([
        diagonal(a, at_a)?,
        a0,
        b0,
        diagonal(b, at_b)?,
        a3,
        a,
        b,
        b1,
        d3,
        d,
        c,
        c1,
        diagonal(d, at_d)?,
        d2,
        c2,
        diagonal(c, at_c)?,
    ])
}

/// Uniform cubic B-spline span to Bézier in both directions, U fastest.
#[must_use]
pub fn regular_bezier(net: [Point3; 16]) -> [Point3; 16] {
    let weights = [
        [1.0, 4.0, 1.0, 0.0],
        [0.0, 4.0, 2.0, 0.0],
        [0.0, 2.0, 4.0, 0.0],
        [0.0, 1.0, 4.0, 1.0],
    ];
    let mut output = [Vec3::ZERO; 16];
    for (point, (u, v)) in output.iter_mut().zip(
        weights
            .into_iter()
            .flat_map(|v| weights.into_iter().map(move |u| (u, v))),
    ) {
        let product = v
            .into_iter()
            .flat_map(|v| u.into_iter().map(move |u| u * v / 36.0));
        for (control, weight) in net.into_iter().zip(product) {
            *point += control.to_vec() * weight;
        }
    }
    output.map(Vec3::to_point)
}

/// Project displacement onto its reflection plane and refuse a zero or nonfinite offset.
#[must_use]
pub fn mirror_tangent(delta: Vec3, axis: Axis) -> Option<Vec3> {
    let mut result = delta;
    result[axis] = 0.0;
    (delta.is_finite() && result.length() >= MIN_DELTA).then_some(result)
}

/// Coordinate geometry of a derived ruled trim-wall preview.
#[derive(Clone, Debug, PartialEq)]
pub struct TrimWallGeometry {
    /// Translated sampled boundary, in the original directed order.
    pub top: Vec<Point3>,
    /// Unit normals in reverse sampled-boundary order, as used by the ruled strips.
    pub normals: Vec<Vec3>,
    /// Translated logical endpoint controls.
    pub controls: [Point3; 2],
}

/// Validate a nonzero derived-wall displacement within the Form extent.
///
/// # Errors
///
/// [`CageError::Invalid`] for a displacement not finite, shorter than `1e-9` or past
/// 200000 mm in a coordinate.
pub fn validate_trim_wall_delta(delta: Vec3) -> Result<()> {
    if !delta.is_finite()
        || delta.length() < MIN_DELTA
        || delta.x.abs().max(delta.y.abs()).max(delta.z.abs()) > MAX_WALL_DELTA
    {
        return Err(invalid(
            TRIM_OP,
            "trim wall needs a finite nonzero displacement within the Form bounds",
        ));
    }
    Ok(())
}

/// Add an editing displacement and validate before publishing the new wall.
///
/// # Errors
///
/// As [`validate_trim_wall_delta`], for the moved displacement.
pub fn move_trim_wall(delta: Vec3, offset: Vec3) -> Result<Vec3> {
    let moved = delta + offset;
    validate_trim_wall_delta(moved)?;
    Ok(moved)
}

/// Build bounded ruled-wall positions and normals, refusing an along-seam displacement.
///
/// # Errors
///
/// As [`validate_trim_wall_delta`]; [`CageError::Invalid`] for fewer than two or more than
/// a million stations, a position past 100000 mm, or a displacement along the seam.
pub fn trim_wall(base: &[Point3], controls: [Point3; 2], delta: Vec3) -> Result<TrimWallGeometry> {
    let bad = |why| invalid(TRIM_OP, why);
    validate_trim_wall_delta(delta)?;
    if !(2..=MAX_WALL_STATIONS).contains(&base.len()) {
        return Err(bad("trim preview path needs bounded stations"));
    }
    let bounded =
        |p: &Point3| p.is_finite() && p.x.abs().max(p.y.abs()).max(p.z.abs()) <= MAX_WALL_POSITION;
    let top: Vec<_> = base.iter().map(|&p| p + delta).collect();
    if base.iter().chain(&top).any(|p| !bounded(p)) {
        return Err(bad("trim wall positions must remain within 100000 mm"));
    }
    let controls = controls.map(|p| p + delta);
    if controls.iter().any(|p| !bounded(p)) {
        return Err(bad("trim wall controls must remain within 100000 mm"));
    }
    let last = base.len() - 1;
    let normals = (0..base.len())
        .map(|i| {
            let next = last - i.saturating_sub(1);
            let prev = last - (i + 1).min(last);
            let a = *base.get(prev).ok_or_else(|| bad("invalid trim station"))?;
            let b = *base.get(next).ok_or_else(|| bad("invalid trim station"))?;
            segment_direction((a - b).cross(delta))
                .ok_or_else(|| bad("trim wall displacement is along its seam"))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(TrimWallGeometry {
        top,
        normals,
        controls,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    fn incidence(faces: &[Vec<usize>], count: usize) -> (Vec<StepEdge>, Vec<Vec<usize>>) {
        let mut lookup = BTreeMap::<[usize; 2], usize>::new();
        let mut edges = Vec::<StepEdge>::new();
        for (face, vertices) in faces.iter().enumerate() {
            for (&a, &b) in vertices
                .iter()
                .zip(vertices.iter().cycle().skip(1))
                .take(vertices.len())
            {
                let key = [a.min(b), a.max(b)];
                if let Some(&id) = lookup.get(&key) {
                    edges.get_mut(id).unwrap().faces[1] = Some(face);
                } else {
                    lookup.insert(key, edges.len());
                    edges.push(StepEdge {
                        vertices: key,
                        faces: [Some(face), None],
                        sharpness: 0.0,
                    });
                }
            }
        }
        let mut incident = vec![Vec::new(); count];
        for (id, edge) in edges.iter().enumerate() {
            for &vertex in &edge.vertices {
                incident[vertex].push(id);
            }
        }
        (edges, incident)
    }

    /// The pin's `form_cage::build(Box, [2; 3], [1; 3], ..)`.
    fn unit_box() -> (Vec<Point3>, Vec<Vec<usize>>) {
        let cage = crate::cage::build(crate::cage::Primitive::Box, [2.0; 3], [1; 3], [0.0; 2], &[])
            .unwrap();
        (cage.points, cage.faces)
    }

    #[test]
    fn quad_step_keeps_boundary_order_fractional_corners_and_affine_covariance() {
        let points = [
            v(0.0, 0.0, 0.0),
            v(2.0, 0.0, 0.0),
            v(2.0, 2.0, 0.0),
            v(0.0, 2.0, 0.0),
        ];
        let faces = vec![vec![0, 1, 2, 3]];
        let (edges, incident) = incidence(&faces, 4);
        let result = step_points(&points, &faces, &edges, &incident, &[0.0; 4]).unwrap();
        assert_eq!(
            result,
            vec![
                v(0.25, 0.25, 0.0),
                v(1.75, 0.25, 0.0),
                v(1.75, 1.75, 0.0),
                v(0.25, 1.75, 0.0),
                v(1.0, 0.0, 0.0),
                v(2.0, 1.0, 0.0),
                v(1.0, 2.0, 0.0),
                v(0.0, 1.0, 0.0),
                v(1.0, 1.0, 0.0)
            ]
        );
        let map = |p: Point3| (p.to_vec() * 2.0 + Vec3::Z * 7.0).to_point();
        let transformed = points.map(map);
        assert_eq!(
            step_points(&transformed, &faces, &edges, &incident, &[0.0; 4]).unwrap(),
            result.iter().map(|&p| map(p)).collect::<Vec<_>>()
        );
        assert_eq!(
            step_points(&points, &faces, &edges, &incident, &[0.5, 0.0, 0.0, 0.0]).unwrap()[0],
            v(0.125, 0.125, 0.0)
        );
        assert_eq!(
            step_points(&points, &faces, &edges, &incident, &[10.0, 0.0, 0.0, 0.0]).unwrap()[0],
            v(0.0, 0.0, 0.0)
        );
        assert_eq!([0.5, 1.5, 10.0].map(decay_sharpness), [0.0, 0.5, 10.0]);
        let mut hostile = incident.clone();
        hostile[0][0] = usize::MAX;
        assert!(step_points(&points, &faces, &edges, &hostile, &[0.0; 4]).is_err());
        assert!(
            step_points(
                &points,
                &[vec![0, 1, 2, usize::MAX]],
                &edges,
                &incident,
                &[0.0; 4]
            )
            .is_err()
        );
    }

    #[test]
    fn step_refuses_forged_incidence_before_evaluating_coordinates() {
        let (cage_points, cage_faces) = unit_box();
        let (edges, incident) = incidence(&cage_faces, cage_points.len());
        let corners = vec![0.0; cage_points.len()];
        let evaluate = |faces: &[Vec<usize>], edges: &[StepEdge], incident: &[Vec<usize>]| {
            step_points(&cage_points, faces, edges, incident, &corners)
        };
        assert!(evaluate(&cage_faces, &edges, &incident).is_ok());
        let mut duplicate = incident.clone();
        let first = duplicate[0][0];
        duplicate[0].push(first);
        assert!(evaluate(&cage_faces, &edges, &duplicate).is_err());
        let mut missing = incident.clone();
        missing[0].pop();
        assert!(evaluate(&cage_faces, &edges, &missing).is_err());
        let mut repeated = incident.clone();
        repeated[0][1] = repeated[0][0];
        assert!(evaluate(&cage_faces, &edges, &repeated).is_err());
        let mut wrong_owner = edges.clone();
        let old = wrong_owner[0].faces[0].unwrap();
        wrong_owner[0].faces[0] = Some((old + 2) % cage_faces.len());
        assert!(evaluate(&cage_faces, &wrong_owner, &incident).is_err());
        let mut wrong_direction = cage_faces.clone();
        wrong_direction[0].reverse();
        assert!(evaluate(&wrong_direction, &edges, &incident).is_err());
        let mut duplicate_edge = edges.clone();
        duplicate_edge[1] = duplicate_edge[0];
        assert!(evaluate(&cage_faces, &duplicate_edge, &incident).is_err());
        let mut points = cage_points.clone();
        let mut faces = cage_faces.clone();
        let offset = points.len() - 1;
        points.extend(cage_points.iter().skip(1).copied());
        faces.extend(cage_faces.iter().map(|face| {
            face.iter()
                .map(|&id| if id == 0 { 0 } else { id + offset })
                .collect()
        }));
        let (separate_edges, separate_incident) = incidence(&faces, points.len());
        assert!(
            step_points(
                &points,
                &faces,
                &separate_edges,
                &separate_incident,
                &vec![0.0; points.len()]
            )
            .is_err()
        );
        let mut reversed_incident = incident.clone();
        for row in &mut reversed_incident {
            row.reverse();
        }
        assert!(
            evaluate(&cage_faces, &edges, &reversed_incident).is_ok(),
            "valid reduction order is retained"
        );
    }

    #[test]
    fn closed_cube_step_uses_smooth_and_fractional_two_crease_masks() {
        let (points, faces) = unit_box();
        let (mut edges, incident) = incidence(&faces, points.len());
        let corners = vec![0.0; points.len()];
        let result = step_points(&points, &faces, &edges, &incident, &corners).unwrap();
        for (&source, actual) in points.iter().zip(&result) {
            assert!(actual.distance((source.to_vec() * (5.0 / 9.0)).to_point()) < 1e-14);
        }
        edges[incident[0][0]].sharpness = 0.25;
        edges[incident[0][1]].sharpness = 0.75;
        let fractional = step_points(&points, &faces, &edges, &incident, &corners).unwrap();
        assert!(fractional[0].distance(v(-47.0 / 72.0, -47.0 / 72.0, 7.0 / 9.0)) < 1e-14);
    }

    #[test]
    fn ordered_centroids_and_area_normals_keep_degenerate_display_fallback() {
        assert_eq!(
            centroid([v(1e16, 0.0, 0.0), v(1.0, 0.0, 0.0), v(-1e16, 0.0, 0.0)].into_iter())
                .unwrap(),
            Point3::ORIGIN
        );
        assert!(centroid([].into_iter()).is_err());
        assert!(centroid([v(f64::NAN, 0.0, 0.0)].into_iter()).is_err());
        let points = [
            Point3::ORIGIN,
            v(1.0, 0.0, 0.0),
            v(0.0, 1.0, 0.0),
            v(0.0, 0.0, 1.0),
        ];
        let normals = vertex_normals(&points, &[[0, 1, 2], [0, 2, 3]]).unwrap();
        assert!((normals[0] - (Vec3::X + Vec3::Z) / 2.0_f64.sqrt()).length() < 1e-14);
        assert_eq!(
            vertex_normals(&points, &[[0, 0, 0]]).unwrap(),
            vec![Vec3::Z; 4]
        );
        assert!(vertex_normals(&points, &[[0, 1, u32::MAX]]).is_err());
        assert!(!extrusion_delta(Vec3::ZERO));
        assert!(!extrusion_delta(Vec3::new(f64::NAN, 0.0, 0.0)));
        assert!(extrusion_delta(Vec3::Z));
    }

    #[test]
    fn trim_wall_checks_all_geometry_before_returning_directed_strips() {
        let base = [Point3::ORIGIN, v(1.0, 0.0, 0.0), v(2.0, 0.0, 0.0)];
        let wall = trim_wall(&base, [Point3::ORIGIN, v(2.0, 0.0, 0.0)], Vec3::Z).unwrap();
        assert_eq!(
            wall.top,
            vec![v(0.0, 0.0, 1.0), v(1.0, 0.0, 1.0), v(2.0, 0.0, 1.0)]
        );
        assert_eq!(wall.controls, [v(0.0, 0.0, 1.0), v(2.0, 0.0, 1.0)]);
        assert!(
            wall.normals
                .iter()
                .all(|normal| (*normal - Vec3::Y).length() < 1e-12)
        );
        assert!(trim_wall(&base, [Point3::ORIGIN, v(1.0, 0.0, 0.0)], Vec3::X).is_err());
        assert!(trim_wall(&base, [Point3::ORIGIN, v(100_000.0, 0.0, 0.0)], Vec3::X).is_err());
        assert!(move_trim_wall(Vec3::Z, -Vec3::Z).is_err());
    }

    #[test]
    fn regular_planar_net_converts_to_uniform_bezier_coordinates() {
        let net = core::array::from_fn(|i| v(f64::from(i as u8 % 4), f64::from(i as u8 / 4), 5.0));
        for (i, p) in regular_bezier(net).into_iter().enumerate() {
            let i = i as u8;
            let expected = v(
                1.0 + f64::from(i % 4) / 3.0,
                1.0 + f64::from(i / 4) / 3.0,
                5.0,
            );
            assert!(p.distance(expected) < 1e-14);
        }
        assert_eq!(
            mirror_tangent(Vec3::new(6.0, 2.0, -5.0), Axis::X),
            Some(Vec3::new(0.0, 2.0, -5.0))
        );
        assert_eq!(mirror_tangent(Vec3::X, Axis::X), None);
    }

    /// A triangle of points 0, 1, 2 with edges 0 (0-1), 1 (1-2) and 2 (0-2): its step has a quad
    /// a corner, from the old vertex over the next side's middle (3 + edge), the face's middle
    /// (3 + 3 + 0) and the previous side's middle. Counts that overflow, a corner past the points
    /// and an edge past the edges are refused, none of them made into a face (the pin's test,
    /// #32523).
    #[test]
    fn a_steps_faces_are_made_of_what_is_there_only() {
        let triangle = [vec![0, 1, 2]];
        let edge = |a: usize, b: usize| match [a.min(b), a.max(b)] {
            [0, 1] => Some(0),
            [1, 2] => Some(1),
            [0, 2] => Some(2),
            _ => None,
        };
        assert_eq!(
            step_faces(&triangle, 3, 3, edge).unwrap(),
            [[0, 3, 6, 5], [1, 4, 6, 3], [2, 5, 6, 4]]
        );
        // an edge past the three: its middle would be the face's own
        let past = |a: usize, b: usize| edge(a, b).map(|id| if id == 2 { 3 } else { id });
        assert!(step_faces(&triangle, 3, 3, past).is_err());
        // a corner past the points
        assert!(step_faces(&[vec![0, 1, 3]], 3, 3, |_, _| Some(0)).is_err());
        // counts whose sum is past every index
        assert!(step_faces(&triangle, usize::MAX, 1, edge).is_err());
        assert!(step_faces(&triangle, MAX_STEP_POINTS, 3, edge).is_err());
    }

    /// A 4 x 4 grid of quads on 5 x 5 points (point `x + 5 y`): the face between points 6, 7, 12
    /// and 11 has four quads at each corner and no crease, so its net is the 4 x 4 points
    /// `x + 5 y`, x and y 0..=3, with x the faster index. A face on the grid's rim has none; a
    /// creased side or a sharp corner has none.
    #[test]
    fn a_regular_face_has_the_four_by_four_net_around_it() {
        let mut faces = Vec::new();
        for y in 0..4 {
            for x in 0..4 {
                let v = x + 5 * y;
                faces.push(vec![v, v + 1, v + 6, v + 5]);
            }
        }
        let (edges, incident) = incidence(&faces, 25);
        let inner = faces.iter().position(|f| f[0] == 6).unwrap();
        let net = regular_net(&faces, &edges, &incident, |_| false, inner).unwrap();
        let want: Vec<usize> = (0..4)
            .flat_map(|y| (0..4).map(move |x| x + 5 * y))
            .collect();
        assert_eq!(net.to_vec(), want);
        assert_eq!(regular_net(&faces, &edges, &incident, |_| false, 0), None);
        assert_eq!(
            regular_net(&faces, &edges, &incident, |v| v == 12, inner),
            None
        );
        let mut creased = edges.clone();
        for edge in &mut creased {
            if edge.vertices == [6, 7] {
                edge.sharpness = 1.0;
            }
        }
        assert_eq!(
            regular_net(&faces, &creased, &incident, |_| false, inner),
            None
        );
    }
}
