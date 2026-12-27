// Written for solidcorex. Apache-2.0. Ported from solidcore at
// 08ddd4cd09, `solidcore-tess` `simplify.rs`: `make_levels`, `levels_from_indexed_facets`
// and `Collapser::level`; at ba1011fe0d, `Level::smoothed` and `root` (#27399).
// Changes: the simplifier is [`reduce`](fn@crate::reduce)'s (its guards and exact crossing test), not the pin's
// own collapser, though it places each merged vertex as the pin's `Collapser::target` does
// and runs once through all the targets as `make_levels` does (row PF4657, from 1d20f9686b);
// the level's error is the certified
// [`mesh_hausdorff`] bound, not the pin's sampled distance, and is `None` when the proof
// ends unproven; the pin's silent leaving out of a bad triangle is a typed refusal; the
// weld is [`weld`], which numbers vertices by first corner in facet order. `smoothed` reads
// a [`TriMesh`], which is manifold with every index in range, so the pin's skips of an index
// out of range and of an edge more than 16 triangles share are not needed; a triangle with no
// area is still left out.
//! Display levels of detail ([`levels`]).
//!
//! One mesh is reduced once, in turn, to each of a descending list of target triangle
//! counts, and a copy kept at each: one run of [`reduce`](fn@crate::reduce)'s collapses goes on from each level
//! to the next, its quadrics still the original's planes, so the work is that of the
//! coarsest target. Each merged vertex goes to the point of least summed squared distance
//! to its planes (the pin's placement), so a curved surface keeps its volume rather than
//! shrinking onto its chords. A level that is not at least a fifth smaller than
//! the one before it, or a target not below the mesh so far, is not a level, and the
//! first such stop ends the list: the pin's rule. Each level states how far it lies from
//! the original mesh, both ways, by [`mesh_hausdorff`] enclosed to `within`, and never less
//! than a finer level's (a coarser level is no nearer the original). Display only:
//! nothing measured or exported reads a level.

use scx_base::union_find;
use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::distance::{Aim, Proof, mesh_hausdorff};
use crate::error::{Corner, MeshError, MeshRefusal};
use crate::mesh::{TriMesh, TriangleId};
use crate::reduce::{Collapser, Report};
use crate::weld::{Weld, weld};

/// Most triangles [`levels`] takes (more is [`MeshRefusal::TooManyTriangles`]): the
/// pin's cap.
pub const MAX_LEVEL_TRIANGLES: usize = 50_000_000;

/// One level of detail.
#[derive(Debug, Clone, PartialEq)]
pub struct Level {
    /// The reduced mesh: the remaining vertices, at their merged places, and the triangles
    /// that remain.
    pub mesh: TriMesh,
    /// A certified upper bound on the Hausdorff distance between the original and this
    /// level, never below a finer level's; `None` with [`Report::Nothing`] or when the proof ends
    /// unproven within the budget (ruling J).
    pub deviation: Option<Length>,
}

/// The levels of `mesh`, one per target of `targets` (largest first) that the reduction
/// reaches (see the module), each with, under [`Report::Deviation`], its deviation from
/// `mesh` enclosed to `within`.
/// The result is empty when no target is below the mesh, or when the first would not make
/// a level a fifth smaller.
///
/// Charges `budget` as [`reduce`](fn@crate::reduce) and [`mesh_hausdorff`] do, and polls `stop`.
///
/// # Errors
///
/// [`MeshRefusal::Empty`] for a mesh with no triangles, [`MeshRefusal::TooManyTriangles`]
/// for more than [`MAX_LEVEL_TRIANGLES`], [`MeshRefusal::PrecisionNotPositive`] for a
/// `within` that is not positive and finite; [`MeshError::Exhausted`] when the budget runs
/// out during a reduction, and [`MeshError::Stopped`].
pub fn levels(
    mesh: &TriMesh,
    targets: &[usize],
    report: Report,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Level>, MeshError> {
    let within = match report {
        Report::Nothing => None,
        Report::Deviation { within } => {
            let w = within.mm();
            if !(w > 0.0 && w.is_finite()) {
                return Err(MeshError::Refused(MeshRefusal::PrecisionNotPositive));
            }
            Some(within)
        }
    };
    let count = mesh.triangles().len();
    if count == 0 {
        return Err(MeshError::Refused(MeshRefusal::Empty));
    }
    if count > MAX_LEVEL_TRIANGLES {
        return Err(MeshError::Refused(MeshRefusal::TooManyTriangles {
            triangles: count,
        }));
    }
    let mut out: Vec<Level> = Vec::new();
    let mut previous = count;
    let mut bound = Length::ZERO;
    let mut collapser = Collapser::new(mesh)?;
    for &target in targets {
        if target >= previous {
            continue;
        }
        // The pin's `collapse_to`: a level has at most its target's triangles.
        let remaining = collapser.collapse_to(target, budget, stop)?;
        if remaining * 5 > previous * 4 {
            break;
        }
        previous = remaining;
        let reduced = collapser.mesh()?;
        let deviation = match within {
            None => None,
            // perf: the certified bound is most of a level's cost, and more with vertices
            // moved off the input (100-segment sphere, three levels: 39.6G -> 59.8G
            // instructions; the pin's whole sampled op is 1.25G). PF4657 hand-back.
            Some(w) => match mesh_hausdorff(mesh, &reduced, Aim::Within(w), budget, stop)? {
                Proof::Proven { deviation, .. } => {
                    bound = bound.max(deviation);
                    Some(bound)
                }
                Proof::Exceeds { .. } | Proof::Unproven { .. } => None,
            },
        };
        out.push(Level {
            mesh: reduced,
            deviation,
        });
    }
    Ok(out)
}

/// The levels of the indexed facets (`positions`, and `triangles` indexing them), welded
/// as if their positions were stored once per corner in facet order: each referenced
/// position becomes one vertex, numbered by its first corner in the facet stream (a
/// negative zero equal to zero), so equally costly collapses give the same result as on
/// the expanded facets. Then [`levels`].
///
/// # Errors
///
/// [`MeshRefusal::IndexOutOfRange`] for a corner index past `positions`, naming the corner;
/// the refusals of [`weld`] (a non-finite coordinate, a collapsed triangle, a non-manifold
/// mesh), then of [`levels`].
pub fn levels_from_indexed_facets(
    positions: &[Point3],
    triangles: &[[u32; 3]],
    targets: &[usize],
    report: Report,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Level>, MeshError> {
    let mut soup = Vec::new();
    soup.try_reserve_exact(triangles.len()).map_err(|_| {
        MeshError::Refused(MeshRefusal::TooLarge {
            triangles: triangles.len(),
        })
    })?;
    for (t, tri) in (0_u32..).zip(triangles) {
        let mut corners = [Point3 {
            x: 0.0,
            y: 0.0,
            z: 0.0,
        }; 3];
        for (c, (slot, &i)) in (0_u8..).zip(corners.iter_mut().zip(tri)) {
            *slot = *positions.get(i as usize).ok_or(MeshError::Refused(
                MeshRefusal::IndexOutOfRange {
                    at: Corner {
                        triangle: TriangleId(t),
                        corner: c,
                    },
                },
            ))?;
        }
        soup.push(corners);
    }
    let mesh = weld(&soup, Weld::Exact, doc)?;
    drop(soup);
    levels(&mesh, targets, report, budget, stop)
}

/// Two triangles whose normals turn by more than this (the cosine of 35°, the pin's) meet at
/// a crease, not on a curved surface: [`Level::smoothed`] keeps that edge sharp. A display
/// mesh's neighbouring facets turn by 20° at most, so a curved face stays smooth.
const CREASE_COS: f64 = 0.819_152_044_288_991_8;

/// A normal component smaller than this is zero in [`Level::smoothed`] (the pin's): on a
/// 10 mm cylinder's flat top the leftover was up to 3e-13, and a real tilt of 1e-9 radians
/// cannot be seen.
const AXIS_NOISE: f64 = 1e-9;

/// A level lit for display ([`Level::smoothed`]): three vertices of its own per triangle, each
/// with its unit normal.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct LitMesh {
    /// Each vertex's point.
    pub positions: Vec<Point3>,
    /// Each vertex's unit normal, a component under 1e-9 made exactly zero.
    pub normals: Vec<Vec3>,
    /// The triangles, three consecutive vertices each, in the level's order and winding.
    pub triangles: Vec<[u32; 3]>,
}

impl Level {
    /// This level with a normal at each corner, for a level of a smooth mesh. At each vertex
    /// the triangles are split into smoothing fans: triangles that share an edge there and
    /// turn from each other by less than 35° belong to one fan. Every corner of a fan gets the
    /// one normal summed over the fan (each triangle weighted by its area), so lighting is
    /// continuous across an edge that is not a crease, and a sharp edge stays sharp. A
    /// triangle with no area (or a point not finite) is left out; a small one with an area is
    /// kept. A normal along an axis is exactly along it: a viewport's studio lighting reads a
    /// direction from what is left over, so rounding noise would shade each triangle of a flat
    /// top differently.
    #[must_use]
    pub fn smoothed(&self) -> LitMesh {
        let mesh = &self.mesh;
        let unit = |v: Vec3| v.length_and_unit().map(|(_, u)| u.as_vec());
        // Each triangle's corners, its normal twice its area long, and its direction.
        let tris: Vec<Option<([Point3; 3], Vec3, Vec3)>> = mesh
            .triangles()
            .iter()
            .map(|t| {
                let [a, b, c] = [
                    *mesh.positions().get(t[0].index())?,
                    *mesh.positions().get(t[1].index())?,
                    *mesh.positions().get(t[2].index())?,
                ];
                let n = (b - a).cross(c - a);
                Some(([a, b, c], n, unit(n)?))
            })
            .collect();
        // The corner of triangle `i` at vertex `v` (corner `3 * i + k`), and its fan by
        // union-find over the corners.
        let corner = |i: usize, v: usize| {
            let t = mesh.triangles().get(i)?;
            Some(3 * i + t.iter().position(|x| x.index() == v)?)
        };
        let mut parent: Vec<usize> = (0..3 * mesh.triangles().len()).collect();
        let mut sides: Vec<(usize, usize, usize)> = Vec::new();
        for (i, t) in mesh.triangles().iter().enumerate() {
            if tris.get(i).is_some_and(Option::is_some) {
                let [a, b, c] = t.map(crate::mesh::VertexId::index);
                for (p, q) in [(a, b), (b, c), (c, a)] {
                    sides.push((p.min(q), p.max(q), i));
                }
            }
        }
        sides.sort_unstable();
        // A [`TriMesh`] is manifold: an edge has one triangle or two.
        for side in sides.chunk_by(|x, y| (x.0, x.1) == (y.0, y.1)) {
            let [(a, b, i), (_, _, j)] = *side else {
                continue;
            };
            let (Some(Some((_, _, ui))), Some(Some((_, _, uj)))) = (tris.get(i), tris.get(j))
            else {
                continue;
            };
            if ui.dot(*uj) < CREASE_COS {
                continue;
            }
            for end in [a, b] {
                if let (Some(p), Some(q)) = (corner(i, end), corner(j, end)) {
                    union_find::join(&mut parent, p, q);
                }
            }
        }
        // One normal per fan: the sum of its triangles' area-weighted normals.
        let mut sums = vec![Vec3::ZERO; parent.len()];
        for (i, tri) in tris.iter().enumerate() {
            let Some((_, n, _)) = tri else { continue };
            for k in 0..3 {
                let r = union_find::root(&mut parent, 3 * i + k);
                if let Some(sum) = sums.get_mut(r) {
                    *sum += *n;
                }
            }
        }
        let clean = |n: Vec3| n.map(|x| if x.abs() < AXIS_NOISE { 0.0 } else { x });
        let mut out = LitMesh::default();
        for (i, tri) in tris.iter().enumerate() {
            let Some((points, _, own)) = tri else {
                continue;
            };
            let base = u32::try_from(out.positions.len()).unwrap_or(u32::MAX);
            for (k, point) in points.iter().enumerate() {
                let r = union_find::root(&mut parent, 3 * i + k);
                out.positions.push(*point);
                let normal = sums.get(r).and_then(|s| unit(*s)).unwrap_or(*own);
                out.normals.push(clean(normal));
            }
            out.triangles.push([base, base + 1, base + 2]);
        }
        out
    }
}
