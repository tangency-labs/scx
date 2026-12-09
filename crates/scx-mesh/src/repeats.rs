// Written for solidcorex. Apache-2.0. Ported from solidcore at
// 08ddd4cd09, `mesh_reduce/topology.rs` (`validate_with_cancel`'s repeated-facet pass and
// `check_duplicate`) and `mesh_reduce.rs` (`reduce_mesh_normalized_outward_with_cancel` and
// `finalize_repaired_closed_mesh`), pin PR #23061.
// Changes: the soup is welded first ([`weld`]'s indexing, which the pin's caller did), so a
// repeat is found among welded vertices, as the pin's was among its indices; the pin's
// heap sort with a cancel poll is `sort_unstable` (a repeat pass is `O(n log n)` integer
// work, no polling needed); the oppositely wound repeat is [`MeshRefusal::Winding`] and the
// conflicting corner normals [`MeshRefusal::RepeatedNormals`] where the pin gave
// `SolidError::InvalidInput` texts; the exact volume sign is `TripleProducts`, a zero is
// [`MeshRefusal::NoVolume`] where the pin gave `MeshVolumeSignUncertain`.
//! A soup with repeated triangles, welded and reduced ([`weld_without_repeats`]).
//!
//! Exporters repeat a triangle: the same three vertices, in the same winding, listed twice
//! (rotated or not). [`weld`] refuses such a soup (the repeat is an edge three triangles
//! use, or a pair running an edge the same way), so a mesh that has one could not be
//! reduced. [`weld_without_repeats`] takes the repeats out first, keeping the earliest of
//! each, and says how many it took; the rest of the mesh is as [`weld`] makes it.
//!
//! - **What is a repeat.** Two triangles of one vertex set. They must run their vertices the
//!   same way round (a rotation of the same cycle): a reversed twin is
//!   [`MeshRefusal::Winding`], as it is for [`weld`], and not a repeat. Given corner
//!   normals, each corner of the repeat must carry the normal of the same vertex in the
//!   kept triangle, exactly; else [`MeshRefusal::RepeatedNormals`].
//! - **What is kept.** The first triangle of each set in soup order, with its own normals;
//!   the others go, and the triangles that remain keep their order and winding.
//! - **Orientation.** Taking a repeat out can close a mesh whose winding the soup left
//!   inward (a tetrahedron written inside out with one face doubled). Reduction through
//!   [`Unrepeated::reduce`] then turns a closed mesh whose exact signed volume is negative
//!   inside out, as the pin's `reduce_mesh_normalized_outward` does; a soup with no repeats,
//!   or one that stays open, is reduced as it is.

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::exact_sum::TripleProducts;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{Corner, MeshError, MeshRefusal};
use crate::mesh::{TriMesh, TriangleId, VertexId};
use crate::reduce::{Reduced, Report, Target, reduce};
use crate::weld::{Weld, indexed};

/// A welded mesh with its repeated triangles taken out.
#[derive(Debug, Clone, PartialEq)]
pub struct Unrepeated {
    /// The mesh, each triangle once.
    pub mesh: TriMesh,
    /// The corner normals of [`Unrepeated::mesh`]'s triangles, when normals were given: each
    /// kept triangle's own.
    pub normals: Option<Vec<[Vec3; 3]>>,
    /// How many triangles were taken out (the soup's count less the mesh's).
    pub removed: usize,
    /// Whether the mesh closes: it has a triangle and every edge is used twice.
    pub closed: bool,
}

/// The mesh of `soup` as [`weld`](crate::weld) makes it, once the repeated triangles of the
/// welded soup are taken out (see the module). `normals`, when given, holds each triangle's
/// three corner normals, in the soup's order.
///
/// # Errors
///
/// [`MeshRefusal::NormalsCount`] for normals not one triple per triangle,
/// [`MeshRefusal::NormalNotFinite`] for a coordinate that is not finite; those of
/// [`weld`](crate::weld); [`MeshRefusal::Winding`] for a triangle that repeats an earlier
/// one wound the other way, and [`MeshRefusal::RepeatedNormals`] for one whose corner
/// normals differ from the earlier one's; then the manifold check's, on what is left.
pub fn weld_without_repeats(
    soup: &[[Point3; 3]],
    normals: Option<&[[Vec3; 3]]>,
    how: Weld,
    doc: &Document,
) -> Result<Unrepeated, MeshError> {
    if let Some(n) = normals {
        check_normals(soup.len(), n)?;
    }
    let (positions, triangles) = indexed(soup, how, *doc)?;
    // Each triangle by its sorted vertices, then by index: a set's first is its earliest.
    let mut keyed: Vec<([u32; 3], u32)> = Vec::with_capacity(triangles.len());
    for (t, tri) in (0_u32..).zip(&triangles) {
        let mut key = tri.map(|v| v.0);
        key.sort_unstable();
        keyed.push((key, t));
    }
    keyed.sort_unstable();
    let mut keep = vec![true; triangles.len()];
    let mut removed = 0_usize;
    for set in keyed.chunk_by(|a, b| a.0 == b.0) {
        let Some((&(_, first), rest)) = set.split_first() else {
            continue;
        };
        for &(_, other) in rest {
            check_repeat(&triangles, normals, first, other)?;
            if let Some(slot) = keep.get_mut(other as usize) {
                *slot = false;
            }
            removed += 1;
        }
    }
    let (triangles, normals) = if removed == 0 {
        (triangles, normals.map(<[_]>::to_vec))
    } else {
        let kept = |i: usize| keep.get(i).copied().unwrap_or(false);
        let tris: Vec<_> = triangles
            .iter()
            .enumerate()
            .filter(|&(i, _)| kept(i))
            .map(|(_, t)| *t)
            .collect();
        let nrm = normals.map(|n| {
            n.iter()
                .enumerate()
                .filter(|&(i, _)| kept(i))
                .map(|(_, c)| *c)
                .collect()
        });
        (tris, nrm)
    };
    let mesh = TriMesh::checked(positions, triangles, Length::ZERO)?;
    let closed = !mesh.triangles().is_empty() && mesh.check_closed().is_ok();
    Ok(Unrepeated {
        mesh,
        normals,
        removed,
        closed,
    })
}

impl Unrepeated {
    /// [`reduce`] of the mesh, then, where repeats were taken out of a mesh that closes, the
    /// winding made outward: a closed mesh whose exact signed volume is negative has every
    /// triangle (and its corner normals) turned over. The deviation reported is the reduction's
    /// own, which turning over does not change.
    ///
    /// # Errors
    ///
    /// Those of [`reduce`]; [`MeshRefusal::NoVolume`] when a repaired closed mesh's exact
    /// volume is zero, so it has no outward side.
    pub fn reduce(
        &self,
        target: Target,
        report: Report,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Reduced, MeshError> {
        let reduced = reduce(
            &self.mesh,
            self.normals.as_deref(),
            target,
            report,
            budget,
            stop,
        )?;
        if self.removed == 0 || !self.closed {
            return Ok(reduced);
        }
        outward(reduced)
    }
}

/// `reduced` with every triangle turned over when its exact signed volume is negative.
fn outward(reduced: Reduced) -> Result<Reduced, MeshError> {
    let mesh = &reduced.mesh;
    let mut sum = TripleProducts::new();
    let point = |v: VertexId| mesh.positions().get(v.index()).copied();
    for tri in mesh.triangles() {
        if let [Some(a), Some(b), Some(c)] = tri.map(point) {
            sum.add(a, b, c);
        }
    }
    match sum.sign() {
        0 => Err(MeshError::Refused(MeshRefusal::NoVolume {
            triangle: TriangleId(0),
        })),
        s if s > 0 => Ok(reduced),
        _ => {
            let turned: Vec<[VertexId; 3]> = mesh
                .triangles()
                .iter()
                .map(|&[a, b, c]| [a, c, b])
                .collect();
            let positions = mesh.positions().to_vec();
            let normals = reduced
                .normals
                .map(|n| n.into_iter().map(|[a, b, c]| [a, c, b]).collect());
            Ok(Reduced {
                mesh: TriMesh::checked(positions, turned, mesh.accuracy())?,
                normals,
                deviation: reduced.deviation,
            })
        }
    }
}

/// [`MeshRefusal::NormalsCount`] and [`MeshRefusal::NormalNotFinite`] for `n` against
/// `triangles` triangles.
fn check_normals(triangles: usize, n: &[[Vec3; 3]]) -> Result<(), MeshError> {
    if n.len() != triangles {
        return Err(MeshError::Refused(MeshRefusal::NormalsCount {
            triangles,
            normals: n.len(),
        }));
    }
    for (t, corners) in (0_u32..).zip(n) {
        if let Some((c, _)) = (0_u8..).zip(corners).find(|(_, v)| !v.is_finite()) {
            return Err(MeshError::Refused(MeshRefusal::NormalNotFinite {
                at: Corner {
                    triangle: TriangleId(t),
                    corner: c,
                },
            }));
        }
    }
    Ok(())
}

/// That triangle `other` is a rotation of triangle `first` (the same cycle of vertices) and,
/// with normals, that each corner carries the normal its vertex has in `first`.
fn check_repeat(
    triangles: &[[VertexId; 3]],
    normals: Option<&[[Vec3; 3]]>,
    first: u32,
    other: u32,
) -> Result<(), MeshError> {
    let winding = || {
        MeshError::Refused(MeshRefusal::Winding {
            triangle: TriangleId(other),
        })
    };
    let (Some(a), Some(b)) = (triangles.get(first as usize), triangles.get(other as usize)) else {
        return Err(winding());
    };
    // `b` starts at the corner of `a` where its first vertex is (one set of three distinct
    // vertices), and every later corner must follow `a` round the cycle.
    let start = a
        .iter()
        .position(|v| b.first() == Some(v))
        .ok_or_else(winding)?;
    for corner in 0..3 {
        let kept = (start + corner) % 3;
        if a.get(kept) != b.get(corner) {
            return Err(winding());
        }
        if let Some(n) = normals {
            let x = n.get(first as usize).and_then(|c| c.get(kept));
            let y = n.get(other as usize).and_then(|c| c.get(corner));
            if x != y {
                return Err(MeshError::Refused(MeshRefusal::RepeatedNormals {
                    triangle: TriangleId(other),
                }));
            }
        }
    }
    Ok(())
}
