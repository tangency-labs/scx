// Written for solidcorex. Apache-2.0.
//! [`weld`]: a triangle soup to a [`TriMesh`], its repeated corners made one vertex.
//!
//! - **Exact by default.** [`Weld::Exact`] joins corners whose coordinates are equal (a
//!   negative zero equal to zero): order-independent by construction, and what a soup
//!   written from an indexed mesh needs.
//! - **Within a distance, on request.** A soup from another writer (an STL file's
//!   single-precision corners, an exporter's own arithmetic) can repeat a corner a little
//!   apart, and welding it exactly leaves it open. [`Weld::Within`] states the distance, at
//!   least the document's resolution. The vertices are the connected classes of "within
//!   the distance" (a union-find over every pair of corners within it, the pairs found by
//!   the box tree): a property of the set of points, not of their order or of any grid.
//!   Corners farther apart, with no chain between them, stay distinct vertices however
//!   near. A class whose diameter exceeds twice the distance is a chain, not one place,
//!   and is refused by its vertex ([`MeshRefusal::ClusterTooWide`]).
//! - **Which point a vertex takes.** The point of its class's first corner in the soup
//!   (item-index order), exactly; vertices are numbered in that order too. Within a
//!   distance, every two vertices then lie farther apart than it (else their classes would
//!   be one), so welding a weld's own soup changes nothing.
//! - **Fins go.** Two triangles on the same three vertices that run them opposite ways bound
//!   nothing: the face two solids share, corner for corner. Each such pair is taken out and
//!   named ([`TriMesh::fins`]), with the vertices nothing else is on; the triangles left keep
//!   the soup's order, and the manifold check reads them alone. A soup of nothing but fins is a
//!   mesh with no triangles.
//! - **How.** Corners at the same point are grouped by one sort (a soup repeats each vertex
//!   once per triangle round it); within a distance, the distinct points go into
//!   `scx_algo`'s box tree as point boxes, its self-join gives the pairs whose boxes lie
//!   within the distance on every axis, and each is kept when its rounded squared distance
//!   is at most the distance's square.
//! - **Cost.** `O(n log n)` for `n` corners; within a distance, plus the box tree's
//!   self-join over the distinct points, a handful of pairs per point unless the points
//!   crowd closer than the distance.

use scx_algo::box_tree::BoxTree;
use scx_brep::Document;
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector3d::Point3;

use crate::error::{Corner, MeshError, MeshRefusal};
use crate::fins::fins;
use crate::mesh::{TriMesh, TriangleId, VertexId};

/// Which corners a weld joins.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Weld {
    /// Corners at the same point, exactly (the default).
    #[default]
    Exact,
    /// Corners within this distance of each other, transitively: a request, at least the
    /// document's resolution.
    Within(Length),
}

/// The mesh of `soup`, its corners joined as `how` says and its fins taken out
/// ([`TriMesh::fins`]; see the module), and checked manifold (see [`TriMesh`]). Deterministic: the same soup gives the same mesh, bit for
/// bit; a reordered soup gives the same vertex classes.
///
/// # Errors
///
/// [`MeshError::Refused`]: [`MeshRefusal::WeldBelowResolution`] for a [`Weld::Within`]
/// distance below `doc`'s resolution; [`MeshRefusal::TooLarge`] for more than `u32::MAX`
/// corners; [`MeshRefusal::NotFinite`]; [`MeshRefusal::ClusterTooWide`];
/// [`MeshRefusal::Collapsed`] for a triangle two of whose corners join; and the manifold
/// check's [`MeshRefusal::NonManifoldEdge`], [`MeshRefusal::Winding`] and
/// [`MeshRefusal::NonManifoldVertex`], a triangle named by its index in `soup` and a vertex by
/// its number before the fins go. An open mesh is accepted; [`TriMesh::check_closed`]
/// tells it.
pub fn weld(soup: &[[Point3; 3]], how: Weld, doc: &Document) -> Result<TriMesh, MeshError> {
    weld_at(soup, Length::ZERO, how, *doc)
}

/// [`weld`] of a soup whose coordinates carry `accuracy` (see [`TriMesh::accuracy`]):
/// a vertex takes one of its corners' points exactly, so the mesh carries it too.
pub(crate) fn weld_at(
    soup: &[[Point3; 3]],
    accuracy: Length,
    how: Weld,
    doc: Document,
) -> Result<TriMesh, MeshError> {
    let (positions, triangles) = indexed(soup, how, doc)?;
    let gone = fins(&triangles);
    TriMesh::of_soup(positions, triangles, gone, accuracy)
}

/// The vertices and triangles [`weld`] finds, before the fins go and the manifold check: the work of `weld`
/// that [`weld_without_repeats`](crate::weld_without_repeats) shares.
pub(crate) fn indexed(
    soup: &[[Point3; 3]],
    how: Weld,
    doc: Document,
) -> Result<(Vec<Point3>, Vec<[VertexId; 3]>), MeshError> {
    let within = match how {
        Weld::Exact => None,
        Weld::Within(d) => {
            let d = d.mm();
            if !(d.is_finite() && d >= doc.resolution().zone().mm()) {
                return Err(MeshError::Refused(MeshRefusal::WeldBelowResolution));
            }
            Some(d)
        }
    };
    let too_large = || {
        MeshError::Refused(MeshRefusal::TooLarge {
            triangles: soup.len(),
        })
    };
    let n =
        u32::try_from(soup.len().checked_mul(3).ok_or_else(too_large)?).map_err(|_| too_large())?;
    let corner = |i: u32| Corner {
        triangle: TriangleId(i / 3),
        corner: (i % 3) as u8,
    };
    // The corners by their exact point (a negative zero read as zero), then by index.
    let mut by_point: Vec<([u64; 3], u32)> = Vec::with_capacity(n as usize);
    for (i, p) in (0_u32..).zip(soup.iter().flatten()) {
        if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
            return Err(MeshError::Refused(MeshRefusal::NotFinite { at: corner(i) }));
        }
        by_point.push(([p.x + 0.0, p.y + 0.0, p.z + 0.0].map(f64::to_bits), i));
    }
    by_point.sort_unstable();
    // The distinct points ("sites"): each its first corner; each corner its site.
    let mut site_of = vec![0_u32; n as usize];
    let mut first: Vec<u32> = Vec::new();
    let mut points: Vec<Point3> = Vec::new();
    for group in by_point.chunk_by(|x, y| x.0 == y.0) {
        let Some(&(bits, lead)) = group.first() else {
            continue;
        };
        let site = first.len() as u32;
        first.push(lead);
        let [x, y, z] = bits.map(f64::from_bits);
        points.push(Point3 { x, y, z });
        for &(_, i) in group {
            if let Some(s) = site_of.get_mut(i as usize) {
                *s = site;
            }
        }
    }
    drop(by_point);
    let roots = match within {
        Some(d) => join(&points, d),
        None => (0..points.len() as u32).collect(),
    };
    // Each class's first corner: the lowest of its sites' first corners.
    let mut lead_of_root = vec![u32::MAX; points.len()];
    for (&root, &lead) in roots.iter().zip(&first) {
        if let Some(slot) = lead_of_root.get_mut(root as usize) {
            *slot = (*slot).min(lead);
        }
    }
    // The classes numbered by their first corner.
    let mut order: Vec<(u32, u32)> = (0_u32..)
        .zip(&lead_of_root)
        .filter(|&(_, &lead)| lead != u32::MAX)
        .map(|(root, &lead)| (lead, root))
        .collect();
    order.sort_unstable();
    let mut vertex_of_root = vec![0_u32; points.len()];
    let mut positions = Vec::with_capacity(order.len());
    for (v, &(lead, root)) in (0_u32..).zip(&order) {
        if let Some(slot) = vertex_of_root.get_mut(root as usize) {
            *slot = v;
        }
        let site = site_of.get(lead as usize).copied().unwrap_or(0);
        if let Some(&p) = points.get(site as usize) {
            positions.push(p);
        }
    }
    if let Some(d) = within {
        wide(&points, &roots, &vertex_of_root, d)?;
    }
    let vertex = |i: u32| -> VertexId {
        let site = site_of.get(i as usize).copied().unwrap_or(0);
        let root = roots.get(site as usize).copied().unwrap_or(0);
        VertexId(vertex_of_root.get(root as usize).copied().unwrap_or(0))
    };
    let mut triangles: Vec<[VertexId; 3]> = Vec::with_capacity(soup.len());
    for t in 0..n / 3 {
        let tri = [vertex(3 * t), vertex(3 * t + 1), vertex(3 * t + 2)];
        if tri[0] == tri[1] || tri[1] == tri[2] || tri[2] == tri[0] {
            return Err(MeshError::Refused(MeshRefusal::Collapsed {
                triangle: TriangleId(t),
            }));
        }
        triangles.push(tri);
    }
    Ok((positions, triangles))
}

/// The class root of each point: points within `d` of each other joined, transitively.
fn join(points: &[Point3], d: f64) -> Vec<u32> {
    let mut parent: Vec<u32> = (0..points.len() as u32).collect();
    // Every point is finite (the weld refused any other), so every box exists.
    let Some(boxes) = points
        .iter()
        .map(|&p| Extent3d::from_point(p))
        .collect::<Option<Vec<_>>>()
    else {
        return parent;
    };
    for (a, b) in BoxTree::new(&boxes).self_pairs(d) {
        if let (Some(p), Some(q)) = (points.get(a), points.get(b))
            && near(*p, *q, d)
        {
            union(&mut parent, a as u32, b as u32);
        }
    }
    (0..points.len() as u32)
        .map(|s| find(&mut parent, s))
        .collect()
}

/// Whether `p` and `q` lie within `d`: their rounded squared distance at most `d * d`
/// (symmetric, so the classes do not depend on which comes first).
fn near(p: Point3, q: Point3, d: f64) -> bool {
    let (dx, dy, dz) = (p.x - q.x, p.y - q.y, p.z - q.z);
    dx * dx + dy * dy + dz * dz <= d * d
}

/// [`MeshRefusal::ClusterTooWide`] for the lowest vertex whose class's diameter exceeds
/// `2 d`.
///
/// A class within a box of diagonal at most `2 d` passes; one with a box side above `2 d`
/// fails; otherwise (the class within `2 d` on each axis, so small unless the points crowd)
/// every pair is measured.
fn wide(points: &[Point3], roots: &[u32], vertex_of_root: &[u32], d: f64) -> Result<(), MeshError> {
    let mut sites: Vec<(u32, u32)> = (0_u32..).zip(roots).map(|(s, &r)| (r, s)).collect();
    sites.sort_unstable();
    let mut worst: Option<u32> = None;
    for class in sites.chunk_by(|x, y| x.0 == y.0) {
        let members: Vec<Point3> = class
            .iter()
            .filter_map(|&(_, s)| points.get(s as usize).copied())
            .collect();
        if too_wide(&members, 2.0 * d) {
            let root = class.first().map_or(0, |c| c.0);
            let v = vertex_of_root.get(root as usize).copied().unwrap_or(0);
            worst = Some(worst.map_or(v, |w| w.min(v)));
        }
    }
    match worst {
        None => Ok(()),
        Some(v) => Err(MeshError::Refused(MeshRefusal::ClusterTooWide {
            vertex: VertexId(v),
        })),
    }
}

/// Whether two of `members` lie farther apart than `w`.
fn too_wide(members: &[Point3], w: f64) -> bool {
    let Some((&p0, rest)) = members.split_first() else {
        return false;
    };
    if rest.is_empty() {
        return false;
    }
    let (mut lo, mut hi) = (p0, p0);
    for q in rest {
        lo = Point3 {
            x: lo.x.min(q.x),
            y: lo.y.min(q.y),
            z: lo.z.min(q.z),
        };
        hi = Point3 {
            x: hi.x.max(q.x),
            y: hi.y.max(q.y),
            z: hi.z.max(q.z),
        };
    }
    let (sx, sy, sz) = (hi.x - lo.x, hi.y - lo.y, hi.z - lo.z);
    if sx * sx + sy * sy + sz * sz <= w * w {
        return false;
    }
    if sx > w || sy > w || sz > w {
        return true;
    }
    members
        .iter()
        .enumerate()
        .any(|(i, &p)| members.iter().skip(i + 1).any(|&q| !near(p, q, w)))
}

fn find(parent: &mut [u32], mut s: u32) -> u32 {
    let mut root = s;
    while let Some(&p) = parent.get(root as usize) {
        if p == root {
            break;
        }
        root = p;
    }
    while let Some(slot) = parent.get_mut(s as usize) {
        if *slot == root {
            break;
        }
        let next = *slot;
        *slot = root;
        s = next;
    }
    root
}

/// Joins the classes of `a` and `b`, the lower root kept.
fn union(parent: &mut [u32], a: u32, b: u32) {
    let (ra, rb) = (find(parent, a), find(parent, b));
    let (lo, hi) = (ra.min(rb), ra.max(rb));
    if let Some(slot) = parent.get_mut(hi as usize) {
        *slot = lo;
    }
}
