// Written for solidcorex. Apache-2.0.
//! Deterministic flat-BVH construction and conservative cell-to-site distance bounds.
//!
//! All distance bounds are mathematically conservative (1-Lipschitz or exact box
//! projections) and outward-inflated for both `f32` storage rounding and chord margins
//! (ADR-01), ensuring the broadphase oracle never drops a true contact candidate.

use scx_num::{
    budget::{Budget, Stop},
    extent3d::Extent3d,
    interval::Ivl,
    vector3d::{Point3, Vec3},
};

use super::oracle::SpatialError;
use super::types::{
    AnalyticKind, BVH_LEAF_MASK, FlatAnalyticSite, FlatBvhNode, FlatProxyTri, f32_ulp_margin,
    f64_to_f32_down, f64_to_f32_up,
};
use crate::geom::triangle;

/// Maximum triangles stored in a single flat-BVH leaf node.
const LEAF_MAX_TRIS: usize = 4;

/// Build a contiguous flat BVH over `tris`, reordering `tris` in place so each leaf
/// references a contiguous slice, charging `budget` for every triangle and node processed
/// and polling `stop` throughout.
///
/// The build is completely deterministic: longest-axis median splits break ties by
/// centroid coordinate (`f64::total_cmp`), then `(site_id, entity_raw, original_index)`.
///
/// # Errors
///
/// Returns [`SpatialError::Exhausted`] if `budget` runs out or [`SpatialError::Stopped`] if
/// `stop` is triggered during construction.
pub fn build_flat_bvh(
    tris: &mut [FlatProxyTri],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FlatBvhNode>, SpatialError> {
    stop.check()?;
    if tris.is_empty() {
        return Ok(Vec::new());
    }
    let n = tris.len();
    let n_u64 = u64::try_from(n).unwrap_or(u64::MAX);
    budget.charge(n_u64)?;

    let mut entries: Vec<TriBuildItem> = Vec::with_capacity(n);
    for (orig_idx, tri) in tris.iter().enumerate() {
        if orig_idx.trailing_zeros() >= 6 {
            stop.check()?;
        }
        let (lo, hi) = tri.inflated_bounds();
        let cx = 0.5 * (f64::from(lo[0]) + f64::from(hi[0]));
        let cy = 0.5 * (f64::from(lo[1]) + f64::from(hi[1]));
        let cz = 0.5 * (f64::from(lo[2]) + f64::from(hi[2]));
        entries.push(TriBuildItem {
            lo,
            hi,
            centroid: [cx, cy, cz],
            site_id: tri.site_id,
            entity_raw: tri.entity_raw,
            orig_idx,
        });
    }

    let mut nodes: Vec<FlatBvhNode> = Vec::with_capacity(n.saturating_mul(2));
    // Iterative stack-driven build (zero deep recursion).
    // Reserve root node at index 0.
    nodes.push(FlatBvhNode {
        min: [0.0; 3],
        left_or_first: 0,
        max: [0.0; 3],
        count_or_right: 0,
    });

    let mut stack: Vec<(usize, usize, usize)> = vec![(0, 0, n)];
    while let Some((node_idx, start, end)) = stack.pop() {
        stop.check()?;
        let count = end.saturating_sub(start);
        budget.charge(u64::try_from(count.max(1)).unwrap_or(u64::MAX))?;

        let Some(slice) = entries.get_mut(start..end) else {
            continue;
        };
        let (bmin, bmax) = union_bounds(slice);
        if count <= LEAF_MAX_TRIS {
            if let Some(node) = nodes.get_mut(node_idx) {
                let first_u32 = u32::try_from(start).unwrap_or(u32::MAX);
                let count_u32 = u32::try_from(count).unwrap_or(0) & !BVH_LEAF_MASK;
                *node = FlatBvhNode {
                    min: bmin,
                    left_or_first: first_u32,
                    max: bmax,
                    count_or_right: BVH_LEAF_MASK | count_u32,
                };
            }
            continue;
        }

        // Choose longest centroid extent axis (ties: X, then Y, then Z).
        let (cmin, cmax) = centroid_bounds(slice);
        let ex = cmax[0] - cmin[0];
        let ey = cmax[1] - cmin[1];
        let ez = cmax[2] - cmin[2];
        let axis = if ey > ex && ey >= ez {
            1
        } else if ez > ex && ez > ey {
            2
        } else {
            0
        };

        slice.sort_by(|a, b| {
            let ca = a.centroid.get(axis).copied().unwrap_or(0.0);
            let cb = b.centroid.get(axis).copied().unwrap_or(0.0);
            ca.total_cmp(&cb)
                .then_with(|| a.site_id.cmp(&b.site_id))
                .then_with(|| a.entity_raw.cmp(&b.entity_raw))
                .then_with(|| a.orig_idx.cmp(&b.orig_idx))
        });

        let mid = start + count / 2;
        let left_idx = nodes.len();
        let right_idx = left_idx + 1;
        nodes.push(FlatBvhNode {
            min: [0.0; 3],
            left_or_first: 0,
            max: [0.0; 3],
            count_or_right: 0,
        });
        nodes.push(FlatBvhNode {
            min: [0.0; 3],
            left_or_first: 0,
            max: [0.0; 3],
            count_or_right: 0,
        });

        if let Some(node) = nodes.get_mut(node_idx) {
            *node = FlatBvhNode {
                min: bmin,
                left_or_first: u32::try_from(left_idx).unwrap_or(u32::MAX),
                max: bmax,
                count_or_right: u32::try_from(right_idx).unwrap_or(u32::MAX),
            };
        }
        // Push right then left so left is popped first.
        stack.push((right_idx, mid, end));
        stack.push((left_idx, start, mid));
    }

    stop.check()?;
    budget.charge(n_u64)?;

    // Reorder `tris` into leaf order deterministically.
    let reordered: Vec<FlatProxyTri> = entries
        .iter()
        .filter_map(|item| tris.get(item.orig_idx).copied())
        .collect();
    if reordered.len() == tris.len() {
        tris.copy_from_slice(&reordered);
    }

    Ok(nodes)
}

struct TriBuildItem {
    lo: [f32; 3],
    hi: [f32; 3],
    centroid: [f64; 3],
    site_id: u32,
    entity_raw: u32,
    orig_idx: usize,
}

fn union_bounds(items: &[TriBuildItem]) -> ([f32; 3], [f32; 3]) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for item in items {
        for axis in 0..3 {
            let a = f64::from(item.lo.get(axis).copied().unwrap_or(0.0));
            let b = f64::from(item.hi.get(axis).copied().unwrap_or(0.0));
            if let Some(dst) = lo.get_mut(axis)
                && a < *dst
            {
                *dst = a;
            }
            if let Some(dst) = hi.get_mut(axis)
                && b > *dst
            {
                *dst = b;
            }
        }
    }
    (
        [
            f64_to_f32_down(lo[0]),
            f64_to_f32_down(lo[1]),
            f64_to_f32_down(lo[2]),
        ],
        [
            f64_to_f32_up(hi[0]),
            f64_to_f32_up(hi[1]),
            f64_to_f32_up(hi[2]),
        ],
    )
}

fn centroid_bounds(items: &[TriBuildItem]) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for item in items {
        for axis in 0..3 {
            let c = item.centroid.get(axis).copied().unwrap_or(0.0);
            if let Some(dst) = lo.get_mut(axis)
                && c < *dst
            {
                *dst = c;
            }
            if let Some(dst) = hi.get_mut(axis)
                && c > *dst
            {
                *dst = c;
            }
        }
    }
    (lo, hi)
}

/// Conservative unsigned Euclidean distance interval `[d_min, d_max]` from an octree
/// `cell` to an analytic primitive or 1D edge site.
///
/// The interval is outward-inflated by `f32_ulp_margin` and `site.c[0]` (any extra
/// caller margin) so `f32` parameter storage never drops a true candidate.
#[must_use]
pub fn cell_to_analytic_distance(cell: &Extent3d, site: &FlatAnalyticSite) -> Ivl {
    let Some(kind) = site.analytic_kind() else {
        return Ivl::new(0.0, f64::INFINITY);
    };
    let center = cell_center(cell);
    let half = cell_half_extents(cell);
    let half_diag = (half.x * half.x + half.y * half.y + half.z * half.z).sqrt();
    let extra_margin = f64::from(site.c[0].max(0.0));
    let coord_scale = center
        .x
        .abs()
        .max(center.y.abs())
        .max(center.z.abs())
        .max(f64::from(site.a[0]).abs())
        .max(f64::from(site.a[1]).abs())
        .max(f64::from(site.a[2]).abs())
        .max(1.0);
    let eps = f32_ulp_margin(coord_scale) + extra_margin;

    match kind {
        AnalyticKind::Plane => {
            let o = Point3::new(
                f64::from(site.a[0]),
                f64::from(site.a[1]),
                f64::from(site.a[2]),
            );
            let n = Vec3::new(
                f64::from(site.b[0]),
                f64::from(site.b[1]),
                f64::from(site.b[2]),
            );
            let n_len = n.length();
            if !n_len.is_finite() || n_len <= 1.0e-12 {
                return Ivl::new(0.0, f64::INFINITY);
            }
            let inv = 1.0 / n_len;
            let un = Vec3::new(n.x * inv, n.y * inv, n.z * inv);
            let signed_c = (center - o).dot(un);
            let radius = un.x.abs() * half.x + un.y.abs() * half.y + un.z.abs() * half.z;
            let s_lo = signed_c - radius - eps;
            let s_hi = signed_c + radius + eps;
            signed_to_unsigned_interval(s_lo, s_hi)
        }
        AnalyticKind::Sphere => {
            let sc = Point3::new(
                f64::from(site.a[0]),
                f64::from(site.a[1]),
                f64::from(site.a[2]),
            );
            let r = f64::from(site.a[3]).abs();
            let (dist_lo, dist_hi) = box_to_point_distance_interval(cell, sc);
            let s_lo = dist_lo - r - eps;
            let s_hi = dist_hi - r + eps;
            signed_to_unsigned_interval(s_lo, s_hi)
        }
        AnalyticKind::Cylinder => {
            let o = Point3::new(
                f64::from(site.a[0]),
                f64::from(site.a[1]),
                f64::from(site.a[2]),
            );
            let r = f64::from(site.a[3]).abs();
            let ax = Vec3::new(
                f64::from(site.b[0]),
                f64::from(site.b[1]),
                f64::from(site.b[2]),
            );
            let ax_len = ax.length();
            if !ax_len.is_finite() || ax_len <= 1.0e-12 {
                return Ivl::new(0.0, f64::INFINITY);
            }
            let inv = 1.0 / ax_len;
            let u = Vec3::new(ax.x * inv, ax.y * inv, ax.z * inv);
            let v = center - o;
            let axial = v.dot(u);
            let radial_vec = Vec3::new(v.x - axial * u.x, v.y - axial * u.y, v.z - axial * u.z);
            let d_center = (radial_vec.length() - r).abs();
            lipschitz_box_interval(d_center, half_diag, eps)
        }
        AnalyticKind::Cone => {
            let apex = Point3::new(
                f64::from(site.a[0]),
                f64::from(site.a[1]),
                f64::from(site.a[2]),
            );
            let sin_a = f64::from(site.a[3]);
            let cos_a = f64::from(site.b[3]);
            let ax = Vec3::new(
                f64::from(site.b[0]),
                f64::from(site.b[1]),
                f64::from(site.b[2]),
            );
            let ax_len = ax.length();
            if !ax_len.is_finite() || ax_len <= 1.0e-12 {
                return Ivl::new(0.0, f64::INFINITY);
            }
            let inv = 1.0 / ax_len;
            let u = Vec3::new(ax.x * inv, ax.y * inv, ax.z * inv);
            let v = center - apex;
            let h = v.dot(u);
            let radial_vec = Vec3::new(v.x - h * u.x, v.y - h * u.y, v.z - h * u.z);
            let rho = radial_vec.length();
            // Distance to the single-nappe cone along +u:
            // project (rho, h) onto the ray (sin_a, cos_a) * t, t >= 0.
            let proj = rho * sin_a + h * cos_a;
            let d_center = if proj <= 0.0 {
                (rho * rho + h * h).sqrt()
            } else {
                (rho * cos_a - h * sin_a).abs()
            };
            lipschitz_box_interval(d_center, half_diag, eps)
        }
        AnalyticKind::Torus => {
            let tc = Point3::new(
                f64::from(site.a[0]),
                f64::from(site.a[1]),
                f64::from(site.a[2]),
            );
            let major_r = f64::from(site.a[3]).abs();
            let minor_r = f64::from(site.b[3]).abs();
            let ax = Vec3::new(
                f64::from(site.b[0]),
                f64::from(site.b[1]),
                f64::from(site.b[2]),
            );
            let ax_len = ax.length();
            if !ax_len.is_finite() || ax_len <= 1.0e-12 {
                return Ivl::new(0.0, f64::INFINITY);
            }
            let inv = 1.0 / ax_len;
            let u = Vec3::new(ax.x * inv, ax.y * inv, ax.z * inv);
            let v = center - tc;
            let z = v.dot(u);
            let radial_vec = Vec3::new(v.x - z * u.x, v.y - z * u.y, v.z - z * u.z);
            let rho = radial_vec.length();
            let dr = rho - major_r;
            let d_center = ((dr * dr + z * z).sqrt() - minor_r).abs();
            lipschitz_box_interval(d_center, half_diag, eps)
        }
        AnalyticKind::LineSeg => {
            let p0 = Point3::new(
                f64::from(site.a[0]),
                f64::from(site.a[1]),
                f64::from(site.a[2]),
            );
            let p1 = Point3::new(
                f64::from(site.b[0]),
                f64::from(site.b[1]),
                f64::from(site.b[2]),
            );
            let seg = triangle::segment_distance(center, p0, p1);
            let lo = (seg.lo - half_diag - eps).max(0.0);
            let hi = seg.hi + half_diag + eps;
            Ivl::new(lo, hi)
        }
        AnalyticKind::ArcSeg => {
            // Distance to the full supporting circle (a conservative lower bound for any arc
            // on that circle, and exact for a closed rim circle).
            let ac = Point3::new(
                f64::from(site.a[0]),
                f64::from(site.a[1]),
                f64::from(site.a[2]),
            );
            let r = f64::from(site.a[3]).abs();
            let ax = Vec3::new(
                f64::from(site.b[0]),
                f64::from(site.b[1]),
                f64::from(site.b[2]),
            );
            let ax_len = ax.length();
            if !ax_len.is_finite() || ax_len <= 1.0e-12 {
                return Ivl::new(0.0, f64::INFINITY);
            }
            let inv = 1.0 / ax_len;
            let u = Vec3::new(ax.x * inv, ax.y * inv, ax.z * inv);
            let v = center - ac;
            let z = v.dot(u);
            let radial_vec = Vec3::new(v.x - z * u.x, v.y - z * u.y, v.z - z * u.z);
            let rho = radial_vec.length();
            let dr = rho - r;
            let d_center = (dr * dr + z * z).sqrt();
            lipschitz_box_interval(d_center, half_diag, eps)
        }
    }
}

/// Traverse the flat BVH to accumulate tight conservative distance intervals per site
/// for all proxy triangles within `max_reach` of `cell`.
///
/// Updates `site_bounds[site_id]` by taking the minimum distance interval across all
/// triangles belonging to `site_id` (since distance to a union of triangles is the
/// minimum of the distances). Returns the exact number of BVH nodes and leaf triangles
/// visited so callers can charge `Budget` proportionally to work done.
///
/// # Errors
///
/// Returns [`SpatialError::Stopped`] if `stop` is triggered mid-traversal.
pub fn accumulate_proxy_bvh_distances(
    cell: &Extent3d,
    nodes: &[FlatBvhNode],
    tris: &[FlatProxyTri],
    max_reach: f64,
    site_bounds: &mut [Option<Ivl>],
    stop: &Stop,
) -> Result<u64, SpatialError> {
    accumulate_proxy_bvh_distances_capped(cell, nodes, tris, max_reach, site_bounds, stop, None)
}

/// Internal variant of [`accumulate_proxy_bvh_distances`] that polls a shared atomic work counter
/// against `limit` so small budgets terminate mid-traversal instead of scanning an entire level.
pub(crate) fn accumulate_proxy_bvh_distances_capped(
    cell: &Extent3d,
    nodes: &[FlatBvhNode],
    tris: &[FlatProxyTri],
    max_reach: f64,
    site_bounds: &mut [Option<Ivl>],
    stop: &Stop,
    budget_cap: Option<(&core::sync::atomic::AtomicU64, u64)>,
) -> Result<u64, SpatialError> {
    use core::sync::atomic::Ordering;

    if nodes.is_empty() || tris.is_empty() {
        return Ok(0);
    }
    let center = cell_center(cell);
    let half = cell_half_extents(cell);
    let half_diag = (half.x * half.x + half.y * half.y + half.z * half.z).sqrt();
    let coord_scale = center
        .x
        .abs()
        .max(center.y.abs())
        .max(center.z.abs())
        .max(1.0);
    let ulp = f32_ulp_margin(coord_scale);

    let mut visited: u64 = 0;
    let mut pending: u64 = 0;
    let mut stack: Vec<usize> = Vec::with_capacity(64);
    stack.push(0);

    while let Some(node_idx) = stack.pop() {
        stop.check()?;
        visited = visited.saturating_add(1);
        pending = pending.saturating_add(1);
        if pending >= 8
            && let Some((counter, limit)) = budget_cap
        {
            let prev = counter.fetch_add(pending, Ordering::Relaxed);
            pending = 0;
            if prev >= limit {
                return Err(SpatialError::Exhausted(scx_num::budget::Exhausted {
                    limit,
                }));
            }
        }
        let Some(node) = nodes.get(node_idx) else {
            continue;
        };
        let node_min_dist = box_to_box_min_distance(cell, node.min, node.max);
        if node_min_dist > max_reach {
            continue;
        }
        if let Some((first, count)) = node.leaf_range() {
            let start = usize::try_from(first).unwrap_or(tris.len());
            let end = start.saturating_add(usize::try_from(count).unwrap_or(0));
            let Some(leaf_tris) = tris.get(start..end) else {
                continue;
            };
            for tri in leaf_tris {
                visited = visited.saturating_add(1);
                pending = pending.saturating_add(1);
                if pending >= 8
                    && let Some((counter, limit)) = budget_cap
                {
                    let prev = counter.fetch_add(pending, Ordering::Relaxed);
                    pending = 0;
                    if prev >= limit {
                        return Err(SpatialError::Exhausted(scx_num::budget::Exhausted {
                            limit,
                        }));
                    }
                }
                let p0 = Point3::new(
                    f64::from(tri.v0[0]),
                    f64::from(tri.v0[1]),
                    f64::from(tri.v0[2]),
                );
                let p1 = Point3::new(
                    f64::from(tri.v1[0]),
                    f64::from(tri.v1[1]),
                    f64::from(tri.v1[2]),
                );
                let p2 = Point3::new(
                    f64::from(tri.v2[0]),
                    f64::from(tri.v2[1]),
                    f64::from(tri.v2[2]),
                );
                let td = triangle::distance(center, [p0, p1, p2]).bounds;
                let margin = f64::from(tri.chord_margin.max(0.0)) + ulp;
                let lo = (td.lo - half_diag - margin).max(0.0);
                let hi = td.hi + half_diag + margin;
                let ivl = Ivl::new(lo, hi);
                if let Ok(sid) = usize::try_from(tri.site_id)
                    && let Some(slot) = site_bounds.get_mut(sid)
                {
                    *slot = Some(match *slot {
                        Some(prev) => Ivl::new(prev.lo.min(ivl.lo), prev.hi.min(ivl.hi)),
                        None => ivl,
                    });
                }
            }
        } else if let Some((l, r)) = node.children() {
            if let Ok(ri) = usize::try_from(r) {
                stack.push(ri);
            }
            if let Ok(li) = usize::try_from(l) {
                stack.push(li);
            }
        }
    }
    if pending > 0
        && let Some((counter, limit)) = budget_cap
        && counter.fetch_add(pending, Ordering::Relaxed) >= limit
    {
        return Err(SpatialError::Exhausted(scx_num::budget::Exhausted {
            limit,
        }));
    }
    Ok(visited)
}

/// Minimum Euclidean distance between an `Extent3d` cell and an `f32` AABB `(bmin, bmax)`.
#[must_use]
pub fn box_to_box_min_distance(cell: &Extent3d, bmin: [f32; 3], bmax: [f32; 3]) -> f64 {
    let clo = cell.min();
    let chi = cell.max();
    let dx = axis_gap(clo.x, chi.x, f64::from(bmin[0]), f64::from(bmax[0]));
    let dy = axis_gap(clo.y, chi.y, f64::from(bmin[1]), f64::from(bmax[1]));
    let dz = axis_gap(clo.z, chi.z, f64::from(bmin[2]), f64::from(bmax[2]));
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Whether `cell` overlaps `[b[0]..=b[3]] × [b[1]..=b[4]] × [b[2]..=b[5]]` inflated by `margin`.
#[must_use]
pub fn cell_overlaps_inflated_box(cell: &Extent3d, b: [f32; 6], margin: f64) -> bool {
    let clo = cell.min();
    let chi = cell.max();
    let m = margin.max(0.0);
    clo.x <= f64::from(b[3]) + m
        && chi.x >= f64::from(b[0]) - m
        && clo.y <= f64::from(b[4]) + m
        && chi.y >= f64::from(b[1]) - m
        && clo.z <= f64::from(b[5]) + m
        && chi.z >= f64::from(b[2]) - m
}

fn axis_gap(a_lo: f64, a_hi: f64, b_lo: f64, b_hi: f64) -> f64 {
    if a_hi < b_lo {
        b_lo - a_hi
    } else if b_hi < a_lo {
        a_lo - b_hi
    } else {
        0.0
    }
}

fn cell_center(cell: &Extent3d) -> Point3 {
    let lo = cell.min();
    let hi = cell.max();
    Point3::new(
        0.5 * (lo.x + hi.x),
        0.5 * (lo.y + hi.y),
        0.5 * (lo.z + hi.z),
    )
}

fn cell_half_extents(cell: &Extent3d) -> Vec3 {
    let lo = cell.min();
    let hi = cell.max();
    Vec3::new(
        0.5 * (hi.x - lo.x).abs(),
        0.5 * (hi.y - lo.y).abs(),
        0.5 * (hi.z - lo.z).abs(),
    )
}

fn signed_to_unsigned_interval(s_lo: f64, s_hi: f64) -> Ivl {
    if s_lo <= 0.0 && s_hi >= 0.0 {
        Ivl::new(0.0, s_lo.abs().max(s_hi.abs()))
    } else {
        let a = s_lo.abs();
        let b = s_hi.abs();
        Ivl::new(a.min(b), a.max(b))
    }
}

fn lipschitz_box_interval(d_center: f64, half_diag: f64, eps: f64) -> Ivl {
    if !d_center.is_finite() {
        return Ivl::new(0.0, f64::INFINITY);
    }
    let lo = (d_center - half_diag - eps).max(0.0);
    let hi = d_center + half_diag + eps;
    Ivl::new(lo, hi)
}

fn box_to_point_distance_interval(cell: &Extent3d, p: Point3) -> (f64, f64) {
    let lo = cell.min();
    let hi = cell.max();
    let dx_min = axis_gap(lo.x, hi.x, p.x, p.x);
    let dy_min = axis_gap(lo.y, hi.y, p.y, p.y);
    let dz_min = axis_gap(lo.z, hi.z, p.z, p.z);
    let dx_max = (lo.x - p.x).abs().max((hi.x - p.x).abs());
    let dy_max = (lo.y - p.y).abs().max((hi.y - p.y).abs());
    let dz_max = (lo.z - p.z).abs().max((hi.z - p.z).abs());
    (
        (dx_min * dx_min + dy_min * dy_min + dz_min * dz_min).sqrt(),
        (dx_max * dx_max + dy_max * dy_max + dz_max * dz_max).sqrt(),
    )
}
