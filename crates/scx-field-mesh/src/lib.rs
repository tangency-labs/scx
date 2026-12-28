// Written for solidcorex.
//! Conservative octree pruning followed by dual contouring at a common finest
//! depth. Empty regions cost no leaf storage. Active neighbors share integer
//! edge IDs. [`mesh_adaptive`] then contracts dual edges within octree
//! ancestors to vary surface density without introducing transition cracks.
//!
//! Crossing cycles in one leaf have separate vertices. Hidden roots can
//! still change the topology. Inspect `unresolved` before accepting any result.
//! Equal-sign leaves whose bounds include zero and disconnected sign patterns
//! are reported. Additional subcell crossings can still escape detection.
#![forbid(unsafe_code)]
#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod adaptive;
pub mod annular;
pub mod branch;
mod contour;
#[cfg(test)]
mod contour_tests;
pub mod panel;
pub mod sections;
pub mod sheet;
pub use adaptive::{
    AdaptiveMesh, AdaptivePreview, Coarsening, mesh_adaptive, mesh_adaptive_preview,
};
mod audit;
mod bounded;
pub mod embedding;
mod error;
pub mod screw;
mod work;
pub use bounded::{
    BoundedMesh, mesh_adaptive_with_bounds, mesh_with_bounds, mesh_with_bounds_and_budget,
};
use work::Work;
pub use work::{mesh_refined_with_budget, mesh_screened_with_budget, mesh_with_budget};

// At most 30 levels preserve space for the upper grid corner in a u32.
// Binary refinement cycles through three axes, up to 16 turns per axis.
const MAX_OCTREE_DEPTH: u32 = 30;
const MAX_REFINEMENT_DEPTH: usize = 48;
// In real arithmetic the final crossing bracket spans 2^-20 of its edge.
const EDGE_BISECTIONS: usize = 20;
const FIT_ITERATIONS: usize = 32;
const CENTROID_WEIGHT: f64 = 0.00001;
// Stay below 1 / (1 + CENTROID_WEIGHT), the inverse Lipschitz bound
// for the mean tangent-plane gradient plus the centroid penalty.
const FIT_STEP: f64 = 0.95;

use scx_field::{Aabb, Error, Field, Vec3};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug)]
/// Adaptive traversal controls.
pub struct Settings {
    /// Maximum leaf diagonal in model units, not a guaranteed Hausdorff error.
    pub tolerance: f64,
    /// Counts all visited octree nodes, including pruned nodes.
    pub max_cells: usize,
}

#[derive(Default, Debug)]
/// Indexed preview and remaining uncertainty.
pub struct Mesh {
    /// Cell and shared face vertices in field coordinates.
    pub vertices: Vec<Vec3>,
    /// Outward oriented vertex indices.
    pub triangles: Vec<[u32; 3]>,
    /// Cells with potentially hidden surfaces or ambiguous topology.
    pub unresolved: Vec<Aabb>,
    /// Number of cells considered, including pruned cells.
    pub visited_cells: usize,
}

#[derive(Debug)]
/// Traversal or evaluation failure.
pub enum MeshError {
    /// Invalid box, settings, interval or sample.
    InvalidInput,
    /// Coordinate resolution or octree depth limit.
    Precision,
    /// Cell or vertex budget exhausted.
    Budget,
    /// Failed query, exhausted shared work limit or cancellation.
    Field(Error),
    /// A crossing has fewer than four incident cells. Pad the query box or
    /// check whether the field provider incorrectly excluded a crossing.
    IncompleteEdge,
}

type Grid = [u32; 3];
struct Ring {
    hit: Vec3,
    ids: [Option<u32>; 4],
    positive: bool,
}
#[derive(Clone, Copy)]
enum Purpose {
    Preview,
    Distance,
    Screen,
}
struct Builder<'a, 'b> {
    screen: bool,
    work: &'a mut Work<'b>,
    cells: Option<&'a mut Vec<Grid>>,
    field: &'a dyn Field,
    settings: Settings,
    result: Mesh,
    reverse: Option<f64>,
    extra: usize,
    rings: BTreeMap<(Grid, usize), Ring>,
    saddles: Vec<contour::Saddle>,
}

fn norm(p: Vec3) -> f64 {
    let scale = p[0].abs().max(p[1].abs()).max(p[2].abs());
    if scale == 0.0 {
        return 0.0;
    }
    let [x, y, z] = p.map(|a| a / scale);
    scale * (x * x + y * y + z * z).sqrt()
}
fn sub(p: Vec3, q: Vec3) -> Vec3 {
    [p[0] - q[0], p[1] - q[1], p[2] - q[2]]
}
fn mid(p: Vec3, q: Vec3) -> Vec3 {
    [
        p[0].midpoint(q[0]),
        p[1].midpoint(q[1]),
        p[2].midpoint(q[2]),
    ]
}
fn corner(i: usize, b: Aabb) -> Vec3 {
    let mut out = b.min;
    for (k, (a, hi)) in out.iter_mut().zip(b.max).enumerate() {
        if i & (1 << k) != 0 {
            *a = hi;
        }
    }
    out
}

/// Pass bounds with positive clearance around the whole surface.
pub fn mesh(field: &dyn Field, bounds: Aabb, settings: Settings) -> Result<Mesh, MeshError> {
    Ok(extract(
        field,
        bounds,
        settings,
        Purpose::Preview,
        0,
        &mut Work::Legacy,
        None,
    )?
    .0)
}

/// As mesh, with a separate budget of interval queries to disprove
/// hidden surfaces in equal-sign leaves. This changes only uncertainty
/// reporting. Triangle connectivity and visited octree counts stay fixed.
pub fn mesh_refined(
    field: &dyn Field,
    bounds: Aabb,
    settings: Settings,
    queries: usize,
) -> Result<Mesh, MeshError> {
    Ok(extract(
        field,
        bounds,
        settings,
        Purpose::Preview,
        queries,
        &mut Work::Legacy,
        None,
    )?
    .0)
}

fn extract(
    field: &dyn Field,
    bounds: Aabb,
    settings: Settings,
    purpose: Purpose,
    extra: usize,
    work: &mut Work,
    cells: Option<&mut Vec<Grid>>,
) -> Result<(Mesh, Option<f64>), MeshError> {
    work.poll()?;
    let span = sub(bounds.max, bounds.min);
    if !(settings.tolerance.is_finite()
        && settings.tolerance > 0.0
        && span.iter().all(|x| *x > 0.0)
        && norm(span).is_finite())
    {
        return Err(MeshError::InvalidInput);
    }
    let mut depth = 0;
    let mut diagonal = norm(span);
    while diagonal > settings.tolerance {
        if depth == MAX_OCTREE_DEPTH {
            return Err(MeshError::Precision);
        }
        depth += 1;
        diagonal *= 0.5;
    }
    let mut builder = Builder {
        cells,
        work,
        field,
        extra,
        settings,
        result: Mesh::default(),
        screen: matches!(purpose, Purpose::Screen),
        reverse: matches!(purpose, Purpose::Distance).then_some(0.),
        rings: BTreeMap::new(),
        saddles: Vec::new(),
    };
    builder.visit(bounds, [0; 3], depth)?;
    let splits = builder.separate_arcs()?;
    for (key @ (_, axis), ring) in builder.rings {
        builder.work.step()?;
        let [Some(a), Some(b), Some(c), Some(d)] = ring.ids else {
            return Err(MeshError::IncompleteEdge);
        };
        let [a, b, c, d] = order_ring(&builder.result.vertices, [a, b, c, d], axis)?;
        let start = builder.result.triangles.len();
        builder.result.triangles.extend(if ring.positive {
            [[a, b, c], [a, c, d]]
        } else {
            [[a, c, b], [a, d, c]]
        });
        if let Some(arcs) = splits.get(&key) {
            for arc in arcs {
                arc.apply(&mut builder.result.triangles, start)?;
            }
        }
    }
    builder.work.poll()?;
    Ok((builder.result, builder.reverse))
}

// The four cells wind counterclockwise around the primal edge. Their
// fitted vertices can form a concave quad in the perpendicular plane.
// Switch diagonals only when the alternate split alone has two strictly
// positive projected areas. This local test cannot rule out contact with
// another ring, so the independent embedding audit still matters.
fn order_ring(vertices: &[Vec3], ids: [u32; 4], axis: usize) -> Result<[u32; 4], MeshError> {
    use scx_num::{predicates::orient2d, vector2d::Point2};
    let [Some(p), Some(q), Some(r), Some(s)] = ids.map(|id| {
        vertices.get(id as usize).map(|&[x, y, z]| match axis {
            0 => Point2::new(y, z),
            1 => Point2::new(z, x),
            _ => Point2::new(x, y),
        })
    }) else {
        return Err(MeshError::InvalidInput);
    };
    let positive = |a, b, c| orient2d(a, b, c).is_gt();
    if !(positive(p, q, r) && positive(p, r, s)) && positive(p, q, s) && positive(q, r, s) {
        let [a, b, c, d] = ids;
        Ok([b, c, d, a])
    } else {
        Ok(ids)
    }
}

impl Builder<'_, '_> {
    fn visit(&mut self, b: Aabb, cell: Grid, depth: u32) -> Result<(), MeshError> {
        if self.result.visited_cells >= self.settings.max_cells {
            return Err(MeshError::Budget);
        }
        self.work.step()?;
        self.result.visited_cells += 1;
        match self.work.bounds(self.field, b) {
            Ok(range)
                if range.lo.is_nan()
                    || range.hi.is_nan()
                    || range.lo == f64::INFINITY
                    || range.hi == f64::NEG_INFINITY
                    || range.lo > range.hi =>
            {
                return Err(MeshError::InvalidInput);
            }
            Ok(range) if range.lo > 0.0 || range.hi < 0.0 => return Ok(()),
            Ok(_) | Err(Error::Unknown | Error::Unsupported) => (),
            Err(e) => return Err(MeshError::Field(e)),
        }
        if depth == 0 {
            // Rounded midpoints at large offsets can produce uneven leaves.
            if norm(sub(b.max, b.min)) > self.settings.tolerance {
                return Err(MeshError::Precision);
            }
            return self.leaf(b, cell);
        }
        let m = mid(b.min, b.max);
        if m.into_iter()
            .zip(b.min)
            .zip(b.max)
            .any(|((x, a), z)| x <= a || x >= z)
        {
            return Err(MeshError::Precision);
        }
        for c in 0..8 {
            let child = Aabb {
                min: corner(c, Aabb { min: b.min, max: m }),
                max: corner(c, Aabb { min: m, max: b.max }),
            };
            let mut next = cell;
            for (k, x) in next.iter_mut().enumerate() {
                *x = 2 * *x + u32::from(c & (1 << k) != 0);
            }
            self.visit(child, next, depth - 1)?;
        }
        Ok(())
    }

    fn inside(&mut self, p: Vec3) -> Result<bool, MeshError> {
        let d = self.work.sample(self.field, p).map_err(MeshError::Field)?;
        if !d.is_finite() {
            return Err(MeshError::InvalidInput);
        }
        Ok(d < 0.0)
    }

    // Cover a leaf by smaller closed boxes. Only discard it if *every*
    // enclosure proves the original sign. This cannot erase a hidden sheet.
    fn excludes(&mut self, b: Aabb, inside: bool, depth: usize) -> Result<bool, MeshError> {
        if self.extra == 0 || depth == MAX_REFINEMENT_DEPTH {
            return Ok(false);
        }
        let i = depth % 3;
        let mut left = b;
        let mut right = b;
        let lo = *b.min.get(i).ok_or(MeshError::InvalidInput)?;
        let hi = *b.max.get(i).ok_or(MeshError::InvalidInput)?;
        let m = lo.midpoint(hi);
        if m <= lo || m >= hi {
            return Ok(false);
        }
        *left.max.get_mut(i).ok_or(MeshError::InvalidInput)? = m;
        *right.min.get_mut(i).ok_or(MeshError::InvalidInput)? = m;
        for part in [left, right] {
            if self.extra == 0 {
                return Ok(false);
            }
            self.work.step()?;
            self.extra -= 1;
            match self.work.bounds(self.field, part) {
                Ok(r)
                    if r.lo.is_nan()
                        || r.hi.is_nan()
                        || r.lo > r.hi
                        || r.lo == f64::INFINITY
                        || r.hi == f64::NEG_INFINITY =>
                {
                    return Err(MeshError::InvalidInput);
                }
                Ok(r) if (inside && r.hi < 0.) || (!inside && r.lo > 0.) => (),
                Ok(_) => {
                    if !self.excludes(part, inside, depth + 1)? {
                        return Ok(false);
                    }
                }
                Err(Error::Unknown | Error::Unsupported) => return Ok(false),
                Err(e) => return Err(MeshError::Field(e)),
            }
        }
        Ok(true)
    }

    fn crossing(&mut self, mut a: Vec3, mut z: Vec3, negative: bool) -> Result<Vec3, MeshError> {
        for _ in 0..EDGE_BISECTIONS {
            self.work.step()?;
            let m = mid(a, z);
            if self.inside(m)? == negative {
                a = m;
            } else {
                z = m;
            }
        }
        Ok(mid(a, z))
    }

    fn leaf(&mut self, b: Aabb, cell: Grid) -> Result<(), MeshError> {
        let mut signs = [false; 8];
        for (i, s) in signs.iter_mut().enumerate() {
            *s = self.inside(corner(i, b))?;
        }
        if signs.iter().all(|s| *s == signs[0]) {
            if !self.excludes(b, signs[0], 0)? {
                self.result.unresolved.push(b);
            }
            return Ok(());
        }
        let ambiguous = disconnected(signs, true) || disconnected(signs, false);
        if ambiguous || (self.screen && !self.work.regular(self.field, b, signs)?) {
            self.result.unresolved.push(b);
        }
        // A face with alternating signs or two separate cycles requires
        // disconnected corners of at least one sign. Keep the common path cheap.
        let cycles = if ambiguous {
            self.cycles(b, cell, signs)?
        } else {
            contour::Cycles::default()
        };
        let base = self.result.vertices.len();
        let mut groups: [Vec<Vec3>; 4] = std::array::from_fn(|_| Vec::new());
        // Reserve the common single fit once. Further cycles are rare.
        groups[0].reserve(12);
        for axis in 0..3 {
            let u = (axis + 1) % 3;
            let v = (axis + 2) % 3;
            // Cells around a primal edge ordered counterclockwise about +axis.
            for (slot, (i, j)) in [(0, 0), (1, 0), (1, 1), (0, 1)].into_iter().enumerate() {
                let low = (i << u) | (j << v);
                let high = low | (1 << axis);
                let positive = *signs.get(low).ok_or(MeshError::InvalidInput)?;
                if positive == *signs.get(high).ok_or(MeshError::InvalidInput)? {
                    continue;
                }
                let mut key = cell;
                *key.get_mut(u).ok_or(MeshError::InvalidInput)? += u32::from(i != 0);
                *key.get_mut(v).ok_or(MeshError::InvalidInput)? += u32::from(j != 0);
                // All four cells share the exact same crossing. Bisect once
                // and reject a provider whose sign changes between queries.
                let ring = if let Some(ring) = self.rings.get_mut(&(key, axis)) {
                    if ring.positive != positive {
                        return Err(MeshError::InvalidInput);
                    }
                    ring
                } else {
                    let hit = self.crossing(corner(low, b), corner(high, b), positive)?;
                    self.rings.entry((key, axis)).or_insert_with(|| Ring {
                        ids: [None; 4],
                        positive,
                        hit,
                    })
                };
                let index = cycles.index(axis, low)?;
                let id = u32::try_from(base.checked_add(index).ok_or(MeshError::Budget)?)
                    .map_err(|_| MeshError::Budget)?;
                *ring.ids.get_mut(slot).ok_or(MeshError::InvalidInput)? = Some(id);
                groups
                    .get_mut(index)
                    .ok_or(MeshError::InvalidInput)?
                    .push(ring.hit);
            }
        }
        let groups = groups
            .get(..cycles.count())
            .ok_or(MeshError::InvalidInput)?;
        let mut centers = [[0.; 3]; 4];
        let centers = centers
            .get_mut(..groups.len())
            .ok_or(MeshError::InvalidInput)?;
        for (center, hits) in centers.iter_mut().zip(groups) {
            *center = centroid(hits)?;
        }
        let mut fits = [[0.; 3]; 4];
        let fits = fits
            .get_mut(..groups.len())
            .ok_or(MeshError::InvalidInput)?;
        for ((point, hits), &center) in fits.iter_mut().zip(groups).zip(centers.iter()) {
            *point = fit(self.field, b, hits, center, self.work)?;
        }
        for (i, (&point, &center)) in fits.iter().zip(centers.iter()).enumerate() {
            let point = if reversed(fits, centers, i) {
                separate_fit(point, center, centers, i)
            } else {
                point
            };
            if let Some(reverse) = &mut self.reverse {
                if !point
                    .into_iter()
                    .zip(b.min)
                    .zip(b.max)
                    .all(|((x, lo), hi)| lo <= x && x <= hi)
                {
                    return Err(MeshError::Precision);
                }
                *reverse = reverse.max(bounded::diagonal(b)?);
            }
            if let Some(cells) = &mut self.cells {
                cells.push(cell);
            }
            self.result.vertices.push(point);
        }
        Ok(())
    }
}

fn disconnected(s: [bool; 8], sign: bool) -> bool {
    // Bits encode corners in xyz binary order. Flood fill in all three axes.
    let mut mask = 0u8;
    for (i, v) in s.into_iter().enumerate() {
        if v == sign {
            mask |= 1 << i;
        }
    }
    let mut seen = mask.isolate_lowest_one();
    for _ in 0..7 {
        let x = ((seen & 0x55) << 1) | ((seen & 0xaa) >> 1);
        let y = ((seen & 0x33) << 2) | ((seen & 0xcc) >> 2);
        seen |= (x | y | seen.rotate_left(4)) & mask;
    }
    seen != mask
}

// Whether a fit's order against some other cycle's fit is reversed or tied
// in projection on the line between their crossing centroids. Fits that
// keep their order stay where the tangent planes put them, even if another
// centroid is closer.
fn reversed(fits: &[Vec3], centers: &[Vec3], i: usize) -> bool {
    let (Some(&p), Some(&c)) = (fits.get(i), centers.get(i)) else {
        return false;
    };
    fits.iter().zip(centers).enumerate().any(|(j, (&q, &d))| {
        let [x, y, z] = sub(p, q);
        let [u, v, w] = sub(c, d);
        i != j && x * u + y * v + z * w <= 0.0
    })
}

// If another crossing centroid is as close or closer, try steps of
// 1/2, 1/4 and 1/8 toward our own. Stop before crossing a bisector.
// This neighbour need not be the one whose order is reversed.
// Use a bounded search and keep the unresolved flag in all cases.
fn separate_fit(point: Vec3, center: Vec3, centers: &[Vec3], i: usize) -> Vec3 {
    let outside = |p| {
        let distance = norm(sub(p, center));
        centers
            .iter()
            .enumerate()
            .any(|(j, &other)| i != j && norm(sub(p, other)) <= distance)
    };
    if !outside(point) {
        return point;
    }
    let mut candidate = center;
    for _ in 0..3 {
        let next = mid(point, candidate);
        if outside(next) {
            break;
        }
        candidate = next;
    }
    candidate
}

fn centroid(hits: &[Vec3]) -> Result<Vec3, MeshError> {
    let mut center = *hits.first().ok_or(MeshError::InvalidInput)?;
    for (i, p) in hits.iter().enumerate().skip(1) {
        for (c, a) in center.iter_mut().zip(p) {
            *c += (a - *c) / (i + 1) as f64;
        }
    }
    Ok(center)
}

// Minimize mean squared distance to tangent planes by projected gradient
// descent. The average normal outer product has spectral norm <= 1.
// Regularize toward the crossing centroid in underconstrained directions.
fn fit(
    field: &dyn Field,
    b: Aabb,
    hits: &[Vec3],
    center: Vec3,
    work: &mut Work,
) -> Result<Vec3, MeshError> {
    let mut planes = Vec::new();
    for &p in hits {
        match work.gradient(field, p) {
            Ok(g) => {
                if !g.into_iter().all(f64::is_finite) {
                    return Err(MeshError::InvalidInput);
                }
                let len = norm(g);
                if len.is_finite() && len > 0.0 {
                    planes.push((p, g.map(|v| v / len)));
                }
            }
            Err(Error::Unknown | Error::Unsupported) => (),
            Err(e) => return Err(MeshError::Field(e)),
        }
    }
    if planes.is_empty() {
        return Ok(center);
    }
    let mut x = center;
    for _ in 0..FIT_ITERATIONS {
        work.step()?;
        let previous = x;
        let mut delta = sub(x, center).map(|v| v * CENTROID_WEIGHT);
        for &(p, n) in &planes {
            let d = sub(x, p);
            let e = (d[0] * n[0] + d[1] * n[1] + d[2] * n[2]) / planes.len() as f64;
            for (t, g) in delta.iter_mut().zip(n) {
                *t += e * g;
            }
        }
        for (((v, d), a), z) in x.iter_mut().zip(delta).zip(b.min).zip(b.max) {
            *v = (*v - FIT_STEP * d).clamp(a, z);
            if !v.is_finite() {
                return Err(MeshError::Precision);
            }
        }
        if previous == x {
            break;
        }
    }
    Ok(x)
}

#[cfg(test)]
mod tests;
#[cfg(test)]
mod work_tests;
