// Written for solidcorex. Apache-2.0.
//! Preview a rectangular plate with one straight through-hole per tile.
//! The caller supplies the layout and axial extent. Only the hole profiles
//! are sampled. This is a specialised alternative to a volumetric grid.
use crate::{Aabb, EDGE_BISECTIONS, Field, Mesh, MeshError, Work};
use scx_num::{
    budget::{Budget, Stop},
    fmath::sincosd,
    predicates::orient2d,
    vector2d::Point2,
    vector3d::Axis,
};
use std::cmp::Ordering::{Greater, Less};

// Where the faces and the tile edges are probed, as a fraction of the way
// from there to the middle. Close enough to notice a padded stock box or a
// countersink, and still a point the field can tell from the face.
const PROBE: f64 = 1. / 1024.;

/// A uniform rectangular tiling in the plane normal to the holes.
#[derive(Clone, Copy, Debug)]
pub struct Layout {
    /// Extrusion axis. Tile counts follow YZ for X, ZX for Y and XY for Z.
    pub axis: Axis,
    /// Number of columns and rows, both positive.
    pub tiles: [u32; 2],
    /// Angular subdivisions per quadrant, at least one.
    pub rays_per_quadrant: u32,
    /// Fraction of the ray to the tile edge at which material is required.
    /// Strictly between zero and one so the sample is inside the plate.
    pub reach: f64,
    /// Refuse larger outputs before allocating.
    pub max_triangles: usize,
}

/// Sample and extrude one rim per tile. The supplied box is the stock,
/// **without padding**. A negative sample denotes material. The caller
/// guarantees a constant section through the stock, one star-shaped void
/// about each tile centre, and material from the search endpoints
/// to the edges of that tile. The field must be stable.
///
/// Twenty bisections locate each rim point on the middle slice. Checks
/// just inside the two faces can reject a change of section and stock
/// thicker than the plate. One sample just inside each side of a tile can
/// reject stock wider than the plate and a void that crosses tiles.
/// Finite samples cannot rule out other holes, hidden crossings or
/// changes between slices. A cap fan that folds back is refused. No surface error bound
/// is claimed. The result counts tiles as visited cells and does not
/// perform octree uncertainty screening.
///
/// Each field query, shared corner pair and rim sector charges a unit in
/// addition to the provider's own work. No partial mesh is returned.
///
/// # Errors
///
/// - [`MeshError::InvalidInput`]: bad settings, a sample that is not
///   finite, or samples that contradict the stock box or the layout.
/// - [`MeshError::Budget`]: more than `max_triangles`, or than a `u32` counts.
/// - [`MeshError::Precision`]: the coordinates cannot tell two points apart.
/// - [`MeshError::Field`]: provider errors, cancellation, or exhaustion of
///   the shared budget.
pub fn preview(
    field: &dyn Field,
    stock: Aabb,
    layout: Layout,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, MeshError> {
    let available = budget.remaining();
    let mut work = Work::Shared(budget, stop);
    work.poll()?;
    stock.validate().map_err(|_| MeshError::InvalidInput)?;
    let [x0, y0, z0] = layout.axis.cyclic_to_last(stock.min);
    let [x1, y1, z1] = layout.axis.cyclic_to_last(stock.max);
    let [nx, ny] = layout.tiles;
    let q = layout.rays_per_quadrant;
    if nx == 0
        || ny == 0
        || q == 0
        || !(0. < layout.reach && layout.reach < 1.)
        || x0 >= x1
        || y0 >= y1
        || z0 >= z1
    {
        return Err(MeshError::InvalidInput);
    }
    middle(x0, x1)?;
    middle(y0, y1)?;
    let z = middle(z0, z1)?;
    // Beyond the reach, where the layout promises material.
    let gap = PROBE.min((1. - layout.reach) / 2.);
    let depths = [inside(z0, z, PROBE)?, z, inside(z1, z, PROBE)?];
    // 2 caps and 2 wall triangles per ray, 2 cap joins per quadrant,
    // 2 wall triangles along each perimeter segment. More triangles
    // than vertices, so this limit also protects all u32 index arithmetic.
    let cells = u64::from(nx) * u64::from(ny);
    let rays = 4 * u64::from(q);
    let n = cells
        .saturating_mul(4 * rays + 8)
        .saturating_add(4 * (u64::from(nx) + u64::from(ny)));
    if n > u64::from(u32::MAX) || n > layout.max_triangles as u64 {
        return Err(MeshError::Budget);
    }
    let vertices = 2 * ((u64::from(nx) + 1) * (u64::from(ny) + 1) + cells * rays);
    let mut mesh = Mesh {
        visited_cells: cells as usize,
        ..Mesh::default()
    };
    // Each step can append one vertex pair. Tracing a ray costs more
    // steps than its share of triangles, including the outer walls.
    mesh.vertices
        .try_reserve_exact(vertices.min(available.saturating_mul(2)) as usize)
        .map_err(|_| MeshError::Budget)?;
    mesh.triangles
        .try_reserve_exact(n.min(available) as usize)
        .map_err(|_| MeshError::Budget)?;
    let axis = layout.axis;
    let mut pair = |p: Point2| {
        let id = mesh.vertices.len() as u32;
        for h in [z0, z1] {
            mesh.vertices.push(axis.cyclic_from_last([p.x, p.y, h]));
        }
        Rim { id, p }
    };
    let xy = |i, j| Point2::new(divide(x0, x1, i, nx), divide(y0, y1, j, ny));
    // Each shared grid point is written once, bottom then top.
    for j in 0..=ny {
        for i in 0..=nx {
            work.step()?;
            pair(xy(i, j));
        }
    }
    let mut trace = Trace {
        field,
        work,
        axis,
        depths,
    };
    for j in 0..ny {
        for i in 0..nx {
            let (a, b) = (xy(i, j), xy(i + 1, j + 1));
            let c = Point2::new(middle(a.x, b.x)?, middle(a.y, b.y)?);
            for h in [z0, depths[0], z, depths[2], z1] {
                if trace.sample(c, h)? <= 0. {
                    return Err(MeshError::InvalidInput);
                }
            }
            for side in [
                Point2::new(inside(a.x, c.x, gap)?, c.y),
                Point2::new(inside(b.x, c.x, gap)?, c.y),
                Point2::new(c.x, inside(a.y, c.y, gap)?),
                Point2::new(c.x, inside(b.y, c.y, gap)?),
            ] {
                if trace.sample(side, z)? >= 0. {
                    return Err(MeshError::InvalidInput);
                }
            }
            let corner = |u, v| Rim {
                id: 2 * (v * (nx + 1) + u),
                p: xy(u, v),
            };
            let ne = corner(i + 1, j + 1);
            let nw = corner(i, j + 1);
            let sw = corner(i, j);
            let se = corner(i + 1, j);
            let sides = [
                (ne, nw, j + 1 == ny),
                (nw, sw, i == 0),
                (sw, se, j == 0),
                (se, ne, i + 1 == nx),
            ];
            let mut rim = |index: u32| -> Result<Rim, MeshError> {
                let (sin, cos) = sincosd(90. * f64::from(index) / f64::from(q));
                let dx = if cos < 0. { c.x - a.x } else { b.x - c.x };
                let dy = if sin < 0. { c.y - a.y } else { b.y - c.y };
                let scale = (cos.abs() / dx).max(sin.abs() / dy);
                let d = Point2::new(cos / scale * layout.reach, sin / scale * layout.reach);
                let p = trace.root(c, d)?;
                if !(a.x < p.x && p.x < b.x && a.y < p.y && p.y < b.y) {
                    return Err(MeshError::Precision);
                }
                Ok(pair(p))
            };
            let first = rim(0)?;
            let mut prev = first;
            let mut index = 0;
            for (outer, next, exterior) in sides {
                for _ in 0..q {
                    index += 1;
                    let curr = if index == 4 * q { first } else { rim(index)? };
                    if orient2d(c, prev.p, curr.p) != Greater {
                        return Err(MeshError::Precision);
                    }
                    caps(&mut mesh.triangles, prev, curr, outer)?;
                    wall(&mut mesh.triangles, curr.id, prev.id);
                    prev = curr;
                }
                caps(&mut mesh.triangles, outer, prev, next)?;
                if exterior {
                    wall(&mut mesh.triangles, outer.id, next.id);
                }
            }
        }
    }
    trace.work.poll()?;
    Ok(mesh)
}

fn divide(a: f64, b: f64, i: u32, n: u32) -> f64 {
    if i == 0 {
        a
    } else if i == n {
        b
    } else {
        a + (b - a) * (f64::from(i) / f64::from(n))
    }
}
fn middle(a: f64, b: f64) -> Result<f64, MeshError> {
    let m = a.midpoint(b);
    if a < m && m < b && (b - a).is_finite() {
        Ok(m)
    } else {
        Err(MeshError::Precision)
    }
}
// A point just inside an edge, towards the middle.
fn inside(edge: f64, middle: f64, share: f64) -> Result<f64, MeshError> {
    let p = edge + (middle - edge) * share;
    if p == edge || p == middle {
        Err(MeshError::Precision)
    } else {
        Ok(p)
    }
}

#[derive(Clone, Copy)]
struct Rim {
    id: u32,
    p: Point2,
}
fn caps(triangles: &mut Vec<[u32; 3]>, a: Rim, b: Rim, c: Rim) -> Result<(), MeshError> {
    if orient2d(a.p, b.p, c.p) != Less {
        return Err(MeshError::InvalidInput);
    }
    triangles.extend([[a.id, b.id, c.id], [a.id + 1, c.id + 1, b.id + 1]]);
    Ok(())
}
fn wall(triangles: &mut Vec<[u32; 3]>, a: u32, b: u32) {
    triangles.extend([[a, b, b + 1], [a, b + 1, a + 1]]);
}

struct Trace<'a> {
    field: &'a dyn Field,
    work: Work<'a>,
    axis: Axis,
    depths: [f64; 3],
}

impl Trace<'_> {
    fn sample(&mut self, p: Point2, h: f64) -> Result<f64, MeshError> {
        self.work.step()?;
        let point = self.axis.cyclic_from_last([p.x, p.y, h]);
        let value = self
            .work
            .sample(self.field, point)
            .map_err(MeshError::Field)?;
        if value.is_finite() {
            Ok(value)
        } else {
            Err(MeshError::InvalidInput)
        }
    }
    fn root(&mut self, c: Point2, d: Point2) -> Result<Point2, MeshError> {
        self.work.step()?;
        let [low, z, high] = self.depths;
        let at = |t: f64| Point2::new(c.x + d.x * t, c.y + d.y * t);
        let (mut a, mut b) = (0_f64, 1_f64);
        if self.sample(at(b), z)? >= 0. {
            return Err(MeshError::InvalidInput);
        }
        for _ in 0..EDGE_BISECTIONS {
            let m = a.midpoint(b);
            if self.sample(at(m), z)? < 0. {
                b = m;
            } else {
                a = m;
            }
        }
        if a == 0. || at(a) == at(b) {
            return Err(MeshError::Precision);
        }
        for h in [low, high] {
            if self.sample(at(a), h)? < 0. || self.sample(at(b), h)? >= 0. {
                return Err(MeshError::InvalidInput);
            }
        }
        Ok(at(a.midpoint(b)))
    }
}

#[cfg(test)]
mod tests;
