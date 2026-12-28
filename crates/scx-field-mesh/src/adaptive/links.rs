// Written for solidcorex.
//! Simplicial link checks and local oriented triangle rewrites.
use super::{Aabb, Coarsening, Error, Grid, Mesh, MeshError, Work};
use crate::{Vec3, bounded::diagonal, norm, sub};
use scx_num::{
    predicates::{orient2d, orient3d},
    vector2d::Point2,
    vector3d::Point3,
};
use std::cmp::Ordering::Equal;
use std::collections::BTreeMap;

// Bound local work and avoid high-valence fans. The regular dual grid has
// at most twelve incident quads, each contributing at most two triangles.
const MAX_STAR: usize = 24;

struct Vertex {
    point: Vec3,
    cell: Grid,
    // Every original vertex represented here is inside this box.
    cluster: Aabb,
    // For a face (i,j,k), link[i] contains the directed arc j -> k.
    link: BTreeMap<u32, u32>,
    crease: bool,
}
pub(super) struct Complex {
    vertices: Vec<Vertex>,
    bound: f64,
}

pub(super) fn normal([a, b, c]: [Vec3; 3]) -> Option<Vec3> {
    let [x, y, z] = sub(b, a);
    let [u, v, w] = sub(c, a);
    let area = [y * w - z * v, z * u - x * w, x * v - y * u];
    let len = norm(area);
    // A subnormal length can lose nearly all its significand. Dividing
    // by it may inflate dot products by an order-one factor.
    if !len.is_normal() {
        return None;
    }
    Some(area.map(|v| v / len))
}

fn dot([a, b, c]: Vec3, [x, y, z]: Vec3) -> f64 {
    a * x + b * y + c * z
}

fn coplanar(points: [Vec3; 4]) -> bool {
    let [a, b, c, d] = points.map(|[x, y, z]| Point3::new(x, y, z));
    orient3d(a, b, c, d) == Equal
}

// The angle is a floating-point quality heuristic. Additionally require
// exact agreement of winding on the dominant projection of the old face.
fn preserves_face(p: Vec3, q: Vec3, a: Vec3, b: Vec3, cosine: f64) -> bool {
    let (Some(before), Some(after)) = (normal([p, a, b]), normal([q, a, b])) else {
        return false;
    };
    if dot(before, after) < cosine || (cosine == 1. && !coplanar([p, a, b, q])) {
        return false;
    }
    let [x, y, z] = before.map(f64::abs);
    let project = |[u, v, w]: Vec3| {
        if x >= y && x >= z {
            Point2::new(v, w)
        } else if y >= z {
            Point2::new(w, u)
        } else {
            Point2::new(u, v)
        }
    };
    let first = orient2d(project(p), project(a), project(b));
    first != Equal && first == orient2d(project(q), project(a), project(b))
}

fn join(mut a: Aabb, b: Aabb) -> Aabb {
    for (v, x) in a.min.iter_mut().zip(b.min) {
        *v = v.min(x);
    }
    for (v, x) in a.max.iter_mut().zip(b.max) {
        *v = v.max(x);
    }
    a
}

fn defect() -> MeshError {
    MeshError::Field(Error::Defect)
}

impl Complex {
    pub(super) fn new(
        mesh: &Mesh,
        cells: Vec<Grid>,
        cosine: f64,
        work: &mut Work,
    ) -> Result<Self, MeshError> {
        if mesh.vertices.len() != cells.len() {
            return Err(defect());
        }
        let mut vertices = Vec::with_capacity(cells.len());
        for (&point, cell) in mesh.vertices.iter().zip(cells) {
            work.step()?;
            vertices.push(Vertex {
                point,
                cell,
                cluster: Aabb {
                    min: point,
                    max: point,
                },
                link: BTreeMap::new(),
                crease: false,
            });
        }
        let mut out = Self {
            vertices,
            bound: 0.,
        };
        for &face in &mesh.triangles {
            work.step()?;
            out.update(face, true)?;
        }
        // Protect original corners and ridges even if later contractions
        // would make their one-rings appear smoother.
        for i in 0..out.vertices.len() {
            work.step()?;
            let crease = !out.smooth(i as u32, cosine, work)?;
            out.vertex_mut(i as u32)?.crease = crease;
        }
        Ok(out)
    }

    fn vertex(&self, i: u32) -> Result<&Vertex, MeshError> {
        self.vertices.get(i as usize).ok_or_else(defect)
    }

    fn vertex_mut(&mut self, i: u32) -> Result<&mut Vertex, MeshError> {
        self.vertices.get_mut(i as usize).ok_or_else(defect)
    }

    fn update(&mut self, [a, b, c]: [u32; 3], add: bool) -> Result<(), MeshError> {
        for (i, j, k) in [(a, b, c), (b, c, a), (c, a, b)] {
            let link = &mut self.vertex_mut(i)?.link;
            let valid = if add {
                link.insert(j, k).is_none()
            } else {
                link.remove(&j) == Some(k)
            };
            if !valid {
                return Err(defect());
            }
        }
        Ok(())
    }

    fn smooth(&self, i: u32, cosine: f64, work: &mut Work) -> Result<bool, MeshError> {
        let v = self.vertex(i)?;
        if v.link.len() > MAX_STAR || v.link.is_empty() {
            return Ok(false);
        }
        // At the strict endpoint a tiny fold can round to a cosine
        // of one. A closed link visits every neighbor as a key.
        if cosine == 1.
            && let Some((&a, &b)) = v.link.first_key_value()
        {
            let (p, q) = (self.vertex(a)?.point, self.vertex(b)?.point);
            for &j in v.link.keys() {
                work.step()?;
                if !coplanar([v.point, p, q, self.vertex(j)?.point]) {
                    return Ok(false);
                }
            }
        }
        let mut normals = Vec::with_capacity(v.link.len());
        for (&a, &b) in &v.link {
            work.step()?;
            let Some(n) = normal([v.point, self.vertex(a)?.point, self.vertex(b)?.point]) else {
                return Ok(false);
            };
            if normals.iter().any(|&m| dot(n, m) < cosine) {
                return Ok(false);
            }
            normals.push(n);
        }
        Ok(true)
    }

    // In a closed triangular two-manifold the link of edge ij consists of
    // two isolated vertices. A shared arc also violates link equality (the
    // tetrahedron is the smallest counterexample to counting vertices only).
    fn admissible(&self, i: u32, j: u32, cosine: f64, work: &mut Work) -> Result<bool, MeshError> {
        let a = self.vertex(i)?;
        let b = self.vertex(j)?;
        if a.link.len() + b.link.len() > MAX_STAR + 4 {
            return Ok(false);
        }
        let mut common = 0;
        for (&x, &y) in &a.link {
            work.step()?;
            if b.link.contains_key(&x) {
                common += 1;
            }
            if b.link.get(&x) == Some(&y) || b.link.get(&y) == Some(&x) {
                return Ok(false);
            }
            if x != j
                && y != j
                && !preserves_face(
                    a.point,
                    b.point,
                    self.vertex(x)?.point,
                    self.vertex(y)?.point,
                    cosine,
                )
            {
                return Ok(false);
            }
        }
        Ok(common == 2)
    }

    fn contract(
        &mut self,
        i: u32,
        j: u32,
        cluster: Aabb,
        bound: f64,
        work: &mut Work,
    ) -> Result<(), MeshError> {
        let faces = self.vertex(i)?.link.clone();
        for (&a, &b) in &faces {
            work.step()?;
            self.update([i, a, b], false)?;
        }
        for (a, b) in faces {
            work.step()?;
            if a != j && b != j {
                self.update([j, a, b], true)?;
            }
        }
        self.vertex_mut(j)?.cluster = cluster;
        self.bound = self.bound.max(bound);
        Ok(())
    }

    pub(super) fn coarsen(
        &mut self,
        options: Coarsening,
        probes: Option<&super::preview::Probes<'_>>,
        work: &mut Work,
    ) -> Result<(), MeshError> {
        for level in 1..=options.levels {
            for i in 0..self.vertices.len() {
                work.step()?;
                let i = i as u32;
                let a = self.vertex(i)?;
                if a.crease || !self.smooth(i, options.min_cosine, work)? {
                    continue;
                }
                let parent = a.cell.map(|v| v >> level);
                let mut best = None;
                let mut shortest = f64::INFINITY;
                for &j in a.link.keys() {
                    work.step()?;
                    let b = self.vertex(j)?;
                    if b.cell.map(|v| v >> level) != parent {
                        continue;
                    }
                    let cluster = join(a.cluster, b.cluster);
                    let bound = diagonal(cluster)?;
                    if bound > options.max_displacement.mm() {
                        continue;
                    }
                    let distance = norm(sub(a.point, b.point));
                    if distance < shortest && self.admissible(i, j, options.min_cosine, work)? {
                        shortest = distance;
                        best = Some((j, cluster, bound));
                    }
                }
                if let Some((j, cluster, bound)) = best {
                    if let Some(probes) = probes {
                        let target = self.vertex(j)?.point;
                        let mut accept = true;
                        for (&x, &y) in &a.link {
                            work.step()?;
                            if x != j
                                && y != j
                                && !probes.accepts(
                                    [target, self.vertex(x)?.point, self.vertex(y)?.point],
                                    work,
                                )?
                            {
                                accept = false;
                                break;
                            }
                        }
                        if !accept {
                            continue;
                        }
                    }
                    self.contract(i, j, cluster, bound, work)?;
                }
            }
        }
        Ok(())
    }

    pub(super) fn finish(
        self,
        visited_cells: usize,
        work: &mut Work,
    ) -> Result<(Mesh, f64), MeshError> {
        let mut mesh = Mesh {
            visited_cells,
            ..Mesh::default()
        };
        let mut ids = Vec::with_capacity(self.vertices.len());
        for v in &self.vertices {
            work.step()?;
            if v.link.is_empty() {
                ids.push(None);
            } else {
                ids.push(Some(
                    u32::try_from(mesh.vertices.len()).map_err(|_| MeshError::Budget)?,
                ));
                mesh.vertices.push(v.point);
            }
        }
        let id = |i: u32| ids.get(i as usize).copied().flatten().ok_or_else(defect);
        for (i, v) in self.vertices.into_iter().enumerate() {
            work.step()?;
            let i = i as u32;
            for (j, k) in v.link {
                work.step()?;
                if i < j && i < k {
                    mesh.triangles.push([id(i)?, id(j)?, id(k)?]);
                }
            }
        }
        Ok((mesh, self.bound))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn subnormal_area_cannot_hide_a_sixty_degree_rotation() {
        let s = f64::from_bits(1).sqrt();
        // True normals (0,-1,1) and (-1,-1,0) up to scale. Squaring
        // the edge length gives the least positive subnormal.
        assert!(!preserves_face(
            [0.; 3],
            [0., s, 0.],
            [s, 0., 0.],
            [0., s, s],
            0.9,
        ));
    }

    #[test]
    fn strict_planarity_detects_a_tilt_even_if_the_cosine_rounds_to_one() {
        let a = [1., 0., 0.];
        let b = [0., 1., 0.];
        assert!(preserves_face([0.; 3], [-1., 0., 0.], a, b, 1.));
        assert!(!preserves_face([0.; 3], [0., 0., 1e-10], a, b, 1.));
    }

    #[test]
    fn strict_fan_check_rejects_a_nearly_flat_peak() -> Result<(), MeshError> {
        let mut work = Work::Legacy;
        for height in [0., 1e-10] {
            let mesh = Mesh {
                vertices: vec![[0., 0., height], [1., 0., 0.], [0., 1., 0.], [-1., -1., 0.]],
                triangles: vec![[0, 1, 2], [0, 2, 3], [0, 3, 1], [1, 3, 2]],
                ..Mesh::default()
            };
            let complex = Complex::new(&mesh, vec![[0; 3]; 4], 1., &mut work)?;
            assert_eq!(complex.vertex(0)?.crease, height != 0.);
        }
        Ok(())
    }

    #[test]
    fn shared_arc_forbids_removing_a_shallow_tetrahedron() -> Result<(), MeshError> {
        let p = [0.; 3];
        let q = [0., 0., 0.01];
        let a = [1., 0., 0.];
        let b = [0., 1., 0.];
        assert!(preserves_face(p, q, a, b, 0.9));
        let mesh = Mesh {
            vertices: vec![p, q, a, b],
            triangles: vec![[0, 2, 3], [1, 3, 2], [1, 2, 0], [1, 0, 3]],
            ..Mesh::default()
        };
        let mut work = Work::Legacy;
        mesh.check_closed(&mut work)?;
        let complex = Complex::new(&mesh, vec![[0; 3]; 4], 0.9, &mut work)?;
        assert!(!complex.admissible(0, 1, 0.9, &mut work)?);
        Ok(())
    }
}
