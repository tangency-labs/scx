// Written for solidcorex.
//! Exact triangle contact and shell orientation for indexed previews.
//! This checks only the supplied triangles. It cannot establish that the
//! source field has no other roots or that a nested shell is a cavity.
use super::{Mesh, MeshError, Vec3, Work};
use scx_num::{
    predicates::{orient2d, orient3d},
    vector2d::Point2,
    vector3d::Point3,
};
use std::cmp::Ordering::{self, Equal, Greater, Less};

/// Contacts outside the indexed common simplex are forbidden.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Contact {
    /// No excess contacts among the supplied nondegenerate triangles.
    Clear,
    /// Pair of triangle indices with an intersection or touch.
    Found(usize, usize),
    /// Empty data, degeneracy, unresolved cells or exhausted sweep budget.
    Unresolved,
}

#[derive(Clone, Copy)]
struct Face {
    index: usize,
    ids: [u32; 3],
    points: [Point3; 3],
    min: Vec3,
    max: Vec3,
}

type Project = fn(Point3) -> Point2;
fn projection([a, b, c]: [Point3; 3]) -> Option<Project> {
    let maps: [Project; 3] = [
        |p| Point2::new(p.x, p.y),
        |p| Point2::new(p.y, p.z),
        |p| Point2::new(p.z, p.x),
    ];
    maps.into_iter()
        .find(|f| orient2d(f(a), f(b), f(c)) != Equal)
}

// The three projected orientations are the components of the exact cross
// product. A nonzero rounded normal alone cannot rule out collinearity.
pub(super) fn noncollinear_triangle(xyz: [Vec3; 3]) -> Option<[Point3; 3]> {
    let points = xyz.map(|[x, y, z]| Point3::new(x, y, z));
    projection(points).map(|_| points)
}

fn edges<T: Copy>([a, b, c]: [T; 3]) -> [(T, T); 3] {
    [(a, b), (b, c), (c, a)]
}
fn consistent(s: [Ordering; 3]) -> bool {
    !(s.contains(&Less) && s.contains(&Greater))
}
fn on_edge(a: Point2, b: Point2, p: Point2) -> bool {
    orient2d(a, b, p) == Equal
        && a.x.min(b.x) <= p.x
        && p.x <= a.x.max(b.x)
        && a.y.min(b.y) <= p.y
        && p.y <= a.y.max(b.y)
}
fn opposite(a: Ordering, b: Ordering) -> bool {
    a != Equal && a == b.reverse()
}

// A coplanar overlap either contains a nonshared endpoint or crosses two
// edges properly. Collinear overlap is covered by endpoint containment.
fn coplanar(edge: [(u32, Point3); 2], face: Face) -> bool {
    let Some(project) = projection(face.points) else {
        return true;
    };
    let tri = face.points.map(project);
    let [(i, p), (j, q)] = edge.map(|(id, v)| (id, project(v)));
    for (id, x) in [(i, p), (j, q)] {
        if !face.ids.contains(&id) && consistent(edges(tri).map(|(a, b)| orient2d(a, b, x))) {
            return true;
        }
    }
    for (id, x) in face.ids.into_iter().zip(tri) {
        if id != i && id != j && on_edge(p, q, x) {
            return true;
        }
    }
    edges(tri).into_iter().any(|(a, b)| {
        opposite(orient2d(a, b, p), orient2d(a, b, q))
            && opposite(orient2d(p, q, a), orient2d(p, q, b))
    })
}

fn pierces(from: Face, to: Face) -> bool {
    let [a, b, c] = to.points;
    let vertices = from
        .ids
        .into_iter()
        .zip(from.points)
        .map(|(id, p)| (id, p, orient3d(a, b, c, p)));
    let mut v = [(0, a, Equal); 3];
    for (slot, x) in v.iter_mut().zip(vertices) {
        *slot = x;
    }
    for ((i, p, s), (j, q, t)) in edges(v) {
        if s == Equal && t == Equal {
            if coplanar([(i, p), (j, q)], to) {
                return true;
            }
        } else if !to.ids.contains(&i)
            && !to.ids.contains(&j)
            && s != t
            && consistent(edges(to.points).map(|(u, w)| orient3d(p, q, u, w)))
        {
            // The edge crosses the plane and the crossing lies in all
            // three closed edge half-spaces (either winding).
            return true;
        }
    }
    false
}

fn contact(a: Face, b: Face) -> bool {
    if a.ids.into_iter().all(|i| b.ids.contains(&i)) {
        return true;
    }
    if a.ids.iter().filter(|i| b.ids.contains(i)).count() == 2 {
        // Two different supporting planes can only meet along this edge.
        let [p, q, r] = a.points;
        if b.points.into_iter().any(|x| orient3d(p, q, r, x) != Equal) {
            return false;
        }
    }
    pierces(a, b) || pierces(b, a)
}

impl Mesh {
    /// Sweep closed x intervals in start/index order. Budget counts all
    /// x-overlapping pairs, even those rejected by the other two axes.
    /// Preparation needs linear storage and O(n log n) time. Invalid
    /// coordinates or indices return an error. This does not check closure.
    pub fn self_contact(&self, pair_budget: usize) -> Result<Contact, MeshError> {
        self.contacts(pair_budget, &mut Work::Legacy)
    }

    pub(super) fn contacts(
        &self,
        mut pair_budget: usize,
        work: &mut Work,
    ) -> Result<Contact, MeshError> {
        work.poll()?;
        if self.triangles.is_empty() {
            return Ok(Contact::Unresolved);
        }
        let mut faces = Vec::with_capacity(self.triangles.len());
        for (index, &ids) in self.triangles.iter().enumerate() {
            work.step()?;
            let xyz = self.triangle(ids)?;
            let Some(points) = noncollinear_triangle(xyz) else {
                return Ok(Contact::Unresolved);
            };
            let [a, b, c] = xyz;
            let mut min = a;
            let mut max = a;
            for ((lo, hi), (u, v)) in min.iter_mut().zip(&mut max).zip(b.into_iter().zip(c)) {
                *lo = lo.min(u).min(v);
                *hi = hi.max(u).max(v);
            }
            faces.push(Face {
                index,
                ids,
                points,
                min,
                max,
            });
        }
        faces.sort_unstable_by(|a, b| a.min[0].total_cmp(&b.min[0]).then(a.index.cmp(&b.index)));
        let mut rest = faces.as_slice();
        while let Some((&a, tail)) = rest.split_first() {
            work.step()?;
            for &b in tail {
                if b.min[0] > a.max[0] {
                    break;
                }
                let Some(left) = pair_budget.checked_sub(1) else {
                    return Ok(Contact::Unresolved);
                };
                work.step()?;
                pair_budget = left;
                if a.min[1] <= b.max[1]
                    && b.min[1] <= a.max[1]
                    && a.min[2] <= b.max[2]
                    && b.min[2] <= a.max[2]
                    && contact(a, b)
                {
                    return Ok(Contact::Found(a.index, b.index));
                }
            }
            rest = tail;
        }
        Ok(if self.unresolved.is_empty() {
            Contact::Clear
        } else {
            Contact::Unresolved
        })
    }
}

/// Signed volume evidence for one closed embedded component.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Shell {
    /// Lowest triangle index on this component.
    pub first: usize,
    /// True for outward winding relative to this shell's own enclosed volume.
    /// A cavity boundary should normally be inward relative to that volume.
    pub outward: bool,
}

fn determinant([a, b, c]: [Vec3; 3]) -> scx_num::expansion::Expansion {
    use scx_num::expansion::Expansion as X;
    let [x, y, z] = a.map(X::of);
    let [u, v, w] = b.map(X::of);
    let [i, j, k] = c.map(X::of);
    x.mul(&v.mul(&k).sub(&w.mul(&j)))
        .add(&y.mul(&w.mul(&i).sub(&u.mul(&k))))
        .add(&z.mul(&u.mul(&j).sub(&v.mul(&i))))
}

impl Mesh {
    /// Check links and intersections, then sum exact signed volumes by
    /// component. Returns Unknown on unresolved, intersecting or open data.
    /// This does not establish shell nesting or the source field's signs.
    pub fn shell_orientations(&self, pair_budget: usize) -> Result<Vec<Shell>, MeshError> {
        self.orientations(pair_budget, &mut Work::Legacy)
    }

    /// Check links, candidate contacts and signed volumes with a shared
    /// work counter. Each swept pair spends one unit, even on a miss.
    pub fn shell_orientations_with_budget(
        &self,
        budget: &mut scx_num::budget::Budget,
        stop: &scx_num::budget::Stop,
    ) -> Result<Vec<Shell>, MeshError> {
        self.orientations(usize::MAX, &mut Work::Shared(budget, stop))
    }

    fn orientations(&self, pair_budget: usize, work: &mut Work) -> Result<Vec<Shell>, MeshError> {
        use scx_num::expansion::Expansion;
        let unknown = || MeshError::Field(super::Error::Unknown);
        self.check_closed(work)?;
        if self.contacts(pair_budget, work)? != Contact::Clear {
            return Err(unknown());
        }
        let mut incident = vec![Vec::new(); self.vertices.len()];
        for (i, ids) in self.triangles.iter().enumerate() {
            work.step()?;
            for &v in ids {
                incident
                    .get_mut(v as usize)
                    .ok_or(MeshError::InvalidInput)?
                    .push(i);
            }
        }
        let mut seen = vec![false; self.triangles.len()];
        let mut shells = Vec::new();
        for first in 0..self.triangles.len() {
            if seen.get(first) == Some(&true) {
                continue;
            }
            let mut pending = vec![first];
            let mut volume = Expansion::of(0.);
            while let Some(i) = pending.pop() {
                work.step()?;
                let visited = seen.get_mut(i).ok_or(MeshError::InvalidInput)?;
                if *visited {
                    continue;
                }
                *visited = true;
                let ids = *self.triangles.get(i).ok_or(MeshError::InvalidInput)?;
                volume = volume.add(&determinant(self.triangle(ids)?));
                for v in ids {
                    pending.append(
                        incident
                            .get_mut(v as usize)
                            .ok_or(MeshError::InvalidInput)?,
                    );
                }
            }
            if volume.sign() == 0 {
                return Err(unknown());
            }
            shells.push(Shell {
                first,
                outward: volume.sign() > 0,
            });
        }
        Ok(shells)
    }
}

#[cfg(test)]
#[path = "embedding_tests.rs"]
mod tests;
