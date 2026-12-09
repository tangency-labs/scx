// Written for solidcorex. Apache-2.0.
//! Difference of oriented, piecewise-planar source boundaries (the pin's
//! `faceted_exchange::difference`): a tree of the planes of each boundary's triangles cuts the
//! other's pieces, and what lies outside the right and inside the left is kept. The result is
//! a faceted boundary, not a reconstruction of an editable analytic solid.
//!
//! Deviations: corners are [`Point3`]s; [`orient`] and [`remove_slivers`] give the triangles
//! they keep rather than change the caller's.

use crate::error::MeshRefusal;
use crate::geometry::{bounds_of, boxes_overlap};
use crate::winding;
use scx_num::vector3d::{Point3, Vec3};

type Tri = [u32; 3];

type Result<T> = core::result::Result<T, MeshRefusal>;

fn vertices(points: &[Point3], [a, b, c]: Tri) -> Result<[Vec3; 3]> {
    let get = |i: u32| {
        points
            .get(i as usize)
            .map(|p| p.to_vec())
            .ok_or(MeshRefusal::Invalid)
    };
    Ok([get(a)?, get(b)?, get(c)?])
}

/// The triangles with each edge-connected sheet oriented consistently, each sheet the way
/// its first triangle runs ([`winding::orient_sheets`]). Only a closed component is then
/// flipped as a whole, to enclose a positive volume; the sign of the volume of an open sheet
/// is not meaningful.
///
/// # Errors
///
/// [`MeshRefusal::Invalid`] for a corner that is not finite or a triangle naming a missing
/// corner; [`MeshRefusal::Limit`] for more triangles than sides can be numbered in a `u32`.
pub fn orient(points: &[Point3], triangles: &[Tri]) -> Result<Vec<Tri>> {
    if !points.iter().all(|p| p.is_finite()) {
        return Err(MeshRefusal::Invalid);
    }
    for &t in triangles {
        vertices(points, t)?;
    }
    let oriented = winding::orient_sheets(triangles.to_vec(), |facets, members, _, closed| {
        if !closed {
            return Ok(false);
        }
        // Use source order both for choosing the reference point and summing.
        members.sort_unstable();
        let mut origin = None;
        let mut volume = 0.;
        for &i in members.iter() {
            let [a, b, c] = vertices(points, *facets.get(i as usize).ok_or(MeshRefusal::Invalid)?)?;
            let o = *origin.get_or_insert(a);
            volume += (a - o).dot((b - o).cross(c - o));
        }
        Ok(volume < 0.)
    })?;
    Ok(oriented.triangles)
}

/// The triangles whose doubled area is above `minimum`, in order: run after sewing their
/// vertices, to discard fragments.
///
/// # Errors
///
/// [`MeshRefusal::Invalid`] for a minimum that is negative or not finite, or a triangle
/// naming a missing corner; [`MeshRefusal::Limit`] when the result cannot be allocated.
pub fn remove_slivers(points: &[Point3], triangles: &[Tri], minimum: f64) -> Result<Vec<Tri>> {
    if !minimum.is_finite() || minimum < 0. {
        return Err(MeshRefusal::Invalid);
    }
    let mut kept = Vec::new();
    kept.try_reserve_exact(triangles.len())
        .map_err(|_| MeshRefusal::Limit)?;
    for &tri in triangles {
        let [a, b, c] = vertices(points, tri)?;
        if (b - a).cross(c - a).length() > minimum {
            kept.push(tri);
        }
    }
    Ok(kept)
}

#[derive(Clone, Copy)]
struct Plane {
    normal: Vec3,
    at: f64,
}
impl Plane {
    fn flip(&mut self) {
        self.normal = -self.normal;
        self.at = -self.at;
    }
}

struct Piece {
    corners: Vec<Vec3>,
    plane: Plane,
}

fn pieces(points: &[Point3], triangles: &[Tri], origin: Vec3) -> Result<Vec<Piece>> {
    let mut out = Vec::new();
    for &tri in triangles {
        let [a, b, c] = vertices(points, tri)?.map(|p| p - origin);
        let normal = (b - a).cross(c - a);
        let size = normal.length();
        if !size.is_finite() {
            return Err(MeshRefusal::Invalid);
        }
        if size < 1e-9 {
            continue;
        }
        let normal = normal / size;
        out.push(Piece {
            corners: vec![a, b, c],
            plane: Plane {
                normal,
                at: normal.dot(a),
            },
        });
    }
    Ok(out)
}

#[derive(Default)]
struct Sorted {
    facing: Vec<Piece>,
    against: Vec<Piece>,
    front: Vec<Piece>,
    back: Vec<Piece>,
}

struct Work {
    left: usize,
    on: f64,
}
impl Work {
    fn partition(&mut self, plane: Plane, pieces: Vec<Piece>) -> Result<Sorted> {
        let mut out = Sorted::default();
        for piece in pieces {
            self.left = self
                .left
                .checked_sub(piece.corners.len())
                .ok_or(MeshRefusal::Limit)?;
            let side = |p: Vec3| {
                let distance = plane.normal.dot(p) - plane.at;
                if distance > self.on {
                    1u8
                } else if distance < -self.on {
                    2
                } else {
                    0
                }
            };
            match piece.corners.iter().fold(0, |mask, &p| mask | side(p)) {
                0 if plane.normal.dot(piece.plane.normal) > 0. => out.facing.push(piece),
                0 => out.against.push(piece),
                1 => out.front.push(piece),
                2 => out.back.push(piece),
                _ => {
                    let mut front = Vec::new();
                    let mut back = Vec::new();
                    for (&a, &b) in piece
                        .corners
                        .iter()
                        .zip(piece.corners.iter().cycle().skip(1))
                    {
                        let (sa, sb) = (side(a), side(b));
                        if sa != 2 {
                            front.push(a);
                        }
                        if sa != 1 {
                            back.push(a);
                        }
                        if sa | sb == 3 {
                            let along = (plane.at - plane.normal.dot(a)) / plane.normal.dot(b - a);
                            let cross = a + (b - a) * along;
                            front.push(cross);
                            back.push(cross);
                        }
                    }
                    if front.len() >= 3 {
                        out.front.push(Piece {
                            corners: front,
                            plane: piece.plane,
                        });
                    }
                    if back.len() >= 3 {
                        out.back.push(Piece {
                            corners: back,
                            plane: piece.plane,
                        });
                    }
                }
            }
        }
        Ok(out)
    }
}

#[derive(Default)]
struct Node {
    plane: Option<Plane>,
    faces: Vec<Piece>,
    front: Option<usize>,
    back: Option<usize>,
}

// Plane order is data-dependent. Use heap indices for traversal **and destruction**.
struct Tree(Vec<Node>);
impl Tree {
    fn new(faces: Vec<Piece>, work: &mut Work) -> Result<Self> {
        let mut tree = Self(vec![Node::default()]);
        tree.add(faces, work)?;
        Ok(tree)
    }
    fn add(&mut self, faces: Vec<Piece>, work: &mut Work) -> Result<()> {
        let mut stack = vec![(0, faces)];
        while let Some((id, faces)) = stack.pop() {
            let Some(first) = faces.first() else { continue };
            let node = self.0.get_mut(id).ok_or(MeshRefusal::Invalid)?;
            let plane = *node.plane.get_or_insert(first.plane);
            let s = work.partition(plane, faces)?;
            node.faces.extend(s.facing);
            node.faces.extend(s.against);
            for (front, pieces) in [(false, s.back), (true, s.front)] {
                if pieces.is_empty() {
                    continue;
                }
                let len = self.0.len();
                let current = self.0.get_mut(id).ok_or(MeshRefusal::Invalid)?;
                let link = if front {
                    &mut current.front
                } else {
                    &mut current.back
                };
                let child = *link.get_or_insert(len);
                if child == len {
                    self.0.push(Node::default());
                }
                stack.push((child, pieces));
            }
        }
        Ok(())
    }
    fn invert(&mut self) {
        for node in &mut self.0 {
            if let Some(p) = &mut node.plane {
                p.flip();
            }
            for piece in &mut node.faces {
                piece.plane.flip();
                piece.corners.reverse();
            }
            std::mem::swap(&mut node.front, &mut node.back);
        }
    }
    fn outside(&self, pieces: Vec<Piece>, work: &mut Work) -> Result<Vec<Piece>> {
        let mut kept = Vec::new();
        let mut stack = vec![(Some(0), pieces)];
        while let Some((id, pieces)) = stack.pop() {
            if pieces.is_empty() {
                continue;
            }
            let Some(id) = id else {
                kept.extend(pieces);
                continue;
            };
            let n = self.0.get(id).ok_or(MeshRefusal::Invalid)?;
            let Some(p) = n.plane else {
                kept.extend(pieces);
                continue;
            };
            let mut s = work.partition(p, pieces)?;
            if n.back.is_some() {
                s.back.extend(s.against);
                stack.push((n.back, s.back));
            }
            s.front.extend(s.facing);
            stack.push((n.front, s.front));
        }
        Ok(kept)
    }
    fn clip_to(&mut self, other: &Self, work: &mut Work) -> Result<()> {
        for node in &mut self.0 {
            node.faces = other.outside(std::mem::take(&mut node.faces), work)?;
        }
        Ok(())
    }
    fn into_faces(mut self) -> Result<Vec<Piece>> {
        let mut stack = vec![0];
        let mut faces = Vec::new();
        while let Some(id) = stack.pop() {
            let node = self.0.get_mut(id).ok_or(MeshRefusal::Invalid)?;
            faces.append(&mut node.faces);
            stack.extend(node.back);
            stack.extend(node.front);
        }
        Ok(faces)
    }
}

/// No overlap, or the boundary that remains (which may have no faces).
#[derive(Debug, Clone, PartialEq)]
pub enum Difference {
    /// The original source boundary can be kept.
    Unchanged,
    /// Facets to sew using the caller's source-point tolerance.
    Facets {
        /// One copy of the vertices of each retained convex polygon.
        positions: Vec<Point3>,
        /// Fans over those polygons, in source traversal order.
        triangles: Vec<Tri>,
    },
}

/// Subtract already oriented source facets, working about a local origin. `on` is the
/// point-to-plane tolerance in source units. `budget` bounds the cumulative number of
/// polygon corners classified, including fragments created during partitioning.
///
/// # Errors
///
/// [`MeshRefusal::Invalid`] for a tolerance that is not positive and finite, a corner that is
/// not finite or a triangle naming a missing corner; [`MeshRefusal::Limit`] when the budget
/// runs out or the result passes `u32` corners.
pub fn subtract(
    left: (&[Point3], &[Tri]),
    right: (&[Point3], &[Tri]),
    on: f64,
    budget: usize,
) -> Result<Difference> {
    if !on.is_finite() || on <= 0. {
        return Err(MeshRefusal::Invalid);
    }
    for points in [left.0, right.0] {
        if !points.iter().all(|p| p.is_finite()) {
            return Err(MeshRefusal::Invalid);
        }
    }
    let (Some(near), Some(other)) = (
        bounds_of(left.0.iter().copied()),
        bounds_of(right.0.iter().copied()),
    ) else {
        return Ok(Difference::Unchanged);
    };
    if !boxes_overlap(&near, &other, on) {
        return Ok(Difference::Unchanged);
    }
    let origin = (near.min().to_vec() + near.max().to_vec()) / 2.;
    let mut work = Work { left: budget, on };
    let mut a = Tree::new(pieces(left.0, left.1, origin)?, &mut work)?;
    let mut b = Tree::new(pieces(right.0, right.1, origin)?, &mut work)?;
    a.invert();
    a.clip_to(&b, &mut work)?;
    b.clip_to(&a, &mut work)?;
    b.invert();
    b.clip_to(&a, &mut work)?;
    b.invert();
    a.add(b.into_faces()?, &mut work)?;
    a.invert();
    let mut positions = Vec::new();
    let mut triangles = Vec::new();
    for f in a.into_faces()? {
        let start = u32::try_from(positions.len()).map_err(|_| MeshRefusal::Limit)?;
        let count = u32::try_from(f.corners.len()).map_err(|_| MeshRefusal::Limit)?;
        start.checked_add(count).ok_or(MeshRefusal::Limit)?;
        positions.extend(f.corners.into_iter().map(|p| (p + origin).to_point()));
        for k in 2..count {
            triangles.push([start, start + k - 1, start + k]);
        }
    }
    Ok(Difference::Facets {
        positions,
        triangles,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tetra(shift: f64) -> (Vec<Point3>, Vec<Tri>) {
        let points = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
            .map(|[x, y, z]| Point3::new(x + shift, y, z));
        (
            points.to_vec(),
            vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]],
        )
    }

    #[test]
    fn a_budget_refusal_is_not_an_empty_solid() {
        let (points, faces) = tetra(0.);
        let t = (points.as_slice(), faces.as_slice());
        // Four triangles of three corners need twelve to start; one is not enough.
        assert_eq!(subtract(t, t, 1e-5, 1), Err(MeshRefusal::Limit));
        // A solid less itself is nothing: facets, none of them.
        assert!(
            matches!(subtract(t, t, 1e-5, 10000), Ok(Difference::Facets { triangles, .. }) if triangles.is_empty())
        );
        assert_eq!(orient(&points, &[[0, 1, 4]]), Err(MeshRefusal::Invalid));
    }

    #[test]
    fn a_solid_apart_leaves_the_boundary_unchanged_and_one_overlapping_cuts_it() {
        // Not upstream. Apart by more than the tolerance: nothing to cut.
        let (left, faces) = tetra(0.);
        let (apart, _) = tetra(5.);
        let l = (left.as_slice(), faces.as_slice());
        assert_eq!(
            subtract(l, (apart.as_slice(), faces.as_slice()), 1e-5, 10000),
            Ok(Difference::Unchanged)
        );
        // Shifted a half along x, the right tetrahedron shares with the left the part where
        // x >= 1/2 (the left's x + y + z <= 1 implies the right's): a tetrahedron with legs of
        // 1/2, volume (1/2)^3 / 6 = 1/48. The left keeps 1/6 - 1/48 = 7/48.
        let (half, _) = tetra(0.5);
        let Ok(Difference::Facets {
            positions,
            triangles,
        }) = subtract(l, (half.as_slice(), faces.as_slice()), 1e-9, 100_000)
        else {
            panic!("an overlap is cut");
        };
        let mesh = crate::mesh::Mesh::new(positions, triangles);
        assert!(
            (mesh.volume_mm3() - 7. / 48.).abs() < 1e-12,
            "{}",
            mesh.volume_mm3()
        );
    }

    #[test]
    fn orient_turns_a_closed_sheet_outwards_and_slivers_go() {
        // Not upstream: a tetrahedron given inside out, one face also the wrong way round.
        let (points, faces) = tetra(0.);
        let inward: Vec<Tri> = faces.iter().map(|&[a, b, c]| [a, c, b]).collect();
        let mut mixed = inward.clone();
        mixed[2] = faces[2];
        let oriented = orient(&points, &mixed).unwrap();
        // The first face sets the sheet's way (inward), then the closed sheet is turned out.
        assert_eq!(oriented, faces);
        // A face of doubled area 1 stays above 0.5 and goes at 1.
        assert_eq!(remove_slivers(&points, &faces, 0.5).unwrap(), faces);
        assert_eq!(remove_slivers(&points, &faces, 1.).unwrap(), vec![faces[3]]);
    }
}
