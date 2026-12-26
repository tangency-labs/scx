// Written for solidcorex. Apache-2.0.
//! [`TriMesh`]: indexed triangles, checked manifold when built.
//!
//! **The check.** Every edge is used by one or two triangles, two running it opposite ways,
//! and every vertex's triangles form one fan (open at a boundary vertex, closed inside).
//! Edges and fans are found by sorting, so the first failure reported is the same for the
//! same input: the lowest edge by its vertices, then the lowest vertex.

use core::fmt;
use scx_num::budget::{Budget, Stop};

use scx_num::units::Length;
use scx_num::vector3d::Point3;

use crate::error::{MeshError, MeshRefusal};
use crate::fins::Gone;

/// A vertex of a mesh: an index into its positions.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct VertexId(pub(crate) u32);

impl VertexId {
    /// The index into [`TriMesh::positions`].
    #[must_use]
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

impl fmt::Display for VertexId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "mesh vertex {}", self.0)
    }
}

/// A triangle: an index into a mesh's triangles or a soup's.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct TriangleId(pub(crate) u32);

impl TriangleId {
    /// The index into [`TriMesh::triangles`], or into the soup it was welded from.
    #[must_use]
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

impl fmt::Display for TriangleId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "triangle {}", self.0)
    }
}

/// Indexed triangles, manifold: each edge used once or twice (twice opposite ways), each
/// vertex's triangles one fan. A triangle's corners run counter-clockwise about its
/// normal. Closed or not: [`TriMesh::check_closed`] says. Its [`TriMesh::accuracy`] is how
/// far each coordinate of a position may lie from the value it stands for.
#[derive(Debug, Clone, PartialEq)]
pub struct TriMesh {
    positions: Vec<Point3>,
    triangles: Vec<[VertexId; 3]>,
    /// The rounding the positions were stored with (0: exact).
    accuracy: Length,
    /// The first edge one triangle alone uses, in edge order, as that triangle runs it.
    open: Option<[VertexId; 2]>,
    /// The fins the weld took out, by their triangles in the soup.
    fins: Vec<[TriangleId; 2]>,
}

impl TriMesh {
    /// Weld an already embedded, closed triangle soup at exact coordinates.
    /// Vertex numbers follow first occurrence. Unlike [`crate::weld`] this
    /// import does not remove fins. The caller must exclude overlapping faces.
    /// Each corner, triangle, ordered insertion/removal, edge group, fan and
    /// fan step charges one unit and polls cancellation.
    ///
    /// # Errors
    ///
    /// An empty, oversized, nonfinite, collapsed, open or nonmanifold soup,
    /// cancellation or exhaustion. No partially checked mesh is returned.
    pub fn weld_closed_exact(
        soup: &[[Point3; 3]],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, MeshError> {
        stop.check()?;
        if soup.is_empty() {
            return Err(MeshError::Refused(MeshRefusal::Empty));
        }
        if soup.len() > u32::MAX as usize / 3 {
            return Err(MeshError::Refused(MeshRefusal::TooLarge {
                triangles: soup.len(),
            }));
        }
        let mut work = Audit(Some((budget, stop)));
        let mut ids = std::collections::BTreeMap::new();
        let mut positions = Vec::new();
        let mut triangles = Vec::with_capacity(soup.len());
        for (t, tri) in (0_u32..).zip(soup) {
            let triangle = TriangleId(t);
            let mut corners = [VertexId(0); 3];
            for (corner, (&p, slot)) in (0_u8..).zip(tri.iter().zip(&mut corners)) {
                work.step()?;
                if !p.is_finite() {
                    let at = crate::Corner { triangle, corner };
                    return Err(MeshError::Refused(MeshRefusal::NotFinite { at }));
                }
                let xyz = p.to_array().map(|x| x + 0.);
                *slot = *ids.entry(xyz.map(f64::to_bits)).or_insert_with(|| {
                    let id = VertexId(positions.len() as u32);
                    positions.push(Point3::from_array(xyz));
                    id
                });
            }
            let [a, b, c] = corners;
            if a == b || b == c || c == a {
                return Err(MeshError::Refused(MeshRefusal::Collapsed { triangle }));
            }
            triangles.push(corners);
        }
        let open = check_on(&triangles, &mut work)?;
        stop.check()?;
        let mesh = Self {
            positions,
            triangles,
            accuracy: Length::ZERO,
            open,
            fins: Vec::new(),
        };
        mesh.check_closed()?;
        Ok(mesh)
    }

    /// The mesh of `positions` and `triangles`, checked manifold. The caller gives indices
    /// into `positions` and no triangle with a repeated vertex, and the `accuracy` the
    /// positions carry (0 for exact ones, at least 0 and finite).
    pub(crate) fn checked(
        positions: Vec<Point3>,
        triangles: Vec<[VertexId; 3]>,
        accuracy: Length,
    ) -> Result<Self, MeshError> {
        let open = check(&triangles)?;
        Ok(Self {
            positions,
            triangles,
            accuracy,
            open,
            fins: Vec::new(),
        })
    }

    /// [`TriMesh::checked`] of the triangles of a welded soup that stay, in the soup's order. A
    /// refusal names a triangle by its index in the soup and a vertex by its index in
    /// `positions`; the mesh's own vertices are those a triangle that stays is on, in order.
    pub(crate) fn of_soup(
        positions: Vec<Point3>,
        triangles: Vec<[VertexId; 3]>,
        gone: Gone,
        accuracy: Length,
    ) -> Result<Self, MeshError> {
        if !gone.gone.contains(&true) {
            return Self::checked(positions, triangles, accuracy);
        }
        let (from, mut triangles): (Vec<u32>, Vec<[VertexId; 3]>) = (0_u32..)
            .zip(triangles)
            .filter(|&(t, _)| gone.stays(t as usize))
            .unzip();
        let open = check(&triangles).map_err(|e| match e {
            MeshError::Refused(MeshRefusal::Winding { triangle }) => {
                let triangle = from
                    .get(triangle.index())
                    .map_or(triangle, |&t| TriangleId(t));
                MeshError::Refused(MeshRefusal::Winding { triangle })
            }
            other => other,
        })?;
        // Each vertex's number among those used, in the same order.
        let mut number = vec![None; positions.len()];
        for v in triangles.iter().flatten() {
            if let Some(slot) = number.get_mut(v.index()) {
                *slot = Some(0_u32);
            }
        }
        for (n, slot) in (0_u32..).zip(number.iter_mut().flatten()) {
            *slot = n;
        }
        let renumbered =
            |v: VertexId| VertexId(number.get(v.index()).copied().flatten().unwrap_or(v.0));
        for t in &mut triangles {
            *t = t.map(renumbered);
        }
        let open = open.map(|e| e.map(renumbered));
        let positions = positions
            .into_iter()
            .zip(&number)
            .filter(|(_, n)| n.is_some())
            .map(|(p, _)| p)
            .collect();
        Ok(Self {
            positions,
            triangles,
            accuracy,
            open,
            fins: gone.fins,
        })
    }

    /// The pairs of triangles the weld took out: two on the same three vertices that run them
    /// opposite ways, as a face two solids share corner for corner leaves. Such a pair bounds
    /// nothing. Each triangle is named by its index in the soup the mesh was welded from, the
    /// earlier first; every other triangle of a [`weld`](crate::weld)'s soup is in the mesh, in
    /// the soup's order. Empty for a mesh that no weld made (a reduced one, a part).
    #[must_use]
    pub fn fins(&self) -> &[[TriangleId; 2]] {
        &self.fins
    }

    /// How far each coordinate of a position may lie from the value it stands for: 0 for
    /// a mesh welded from exact points, the format's rounding for one read from a file
    /// that rounded them ([`crate::stl::Facets::weld`]). Recognition widens its cap and
    /// axis tests by it; at 0 they are exact as before.
    #[must_use]
    pub const fn accuracy(&self) -> Length {
        self.accuracy
    }

    /// The vertices' positions, by [`VertexId::index`].
    #[must_use]
    pub fn positions(&self) -> &[Point3] {
        &self.positions
    }

    /// The triangles, each its corners counter-clockwise about its normal.
    #[must_use]
    pub fn triangles(&self) -> &[[VertexId; 3]] {
        &self.triangles
    }

    /// Whether every edge is used by two triangles: the mesh bounds a volume.
    ///
    /// # Errors
    ///
    /// [`MeshRefusal::OpenEdge`] naming the first edge one triangle alone uses.
    pub fn check_closed(&self) -> Result<(), MeshError> {
        match self.open {
            None => Ok(()),
            Some([a, b]) => Err(MeshError::Refused(MeshRefusal::OpenEdge { a, b })),
        }
    }
}

/// The manifold check of `triangles`; the first open edge.
fn check(triangles: &[[VertexId; 3]]) -> Result<Option<[VertexId; 2]>, MeshError> {
    check_on(triangles, &mut Audit(None))
}

struct Audit<'a>(Option<(&'a mut Budget, &'a Stop)>);

impl Audit<'_> {
    fn step(&mut self) -> Result<(), MeshError> {
        if let Some((budget, stop)) = &mut self.0 {
            stop.check()?;
            budget.charge(1)?;
        }
        Ok(())
    }

    fn sorted<T: Copy + Ord>(
        &mut self,
        items: Vec<T>,
        vertices: usize,
        vertex: impl Fn(&T) -> u32,
    ) -> Result<Vec<T>, MeshError> {
        if self.0.is_none() {
            return Ok(sorted_by_vertex(items, vertices, vertex));
        }
        // Same total ordering as the counting sort. Poll between heap
        // operations even for a single vertex with very high valence.
        let mut queue = std::collections::BinaryHeap::with_capacity(items.len());
        for item in items {
            self.step()?;
            queue.push(core::cmp::Reverse(item));
        }
        let mut sorted = Vec::with_capacity(queue.len());
        while let Some(core::cmp::Reverse(x)) = queue.pop() {
            self.step()?;
            sorted.push(x);
        }
        Ok(sorted)
    }
}

fn check_on(
    triangles: &[[VertexId; 3]],
    work: &mut Audit<'_>,
) -> Result<Option<[VertexId; 2]>, MeshError> {
    // Each use of an edge: its vertices low then high, its triangle, whether the triangle
    // runs it low to high.
    let mut uses: Vec<(u32, u32, u32, bool)> = Vec::with_capacity(triangles.len() * 3);
    for (t, tri) in (0_u32..).zip(triangles) {
        work.step()?;
        for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
            uses.push((a.0.min(b.0), a.0.max(b.0), t, a < b));
        }
    }
    let vertices = if work.0.is_none() {
        vertex_count(triangles)
    } else {
        0
    };
    let uses = work.sorted(uses, vertices, |u| u.0)?;
    let mut open = None;
    for group in uses.chunk_by(|x, y| (x.0, x.1) == (y.0, y.1)) {
        work.step()?;
        match group {
            [(lo, hi, _, up)] => {
                if open.is_none() {
                    let (a, b) = if *up { (*lo, *hi) } else { (*hi, *lo) };
                    open = Some([VertexId(a), VertexId(b)]);
                }
            }
            [(_, _, _, first), (_, _, later, second)] => {
                if first == second {
                    return Err(MeshError::Refused(MeshRefusal::Winding {
                        triangle: TriangleId(*later),
                    }));
                }
            }
            [(lo, hi, ..), ..] => {
                return Err(MeshError::Refused(MeshRefusal::NonManifoldEdge {
                    a: VertexId(*lo),
                    b: VertexId(*hi),
                }));
            }
            [] => {}
        }
    }
    drop(uses);
    if work.0.is_some() && open.is_some() {
        return Ok(open);
    }
    fans(triangles, vertices, work)?;
    Ok(open)
}

/// One more than the largest vertex a triangle names.
fn vertex_count(triangles: &[[VertexId; 3]]) -> usize {
    triangles
        .iter()
        .flatten()
        .map(|v| v.index() + 1)
        .max()
        .unwrap_or(0)
}

/// `items` in ascending order, for items whose first key is `vertex`, below `vertices`: what
/// `sort_unstable` gives, by a counting sort on the vertex and a sort of each vertex's few
/// items, so in time linear in the items for a mesh of bounded valence.
pub(crate) fn sorted_by_vertex<T: Copy + Ord>(
    items: Vec<T>,
    vertices: usize,
    vertex: impl Fn(&T) -> u32,
) -> Vec<T> {
    let Some(&any) = items.first() else {
        return items;
    };
    // Where each vertex's items start; then, as they are placed, where its next one goes.
    let mut next = vec![0_usize; vertices];
    for item in &items {
        if let Some(n) = next.get_mut(vertex(item) as usize) {
            *n += 1;
        }
    }
    let mut start = 0;
    for n in &mut next {
        start += core::mem::replace(n, start);
    }
    let mut out = vec![any; items.len()];
    for item in &items {
        if let Some(n) = next.get_mut(vertex(item) as usize) {
            if let Some(slot) = out.get_mut(*n) {
                *slot = *item;
            }
            *n += 1;
        }
    }
    for run in out.chunk_by_mut(|x, y| vertex(x) == vertex(y)) {
        run.sort_unstable();
    }
    out
}

/// Whether each vertex's triangles form one fan, given every edge is used at most once
/// each way.
///
/// The triangle `(v, a, b)` gives `v` the wedge from `a` to `b`. Each directed edge has at
/// most one triangle, so at `v` each `a` starts at most one wedge and each `b` ends at most
/// one: the wedges form paths and cycles, and the vertex is manifold when they form one.
fn fans(
    triangles: &[[VertexId; 3]],
    vertices: usize,
    work: &mut Audit<'_>,
) -> Result<(), MeshError> {
    let mut wedges: Vec<(u32, u32, u32)> = Vec::with_capacity(triangles.len() * 3);
    for [p, q, r] in triangles {
        work.step()?;
        wedges.push((p.0, q.0, r.0));
        wedges.push((q.0, r.0, p.0));
        wedges.push((r.0, p.0, q.0));
    }
    let wedges = work.sorted(wedges, vertices, |w| w.0)?;
    let mut ends: Vec<u32> = Vec::new();
    for fan in wedges.chunk_by(|x, y| x.0 == y.0) {
        work.step()?;
        let Some(&(v, first, _)) = fan.first() else {
            continue;
        };
        let next = |from: u32| {
            fan.binary_search_by_key(&from, |w| w.1)
                .ok()
                .and_then(|i| fan.get(i))
                .map(|w| w.2)
        };
        // A closed fan, almost every one: the walk from any wedge comes back after all.
        let mut steps = 0;
        let mut at = Some(first);
        while steps < fan.len() && (steps == 0 || at != Some(first)) {
            work.step()?;
            at = at.and_then(next);
            steps += 1;
        }
        if steps == fan.len() && at == Some(first) {
            continue;
        }
        // Only closed meshes reach the metered fan walk. A closed fan
        // that is not a single cycle cannot be a valid boundary path.
        if work.0.is_some() {
            return Err(MeshError::Refused(MeshRefusal::NonManifoldVertex {
                vertex: VertexId(v),
            }));
        }
        // A path's start: a wedge's `a` that no wedge ends at. With none, the fan is a
        // cycle and any wedge starts it.
        ends.clear();
        ends.extend(fan.iter().map(|w| w.2));
        ends.sort_unstable();
        let mut starts = fan.iter().filter(|w| ends.binary_search(&w.1).is_err());
        let start = match (starts.next(), starts.next()) {
            (Some(s), None) => s.1,
            (None, _) => first,
            (Some(_), Some(_)) => {
                return Err(MeshError::Refused(MeshRefusal::NonManifoldVertex {
                    vertex: VertexId(v),
                }));
            }
        };
        let mut walked = 0_usize;
        let mut at = start;
        while let Some(to) = next(at) {
            walked += 1;
            at = to;
            if at == start || walked > fan.len() {
                break;
            }
        }
        if walked != fan.len() {
            return Err(MeshError::Refused(MeshRefusal::NonManifoldVertex {
                vertex: VertexId(v),
            }));
        }
    }
    Ok(())
}

#[cfg(test)]
mod closed_import {
    use super::*;

    #[test]
    fn closed_import_matches_exact_weld_and_every_cutoff_is_observed() -> Result<(), MeshError> {
        let [a, b, c, d] =
            [[0., -0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]].map(Point3::from_array);
        let soup = [[a, c, b], [a, b, d], [a, d, c], [b, c, d]];
        let expected = crate::weld(&soup, crate::Weld::Exact, &scx_brep::Document::default())?;
        let stop = Stop::new();
        let mut work = Budget::unlimited();
        assert_eq!(
            TriMesh::weld_closed_exact(&soup, &mut work, &stop)?,
            expected
        );
        for limit in 0..work.used() {
            let mut cut = Budget::new(limit);
            assert!(matches!(
                TriMesh::weld_closed_exact(&soup, &mut cut, &stop),
                Err(MeshError::Exhausted(_))
            ));
            assert_eq!(cut.used(), limit + 1);
        }
        assert!(matches!(
            TriMesh::weld_closed_exact(&soup[..3], &mut work, &stop),
            Err(MeshError::Refused(MeshRefusal::OpenEdge { .. }))
        ));
        // Two shells that share only the corner `a`: each edge has two uses, `a` two fans.
        let far = soup.map(|t| t.map(|p| Point3::new(-p.x, -p.y, -p.z)));
        let pinched = [soup, far].concat();
        for r in [
            TriMesh::weld_closed_exact(&pinched, &mut work, &stop),
            crate::weld(&pinched, crate::Weld::Exact, &scx_brep::Document::default()),
        ] {
            assert!(matches!(
                r,
                Err(MeshError::Refused(MeshRefusal::NonManifoldVertex {
                    vertex: VertexId(0)
                }))
            ));
        }
        stop.set();
        assert_eq!(
            TriMesh::weld_closed_exact(&soup, &mut work, &stop),
            Err(MeshError::Stopped)
        );
        Ok(())
    }
}
