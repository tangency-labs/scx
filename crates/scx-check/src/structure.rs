// Written for solidcorex. Apache-2.0.
//! The structure pass `contract` and `check` share (research 74 §18): the two questions of
//! structure that neither `Draft::finish` nor the contract's other tests answer.
//!
//! - **Vertex manifoldness.** A vertex is manifold when the faces round it form one piece:
//!   its *link* is connected ([`pinched`], kept in scx-brep, where the operations' warning asks
//!   the same). The link has a node for each end of an edge at the vertex
//!   (an edge, and which of its two ends) and an arc for each corner of a face there (a use
//!   ending at the vertex, and the next use of its loop that is not a collapsed point, which
//!   joins the two nodes the corner touches). One block's corner is a circle, a sheet's
//!   border vertex a path, a cone's apex a loop on one node: each is one piece. Two solids
//!   that touch at one vertex, two sheets that meet at one, and a face that touches itself
//!   at one are two pieces. A wire edge ending there is a node with no arc, so it is a piece
//!   of its own. `finish` proves the loops are connected and checks each edge's fins agree
//!   about the sides between them; neither looks at what meets at a vertex across shells or
//!   across a face's own corners, and the contract's edge test (two fins per edge) refuses
//!   only the bodies whose pinch is also an edge.
//! - **Solid or sheet.** Each face has a region on each side. A face between a solid and a
//!   non-solid bounds material; one between two non-solids is a sheet; one between two
//!   solids is inside material. `finish` accepts all three; [`Class`] says which the body
//!   has.
//!
//! The pass reads the records only: no geometry, no budget, one walk over the uses.

use std::collections::BTreeMap;

use scx_base::union_find;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, Fin, ShellId, Use};
use scx_num::frame::Sense;

pub use scx_brep::{Pinch, pinched};

/// What a body is made of, by the regions on the two sides of its faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Class {
    /// No face.
    Empty,
    /// Every face has a solid on one side and a non-solid on the other.
    Solid,
    /// Every face has a non-solid on both sides: a surface body, open or closed.
    Sheet,
    /// Faces of more than one of those kinds, or a face with a solid on both sides.
    Mixed,
}

impl Class {
    /// A stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Empty => "empty",
            Self::Solid => "solid",
            Self::Sheet => "sheet",
            Self::Mixed => "mixed",
        }
    }
}

/// The end of the use's edge that the use starts at (`0`) or ends at (`1`), in the edge's own
/// sense.
const fn ends_at(sense: Sense, end_of_use: bool) -> u8 {
    match (sense, end_of_use) {
        (Sense::Forward, false) | (Sense::Reversed, true) => 0,
        (Sense::Forward, true) | (Sense::Reversed, false) => 1,
    }
}

/// Whether the use is of a collapsed edge (a point).
fn collapsed(u: Use<'_>) -> bool {
    matches!(u.edge().shape(), EdgeShape::Collapsed)
}

/// The body's [`Class`], and each shell of a solid region that has a face with a solid on its
/// other side too (material on both sides of that face), in id order.
pub(crate) fn classify(body: &Brep) -> (Class, Vec<ShellId>) {
    let (mut bounding, mut sheet, mut inside) = (false, false, false);
    let mut shells = Vec::new();
    for f in body.faces() {
        let (front, back) = (f.shell(FaceSide::Front), f.shell(FaceSide::Back));
        match (front.region().is_solid(), back.region().is_solid()) {
            (true, true) => {
                inside = true;
                shells.extend([front.id(), back.id()]);
            }
            (false, false) => sheet = true,
            _ => bounding = true,
        }
    }
    shells.sort_unstable();
    shells.dedup();
    let class = match (bounding, sheet, inside) {
        (false, false, false) => Class::Empty,
        (true, false, false) => Class::Solid,
        (false, true, false) => Class::Sheet,
        _ => Class::Mixed,
    };
    (class, shells)
}

/// A closed surface of the body whose Euler count is odd (row `PF1801`): no closed
/// orientable surface has one, so its records are no surface. `PF1770`'s union is not one:
/// its two copies of an edge end at a vertex whose link on the surface is in two pieces (a
/// surface touching itself there, even); the copies are
/// [`Finding::EdgesWithinCoincidence`](crate::Finding::EdgesWithinCoincidence) and the
/// vertex [`Finding::VertexNotManifold`](crate::Finding::VertexNotManifold).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) struct OddSurface {
    /// The surface's lowest face.
    pub(crate) face: FaceId,
    /// Its vertices, counted once per piece of each one's link on it.
    pub(crate) vertices: usize,
    /// Its edges with a curve.
    pub(crate) edges: usize,
    /// Its faces.
    pub(crate) faces: usize,
    /// Its faces' loops, point loops included.
    pub(crate) loops: usize,
}

/// The closed surfaces of `body` whose Euler count is odd, by lowest face (row `PF1801`).
///
/// A surface here is a set of faces joined across edges, each edge resolved into its
/// manifold copies: a two-fin edge is one copy joining its two faces, and an edge of `2k`
/// fins in radial order with solid and void sectors by turns is `k` copies, each joining
/// the two fins round one solid sector (the body's skin pulled apart there, as a solid's
/// boundary is). A surface whose every edge copy has its two faces in it is closed, and
/// the body's faces bound regions, so it is orientable: its Euler characteristic is even.
/// A face of `L` loops (a point loop counted) on a surface of genus `g` is open of
/// characteristic `2 - 2g - L`, so the surface's is `V - E + sum(2 - 2g - L)`, of the
/// parity of `V - E + L` whatever each face's surface (a torus face with no loop counts
/// `2` for `0`). `E` counts the edge copies with a curve: a collapsed edge is a point of
/// its face's boundary, not a cell. `V` counts each vertex once per piece of its link on
/// the surface ([`pinched`]'s link, its nodes the copies' ends), and a point loop's vertex
/// once: a solid touching itself at a vertex is that many vertices of the surface, as its
/// manifold is. A surface through an edge of one fin or an odd count, or of fins not solid
/// and void by turns (a sheet's border, a stack), is not counted.
///
/// Records only: one walk over the uses and the fins, `O(n log n)`.
pub(crate) fn odd_surfaces(body: &Brep) -> Vec<OddSurface> {
    let mut all = closed_surfaces(body);
    all.retain(|s| (s.vertices + s.loops + s.edges) % 2 == 1);
    all
}

/// Every closed surface of `body` with its counts, by lowest face ([`odd_surfaces`]).
fn closed_surfaces(body: &Brep) -> Vec<OddSurface> {
    // perf: every table is dense, by the ids' own numbers or by the copies' places in one run, as this is
    // asked at every feature and of the whole body: whether a surface is odd hangs on all of it.
    let n = body.face_slots();
    let mut root: Vec<usize> = (0..n).collect();
    let mut bad = vec![false; n];
    // The copies of the edges with a curve in one run, each edge's in radial order from its `first`: a face
    // of each, `None` for the one of an edge not resolved (its faces' surfaces are then not counted).
    let mut copies: Vec<Option<usize>> = Vec::with_capacity(body.edge_slots());
    let mut first = vec![0_usize; body.edge_slots()];
    // Which of its edge's copies a fin is on, for an edge of more than one.
    let mut copy: BTreeMap<(EdgeId, FaceId, u8), usize> = BTreeMap::new();
    for e in body.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        if let Some(at) = first.get_mut(e.id().index()) {
            *at = copies.len();
        }
        let k = e.fins().len();
        if k == 2 {
            let mut faces = e.fins().map(|f| f.face.index());
            let (a, b) = (faces.next(), faces.next());
            if let (Some(a), Some(b)) = (a, b) {
                union_find::join(&mut root, a, b);
            }
            copies.push(a);
            continue;
        }
        let fins: Vec<Fin> = e.fins().collect();
        let after = |f: &Fin| {
            let side = match f.sense {
                Sense::Forward => FaceSide::Front,
                Sense::Reversed => FaceSide::Back,
            };
            body.face(f.face)
                .is_some_and(|face| face.shell(side).region().is_solid())
        };
        let solid: Vec<bool> = fins.iter().map(after).collect();
        let turns =
            k >= 4 && k.is_multiple_of(2) && (0..k).all(|i| solid.get(i) != solid.get((i + 1) % k));
        if !turns {
            for f in &fins {
                if let Some(b) = bad.get_mut(f.face.index()) {
                    *b = true;
                }
            }
            copies.push(None);
            continue;
        }
        // Round each solid sector: after fin `i`, counter-clockwise.
        let starts = (0..k).filter(|&i| solid.get(i) == Some(&true));
        for (c, i) in starts.enumerate() {
            let (Some(a), Some(b)) = (fins.get(i), fins.get((i + 1) % k)) else {
                continue;
            };
            for f in [a, b] {
                copy.insert((e.id(), f.face, f.sense as u8), c);
            }
            union_find::join(&mut root, a.face.index(), b.face.index());
            copies.push(Some(a.face.index()));
        }
    }
    // The node of the end of the use's copy that the use starts at, or ends at.
    let node = |u: Use<'_>, end_of_use: bool| {
        let e = u.edge().id();
        let nth = if copy.is_empty() {
            None
        } else {
            copy.get(&(e, u.face().id(), u.sense() as u8)).copied()
        };
        let at = first.get(e.index()).copied().unwrap_or(0) + nth.unwrap_or(0);
        2 * at + usize::from(ends_at(u.sense(), end_of_use))
    };
    let mut counts = vec![[0_usize; 4]; n];
    let mut add = |r: usize, what: usize| {
        if let Some(x) = counts.get_mut(r).and_then(|c| c.get_mut(what)) {
            *x += 1;
        }
    };
    let [v, e, f, l] = [0, 1, 2, 3];
    // The links of all vertices at once: a copy's end is at one vertex, so no arc joins two links.
    let mut link: Vec<usize> = (0..2 * copies.len()).collect();
    let mut seen = vec![false; link.len()];
    for face in body.faces() {
        let i = face.id().index();
        let r = union_find::root(&mut root, i);
        add(r, f);
        for lp in face.loops() {
            add(r, l);
            let mut kept = lp.uses().filter(|&u| !collapsed(u));
            let Some(start) = kept.next() else {
                add(r, v);
                continue;
            };
            let mut last = start;
            for u in kept.chain([start]) {
                let corner = [node(last, true), node(u, false)];
                for at in corner {
                    if let Some(s) = seen.get_mut(at) {
                        *s = true;
                    }
                }
                union_find::join(&mut link, corner[0], corner[1]);
                last = u;
            }
        }
        if bad.get(i) == Some(&true)
            && let Some(b) = bad.get_mut(r)
        {
            *b = true;
        }
    }
    for face in copies.iter().flatten() {
        add(union_find::root(&mut root, *face), e);
    }
    for (k, _) in seen.iter().enumerate().filter(|(_, s)| **s) {
        if union_find::root(&mut link, k) == k
            && let Some(face) = copies.get(k / 2).copied().flatten()
        {
            add(union_find::root(&mut root, face), v);
        }
    }
    body.faces()
        .filter(|face| {
            let i = face.id().index();
            union_find::root(&mut root, i) == i && bad.get(i) == Some(&false)
        })
        .filter_map(|face| {
            let [vertices, edges, faces, loops] = *counts.get(face.id().index())?;
            Some(OddSurface {
                face: face.id(),
                vertices,
                edges,
                faces,
                loops,
            })
        })
        .collect()
}

#[cfg(test)]
mod tests;
