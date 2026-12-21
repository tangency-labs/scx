// Written for solidcorex. Apache-2.0.
//! The structure pass `contract` and `check` share (research 74 §18): the two questions of
//! structure that neither `Draft::finish` nor the contract's other tests answer.
//!
//! - **Vertex manifoldness.** A vertex is manifold when the faces round it form one piece:
//!   its *link* is connected. The link has a node for each end of an edge at the vertex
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

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, FaceSide, Fin, ShellId, Use, VertexId};
use scx_num::frame::Sense;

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

/// A vertex whose link is in more than one piece.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Pinch {
    /// The vertex.
    pub vertex: VertexId,
    /// The pieces its link falls into, at least two.
    pub pieces: usize,
}

/// A node of a vertex's link: one end of an edge there (`0` is the edge's start).
type Node = (EdgeId, u8);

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

/// The vertices whose link is not connected, in id order. A vertex with no corner (a wire's
/// or a lone one) is not examined.
pub fn pinched(body: &Brep) -> Vec<Pinch> {
    let mut arcs: BTreeMap<VertexId, Vec<(Node, Node)>> = BTreeMap::new();
    for f in body.faces() {
        for lp in f.loops() {
            let uses: Vec<Use<'_>> = lp.uses().filter(|&u| !collapsed(u)).collect();
            for (i, &u) in uses.iter().enumerate() {
                // The next use that is not a point: collapsed uses sit at one vertex.
                let Some(&next) = uses.get((i + 1) % uses.len()) else {
                    continue;
                };
                arcs.entry(u.end().id()).or_default().push((
                    (u.edge().id(), ends_at(u.sense(), true)),
                    (next.edge().id(), ends_at(next.sense(), false)),
                ));
            }
        }
    }
    let mut wires: BTreeMap<VertexId, Vec<Node>> = BTreeMap::new();
    for s in body.shells() {
        for e in s.wires() {
            if matches!(e.shape(), EdgeShape::Collapsed) {
                continue;
            }
            for (i, v) in e.ends().into_iter().enumerate() {
                wires.entry(v).or_default().push((e.id(), u8::from(i == 1)));
            }
        }
    }
    let mut out = Vec::new();
    for (vertex, arcs) in arcs {
        let mut nodes: Vec<Node> = arcs.iter().flat_map(|&(a, b)| [a, b]).collect();
        nodes.extend(wires.get(&vertex).into_iter().flatten().copied());
        nodes.sort_unstable();
        nodes.dedup();
        let at = |n: Node| nodes.binary_search(&n).unwrap_or(0);
        let mut root: Vec<usize> = (0..nodes.len()).collect();
        for &(a, b) in &arcs {
            let (ra, rb) = (find(&mut root, at(a)), find(&mut root, at(b)));
            if ra != rb
                && let Some(slot) = root.get_mut(ra.max(rb))
            {
                *slot = ra.min(rb);
            }
        }
        let pieces = (0..nodes.len())
            .filter(|&i| find(&mut root, i) == i)
            .count();
        if pieces > 1 {
            out.push(Pinch { vertex, pieces });
        }
    }
    out
}

/// The union-find root of `i`, flattening the path.
fn find(root: &mut [usize], mut i: usize) -> usize {
    while let Some(&p) = root.get(i) {
        if p == i {
            break;
        }
        let up = root.get(p).copied().unwrap_or(p);
        if let Some(slot) = root.get_mut(i) {
            *slot = up;
        }
        i = up;
    }
    i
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

/// A node of a link on a surface: one end (`0` the start) of one copy of an edge.
type CopyEnd = (EdgeId, usize, u8);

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
    let faces: Vec<FaceId> = body.faces().map(Face::id).collect();
    let index: BTreeMap<FaceId, usize> = faces.iter().enumerate().map(|(i, &f)| (f, i)).collect();
    let n = faces.len();
    let mut root: Vec<usize> = (0..n).collect();
    let mut bad = vec![false; n];
    // Each fin's copy of its edge: the edge's copies in radial order, `None` for an edge not
    // resolved (its faces' surfaces are then not counted).
    let mut copy: BTreeMap<(EdgeId, FaceId, u8), usize> = BTreeMap::new();
    let mut copies: BTreeMap<(EdgeId, usize), Vec<usize>> = BTreeMap::new();
    let mut open: Vec<usize> = Vec::new();
    for e in body.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) {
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
        let k = fins.len();
        let turns = k == 2
            || (k >= 4
                && k.is_multiple_of(2)
                && (0..k).all(|i| solid.get(i) != solid.get((i + 1) % k)));
        if !turns {
            open.extend(fins.iter().filter_map(|f| index.get(&f.face).copied()));
            continue;
        }
        // Round each solid sector (after fin `i`, counter-clockwise), or the one pair.
        let starts: Vec<usize> = if k == 2 {
            vec![0]
        } else {
            (0..k).filter(|&i| solid.get(i) == Some(&true)).collect()
        };
        for (c, &i) in starts.iter().enumerate() {
            for j in [i, (i + 1) % k] {
                if let Some(f) = fins.get(j) {
                    copy.insert((e.id(), f.face, f.sense as u8), c);
                    if let Some(&x) = index.get(&f.face) {
                        copies.entry((e.id(), c)).or_default().push(x);
                    }
                }
            }
        }
    }
    for &i in &open {
        if let Some(b) = bad.get_mut(i) {
            *b = true;
        }
    }
    for at in copies.values() {
        if let [a, b] = at[..] {
            let (ra, rb) = (find(&mut root, a), find(&mut root, b));
            if let Some(slot) = root.get_mut(ra.max(rb)) {
                *slot = ra.min(rb);
            }
        }
    }
    let copy_of = |u: Use<'_>| {
        copy.get(&(u.edge().id(), u.face().id(), u.sense() as u8))
            .copied()
            .unwrap_or(0)
    };
    let (mut v, mut e, mut f, mut l) = (
        vec![0usize; n],
        vec![0usize; n],
        vec![0usize; n],
        vec![0usize; n],
    );
    let mut arcs: BTreeMap<VertexId, Vec<(CopyEnd, CopyEnd)>> = BTreeMap::new();
    for (i, face) in body.faces().enumerate() {
        let r = find(&mut root, i);
        let add = |c: &mut Vec<usize>, k: usize| {
            if let Some(x) = c.get_mut(r) {
                *x += k;
            }
        };
        add(&mut f, 1);
        for lp in face.loops() {
            add(&mut l, 1);
            let kept: Vec<Use<'_>> = lp.uses().filter(|&u| !collapsed(u)).collect();
            if kept.is_empty() {
                add(&mut v, 1);
                continue;
            }
            for (k, &u) in kept.iter().enumerate() {
                let Some(&next) = kept.get((k + 1) % kept.len()) else {
                    continue;
                };
                arcs.entry(u.end().id()).or_default().push((
                    (u.edge().id(), copy_of(u), ends_at(u.sense(), true)),
                    (
                        next.edge().id(),
                        copy_of(next),
                        ends_at(next.sense(), false),
                    ),
                ));
            }
        }
        if bad.get(i).copied().unwrap_or(false)
            && let Some(b) = bad.get_mut(r)
        {
            *b = true;
        }
    }
    let surface_of = |key: (EdgeId, usize), root: &mut Vec<usize>| {
        copies
            .get(&key)
            .and_then(|at| at.first())
            .map(|&i| find(root, i))
    };
    for &key in copies.keys() {
        if let Some(r) = surface_of(key, &mut root)
            && let Some(x) = e.get_mut(r)
        {
            *x += 1;
        }
    }
    for arcs in arcs.values() {
        let mut nodes: Vec<CopyEnd> = arcs.iter().flat_map(|&(a, b)| [a, b]).collect();
        nodes.sort_unstable();
        nodes.dedup();
        let at = |n| nodes.binary_search(&n).unwrap_or(0);
        let mut link: Vec<usize> = (0..nodes.len()).collect();
        for &(a, b) in arcs {
            let (ra, rb) = (find(&mut link, at(a)), find(&mut link, at(b)));
            if let Some(slot) = link.get_mut(ra.max(rb)) {
                *slot = ra.min(rb);
            }
        }
        for (k, &(edge, c, _)) in nodes.iter().enumerate() {
            if find(&mut link, k) == k
                && let Some(r) = surface_of((edge, c), &mut root)
                && let Some(x) = v.get_mut(r)
            {
                *x += 1;
            }
        }
    }
    (0..n)
        .filter(|&i| find(&mut root, i) == i && !bad.get(i).copied().unwrap_or(true))
        .filter_map(|i| {
            let [vi, ei, fi, li] = [&v, &e, &f, &l].map(|c| c.get(i).copied().unwrap_or(0));
            let face = *faces.get(i)?;
            ((vi + li + ei) % 2 == 1).then_some(OddSurface {
                face,
                vertices: vi,
                edges: ei,
                faces: fi,
                loops: li,
            })
        })
        .collect()
}
