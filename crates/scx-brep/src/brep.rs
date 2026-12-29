// Written for solidcorex. Apache-2.0.
//! The finished body (01 §2.3): immutable, shared, stamped with its resolution.
//!
//! A `Brep` is reached only through [`Draft::finish`], which proved every reference
//! resolves, so its views answer records where a draft's answer options. Cloning one bumps
//! reference counts; editing one starts a [`Draft`] that shares every table until it writes.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_num::cert::{Basis, Recorded};
use scx_num::extent3d::Extent3d;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;

use crate::body::{BodyCells, FaceTree, Seed};
use crate::draft::Draft;
use crate::id::{EdgeId, Entity, FaceId, IdMap, RegionId, ShellId, VertexId};
use crate::line_piece::LinePiece;
use crate::op::{Removed, owing};
use crate::record::{EdgeAdj, EdgeGeom, EdgeShape, FaceRecord, FaceSide, ShellRecord};
use crate::table::{Id, Table};
use crate::tables::Tables;
use crate::view::{At, Body, Edge, Face, Finished, Region, Shell, Stage, Use, Vertex};

/// A finished body.
///
/// Beside its tables it keeps its body cells (research 63 §6.9): vertex stars, shells'
/// faces, boxes, filled on first read and shared by its clones. Reads take `&Brep`.
#[derive(Debug, Clone)]
pub struct Brep {
    t: Tables,
    resolution: Resolution,
    cells: Arc<BodyCells>,
    /// Whether its closed shells' sides hold: checked by `finish`, or carried by
    /// [`Draft::finish_sides_carried`] from bodies whose sides hold
    /// ([`Draft::finish_unoriented`] neither checks nor carries them).
    oriented: bool,
}

impl Brep {
    pub(crate) fn from_tables(t: Tables, resolution: Resolution, oriented: bool) -> Self {
        Self {
            t,
            resolution,
            cells: Arc::default(),
            oriented,
        }
    }

    /// A body finished from a draft of another, whose boxes start from `seed`.
    pub(crate) fn from_tables_seeded(
        t: Tables,
        resolution: Resolution,
        seed: Option<Seed>,
        oriented: bool,
    ) -> Self {
        Self {
            t,
            resolution,
            cells: Arc::new(BodyCells::seeded(seed)),
            oriented,
        }
    }

    /// Whether the closed shells' sides were checked by [`Draft::finish`]
    /// or carried from such bodies by [`Draft::finish_sides_carried`].
    /// False means the orientation is unknown, as after [`Draft::finish_unoriented`].
    #[must_use]
    pub const fn sides_hold(&self) -> bool {
        self.oriented
    }

    fn at(&self) -> At<'_, Finished> {
        At::finished(
            &self.t,
            Body {
                cells: &self.cells,
                resolution: self.resolution,
            },
        )
    }

    /// The resolution the body was finished under: an accuracy of `None` means within it.
    #[must_use]
    pub const fn resolution(&self) -> Resolution {
        self.resolution
    }

    /// A draft sharing every table with this body until it writes one.
    #[must_use]
    pub fn edit(&self) -> Draft {
        Draft::from_body(
            self.t.clone(),
            self.resolution,
            Arc::clone(&self.cells),
            self.oriented,
        )
    }

    /// An edit starting with every entity but the outside region removed.
    /// New ids follow all old slots, including deleted ones. Body notes
    /// and omitted features carry over. Removed faces, edges and vertices
    /// can still be named as origins by [`Draft::derive`].
    #[must_use]
    pub fn edit_empty(&self) -> Draft {
        Draft::replacing(&self.t)
    }

    /// A draft of this body that writes in place wherever the body held the only reference.
    #[must_use]
    pub fn into_draft(self) -> Draft {
        Draft::from_body(self.t, self.resolution, self.cells, self.oriented)
    }

    /// The same body with its ids renumbered densely, keeping their order, and how. A body
    /// with no empty slot keeps every id. Never done implicitly (01 §2.2).
    #[must_use]
    pub fn compact(&self) -> (Self, IdMap) {
        self.compact_with(false)
    }

    /// Compact for an incremental consumer. A table with n live entries
    /// keeps every live id below n. Fill its holes with the remaining
    /// entries in ascending id order. This minimises the number of ids
    /// that change, so distant edits can reuse face records and meshes.
    /// Use [`Self::compact`] if relative order must be preserved.
    #[must_use]
    pub fn compact_preserving_ids(&self) -> (Self, IdMap) {
        self.compact_with(true)
    }

    fn compact_with(&self, preserve: bool) -> (Self, IdMap) {
        let map = IdMap {
            regions: renumber(preserve, &self.t.regions),
            shells: renumber(preserve, &self.t.shells),
            faces: renumber(preserve, &self.t.faces),
            edges: renumber(preserve, &self.t.edges),
            vertices: renumber(preserve, &self.t.vertices),
        };
        if map.is_identity() {
            return (self.clone(), map);
        }
        let region = |r| Finished::look(map.region(r));
        let shell = |s| Finished::look(map.shell(s));
        let face = |f| Finished::look(map.face(f));
        let edge = |e| Finished::look(map.edge(e));
        let vertex = |v| Finished::look(map.vertex(v));
        let mut t = Tables {
            regions: rebuilt(preserve, &self.t.regions, Clone::clone),
            shells: rebuilt(preserve, &self.t.shells, |s: &ShellRecord| {
                let mut s = s.clone();
                s.region = region(s.region);
                s.wires.iter_mut().for_each(|e| *e = edge(*e));
                s.lone_vertices.iter_mut().for_each(|v| *v = vertex(*v));
                s
            }),
            faces: rebuilt(preserve, &self.t.faces, |f: &Arc<FaceRecord>| {
                if f.sides.map(shell) == f.sides
                    && f.loops
                        .iter()
                        .flat_map(|lp| &lp.uses)
                        .all(|u| edge(u.edge) == u.edge)
                {
                    return Arc::clone(f);
                }
                let mut f = FaceRecord::clone(f);
                f.sides = f.sides.map(shell);
                for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    u.edge = edge(u.edge);
                }
                Arc::new(f)
            }),
            edges: rebuilt(preserve, &self.t.edges, |g: &EdgeGeom| {
                let mut g = g.clone();
                g.ends = g.ends.map(vertex);
                g
            }),
            adjacency: rebuilt(preserve, &self.t.adjacency, |a: &EdgeAdj| {
                let mut a = a.clone();
                a.fins.iter_mut().for_each(|fin| fin.face = face(fin.face));
                a
            }),
            vertices: rebuilt(preserve, &self.t.vertices, Clone::clone),
            left_out: self.t.left_out.clone(),
            noted: self.t.noted.clone(),
        };
        if let Some(left) = &mut t.left_out {
            for x in left.along_mut() {
                x.edges.iter_mut().for_each(|e| *e = edge(*e));
            }
        }
        (Self::from_tables(t, self.resolution, self.oriented), map)
    }

    /// The region `id`.
    #[must_use]
    pub fn region(&self, id: RegionId) -> Option<Region<'_>> {
        self.at().region(id)
    }

    /// The shell `id`.
    #[must_use]
    pub fn shell(&self, id: ShellId) -> Option<Shell<'_>> {
        self.at().shell(id)
    }

    /// The face `id`.
    #[must_use]
    pub fn face(&self, id: FaceId) -> Option<Face<'_>> {
        self.at().face(id)
    }

    /// The edge `id`.
    #[must_use]
    pub fn edge(&self, id: EdgeId) -> Option<Edge<'_>> {
        self.at().edge(id)
    }

    /// The vertex `id`.
    #[must_use]
    pub fn vertex(&self, id: VertexId) -> Option<Vertex<'_>> {
        self.at().vertex(id)
    }

    /// The outside region: always there.
    #[must_use]
    pub fn outside(&self) -> Region<'_> {
        Finished::look(self.at().region(RegionId::OUTSIDE))
    }

    /// The features the operations making this body left out: those thinner than the
    /// resolution (12-10 sub-resolution ruling (a), (d)), and a narrow flat a round asked
    /// across it took whole ([`Removal::Rounded`](crate::op::Removal::Rounded), bound 0: its
    /// result is exact). Each with its area and the bound it puts
    /// on how far the body's volume may stand from the exact one ([`Removed`]), in the order
    /// they were left out. A body made from a draft of another carries that body's list on
    /// (an operation's result answers for every feature left out on its way). An operation
    /// whose result is built from several bodies, or afresh from one, carries the list of
    /// each body it is built from, in operand order ([`Draft::carry`], PF2821): the
    /// Boolean's, the intersection's wire, the section, the stitch, the sew. A body read only
    /// as a reference (a split's, trim's or imprint's tool, a squeeze's or a narrowing's other
    /// operand, a law strip's stop) is not carried: its features are not in the result. Empty for a body nothing was left out
    /// of. Saved and reloaded with the body (`scx-record`, format 15; `Rounded` from 16).
    ///
    /// [`Draft::carry`]: crate::Draft::carry
    #[must_use]
    pub fn removed(&self) -> &[Removed] {
        self.t.removed()
    }

    /// The contact the `i`th of [`Brep::removed`] was collapsed into (row PF6251: a neck between
    /// two solids, into the line they meet along), as the operation that left it out read it:
    /// the bounded piece of the line, so an operation that takes the line apart can tell whether
    /// it filled that contact, and drop its record and no other. It moves with the body and no edit makes it longer. `None`
    /// where the feature names no contact, or no edge along it is left with both the walls it was
    /// noted between, or the body was stretched one way since: where it came from, or how wide it
    /// stands, is not known, and it is kept as it is. Saved and reloaded with the body (`scx-record`,
    /// format 27).
    #[must_use]
    pub fn removed_on(&self, i: usize) -> Option<LinePiece> {
        let mut along = self.t.along().iter();
        along.find(|x| x.feature == i).map(|x| x.piece)
    }

    /// The edges of this body along the contact of [`Brep::removed_on`], ascending: at least one
    /// where there is a contact. Each runs along some of it, and may run past it: the ids follow
    /// the edges through an edit (a merge's survivor, a split's pieces) and from an operand
    /// carried by [`Draft::carry_operand`], and an edge that no longer shares a part of the
    /// contact is not named.
    ///
    /// [`Draft::carry_operand`]: crate::Draft::carry_operand
    pub fn removed_along(&self, i: usize) -> impl Iterator<Item = EdgeId> + '_ {
        let along = self.t.along().iter().filter(move |x| x.feature == i);
        along.flat_map(|x| x.edges.iter().copied())
    }

    /// The sampled decisions and retries the operations making this body took, each once, in
    /// the order first noted (row PF3476): every [`Basis::Sampled`] note (a retry,
    /// [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry) or `ScxRetry`, or a ported pin method
    /// noted at body level) and every [`Basis::Decided`] note (a decision site's sampled arm)
    /// an operation settled on it ([`crate::op::settle`]), whatever entity the note was placed
    /// on and whether that entity is still there. A note is a fact about how the body was made,
    /// not about one entity: an operation that rebuilds or cuts away the edge a note was placed
    /// on keeps the note here, so [`crate::op::marked`] still warns of it. Carried as
    /// [`Brep::removed`] is: by a draft of the body, by [`Draft::carry`] for a result built
    /// afresh or from several bodies, and, for an operation run inside another, by the outer
    /// operation's settle ([`crate::op::Scratch::owed_mark`]). Deferred proofs are not listed:
    /// they are bounds a later proof may discharge on the entities that carry them
    /// ([`crate::op::deferred`]). Empty for a body built under [`Proofs::Prove`] with no retry.
    /// Saved and reloaded with the body (`scx-record`, format 18).
    ///
    /// [`Draft::carry`]: crate::Draft::carry
    /// [`Proofs::Prove`]: scx_num::cert::Proofs::Prove
    #[must_use]
    pub fn noted(&self) -> &[Basis] {
        self.t.noted()
    }

    /// The live regions in id order, the outside first.
    pub fn regions(
        &self,
    ) -> impl ExactSizeIterator<Item = Region<'_>> + DoubleEndedIterator + Clone {
        self.at().regions()
    }

    /// The live shells in id order.
    pub fn shells(&self) -> impl ExactSizeIterator<Item = Shell<'_>> + DoubleEndedIterator + Clone {
        self.at().shells()
    }

    /// The live faces in id order.
    pub fn faces(&self) -> impl ExactSizeIterator<Item = Face<'_>> + DoubleEndedIterator + Clone {
        self.at().faces()
    }

    /// The live edges in id order.
    pub fn edges(&self) -> impl ExactSizeIterator<Item = Edge<'_>> + DoubleEndedIterator + Clone {
        self.at().edges()
    }

    /// The unique face whose support is not represented by a plane, if
    /// exactly one exists. Includes flat spline nets. This is a structural
    /// filter for analytic tools, independent of material and free edges.
    /// The face index collects it during the normal box pass.
    #[must_use]
    pub fn single_nonplanar_face(&self) -> Option<Face<'_>> {
        self.face(
            self.cells
                .boxes(&self.t, self.resolution)
                .single_nonplanar?,
        )
    }

    /// Consistent front for comparing adjacent bends. On a solid this points
    /// out of material. On a sheet it is a convention, **not** a material
    /// classification: the first plane in each connected component (otherwise
    /// its first face) sets the reference. Reversing the entire sheet reverses
    /// that reference too. Absent for ambiguous or nonorientable components.
    ///
    /// The immutable body shares the orientation walk across all edge queries.
    #[must_use]
    pub fn oriented_front(&self, id: FaceId) -> Option<FaceSide> {
        let face = self.face(id)?;
        let a = face.shell(FaceSide::Front);
        let b = face.shell(FaceSide::Back);
        match (a.region().is_solid(), b.region().is_solid()) {
            (true, false) => Some(FaceSide::Back),
            (false, true) => Some(FaceSide::Front),
            (false, false) if a.id() == b.id() => self
                .cells
                .sheet_fronts
                .get_or_init(|| self.sheet_fronts())
                .get(id.index())
                .copied()
                .flatten(),
            _ => None,
        }
    }

    fn sheet_fronts(&self) -> Vec<Option<FaceSide>> {
        let mut sides = vec![None; self.face_slots()];
        let mut bad = Vec::new();
        // Start on planes first, independent of which edge was picked.
        for root in self
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
            .chain(self.faces())
        {
            if root.shell(FaceSide::Front).id() != root.shell(FaceSide::Back).id() {
                continue;
            }
            let Some(slot) = sides.get_mut(root.id().index()) else {
                continue;
            };
            if slot.is_some() {
                continue;
            }
            *slot = Some(FaceSide::Front);
            let mut queue = vec![(root.id(), FaceSide::Front)];
            let mut i = 0;
            let mut valid = true;
            while let Some(&(id, side)) = queue.get(i) {
                i += 1;
                let Some(f) = self.face(id) else {
                    valid = false;
                    continue;
                };
                for u in f.uses() {
                    let mut fins = u.edge().fins();
                    let (Some(a), Some(b)) = (fins.next(), fins.next()) else {
                        continue;
                    };
                    if fins.next().is_some() {
                        valid = false;
                        continue;
                    }
                    let other = if a.face == id { b.face } else { a.face };
                    // Equal fin senses require opposite surface normals.
                    let expected = if a.sense == b.sense {
                        side.other()
                    } else {
                        side
                    };
                    if let Some(slot) = sides.get_mut(other.index()) {
                        if let Some(old) = *slot {
                            valid &= old == expected;
                        } else {
                            *slot = Some(expected);
                            queue.push((other, expected));
                        }
                    }
                }
            }
            if !valid {
                bad.extend(queue.into_iter().map(|(f, _)| f));
            }
        }
        for f in bad {
            if let Some(slot) = sides.get_mut(f.index()) {
                *slot = None;
            }
        }
        sides
    }

    /// The sheet of this body's faces but `gone`: those faces removed, with the edges no
    /// other face uses and the vertices left on no edge, and every region void. What is left
    /// bounds no material (a lamina, or a sheet with free edges) and keeps its records' ids.
    ///
    /// # Errors
    ///
    /// [`Unfinished`] where what is left does not finish under `doc`.
    pub fn without_faces(
        &self,
        gone: &[FaceId],
        doc: &crate::Document,
    ) -> Result<Self, Box<crate::Unfinished>> {
        let without: BTreeSet<FaceId> = gone.iter().copied().collect();
        // in id order, as the edges are
        let orphan: Vec<EdgeId> = self
            .edges()
            .filter(|e| e.fins().all(|f| without.contains(&f.face)))
            .map(Edge::id)
            .collect();
        let lone: Vec<VertexId> = self
            .vertices()
            .filter(|v| v.edges().all(|e| orphan.binary_search(&e.id()).is_ok()))
            .map(Vertex::id)
            .collect();
        // each kept face bounds its void side on both sides, as a sheet's face does: the
        // shell on its void side (a sheet's face has the same shell on both)
        let mut sides: Vec<(FaceId, ShellId)> = Vec::new();
        for f in self.faces().filter(|f| !without.contains(&f.id())) {
            let front = f.shell(FaceSide::Front);
            let back = f.shell(FaceSide::Back);
            let void = if front.region().is_solid() {
                back
            } else {
                front
            };
            sides.push((f.id(), void.id()));
        }
        let kept: Vec<ShellId> = {
            let mut k: Vec<ShellId> = sides.iter().map(|&(_, s)| s).collect();
            k.sort_unstable();
            k.dedup();
            k
        };
        let unused: Vec<ShellId> = self
            .shells()
            .map(Shell::id)
            .filter(|s| kept.binary_search(s).is_err())
            .collect();
        // a shell left in pieces is one shell a piece: faces joined at a common vertex (as
        // the finish check joins them) stay in one
        let mut parent: Vec<usize> = (0..sides.len()).collect();
        let root = |parent: &mut Vec<usize>, mut i: usize| {
            while let Some(&p) = parent.get(i).filter(|&&p| p != i) {
                if let Some(&g) = parent.get(p)
                    && let Some(slot) = parent.get_mut(i)
                {
                    *slot = g;
                }
                i = p;
            }
            i
        };
        let mut at: Vec<(VertexId, usize)> = Vec::new();
        for (i, &(f, _)) in sides.iter().enumerate() {
            if let Some(face) = self.face(f) {
                for l in face.loops() {
                    for u in l.uses() {
                        at.push((u.edge().start().id(), i));
                        at.push((u.edge().end().id(), i));
                    }
                }
            }
        }
        at.sort_unstable();
        for w in at.windows(2) {
            if let [(v0, a), (v1, b)] = *w
                && v0 == v1
            {
                let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
                if let Some(slot) = parent.get_mut(ra.max(rb)) {
                    *slot = ra.min(rb);
                }
            }
        }
        let mut draft = self.edit();
        // each piece after a shell's first gets a shell of its own in the same region
        let mut first: Vec<(ShellId, usize)> = Vec::new();
        let mut moved: Vec<(usize, ShellId)> = Vec::new();
        for i in 0..sides.len() {
            let r = root(&mut parent, i);
            let Some(&(_, s)) = sides.get(i) else {
                continue;
            };
            match first.iter().find(|&&(fs, _)| fs == s) {
                None => first.push((s, r)),
                Some(&(_, fr)) if fr == r => {}
                Some(_) => {
                    let to = if let Some(&(_, to)) = moved.iter().find(|&&(mr, _)| mr == r) {
                        to
                    } else {
                        let region = self.shell(s).map_or(RegionId::OUTSIDE, |x| x.region().id());
                        // a full table leaves the piece in its shell: the finish refuses it
                        let Ok(to) = draft.add_shell(ShellRecord::new(region)) else {
                            continue;
                        };
                        moved.push((r, to));
                        to
                    };
                    if let Some(slot) = sides.get_mut(i) {
                        slot.1 = to;
                    }
                }
            }
        }
        for &f in gone {
            draft.remove_face(f);
        }
        for e in orphan {
            draft.remove_edge(e);
        }
        for v in lone {
            draft.remove_vertex(v);
        }
        for (f, s) in sides {
            if let Some(rec) = draft.face_mut(f) {
                rec.sides = [s; 2];
            }
        }
        for s in unused {
            draft.remove_shell(s);
        }
        // a region left with no shell is gone; every other one is void
        for r in self.regions() {
            let id = r.id();
            if r.shells().all(|s| kept.binary_search(&s.id()).is_err()) {
                draft.remove_region(id);
            } else if let Some(rec) = draft.region_mut(id) {
                rec.solid = false;
            }
        }
        draft.finish(doc).map(|(b, _)| b)
    }

    /// The face of each fin of edge `e`, in radial order: a face with the edge on both its sides
    /// (a seam) is there twice. Empty for an edge the body does not have.
    #[must_use]
    pub fn edge_faces(&self, e: EdgeId) -> Vec<FaceId> {
        self.edge(e)
            .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect())
    }

    /// The faces of the two fins of edge `e`, in radial order (one face twice at a seam); `None`
    /// for an edge with fewer or more fins, or one the body does not have.
    #[must_use]
    pub fn edge_face_pair(&self, e: EdgeId) -> Option<[FaceId; 2]> {
        let mut fins = self.edge(e)?.fins();
        match (fins.next(), fins.next(), fins.next()) {
            (Some(a), Some(b), None) => Some([a.face, b.face]),
            _ => None,
        }
    }

    /// The edges two distinct faces `a` and `b` both bound, ascending. Empty when `a == b` or
    /// either face is not in the body.
    #[must_use]
    pub fn shared_edges(&self, a: FaceId, b: FaceId) -> Vec<EdgeId> {
        if a == b {
            return Vec::new();
        }
        let Some(face) = self.face(a) else {
            return Vec::new();
        };
        let mut out: Vec<EdgeId> = face
            .uses()
            .map(Use::edge)
            .filter(|e| e.fins().any(|fin| fin.face == b))
            .map(Edge::id)
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Whether two distinct faces `a` and `b` share an edge. `false` when `a == b` or either face
    /// is not in the body.
    #[must_use]
    pub fn share_an_edge(&self, a: FaceId, b: FaceId) -> bool {
        a != b
            && self.face(a).is_some_and(|face| {
                face.uses()
                    .any(|u| u.edge().fins().any(|fin| fin.face == b))
            })
    }

    /// The body's own splits (`PF1686`): each edge with exactly two fins on two different
    /// faces whose surfaces are equal (`==`, [`Draft::heal`]'s test of one surface), ascending.
    /// A face merge would take such an edge out; an operation keeps it unless its caller
    /// asks ([`MergeFaces`](crate::op::MergeFaces)), as it is a split the body was given
    /// (drawn by the user, or imported).
    #[must_use]
    pub fn splits(&self) -> BTreeSet<EdgeId> {
        self.edges()
            .filter(|e| {
                let mut fins = e.fins();
                let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
                    return false;
                };
                a.face != b.face
                    && self
                        .face(a.face)
                        .zip(self.face(b.face))
                        .is_some_and(|(fa, fb)| fa.surface() == fb.surface())
            })
            .map(Edge::id)
            .collect()
    }

    /// The live vertices in id order.
    pub fn vertices(
        &self,
    ) -> impl ExactSizeIterator<Item = Vertex<'_>> + DoubleEndedIterator + Clone {
        self.at().vertices()
    }

    /// A box holding the whole body (every face, edge and vertex, each grown by its
    /// accuracy and the resolution); `None` for an empty body or one that reaches infinity.
    /// Filled with every other box on first read.
    #[must_use]
    pub fn bounding_box(&self) -> Option<Extent3d> {
        self.cells.boxes(&self.t, self.resolution).body()
    }

    /// The points a body's size is read from: its vertices, and each edge's curve at a quarter,
    /// a half and three quarters of its interval (a collapsed edge adds none), finite ones only.
    /// The pin's measure of a body (SolidCraft's `span_of` on solidcore, `mesher::size::extent`
    /// in its mesher): three points along a closed edge keep a cylinder or a sphere, whose
    /// vertices can all sit on one seam, as wide as it is.
    #[must_use]
    pub fn span_points(&self) -> Vec<Point3> {
        let mut points: Vec<Point3> = self.vertices().map(Vertex::point).collect();
        for e in self.edges() {
            if let EdgeShape::Curve { curve, interval } = e.shape() {
                let (t0, t1) = (interval.min(), interval.max());
                points.extend((1..4).map(|i| curve.point(t0 + (t1 - t0) * f64::from(i) / 4.0)));
            }
        }
        points.retain(|p| p.is_finite());
        points
    }

    /// The body's size (mm): the diagonal of the axis box of [`Brep::span_points`], as the pin
    /// measures a body for its tolerances (a display mesh's chord is a thousandth of it). Not
    /// [`Brep::bounding_box`]'s, which holds every face grown by its accuracy and so is larger
    /// (a circle's box is its control net's). Zero for a body with no point.
    #[must_use]
    pub fn span(&self) -> f64 {
        let points = self.span_points();
        let Some(first) = points.first() else {
            return 0.0;
        };
        let (mut lo, mut hi) = (*first, *first);
        for p in &points {
            lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
        (hi - lo).length()
    }

    /// The faces whose box ([`Face::bounding_box`]) meets `b`, and every face with no box,
    /// in id order: every face with a point within the resolution of `b` is among them.
    /// Walks a box tree over the faces, built on first read.
    pub fn faces_meeting(&self, b: Extent3d) -> impl ExactSizeIterator<Item = Face<'_>> {
        let at = self.at();
        self.cells
            .boxes(&self.t, self.resolution)
            .faces_meeting(b)
            .into_iter()
            .map(move |f| Finished::look(at.face(f)))
    }

    /// The face box tree [`faces_meeting`](Self::faces_meeting) walks, read-only: for a
    /// query that descends two bodies' trees together (research 74 §48). Built on first
    /// read.
    #[must_use]
    pub fn face_tree(&self) -> FaceTree<'_> {
        self.cells.boxes(&self.t, self.resolution).face_tree()
    }

    /// Empties every cell: the body cells, and the cells of each record this body alone
    /// holds. What is shed is filled again on the next read that needs it.
    pub fn shed_cells(&mut self) {
        self.cells = Arc::default();
        for f in self.t.faces.unique_mut() {
            if let Some(f) = Arc::get_mut(f) {
                f.cells.reset();
            }
        }
        for g in self.t.edges.unique_mut() {
            g.cells.reset();
        }
    }

    /// Adds a Sampled or Decided `note` to [`Brep::noted`] where it is not there yet: one an
    /// operation run inside the one finishing settled on its own result.
    pub(crate) fn note(&mut self, note: Basis) {
        self.t.note(note);
    }

    /// Adds `from`'s notes ([`Brep::noted`]) to this body's, those it has already kept once:
    /// for an operation whose result reads a body it neither builds on nor takes as an operand
    /// (a body its tools were sized or placed from), so the notes made building that body
    /// are the result's too (row PF3476).
    pub fn note_all(&mut self, from: &Brep) {
        for &n in from.noted() {
            self.note(n);
        }
    }

    /// Records that `at` owes the proof `note` names ([`crate::op::settle`]): `note` is
    /// [`Basis::Sampled`] for a retry, [`Basis::Deferred`] for a proof skipped under
    /// `Proofs::Defer` or [`Basis::Decided`] for a sampled decision under `Proofs::Sample`. A
    /// decision is placed on `at` whatever it owes (research 105 §3.4): nothing more where an
    /// edge of `at` records a decision of its kind already; else a face's goes on the first
    /// edge of its loops that owes no proof, so a debt already recorded there keeps its name
    /// (row PF3627), and only where every one owes one on its first edge, the join raising the
    /// record to Decided (a deferral it absorbs placed again as a deferral is). An edge or
    /// vertex takes any other note joined to its record ([`Basis::join`]), its accuracy kept,
    /// where it owes no proof yet (Sampled, Deferred or Decided: one owed proof per entity, so
    /// a retry never erases a skipped proof, row PF4462); a face, on the first edge of its
    /// loops that owes none; where every edge named owes one, a retry is kept at body level
    /// only. Where `at` names a face, an edge or a vertex that is gone, or a face with no edge,
    /// no edge takes the note: one on whichever edge is free would name an edge the debt has
    /// nothing to do with (row PF1992). A Sampled or Decided one is the body's alone
    /// ([`Brep::noted`]), a deferral the `Err`. Where `at` is a region, a shell or `None`, the
    /// note is the whole body's: it goes on the body's first edge
    /// that owes none (as the boolean's imprint records a face pair it cannot place), on the
    /// same terms. Only the basis changes,
    /// never an accuracy, a shape or a reference, so no cell is reset and the changes stand.
    /// A deferral goes only where [`crate::op::deferred`] will list it (row PF2852): on an
    /// edge none of whose records owes a proof (its own nor its uses' bounds), else on an end
    /// of one of those edges that owes none (for a vertex that owes one, among the edges meeting
    /// there); where every one is taken it is not recorded and is returned as `Err`, so the
    /// caller warns of it rather than drop it. A decision joined over a deferral places the
    /// deferral again on the same terms, among the edges named or meeting at the vertex; where
    /// none is left the decision stays, and a deferral its record no longer states (one of the
    /// decision's own kind) is the `Err`, so the warning names the proof that was skipped, not
    /// the decision (rows PF4462, PF7569). Otherwise `Err(note)`
    /// only for a body with no edge. A decision takes an edge whose record is not `Stated`
    /// before one whose record is (row PF5119): joined over an importer's statement it would
    /// erase it. A Sampled or Decided note is also kept at body level ([`Brep::noted`])
    /// wherever it is placed.
    pub(crate) fn owe(&mut self, at: Option<Entity>, note: Basis) -> Result<(), Basis> {
        // the body keeps every Sampled and Decided note whatever becomes of its entity (PF3476)
        self.t.note(note);
        // A retry's note and a deferral's go where nothing is owed (row PF4462), so that an
        // edge's leading debt, which later operations read, is not a note's.
        // A decision goes on its entity whatever it owes (research 105 §3.4): the join raises
        // the record to Decided, so a decision is never dropped for want of a free edge; a
        // deferral it leads stays in the record and is placed again too
        // ([`Brep::owe_deferred`]): stated twice until row PF7749 takes that out.
        let free = |r: Option<&Arc<Recorded>>| match note {
            Basis::Decided { .. } => true,
            Basis::Deferred { .. }
            | Basis::Measured
            | Basis::Certified(_)
            | Basis::Unproven(_)
            | Basis::Stated
            | Basis::Sampled { .. }
            | Basis::Several(_) => r.is_none_or(|r| r.basis.owes().is_none()),
        };
        let edges: Vec<EdgeId> = match at {
            Some(Entity::Vertex(id)) if self.t.vertices.get(id).is_some() => {
                let held = self.t.vertices.get(id).and_then(|v| v.accuracy.clone());
                if !free(held.as_ref()) {
                    // a deferral finds another slot; a retry stays at body level only
                    if let Basis::Deferred { .. } = note
                        && !self.owe_deferred(&self.meeting(id), note)
                    {
                        return Err(note);
                    }
                    return Ok(());
                }
                let absorbed = held
                    .as_ref()
                    .map(|r| r.basis)
                    .filter(|b| b.deferred().is_some());
                if let Some(v) = self.t.vertices.get_mut(id) {
                    v.accuracy = Some(owing(note, held.as_deref()));
                }
                // the edges meeting it are read only for a deferral to place again
                return match absorbed {
                    Some(_) => self.place_again(note, absorbed, &self.meeting(id)),
                    None => Ok(()),
                };
            }
            Some(Entity::Edge(id)) if self.t.edges.get(id).is_some() => vec![id],
            Some(Entity::Face(id)) => self.t.faces.get(id).map_or_else(Vec::new, |f| {
                f.loops
                    .iter()
                    .flat_map(|l| l.uses.iter().map(|u| u.edge))
                    .collect()
            }),
            _ => Vec::new(),
        };
        if edges.is_empty()
            && let Some(Entity::Vertex(_) | Entity::Edge(_) | Entity::Face(_)) = at
        {
            return match note {
                Basis::Deferred { .. } => Err(note),
                Basis::Several(all) if all.debts().deferred().next().is_some() => Err(note),
                Basis::Measured
                | Basis::Certified(_)
                | Basis::Unproven(_)
                | Basis::Stated
                | Basis::Sampled { .. }
                | Basis::Decided { .. }
                | Basis::Several(_) => Ok(()),
            };
        }
        let edges = if edges.is_empty() {
            self.t.edges.iter().map(|(id, _)| id).collect()
        } else {
            edges
        };
        if edges.is_empty() {
            return Err(note);
        }
        if let Basis::Deferred { .. } = note {
            return if self.owe_deferred(&edges, note) {
                Ok(())
            } else {
                Err(note)
            };
        }
        // one owed proof per entity: an edge already owing one keeps it; a decision, which
        // goes on whatever it owes, takes an edge owing none first, so no debt loses its name
        let owes_none = |e: EdgeId| {
            self.t
                .edges
                .get(e)
                .is_some_and(|g| g.accuracy.as_ref().is_none_or(|r| r.basis.owes().is_none()))
        };
        // a decision of a kind one of them records already is recorded: the check asks those
        // faces again whatever the number of decisions taken on them
        if let Basis::Decided { owed } = note
            && edges.iter().any(|&e| {
                self.t
                    .edges
                    .get(e)
                    .and_then(|g| g.accuracy.as_ref())
                    .is_some_and(|r| r.basis.decided() == Some(owed))
            })
        {
            return Ok(());
        }
        // an edge whose record is an importer's statement last: a decision joined over it
        // would erase the statement, and the check would read the import's own record as a
        // raise of the construction's (`LooseEdge`, row PF5119)
        let made = |e: EdgeId| {
            owes_none(e)
                && self.t.edges.get(e).is_some_and(|g| {
                    !g.accuracy
                        .as_ref()
                        .is_some_and(|r| matches!(r.basis, Basis::Stated))
                })
        };
        let edge = match note {
            Basis::Decided { .. } => edges
                .iter()
                .copied()
                .find(|&e| made(e))
                .or_else(|| edges.iter().copied().find(|&e| owes_none(e))),
            Basis::Measured
            | Basis::Certified(_)
            | Basis::Unproven(_)
            | Basis::Stated
            | Basis::Sampled { .. }
            | Basis::Deferred { .. }
            | Basis::Several(_) => None,
        }
        .or_else(|| {
            edges.iter().copied().find(|&e| {
                self.t
                    .edges
                    .get(e)
                    .is_some_and(|g| free(g.accuracy.as_ref()))
            })
        });
        // every edge owes a proof: a retry's note stays at body level only ([`Brep::noted`],
        // warned of by `op::settle`), every earlier debt keeping its name
        let Some(edge) = edge else {
            return Ok(());
        };
        let absorbed = self
            .t
            .edges
            .get(edge)
            .and_then(|g| g.accuracy.as_ref())
            .map(|r| r.basis)
            .filter(|b| b.deferred().is_some());
        if let Some(e) = self.t.edges.get_mut(edge)
            && free(e.accuracy.as_ref())
        {
            e.accuracy = Some(owing(note, e.accuracy.as_deref()));
        }
        self.place_again(note, absorbed, &edges)
    }

    /// The edges meeting at `v`, where a deferral it cannot hold goes instead.
    fn meeting(&self, v: VertexId) -> Vec<EdgeId> {
        self.t
            .edges
            .iter()
            .filter(|(_, g)| g.ends.contains(&v))
            .map(|(e, _)| e)
            .collect()
    }

    /// A decision joined over the deferral `absorbed`: the skipped proof is placed again among
    /// `edges` ([`Brep::owe_deferred`]). Where no slot is left, a deferral the joined record
    /// still states is not lost (row PF7569), and one it does not is named back, so the caller
    /// warns of that deferral rather than the decision, which stays where it was put: only the
    /// decision's own kind, which the join raised, so never more than one.
    fn place_again(
        &mut self,
        note: Basis,
        absorbed: Option<Basis>,
        edges: &[EdgeId],
    ) -> Result<(), Basis> {
        if let (Basis::Decided { .. }, Some(deferral)) = (note, absorbed)
            && !self.owe_deferred(edges, deferral)
        {
            let kept = note.join(deferral).debts();
            let lost = (deferral.debts().iter()).find(|skipped| {
                (skipped.deferred()).is_some_and(|k| kept.deferred().all(|o| o != k))
            });
            return lost.map_or(Ok(()), Err);
        }
        Ok(())
    }

    /// [`Brep::owe`] for a deferral among `edges`: on the first edge none of whose records
    /// owes a proof, else on the first end of them whose record owes none, so that
    /// [`crate::op::deferred`], which lists one skipped proof per entity, lists this one;
    /// `false` where every such entity already owes one.
    fn owe_deferred(&mut self, edges: &[EdgeId], note: Basis) -> bool {
        let owes = |r: Option<&Arc<Recorded>>| r.is_some_and(|r| r.basis.owes().is_some());
        // perf: one pass over the loops' uses per deferral noted (only under Proofs::Defer).
        let mut taken: BTreeSet<EdgeId> = BTreeSet::new();
        for (_, f) in self.t.faces.iter() {
            for u in f.loops.iter().flat_map(|l| l.uses.iter()) {
                if owes(u.bound.as_ref()) {
                    taken.insert(u.edge);
                }
            }
        }
        let open = |e: EdgeId, g: &EdgeGeom| !taken.contains(&e) && !owes(g.accuracy.as_ref());
        if let Some(e) = edges
            .iter()
            .copied()
            .find(|&e| self.t.edges.get(e).is_some_and(|g| open(e, g)))
            && let Some(g) = self.t.edges.get_mut(e)
        {
            g.accuracy = Some(owing(note, g.accuracy.as_deref()));
            return true;
        }
        let ends: Vec<VertexId> = edges
            .iter()
            .filter_map(|&e| self.t.edges.get(e).map(|g| g.ends))
            .flatten()
            .collect();
        for v in ends {
            if let Some(r) = self.t.vertices.get_mut(v)
                && !owes(r.accuracy.as_ref())
            {
                r.accuracy = Some(owing(note, r.accuracy.as_deref()));
                return true;
            }
        }
        false
    }

    #[cfg(test)]
    pub(crate) fn body_cells(&self) -> &BodyCells {
        &self.cells
    }

    /// One past the highest region id ever given, the outside's included.
    #[must_use]
    pub fn region_slots(&self) -> usize {
        self.t.regions.slots()
    }

    /// One past the highest shell id ever given.
    #[must_use]
    pub fn shell_slots(&self) -> usize {
        self.t.shells.slots()
    }

    /// One past the highest face id ever given: the length of a dense side table or bitset
    /// keyed by face id.
    #[must_use]
    pub fn face_slots(&self) -> usize {
        self.t.faces.slots()
    }

    /// One past the highest edge id ever given.
    #[must_use]
    pub fn edge_slots(&self) -> usize {
        self.t.edges.slots()
    }

    /// One past the highest vertex id ever given.
    #[must_use]
    pub fn vertex_slots(&self) -> usize {
        self.t.vertices.slots()
    }

    pub(crate) const fn tables(&self) -> &Tables {
        &self.t
    }

    /// The body's content hash cell (`content`).
    pub(crate) fn body_content(&self) -> &std::sync::OnceLock<u64> {
        self.cells.content()
    }

    /// The body's contract proof cell (`proof`).
    pub(crate) fn proof_cell(&self) -> &std::sync::OnceLock<crate::proof::ContractProof> {
        self.cells.proof()
    }

    /// The body's edges' meetings (`meeting`).
    pub(crate) fn meetings(&self) -> &crate::meeting::Meetings {
        self.cells.meetings()
    }
}

/// The same iterator drives both the id map and the corresponding
/// table writes (in particular, edges and their radial adjacency).
fn dense_order<I: Id, T>(preserve: bool, table: &Table<I, T>) -> impl Iterator<Item = (I, &T)> {
    let n = table.live();
    let mut live = table.iter();
    let mut tail = (n..table.slots()).filter_map(|i| {
        let id = I::from_slot(i as u32);
        table.get(id).map(|r| (id, r))
    });
    (0..n).filter_map(move |i| {
        if !preserve {
            return live.next();
        }
        let id = I::from_slot(i as u32);
        table.get(id).map(|r| (id, r)).or_else(|| tail.next())
    })
}

/// Each slot's new number, empty slots `None`.
fn renumber<I: Id, T>(preserve: bool, table: &Table<I, T>) -> Vec<Option<u32>> {
    let mut map = vec![None; table.slots()];
    for (new, (old, _)) in dense_order(preserve, table).enumerate() {
        if let Some(slot) = map.get_mut(old.slot()) {
            *slot = Some(new as u32);
        }
    }
    map
}

/// The live records of `table`, each rewritten by `f`, in fresh dense slots.
fn rebuilt<I: Id, T: Clone>(
    preserve: bool,
    table: &Table<I, T>,
    f: impl Fn(&T) -> T,
) -> Table<I, T> {
    let mut out = Table::default();
    for (_, record) in dense_order(preserve, table) {
        // Fewer slots than the source, which fit in a `u32`.
        out.push(f(record)).ok();
    }
    out
}
