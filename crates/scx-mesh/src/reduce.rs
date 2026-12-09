// Written for solidcorex. Apache-2.0. Ported from solidcore at
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8, `mesh_reduce.rs` (task ME7, research 78 §3.6).
// Changes: the input is a `TriMesh`, so its topology checks are the constructor's; the cancel
// closure is a `Budget` and a `Stop`; the guards' predicates are exact (`orient3d`,
// `orient2d`), the box tree is `scx_algo::box_tree` refitted as faces change, and the
// incidence lists remove in constant time; the star of a vertex has no 128-face limit and
// is computed once per vertex taken from the queue; `propose`'s out-parameter and `star`'s
// mode flag went with the restructure; a degenerate face protects its corners rather than
// refusing the mesh; a deviation is reported on request (ruling J, Q11).
//! Mesh reduction by endpoint collapses ([`reduce`]).
//!
//! An interior vertex merges into a neighbour, and the triangles around it follow, while the
//! guards hold:
//!
//! - **Kept vertices.** Boundary edges, creases (faces turning by 30° or more, or by an angle
//!   the arithmetic cannot tell from that) and corner-normal seams keep both endpoints; so do
//!   the corners of a degenerate triangle. A kept vertex may receive a collapse, never make
//!   one.
//! - **Topology.** The two endpoints share exactly the two neighbours across their edge, so
//!   the result stays manifold.
//! - **Normals.** Each endpoint's corner normals point one way; the merged corners take the
//!   kept endpoint's.
//! - **Folds.** No changed triangle turns by about 18.2° or more (cosine 0.95).
//! - **Crossings.** No changed triangle meets any other anywhere but at their shared vertices
//!   and edge, decided exactly over the box tree; and a patch already crossing another is
//!   left alone, so no crossing is erased either.
//!
//! The collapses are taken cheapest first by Garland and Heckbert's area-weighted quadrics,
//! and the target is a lower limit: the result can keep more triangles when the guards stop
//! it. Every position of the result is one of the input's, in input order. The quadrics
//! order the work and bound nothing; a deviation is the distance proof's (`Report`).

mod guard;
mod protect;
mod quadric;

use core::cmp::Reverse;
use core::ops::ControlFlow;
use std::collections::BinaryHeap;

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::distance::{Aim, Proof, mesh_hausdorff};
use crate::error::{Corner, MeshError, MeshRefusal};
use crate::mesh::{TriMesh, TriangleId, VertexId};

use guard::{Facet, Tri};
use protect::{FaceNormal, protected, same_direction};
use quadric::Quadric;

/// The cosine of the largest turn a collapse may give a changed triangle: 0.95, about 18.2°.
/// A quality limit of the pin's, apart from the crease angle; the quadric ranks collapses
/// but does not measure turns.
const FOLD_COS: f64 = 0.95;

/// How far a cost's bits are shifted to give its queue band: the sign, the exponent and the
/// top two mantissa bits. Costs within a band are taken in arrival order, so flat regions,
/// all cost zero, do not grow one long fan in vertex order.
const BAND_SHIFT: u32 = 50;

/// Each triangle's three corner normals.
type CornerNormals = Vec<[Vec3; 3]>;

/// How far [`reduce`] goes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Target {
    /// Collapse while at least this many triangles would remain: a lower limit.
    Triangles(usize),
}

/// What [`reduce`] reports beside the mesh (R8).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Report {
    /// Nothing: [`Reduced::deviation`] is `None`.
    #[default]
    Nothing,
    /// A certified upper bound on the Hausdorff distance, both ways, between the input and
    /// the result, by the branch and bound of [`mesh_hausdorff`], enclosed to `within`.
    Deviation {
        /// How far the bound may exceed the distance: positive.
        within: Length,
    },
}

/// What [`reduce`] made.
#[derive(Debug, Clone, PartialEq)]
pub struct Reduced {
    /// The reduced mesh: the input's positions that remain, in input order, and the
    /// remaining triangles, in input order.
    pub mesh: TriMesh,
    /// The corner normals of [`Reduced::mesh`]'s triangles, when normals were given.
    pub normals: Option<Vec<[Vec3; 3]>>,
    /// With [`Report::Deviation`], a certified upper bound on the Hausdorff distance between
    /// the input and the result; zero when nothing collapsed. `None` with [`Report::Nothing`]
    /// or when the proof ends unproven within the budget (ruling J).
    pub deviation: Option<Length>,
}

/// Reduce `mesh` towards `target` by endpoint collapses under the guards of the module.
/// `normals`, when given, holds each triangle's three corner normals.
///
/// Charges `budget` one unit for each vertex taken from the queue and one for each pair of
/// triangles tested, and polls `stop` as often; [`Report::Deviation`]'s proof then runs on
/// what is left. The result does not depend on the budget unless it runs out.
///
/// # Errors
///
/// [`MeshRefusal::NormalsCount`] for normals not one per triangle,
/// [`MeshRefusal::NormalNotFinite`] for a normal with a coordinate that is not finite,
/// [`MeshRefusal::PrecisionNotPositive`] for a `within` that is not positive and finite;
/// [`MeshError::Exhausted`] when the budget runs out during the reduction, and
/// [`MeshError::Stopped`].
pub fn reduce(
    mesh: &TriMesh,
    normals: Option<&[[Vec3; 3]]>,
    target: Target,
    report: Report,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reduced, MeshError> {
    stop.check()?;
    let within = match report {
        Report::Nothing => None,
        Report::Deviation { within } => {
            let w = within.mm();
            if !(w > 0.0 && w.is_finite()) {
                return Err(MeshError::Refused(MeshRefusal::PrecisionNotPositive));
            }
            Some(within)
        }
    };
    if let Some(n) = normals {
        check_normals(mesh, n)?;
    }
    let Target::Triangles(target) = target;
    let mut work = Work::new(mesh, normals)?;
    work.run(target, budget, stop)?;
    let collapsed = work.remaining != mesh.triangles().len();
    let (out, out_normals) = work.finish()?;
    let deviation = match within {
        None => None,
        Some(_) if !collapsed => Some(Length::ZERO),
        Some(w) => match mesh_hausdorff(mesh, &out, Aim::Within(w), budget, stop)? {
            Proof::Proven { deviation, .. } => Some(deviation),
            Proof::Exceeds { .. } | Proof::Unproven { .. } => None,
        },
    };
    Ok(Reduced {
        mesh: out,
        normals: out_normals,
        deviation,
    })
}

fn check_normals(mesh: &TriMesh, normals: &[[Vec3; 3]]) -> Result<(), MeshError> {
    if normals.len() != mesh.triangles().len() {
        return Err(MeshError::Refused(MeshRefusal::NormalsCount {
            triangles: mesh.triangles().len(),
            normals: normals.len(),
        }));
    }
    let bad = (0_u32..).zip(normals).find_map(|(t, corners)| {
        let (c, _) = (0_u8..).zip(corners).find(|(_, n)| !n.is_finite())?;
        Some(Corner {
            triangle: TriangleId(t),
            corner: c,
        })
    });
    bad.map_or(Ok(()), |at| {
        Err(MeshError::Refused(MeshRefusal::NormalNotFinite { at }))
    })
}

/// Where a vertex is in the queue.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Queued {
    /// Not queued.
    Idle,
    /// Queued.
    Ready,
    /// Queued, and its star changed by a zero-cost collapse since: taken again only after
    /// the stars queued behind it.
    Deferred,
}

/// A queue entry: band, arrival ticket, vertex; the least first.
type Entry = Reverse<(u16, u64, u32)>;

/// A candidate collapse's rank: cost bits, squared length bits, the kept vertex.
type Rank = (u64, u64, u32);

/// A face of the star being collapsed, as it is or as a candidate changes it.
#[derive(Debug, Clone, Copy)]
struct Change {
    id: u32,
    facet: Facet,
    bounds: Extent3d,
}

/// A vertex's place in the link last loaded, if it is on it.
#[derive(Debug, Clone, Copy, Default)]
struct OnLink {
    /// The load that put it there; on the loaded link when it is the last.
    load: u64,
    /// The candidate that last counted it as a common neighbour.
    counted: u64,
    /// The vertex after it round the link.
    next: u32,
}

/// The mesh as reduction edits it.
struct Work<'a> {
    positions: &'a [Point3],
    /// The input's accuracy: the kept positions are its own.
    accuracy: Length,
    origin: Point3,
    faces: Vec<Option<[u32; 3]>>,
    /// Each face's normal.
    face_normals: Vec<Option<FaceNormal>>,
    /// Each vertex's faces, in no order.
    incident: Vec<Vec<u32>>,
    /// Where each face's corner sits in its vertex's `incident` list.
    slot: Vec<[u32; 3]>,
    normals: Option<Vec<[Vec3; 3]>>,
    quadrics: Vec<Quadric>,
    kept: Vec<bool>,
    /// Each face's box; a removed face's stays, and its `faces` slot says it is gone.
    tree: BoxTree<Extent3d>,
    /// Faces proven to cross nothing; an unchanged face stays clear, and every changed one is
    /// checked against all others before the change.
    clear: Vec<bool>,
    space: Overlaps,
    queue: BinaryHeap<Entry>,
    queued: Vec<Queued>,
    ticket: u64,
    remaining: usize,
    /// The link of the vertex being collapsed, in its faces' order.
    link: Vec<u32>,
    /// Each vertex's place in that link.
    on_link: Vec<OnLink>,
    /// The loads so far, and the candidates: the stamps of [`OnLink`].
    loads: u64,
    candidates: u64,
    /// The candidate collapse's changed triangles, in `incident` order.
    fan: Vec<Change>,
    /// The faces of the star being collapsed not yet found clear.
    unclear: Vec<Change>,
}

/// Whether a collapse may go ahead, and the corner normal the merged corners take.
struct Collapse {
    normal: Option<Vec3>,
}

fn bounds(t: Tri) -> Option<Extent3d> {
    Extent3d::hull(t)
}

impl<'a> Work<'a> {
    fn new(mesh: &'a TriMesh, normals: Option<&[[Vec3; 3]]>) -> Result<Self, MeshError> {
        let positions = mesh.positions();
        let faces: Vec<[u32; 3]> = mesh.triangles().iter().map(|t| t.map(|v| v.0)).collect();
        let origin = positions
            .first()
            .copied()
            .unwrap_or(Point3::new(0.0, 0.0, 0.0));
        let face_normals: Vec<Option<FaceNormal>> = faces
            .iter()
            .map(|f| corners(positions, *f).and_then(FaceNormal::of))
            .collect();
        let mut kept = protected(positions.len(), &faces, &face_normals, normals);
        let mut quadrics = vec![Quadric::default(); positions.len()];
        let mut incident: Vec<Vec<u32>> = vec![Vec::new(); positions.len()];
        let mut slot = Vec::with_capacity(faces.len());
        let mut boxes = Vec::with_capacity(faces.len());
        for (id, f) in (0_u32..).zip(&faces) {
            let t = corners(positions, *f);
            let b = t
                .and_then(bounds)
                .ok_or(MeshError::Refused(MeshRefusal::NotFinite {
                    at: Corner {
                        triangle: TriangleId(id),
                        corner: 0,
                    },
                }))?;
            boxes.push(b);
            let q =
                t.and_then(|[a, b, c]| Quadric::from_triangle(a - origin, b - origin, c - origin));
            let mut s = [0; 3];
            for (k, &v) in s.iter_mut().zip(f) {
                let i = v as usize;
                match (q, quadrics.get(i)) {
                    (Some(q), Some(total)) => match total.merge(&q) {
                        Some(sum) => {
                            if let Some(t) = quadrics.get_mut(i) {
                                *t = sum;
                            }
                        }
                        None => set(&mut kept, i),
                    },
                    _ => set(&mut kept, i),
                }
                if let Some(list) = incident.get_mut(i) {
                    *k = u32::try_from(list.len()).unwrap_or(u32::MAX);
                    list.push(id);
                }
            }
            slot.push(s);
        }
        let n = faces.len();
        let mut work = Self {
            positions,
            accuracy: mesh.accuracy(),
            origin,
            faces: faces.into_iter().map(Some).collect(),
            face_normals,
            incident,
            slot,
            normals: normals.map(<[_]>::to_vec),
            quadrics,
            kept,
            tree: BoxTree::new(&boxes),
            clear: vec![false; n],
            space: Overlaps::default(),
            queue: BinaryHeap::new(),
            queued: vec![Queued::Idle; positions.len()],
            ticket: 0,
            remaining: n,
            link: Vec::new(),
            on_link: vec![OnLink::default(); positions.len()],
            loads: 0,
            candidates: 0,
            fan: Vec::new(),
            unclear: Vec::new(),
        };
        for v in (0_u32..).take(positions.len()) {
            if work.kept.get(v as usize).copied().unwrap_or(true) || !work.load_interior(v) {
                continue;
            }
            let best = work.link_ranks(v).min();
            if let Some(cost) = best {
                work.enqueue(v, band(cost.0));
            }
        }
        Ok(work)
    }

    fn run(&mut self, target: usize, budget: &mut Budget, stop: &Stop) -> Result<(), MeshError> {
        let mut ranks: Vec<Rank> = Vec::new();
        while self.remaining >= target.saturating_add(2) {
            let Some(Reverse((priority, _, from))) = self.queue.pop() else {
                break;
            };
            stop.check()?;
            budget.charge(1)?;
            let Some(state) = self.queued.get_mut(from as usize) else {
                continue;
            };
            let previous = core::mem::replace(state, Queued::Idle);
            if priority == 0 && previous == Queued::Deferred {
                self.enqueue(from, priority);
                continue;
            }
            if !self.load_interior(from) {
                continue;
            }
            ranks.clear();
            ranks.extend(self.link_ranks(from));
            ranks.sort_unstable();
            for &(cost, _, to) in &ranks {
                let next = band(cost);
                if next > priority {
                    self.enqueue(from, next);
                    break;
                }
                let Some(merged) = self.quadric(from).merge(&self.quadric(to)) else {
                    continue;
                };
                // The cost orders candidates; it never overrides a guard.
                let Some(collapse) = self.candidate(from, to, budget, stop)? else {
                    continue;
                };
                self.apply(from, to, merged, &collapse, priority)?;
                break;
            }
        }
        Ok(())
    }

    fn quadric(&self, v: u32) -> Quadric {
        self.quadrics.get(v as usize).copied().unwrap_or_default()
    }

    fn position(&self, v: u32) -> Option<Point3> {
        self.positions.get(v as usize).copied()
    }

    fn face(&self, id: u32) -> Option<[u32; 3]> {
        self.faces.get(id as usize).copied().flatten()
    }

    fn incident(&self, v: u32) -> &[u32] {
        self.incident.get(v as usize).map_or(&[], Vec::as_slice)
    }

    /// Loads `v`'s link into `self.link`; whether it is one cycle of at least three faces
    /// (an interior vertex of the manifold).
    fn load_interior(&mut self, v: u32) -> bool {
        self.link.clear();
        self.loads += 1;
        let load = self.loads;
        let Some(ids) = self.incident.get(v as usize) else {
            return false;
        };
        if ids.len() < 3 {
            return false;
        }
        for &id in ids {
            let Some(f) = self.faces.get(id as usize).copied().flatten() else {
                return false;
            };
            let (from, next) = match f {
                [a, b, c] if a == v => (b, c),
                [a, b, c] if b == v => (c, a),
                [a, b, _] => (a, b),
            };
            let Some(at) = self.on_link.get_mut(from as usize) else {
                return false;
            };
            // Two faces leave `v` by one edge.
            if at.load == load {
                return false;
            }
            at.load = load;
            at.next = next;
            self.link.push(from);
        }
        let Some(&start) = self.link.first() else {
            return false;
        };
        let mut next = start;
        for step in 1..=self.link.len() {
            let Some(at) = self.on_link.get(next as usize).filter(|l| l.load == load) else {
                return false;
            };
            next = at.next;
            if next == start {
                return step == self.link.len();
            }
        }
        false
    }

    /// The ranks of collapsing `from` into each vertex of the loaded link.
    fn link_ranks(&self, from: u32) -> impl Iterator<Item = Rank> + '_ {
        self.link.iter().filter_map(move |&to| self.rank(from, to))
    }

    fn rank(&self, from: u32, to: u32) -> Option<Rank> {
        let a = self.position(from)?;
        let b = self.position(to)?;
        let cost = self
            .quadric(from)
            .merge(&self.quadric(to))?
            .at(b - self.origin)?;
        let d = b - a;
        Some((cost.to_bits(), d.dot(d).to_bits(), to))
    }

    fn enqueue(&mut self, v: u32, priority: u16) {
        if let Some(state) = self.queued.get_mut(v as usize)
            && *state == Queued::Idle
        {
            *state = Queued::Ready;
            self.queue.push(Reverse((priority, self.ticket, v)));
            self.ticket += 1;
        }
    }

    /// The one corner normal of `v`, the lowest face's, when all its corners point one way.
    fn uniform_normal(&self, normals: &[[Vec3; 3]], v: u32) -> Option<Vec3> {
        let mut first: Option<(u32, Vec3)> = None;
        let mut agree = true;
        for &id in self.incident(v) {
            let f = self.face(id)?;
            let corner = f.iter().position(|&x| x == v)?;
            let n = *normals.get(id as usize)?.get(corner)?;
            match first {
                None => first = Some((id, n)),
                Some((low, m)) => {
                    agree &= same_direction(m, n);
                    if id < low {
                        first = Some((id, n));
                    }
                }
            }
        }
        first.filter(|_| agree).map(|(_, n)| n)
    }

    /// Whether collapsing `from` (its link loaded) into `to` passes every guard.
    fn candidate(
        &mut self,
        from: u32,
        to: u32,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Collapse>, MeshError> {
        // Topology: exactly the two neighbours across the edge in common.
        self.candidates += 1;
        let mut common = 0;
        for &id in self
            .incident
            .get(to as usize)
            .map_or(&[][..], Vec::as_slice)
        {
            let Some(f) = self.faces.get(id as usize).copied().flatten() else {
                return Ok(None);
            };
            for v in f {
                if let Some(at) = self.on_link.get_mut(v as usize)
                    && at.load == self.loads
                    && at.counted != self.candidates
                    && v != to
                {
                    at.counted = self.candidates;
                    common += 1;
                }
            }
        }
        if common != 2 {
            return Ok(None);
        }
        // Normals: each endpoint's corners point one way.
        let normal = match &self.normals {
            None => None,
            Some(normals) => {
                if self.uniform_normal(normals, from).is_none() {
                    return Ok(None);
                }
                let Some(n) = self.uniform_normal(normals, to) else {
                    return Ok(None);
                };
                Some(n)
            }
        };
        // Folds: each changed triangle turns by less than the fold angle.
        self.fan.clear();
        for &id in self
            .incident
            .get(from as usize)
            .map_or(&[][..], Vec::as_slice)
        {
            let Some(f) = self.faces.get(id as usize).copied().flatten() else {
                return Ok(None);
            };
            if f.contains(&to) {
                continue;
            }
            let face = f.map(|v| if v == from { to } else { v });
            let Some(new) = corners(self.positions, face) else {
                return Ok(None);
            };
            let old = self.face_normals.get(id as usize).copied().flatten();
            let normal = FaceNormal::of(new);
            let turned = old.zip(normal).is_none_or(|(n, m)| !n.within(m, FOLD_COS));
            let Some(b) = bounds(new).filter(|_| !turned) else {
                return Ok(None);
            };
            self.fan.push(Change {
                id,
                facet: Facet {
                    ids: face,
                    points: new,
                    normal,
                },
                bounds: b,
            });
        }
        let Some(patch) = self.fan.iter().map(|c| c.bounds).reduce(Extent3d::union) else {
            return Ok(None);
        };
        // No crossing erased: the star, once, against every other face.
        if !self.clear_star(from, budget, stop)? {
            return Ok(None);
        }
        // Crossings: each changed triangle against every face outside `from`'s star.
        let mesh = Mesh {
            positions: self.positions,
            faces: &self.faces,
            normals: &self.face_normals,
        };
        let crossed = self
            .tree
            .visit(&patch, 0.0, &mut self.space, |other, near| {
                let Some(ids) = mesh.ids(other).filter(|ids| !ids.contains(&from)) else {
                    return ControlFlow::Continue(());
                };
                against(&self.fan, near, || mesh.facet(other, ids), budget, stop)
            });
        if blocked(crossed)? {
            return Ok(None);
        }
        for (i, c) in self.fan.iter().enumerate() {
            for d in self.fan.iter().take(i) {
                if !c.bounds.are_disjoint(&d.bounds, 0.0)
                    && blocked(pair(&c.facet, &d.facet, budget, stop))?
                {
                    return Ok(None);
                }
            }
        }
        Ok(Some(Collapse { normal }))
    }

    /// Whether the faces of `from`'s star cross nothing. Each is checked once: a face found
    /// clear stays so.
    fn clear_star(
        &mut self,
        from: u32,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, MeshError> {
        let mesh = Mesh {
            positions: self.positions,
            faces: &self.faces,
            normals: &self.face_normals,
        };
        self.unclear.clear();
        for &id in self
            .incident
            .get(from as usize)
            .map_or(&[][..], Vec::as_slice)
        {
            if self.clear.get(id as usize).copied().unwrap_or(false) {
                continue;
            }
            let Some((facet, bounds)) = mesh
                .ids(id as usize)
                .and_then(|ids| mesh.facet(id as usize, ids))
                .and_then(|f| Some((f, bounds(f.points)?)))
            else {
                return Ok(false);
            };
            self.unclear.push(Change { id, facet, bounds });
        }
        let Some(star) = self
            .unclear
            .iter()
            .map(|c| c.bounds)
            .reduce(Extent3d::union)
        else {
            return Ok(true);
        };
        let crossed = self.tree.visit(&star, 0.0, &mut self.space, |other, near| {
            // A clear face crosses none of these either.
            if self.clear.get(other).copied().unwrap_or(false) {
                return ControlFlow::Continue(());
            }
            let Some(ids) = mesh.ids(other) else {
                return ControlFlow::Continue(());
            };
            // Two faces of the star are one pair, tested from the lower.
            let in_star = ids.contains(&from);
            let others = self
                .unclear
                .iter()
                .filter(|c| !in_star || (c.id as usize) < other);
            against(others, near, || mesh.facet(other, ids), budget, stop)
        });
        if blocked(crossed)? {
            return Ok(false);
        }
        for c in &self.unclear {
            if let Some(clear) = self.clear.get_mut(c.id as usize) {
                *clear = true;
            }
        }
        Ok(true)
    }

    /// Removes face `id` from `v`'s list, at the slot of `id`'s corner `corner`.
    fn unlink(&mut self, v: u32, id: u32, corner: usize) {
        let Some(at) = self
            .slot
            .get(id as usize)
            .and_then(|s| s.get(corner))
            .map(|&s| s as usize)
        else {
            return;
        };
        let Some(list) = self.incident.get_mut(v as usize) else {
            return;
        };
        if list.get(at) != Some(&id) {
            return;
        }
        list.swap_remove(at);
        let Some(&moved) = list.get(at) else {
            return;
        };
        let Some(f) = self.faces.get(moved as usize).copied().flatten() else {
            return;
        };
        if let Some(k) = f.iter().position(|&x| x == v)
            && let Some(s) = self.slot.get_mut(moved as usize).and_then(|s| s.get_mut(k))
        {
            *s = u32::try_from(at).unwrap_or(u32::MAX);
        }
    }

    /// Collapses `from` into `to`: the two faces on their edge go, the rest of `from`'s
    /// star follows `to`, and the touched vertices are queued again.
    fn apply(
        &mut self,
        from: u32,
        to: u32,
        merged: Quadric,
        collapse: &Collapse,
        priority: u16,
    ) -> Result<(), MeshError> {
        if let Some(q) = self.quadrics.get_mut(to as usize) {
            *q = merged;
        }
        let star = self
            .incident
            .get_mut(from as usize)
            .map_or_else(Vec::new, core::mem::take);
        let fan = core::mem::take(&mut self.fan);
        let mut changes = fan.iter();
        for id in star {
            let Some(f) = self.faces.get(id as usize).copied().flatten() else {
                continue;
            };
            let removed = f.contains(&to);
            if removed {
                if let Some(slot) = self.faces.get_mut(id as usize) {
                    *slot = None;
                }
                for (k, &v) in f.iter().enumerate() {
                    if v != from {
                        self.unlink(v, id, k);
                    }
                }
                self.remaining -= 1;
            } else if let Some(change) = changes.next().filter(|c| c.id == id) {
                let Some(k) = f.iter().position(|&x| x == from) else {
                    continue;
                };
                let at = self.incident(to).len();
                if let Some(list) = self.incident.get_mut(to as usize) {
                    list.push(id);
                }
                if let Some(s) = self.slot.get_mut(id as usize).and_then(|s| s.get_mut(k)) {
                    *s = u32::try_from(at).unwrap_or(u32::MAX);
                }
                if let (Some(normals), Some(n)) = (&mut self.normals, collapse.normal)
                    && let Some(c) = normals.get_mut(id as usize).and_then(|c| c.get_mut(k))
                {
                    *c = n;
                }
                if let Some(slot) = self.faces.get_mut(id as usize) {
                    *slot = Some(change.facet.ids);
                }
                if let Some(slot) = self.face_normals.get_mut(id as usize) {
                    *slot = change.facet.normal;
                }
                if !self.tree.refit(id as usize, change.bounds) {
                    return Err(MeshError::Refused(MeshRefusal::NotFinite {
                        at: Corner {
                            triangle: TriangleId(id),
                            corner: 0,
                        },
                    }));
                }
                if let Some(c) = self.clear.get_mut(id as usize) {
                    *c = true;
                }
            }
            for v in f {
                if v == from || self.kept.get(v as usize).copied().unwrap_or(true) {
                    continue;
                }
                // Flat regions have many zero-cost ties: let untouched stars go first
                // rather than growing one long fan in vertex order.
                if priority == 0
                    && let Some(state) = self.queued.get_mut(v as usize)
                    && *state == Queued::Ready
                {
                    *state = Queued::Deferred;
                }
                self.enqueue(v, priority);
            }
        }
        self.fan = fan;
        Ok(())
    }

    /// The reduced mesh: used positions in input order, live faces in id order.
    fn finish(self) -> Result<(TriMesh, Option<CornerNormals>), MeshError> {
        let mut remap = vec![None; self.positions.len()];
        let mut positions = Vec::new();
        for ((p, list), r) in self.positions.iter().zip(&self.incident).zip(&mut remap) {
            if !list.is_empty() {
                *r = Some(VertexId(u32::try_from(positions.len()).unwrap_or(u32::MAX)));
                positions.push(*p);
            }
        }
        let mut triangles = Vec::with_capacity(self.remaining);
        let mut normals = self
            .normals
            .as_ref()
            .map(|_| Vec::with_capacity(self.remaining));
        for (id, f) in self.faces.iter().enumerate() {
            let Some(f) = f else { continue };
            let mut t = [VertexId(0); 3];
            for (out, &v) in t.iter_mut().zip(f) {
                if let Some(&Some(r)) = remap.get(v as usize) {
                    *out = r;
                }
            }
            triangles.push(t);
            if let (Some(out), Some(all)) = (&mut normals, &self.normals)
                && let Some(&n) = all.get(id)
            {
                out.push(n);
            }
        }
        Ok((
            TriMesh::checked(positions, triangles, self.accuracy)?,
            normals,
        ))
    }
}

/// The live faces as the guards read them.
#[derive(Clone, Copy)]
struct Mesh<'a> {
    positions: &'a [Point3],
    faces: &'a [Option<[u32; 3]>],
    normals: &'a [Option<FaceNormal>],
}

impl Mesh<'_> {
    /// The corners of face `id`, unless it is gone.
    fn ids(&self, id: usize) -> Option<[u32; 3]> {
        self.faces.get(id).copied().flatten()
    }

    /// Face `id`, whose corners are `ids`.
    fn facet(&self, id: usize, ids: [u32; 3]) -> Option<Facet> {
        Some(Facet {
            ids,
            points: corners(self.positions, ids)?,
            normal: self.normals.get(id).copied().flatten(),
        })
    }
}

/// Why a search for crossings ended early.
enum Halt {
    /// A pair conflicts.
    Conflict,
    /// The caller's budget or stop flag.
    Error(MeshError),
}

/// Tests the changes whose boxes meet `near` against the face in that box, which `face`
/// loads when the first one does.
fn against<'a>(
    changes: impl IntoIterator<Item = &'a Change>,
    near: &Extent3d,
    face: impl Fn() -> Option<Facet>,
    budget: &mut Budget,
    stop: &Stop,
) -> ControlFlow<Halt> {
    let mut loaded = None;
    for c in changes {
        if c.bounds.are_disjoint(near, 0.0) {
            continue;
        }
        if loaded.is_none() {
            loaded = face();
        }
        if let Some(g) = &loaded {
            pair(&c.facet, g, budget, stop)?;
        }
    }
    ControlFlow::Continue(())
}

/// Tests one pair of triangles: charged, and broken off at a conflict.
fn pair(a: &Facet, b: &Facet, budget: &mut Budget, stop: &Stop) -> ControlFlow<Halt> {
    if let Err(e) = stop.check() {
        return ControlFlow::Break(Halt::Error(e.into()));
    }
    if let Err(e) = budget.charge(1) {
        return ControlFlow::Break(Halt::Error(e.into()));
    }
    if a.conflicts(b) {
        return ControlFlow::Break(Halt::Conflict);
    }
    ControlFlow::Continue(())
}

/// Whether a search ended at a conflict.
fn blocked(search: ControlFlow<Halt>) -> Result<bool, MeshError> {
    match search {
        ControlFlow::Continue(()) => Ok(false),
        ControlFlow::Break(Halt::Conflict) => Ok(true),
        ControlFlow::Break(Halt::Error(e)) => Err(e),
    }
}

fn corners(positions: &[Point3], f: [u32; 3]) -> Option<Tri> {
    Some([
        *positions.get(f[0] as usize)?,
        *positions.get(f[1] as usize)?,
        *positions.get(f[2] as usize)?,
    ])
}

fn set(flags: &mut [bool], i: usize) {
    if let Some(f) = flags.get_mut(i) {
        *f = true;
    }
}

fn band(cost: u64) -> u16 {
    u16::try_from(cost >> BAND_SHIFT).unwrap_or(u16::MAX)
}
