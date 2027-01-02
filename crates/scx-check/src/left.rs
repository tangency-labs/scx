// Written for solidcorex. Apache-2.0.
//! What a check after an edit does not ask again, and the check of the body before found a fault in or left open
//! (issue #2468): it is so in the body now too, bit for bit the same question, and is listed from that result.
//!
//! Which questions those are is told here of each kind of entry by the rule its own test is scoped by
//! ([`crate::gaps`], [`crate::fold`], [`crate::slits`], [`crate::nest_loops`], [`crate::loops`],
//! [`crate::clearance`]). An entry about anything the edit made or changed was asked again, and the new answer
//! stands alone. Every other kind is asked of the whole body at each edit, or is not one of a feature's check.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, Entity, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;

use crate::edited::{Changed, Edited};
use crate::error::CheckError;
use crate::findings::{Finding, Findings, Undecided, owed_pairs};
use crate::gaps;
use crate::loops::Unasked;
use crate::pair_debt::PairDebt;

/// What an edit left as it was.
pub(crate) struct Left<'a> {
    pub(crate) edited: &'a Edited<'a>,
    /// The edges that differ ([`scx_brep::Brep::edges_since`]), in id order.
    pub(crate) edges: &'a [EdgeId],
    /// The vertices that differ, in id order.
    pub(crate) vertices: &'a [VertexId],
    /// Whether the body stands as far out as before: if not, every pair of edges and vertices was asked again.
    pub(crate) steady: bool,
    /// Whether the check asked the pairs of faces that have one the edit touched.
    pub(crate) pairs: bool,
}

impl Left<'_> {
    /// Adds to `found` what `earlier` has of the questions not asked again: its faults to those from before the
    /// edit, its open questions to the open ones. The caller has paid for a look at each entry of `earlier`.
    pub(crate) fn list(
        &self,
        earlier: &Findings,
        found: &mut Findings,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), CheckError> {
        let mut loops = Unasked::new(self.edited);
        let mut places = BTreeMap::new();
        for f in earlier.list.iter().chain(&earlier.carried) {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            let left = match *f {
                Finding::EdgeOffFace { edge, .. }
                | Finding::PcurveOffEdge { edge, .. }
                | Finding::VertexOffEdge { edge, .. }
                | Finding::DegenerateEdge { edge, .. } => self.has_edges(&[edge]),
                Finding::VerticesWithinCoincidence { a, b, .. } => self.has_vertices([a, b]),
                Finding::EdgesWithinCoincidence { a, b, .. } => {
                    self.steady && self.has_edges(&[a, b])
                }
                Finding::EdgeAlongChain { edge, chain, .. } => {
                    self.steady && self.has_edges(&[edge, chain[0], chain[1]])
                }
                Finding::FacesCross { a, b, .. } | Finding::ShellsTouch { a, b, .. } => {
                    self.has_pair((a, b), found)
                }
                Finding::FaceFolds { face, .. } | Finding::Slit { face, .. } => self.has_face(face),
                Finding::LoopsCross { face, a, b, .. }
                | Finding::EdgesOverlap { face, a, b, .. } => {
                    self.steady && loops.has(face, [a, b], budget, stop)?
                }
                Finding::LoopNotNested {
                    face,
                    inner,
                    within,
                } => {
                    let at = places
                        .entry(face)
                        .or_insert_with(|| self.edited.places(face));
                    if let Some((inner, within)) = at.as_ref().and_then(|at| {
                        // the outline is the first loop
                        let outer = at.get(&within.unwrap_or(0))?;
                        Some((*at.get(&inner)?, within.map(|_| *outer)))
                    }) {
                        found.carried.push(Finding::LoopNotNested {
                            face,
                            inner,
                            within,
                        });
                    }
                    false
                }
                _ => false,
            };
            if left {
                found.carried.push(*f);
            }
        }
        for u in &earlier.undecided {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            let left = match *u {
                Undecided::EdgeOffFace { edge, .. }
                | Undecided::PcurveOffEdge { edge, .. }
                | Undecided::VertexOffEdge { edge, .. }
                | Undecided::DegenerateEdge { edge, .. }
                | Undecided::Procedural { edge, .. }
                | Undecided::NotFinite { edge, .. } => self.has_edges(&[edge]),
                Undecided::VerticesWithinCoincidence { a, b, .. } => self.has_vertices([a, b]),
                Undecided::EdgesWithinCoincidence { a, b, .. } => {
                    self.steady && self.has_edges(&[a, b])
                }
                Undecided::EdgeAlongChain { edge, chain, .. } => {
                    self.steady && self.has_edges(&[edge, chain[0], chain[1]])
                }
                Undecided::FacesCross { a, b, .. }
                | Undecided::ShellsTouch { a, b, .. }
                | Undecided::SsiRefused { a, b, .. }
                | Undecided::FacesTangent { a, b, .. } => self.has_pair((a, b), found),
                Undecided::FaceFolds { face, .. } => self.has_face(face),
                Undecided::LoopsCross { face, a, b, .. } => {
                    self.steady && loops.has(face, [a, b], budget, stop)?
                }
                // only the full check asks it: kept with its loops' places now
                Undecided::LoopContact {
                    face,
                    loops: [i, j],
                    edges,
                    why,
                } => {
                    let at = places
                        .entry(face)
                        .or_insert_with(|| self.edited.places(face));
                    if self.steady
                        && let Some(at) = at.as_ref()
                        && let (Some(&i), Some(&j)) = (at.get(&i), at.get(&j))
                    {
                        found.undecided.push(Undecided::LoopContact {
                            face,
                            loops: [i, j],
                            edges,
                            why,
                        });
                    }
                    false
                }
                // the edge is listed as owed, by its own rule, and that it ran short is kept here
                Undecided::RadialOrder { edge, .. } => {
                    found.short |= u.ran_short() && self.has_edges(&[edge]);
                    false
                }
                _ => false,
            };
            if left {
                found.undecided.push(*u);
            }
        }
        found.short |= earlier.short;
        self.owed(earlier, found);
        one_each(found);
        Ok(())
    }

    /// Whether both faces are as they were. A check that asks no pair of faces lists one it drops for the edit as
    /// owed at what is left of it: nobody has asked it since.
    fn has_pair(&self, (a, b): (FaceId, FaceId), found: &mut Findings) -> bool {
        let is_left = self.has_face(a) && self.has_face(b);
        if !is_left && !self.pairs {
            let owed = owed_pairs(&[(a, b)]).into_iter();
            found.unchecked.extend(
                owed.filter(
                    |x| matches!(x.0, Entity::Face(f) if self.edited.now.face(f).is_some()),
                ),
            );
        }
        is_left
    }

    /// Adds what `earlier` owes at an edge, a vertex or a face the edit left alone. The orders have their own rule
    /// ([`crate::findings`]'s `orders_left`), and so has a pair of faces where the check asks those the edit touched.
    /// A debt of a question that is asked of the whole body again may stay where this check has paid it, if the
    /// earlier one did not prove: no result is proved then for the orders it owes.
    fn owed(&self, earlier: &Findings, found: &mut Findings) {
        // a doubt about a pair stands at both its faces: with one of them touched the pair was asked again, also where
        // a proof names it as inherited, as no result with such a doubt clears the pairs
        let mut of_pairs: BTreeMap<Owed, Vec<FaceId>> = BTreeMap::new();
        for &(at, owed) in &earlier.unchecked {
            match (at, owed) {
                (
                    _,
                    Owed::RadialOrderAtPoint
                    | Owed::LensBends
                    | Owed::BaseOrdersNotGiven
                    | Owed::OwnEdgeCross
                    | Owed::BlendFaceFold,
                ) => {}
                (Entity::Edge(e), _) if self.has_edges(&[e]) => found.unchecked.push((at, owed)),
                (Entity::Vertex(v), _) if self.has_vertex(v) => found.unchecked.push((at, owed)),
                (Entity::Face(f), _) => match PairDebt::of(owed) {
                    // the check lists the pairs left unasked itself where it asks those the edit touched
                    Some(PairDebt::Unasked) if self.pairs => {}
                    Some(_) if self.pairs => {
                        if self.has_face(f) {
                            of_pairs.entry(owed).or_default().push(f);
                        }
                    }
                    // at a face the edit touched, a doubt about a pair that is not asked here
                    Some(_) if !self.has_face(f) => {
                        if self.edited.now.face(f).is_some() {
                            found.unchecked.extend(owed_pairs(&[(f, f)]));
                        }
                    }
                    Some(_) => found.unchecked.push((at, owed)),
                    None if self.has_face(f) => found.unchecked.push((at, owed)),
                    None => {}
                },
                _ => {}
            }
        }
        for (owed, faces) in of_pairs.into_iter().filter(|(_, f)| f.len() > 1) {
            let at = faces.into_iter().map(|f| (Entity::Face(f), owed));
            found.unchecked.extend(at);
        }
    }

    fn has_vertex(&self, v: VertexId) -> bool {
        self.edited.now.vertex(v).is_some() && self.vertices.binary_search(&v).is_err()
    }

    fn has_edges(&self, edges: &[EdgeId]) -> bool {
        (edges.iter())
            .all(|e| self.edited.now.edge(*e).is_some() && self.edges.binary_search(e).is_err())
    }

    fn has_vertices(&self, vertices: [VertexId; 2]) -> bool {
        self.steady && vertices.iter().all(|&v| self.has_vertex(v))
    }

    fn has_face(&self, face: FaceId) -> bool {
        self.edited.now.face(face).is_some() && self.edited.of(face) == Changed::No
    }
}

/// Keeps the lists in order, with no entry twice.
fn one_each(found: &mut Findings) {
    found.carried.sort_by_key(gaps::finding_key);
    found.carried.dedup();
    found.undecided.sort_by_key(gaps::undecided_key);
    found.undecided.dedup();
    found.unchecked.sort();
    found.unchecked.dedup();
}
