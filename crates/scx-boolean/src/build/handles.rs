// Written for solidcorex. Apache-2.0.
//! A merged group with a handle: the edges inside it the merged face keeps as slits, chosen
//! from the group's topology before its loops are walked.
//!
//! Faces of the two operands on one torus can merge into a face that is not a disc with
//! holes: brep-bench's half-tori (the upper half of a torus united with the half on one side
//! of a plane through its axis, the two tori one surface in frames a quarter turn apart)
//! merge into the whole torus less one quarter of its tube, a torus with one hole. Walked
//! across every edge inside, such a group leaves only the hole's loop, which no face can
//! have alone: a surface with a handle is a disc only once it is cut along a closed curve
//! round each of the handle's two ways. The pin deletes the edges inside and puts the
//! surface's own seams back across the merged face (`complete_merged_face_seam`, splitting
//! the face along its surface's u and v seams where the face crosses them). Here the cut is
//! made of edges the group already has, which are exact: the edges inside that a spanning
//! tree of the group's faces does not cross, less those left hanging at a vertex inside the
//! group (a tree–cotree cut). The walk keeps them as slits, each used both ways, and the
//! exact writer places their two uses a period apart, as it does any seam.
//!
//! The handles are counted from the group's Euler characteristic, `V - E + sum (2 - L)` over
//! its faces (each face a disc with `L - 1` holes), and its boundary components `B`: a group
//! of genus `g = (2 - chi - B) / 2` above 0 takes this route, decided before any walk. A group
//! with a collapsed edge, a lone vertex's loop, or a boundary that touches itself at a vertex
//! is read as it was (genus 0): the count is not stated for it.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::Sets;
use scx_brep::{EdgeId, FaceId, VertexId};

use super::is_collapsed;
use crate::classify::Joins;
use crate::imprint::Imprint;

/// The slits that make the group `faces` (in id order) one disc with holes, where the group
/// has a handle; `None` for a group of genus 0 or one whose genus is not counted here
/// (module docs).
pub(super) fn slits(m: &Imprint, faces: &[FaceId]) -> Option<Vec<EdgeId>> {
    // Each edge's uses in the group, by face.
    let mut uses: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    let mut sum = 0_i64;
    for &f in faces {
        let view = m.draft.face(f)?;
        let loops = &view.record().loops;
        for lp in loops {
            if lp.uses.is_empty() {
                return None;
            }
            for u in &lp.uses {
                if is_collapsed(m, u.edge) {
                    return None;
                }
                uses.entry(u.edge).or_default().push(f);
            }
        }
        sum += 2 - i64::try_from(loops.len()).ok()?;
    }
    let ends = |e: EdgeId| m.draft.edge(e).map(|v| v.geometry().ends);
    let mut vertices: BTreeSet<VertexId> = BTreeSet::new();
    for &e in uses.keys() {
        vertices.extend(ends(e)?);
    }
    let boundary: Vec<EdgeId> = uses
        .iter()
        .filter(|(_, fs)| fs.len() == 1)
        .map(|(&e, _)| e)
        .collect();
    // The boundary's components, each a cycle: every boundary vertex meets two boundary uses.
    let mut degree: BTreeMap<VertexId, usize> = BTreeMap::new();
    for &e in &boundary {
        for v in ends(e)? {
            *degree.entry(v).or_default() += 1;
        }
    }
    if degree.values().any(|&d| d != 2) {
        return None;
    }
    let components = components(&boundary, &ends)?;
    let chi = i64::try_from(vertices.len()).ok()? - i64::try_from(uses.len()).ok()? + sum;
    let twice_genus = 2 - chi - i64::try_from(components).ok()?;
    if twice_genus <= 0 {
        return None;
    }
    // The cotree: the edges inside (two uses on two faces) a spanning tree of the faces, built
    // in edge order, does not cross. An edge a face uses twice (its own seam) stays as it is.
    let mut tree = Joins::new(faces.iter().copied());
    let mut cut: BTreeSet<EdgeId> = BTreeSet::new();
    let mut seams: BTreeSet<EdgeId> = BTreeSet::new();
    for (&e, fs) in &uses {
        match fs.as_slice() {
            [p, q] if p != q => {
                if tree.root(*p) == tree.root(*q) {
                    cut.insert(e);
                } else {
                    tree.join(*p, *q);
                }
            }
            [_, _] => {
                seams.insert(e);
            }
            _ => {}
        }
    }
    // Less the edges hanging at a vertex inside the group, until none hangs.
    let on_boundary: BTreeSet<VertexId> = degree.keys().copied().collect();
    loop {
        let mut at: BTreeMap<VertexId, usize> = BTreeMap::new();
        for &e in cut.iter().chain(&seams) {
            for v in ends(e)? {
                *at.entry(v).or_default() += 1;
            }
        }
        let hanging = cut.iter().copied().find(|&e| {
            ends(e).is_some_and(|vs| {
                vs.iter()
                    .any(|v| !on_boundary.contains(v) && at.get(v) == Some(&1))
            })
        });
        match hanging {
            Some(e) => {
                cut.remove(&e);
            }
            None => break,
        }
    }
    Some(cut.into_iter().collect())
}

/// The number of connected components of the graph of `edges` over their end vertices.
fn components(edges: &[EdgeId], ends: &impl Fn(EdgeId) -> Option<[VertexId; 2]>) -> Option<usize> {
    let mut sets = Sets::default();
    for &e in edges {
        let [a, b] = ends(e)?;
        sets.join(a, b);
    }
    Some(sets.keys().filter(|&v| sets.root(v) == v).count())
}
