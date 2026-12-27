// Written for solidcorex. Apache-2.0.
//! A solid's shell written in pieces that touch along a line (row PF2514, #26967's wall and
//! plate): each side of the self-touch has its own `VERTEX_POINT`s at the line's ends and its
//! own copy of the line, so no vertex or edge of one piece is the other's, and the shell as
//! written is in pieces, which a shell may not be (`ShellNotConnected`). The pin's healed read
//! makes the vertices one (12 faces, 24 edges, 14 vertices, its check clean) and its Booleans
//! glue the copies (`glue_self_touching_edges`).
//!
//! Each piece is built here as a lump of its own, the shape [`Assembler::shells`] gives two
//! outer shells, and the build joins the copies afterwards ([`scx_stitch::join_touching`],
//! all or nothing), which links the pieces' outside shells into one across the joined
//! edge. A shell whose pieces that join does not link stays refused as before
//! (`ShellNotConnected`, the build's `finished`).
//!
//! The split is decided up front: only where every piece lies within coincidence of
//! another at a vertex (the join's own rule, [`coincidence_reach_3d`] of the two vertices'
//! accuracies, the rounding of copies read at the vertices' largest coordinate), so pieces
//! apart are refused at the finish as written, at its cost.

use std::collections::BTreeMap;

use scx_base::union_find;
use scx_brep::VertexId;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::Accuracy;
use scx_num::vector3d::Point3;

use super::Assembler;
use crate::ShellRole;
use crate::import::Note;

impl Assembler<'_> {
    /// Each vertex of face `fi` (its loops' edges' ends and its vertex loops), some more
    /// than once.
    fn each_vertex(&self, fi: usize, mut at: impl FnMut(VertexId)) {
        let Some(f) = self.faces.get(fi) else { return };
        for &(e, _) in f.loops.iter().flatten() {
            if let Some(g) = self.draft.edge(e) {
                g.ends().into_iter().for_each(&mut at);
            }
        }
        f.points.iter().copied().for_each(at);
    }

    /// Each solid shell whose faces form pieces that touch (see the module) split into a plan
    /// shell per piece, inserted after it in plan order with its entity, role and sense; each
    /// split is listed in `self.pieces` with a face of each piece.
    ///
    /// A sheet's shell in pieces (row PF3207: an `OPEN_SHELL` of a `SHELL_BASED_SURFACE_MODEL`
    /// listing two tubes 700 mm apart) is split the same way, touching or not, and nothing is
    /// listed: a sheet body may have several shells in the outside, one per connected face set,
    /// and a shell must be one piece. ISO 10303-42 asks a `CONNECTED_FACE_SET` to be connected,
    /// so the file's one shell is read as the sheets it is made of (the pin and SolidCraft read
    /// the same faces as one sheet body).
    pub(super) fn pieces(&mut self) {
        // Each plan shell's faces in file order, gathered once: a pass over every face for each
        // shell would be quadratic where the shells are many (a body exploded into a sheet per
        // face). Shell `k` below is the next of these, moved on by the splits before it.
        let mut by_shell: Vec<Vec<usize>> = vec![Vec::new(); self.shells.len()];
        for (fi, f) in self.faces.iter().enumerate() {
            if let Some(list) = by_shell.get_mut(f.shell) {
                list.push(fi);
            }
        }
        let mut k = 0;
        for faces in by_shell {
            let Some(&plan) = self.shells.get(k) else {
                break;
            };
            let sheet = plan.role == ShellRole::Sheet;
            let parts = if plan.role == ShellRole::Void {
                Vec::new()
            } else {
                self.parts_of(faces)
            };
            if parts.len() < 2 || !(sheet || self.parts_touch(&parts, None)) {
                k += 1;
                continue;
            }
            let n = parts.len();
            if sheet {
                // The pieces' gaps within the file's stated uncertainty (the allowance, as the
                // build reads a gap) are what `close_gaps` sews.
                let reach = self.allowance();
                self.notes.push(Note::SheetSplit {
                    shell: plan.entity,
                    pieces: n,
                    within_uncertainty: self.parts_touch(&parts, Some(reach)),
                });
            }
            for f in &mut self.faces {
                if f.shell > k {
                    f.shell += n - 1;
                }
            }
            for (i, part) in parts.iter().enumerate().skip(1) {
                for &fi in part {
                    if let Some(f) = self.faces.get_mut(fi) {
                        f.shell = k + i;
                    }
                }
            }
            for _ in 1..n {
                self.shells.insert(k + 1, plan);
            }
            if !sheet {
                let firsts = parts.iter().filter_map(|p| p.first().copied()).collect();
                self.split.push((plan.entity, firsts));
            }
            k += n;
        }
    }

    /// The `faces` of a plan shell (in file order) in pieces joined at shared vertices (the
    /// finish's rule), each piece's faces in file order, the pieces in the order of their first
    /// faces.
    fn parts_of(&self, faces: Vec<usize>) -> Vec<Vec<usize>> {
        // perf: every solid and sheet shell built pays this pass (a union-find over its faces'
        // vertices); measured in 88 "PF2514 as built".
        let mut parent: Vec<usize> = (0..faces.len()).collect();
        // The first face (its place in `faces`) seen at each vertex, by the vertex's index.
        let mut first_at: Vec<usize> = Vec::new();
        for (i, &fi) in faces.iter().enumerate() {
            self.each_vertex(fi, |v| {
                let x = v.index();
                if first_at.len() <= x {
                    first_at.resize(x + 1, usize::MAX);
                }
                if let Some(slot) = first_at.get_mut(x) {
                    if *slot == usize::MAX {
                        *slot = i;
                    } else {
                        union_find::join(&mut parent, i, *slot);
                    }
                }
            });
        }
        if (0..faces.len()).all(|i| union_find::root(&mut parent, i) == 0) {
            return vec![faces];
        }
        let mut by_root: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (i, &fi) in faces.iter().enumerate() {
            let r = union_find::root(&mut parent, i);
            by_root.entry(r).or_default().push(fi);
        }
        // Roots are each set's least index, so the pieces come in order of their first faces.
        by_root.into_values().collect()
    }

    /// Whether every piece of `parts` lies within coincidence of another at a vertex, the
    /// pieces linked so into one: a sweep along x at the widest reach. With `fixed` (mm) the
    /// reach of every pair is that, not the vertices' coincidence.
    fn parts_touch(&self, parts: &[Vec<usize>], fixed: Option<f64>) -> bool {
        let res = self.doc.resolution();
        let acc = |v: VertexId| {
            self.draft
                .vertex(v)
                .and_then(scx_brep::Vertex::accuracy)
                .map_or(Accuracy::ZERO, |r| r.acc)
        };
        let mut at: Vec<(Point3, Accuracy, usize)> = Vec::new();
        for (p, part) in parts.iter().enumerate() {
            let mut vs: Vec<VertexId> = Vec::new();
            for &fi in part {
                self.each_vertex(fi, |v| vs.push(v));
            }
            vs.sort_unstable();
            vs.dedup();
            at.extend(
                vs.into_iter()
                    .filter_map(|v| self.draft.vertex(v).map(|x| (x.point(), acc(v), p))),
            );
        }
        // As the join reads it: the rounding of copies at the body's largest coordinate.
        let size = self
            .vertices
            .iter()
            .flat_map(|v| [v.2.x, v.2.y, v.2.z])
            .fold(0.0, |m: f64, x| m.max(x.abs()));
        let widest = at
            .iter()
            .map(|a| a.1)
            .max_by(|a, b| a.length().mm().total_cmp(&b.length().mm()))
            .unwrap_or(Accuracy::ZERO);
        let widest = fixed.unwrap_or_else(|| coincidence_reach_3d(res, widest, widest, size).mm());
        at.sort_by(|a, b| a.0.x.total_cmp(&b.0.x));
        let mut parent: Vec<usize> = (0..parts.len()).collect();
        for (i, &(p, a, pa)) in at.iter().enumerate() {
            for &(q, b, pb) in at.iter().skip(i + 1) {
                if q.x - p.x > widest {
                    break;
                }
                let reach = fixed.unwrap_or_else(|| coincidence_reach_3d(res, a, b, size).mm());
                if pa != pb && (q - p).length() <= reach {
                    union_find::join(&mut parent, pa, pb);
                }
            }
        }
        (0..parts.len()).all(|p| union_find::root(&mut parent, p) == 0)
    }
}
