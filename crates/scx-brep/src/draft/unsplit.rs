// Written for solidcorex. Apache-2.0.
//! Splits that nothing needs taken out of a body in one call ([`Draft::unsplit`], row PF13947,
//! #4667): faces made one across edges, the edges left at their ends joined, and edges split at a
//! vertex where nothing else ends joined there.
//!
//! The draft's edges are read once into one table of the edges at each vertex, which every merge and
//! join keeps up to date. A run of edges on one curve is joined at once, each loop of its faces
//! rebuilt once, and each face's pcurves are written once, after all the joins. Edges on records of
//! their own are joined pair by pair (each join decides the curve the next one meets), and each
//! rebuilds its two faces' loops: that is paid, and grows with the square of such pieces in a face.

use core::mem::discriminant;
use std::collections::BTreeSet;

use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::cert::Proofs;
use scx_num::units::Resolution;

use super::Draft;
use super::heal::{Stars, Walk};
use crate::document::Document;
use crate::id::{EdgeId, FaceId, VertexId};
use crate::record::EdgeShape;

/// The joins of one way through: the faces whose pcurves are to be written, and whether any was made.
#[derive(Default)]
struct Joins {
    faces: BTreeSet<FaceId>,
    made: bool,
}

/// Whether two pieces that meet in a vertex lie on one line, or on one conic that each has written
/// for itself: the same kind of curve, the middle and both ends of either piece on the other's whole
/// curve to within the resolution. Five points give a conic, and the two share the vertex and the
/// four others. So two halves of a mitre, which are tangent where they meet but lie on two ellipses,
/// stay two. A spline says nothing here. It chooses what to ask the join, whose own bound decides.
fn one_carrier<E>(
    pieces: [&EdgeShape; 2],
    res: Resolution,
    pay: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<bool, E> {
    let [
        EdgeShape::Curve {
            curve: a,
            interval: i,
        },
        EdgeShape::Curve {
            curve: b,
            interval: j,
        },
    ] = pieces
    else {
        return Ok(false);
    };
    if matches!(a, Curve::Nurbs(_)) || discriminant(a) != discriminant(b) {
        return Ok(false);
    }
    for (whole, piece, run) in [(a, b, j), (b, a, i)] {
        for t in [run.min(), run.mid(), run.max()] {
            pay(1)?;
            // closed forms: nothing to search, and no budget to run out of
            let Ok(met) = whole.invert(piece.point(t), None) else {
                return Ok(false);
            };
            if met.foot().distance > res.zone().mm() {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

impl Draft {
    /// Takes splits out of the draft. The two faces at each edge of `merge` are made one as
    /// [`Draft::merge_faces_across`] makes them, and the edges left at its ends are joined where they
    /// are one curve running on, as [`Draft::join_edges_at_anew`] joins them. At each vertex of
    /// `parted`, which the caller has found to be the end of two edges between the same two faces, the
    /// edges are joined where they are one curve, or one line or one conic on two records, as
    /// [`Draft::join_curves_at`] joins them; the last two pieces of a closed edge stay two there.
    /// What is refused is left as it was. Whether anything was done.
    ///
    /// `pay` is asked before each step for the slots, vertices, edges and uses it is to read: for the
    /// draft and its copy, for each vertex, each edge met along a run, each loop read or rebuilt, and
    /// each use a pcurve is written for. A search inside one use's pcurve, or for how far one piece
    /// stands off one face, has a limit of its own and is not counted in it.
    ///
    /// perf: a face with no exact pcurves for its edges is told only when it is written. The joins are
    /// then made again from the merged draft without those of that face, paid again.
    ///
    /// # Errors
    ///
    /// What `pay` answers. The draft is as it was.
    pub fn unsplit<E>(
        &mut self,
        merge: &[EdgeId],
        parted: &BTreeSet<VertexId>,
        doc: &Document,
        mut pay: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<bool, E> {
        pay(self.slots())?;
        let before = self.clone();
        let done = self.unsplit_by(merge, parted, *doc, &mut pay);
        if done.is_err() {
            *self = before;
        }
        done
    }

    fn unsplit_by<E>(
        &mut self,
        merge: &[EdgeId],
        parted: &BTreeSet<VertexId>,
        doc: Document,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<bool, E> {
        let none = BTreeSet::new();
        let mut stars = Stars::of(&self.t);
        let mut freed = BTreeSet::new();
        let mut merged = false;
        for &e in merge {
            pay(1)?;
            let Some(ends) = self.t.edges.get(e).map(|g| g.ends) else {
                continue;
            };
            let fins = self.t.adjacency.get(e).map(|a| a.fins.clone());
            let sides: BTreeSet<FaceId> = fins.iter().flatten().map(|f| f.face).collect();
            self.read_loops(&sides, pay)?;
            if let Ok(plan) = self.plan_faces(e, &none, doc, true) {
                let _ = self.apply_faces(plan, &mut stars);
                merged = true;
                freed.extend(ends.into_iter().filter(|v| !parted.contains(v)));
            }
        }
        // what the joins start from, where a face turns out to have no pcurves
        pay(self.slots())?;
        let (start, at_start) = (self.clone(), stars.clone());
        let mut held: BTreeSet<FaceId> = BTreeSet::new();
        loop {
            let mut joins = Joins::default();
            self.join_runs(&freed, true, &held, &mut stars, doc, &mut joins, pay)?;
            self.join_runs(parted, false, &held, &mut stars, doc, &mut joins, pay)?;
            self.join_carriers(parted, &held, &mut stars, doc, &mut joins, pay)?;
            let known = held.len();
            for &f in &joins.faces {
                if self.write_pcurves_paid(f, doc, pay)?.is_err() {
                    held.insert(f);
                }
            }
            if held.len() == known {
                return Ok(merged || joins.made);
            }
            pay(self.slots())?;
            *self = start.clone();
            stars = at_start.clone();
        }
    }

    /// Joins the edges on one curve at the vertices `at`, a run of them at once. A ring keeps its last
    /// vertex where it may `close`, and its last two where not. No edge of a face of `held` is joined.
    #[allow(clippy::too_many_arguments)] // one step of `unsplit`, on its state
    fn join_runs<E>(
        &mut self,
        at: &BTreeSet<VertexId>,
        close: bool,
        held: &BTreeSet<FaceId>,
        stars: &mut Stars,
        doc: Document,
        out: &mut Joins,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<(), E> {
        let none = BTreeSet::new();
        let mut open = at.clone();
        for &v in at {
            // once more for each vertex a ring keeps, two at most
            loop {
                pay(1)?;
                if !open.contains(&v) || self.t.vertices.get(v).is_none() {
                    break;
                }
                let Ok(link) = self.link(v, &none, stars) else {
                    break;
                };
                let on: BTreeSet<FaceId> = link.faces.iter().copied().collect();
                let closed = link.ends[0] == link.ends[1];
                if !on.is_disjoint(held) {
                    break;
                }
                let chain = match self.walk_at(v, &none, Some(&open), stars, pay)? {
                    Walk::One if closed && !close => break,
                    Walk::One => None,
                    Walk::Ring(verts) => {
                        pay(verts.len())?;
                        if let Some(last) = verts.iter().max() {
                            open.remove(last);
                        }
                        continue;
                    }
                    Walk::Chain(chain) => Some(chain),
                };
                let verts = chain.as_ref().map_or_else(|| vec![v], |c| c.verts.clone());
                pay(verts.len())?;
                if let Some(chain) = &chain
                    && !close
                    && self.closes(&chain.edges)
                {
                    if let Some(last) = verts.iter().max() {
                        open.remove(last);
                    }
                    continue;
                }
                self.read_loops(&on, pay)?;
                let whole = chain.and_then(|c| Some((self.plan_chain(&c, true, doc)?, c)));
                if let Some((plan, chain)) = whole {
                    let _ = self.apply_chain(plan, &chain, stars);
                    out.made = true;
                    out.faces.extend(&on);
                    break;
                }
                // a run that is left whole goes pair by pair
                for w in verts {
                    open.remove(&w);
                    self.read_loops(&on, pay)?;
                    if let Ok(plan) = self.plan_join(w, &none, stars, true, doc) {
                        let _ = self.apply_join(plan, stars);
                        out.made = true;
                        out.faces.extend(&on);
                    }
                }
                break;
            }
        }
        Ok(())
    }

    /// Whether the run `edges` ends where it starts.
    fn closes(&self, edges: &[EdgeId]) -> bool {
        let ends = |e: Option<&EdgeId>| e.and_then(|&e| self.t.edges.get(e)).map(|g| g.ends);
        match (ends(edges.first()), ends(edges.last())) {
            (Some([from, _]), Some([_, to])) => from == to,
            _ => false,
        }
    }

    /// Joins the two edges at each vertex of `at` still there where they lie on one line or conic, each
    /// on a record of its own ([`one_carrier`]) or on one whose intervals do not run on.
    fn join_carriers<E>(
        &mut self,
        at: &BTreeSet<VertexId>,
        held: &BTreeSet<FaceId>,
        stars: &mut Stars,
        doc: Document,
        out: &mut Joins,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<(), E> {
        for &v in at {
            pay(1)?;
            if self.t.vertices.get(v).is_none() {
                continue;
            }
            let &[a, b] = stars.star(v) else {
                continue;
            };
            let (Some(ga), Some(gb)) = (self.t.edges.get(a), self.t.edges.get(b)) else {
                continue;
            };
            // two halves of a closed edge, each with the other's ends, stay two
            if BTreeSet::from(ga.ends) == BTreeSet::from(gb.ends) {
                continue;
            }
            let fins = self.t.adjacency.get(a).map(|x| x.fins.clone());
            let on: BTreeSet<FaceId> = fins.iter().flatten().map(|f| f.face).collect();
            if !on.is_disjoint(held) || !one_carrier([&ga.shape, &gb.shape], doc.resolution(), pay)?
            {
                continue;
            }
            self.read_loops(&on, pay)?;
            let facing = self.facing_at(v, stars);
            if let Some(e) = facing {
                // turned here, and turned back where the join is refused
                self.read_loops(&on, pay)?;
                self.read_loops(&on, pay)?;
                self.turn_edge(e);
            }
            // lines and conics: no knots to cut at, so the join asks nothing of a budget
            let mut nothing = Budget::new(0);
            match self.splice(v, stars, doc, Proofs::Prove, &mut nothing) {
                Ok(plan) => {
                    let _ = self.apply_join(plan, stars);
                    out.made = true;
                    out.faces.extend(&on);
                }
                Err(_) => {
                    if let Some(e) = facing {
                        self.turn_edge(e);
                    }
                }
            }
        }
        Ok(())
    }
}
