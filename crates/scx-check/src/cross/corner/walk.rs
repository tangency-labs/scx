// Written for solidcorex. Apache-2.0.
//! Which uses of a face pass a vertex, from a table of the face's uses that is made once and paid for.
//!
//! A face's loops are gone through at the first ask of a run, a unit for every 64 loops and uses,
//! and where its uses are is kept for the run's other vertices and pairs. An ask after that costs
//! the same however many holes the face has.

use super::{Halt, collapsed};
use scx_brep::{Brep, Edge, EdgeId, Face, FaceId, Use, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, PoisonError};

/// How many edges at vertices, and fins of one edge, one unit of work covers, as for the entries of a rim
/// (`scx_brep`'s body).
const LOOKS: u32 = 256;

/// How many uses and loops of a face one unit covers when its uses are gone through once
/// ([`KeptUses`]).
const USES: u32 = 64;

/// Where the uses of the faces asked about are, for all pairs of one run over one body: each face
/// is gone through at its first ask, paid and with the stop asked on the way, whether or not the
/// body has such a table of its own already. A read cut short is not kept.
#[derive(Default)]
pub(in crate::cross) struct KeptUses(Mutex<BTreeMap<FaceId, Arc<FaceUses>>>);

impl KeptUses {
    fn kept(&self, face: FaceId) -> Option<Arc<FaceUses>> {
        let kept = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        kept.get(&face).map(Arc::clone)
    }

    fn keep(&self, face: FaceId, uses: &Arc<FaceUses>) {
        let mut kept = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        kept.insert(face, Arc::clone(uses));
    }
}

/// A use, by its loop and its place there.
type Place = [usize; 2];

/// How many passes, up to three, and where the first two come in and go out.
type Passing = (usize, [[Place; 2]; 2]);

/// One face's uses, each by its loop and its place there.
#[derive(Default)]
pub(super) struct FaceUses {
    /// The passes through each vertex.
    passes: BTreeMap<VertexId, Passing>,
    /// The first use of each edge in each sense.
    edges: BTreeMap<(EdgeId, bool), Place>,
}

impl FaceUses {
    /// Takes in the pass that comes in by the use at `into`, which ends at `vertex`, and goes out by
    /// `out`, the next use of the loop whose edge is not collapsed. One that starts elsewhere is none.
    fn pass(&mut self, (into, vertex): (Place, VertexId), (out, start): (Place, VertexId)) {
        if start != vertex {
            return;
        }
        let (n, firsts) = self.passes.entry(vertex).or_default();
        if let Some(first) = firsts.get_mut(*n) {
            *first = [into, out];
        }
        *n = (*n + 1).min(3);
    }
}

/// The reads of the edges about vertices on one budget and stop. One that ended answers nothing
/// more: whoever opened it asks [`Walk::ended`] before an answer is taken.
pub(in crate::cross) struct Walk<'w, 'b> {
    pub(super) body: &'b Brep,
    pub(super) budget: &'w mut Budget,
    pub(super) stop: &'w Stop,
    uses: Arc<KeptUses>,
    looks: u32,
    ended: Option<Halt>,
}

/// A pass's out use and in use, and whether each is on a seam.
type Seamed<'b> = ((Use<'b>, Use<'b>), (bool, bool));

impl<'w, 'b> Walk<'w, 'b> {
    /// A walk that keeps where the faces' uses are in `uses`, the run's.
    pub(in crate::cross) fn over(
        uses: &Arc<KeptUses>,
        body: &'b Brep,
        budget: &'w mut Budget,
        stop: &'w Stop,
    ) -> Self {
        Self {
            body,
            budget,
            stop,
            uses: Arc::clone(uses),
            looks: 0,
            ended: None,
        }
    }

    /// A walk with nothing kept yet.
    #[cfg(test)]
    pub(in crate::cross) fn new(body: &'b Brep, budget: &'w mut Budget, stop: &'w Stop) -> Self {
        Self::over(&Arc::default(), body, budget, stop)
    }

    /// Whether every read so far was made.
    ///
    /// # Errors
    ///
    /// Why one was not: the stop, or the budget's end.
    pub(in crate::cross) fn ended(&self) -> Result<(), Halt> {
        self.ended.map_or(Ok(()), Err)
    }

    /// Asks the stop, then for `units`; `None` from the first time either refuses.
    fn pay(&mut self, units: u64) -> Option<()> {
        if self.ended.is_none() {
            if self.stop.check().is_err() {
                self.ended = Some(Halt::Cancelled);
            } else if self.budget.charge(units).is_err() {
                self.ended = Some(Halt::Exhausted);
            }
        }
        self.ended.is_none().then_some(())
    }

    /// Pays for going on past one more vertex.
    pub(super) fn step(&mut self) -> Option<()> {
        self.pay(1)
    }

    /// Counts one more read in `reads`, and pays a unit before each `each`th.
    fn count(&mut self, reads: &mut u32, each: u32) -> Option<()> {
        *reads += 1;
        if *reads < each {
            return Some(());
        }
        *reads = 0;
        self.pay(1)
    }

    /// Pays for one more edge at a vertex looked at: a unit before each [`LOOKS`]th.
    fn look(&mut self) -> Option<()> {
        let mut looks = self.looks;
        let paid = self.count(&mut looks, LOOKS);
        self.looks = looks;
        paid
    }

    /// Where face `f`'s uses are, gone through and paid for at the run's first ask.
    // perf: each use of a face once a run, for a face with a vertex shared by a pair that comes here.
    fn uses(&mut self, f: Face<'b>) -> Option<Arc<FaceUses>> {
        self.pay(0)?;
        if let Some(kept) = self.uses.kept(f.id()) {
            return Some(kept);
        }
        let read = Arc::new(self.gone_through(f.uses())?);
        self.uses.keep(f.id(), &read);
        Some(read)
    }

    /// Where `uses`, those of a face in the order of its loops, are; `None` where the walk ended on
    /// the way. Each use is read once: a run of collapsed ones lies between the two uses of a pass,
    /// and a loop's last pass goes out by its first use that is not collapsed.
    pub(super) fn gone_through(&mut self, uses: impl Iterator<Item = Use<'b>>) -> Option<FaceUses> {
        let (mut read, mut looks) = (FaceUses::default(), 0);
        let mut lp = None;
        // the loop's first use that is not collapsed, and the last so far
        let (mut first, mut last) = (None, None);
        for u in uses {
            let at = [u.lp().index(), u.position()];
            if lp != Some(at[0]) {
                if let (Some(into), Some(out)) = (last.take(), first.take()) {
                    read.pass(into, out);
                }
                lp = Some(at[0]);
                self.count(&mut looks, USES)?;
            }
            self.count(&mut looks, USES)?;
            let e = u.edge();
            let sense = u.sense() == Sense::Forward;
            read.edges.entry((e.id(), sense)).or_insert(at);
            if collapsed(e.shape()) {
                continue;
            }
            let out = (at, u.start().id());
            if let Some(into) = last.replace((at, u.end().id())) {
                read.pass(into, out);
            }
            first.get_or_insert(out);
        }
        if let (Some(into), Some(out)) = (last, first) {
            read.pass(into, out);
        }
        Some(read)
    }

    /// The use of `edge` on face `f`, the first in its radial order.
    pub(super) fn use_of(&mut self, f: Face<'b>, edge: Edge<'b>) -> Option<Use<'b>> {
        let kept = self.uses(f)?;
        for fin in edge.fins() {
            self.look()?;
            if fin.face == f.id() {
                let key = (edge.id(), fin.sense == Sense::Forward);
                return f.use_at(*kept.edges.get(&key)?);
            }
        }
        None
    }

    /// Whether `edge` is a seam of face `f` ([`seam`](crate::cross::seam)): it has more than one fin
    /// and all are `f`'s. The first two are read for nothing.
    fn is_seam(&mut self, edge: Edge<'b>, f: Face<'b>) -> Option<bool> {
        for (k, fin) in edge.fins().enumerate() {
            if k > 1 {
                self.look()?;
            }
            if fin.face != f.id() {
                return Some(false);
            }
        }
        Some(edge.fins().len() > 1)
    }

    /// Every pass of face `f` through `vertex`, in the order of its loops, each its out use and in
    /// use: [`pass_uses`](Walk::pass_uses)'s one pass, or where the face touches itself at the vertex,
    /// its two plain passes, neither use a seam (module doc, "A face passing twice", row `PF5356`).
    /// `None` where it passes otherwise, three times or more among them.
    pub(super) fn passes(
        &mut self,
        f: Face<'b>,
        vertex: VertexId,
    ) -> Option<Vec<(Use<'b>, Use<'b>)>> {
        let kept = self.uses(f)?;
        let &(n, firsts) = kept.passes.get(&vertex)?;
        let mut passes = Vec::new();
        for &[into, out] in firsts.get(..n)? {
            let (w, u) = (f.use_at(out)?, f.use_at(into)?);
            let seams = (self.is_seam(w.edge(), f)?, self.is_seam(u.edge(), f)?);
            passes.push(((w, u), seams));
        }
        if passes.iter().all(|(_, seams)| *seams == (false, false)) {
            return Some(passes.into_iter().map(|(pass, _)| pass).collect());
        }
        let [p, q] = *passes.as_slice() else {
            return None;
        };
        // One pass leaves along the seam and the other comes back along it.
        let crossing = |((w1, u1), out): Seamed<'b>, ((w2, u2), back): Seamed<'b>| {
            (out == (true, false) && back == (false, true) && w1.edge().id() == u2.edge().id())
                .then_some((w2, u1))
        };
        crossing(p, q).or_else(|| crossing(q, p)).map(|p| vec![p])
    }

    /// The out use and the in use of face `f`'s one pass through `vertex` (module doc, "Each
    /// face's sector"): the pass's own two uses, neither a seam; or, where the face's seam runs
    /// into the vertex (a cylinder's seam line meeting its rim there, row `PF2850`), the loop
    /// passing it twice, in along a use and out along the seam, then back in along the seam's
    /// other use and out along another, the in use of the one pass and the out use of the other:
    /// the seam is no boundary of the face's points, which lie either side of it as one sector.
    /// `None` where the face passes the vertex otherwise ([`passes`](Walk::passes): twice, plainly).
    pub(super) fn pass_uses(
        &mut self,
        f: Face<'b>,
        vertex: VertexId,
    ) -> Option<(Use<'b>, Use<'b>)> {
        match self.passes(f, vertex)?.as_slice() {
            [p] => Some(*p),
            _ => None,
        }
    }

    /// The edge that edge `e` runs on into at its end `vertex` where that is a pass-through vertex
    /// of the joint (module doc, "A pass-through vertex"): each of the two faces `e` bounds passes
    /// `vertex` once ([`pass_uses`](Walk::pass_uses): plainly, or across its own seam), from `e` onto
    /// one other edge, the same for both. `None` otherwise.
    pub(super) fn through(&mut self, e: Edge<'b>, vertex: VertexId) -> Option<Edge<'b>> {
        self.step()?;
        let mut fins = e.fins();
        if fins.len() != 2 {
            return None;
        }
        let (fa, fb) = (
            self.body.face(fins.next()?.face)?,
            self.body.face(fins.next()?.face)?,
        );
        if fa.id() == fb.id() {
            return None;
        }
        let mut next = |f: Face<'b>| {
            let (w, u) = self.pass_uses(f, vertex)?;
            let (iu, iw) = (u.edge().id(), w.edge().id());
            if iu == e.id() && iw != e.id() {
                Some(w.edge())
            } else if iw == e.id() && iu != e.id() {
                Some(u.edge())
            } else {
                None
            }
        };
        let (na, nb) = (next(fa)?, next(fb)?);
        (na.id() == nb.id()).then_some(na)
    }

    /// Whether a seam of face `f` ends at `vertex`.
    pub(super) fn seam_ends_at(&mut self, f: Face<'b>, vertex: VertexId) -> bool {
        self.pay(0)
            .and_then(|()| {
                for e in self.body.vertex(vertex)?.edges() {
                    self.look()?;
                    if self.is_seam(e, f)? {
                        return Some(true);
                    }
                }
                None
            })
            .unwrap_or(false)
    }
}
