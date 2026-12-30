// Written for solidcorex. Apache-2.0.
//! Rail ends that stand on a vertex the body had (row PF9838, #641).
//!
//! One foot was rounded before, its rail starting at the contact, and the other foot's rail
//! starts there too. Left two, the body has two vertices at one place. The rail end takes the
//! old vertex: which one is settled for every support before the draft is changed, and the
//! distance each edge's end is moved by is on the vertex's record.
//! [`Insert::touch_edges_across`] takes the touches inside both edges.

use std::collections::{BTreeMap, BTreeSet};

use super::{
    EdgeShape, FaceId, Insert, InsertError, NewVertex, Point3, VertexId, record_end,
    vertex_curve_gap,
};
use scx_brep::{Brep, Draft, Vertex};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::EdgeEnd;
use scx_num::tol::{coincidence_reach_3d, within_coincidence_tol};
use scx_num::units::Accuracy;

/// How many steps of a walk are paid for at once, with one look at the stop.
const BLOCK: usize = 64;

/// How many rail ends of the insert stand on each vertex of a support.
pub(super) type Ends = BTreeMap<(FaceId, VertexId), usize>;

/// What takes the pay for the next steps: the budget, after a look at the stop.
type Pay<'p> = dyn FnMut(u64) -> Result<(), InsertError> + 'p;

/// A look at the stop, then `budget` charged.
pub(super) fn paying<'p>(
    budget: &'p mut Budget,
    stop: &'p Stop,
) -> impl FnMut(u64) -> Result<(), InsertError> + 'p {
    move |units| {
        stop.check().map_err(|_| InsertError::Stopped)?;
        Ok(budget.charge(units)?)
    }
}

/// Pays for the next block of a walk of `n` steps where step `k` starts one.
pub(super) fn step(k: usize, n: usize, pay: &mut Pay<'_>) -> Result<(), InsertError> {
    if k.is_multiple_of(BLOCK) {
        pay(n.saturating_sub(k).min(BLOCK) as u64)?;
    }
    Ok(())
}

/// The old vertex each new rail end of `met` stands on, within the coincidence at the body's
/// resolution: one on another loop of a support of that end. All its supports have a say, so the
/// answer depends on neither their order nor their loops'.
///
/// # Errors
///
/// [`InsertError::RailEnd`] where an end stands on two of them.
// perf: one read of each use of a support with a new rail end and another loop, then a distance
// for each old vertex within reach along x
fn recipients(
    draft: &Draft,
    old: &Brep,
    met: &Ends,
    pay: &mut Pay<'_>,
) -> Result<BTreeMap<VertexId, VertexId>, InsertError> {
    let res = old.resolution();
    let mut on_face: BTreeMap<FaceId, BTreeMap<VertexId, BTreeSet<usize>>> = BTreeMap::new();
    for (k, &(face, v)) in met.keys().enumerate() {
        step(k, met.len(), pay)?;
        if old.vertex(v).is_none() {
            on_face.entry(face).or_default().insert(v, BTreeSet::new());
        }
    }
    let mut stands: BTreeMap<VertexId, BTreeSet<VertexId>> = BTreeMap::new();
    for (face, mut ends) in on_face {
        pay(1)?;
        let Some(face) = draft.face(face) else {
            continue;
        };
        let loops = &face.record().loops;
        if loops.len() < 2 {
            continue;
        }
        let mut olds: BTreeMap<VertexId, BTreeSet<usize>> = BTreeMap::new();
        for (l, uses) in loops.iter().map(|l| &l.uses).enumerate() {
            for (k, u) in uses.iter().enumerate() {
                step(k, uses.len(), pay)?;
                for v in draft
                    .edge(u.edge)
                    .into_iter()
                    .flat_map(scx_brep::Edge::ends)
                {
                    if let Some(on) = ends.get_mut(&v) {
                        on.insert(l);
                    } else if old.vertex(v).is_some() {
                        olds.entry(v).or_default().insert(l);
                    }
                }
            }
        }
        let mut places: Vec<(Point3, Accuracy, VertexId)> = Vec::with_capacity(olds.len());
        for (k, &w) in olds.keys().enumerate() {
            step(k, olds.len(), pay)?;
            if let Some(at) = old.vertex(w) {
                let own = at.accuracy().map_or(Accuracy::ZERO, |a| a.acc);
                places.push((at.point(), own, w));
            }
        }
        places.sort_by(|a, b| a.0.x.total_cmp(&b.0.x).then(a.2.cmp(&b.2)));
        let widest = (places.iter().map(|p| p.1))
            .max_by(|a, b| a.length().mm().total_cmp(&b.length().mm()))
            .unwrap_or(Accuracy::ZERO);
        for (v, on) in ends {
            pay(1)?;
            let Some(p) = draft.vertex(v).map(Vertex::point) else {
                continue;
            };
            let size = p.x.abs().max(p.y.abs()).max(p.z.abs());
            // twice the reach: the window's own rounding leaves nobody out
            let far = 2.0 * coincidence_reach_3d(res, Accuracy::ZERO, widest, size).mm();
            let from = places.partition_point(|w| w.0.x < p.x - far);
            for (at, own, w) in places.iter().skip(from) {
                if at.x > p.x + far {
                    break;
                }
                pay(1)?;
                let gap = (*at - p).length();
                let apart = olds.get(w).is_some_and(|loops| !loops.is_subset(&on));
                if apart && within_coincidence_tol(res, gap, Accuracy::ZERO, *own, size) {
                    stands.entry(v).or_default().insert(*w);
                }
            }
        }
    }
    let mut into = BTreeMap::new();
    for (v, olds) in stands {
        pay(1)?;
        let mut olds = olds.into_iter();
        let Some(w) = olds.next() else {
            continue;
        };
        if olds.next().is_some() {
            return Err(refused(draft, v, w));
        }
        into.insert(v, w);
    }
    Ok(into)
}

/// The first two loops of `face` with a use that starts at `v`, made one in the first's place:
/// the first walked from `v` back to it, then the second. A face with one such loop, or none, is
/// left as it is. All of it is paid for before the face is written: a use each to look for `v`,
/// then two for the fins [`Draft::edit_face`] lists before and after.
///
/// # Errors
///
/// The face unchanged, where the grant is short or the stop is set.
// perf: every use of the face is read, past the second loop too, and listed twice where two loops
// are joined. `face_mut` would list none, but drops what the face holds of its other loops
pub(super) fn join_loops(
    draft: &mut Draft,
    face: FaceId,
    v: VertexId,
    pay: &mut Pay<'_>,
) -> Result<(), InsertError> {
    let bad = InsertError::Loop { face };
    let rec = draft.face(face).ok_or_else(|| bad.clone())?;
    let mut through: Vec<(usize, usize)> = Vec::with_capacity(2);
    let mut all = 0;
    for (l, uses) in rec.record().loops.iter().map(|l| &l.uses).enumerate() {
        all += uses.len() as u64;
        let mut first = None;
        for (k, u) in uses.iter().enumerate() {
            step(k, uses.len(), pay)?;
            let e = draft
                .edge(u.edge)
                .filter(|_| first.is_none() && through.len() < 2);
            if e.is_some_and(|e| e.geometry().start(u.sense) == v) {
                first = Some((l, k));
            }
        }
        through.extend(first);
    }
    let &[(la, ka), (lb, kb)] = through.as_slice() else {
        return Ok(());
    };
    pay(2 * all)?;
    draft
        .edit_face(face, |rec| {
            let mut b = rec.loops.remove(lb).uses;
            b.rotate_left(kb);
            if let Some(a) = rec.loops.get_mut(la) {
                a.uses.rotate_left(ka);
                a.uses.extend(b);
            }
        })
        .ok_or(bad)
}

/// Rail end `end` cannot be made the old vertex `old`.
fn refused(draft: &Draft, end: VertexId, old: VertexId) -> InsertError {
    match draft.vertex(end).map(Vertex::point) {
        Some(at) => InsertError::RailEnd { vertex: old, at },
        None => InsertError::Rib { vertex: old },
    }
}

/// The old vertices one vertex would be the new one of.
#[derive(Default)]
struct Sources {
    /// The first read.
    one: Option<VertexId>,
    /// Whether another was read.
    two: bool,
    /// The first in order of those an opened line parted.
    parted: Option<VertexId>,
}

impl Sources {
    fn add(&mut self, v: VertexId, parted: bool) {
        self.two |= *self.one.get_or_insert(v) != v;
        if parted {
            self.parted = Some(self.parted.map_or(v, |p| p.min(v)));
        }
    }
}

impl Insert<'_> {
    /// Looks, before any end is moved, at what the vertices of `kept` would be new vertices of, once
    /// each end of `into` is the old one it stands on: the entries moved there and those that have that
    /// id already. One of two vertices an opened line parted ([`super::taken`]) shares its new vertex
    /// with no other, its partner or a third. A vertex that is itself one of two counts as its own,
    /// the one kept and the one that goes.
    ///
    /// # Errors
    ///
    /// [`InsertError::TouchLine`] at the one of the two; a spent budget and a stop.
    // perf: with an opened line, one read of the vertices made
    fn parted_stay_two(
        &self,
        into: &BTreeMap<VertexId, VertexId>,
        kept: &BTreeSet<VertexId>,
        pay: &mut Pay<'_>,
    ) -> Result<(), InsertError> {
        if self.opened.is_empty() {
            return Ok(());
        }
        let mut of: BTreeMap<VertexId, Sources> = BTreeMap::new();
        for (k, &w) in kept.iter().enumerate() {
            step(k, kept.len(), pay)?;
            let mut own = Sources::default();
            if self.opened.contains_key(&w) {
                own.add(w, true);
            }
            of.insert(w, own);
        }
        for (k, (&gone, w)) in into.iter().enumerate() {
            step(k, into.len(), pay)?;
            if self.opened.contains_key(&gone)
                && let Some(of) = of.get_mut(w)
            {
                of.add(gone, true);
            }
        }
        for (k, n) in self.verts.iter().enumerate() {
            step(k, self.verts.len(), pay)?;
            if let Some(of) = of.get_mut(into.get(&n.id).unwrap_or(&n.id)) {
                of.add(n.at, self.opened.contains_key(&n.at));
            }
        }
        let n = of.len();
        for (k, (w, of)) in of.into_iter().enumerate() {
            step(k, n, pay)?;
            if let Some(v) = of.parted.filter(|_| of.two) {
                let at = self.body.vertex(w).map(Vertex::point);
                return Err(self.two_at_one(v, at.unwrap_or(Point3::ORIGIN)));
            }
        }
        Ok(())
    }

    /// Makes `gone` the vertex `keep`, where a rail on `support` touches an edge that ends there, if
    /// [`Self::parted_stay_two`] lets it. A `gone` that is itself one of two an opened line parted
    /// is kept in mind as `keep`'s, for the merges after this one.
    ///
    /// # Errors
    ///
    /// Those of [`Self::parted_stay_two`] and [`Insert::merge_vertex`].
    // perf: with an opened line, one read of the vertices made for each such touch
    pub(super) fn merge_touching(
        &mut self,
        [gone, keep]: [VertexId; 2],
        support: FaceId,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let into = BTreeMap::from([(gone, keep)]);
        let mut pay = paying(budget, self.stop);
        self.parted_stay_two(&into, &BTreeSet::from([keep]), &mut pay)?;
        drop(pay);
        if self.opened.contains_key(&gone)
            && let Some(point) = self.draft.vertex(keep).map(Vertex::point)
        {
            self.verts.push(NewVertex {
                at: gone,
                id: keep,
                point,
                faces: vec![support],
                local: None,
            });
        }
        self.merge_vertex(gone, keep, budget)
    }

    /// Makes each new rail end of `met` that stands on an old vertex ([`recipients`]) that vertex,
    /// and gives the one each was made. The vertex's record then covers every curve end there,
    /// measured from it.
    ///
    /// # Errors
    ///
    /// [`InsertError::RailEnd`], the draft unchanged, where an end stands on two old vertices,
    /// where an edge that joined two vertices would be left at one, and where the distance a
    /// moved end has from the vertex is not bounded. [`InsertError::TouchLine`], the draft
    /// unchanged too, where it would be the new vertex of two an opened line parted, or of one of
    /// them and a third ([`Self::parted_stay_two`]).
    // perf: one read of the draft's edge table and of the vertices made, where any end is moved
    pub(super) fn onto_old_vertices(
        &mut self,
        met: &Ends,
        budget: &mut Budget,
    ) -> Result<BTreeMap<VertexId, VertexId>, InsertError> {
        let mut pay = paying(budget, self.stop);
        let into = recipients(self.draft, self.body, met, &mut pay)?;
        if into.is_empty() {
            return Ok(into);
        }
        let kept: BTreeSet<VertexId> = into.values().copied().collect();
        self.parted_stay_two(&into, &kept, &mut pay)?;
        let zone = self.res.zone().mm();
        let mut moved = Vec::new();
        let mut stands_off: BTreeMap<VertexId, (f64, EdgeEnd)> = BTreeMap::new();
        let edges = self.draft.edges();
        let n = edges.len();
        for (k, e) in edges.enumerate() {
            step(k, n, &mut pay)?;
            let was = e.ends();
            let ends = was.map(|v| into.get(&v).copied().unwrap_or(v));
            if !ends.iter().any(|v| kept.contains(v)) {
                continue;
            }
            pay(1)?;
            let ways = [(0, EdgeEnd::Start), (1, EdgeEnd::End)];
            for (((from, to), other), (side, end)) in
                was.into_iter().zip(ends).zip([ends[1], ends[0]]).zip(ways)
            {
                if from != to && other == to && was[0] != was[1] {
                    return Err(refused(self.draft, from, to));
                }
                let Some(at) = self.draft.vertex(to).filter(|_| kept.contains(&to)) else {
                    continue;
                };
                let off = match e.shape() {
                    Some(EdgeShape::Curve { curve, interval }) => {
                        let t = if side == 0 {
                            interval.min()
                        } else {
                            interval.max()
                        };
                        vertex_curve_gap(at.point(), curve, t).ok()
                    }
                    _ => None,
                };
                match off.map(|g| g.upper()) {
                    Some(off) if off > zone => {
                        let most = stands_off.entry(to).or_insert((off, end));
                        if off > most.0 {
                            *most = (off, end);
                        }
                    }
                    None if from != to => return Err(refused(self.draft, from, to)),
                    _ => {}
                }
            }
            if ends != was {
                moved.push((e.id(), ends));
            }
        }
        for (k, (id, ends)) in moved.iter().enumerate() {
            step(k, moved.len(), &mut pay)?;
            if let Some(g) = self.draft.edge_mut(*id) {
                g.ends = *ends;
            }
        }
        let made = self.verts.len();
        for (k, n) in self.verts.iter_mut().enumerate() {
            step(k, made, &mut pay)?;
            if let Some(&w) = into.get(&n.id) {
                n.id = w;
            }
        }
        for (&end, &w) in &into {
            self.pass_on(end, w);
            let one = (self.draft).merge_vertices(&[end], w, &mut || pay(1))?;
            one.ok_or(InsertError::Rib { vertex: w })?;
        }
        for (w, (off, end)) in stands_off {
            // An accuracy that cannot be held is left as it was, as by `cover_ends`.
            let _kept = record_end(self.draft, w, (off, end));
        }
        Ok(into)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::super::{OverflowPlan, vertex_reach};
    use super::{BLOCK, Ends, Insert, InsertError, join_loops, paying, recipients};
    use crate::plan::BlendAsk;
    use scx_brep::{
        Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceId, LoopRecord, VertexId,
        VertexRecord,
    };
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, Owed, Recorded};
    use scx_num::frame::Sense;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector3d::Point3;
    use std::collections::{BTreeMap, BTreeSet};
    use std::sync::Arc;

    /// A loop of one closed edge at `v`, put last on `face` or first; its curve is `like`'s.
    fn ring(d: &mut Draft, face: FaceId, v: VertexId, last: bool, like: &EdgeUse) {
        let shape: EdgeShape = d.edge(like.edge).unwrap().geometry().shape.clone();
        let e = d.add_edge(EdgeGeom::new(shape, [v; 2])).unwrap();
        let l = LoopRecord::new(vec![EdgeUse::new(e, Sense::Forward, like.geom.clone())]);
        let loops = &mut d.face_mut(face).unwrap().loops;
        let at = if last { loops.len() } else { 0 };
        loops.insert(at, l);
    }

    /// A block of side 20 and two of its faces.
    fn cube() -> (Brep, [FaceId; 2]) {
        let doc = Document::default();
        let mut own = scx_brep::op::PlainCx::new();
        let side = [Length::from_mm(20.0); 3];
        let b = scx_make::block(&scx_num::frame::Frame::WORLD, side, &mut own.cx(&doc))
            .unwrap()
            .body;
        let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        (b, [faces[0], faces[1]])
    }

    fn asked(d: &Draft, old: &Brep, met: &Ends) -> Result<Vec<(VertexId, VertexId)>, InsertError> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let into = recipients(d, old, met, &mut paying(&mut budget, &stop))?;
        Ok(into.into_iter().collect())
    }

    /// The new ends of two vertices an opened line parted, kept two where they were made, would be one
    /// again on the one old vertex they stand on, and so would one of them and a third's that is that
    /// vertex already: refused at the line's point, in either order, with nothing moved and the pass
    /// paid for. Ends that no line parted take it, and so do two that stand on an old vertex each.
    #[test]
    fn ends_an_opening_parted_do_not_meet_on_an_old_vertex() {
        #[derive(Debug, Clone, Copy, PartialEq)]
        enum Case {
            OneOld,
            Third,
            Unmarked,
            TwoOld,
        }
        let (body, [f, _]) = cube();
        let like = body.face(f).unwrap().record().loops[0].uses[0].clone();
        let shape = body.edge(like.edge).unwrap().geometry().shape.clone();
        let [w, w2] = body.edge(like.edge).unwrap().ends();
        let place = |v| body.vertex(v).unwrap().point();
        let others: Vec<VertexId> = (body.vertices().map(scx_brep::Vertex::id))
            .filter(|&v| v != w && v != w2)
            .collect();
        let &[a, b, c, ..] = others.as_slice() else {
            panic!("a cube")
        };
        let asks = [BlendAsk {
            edges: vec![body.edges().next().unwrap().id()],
            size: crate::Size::Radius(Length::from_mm(0.1)),
            section: scx_surface::blend::Section::Circle,
        }];
        let tol = body.resolution().approx();
        let run = |case: Case, [p, q]: [VertexId; 2], limit: u64, stop: &Stop| {
            let (mut free, never) = (Budget::unlimited(), Stop::new());
            let mut plan = crate::plan::plan(&body, &asks, tol, &mut free, &never).unwrap();
            plan.open(&[[a, b]]);
            let rolls = OverflowPlan::default();
            let mut draft = body.edit();
            draft.face_mut(f).unwrap().loops.clear();
            let reach = vertex_reach(tol.mm(), 0.0);
            let mut ins = Insert::over(&mut draft, &body, &plan, &asks, &rolls, &[], reach, stop);
            // `p`'s new end at `w`; `q`'s there too, or at the line's other end, `w2`
            let apart = case == Case::TwoOld;
            let mut met = Ends::new();
            let mut made = Vec::new();
            for (at, there) in [(p, false), (q, apart)] {
                if case == Case::Third && at == b {
                    continue;
                }
                let to = place(if there { w2 } else { w });
                let far = place(if there { w } else { w2 });
                ins.stop = &never;
                let end = ins.vertex_at(at, to, Some(f), &mut free).unwrap();
                ins.stop = stop;
                let far = ins.draft.add_vertex(VertexRecord::new(far)).unwrap();
                let ends = if there { [far, end] } else { [end, far] };
                let e = ins
                    .draft
                    .add_edge(EdgeGeom::new(shape.clone(), ends))
                    .unwrap();
                let on = EdgeUse::new(e, Sense::Forward, like.geom.clone());
                let loops = &mut ins.draft.face_mut(f).unwrap().loops;
                loops.push(LoopRecord::new(vec![on]));
                met.insert((f, end), 2);
                made.push((e, usize::from(there), end));
            }
            ring(ins.draft, f, w, true, &like);
            if apart {
                ring(ins.draft, f, w2, true, &like);
            }
            match case {
                Case::Unmarked => ins.opened.clear(),
                Case::Third => ins.verts.push(super::super::NewVertex {
                    at: c,
                    id: w,
                    point: place(w),
                    faces: vec![f],
                    local: None,
                }),
                Case::OneOld | Case::TwoOld => {}
            }
            let mut budget = Budget::new(limit);
            let got = ins.onto_old_vertices(&met, &mut budget);
            let ends: Vec<_> = (made.iter())
                .map(|&(e, side, was)| (was, ins.draft.edge(e).unwrap().ends()[side]))
                .collect();
            (got.map(|into| into.len()), ends, budget.used())
        };
        let stop = Stop::new();
        for order in [[a, b], [b, a]] {
            for case in [Case::OneOld, Case::Third] {
                let (got, ends, used) = run(case, order, u64::MAX, &stop);
                assert!(
                    matches!(got, Err(InsertError::TouchLine { vertex, at })
                        if [a, b].contains(&vertex) && at == place(vertex)),
                    "{case:?} {order:?}: {got:?}"
                );
                assert!(ends.iter().all(|(was, is)| was == is), "{case:?} {ends:?}");
                let (got, ends, _) = run(case, order, used - 1, &stop);
                assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
                assert!(ends.iter().all(|(was, is)| was == is), "{case:?} {ends:?}");
            }
            for (case, wanted) in [(Case::Unmarked, [w, w]), (Case::TwoOld, [w, w2])] {
                let (got, ends, _) = run(case, order, u64::MAX, &stop);
                assert_eq!(got.unwrap(), 2, "{case:?} {order:?}");
                assert_ne!(ends[0].0, ends[1].0, "{case:?}: two were made");
                assert_eq!([ends[0].1, ends[1].1], wanted, "{case:?} {order:?}");
            }
        }
        stop.set();
        let (got, ..) = run(Case::OneOld, [a, b], u64::MAX, &stop);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    }

    /// PF10807: rails' ends made a side's own vertex `w` one at a time, as where a round rail touches
    /// it there. The second of two an opened line parted is refused whichever is first, though the
    /// first has `w`'s id by then; so is one where a third has it, and two with no entry of their own
    /// that are the parted ones themselves. Nothing is moved by a refusal or a short grant. The merge
    /// is made for one parted end, for an old vertex each, and for both where no line was opened.
    #[test]
    fn ends_an_opening_parted_are_not_merged_into_one_vertex_in_turn() {
        #[derive(Debug, Clone, Copy, PartialEq)]
        enum Case {
            Parted,
            Third,
            Bare,
            Unmarked,
            TwoOld,
        }
        let (body, [f, _]) = cube();
        let like = body.face(f).unwrap().record().loops[0].uses[0].edge;
        let shape = body.edge(like).unwrap().geometry().shape.clone();
        let [w, w2] = body.edge(like).unwrap().ends();
        let others: Vec<VertexId> = (body.vertices().map(scx_brep::Vertex::id))
            .filter(|&v| v != w && v != w2)
            .collect();
        let &[a, b, c, ..] = others.as_slice() else {
            panic!("a cube")
        };
        let asks = [BlendAsk {
            edges: vec![body.edges().next().unwrap().id()],
            size: crate::Size::Radius(Length::from_mm(0.1)),
            section: scx_surface::blend::Section::Circle,
        }];
        let tol = body.resolution().approx();
        // the answers to the two merges, the vertices each new edge ends at, and the work done
        let run = |case: Case, turned: bool, limit: u64| {
            let (mut free, stop) = (Budget::unlimited(), Stop::new());
            let mut plan = crate::plan::plan(&body, &asks, tol, &mut free, &stop).unwrap();
            plan.open(&[[a, b]]);
            let rolls = OverflowPlan::default();
            let mut draft = body.edit();
            let reach = vertex_reach(tol.mm(), 0.0);
            let mut ins = Insert::over(&mut draft, &body, &plan, &asks, &rolls, &[], reach, &stop);
            let point = body.vertex(w).unwrap().point();
            let entry = |at, id| super::super::NewVertex {
                at,
                id,
                point,
                faces: vec![f],
                local: None,
            };
            let mut made = Vec::new();
            for at in [a, b] {
                let id = ins.draft.add_vertex(VertexRecord::new(point)).unwrap();
                let e = EdgeGeom::new(shape.clone(), [id, w2]);
                made.push((id, ins.draft.add_edge(e).unwrap()));
                if case != Case::Bare {
                    ins.verts.push(entry(at, id));
                }
            }
            match case {
                Case::Third => ins.verts.push(entry(c, w)),
                Case::Bare => {
                    let [x, y] = [made[0].0, made[1].0];
                    ins.opened =
                        BTreeMap::from([(x, BTreeSet::from([y])), (y, BTreeSet::from([x]))]);
                }
                Case::Unmarked => ins.opened.clear(),
                Case::Parted | Case::TwoOld => {}
            }
            if turned {
                made.reverse();
            }
            let to = [w, if case == Case::TwoOld { w2 } else { w }];
            let mut budget = Budget::new(limit);
            let got = [0, 1].map(|k| ins.merge_touching([made[k].0, to[k]], f, &mut budget));
            let ends = [0, 1].map(|k| ins.draft.edge(made[k].1).unwrap().ends()[0]);
            (got, ends, [made[0].0, made[1].0], budget.used())
        };
        let refused = |got: &Result<(), InsertError>, of: [VertexId; 2]| matches!(got, Err(InsertError::TouchLine { vertex, .. }) if of.contains(vertex));
        for turned in [false, true] {
            for case in [Case::Unmarked, Case::TwoOld] {
                let (got, ends, _, _) = run(case, turned, u64::MAX);
                let to = [w, if case == Case::TwoOld { w2 } else { w }];
                assert!(got.iter().all(Result::is_ok), "{case:?} {turned}: {got:?}");
                assert_eq!(ends, to, "{case:?} {turned}");
            }
            for case in [Case::Parted, Case::Bare] {
                let (got, ends, was, used) = run(case, turned, u64::MAX);
                let of = if case == Case::Bare { was } else { [a, b] };
                let right = got[0].is_ok() && refused(&got[1], of);
                assert!(right, "{case:?} {turned}: {got:?}");
                assert_eq!(ends, [w, was[1]], "{case:?} {turned}: the second stays");
                let (got, ends, was, _) = run(case, turned, used - 1);
                assert!(matches!(got[1], Err(InsertError::Exhausted(_))), "{got:?}");
                assert_eq!(ends, [w, was[1]], "{case:?} {turned}");
            }
            let (got, ends, was, _) = run(Case::Third, turned, u64::MAX);
            assert!(got.iter().all(|g| refused(g, [a, b])), "{turned}: {got:?}");
            assert_eq!(ends, was, "{turned}: neither is moved");
        }
    }

    /// Every walk of the look before the ends are moved is paid for in blocks, the last over the
    /// vertices kept too: a stop set at any of them ends it there.
    #[test]
    fn the_look_for_parted_ends_is_paid_for_in_blocks() {
        const KEPT: u32 = 200;
        let (body, _) = cube();
        let ids: Vec<VertexId> = body.vertices().map(scx_brep::Vertex::id).collect();
        let asks = [BlendAsk {
            edges: vec![body.edges().next().unwrap().id()],
            size: crate::Size::Radius(Length::from_mm(0.1)),
            section: scx_surface::blend::Section::Circle,
        }];
        let tol = body.resolution().approx();
        let (mut free, stop) = (Budget::unlimited(), Stop::new());
        let mut plan = crate::plan::plan(&body, &asks, tol, &mut free, &stop).unwrap();
        plan.open(&[[ids[0], ids[1]]]);
        let rolls = OverflowPlan::default();
        let mut draft = body.edit();
        let kept: BTreeSet<VertexId> = (0..KEPT)
            .map(|_| draft.add_vertex(VertexRecord::new(Point3::ORIGIN)).unwrap())
            .collect();
        let reach = vertex_reach(tol.mm(), 0.0);
        let ins = Insert::over(&mut draft, &body, &plan, &asks, &rolls, &[], reach, &stop);
        let look = |asked: usize| {
            let mut paid: Vec<u64> = Vec::new();
            let got = ins.parted_stay_two(&BTreeMap::new(), &kept, &mut |n| {
                if paid.len() == asked {
                    return Err(InsertError::Stopped);
                }
                paid.push(n);
                Ok(())
            });
            (got, paid)
        };
        let (got, paid) = look(usize::MAX);
        assert!(got.is_ok(), "{got:?}");
        // the vertices kept walked twice, nothing moved and nothing made
        assert_eq!(paid, [64, 64, 64, 8, 64, 64, 64, 8]);
        for k in 0..paid.len() {
            let (got, before) = look(k);
            assert!(
                matches!(got, Err(InsertError::Stopped)) && before.len() == k,
                "{k}: {got:?}"
            );
        }
    }

    /// Two old vertices within the coincidence of one rail end, on one support or on one each, are
    /// refused whichever support and whichever loop is read first; one alone is taken, for both
    /// supports, though only one of them has it.
    #[test]
    fn a_rail_end_takes_one_old_vertex_or_none_in_any_order() {
        let (old, faces) = cube();
        let [near, nearer] = old.edges().next().unwrap().ends();
        let place = |v| old.vertex(v).unwrap().point();
        let here = place(near) + (place(nearer) - place(near)) * 0.55;
        // both record so much that the end between them is within the coincidence of either
        let mut d = old.edit();
        for v in [near, nearer] {
            d.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(14.0)).unwrap(),
                basis: Basis::Sampled {
                    owed: Owed::RailMeetings,
                },
            }));
        }
        let old = d.finish(&Document::default()).unwrap().0;
        let like = old.face(faces[0]).unwrap().record().loops[0].uses[0].clone();
        for flip in [false, true] {
            for last in [false, true] {
                let [f, g] = if flip { [faces[1], faces[0]] } else { faces };
                // (the old vertices' supports, the answer)
                let both = [(near, f), (nearer, g)];
                let same = [(near, f), (nearer, f)];
                for (on, one) in [
                    (&both[..], None),
                    (&same[..], None),
                    (&both[1..], Some(nearer)),
                ] {
                    let mut d = old.edit();
                    // only the loops put on here
                    for x in faces {
                        d.face_mut(x).unwrap().loops.clear();
                    }
                    let end = d.add_vertex(VertexRecord::new(here)).unwrap();
                    for x in faces {
                        ring(&mut d, x, end, true, &like);
                    }
                    for &(w, x) in on {
                        ring(&mut d, x, w, last, &like);
                    }
                    let mut met = Ends::new();
                    met.insert((f, end), 2);
                    met.insert((g, end), 2);
                    let got = asked(&d, &old, &met);
                    let case = format!("flip {flip}, last {last}, {on:?}");
                    match one {
                        Some(w) => assert_eq!(got.unwrap(), [(end, w)], "{case}"),
                        None => assert!(
                            matches!(got, Err(InsertError::RailEnd { vertex, .. }) if vertex == near.min(nearer)),
                            "{case}: {got:?}"
                        ),
                    }
                }
            }
        }
    }

    /// A support of many uses is paid for before it is read, the search that finds nothing too: a
    /// short grant runs out in it, and a stop set while it is read ends it at the next block.
    #[test]
    fn a_dense_support_is_paid_for_and_can_be_stopped() {
        let (old, [f, _]) = cube();
        let like = old.face(f).unwrap().record().loops[0].uses[0].clone();
        let corner = old.vertices().next().unwrap().id();
        let mut d = old.edit();
        let end = d
            .add_vertex(VertexRecord::new(Point3::new(3.0, 4.0, 5.0)))
            .unwrap();
        ring(&mut d, f, end, true, &like);
        ring(&mut d, f, corner, true, &like);
        let n = 40 * BLOCK;
        let l = &mut d.face_mut(f).unwrap().loops[0].uses;
        let first = l[0].clone();
        l.resize(n, first);
        let met = Ends::from([((f, end), 2)]);
        let ask = |limit: u64, stop_after: usize| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut paid = 0;
            let mut pay = paying(&mut budget, &stop);
            let got = recipients(&d, &old, &met, &mut |units| {
                pay(units)?;
                paid += 1;
                if paid == stop_after {
                    stop.set();
                }
                Ok(())
            });
            drop(pay);
            (got, budget.used())
        };
        let (got, whole) = ask(u64::MAX, usize::MAX);
        assert!(got.unwrap().is_empty());
        assert!(whole >= n as u64, "{whole}");
        for limit in [0, 1, 65, n as u64 / 2, whole - 1] {
            let (got, used) = ask(limit, usize::MAX);
            assert!(matches!(got, Err(InsertError::Exhausted(_))), "{limit}");
            assert!(used <= limit + BLOCK as u64, "{limit}: {used}");
        }
        assert!(ask(whole, usize::MAX).0.is_ok());
        for after in [1, 3, 20] {
            let (got, used) = ask(u64::MAX, after);
            assert!(matches!(got, Err(InsertError::Stopped)), "{after}: {got:?}");
            assert!(used <= (after * BLOCK) as u64, "{after}: {used}");
        }
    }

    /// Two loops that both start at the vertex, with long tails, are paid for to their ends before
    /// they are joined: a short grant, and a stop set part of the way through a tail or after
    /// it, leave both as they were.
    #[test]
    fn two_long_loops_are_paid_for_before_they_are_joined() {
        let (old, [f, _]) = cube();
        let like = old.face(f).unwrap().record().loops[0].uses[0].clone();
        let [v, w] = old.edge(like.edge).unwrap().ends();
        let n = 40 * BLOCK;
        let mut start = old.edit();
        start.face_mut(f).unwrap().loops.clear();
        // each loop: a use at `v`, then uses of an edge of its own at `w`
        for at in 0..2 {
            ring(&mut start, f, v, true, &like);
            ring(&mut start, f, w, true, &like);
            let loops = &mut start.face_mut(f).unwrap().loops;
            let tail = loops.pop().unwrap().uses[0].clone();
            loops[at].uses.resize(n, tail);
        }
        let read = |d: &Draft| -> Vec<Vec<scx_brep::EdgeId>> {
            let loops = &d.face(f).unwrap().record().loops;
            (loops.iter())
                .map(|l| l.uses.iter().map(|u| u.edge).collect())
                .collect()
        };
        let before = read(&start);
        let ask = |limit: u64, stop_after: usize| {
            let mut d = start.clone();
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut paid = 0;
            let mut pay = paying(&mut budget, &stop);
            let got = join_loops(&mut d, f, v, &mut |units| {
                pay(units)?;
                paid += 1;
                if paid == stop_after {
                    stop.set();
                }
                Ok(())
            });
            drop(pay);
            (got, budget.used(), read(&d))
        };
        // each use read once, and listed twice by the edit
        let whole = 3 * 2 * n as u64;
        let (got, used, after) = ask(whole, usize::MAX);
        got.unwrap();
        assert_eq!(used, whole);
        assert_eq!(after, [before.concat()]);
        // two blocks reach both starts; 2 n reads all, and leaves nothing for the edit
        for limit in [0, 128, n as u64 + 64, 2 * n as u64, whole - 1] {
            let (got, _, after) = ask(limit, usize::MAX);
            assert!(matches!(got, Err(InsertError::Exhausted(_))), "{limit}");
            assert_eq!(after, before, "{limit}");
        }
        for blocks in [1, 20, 41, 60, 80] {
            let (got, used, after) = ask(u64::MAX, blocks);
            assert!(
                matches!(got, Err(InsertError::Stopped)),
                "{blocks}: {got:?}"
            );
            assert_eq!(used, (blocks * BLOCK) as u64);
            assert_eq!(after, before, "{blocks}");
        }
    }
}
