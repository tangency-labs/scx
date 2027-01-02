// Written for solidcorex. Apache-2.0.
//! The draft a taper is written into: one solid, straight edges shared by their ends, and
//! faces whose loops get their exact pcurves from `Draft::exact_loops` (as `scx-make`'s own
//! writer, which is that crate's).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, Fin, LoopRecord,
    RegionId, ShellId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_make::Defect;
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::error::{TaperDefect, TaperError};

pub(crate) struct Writer<'d> {
    draft: Draft,
    doc: &'d Document,
    sides: [ShellId; 2],
    lines: BTreeMap<(VertexId, VertexId), EdgeId>,
    /// Each edge's ends, as made.
    ends: BTreeMap<EdgeId, [VertexId; 2]>,
}

impl<'d> Writer<'d> {
    pub(crate) fn new(doc: &'d Document) -> Result<Self, TaperError> {
        let mut draft = Draft::new();
        let outside = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
        let region = draft.add_region(true)?;
        let solid = draft.add_shell(ShellRecord::new(region))?;
        Ok(Self {
            draft,
            doc,
            sides: [outside, solid],
            lines: BTreeMap::new(),
            ends: BTreeMap::new(),
        })
    }

    pub(crate) fn vertex(&mut self, p: Point3) -> Result<VertexId, TaperError> {
        Ok(self.draft.add_vertex(VertexRecord::new(p))?)
    }

    pub(crate) fn point(&self, v: VertexId) -> Result<Point3, TaperError> {
        self.draft
            .vertex(v)
            .map(scx_brep::Vertex::point)
            .ok_or_else(|| Defect::Absent(scx_brep::Absent { entity: v.into() }).into())
    }

    /// An edge along `curve` over `interval` from `ends[0]` to `ends[1]`, not shared.
    pub(crate) fn edge(
        &mut self,
        curve: Curve,
        interval: Extent1d,
        ends: [VertexId; 2],
    ) -> Result<EdgeId, TaperError> {
        let e = self
            .draft
            .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))?;
        self.ends.insert(e, ends);
        Ok(e)
    }

    /// [`Self::edge`] with the accuracy `record` states.
    pub(crate) fn recorded_edge(
        &mut self,
        curve: Curve,
        interval: Extent1d,
        ends: [VertexId; 2],
        record: Recorded,
    ) -> Result<EdgeId, TaperError> {
        let mut geom = EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends);
        geom.accuracy = Some(Arc::new(record));
        let e = self.draft.add_edge(geom)?;
        self.ends.insert(e, ends);
        Ok(e)
    }

    /// The collapsed edge at `v`, a cone's apex, used once by the face round it.
    pub(crate) fn collapsed(&mut self, v: VertexId) -> Result<EdgeId, TaperError> {
        let e = self
            .draft
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))?;
        self.ends.insert(e, [v, v]);
        Ok(e)
    }

    /// The straight edge between `a` and `b`, made the first time, with the sense of a use
    /// from `a` to `b`.
    pub(crate) fn line(&mut self, a: VertexId, b: VertexId) -> Result<(EdgeId, Sense), TaperError> {
        let through = [self.point(a)?, self.point(b)?];
        self.line_through([a, b], through)
    }

    /// As [`Self::line`], on the line through `through`, a point by each of `ends`.
    pub(crate) fn line_through(
        &mut self,
        ends: [VertexId; 2],
        through: [Point3; 2],
    ) -> Result<(EdgeId, Sense), TaperError> {
        let ([a, b], [pa, pb]) = (ends, through);
        let (lo, hi, sense) = if a < b {
            ((a, pa), (b, pb), Sense::Forward)
        } else {
            ((b, pb), (a, pa), Sense::Reversed)
        };
        let key = (lo.0, hi.0);
        if let Some(&e) = self.lines.get(&key) {
            return Ok((e, sense));
        }
        let line = Line::new(lo.1, hi.1 - lo.1)?;
        let unit = Extent1d::new(0.0, 1.0).ok_or(Defect::Interval)?;
        let e = self.edge(Curve::Line(line), unit, [lo.0, hi.0])?;
        self.lines.insert(key, e);
        Ok((e, sense))
    }

    /// The face on `surface`, the outside in front and the solid behind.
    pub(crate) fn face(
        &mut self,
        surface: Surface,
        loops: &[Vec<(EdgeId, Sense)>],
    ) -> Result<FaceId, TaperError> {
        let records = self.draft.exact_loops(&surface, loops, self.doc)?;
        self.face_records(surface, records)
    }

    /// The face on `surface` with loops whose pcurves the caller gives (a drafted wall's,
    /// which `exact_loops` has no closed form on), the outside in front.
    pub(crate) fn face_records(
        &mut self,
        surface: Surface,
        loops: Vec<LoopRecord>,
    ) -> Result<FaceId, TaperError> {
        Ok(self
            .draft
            .add_face(FaceRecord::new(surface, self.sides, loops))?)
    }

    /// The vertices a use runs from and to.
    pub(crate) fn ends(&self, u: (EdgeId, Sense)) -> Result<[VertexId; 2], TaperError> {
        let &[a, b] = self
            .ends
            .get(&u.0)
            .ok_or(TaperError::Defect(TaperDefect::Plan))?;
        Ok(if u.1 == Sense::Forward {
            [a, b]
        } else {
            [b, a]
        })
    }

    /// Puts the fins of `edge` in the radial order `order`, each of them once: an order the
    /// caller has from the region.
    pub(crate) fn set_fins(&mut self, edge: EdgeId, order: Vec<Fin>) -> Result<(), TaperError> {
        let defect = TaperError::Defect(TaperDefect::Plan);
        let Some(adj) = self.draft.adjacency_mut(edge) else {
            return Err(defect);
        };
        let sorted = |fins: &[Fin]| {
            let mut keys: Vec<_> = fins
                .iter()
                .map(|f| (f.face, f.sense == Sense::Forward))
                .collect();
            keys.sort_unstable();
            keys
        };
        if sorted(&adj.fins) != sorted(&order) {
            return Err(defect);
        }
        adj.fins = order;
        Ok(())
    }

    /// Removes a face written before (its bands joined into another).
    pub(crate) fn remove_face(&mut self, f: FaceId) {
        self.draft.remove_face(f);
    }

    /// Removes an edge no face uses any more.
    pub(crate) fn remove_edge(&mut self, e: EdgeId) {
        self.draft.remove_edge(e);
        if let Some([a, b]) = self.ends.remove(&e) {
            self.lines.remove(&(a.min(b), a.max(b)));
        }
    }

    /// Removes the vertices no edge ends at any more.
    pub(crate) fn remove_loose_vertices(&mut self) {
        let used: BTreeSet<VertexId> = self.ends.values().flatten().copied().collect();
        let loose: Vec<VertexId> = self
            .draft
            .vertices()
            .map(scx_brep::Vertex::id)
            .filter(|v| !used.contains(v))
            .collect();
        for v in loose {
            self.draft.remove_vertex(v);
        }
    }

    /// `uses` chained into closed loops, each use starting where the one before ends. An edge of
    /// `slits` that the face has on both sides ends in it: the loop goes along it and back.
    pub(crate) fn chain(
        &self,
        uses: &[(EdgeId, Sense)],
        slits: &BTreeSet<EdgeId>,
    ) -> Result<Vec<Vec<(EdgeId, Sense)>>, TaperError> {
        let defect = || TaperError::Defect(TaperDefect::Plan);
        let ends = |u: &(EdgeId, Sense)| self.ends(*u).ok();
        let mut from: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for (i, u) in uses.iter().enumerate() {
            from.entry(ends(u).ok_or_else(defect)?[0])
                .or_default()
                .push(i);
        }
        let mut used = vec![false; uses.len()];
        let mut loops = Vec::new();
        // Start each loop on an edge with two ends, so a collapsed edge is never taken for a
        // loop of its own.
        let mut order: Vec<usize> = (0..uses.len()).collect();
        order.sort_by_key(|&i| uses.get(i).and_then(ends).is_some_and(|[a, b]| a == b));
        for i in order {
            if used.get(i).copied().unwrap_or(true) {
                continue;
            }
            let first = uses.get(i).and_then(ends).ok_or_else(defect)?[0];
            let mut lp = Vec::new();
            let mut k = i;
            loop {
                if let Some(slot) = used.get_mut(k) {
                    *slot = true;
                }
                let u = *uses.get(k).ok_or_else(defect)?;
                lp.push(u);
                let at = ends(&u).ok_or_else(defect)?[1];
                // Never back along the edge just taken while another use leaves `at`: a
                // whole circle's seam is used up and down by one face (PF3212).
                let free: Vec<usize> = from.get(&at).map_or_else(Vec::new, |l| {
                    l.iter()
                        .copied()
                        .filter(|&j| !used.get(j).copied().unwrap_or(true))
                        .collect()
                });
                let on = |slit: bool| {
                    free.iter().copied().find(|&j| {
                        uses.get(j)
                            .is_some_and(|w| w.0 != u.0 && (!slit || slits.contains(&w.0)))
                    })
                };
                let next = on(true)
                    .or_else(|| on(false))
                    .or_else(|| free.first().copied());
                match next {
                    Some(j) => k = j,
                    None if at == first => break,
                    None => return Err(defect()),
                }
            }
            loops.push(lp);
        }
        Ok(loops)
    }

    pub(crate) fn finish(self) -> Result<Brep, TaperError> {
        match self.draft.finish(self.doc) {
            Ok((body, _)) => Ok(body),
            Err(un) => Err(Defect::Finish(un.cause).into()),
        }
    }
}
