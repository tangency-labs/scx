// Written for solidcorex. Apache-2.0.
//! Up-front `one surface = one face` normal form for the rule-based blend planner.
//!
//! Unifies valid topological normalizations before the single-pass read-only [`crate::reader`]
//! runs, while strictly honoring `AGENTS.md` (*"Handle a seam where it is"*):
//!
//! 1. Join collinear / same-curve pieces separated only by a degree-2 bare vertex
//!    ([`crate::seam_pieces::off_bare_vertices`]), preserving any vertex named in
//!    `opts.{setbacks, corner_at, edge_turns, end_at}`.
//! 2. Merge co-surface face splits at far edges and at picks
//!    ([`crate::own_splits::at_far_edges`] and [`crate::own_splits::out`]), leaving each closed
//!    face's own periodic seam intact.
//! 3. Merge two *distinct* faces of one cylinder or cone split along a seam
//!    ([`crate::seam_pieces::off_seam_splits`]) — **never** calling `scx_brep::seam::turn_seam`
//!    to rotate a closed face's own periodic seam out of the way.
//! 4. Part a single face lying on both sides of a sharp asked edge ([`crate::one_face::part`]),
//!    recording [`crate::one_face::Parted`] so [`Normalized::finish`] restores it via
//!    [`crate::one_face::whole`].
//!
//! All [`BlendOptions`] entity IDs (`setbacks`, `edge_turns`, `edge_extensions`, `corner_at`,
//! `end_at`) and chamfer `along` faces are remapped forward, and [`Normalized::finish`] maps
//! [`crate::MadeFace`], [`scx_brep::op::Warning`], [`crate::MadeCorner`], [`Changes`], and
//! `report.work` cleanly back to the caller's original body and ask IDs.

use std::borrow::Cow;
use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeId, FaceId, Origin, VertexId};
use scx_num::budget::Budget;

use crate::one_face::Parted;
use crate::own_splits::Clean;
use crate::reader::PartFacts;
use crate::rules::UnreadFact;
use crate::seam_pieces::Whole;
use crate::state_machine::{ExecutionPlan, RuleRefusal};
use crate::tier3::{RefinedPlan, UnreadFact as SpatialUnreadFact};
use crate::{BlendAsk, BlendOptions, Blended, EndAt, InsertError, SetBack, Size};

/// Summary of which valid `one surface = one face` normalizations were applied by [`normalize_on_budget`].
#[allow(clippy::struct_excessive_bools)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct NormSummary {
    /// Degree-2 collinear / same-curve bare vertices joined (`seam_pieces::off_bare_vertices`).
    pub bare_vertices_joined: bool,
    /// Co-surface splits at far edges merged (`own_splits::at_far_edges`).
    pub far_edge_splits_merged: bool,
    /// Co-surface splits at picks merged (`own_splits::out`).
    pub own_splits_merged: bool,
    /// Distinct faces of one cylinder/cone split at a seam merged (`seam_pieces::off_seam_splits`).
    /// Never rotates a single periodic face's own seam (`turn_seam` is never called).
    pub seam_splits_merged: bool,
    /// Single face on both sides of a sharp asked edge temporarily parted (`one_face::part`),
    /// to be restored in [`Normalized::finish`] via `one_face::whole`.
    pub one_face_parted: bool,
}

impl NormSummary {
    /// Whether any normalization transform modified the input body.
    #[must_use]
    pub const fn any_applied(&self) -> bool {
        self.bare_vertices_joined
            || self.far_edge_splits_merged
            || self.own_splits_merged
            || self.seam_splits_merged
            || self.one_face_parted
    }
}

/// One normalization step applied forward by [`normalize`] and unwound in reverse by
/// [`Normalized::finish`].
enum NormStep {
    BareVertices(Whole),
    OwnSplits {
        clean: Clean,
        orig_setbacks: Vec<SetBack>,
    },
    SeamSplits {
        changes: Changes,
    },
    OneFace(Parted),
}

impl NormStep {
    fn changes(&self) -> &Changes {
        match self {
            Self::BareVertices(whole) => &whole.off.changes,
            Self::OwnSplits { clean, .. } => &clean.changes,
            Self::SeamSplits { changes } => changes,
            Self::OneFace(parted) => parted.changes(),
        }
    }
}

/// Normalized body, asks, and options ready for [`crate::reader::read_facts_on_budget`] and
/// [`crate::state_machine::execute_plan`].
///
/// Uses [`Cow`] so requests requiring zero normalizations incur zero `Brep` clones.
pub(crate) struct Normalized<'a> {
    body: Cow<'a, Brep>,
    asks: Cow<'a, [BlendAsk]>,
    opts: Cow<'a, BlendOptions>,
    steps: Vec<NormStep>,
    summary: NormSummary,
}

impl Normalized<'_> {
    /// The normalized body (borrowed without clone when no normalization fired).
    #[must_use]
    pub(crate) fn body(&self) -> &Brep {
        self.body.as_ref()
    }

    /// The normalized asks with edge IDs and chamfer `along` faces remapped forward.
    #[must_use]
    pub(crate) fn asks(&self) -> &[BlendAsk] {
        self.asks.as_ref()
    }

    /// The normalized options with all entity IDs remapped forward.
    #[must_use]
    pub(crate) fn opts(&self) -> &BlendOptions {
        self.opts.as_ref()
    }

    /// Summary of which valid normalizations fired.
    #[must_use]
    pub(crate) const fn summary(&self) -> NormSummary {
        self.summary
    }

    /// Map an `EdgeId` on the normalized body back to ALL originating caller `EdgeId`s
    /// (preserving every original edge when bare vertices or co-surface splits joined two or more
    /// caller edges into one normalized edge).
    #[must_use]
    pub(crate) fn remap_edge_all_back(&self, edge: EdgeId) -> Vec<EdgeId> {
        let mut current: BTreeSet<EdgeId> = BTreeSet::new();
        current.insert(edge);
        for step in self.steps.iter().rev() {
            let ec = &step.changes().edges;
            let mut next: BTreeSet<EdgeId> = BTreeSet::new();
            for e in current {
                if let Some(split) = ec.split.iter().find(|s| s.pieces.contains(&e)) {
                    next.insert(split.from);
                } else if let Some(origins) = ec.origins(e) {
                    let mut found_any = false;
                    for o in origins {
                        if let Origin::Edge(id) = *o {
                            next.insert(id);
                            found_any = true;
                        }
                    }
                    if !found_any {
                        next.insert(e);
                    }
                } else if let Some(merge) = ec.merged.iter().find(|m| m.survivor == e) {
                    next.insert(merge.survivor);
                    for &ab in &merge.absorbed {
                        next.insert(ab);
                    }
                    for o in &merge.taken {
                        if let Origin::Edge(id) = *o {
                            next.insert(id);
                        }
                    }
                } else {
                    next.insert(e);
                }
            }
            current = next;
        }
        current.into_iter().collect()
    }

    /// Map a slice of normalized `EdgeId`s back to all originating caller `EdgeId`s (deduplicated).
    #[must_use]
    pub(crate) fn remap_edges_all_back(&self, edges: &[EdgeId]) -> Vec<EdgeId> {
        let mut out: BTreeSet<EdgeId> = BTreeSet::new();
        for &e in edges {
            for orig in self.remap_edge_all_back(e) {
                out.insert(orig);
            }
        }
        out.into_iter().collect()
    }

    /// Map an `EdgeId` on the normalized body back to its primary caller `EdgeId`.
    #[must_use]
    pub(crate) fn remap_edge_back(&self, edge: EdgeId) -> EdgeId {
        self.remap_edge_all_back(edge)
            .into_iter()
            .next()
            .unwrap_or(edge)
    }

    /// Map a `FaceId` on the normalized body back to ALL originating caller `FaceId`s.
    #[must_use]
    pub(crate) fn remap_face_all_back(&self, face: FaceId) -> Vec<FaceId> {
        let mut current: BTreeSet<FaceId> = BTreeSet::new();
        current.insert(face);
        for step in self.steps.iter().rev() {
            let fc = &step.changes().faces;
            let mut next: BTreeSet<FaceId> = BTreeSet::new();
            for f in current {
                if let Some(split) = fc.split.iter().find(|s| s.pieces.contains(&f)) {
                    next.insert(split.from);
                } else if let Some(origins) = fc.origins(f) {
                    let mut found_any = false;
                    for o in origins {
                        if let Origin::Face(id) = *o {
                            next.insert(id);
                            found_any = true;
                        }
                    }
                    if !found_any {
                        next.insert(f);
                    }
                } else if let Some(merge) = fc.merged.iter().find(|m| m.survivor == f) {
                    next.insert(merge.survivor);
                    for &ab in &merge.absorbed {
                        next.insert(ab);
                    }
                    for o in &merge.taken {
                        if let Origin::Face(id) = *o {
                            next.insert(id);
                        }
                    }
                } else {
                    next.insert(f);
                }
            }
            current = next;
        }
        current.into_iter().collect()
    }

    /// Map a `FaceId` on the normalized body back to its primary caller `FaceId`.
    #[must_use]
    pub(crate) fn remap_face_back(&self, face: FaceId) -> FaceId {
        self.remap_face_all_back(face)
            .into_iter()
            .next()
            .unwrap_or(face)
    }

    /// Map a `VertexId` on the normalized body back to its primary caller `VertexId`.
    #[must_use]
    pub(crate) fn remap_vertex_back(&self, mut vertex: VertexId) -> VertexId {
        for step in self.steps.iter().rev() {
            let vc = &step.changes().vertices;
            if let Some(split) = vc.split.iter().find(|s| s.pieces.contains(&vertex)) {
                vertex = split.from;
            } else if let Some(origins) = vc.origins(vertex)
                && let Some(orig) = origins.iter().find_map(|o| match *o {
                    Origin::Vertex(id) => Some(id),
                    _ => None,
                })
            {
                vertex = orig;
            } else if let Some(merge) = vc.merged.iter().find(|m| m.survivor == vertex) {
                vertex = merge.survivor;
            }
        }
        vertex
    }

    /// Map all entity IDs in an [`UnreadFact`] back to the caller's input body.
    #[must_use]
    pub(crate) fn remap_unread_back(&self, unread: &UnreadFact) -> UnreadFact {
        match *unread {
            UnreadFact::MissingEdge(edge) => UnreadFact::MissingEdge(self.remap_edge_back(edge)),
            UnreadFact::NonManifoldEdge { edge, face_count } => UnreadFact::NonManifoldEdge {
                edge: self.remap_edge_back(edge),
                face_count,
            },
            UnreadFact::NoEdgeCurve(edge) => UnreadFact::NoEdgeCurve(self.remap_edge_back(edge)),
            UnreadFact::ConvexityUnread(edge) => {
                UnreadFact::ConvexityUnread(self.remap_edge_back(edge))
            }
            UnreadFact::SupportFaceUnread { edge, face } => UnreadFact::SupportFaceUnread {
                edge: self.remap_edge_back(edge),
                face: self.remap_face_back(face),
            },
            UnreadFact::CornerBallUnread { vertex } => UnreadFact::CornerBallUnread {
                vertex: self.remap_vertex_back(vertex),
            },
            UnreadFact::SeamCrossingUnread { edge, face } => UnreadFact::SeamCrossingUnread {
                edge: self.remap_edge_back(edge),
                face: self.remap_face_back(face),
            },
            UnreadFact::EndUnread { edge, vertex } => UnreadFact::EndUnread {
                edge: self.remap_edge_back(edge),
                vertex: self.remap_vertex_back(vertex),
            },
        }
    }

    /// Map all entity IDs in a [`RuleRefusal`] back to the caller's input body, preserving every
    /// original caller edge whenever normalization joined two or more edges into one.
    #[must_use]
    pub(crate) fn remap_refusal_back(&self, refusal: RuleRefusal) -> RuleRefusal {
        match refusal {
            RuleRefusal::TightCurvatureUnbuildable { edges } => {
                RuleRefusal::TightCurvatureUnbuildable {
                    edges: self.remap_edges_all_back(&edges),
                }
            }
            RuleRefusal::EndsCrossOnStrip { edges } => RuleRefusal::EndsCrossOnStrip {
                edges: self.remap_edges_all_back(&edges),
            },
            RuleRefusal::MixedBandOverlap { edges, face } => RuleRefusal::MixedBandOverlap {
                edges: self.remap_edges_all_back(&edges),
                face: face.map(|f| self.remap_face_back(f)),
            },
            RuleRefusal::MixedCorner { vertex, edges } => RuleRefusal::MixedCorner {
                vertex: self.remap_vertex_back(vertex),
                edges: self.remap_edges_all_back(&edges),
            },
        }
    }

    /// Translate every `EdgeId`, `FaceId`, and `VertexId` inside `facts` (including `refined`)
    /// back to the caller's input body, populating `caller_edges` with all joined caller edges.
    pub(crate) fn remap_facts_back(&self, facts: &mut PartFacts) {
        if self.steps.is_empty() {
            return;
        }
        for ef in &mut facts.edges {
            let all = self.remap_edge_all_back(ef.edge);
            ef.edge = all.first().copied().unwrap_or(ef.edge);
            ef.caller_edges = all;
            ef.faces = [
                self.remap_face_back(ef.faces[0]),
                self.remap_face_back(ef.faces[1]),
            ];
            ef.end_vertices = ef
                .end_vertices
                .map(|[v0, v1]| [self.remap_vertex_back(v0), self.remap_vertex_back(v1)]);
        }
        for nf in &mut facts.fits {
            nf.edges = self.remap_edges_all_back(&nf.edges);
            nf.face = nf.face.map(|f| self.remap_face_back(f));
        }
        for cn in &mut facts.corners {
            cn.vertex = self.remap_vertex_back(cn.vertex);
            cn.edges = self.remap_edges_all_back(&cn.edges);
        }
        self.remap_refined_back(&mut facts.refined);
    }

    /// Translate every `EdgeId`, `FaceId`, and `VertexId` inside `plan` back to the caller's
    /// input body, preserving all joined caller edges in `caller_edges` and `refusal`.
    pub(crate) fn remap_plan_back(&self, plan: &mut ExecutionPlan) {
        if self.steps.is_empty() {
            return;
        }
        for ed in &mut plan.edge_decisions {
            let all = self.remap_edge_all_back(ed.edge);
            ed.edge = all.first().copied().unwrap_or(ed.edge);
            ed.caller_edges = all;
        }
        if let Some(refusal) = plan.refusal.take() {
            plan.refusal = Some(self.remap_refusal_back(refusal));
        }
    }

    /// Translate every `EdgeId` and `FaceId` inside [`RefinedPlan`] back to the caller's body.
    fn remap_refined_back(&self, refined: &mut RefinedPlan) {
        for sl in &mut refined.smooth_slivers {
            sl.blend_edge = self.remap_edge_back(sl.blend_edge);
            for f in &mut sl.consumed_slivers {
                *f = self.remap_face_back(*f);
            }
            sl.target_face = self.remap_face_back(sl.target_face);
        }
        for cf in &mut refined.collapsed_faces {
            cf.blend_edge = self.remap_edge_back(cf.blend_edge);
            cf.consumed_face = self.remap_face_back(cf.consumed_face);
            cf.surviving_boundary_edge = self.remap_edge_back(cf.surviving_boundary_edge);
        }
        for cl in &mut refined.cliff_hold_lines {
            cl.blend_edge = self.remap_edge_back(cl.blend_edge);
            cl.kept_face = self.remap_face_back(cl.kept_face);
            cl.cliff_face = self.remap_face_back(cl.cliff_face);
            cl.cliff_edge = self.remap_edge_back(cl.cliff_edge);
        }
        for uc in &mut refined.unsolved_cliffs {
            uc.blend_edge = self.remap_edge_back(uc.blend_edge);
            uc.cliff_face = self.remap_face_back(uc.cliff_face);
            uc.cliff_edge = self.remap_edge_back(uc.cliff_edge);
        }
        for sw in &mut refined.swallowtails {
            sw.blend_edge = self.remap_edge_back(sw.blend_edge);
            sw.face = self.remap_face_back(sw.face);
        }
        for rib in &mut refined.colliding_ribs {
            rib.edge_a = self.remap_edge_back(rib.edge_a);
            rib.edge_b = self.remap_edge_back(rib.edge_b);
            rib.consumed_face = self.remap_face_back(rib.consumed_face);
        }
        for step in &mut refined.low_step_pairs {
            step.top_edge = self.remap_edge_back(step.top_edge);
            step.foot_edge = self.remap_edge_back(step.foot_edge);
            step.riser_face = self.remap_face_back(step.riser_face);
        }
        for fr in &mut refined.full_round_touches {
            fr.edge_a = self.remap_edge_back(fr.edge_a);
            fr.edge_b = self.remap_edge_back(fr.edge_b);
            fr.consumed_face = self.remap_face_back(fr.consumed_face);
        }
        for obs in &mut refined.foreign_obstructions {
            obs.blend_edge = self.remap_edge_back(obs.blend_edge);
            obs.obstacle_face = self.remap_face_back(obs.obstacle_face);
        }
        for uf in &mut refined.unread_facts {
            match uf {
                SpatialUnreadFact::Edge { edge, .. } => *edge = self.remap_edge_back(*edge),
                SpatialUnreadFact::Face { face, .. } => *face = self.remap_face_back(*face),
            }
        }
        for ud in &mut refined.undecided {
            ud.blend_edge = self.remap_edge_back(ud.blend_edge);
            ud.face = ud.face.map(|f| self.remap_face_back(f));
            ud.boundary_edge = ud.boundary_edge.map(|e| self.remap_edge_back(e));
        }
    }

    /// Unwind every recorded normalization step in reverse order, restoring any [`one_face::Parted`]
    /// split via [`crate::balance::nested_blend`] and mapping [`crate::MadeFace`],
    /// [`scx_brep::op::Warning`], [`crate::MadeCorner`], and [`Changes`] back to caller IDs.
    ///
    /// # Errors
    ///
    /// Propagates [`InsertError`] if restoring a parted face via [`crate::one_face::whole`] fails.
    pub(crate) fn finish(
        self,
        mut made: Blended,
        orig_opts: &BlendOptions,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Blended, InsertError> {
        let Self { steps, .. } = self;

        for step in steps.into_iter().rev() {
            match step {
                NormStep::OneFace(parted) => {
                    let prev_ends = core::mem::take(&mut made.ends);
                    made = crate::balance::nested_blend(budget, cx, |cx| {
                        crate::one_face::whole(parted, made, cx)
                    })?;
                    if made.ends.is_empty() {
                        made.ends = prev_ends;
                    }
                }
                NormStep::SeamSplits { changes } => {
                    let Blended {
                        done,
                        made: faces,
                        corners,
                        ends,
                    } = made;
                    let corners = crate::made_corner::traced(corners, &changes);
                    let composed = changes.then(done.changes, &done.body, |o| o);
                    let mut out =
                        Blended::new(Done::new(done.body, composed, done.report), faces, corners);
                    out.ends = ends;
                    made = out;
                }
                NormStep::OwnSplits {
                    clean,
                    orig_setbacks,
                } => {
                    let Blended {
                        mut done,
                        made: mut faces,
                        corners,
                        ends,
                    } = made;
                    clean.name_setbacks(&orig_setbacks, &mut done.report.warnings);
                    for m in &mut faces {
                        m.ask = clean.places.get(m.ask).copied().unwrap_or(m.ask);
                    }
                    let corners = crate::made_corner::traced(corners, &clean.changes);
                    let composed = clean.changes.then(done.changes, &done.body, |o| o);
                    let mut out =
                        Blended::new(Done::new(done.body, composed, done.report), faces, corners);
                    out.ends = ends;
                    made = out;
                }
                NormStep::BareVertices(whole) => {
                    let Blended {
                        mut done,
                        made: faces,
                        corners,
                        ends,
                    } = made;
                    whole.name_pieces(&mut done.report.warnings);
                    let corners = crate::made_corner::traced(corners, &whole.off.changes);
                    let composed = whole.off.changes.then(done.changes, &done.body, |o| o);
                    let mut out =
                        Blended::new(Done::new(done.body, composed, done.report), faces, corners);
                    out.ends = ends;
                    made = out;
                }
            }
        }

        // Preserve any original setback warning attribution if warnings remained unsorted.
        if !orig_opts.setbacks.is_empty() && !made.done.report.warnings.is_empty() {
            made.done.report.warnings.sort();
            made.done.report.warnings.dedup();
        }
        Ok(made)
    }
}

/// Normalize `(body, asks, opts)` into canonical `one surface = one face` form up-front on one
/// shared `budget`.
///
/// Strictly applies only valid surface/curve normalizations that do not change the solid and
/// **never** rotates a single closed face's periodic seam (`turn_seam` is never called).
///
/// # Errors
///
/// Returns [`InsertError::OtherDocument`] if `body` and `cx.doc` disagree on resolution,
/// [`InsertError::OneFace`] if parting a single face on both sides of a sharp asked edge fails,
/// or [`InsertError::Exhausted`] / [`InsertError::Stopped`].
pub(crate) fn normalize_on_budget<'a>(
    body: &'a Brep,
    asks: &'a [BlendAsk],
    opts: &'a BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Normalized<'a>, InsertError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(InsertError::OtherDocument);
    }
    cx.stop.check().map_err(|_| InsertError::Stopped)?;

    let mut norm = Normalized {
        body: Cow::Borrowed(body),
        asks: Cow::Borrowed(asks),
        opts: Cow::Borrowed(opts),
        steps: Vec::new(),
        summary: NormSummary::default(),
    };

    if asks.is_empty() {
        return Ok(norm);
    }

    // 1. Join collinear / same-curve asked pieces parted only by a degree-2 bare vertex.
    {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        let whole = crate::seam_pieces::off_bare_vertices(
            norm.body(),
            norm.asks(),
            norm.opts(),
            budget,
            cx,
        )?;
        if let Some(whole) = whole
            && options_vertices_preserved(&whole.off.body, norm.opts())
        {
            let mut next_opts = whole.opts.clone();
            if remap_end_at_edges(&whole.off.body, &whole.off.changes, &mut next_opts.end_at) {
                let next_body = whole.off.body.clone();
                let next_asks =
                    remap_chamfer_along(&whole.off.body, &whole.off.changes, &whole.off.asks);
                norm.body = Cow::Owned(next_body);
                norm.asks = Cow::Owned(next_asks);
                norm.opts = Cow::Owned(next_opts);
                norm.steps.push(NormStep::BareVertices(whole));
                norm.summary.bare_vertices_joined = true;
            }
        }
    }

    // 2. Merge co-surface splits along runs that reach a far edge (leaves periodic seams intact).
    {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        let clean =
            crate::own_splits::at_far_edges(norm.body(), norm.asks(), norm.opts(), budget, cx)?;
        if let Some(clean) = clean
            && options_vertices_preserved(&clean.body, norm.opts())
        {
            let orig_setbacks = norm.opts().setbacks.clone();
            let mut next_opts = BlendOptions {
                edge_turns: clean.turns.clone(),
                edge_extensions: clean.extensions.clone(),
                setbacks: clean.setbacks(&orig_setbacks),
                ..norm.opts().clone()
            };
            if remap_end_at_edges(&clean.body, &clean.changes, &mut next_opts.end_at) {
                let next_body = clean.body.clone();
                let next_asks = remap_chamfer_along(&clean.body, &clean.changes, &clean.asks);
                norm.body = Cow::Owned(next_body);
                norm.asks = Cow::Owned(next_asks);
                norm.opts = Cow::Owned(next_opts);
                norm.steps.push(NormStep::OwnSplits {
                    clean,
                    orig_setbacks,
                });
                norm.summary.far_edge_splits_merged = true;
            }
        }
    }

    // 3. Merge co-surface splits where asked edges meet (leaves periodic seams intact).
    {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        let maybe_clean: Option<Clean> = crate::balance::swept(budget, cx, |cx| {
            Ok::<_, InsertError>(crate::own_splits::out(
                norm.body(),
                norm.asks(),
                norm.opts(),
                cx,
            ))
        })?;
        if let Some(clean) = maybe_clean
            && options_vertices_preserved(&clean.body, norm.opts())
        {
            let orig_setbacks = norm.opts().setbacks.clone();
            let mut next_opts = BlendOptions {
                edge_turns: clean.turns.clone(),
                edge_extensions: clean.extensions.clone(),
                setbacks: clean.setbacks(&orig_setbacks),
                ..norm.opts().clone()
            };
            if remap_end_at_edges(&clean.body, &clean.changes, &mut next_opts.end_at) {
                let next_body = clean.body.clone();
                let next_asks = remap_chamfer_along(&clean.body, &clean.changes, &clean.asks);
                norm.body = Cow::Owned(next_body);
                norm.asks = Cow::Owned(next_asks);
                norm.opts = Cow::Owned(next_opts);
                norm.steps.push(NormStep::OwnSplits {
                    clean,
                    orig_setbacks,
                });
                norm.summary.own_splits_merged = true;
            }
        }
    }

    // 4. Merge two distinct faces of one cylinder or cone split along a seam (NEVER `turn_seam`!).
    {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        let maybe_off = crate::balance::swept(budget, cx, |cx| {
            crate::seam_pieces::off_seam_splits(norm.body(), norm.asks(), cx)
        })?;
        if let Some(off) = maybe_off
            && options_vertices_preserved(&off.body, norm.opts())
            && let Some(next_opts) = remap_options_via_changes(&off.body, &off.changes, norm.opts())
        {
            let next_asks = remap_chamfer_along(&off.body, &off.changes, &off.asks);
            norm.body = Cow::Owned(off.body);
            norm.asks = Cow::Owned(next_asks);
            norm.opts = Cow::Owned(next_opts);
            norm.steps.push(NormStep::SeamSplits {
                changes: off.changes,
            });
            norm.summary.seam_splits_merged = true;
        }
    }

    // 5. Part a single face lying on both sides of a sharp asked edge (restored in `finish`).
    {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        let parted = crate::one_face::part(norm.body(), norm.asks(), norm.opts(), budget, cx)?;
        if let Some(parted) = parted {
            let next_body = parted.body.clone();
            let next_asks = parted.asks.clone();
            let next_opts = parted.opts.clone();
            norm.body = Cow::Owned(next_body);
            norm.asks = Cow::Owned(next_asks);
            norm.opts = Cow::Owned(next_opts);
            norm.steps.push(NormStep::OneFace(parted));
            norm.summary.one_face_parted = true;
        }
    }

    Ok(norm)
}

/// Verify every vertex explicitly referenced in `opts` still exists on `body`.
fn options_vertices_preserved(body: &Brep, opts: &BlendOptions) -> bool {
    let has_v = |v: VertexId| body.vertex(v).is_some();
    opts.setbacks.iter().all(|s| s.vertex.is_none_or(has_v))
        && opts.corner_at.iter().all(|c| has_v(c.vertex))
        && opts.edge_turns.iter().all(|t| t.vertex.is_none_or(has_v))
        && opts
            .edge_extensions
            .iter()
            .all(|e| e.vertex.is_none_or(has_v))
        && opts.end_at.iter().all(|e| has_v(e.vertex))
}

/// Map `edge` to its unique surviving `EdgeId` on `body` via `changes`, if still alive.
fn kept_edge(body: &Brep, changes: &Changes, edge: EdgeId) -> Option<EdgeId> {
    if body.edge(edge).is_some() {
        return Some(edge);
    }
    changes
        .edges
        .kept(edge)
        .into_iter()
        .find(|&e| body.edge(e).is_some())
}

/// Map `face` to its surviving `FaceId` on `body` via `changes` (falling back to `face`).
fn kept_face(body: &Brep, changes: &Changes, face: FaceId) -> FaceId {
    if body.face(face).is_some() {
        return face;
    }
    changes
        .faces
        .kept(face)
        .into_iter()
        .find(|&f| body.face(f).is_some())
        .unwrap_or(face)
}

/// Remap chamfer `along` faces in `asks` onto `body` via `changes`.
fn remap_chamfer_along(body: &Brep, changes: &Changes, asks: &[BlendAsk]) -> Vec<BlendAsk> {
    asks.iter()
        .map(|ask| BlendAsk {
            edges: ask.edges.clone(),
            size: match &ask.size {
                Size::Chamfer(ch) => {
                    Size::Chamfer((*ch).with_along(|f| kept_face(body, changes, f)))
                }
                other => other.clone(),
            },
            section: ask.section,
        })
        .collect()
}

/// Remap `end_at` edge IDs through `changes`, returning `false` if any referenced edge vanished.
fn remap_end_at_edges(body: &Brep, changes: &Changes, end_at: &mut [EndAt]) -> bool {
    for ea in end_at.iter_mut() {
        let Some(new_edge) = kept_edge(body, changes, ea.edge) else {
            return false;
        };
        ea.edge = new_edge;
    }
    true
}

/// Remap all entity IDs in `opts` (`setbacks`, `edge_turns`, `edge_extensions`, `corner_at`,
/// `end_at`) through `changes`, returning `None` if any referenced entity cannot be mapped cleanly.
fn remap_options_via_changes(
    body: &Brep,
    changes: &Changes,
    opts: &BlendOptions,
) -> Option<BlendOptions> {
    let mut out = opts.clone();
    for s in &mut out.setbacks {
        s.edge = kept_edge(body, changes, s.edge)?;
    }
    for t in &mut out.edge_turns {
        t.edge = kept_edge(body, changes, t.edge)?;
    }
    for x in &mut out.edge_extensions {
        x.edge = kept_edge(body, changes, x.edge)?;
    }
    for c in &out.corner_at {
        body.vertex(c.vertex)?;
    }
    if !remap_end_at_edges(body, changes, &mut out.end_at) {
        return None;
    }
    Some(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::{block, cylinder};
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::blend::Section;

    use super::*;

    fn run_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let mut cx = PlainCx::new();
        f(&mut cx.cx(&doc))
    }

    #[test]
    fn clean_block_needs_zero_normalization_steps() {
        let b = run_cx(|cx| {
            block(
                &Frame::WORLD,
                [
                    Length::from_mm(20.0),
                    Length::from_mm(20.0),
                    Length::from_mm(20.0),
                ],
                cx,
            )
            .unwrap()
            .body
        });
        let e = b.edges().next().unwrap().id();
        let asks = vec![BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }];
        let opts = BlendOptions::default();

        run_cx(|cx| {
            let mut budget = cx.budget();
            let norm = normalize_on_budget(&b, &asks, &opts, &mut budget, cx).unwrap();
            assert!(!norm.summary().any_applied());
            assert_eq!(norm.asks(), asks.as_slice());
            assert_eq!(norm.body().faces().count(), b.faces().count());
        });
    }

    #[test]
    fn periodic_cylinder_seam_is_never_rotated_across_azimuths() {
        for deg in [0.0_f64, 45.0, 135.0, 270.0] {
            let rad = deg.to_radians();
            let x_axis = Vec3::new(fmath::cos(rad), fmath::sin(rad), 0.0);
            let frame = Frame::from_axes(Point3::ORIGIN, x_axis, Vec3::Z).unwrap();
            let cyl = run_cx(|cx| {
                cylinder(&frame, Length::from_mm(10.0), Length::from_mm(20.0), cx)
                    .unwrap()
                    .body
            });
            let top_edge = cyl
                .edges()
                .find(|e| e.middle().is_some_and(|m| (m.z - 20.0).abs() < 1.0e-3))
                .unwrap()
                .id();
            let seam_before = cyl
                .edges()
                .find(|e| e.middle().is_some_and(|m| (m.z - 10.0).abs() < 1.0e-3))
                .unwrap()
                .middle()
                .unwrap();

            let asks = vec![BlendAsk {
                edges: vec![top_edge],
                size: Size::Radius(Length::from_mm(2.0)),
                section: Section::Circle,
            }];
            let opts = BlendOptions::default();

            run_cx(|cx| {
                let mut budget = cx.budget();
                let norm = normalize_on_budget(&cyl, &asks, &opts, &mut budget, cx).unwrap();
                let seam_after = norm
                    .body()
                    .edges()
                    .find(|e| e.middle().is_some_and(|m| (m.z - 10.0).abs() < 1.0e-3))
                    .unwrap()
                    .middle()
                    .unwrap();
                assert!(
                    seam_before.distance(seam_after) <= 1.0e-9,
                    "AGENTS.md: periodic seam at {deg}° must never be rotated: before={seam_before:?}, after={seam_after:?}"
                );
            });
        }
    }

    #[test]
    fn co_surface_own_split_merges_and_finishes_back_to_caller_ids() {
        // Split a block's top face cleanly along `x = 10` so `own_splits` normalization MUST fire,
        // then verify `normalize_on_budget` -> `blend_with` -> `finish` composes Changes and
        // MadeFace ask indices cleanly.
        let b = run_cx(|cx| {
            let base = block(
                &Frame::WORLD,
                [
                    Length::from_mm(20.0),
                    Length::from_mm(20.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let top_faces: Vec<FaceId> = base
                .faces()
                .filter(|f| f.outward_flat().is_some_and(|(_, n)| n.z > 0.9))
                .map(scx_brep::Face::id)
                .collect();
            let cut_frame = Frame::new(Point3::new(10.0, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
            let tool = scx_surface::Surface::Plane(scx_surface::Plane::new(cut_frame));
            scx_boolean::split_faces(&base, &top_faces, &[scx_boolean::Tool::Surface(&tool)], cx)
                .unwrap()
                .body
        });
        let front_edges: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                e.middle()
                    .is_some_and(|m| m.y.abs() < 1.0e-3 && (m.z - 10.0).abs() < 1.0e-3)
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(
            front_edges.len(),
            2,
            "top face split must split front-top edge into 2 pieces"
        );
        let asks = vec![BlendAsk {
            edges: front_edges,
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }];
        let opts = BlendOptions::default();

        run_cx(|cx| {
            let mut budget = cx.budget();
            let norm = normalize_on_budget(&b, &asks, &opts, &mut budget, cx).unwrap();
            assert!(
                norm.summary().any_applied(),
                "co-surface top split must trigger normalization"
            );
            assert_eq!(
                norm.asks()[0].edges.len(),
                1,
                "split front-top edge pieces must join into 1 normalized edge"
            );
            let made = crate::balance::nested_blend(&mut budget, cx, |cx| {
                crate::blend_with(norm.body(), norm.asks(), norm.opts(), cx)
            })
            .unwrap();
            let finished = norm.finish(made, &opts, &mut budget, cx).unwrap();
            assert!(!finished.made.is_empty());
            assert!(finished.made.iter().all(|m| m.ask == 0));
        });
    }
}
