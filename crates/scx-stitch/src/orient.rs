// Written for solidcorex. Apache-2.0.
//! The orientation stage (74 §4.3 step 5, ST3): for [`Want::Solid`](crate::Want::Solid), the
//! stitched sheets made the boundary of solids.
//!
//! In this model a face's orientation is its sides record (front, back), not a flag on the
//! surface: the front is the side the surface's natural normal points into. A sheet's
//! faces have one shell on both sides, so orienting a closed sheet is choosing, for each
//! face, which side the material is on, and giving that side a new shell of a solid
//! region. No surface is flipped.
//!
//! 1. **Closed.** Every curve edge of a sheet shell has two fins (a collapsed edge, a pole,
//!    has one and bounds nothing). An open edge is [`SolidFault::Open`], or
//!    [`StitchUnsupported::Undecided`] when a budget share left it undecided; a wire or a
//!    lone vertex is refused too.
//! 2. **Parity.** Each connected set of faces (a unit) is labelled from its least face:
//!    across an edge, two uses in opposite senses put the material on the same side of
//!    both faces, two in one sense on opposite sides. A contradiction is
//!    [`SolidFault::NotOrientable`], naming the edge.
//! 3. **Outward.** A trial body gives each unit its own solid region on the side parity
//!    chose from the least face's back, and MA4's certified sign of the region's shell
//!    ([`solid_sign`]) decides: negative means the material is on the other side. A shell
//!    proved within ±zone × its area / 6 of no volume is refused (PF2313). Under
//!    [`Proofs::Sample`](scx_num::cert::Proofs::Sample) the decision site
//!    [`Owed::VolumeSign`] (PF3500) reads the side as the pin's stitch does, by its ray
//!    fire ([`scx_bodyq::outside_of_shell`]): no thin test, recorded `Basis::Decided` on
//!    each unit's least face.
//! 4. **Nesting.** A unit whose box holds every vertex of another may hold it: a point of the inner
//!    unit is classified ([`scx_bodyq::classify_point`]) against a body of the outer unit alone, made
//!    solid on its outward side. Each unit's parent is its deepest container. Units at
//!    even depth bound solids; at odd depth, cavities (a void region, its outer side a
//!    shell of the parent's solid). The ray is certified against NURBS faces (88
//!    PT400); near a procedural face with no net within the zone it is refused
//!    ([`NestingPending::Nurbs`]), and a box the search cannot prove is
//!    [`NestingPending::Unclear`].
//!
//! The trial body is the answer when no sign is negative and nothing nests, so the common
//! case finishes once; otherwise the stitched draft is labelled again and finished.
//!
//! A result left as sheets is oriented too, without regions ([`Build::face_one_way`], row
//! `PF3566`): each connected set of sheet faces labelled by the same parity, and the smaller
//! set facing differently turned over, as the pin's stitch unifies a sheet's normals. Sets that
//! run on smoothly into each other across an edge of three or more sheets then face as the
//! first given (`runs_on.rs`, row `PF7242`).

mod crossed;
mod fill;
mod loose;
mod skin;

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_algo::box_tree::BoxTree;
use scx_bodyq::{BodyqError, BodyqUnsupported};
use scx_brep::op::{Cx, Scratch};
use scx_brep::{
    Brep, Changes, Document, Draft, Drafting, EdgeId, EdgeShape, Entity, FaceId, Operand, RegionId,
    ReverseError, ShellId, ShellRecord, TransformError, Use, UseGeom, VertexId,
};
use scx_mass::{MassError, MassUnsupported, Sign, solid_sign};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Owed};
use scx_num::extent3d::Extent3d;
use scx_num::units::Resolution;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use crate::error::{
    NestingPending, SignPending, SolidFault, StitchDefect, StitchError, StitchRefusal,
    StitchUnsupported, too_large,
};
use crate::report::Left;
use crate::runs_on::FaceSet;
use crate::stitch::Build;

pub(crate) use fill::Fill;
use fill::is_sheet;

/// A connected set of faces of one sheet shell, closed and labelled by parity.
struct Unit {
    /// The sheet shell its faces had.
    shell: ShellId,
    /// Each face, ascending, with whether parity puts the material in front of it.
    faces: Vec<(FaceId, bool)>,
}

/// How each unit is labelled: the material flipped from parity's first choice, and the
/// unit it lies directly inside.
struct Plan {
    flipped: Vec<bool>,
    parent: Vec<Option<usize>>,
    depth: Vec<usize>,
}

impl Plan {
    fn trivial(n: usize) -> Self {
        Self {
            flipped: vec![false; n],
            parent: vec![None; n],
            depth: vec![0; n],
        }
    }

    fn is_trivial(&self) -> bool {
        self.flipped.iter().all(|f| !f) && self.parent.iter().all(Option::is_none)
    }
}

/// A finish failure on a draft the stitch labelled: a bug.
fn finish_defect(u: Box<scx_brep::Unfinished>) -> StitchError {
    StitchError::Defect(StitchDefect::Finish(Box::new(u.cause)))
}

fn lost() -> StitchError {
    StitchError::Defect(StitchDefect::Draft)
}

impl Build<'_> {
    /// The stitched draft as solids: checked closed, labelled by parity, made outward by
    /// the certified volume sign (the pin's ray fire under `Proofs::Sample`), and nested.
    /// `left` is the edge stage's report.
    pub(crate) fn solid(
        &mut self,
        left: &[Left],
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<(Brep, Changes), StitchError> {
        let doc = *cx.doc;
        let units = self.units(left)?;
        let mut trial = self.draft.clone();
        let made = label(&mut trial, &units, &Plan::trivial(units.len()))?;
        let (body, changes) = trial.finish_unoriented(&doc).map_err(finish_defect)?;
        let plan = self.plan(&body, &units, &made, cx, budget)?;
        if plan.is_trivial() {
            return Ok((body, changes));
        }
        let mut draft = std::mem::replace(&mut self.draft, Draft::new());
        label(&mut draft, &units, &plan)?;
        draft.finish(&doc).map_err(finish_defect)
    }

    /// The units: each sheet shell's connected face sets, checked closed and labelled by
    /// parity.
    fn units(&self, left: &[Left]) -> Result<Vec<Unit>, StitchError> {
        let d = &self.draft;
        let mut by_shell: BTreeMap<ShellId, Vec<FaceId>> = BTreeMap::new();
        for f in d.faces() {
            let [front, back] = f.record().sides;
            if front != back {
                // The solid operands are refused before the stitch starts.
                return Err(lost());
            }
            by_shell.entry(front).or_default().push(f.id());
        }
        self.nothing_loose()?;
        let mut units = Vec::new();
        for (shell, faces) in by_shell {
            let mut label: BTreeMap<FaceId, bool> = BTreeMap::new();
            for &seed in &faces {
                if label.contains_key(&seed) {
                    continue;
                }
                label.insert(seed, false);
                let mut unit = vec![seed];
                let mut queue = VecDeque::from([seed]);
                while let Some(f) = queue.pop_front() {
                    let mine = label.get(&f).copied().ok_or_else(lost)?;
                    let rec = d.face(f).ok_or_else(lost)?.record();
                    let mut edges: Vec<EdgeId> = rec
                        .loops
                        .iter()
                        .flat_map(|l| &l.uses)
                        .map(|u| u.edge)
                        .collect();
                    edges.sort_unstable();
                    edges.dedup();
                    for e in edges {
                        let edge = d.edge(e).ok_or_else(lost)?;
                        if matches!(edge.shape(), Some(EdgeShape::Collapsed)) {
                            continue;
                        }
                        let fins: Vec<_> = edge.fins().collect();
                        let [a, b] = fins.as_slice() else {
                            return Err(self.open(e, left));
                        };
                        // Opposite senses: the material on the same side of both faces.
                        let flip = a.sense == b.sense;
                        if a.face == b.face {
                            // A seam: one face on both sides of the edge.
                            if flip {
                                return Err(self.not_orientable(e));
                            }
                            continue;
                        }
                        let other = if a.face == f { b.face } else { a.face };
                        let want = mine ^ flip;
                        match label.get(&other) {
                            Some(&has) if has != want => return Err(self.not_orientable(e)),
                            Some(_) => {}
                            None => {
                                label.insert(other, want);
                                unit.push(other);
                                queue.push_back(other);
                            }
                        }
                    }
                }
                unit.sort_unstable();
                let faces = unit
                    .into_iter()
                    .map(|f| Ok((f, !label.get(&f).copied().ok_or_else(lost)?)))
                    .collect::<Result<_, StitchError>>()?;
                units.push(Unit { shell, faces });
            }
        }
        Ok(units)
    }

    /// The open edge `e`: undecided when the edge stage left a test of it open, refused
    /// otherwise.
    fn open(&self, e: EdgeId, left: &[Left]) -> StitchError {
        let (operand, edge) = self.name_edge(e);
        let undecided = left.iter().any(|l| match l {
            Left::Undecided { edge: x, with, .. } => *x == e || *with == Entity::Edge(e),
            Left::Ambiguous { .. } => false,
        });
        if undecided {
            StitchError::Unsupported(StitchUnsupported::Undecided { operand, edge })
        } else {
            not_solid(operand, Entity::Edge(edge), SolidFault::Open)
        }
    }

    fn not_orientable(&self, e: EdgeId) -> StitchError {
        let (operand, edge) = self.name_edge(e);
        not_solid(operand, Entity::Edge(edge), SolidFault::NotOrientable)
    }

    /// The labelling the trial body's signs and nesting give.
    fn plan(
        &self,
        body: &Brep,
        units: &[Unit],
        made: &[(RegionId, ShellId)],
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Plan, StitchError> {
        let (doc, stop) = (*cx.doc, cx.stop);
        let mut plan = Plan::trivial(units.len());
        // A closed sheet thinner than the zone throughout is no solid (PF2313).
        let zone = doc.resolution().zone().mm();
        for ((u, &(region, shell)), flipped) in units.iter().zip(made).zip(&mut plan.flipped) {
            stop.check()?;
            // Which side is material: (whether parity's side is the wrong one, whether the
            // pin's ray fire took its retry). `None`: no ray of the pin's decided.
            let (unit, ray) = ((shell, region), |e| self.ray_error(e, u));
            let side = cx.fork_decision(
                DecisionSite::VolumeSign,
                &mut *budget,
                |_, budget| {
                    match solid_sign(body, shell, zone, &mut Scratch::new(), budget, stop) {
                        Ok(Sign::Positive) => Ok((Some(false), false)),
                        Ok(Sign::Negative) => Ok((Some(true), false)),
                        // Every face of a closed unit has its new shell on one side only.
                        Ok(Sign::Zero) => Err(lost()),
                        Err(e) => Err(self.sign_error(e, u)),
                    }
                },
                |_, licence, budget| sampled::side(licence, body, unit, budget, stop, ray),
            )?;
            // The mark goes on the unit's least face (its first edge): the shell holding it
            // is the face set decided, and its orientation as built the side taken, which
            // `scx_check::contract`'s outward test (a certified volume sign) proves or refutes.
            let at = u.faces.first().map(|&(f, _)| Entity::Face(f));
            let (side, retried) = cx.settle(side, at);
            if retried {
                // The pin's own retry: its first ray decided nothing (`find_infinite_region`); RD91, PF3632.
                cx.scratch.owe(Owed::PinRetry, at);
            }
            *flipped = side.ok_or_else(|| self.sign_pending(u, SignPending::Undecided))?;
        }
        if units.len() < 2 {
            return Ok(plan);
        }
        // Candidate pairs: the boxes meet. A box is only an enclosure, so one that reaches past
        // another's does not put its unit outside; a vertex past the other's does.
        let mut boxes = Vec::with_capacity(units.len());
        for u in units {
            let mut bx: Option<Extent3d> = None;
            for &(f, _) in &u.faces {
                let fb = body
                    .face(f)
                    .and_then(scx_brep::Face::bounding_box)
                    .ok_or_else(|| self.face_query(f))?;
                bx = Some(bx.map_or(fb, |b| b.union(fb)));
            }
            boxes.push(bx.ok_or_else(lost)?);
        }
        let mut holds: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (i, j) in BoxTree::new(&boxes).self_pairs(0.0) {
            budget.charge(1)?;
            let (Some(bi), Some(bj)) = (boxes.get(i), boxes.get(j)) else {
                return Err(lost());
            };
            if !past(body, units.get(j).ok_or_else(lost)?, bi, doc.resolution())? {
                holds.entry(i).or_default().push(j);
            }
            if !past(body, units.get(i).ok_or_else(lost)?, bj, doc.resolution())? {
                holds.entry(j).or_default().push(i);
            }
        }
        let mut within: Vec<Vec<usize>> = vec![Vec::new(); units.len()];
        for (&outer, inner) in &holds {
            stop.check()?;
            let (alone, region) = unit_alone(body, units, outer, &plan, doc)?;
            for &k in inner {
                if self.held(&alone, region, body, units, k, budget, stop)? {
                    within.get_mut(k).ok_or_else(lost)?.push(outer);
                }
            }
        }
        // A unit's containers nest (closed surfaces that do not cross), so the parent is
        // the container held by the most others.
        for (k, outers) in within.iter().enumerate() {
            let depth = outers.len();
            let parent = outers
                .iter()
                .copied()
                .find(|&o| within.get(o).is_some_and(|w| w.len() + 1 == depth));
            if depth > 0 && parent.is_none() {
                let (operand, face) = self.first_face(units, k)?;
                return Err(StitchError::Unsupported(StitchUnsupported::Nesting {
                    operand,
                    at: Entity::Face(face),
                    why: NestingPending::Touching,
                }));
            }
            *plan.depth.get_mut(k).ok_or_else(lost)? = depth;
            *plan.parent.get_mut(k).ok_or_else(lost)? = parent;
        }
        Ok(plan)
    }

    /// Whether unit `k` lies inside unit `outer`, by a vertex of `k` classified against
    /// `alone` (unit `outer` alone, `region` its solid). A vertex on `outer`, or whose record
    /// reaches it, gives way to the next. One point stands for the unit only as the two units'
    /// faces do not cross: a space to fill asks that first ([`skin`]), sheets alone do not.
    fn held(
        &self,
        alone: &Brep,
        region: RegionId,
        body: &Brep,
        units: &[Unit],
        k: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, StitchError> {
        let u = units.get(k).ok_or_else(lost)?;
        let mut seen: BTreeSet<VertexId> = BTreeSet::new();
        for &(f, _) in &u.faces {
            let face = body.face(f).ok_or_else(lost)?;
            for use_ in face.record().loops.iter().flat_map(|l| &l.uses) {
                let edge = body.edge(use_.edge).ok_or_else(lost)?;
                for v in edge.ends() {
                    if !seen.insert(v) {
                        continue;
                    }
                    match loose::side_of(alone, region, body, v, budget, stop) {
                        Ok(Some(within)) => return Ok(within),
                        Ok(None) => {}
                        Err(e) => {
                            let (operand, face) = self.first_face(units, k)?;
                            return Err(self.nesting_error(e, (operand, Entity::Face(face)), v));
                        }
                    }
                }
            }
        }
        let (operand, face) = self.first_face(units, k)?;
        Err(StitchError::Unsupported(StitchUnsupported::Nesting {
            operand,
            at: Entity::Face(face),
            why: NestingPending::Touching,
        }))
    }

    /// The stitched sheets made to face one way (row `PF3566`), for a result left as sheets
    /// ([`Want::Sheets`](crate::Want::Sheets), or [`Want::Closed`](crate::Want::Closed)
    /// when the joins do not close it): the pin's stitch orients every body it sews
    /// (`OrientTrimmedSurfaces` with `just_unify_normals` where lamina edges are left, in
    /// `solidcore_ops::stitch::stitch_with`).
    ///
    /// Each connected set of sheet faces (across edges of two fins on two faces, both sheet
    /// faces) is labelled by parity from its least face, as the pin's vote seeds the first
    /// face it has not reached: two uses of an edge in opposite senses face one way, two in
    /// one sense face apart. Then, as the pin, the smaller set of faces facing differently is
    /// turned over ([`Draft::turn_over`], the pin's `SmFace::SwapUV`); on a tie, the faces
    /// facing apart from the least face.
    ///
    /// A set whose labelling takes both sides of a face (a one-sided sheet, or a seam used
    /// twice in one sense) is labelled again as the pin gathers it again (row PF3634): across
    /// only the edges whose uses' normals lie within 165 degrees of each other, each part
    /// then made one way on its own; [`StitchRefusal::GatheredBothSides`] where a part still
    /// takes both sides.
    ///
    /// Across an edge of more than two fins no parity is read. Sets that run on smoothly into
    /// each other there have their sides from the first given sheet of them in place of this
    /// vote ([`Build::run_on`], row PF7242); the two are solved together, before any face is
    /// turned.
    pub(crate) fn face_one_way(
        &mut self,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), StitchError> {
        let turn = self.facing_apart(budget, stop)?;
        if turn.is_empty() {
            return Ok(());
        }
        self.draft.turn_over(&doc, &turn).map_err(|e| match e {
            ReverseError::Pcurve(
                TransformError::Pcurve { face, .. }
                | TransformError::PcurveKind { face, .. }
                | TransformError::Surface { face, .. },
            ) => {
                let (operand, face) = self.name_face(face);
                StitchError::Unsupported(StitchUnsupported::Turn { operand, face })
            }
            // Only sheet faces are listed, on a draft whose edges all have their curves.
            _ => lost(),
        })
    }

    /// The faces [`Build::face_one_way`] turns over, ascending.
    fn facing_apart(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<FaceId>, StitchError> {
        let d = &self.draft;
        let sheet = |sides: [ShellId; 2]| {
            sides[0] == sides[1]
                && d.shell(sides[0])
                    .and_then(|s| d.region(s.record().region))
                    .is_some_and(|r| !r.record().solid)
        };
        let faces: BTreeSet<FaceId> = d
            .faces()
            .filter(|f| sheet(f.record().sides))
            .map(scx_brep::Face::id)
            .collect();
        // Whether each face faces apart from its set's least face.
        let mut apart: BTreeMap<FaceId, bool> = BTreeMap::new();
        let mut turn = BTreeSet::new();
        let mut sets = Vec::new();
        for &seed in &faces {
            if apart.contains_key(&seed) {
                continue;
            }
            let (unit, met) = gather(d, &faces, seed, None, &mut apart)?;
            let whole = matches!(met, Met::OneWay);
            let units = match met {
                Met::OneWay => vec![unit.clone()],
                // The pin's `orient_body`: a gather of more face uses than faces are left
                // took both sides of a face; it gathers again from the same use, crossing
                // only edges whose face uses' normals at the edge's ends and middle lie
                // within 165 degrees, and refuses where that still takes both sides.
                Met::BothSides(_) => {
                    let within: BTreeSet<FaceId> = unit.iter().copied().collect();
                    for f in &unit {
                        apart.remove(f);
                    }
                    let mut parts = Vec::new();
                    for &f in &unit {
                        if apart.contains_key(&f) {
                            continue;
                        }
                        let (part, met) = gather(d, &within, f, Some(REGATHER), &mut apart)?;
                        if let Met::BothSides(e) = met {
                            let (operand, edge) = self.name_edge(e);
                            return Err(StitchError::Refused(StitchRefusal::GatheredBothSides {
                                operand,
                                edge,
                            }));
                        }
                        parts.push(part);
                    }
                    parts
                }
            };
            for unit in units {
                let mut against = Vec::new();
                let mut with = Vec::new();
                for f in unit {
                    if apart.get(&f).copied().ok_or_else(lost)? {
                        against.push(f);
                    } else {
                        with.push(f);
                    }
                }
                turn.extend(if against.len() > with.len() {
                    with
                } else {
                    against
                });
            }
            sets.push(FaceSet { faces: unit, whole });
        }
        self.run_on(&sets, &mut turn, budget, stop)?;
        Ok(turn.into_iter().collect())
    }

    /// The sheet and sheet edge a draft edge stands for (a piece names the edge it was
    /// cut from).
    fn name_edge(&self, e: EdgeId) -> (Operand, EdgeId) {
        self.edge_name
            .get(&e)
            .copied()
            .unwrap_or((Operand::from_raw(0), e))
    }

    /// The sheet and sheet face a draft face stands for.
    pub(crate) fn name_face(&self, f: FaceId) -> (Operand, FaceId) {
        self.face_name
            .get(&f)
            .copied()
            .unwrap_or((Operand::from_raw(0), f))
    }

    /// The first sheet vertex a draft vertex stands for.
    pub(crate) fn name_vertex(&self, v: VertexId) -> (Operand, VertexId) {
        self.ix
            .items
            .iter()
            .zip(&self.at)
            .find(|(_, at)| **at == Some(v))
            .map_or((Operand::from_raw(0), v), |(it, _)| (it.operand, it.vertex))
    }

    fn first_face(&self, units: &[Unit], k: usize) -> Result<(Operand, FaceId), StitchError> {
        let &(f, _) = units
            .get(k)
            .and_then(|u| u.faces.first())
            .ok_or_else(lost)?;
        Ok(self.name_face(f))
    }

    fn face_query(&self, f: FaceId) -> StitchError {
        let (operand, face) = self.name_face(f);
        StitchError::Defect(StitchDefect::Query {
            operand,
            at: Entity::Face(face),
        })
    }

    /// Unit `u`'s side waiting on `why`, named by the sheet's least face.
    fn sign_pending(&self, u: &Unit, why: SignPending) -> StitchError {
        match u.faces.first() {
            Some(&(f, _)) => {
                let (operand, face) = self.name_face(f);
                StitchError::Unsupported(StitchUnsupported::Sign { operand, face, why })
            }
            None => lost(),
        }
    }

    /// A ray fire error on unit `u` (the Sample arm of [`Owed::VolumeSign`]).
    fn ray_error(&self, e: BodyqError, u: &Unit) -> StitchError {
        match e {
            BodyqError::Exhausted { limit } => StitchError::Exhausted { limit },
            BodyqError::Cancelled => StitchError::Cancelled,
            BodyqError::Unsupported(_) => self.sign_pending(u, SignPending::Undecided),
            _ => match u.faces.first() {
                Some(&(f, _)) => self.face_query(f),
                None => lost(),
            },
        }
    }

    /// A volume sign error on unit `u`, named by the sheet's face.
    fn sign_error(&self, e: MassError, u: &Unit) -> StitchError {
        let first = u.faces.first().map(|&(f, _)| f);
        let (face, why) = match e {
            MassError::Exhausted { limit } => return StitchError::Exhausted { limit },
            MassError::Cancelled => return StitchError::Cancelled,
            MassError::Unsupported(MassUnsupported::SignUndecided { .. }) => {
                (first, SignPending::Undecided)
            }
            MassError::Unsupported(MassUnsupported::NoVolume { .. }) => {
                (first, SignPending::NoVolume)
            }
            MassError::Unsupported(MassUnsupported::NoSeries { face }) => {
                (Some(face), SignPending::NoSeries)
            }
            MassError::Unsupported(
                MassUnsupported::VWrap { face } | MassUnsupported::NetWinding { face },
            ) => (Some(face), SignPending::Winding),
            MassError::Unsupported(MassUnsupported::NoBox { at }) => (
                match at {
                    Entity::Face(f) => Some(f),
                    _ => first,
                },
                SignPending::NoBox,
            ),
            _ => {
                return match first {
                    Some(f) => self.face_query(f),
                    None => lost(),
                };
            }
        };
        match face {
            Some(f) => {
                let (operand, face) = self.name_face(f);
                StitchError::Unsupported(StitchUnsupported::Sign { operand, face, why })
            }
            None => lost(),
        }
    }

    /// A classification error for the vertex `v` of the piece named `at`.
    fn nesting_error(
        &self,
        e: BodyqError,
        (operand, at): (Operand, Entity),
        v: VertexId,
    ) -> StitchError {
        let why = match e {
            BodyqError::Exhausted { limit } => return StitchError::Exhausted { limit },
            BodyqError::Cancelled => return StitchError::Cancelled,
            BodyqError::Unsupported(BodyqUnsupported::Nurbs { .. }) => NestingPending::Nurbs,
            BodyqError::Unsupported(_) => NestingPending::Unclear,
            _ => {
                let (operand, vertex) = self.name_vertex(v);
                return StitchError::Defect(StitchDefect::Query {
                    operand,
                    at: Entity::Vertex(vertex),
                });
            }
        };
        StitchError::Unsupported(StitchUnsupported::Nesting { operand, at, why })
    }
}

/// The trial body's unit `k` alone, its material on its outward side: a body for
/// nesting, and its solid region.
fn unit_alone(
    body: &Brep,
    units: &[Unit],
    k: usize,
    plan: &Plan,
    doc: Document,
) -> Result<(Brep, RegionId), StitchError> {
    let u = units.get(k).ok_or_else(lost)?;
    let flip = plan.flipped.get(k).copied().ok_or_else(lost)?;
    let mut d = Draft::new();
    let region = d.add_region(true).map_err(too_large)?;
    let inner = d.add_shell(ShellRecord::new(region)).map_err(too_large)?;
    let outer = d
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(too_large)?;
    let mut vertices: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for &(f, front) in &u.faces {
        let mut rec = body.face(f).ok_or_else(lost)?.record().clone();
        for use_ in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
            let e = use_.edge;
            if let Some(&x) = edges.get(&e) {
                use_.edge = x;
                continue;
            }
            let mut g = body.edge(e).ok_or_else(lost)?.geometry().clone();
            for end in &mut g.ends {
                let v = *end;
                *end = if let Some(&x) = vertices.get(&v) {
                    x
                } else {
                    let rec = body.vertex(v).ok_or_else(lost)?.record().clone();
                    let x = d.add_vertex(rec).map_err(too_large)?;
                    vertices.insert(v, x);
                    x
                };
            }
            let x = d.add_edge(g).map_err(too_large)?;
            edges.insert(e, x);
            use_.edge = x;
        }
        rec.sides = if front ^ flip {
            [inner, outer]
        } else {
            [outer, inner]
        };
        d.add_face(rec).map_err(too_large)?;
    }
    let (alone, _) = d.finish(&doc).map_err(finish_defect)?;
    Ok((alone, region))
}

/// Whether a vertex of `u` lies past `outer`, the box of another unit, by more than it may
/// stand from its faces: `u` is then outside that unit, whose faces do not cross its own.
fn past(body: &Brep, u: &Unit, outer: &Extent3d, res: Resolution) -> Result<bool, StitchError> {
    for &(f, _) in &u.faces {
        let face = body.face(f).ok_or_else(lost)?;
        for use_ in face.record().loops.iter().flat_map(|l| &l.uses) {
            for v in body.edge(use_.edge).ok_or_else(lost)?.ends() {
                let v = body.vertex(v).ok_or_else(lost)?;
                if loose::box_floor(outer, v.point()) > scx_brep::need::reach(v.accuracy(), res) {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

fn not_solid(operand: Operand, at: Entity, why: SolidFault) -> StitchError {
    StitchError::Refused(StitchRefusal::NotSolid { operand, at, why })
}

/// The angle the pin gathers a sheet's face uses within when a first gather took both sides
/// of a face (`orient_body`'s `PI * 11 / 12`, 165 degrees).
const REGATHER: f64 = core::f64::consts::PI * (11.0 / 12.0);

/// What a gather met.
enum Met {
    /// Every edge crossed agreed.
    OneWay,
    /// The edge where the labelling took both sides of a face: a one-sided sheet, or a
    /// seam used twice in one sense.
    BothSides(EdgeId),
}

/// Labels the faces of `faces` connected to `seed` across edges of two fins by parity, as
/// [`Build::face_one_way`] says, into `apart`; with `cut`, crossing only an edge whose two
/// uses' normals, each turned as its face's label has it, lie within `cut` of each other at
/// the edge's start, middle and end (the pin's `faceuse_collect_adjacent` with its angle; a
/// normal that cannot be read counts as agreeing, as the pin's zero normal does). Gives the
/// faces reached, in order, and what the gather met.
fn gather(
    d: &Draft,
    faces: &BTreeSet<FaceId>,
    seed: FaceId,
    cut: Option<f64>,
    apart: &mut BTreeMap<FaceId, bool>,
) -> Result<(Vec<FaceId>, Met), StitchError> {
    apart.insert(seed, false);
    let mut unit = vec![seed];
    let mut queue = VecDeque::from([seed]);
    let mut met = Met::OneWay;
    while let Some(f) = queue.pop_front() {
        let mine = apart.get(&f).copied().ok_or_else(lost)?;
        let rec = d.face(f).ok_or_else(lost)?.record();
        let mut edges: Vec<EdgeId> = rec
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .map(|u| u.edge)
            .collect();
        edges.sort_unstable();
        edges.dedup();
        for e in edges {
            let edge = d.edge(e).ok_or_else(lost)?;
            if matches!(edge.shape(), Some(EdgeShape::Collapsed)) {
                continue;
            }
            let fins: Vec<_> = edge.fins().collect();
            // An open edge, or one of more than two fins: no labelling is read there.
            let [a, b] = fins.as_slice() else {
                continue;
            };
            // One sense: the two uses face apart.
            let flip = a.sense == b.sense;
            // `f`'s fin first (either, on a seam).
            let (k, other) = if a.face == f {
                (0, b.face)
            } else {
                (1, a.face)
            };
            if a.face != b.face && !faces.contains(&other) {
                continue;
            }
            let want = mine ^ flip;
            if let Some(limit) = cut
                && folds(d, e, k, [mine, want], limit)
            {
                continue;
            }
            let agrees = if a.face == b.face {
                !flip
            } else if let Some(&has) = apart.get(&other) {
                has == want
            } else {
                apart.insert(other, want);
                unit.push(other);
                queue.push_back(other);
                true
            };
            if !agrees && !matches!(met, Met::BothSides(_)) {
                met = Met::BothSides(e);
            }
        }
    }
    Ok((unit, met))
}

/// Whether edge `e`'s two uses (the `k`th first), their normals turned by `turned` (the use's
/// face facing apart from its set's least face), lie more than `limit` apart at the edge's
/// start, middle or end.
fn folds(d: &Draft, e: EdgeId, k: usize, turned: [bool; 2], limit: f64) -> bool {
    let Some(edge) = d.edge(e) else {
        return false;
    };
    let uses: Vec<_> = edge.uses().collect();
    let (Some(Some(here)), Some(Some(there))) = (uses.get(k), uses.get(1 - k)) else {
        return false;
    };
    let normal = |u: &Use<'_, Drafting<'_>>, s: f64, turn: bool| {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        let t = interval.min() + s * (interval.max() - interval.min());
        let side = if s >= 1.0 {
            Approach::Below
        } else {
            Approach::Above
        };
        let n: Vec3 = u
            .face()
            .surface()
            .normal(curve.point(t), [side, side])?
            .into();
        Some(if turn { -n } else { n })
    };
    [0.0, 0.5, 1.0].into_iter().any(|s| {
        match (normal(here, s, turned[0]), normal(there, s, turned[1])) {
            (Some(p), Some(q)) => p.angle_between(q).is_ok_and(|a| a > limit),
            _ => false,
        }
    })
}

/// Labels `d`'s units by `plan`: for each unit in order, a new region (solid at even depth,
/// a void at odd) and a new shell of it on the material side; the other side keeps the
/// sheet shell for the unit holding its least face and a new shell otherwise, in the
/// region of the parent's inside (the outside at depth 0). Gives each unit's region and
/// inside shell.
fn label(
    d: &mut Draft,
    units: &[Unit],
    plan: &Plan,
) -> Result<Vec<(RegionId, ShellId)>, StitchError> {
    let mut made: Vec<(RegionId, ShellId)> = Vec::with_capacity(units.len());
    let mut outside: Vec<ShellId> = Vec::with_capacity(units.len());
    let mut kept: BTreeSet<ShellId> = BTreeSet::new();
    for (k, u) in units.iter().enumerate() {
        let depth = plan.depth.get(k).copied().ok_or_else(lost)?;
        let region = d.add_region(depth % 2 == 0).map_err(too_large)?;
        let inner = d.add_shell(ShellRecord::new(region)).map_err(too_large)?;
        let outer = if kept.insert(u.shell) {
            u.shell
        } else {
            d.add_shell(ShellRecord::new(RegionId::OUTSIDE))
                .map_err(too_large)?
        };
        made.push((region, inner));
        outside.push(outer);
    }
    for (k, u) in units.iter().enumerate() {
        let flip = plan.flipped.get(k).copied().ok_or_else(lost)?;
        let (_, inner) = made.get(k).copied().ok_or_else(lost)?;
        let outer = outside.get(k).copied().ok_or_else(lost)?;
        let around = match plan.parent.get(k).copied().ok_or_else(lost)? {
            Some(p) => made.get(p).ok_or_else(lost)?.0,
            None => RegionId::OUTSIDE,
        };
        d.shell_mut(outer).ok_or_else(lost)?.region = around;
        for &(f, front) in &u.faces {
            d.face_mut(f).ok_or_else(lost)?.sides = if front ^ flip {
                [inner, outer]
            } else {
                [outer, inner]
            };
        }
    }
    Ok(made)
}

/// The Sample arm of [`Owed::VolumeSign`] (research 105 §4).
mod sampled {
    use scx_bodyq::{BodyqError, outside_of_shell};
    use scx_brep::{Brep, RegionId, ShellId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Licence, Unproved};

    use crate::StitchError;

    /// Which side of `shell` is material by the pin's ray fire: (whether parity's side, the
    /// unit's solid `region`, is the wrong one, whether the pin's retry was taken); `None`
    /// when no ray of the pin's decided. The outside is the region on the ray start's side,
    /// so the unit's own solid region there means parity put the material outside.
    pub(super) fn side(
        licence: &Licence<'_>,
        body: &Brep,
        (shell, region): (ShellId, RegionId),
        budget: &mut Budget,
        stop: &Stop,
        err: impl FnOnce(BodyqError) -> StitchError,
    ) -> Result<Unproved<(Option<bool>, bool)>, StitchError> {
        outside_of_shell(licence, body, shell, budget, stop)
            .map(|o| o.map(|o| (o.region.map(|r| r == region), o.retried)))
            .map_err(err)
    }
}
