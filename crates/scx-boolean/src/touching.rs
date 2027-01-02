// Written for solidcorex. Apache-2.0.
//! A Boolean or a split on a body that holds one place twice: two pieces (solids, or whole
//! sheets) that touch and share nothing there, as two boxes stitched flush against each other are.
//!
//! The stages read an operand's faces, edges and vertices as the one thing at their place: the
//! imprint joins the points of both operands that coincide and walks each face round them. A wall
//! that two pieces of one operand both have gives every tool across it each cut twice, and no walk
//! is right. Keeping the walls apart inside the imprint would need a vertex, an edge and a tool's
//! piece for each of the two at every step after it (a cut's edge in the tool's face is an edge of
//! two bodies there), so the operation is asked of the pieces instead: each is a body of its own,
//! for which every stage is right as it stands, and the answers are put into one body again.
//!
//! - **When.** Only where two pieces that share no face, edge, vertex or solid come within the
//!   coincidence of each other, and the boxes of both meet the other operand's. It is found before
//!   any stage runs. Every other operand goes the one way it did, with the same result. An operand of
//!   one solid pays nothing for the look; in any other the look over the faces, and the search for the
//!   distance between two pieces whose faces' boxes meet, are paid and in the report's work.
//! - **Cut and intersection.** The pieces are put into as few bodies as the touches ask for (two for
//!   any row of boxes), the pieces that touch none in the first: one operation for each such group of
//!   the first operand with each of the second. The results hold the pieces, touching where they
//!   touched.
//! - **Union.** Which pieces become one is asked of each near piece of the one operand with each of the
//!   other's whose box it meets, and of no group of them: two tools that each stand on one of two
//!   blocks join nothing to each other. Two join where their union has a solid fewer than they have;
//!   what is joined so, by way of any others, is one solid, and a wall inside it goes, whatever part of
//!   it the other operand covered. A piece that none joins stays as it is, touching. Two that meet along
//!   a line or at a point alone share it, as in any union, unless a wall between two pieces of one
//!   operand would go by way of such places: then none of those that lead there is shared.
//! - **Spaces.** The results of a union are made apart, so each piece of each is then put into the
//!   space it stands in: the innermost hollow of another that holds it, or the outside.
//! - **Split.** Each group by itself.
//! - **Ids and lineage.** The result is an edit of the first operand, as one Boolean's: what a piece
//!   keeps, keeps its id, and new entities name the operands' own. In a union the pieces of the first
//!   operand that touch one joined before them get new ids with their own as origin, as in
//!   [`crate::rejoin`].
//!
//! Not taken: a cut, an intersection or a split where a piece stands in the hollow of another and one
//! of them touches a piece, a union with sheets, wires beside the pieces, and stated facts. An internal
//! error of the one way is then [`BooleanUnsupported::TouchingPieces`] with that error as its cause,
//! where the touch is certain. A union whose pieces can't be put into a space is refused so too.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::ControlFlow;

use scx_algo::box_tree::BoxTree;
use scx_base::union_find;
use scx_bodyq::{ContactError, PointClass, classify_point, faces_contact};
use scx_brep::op::{Cx, Done, MergeFaces, Report};
use scx_brep::{
    Brep, Changes, Draft, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, Fin, Operand, Origin,
    Origins, RegionId, ShellId, Tracked, VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, Short};

use crate::boolean::{BooleanOp, Failed, NoItems, one_way};
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::geom::pay;
use crate::given::Incidences;
use crate::interference::query;

/// How near the coincidence a distance is called equal to it, as a share of it. Two pieces at the
/// coincidence count as touching: taken by themselves they are right either way.
const BESIDE: f64 = 0.25;

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// How many faces an unpaid look goes over between two looks at the stop.
const POLL: usize = 256;

/// An operand of several pieces.
pub(crate) struct Apart {
    /// Which of the operation's operands it is.
    operand: Operand,
    /// Each piece's faces.
    pieces: Vec<BTreeSet<FaceId>>,
    /// The pieces whose boxes meet the other operand's.
    near: BTreeSet<usize>,
    /// The pairs of `near` that touch, each once, and whether that is certain: a pair whose distance
    /// isn't told is among them.
    touching: BTreeMap<[usize; 2], bool>,
    /// The group of each piece: no two of one touch.
    group: Vec<usize>,
}

impl Apart {
    /// Whether two of its pieces touch near the other operand.
    pub(crate) fn touches(&self) -> bool {
        !self.touching.is_empty()
    }

    /// The refusal that names both pieces of the first pair that touches for certain, `None` where
    /// none does.
    fn refusal(&self, cause: Option<BooleanDefect>) -> Option<BooleanError> {
        let (pair, _) = self.touching.iter().find(|&(_, &certain)| certain)?;
        let [Some(a), Some(b)] =
            pair.map(|i| self.pieces.get(i).and_then(BTreeSet::first).copied())
        else {
            return None;
        };
        Some(BooleanError::Unsupported(
            BooleanUnsupported::TouchingPieces {
                operand: self.operand,
                faces: [a, b],
                cause,
            },
        ))
    }

    /// `error` of the one way, an internal one given as the cause of the pieces' refusal where two
    /// touch for certain: no stage answers for an operand that holds one place twice.
    pub(crate) fn named(&self, error: BooleanError) -> BooleanError {
        match error {
            BooleanError::Defect(cause) => self.refusal(Some(cause)).unwrap_or(error),
            other => other,
        }
    }

    /// Whether `body`'s groups can be worked on one at a time ([`each`]).
    pub(crate) fn takes(&self, body: &Brep) -> bool {
        !crate::wires::has_wires(body) && self.hollows_whole(body)
    }

    /// The faces of each group, the first the one of the pieces that touch none.
    fn groups(&self) -> Vec<BTreeSet<FaceId>> {
        let count = self.group.iter().max().map_or(0, |g| g + 1);
        let mut out = vec![BTreeSet::new(); count];
        for (faces, &g) in self.pieces.iter().zip(&self.group) {
            if let Some(all) = out.get_mut(g) {
                all.extend(faces);
            }
        }
        out
    }

    /// Whether the pieces of every hollow of `body` are in one group: a piece taken out of the hollow
    /// it stands in would have no space round it.
    fn hollows_whole(&self, body: &Brep) -> bool {
        let of: BTreeMap<FaceId, usize> = (self.pieces.iter().zip(&self.group))
            .flat_map(|(faces, &g)| faces.iter().map(move |&f| (f, g)))
            .collect();
        let mut seen: BTreeMap<RegionId, usize> = BTreeMap::new();
        body.faces().all(|f| {
            let Some(&g) = of.get(&f.id()) else {
                return true;
            };
            f.record().sides.into_iter().all(|s| {
                let Some(r) = body.shell(s).map(scx_brep::Shell::region) else {
                    return true;
                };
                r.is_solid() || r.is_outside() || *seen.entry(r.id()).or_insert(g) == g
            })
        })
    }
}

/// Whether `f` has no solid on either side.
fn bare(body: &Brep, f: scx_brep::Face<'_>) -> bool {
    let solid = |s: ShellId| body.shell(s).is_some_and(|s| s.region().is_solid());
    !f.record().sides.into_iter().any(solid)
}

/// The pieces of `body`: faces joined by an edge, a vertex or a solid between them. `None` for a body
/// of one. A body of one solid and no sheet is one piece, and pays nothing; any other pays for each
/// face and each edge use before it is read.
fn pieces(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<BTreeSet<FaceId>>>, BooleanError> {
    // A piece has a shell of its own in the space round it.
    let void = |s: &scx_brep::Shell<'_>| !s.region().is_solid();
    if body.shells().filter(void).nth(1).is_none() {
        return Ok(None);
    }
    stop.check()?;
    if body.regions().filter(|r| r.is_solid()).nth(1).is_none() {
        let mut sheets = false;
        for (i, f) in body.faces().enumerate() {
            if i % POLL == 0 {
                stop.check()?;
            }
            sheets |= bare(body, f);
        }
        if !sheets {
            return Ok(None);
        }
    }
    let mut faces: Vec<FaceId> = Vec::new();
    let mut parent: Vec<usize> = Vec::new();
    let mut at: BTreeMap<Entity, usize> = BTreeMap::new();
    for (i, f) in body.faces().enumerate() {
        let uses: usize = f.record().loops.iter().map(|l| l.uses.len()).sum();
        pay(1 + uses as u64, budget, stop)?;
        faces.push(f.id());
        parent.push(i);
        let solids = (f.record().sides.into_iter())
            .filter_map(|s| body.shell(s).map(scx_brep::Shell::region))
            .filter(|r| r.is_solid())
            .map(|r| Entity::Region(r.id()));
        let edges = f.uses().flat_map(|u| {
            let e = u.edge();
            let ends = e.geometry().ends.map(Entity::Vertex);
            core::iter::once(Entity::Edge(e.id())).chain(ends)
        });
        for x in solids.chain(edges) {
            let first = *at.entry(x).or_insert(i);
            union_find::join(&mut parent, first, i);
        }
    }
    let groups = union_find::groups(&mut parent, faces.into_iter().enumerate());
    Ok((groups.len() > 1).then(|| {
        groups
            .into_iter()
            .map(|g| g.into_iter().collect())
            .collect()
    }))
}

/// What [`look`] finds of an operand: its pieces and those of them that touch near the other operand.
/// `None` for an operand of one piece. `other` is the other operand, `None` for one without an end.
pub(crate) fn look(
    body: &Brep,
    operand: Operand,
    other: Option<&Brep>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Apart>, BooleanError> {
    // nothing to meet
    if other.is_some_and(|o| o.faces().len() == 0) {
        return Ok(None);
    }
    let Some(pieces) = pieces(body, budget, stop)? else {
        return Ok(None);
    };
    let coin = body.resolution().zone().mm();
    // the first read of a body's box fills the boxes of its faces
    let size = body.faces().len() + other.map_or(0, |o| o.faces().len());
    pay(size as u64, budget, stop)?;
    let reach = other.and_then(Brep::bounding_box);
    let (mut of, mut sides) = (Vec::new(), Vec::new());
    let mut near = BTreeSet::new();
    for (i, faces) in pieces.iter().enumerate() {
        let (from, mut whole) = (sides.len(), None::<Extent3d>);
        for &f in faces {
            pay(1, budget, stop)?;
            if let Some(b) = body.face(f).and_then(scx_brep::Face::bounding_box) {
                whole = Some(whole.map_or(b, |w| w.union(b)));
                sides.push(b);
                of.push(i);
            }
        }
        let meets = |w: Extent3d| reach.is_none_or(|r| !w.are_disjoint(&r, coin));
        if whole.is_some_and(meets) {
            near.insert(i);
        } else {
            sides.truncate(from);
            of.truncate(from);
        }
    }
    let mut touching = BTreeMap::new();
    if near.len() > 1 {
        let n = sides.len() as u64;
        pay(
            n.saturating_mul(u64::from(n.max(1).ilog2()) + 1),
            budget,
            stop,
        )?;
        let tree = BoxTree::new(&sides);
        // Two pieces without two faces whose boxes meet don't touch. Each pair of pieces is searched
        // as it is first met, so what is held was paid for.
        let mut seen: BTreeSet<[usize; 2]> = BTreeSet::new();
        let ended = tree.visit_self_pairs_across(&of, coin, |step| {
            let mut next = || {
                pay(1, budget, stop)?;
                let Some((Some(&i), Some(&j))) = step.map(|(p, q)| (of.get(p), of.get(q))) else {
                    return Ok(());
                };
                let pair = [i.min(j), i.max(j)];
                if i == j || !seen.insert(pair) {
                    return Ok(());
                }
                let [Some(p), Some(q)] = pair.map(|i| pieces.get(i)) else {
                    return Ok(());
                };
                if let Some(certain) = touch(body, [p, q], coin, budget, stop)? {
                    touching.insert(pair, certain);
                }
                Ok(())
            };
            match next() {
                Ok(()) => ControlFlow::Continue(()),
                Err(e) => ControlFlow::Break(e),
            }
        });
        if let ControlFlow::Break(e) = ended {
            return Err(e);
        }
    }
    if !touching.is_empty() {
        // whether the pieces are taken is read off every face of both, twice at most
        pay(2 * size as u64, budget, stop)?;
    }
    // Each piece in the first group that none it touches is in.
    let mut group = vec![0; pieces.len()];
    let mut beside: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &[i, j] in touching.keys() {
        beside.entry(j).or_default().push(i);
    }
    for (j, before) in beside {
        pay(before.len() as u64, budget, stop)?;
        let used: BTreeSet<usize> = (before.iter())
            .filter_map(|&i| group.get(i).copied())
            .collect();
        // one more than the neighbours are in is enough
        let free = (0..=used.len()).find(|g| !used.contains(g)).unwrap_or(0);
        if let Some(g) = group.get_mut(j) {
            *g = free;
        }
    }
    Ok(Some(Apart {
        operand,
        pieces,
        near,
        touching,
        group,
    }))
}

/// Whether the pieces `faces` of `body` come within the coincidence `coin` of each other: `None` for two
/// that don't, else whether it is certain. Two whose distance is not told count as touching: each by
/// itself is right wherever they stand.
fn touch(
    body: &Brep,
    faces: [&BTreeSet<FaceId>; 2],
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BooleanError> {
    let aim = Aim::Decide {
        allowance: coin,
        width: coin * BESIDE,
    };
    pay((faces[0].len() + faces[1].len()) as u64, budget, stop)?;
    let [p, q] = faces.map(|f| f.iter().copied().collect::<Vec<_>>());
    match faces_contact(body, &p, body, &q, aim, budget, stop) {
        Ok(met) => Ok((met.gap.lower() <= coin).then(|| met.gap.upper() <= coin)),
        Err(ContactError::Short { why, .. }) => match why {
            Short::Exhausted(e) => Err(BooleanError::of_budget(e)),
            Short::Stopped => Err(BooleanError::Cancelled),
            _ => Ok(Some(false)),
        },
        Err(ContactError::Query(e)) => match query(e) {
            e @ (BooleanError::Exhausted { .. } | BooleanError::Cancelled) => Err(e),
            _ => Ok(Some(false)),
        },
    }
}

/// The body of `faces` alone, under its own ids. `rest` also keeps the wires and lone vertices and
/// what the body records as left out.
fn part(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    rest: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Brep, BooleanError> {
    let d = part_draft(body, faces, rest, budget, cx.stop)?;
    d.finish(cx.doc).map(|(b, _)| b).map_err(|_| defect())
}

/// The body of `faces`, pieces of `body`, with a piece whose hollow is left behind standing in the
/// open. `None` where they make no body. `rest` as in [`part`].
fn alone(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    rest: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, BooleanError> {
    let mut d = part_draft(body, faces, rest, budget, cx.stop)?;
    let mut spaces: BTreeMap<RegionId, Vec<ShellId>> = BTreeMap::new();
    for s in d.shells() {
        let r = s.record().region;
        if r != RegionId::OUTSIDE && d.region(r).is_some_and(|r| !r.is_solid()) {
            spaces.entry(r).or_default().push(s.id());
        }
    }
    for (r, shells) in spaces {
        pay(faces.len() as u64, budget, cx.stop)?;
        // a shell that closes round no space of its own is a piece's outside
        let inward = d.shells_enclose(&shells);
        if inward.iter().any(|&i| i != Some(false)) {
            continue;
        }
        for s in shells {
            if let Some(rec) = d.shell_mut(s) {
                rec.region = RegionId::OUTSIDE;
            }
        }
        d.remove_region(r);
    }
    Ok(d.finish(cx.doc).ok().map(|(b, _)| b))
}

/// [`part`]'s draft.
fn part_draft(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    rest: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Draft, BooleanError> {
    let size = body.faces().len() + body.edges().len() + body.vertices().len();
    pay(size as u64, budget, stop)?;
    let mut d = body.edit();
    let (mut edges, mut ends) = (BTreeSet::new(), BTreeSet::new());
    let mut shells = BTreeSet::new();
    for f in body.faces().filter(|f| !faces.contains(&f.id())) {
        edges.extend(f.uses().map(|u| u.record().edge));
        shells.extend(f.record().sides);
        d.remove_face(f.id());
    }
    if !rest {
        d.retain_removed(|_| false);
        for s in body.shells() {
            let (wires, lone) = (&s.record().wires, &s.record().lone_vertices);
            if wires.is_empty() && lone.is_empty() {
                continue;
            }
            edges.extend(wires);
            ends.extend(lone);
            shells.insert(s.id());
            if let Some(s) = d.shell_mut(s.id()) {
                s.wires.clear();
                s.lone_vertices.clear();
            }
        }
    }
    drop_unused(&mut d, edges, ends, shells);
    Ok(d)
}

/// Takes out of `d` those of `edges`, `vertices`, `shells` and their regions that nothing in it uses.
fn drop_unused(
    d: &mut Draft,
    edges: BTreeSet<EdgeId>,
    mut vertices: BTreeSet<VertexId>,
    shells: BTreeSet<ShellId>,
) {
    for e in edges {
        if d.edge(e).is_some_and(|e| e.fins().len() == 0)
            && let Some((g, _)) = d.remove_edge(e)
        {
            vertices.extend(g.ends);
        }
    }
    let used: BTreeSet<VertexId> = (d.edges().flat_map(|e| e.geometry().ends))
        .chain(d.shells().flat_map(|s| s.record().lone_vertices.clone()))
        .collect();
    for v in vertices {
        if !used.contains(&v) {
            d.remove_vertex(v);
        }
    }
    let used: BTreeSet<ShellId> = d.faces().flat_map(|f| f.record().sides).collect();
    let mut regions = BTreeSet::new();
    for s in shells {
        let bare = |s: scx_brep::Shell<'_, scx_brep::Drafting<'_>>| {
            s.record().wires.is_empty() && s.record().lone_vertices.is_empty()
        };
        if !used.contains(&s)
            && d.shell(s).is_some_and(bare)
            && let Some(rec) = d.remove_shell(s)
        {
            regions.insert(rec.region);
        }
    }
    let used: BTreeSet<RegionId> = d.shells().map(|s| s.record().region).collect();
    for r in regions {
        if r != RegionId::OUTSIDE && !used.contains(&r) {
            d.remove_region(r);
        }
    }
}

/// Where a result's entities went in the body they are put into.
#[derive(Default)]
struct Moved {
    regions: BTreeMap<RegionId, RegionId>,
    shells: BTreeMap<ShellId, ShellId>,
    faces: BTreeMap<FaceId, FaceId>,
    edges: BTreeMap<EdgeId, EdgeId>,
    vertices: BTreeMap<VertexId, VertexId>,
}

impl Moved {
    fn entity(&self, x: Entity) -> Entity {
        match x {
            Entity::Region(r) => self.regions.get(&r).copied().unwrap_or(r).into(),
            Entity::Shell(s) => self.shells.get(&s).copied().unwrap_or(s).into(),
            Entity::Face(f) => self.faces.get(&f).copied().unwrap_or(f).into(),
            Entity::Edge(e) => self.edges.get(&e).copied().unwrap_or(e).into(),
            Entity::Vertex(v) => self.vertices.get(&v).copied().unwrap_or(v).into(),
        }
    }
}

/// The results of the groups, put into one edit of the first operand.
struct Joined<'a> {
    body: &'a Brep,
    draft: Draft,
    /// The operand's entities a result has put back already.
    placed: BTreeSet<Entity>,
    /// Merges and coincidences of the results, under the ids here.
    merged: Changes,
    report: Report<NoItems>,
    /// The spaces a piece was put out of ([`place`]).
    left: BTreeSet<RegionId>,
}

impl<'a> Joined<'a> {
    fn new(body: &'a Brep) -> Self {
        Self {
            body,
            draft: body.edit(),
            placed: BTreeSet::new(),
            merged: Changes::default(),
            report: Report::empty(0),
            left: BTreeSet::new(),
        }
    }

    /// The id `x` of a result is put under, where it is one of the operand's that no result before
    /// has put back.
    fn keeps(&mut self, x: Entity) -> bool {
        let own = match x {
            Entity::Region(r) => self.body.region(r).is_some(),
            Entity::Shell(s) => self.body.shell(s).is_some(),
            Entity::Face(f) => self.body.face(f).is_some(),
            Entity::Edge(e) => self.body.edge(e).is_some(),
            Entity::Vertex(v) => self.body.vertex(v).is_some(),
        };
        own && self.placed.insert(x)
    }

    /// Names where the new entity `to` came from: `x`'s origins in `c`, or `x` itself, an entity of
    /// the operand that another result kept.
    fn derive<I: Tracked>(
        &mut self,
        x: I,
        to: I,
        c: &EntityChanges<I>,
    ) -> Result<(), BooleanError> {
        let own = [x.origin()];
        let origins = c.origins(x).map_or(own.as_slice(), Origins::as_slice);
        for &o in origins.iter().filter(|&&o| o != Origin::Free) {
            self.draft.derive(to, o).map_err(|_| defect())?;
        }
        Ok(())
    }

    /// Puts the result `done` of an operation on a part of the operand into the body, and says where
    /// its entities went. The ids of a `foreign` one are another body's: all of it is new here.
    fn put(
        &mut self,
        done: Done<NoItems>,
        foreign: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Moved, BooleanError> {
        let Done {
            body: made,
            changes,
            report,
        } = done;
        let size = made.faces().len() + made.edges().len() + made.vertices().len();
        pay(size as u64, budget, stop)?;
        let full = |_| defect();
        let mut to = Moved::default();
        for r in made.regions() {
            let id = r.id();
            let new = if id == RegionId::OUTSIDE || !foreign && self.keeps(id.into()) {
                if let Some(rec) = self.draft.region_mut(id) {
                    *rec = r.record().clone();
                }
                id
            } else {
                self.draft.add_region(r.is_solid()).map_err(full)?
            };
            to.regions.insert(id, new);
        }
        for v in made.vertices() {
            let id = v.id();
            let new = if !foreign && self.keeps(id.into()) {
                if self.draft.vertex(id).map(scx_brep::Vertex::record) != Some(v.record())
                    && let Some(rec) = self.draft.vertex_mut(id)
                {
                    *rec = v.record().clone();
                }
                id
            } else {
                let new = (self.draft.add_vertex(v.record().clone())).map_err(full)?;
                self.derive(id, new, &changes.vertices)?;
                new
            };
            to.vertices.insert(id, new);
        }
        for e in made.edges() {
            let id = e.id();
            let mut g = e.geometry().clone();
            g.ends = g.ends.map(|v| to.vertices.get(&v).copied().unwrap_or(v));
            let new = if !foreign && self.keeps(id.into()) {
                if self.draft.edge(id).map(scx_brep::Edge::geometry) != Some(&g)
                    && let Some(rec) = self.draft.edge_mut(id)
                {
                    *rec = g;
                }
                id
            } else {
                let new = self.draft.add_edge(g).map_err(full)?;
                self.derive(id, new, &changes.edges)?;
                new
            };
            to.edges.insert(id, new);
        }
        let edge = |to: &Moved, e: EdgeId| to.edges.get(&e).copied().unwrap_or(e);
        for s in made.shells() {
            let id = s.id();
            let mut rec = s.record().clone();
            rec.region = (to.regions.get(&rec.region).copied()).unwrap_or(rec.region);
            rec.wires.iter_mut().for_each(|e| *e = edge(&to, *e));
            rec.lone_vertices
                .iter_mut()
                .for_each(|v| *v = to.vertices.get(v).copied().unwrap_or(*v));
            let new = if !foreign && self.keeps(id.into()) {
                if self.draft.shell(id).map(scx_brep::Shell::record) != Some(&rec)
                    && let Some(old) = self.draft.shell_mut(id)
                {
                    *old = rec;
                }
                id
            } else {
                self.draft.add_shell(rec).map_err(full)?
            };
            to.shells.insert(id, new);
        }
        for f in made.faces() {
            stop.check()?;
            let id = f.id();
            let mut rec = f.record().clone();
            rec.sides = (rec.sides).map(|s| to.shells.get(&s).copied().unwrap_or(s));
            for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                u.edge = edge(&to, u.edge);
            }
            let new = if !foreign && self.keeps(id.into()) {
                if self.draft.face(id).map(scx_brep::Face::record) != Some(&rec) {
                    self.draft.edit_face(id, |old| *old = rec);
                }
                id
            } else {
                let new = self.draft.add_face(rec).map_err(full)?;
                self.derive(id, new, &changes.faces)?;
                new
            };
            to.faces.insert(id, new);
        }
        // Where more than two faces meet, their order round the edge is the result's.
        for e in made.edges().filter(|e| e.fins().len() > 2) {
            let fins = (e.fins())
                .map(|f| Fin::new(to.faces.get(&f.face).copied().unwrap_or(f.face), f.sense))
                .collect();
            if let Some(adj) = self.draft.adjacency_mut(edge(&to, e.id())) {
                adj.fins = fins;
            }
        }
        self.draft.carry(&made);
        said(&mut self.merged.faces, &changes.faces, &to);
        said(&mut self.merged.edges, &changes.edges, &to);
        said(&mut self.merged.vertices, &changes.vertices, &to);
        for mut w in report.warnings {
            w.entity = to.entity(w.entity);
            self.report.warnings.push(w);
        }
        for mut r in report.raised {
            r.entity = to.entity(r.entity);
            self.report.raised.push(r);
        }
        Ok(to)
    }

    /// The body, with everything of the faces `asked` that no result put back taken out.
    fn finish(
        mut self,
        asked: &BTreeSet<FaceId>,
        operands: &[&Brep],
        cx: &Cx<'_>,
    ) -> Result<Done<NoItems>, BooleanError> {
        let (mut edges, mut shells) = (BTreeSet::new(), BTreeSet::new());
        for &id in asked {
            let Some(f) = self.body.face(id) else {
                continue;
            };
            edges.extend(f.uses().map(|u| u.record().edge));
            shells.extend(f.record().sides);
            if !self.placed.contains(&id.into()) {
                self.draft.remove_face(id);
            }
        }
        // an edge a result kept may end elsewhere now
        let ends = (edges.iter().filter_map(|&e| self.body.edge(e)))
            .flat_map(|e| e.geometry().ends)
            .collect();
        // a shell a result kept may bound another region now, as one that was put elsewhere does
        let had = (shells.iter()).filter_map(|&s| Some(self.body.shell(s)?.record().region));
        self.left.extend(had);
        drop_unused(&mut self.draft, edges, ends, shells);
        let used: BTreeSet<RegionId> = (self.draft.shells().map(|s| s.record().region)).collect();
        for r in self.left {
            if r != RegionId::OUTSIDE && !used.contains(&r) {
                self.draft.remove_region(r);
            }
        }
        let (body, mut changes) = self.draft.finish(cx.doc).map_err(|_| defect())?;
        settle(&mut changes.faces, self.merged.faces, |f| {
            body.face(f).is_some()
        });
        settle(&mut changes.edges, self.merged.edges, |e| {
            body.edge(e).is_some()
        });
        settle(&mut changes.vertices, self.merged.vertices, |v| {
            body.vertex(v).is_some()
        });
        // the splits found again with what the merges took in
        let changes = changes.then(Changes::default(), &body, |k| k);
        Ok(Done::new(body, changes, self.report).say_pinched(operands))
    }
}

/// Adds what `of` says of merges and coincidences to `all`, under the ids `to` gives.
fn said<I: Tracked>(all: &mut EntityChanges<I>, of: &EntityChanges<I>, to: &Moved) {
    let at = |x: I| I::of(to.entity(x.into())).unwrap_or(x);
    for m in &of.merged {
        let mut m = m.clone();
        m.survivor = at(m.survivor);
        all.merged.push(m);
    }
    for c in &of.coincident {
        let mut c = *c;
        c.onto = at(c.onto);
        all.coincident.push(c);
    }
}

/// Writes the merges and coincidences `of` into the finished edit's changes `c`.
fn settle<I: Tracked>(c: &mut EntityChanges<I>, of: EntityChanges<I>, live: impl Fn(I) -> bool) {
    let mut gone: BTreeSet<I> = BTreeSet::new();
    for mut m in of.merged {
        // one result may have taken in what another kept
        m.absorbed.retain(|&x| !live(x));
        if let Ok(at) = c.created.binary_search_by(|(x, _)| x.cmp(&m.survivor)) {
            // a survivor that stands here under a new id: what it took in are its origins
            if let Some((_, origins)) = c.created.get_mut(at) {
                let all = (origins.iter().copied())
                    .chain(m.absorbed.iter().map(|x| x.origin()))
                    .chain(m.taken);
                *origins = Origins::new(all.collect());
            }
        } else if live(m.survivor) && !(m.absorbed.is_empty() && m.taken.is_empty()) {
            m.absorbed.retain(|&x| gone.insert(x));
            c.merged.push(m);
        }
    }
    c.merged.sort();
    c.removed.retain(|x| !gone.contains(x));
    c.coincident
        .extend(of.coincident.into_iter().filter(|x| live(x.onto)));
    c.coincident.sort();
    c.coincident.dedup();
}

/// The steps of one operation, each on what the ones before left of its budget.
struct Steps<'b> {
    limit: u64,
    budget: &'b mut Budget,
}

impl Steps<'_> {
    /// `a` and `b` combined by `op` the one way.
    fn one(
        &mut self,
        a: &Brep,
        b: &Brep,
        op: BooleanOp,
        across: MergeFaces,
        cx: &mut Cx<'_>,
    ) -> Result<Done<NoItems>, Failed> {
        let limit = self.limit;
        let settings = (cx.settings).with_budget(limit.saturating_sub(self.budget.used()));
        let mut step = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
        let done = one_way(a, b, op, across, &Incidences::NONE, &mut step)
            .map_err(|f| f.of_limit(limit))?;
        self.budget
            .charge(done.report.work)
            .map_err(|_| steps(BooleanError::Exhausted { limit }))?;
        Ok(done)
    }
}

/// `error` of a step between bodies the caller doesn't have.
fn steps(error: BooleanError) -> Failed {
    Failed {
        error,
        entities: Vec::new(),
    }
}

/// `first` and then `next`, a step on its result.
fn then(first: Done<NoItems>, next: Done<NoItems>) -> Done<NoItems> {
    let changes = first.changes.then(next.changes, &next.body, |k| k);
    let mut report = first.report;
    report.warnings.extend(next.report.warnings);
    report.raised.extend(next.report.raised);
    Done::new(next.body, changes, report)
}

/// The Boolean `op` of `a` and `b`, one of them or both with pieces that touch; `None` where that isn't
/// taken (module docs). `spent` is what [`look`] spent.
///
/// perf: a cut and an intersection are one Boolean for each group of `a` with each of `b`. A union is
/// one for each near piece of `a` with each of `b` whose box it meets, one for each wall asked about,
/// and one for each group of what joins.
///
/// # Errors
///
/// Any error of a step, and [`BooleanUnsupported::TouchingPieces`].
pub(crate) fn apart(
    [a, b]: [&Brep; 2],
    found: [Option<&Apart>; 2],
    op: BooleanOp,
    across: MergeFaces,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Option<Result<Done<NoItems>, Failed>> {
    let taken = if op == BooleanOp::Union {
        ![a, b].into_iter().any(has_sheet)
    } else {
        let whole = |x: Option<&Apart>, body: &Brep| x.is_none_or(|x| x.hollows_whole(body));
        whole(found[0], a) && whole(found[1], b)
    };
    if !taken || [a, b].into_iter().any(crate::wires::has_wires) {
        return None;
    }
    let limit = cx.settings.budget;
    Some(cx.own_budget(|budget, cx| {
        (budget.charge(spent)).map_err(|_| steps(BooleanError::Exhausted { limit }))?;
        let mut steps = Steps { limit, budget };
        let mut done = if op == BooleanOp::Union {
            union([a, b], found, across, &mut steps, cx)
        } else {
            by_groups(a, b, found, op, across, &mut steps, cx)
        }?;
        done.report.work = steps.budget.used();
        Ok(done)
    }))
}

/// Whether `body` has a face with no solid on either side.
fn has_sheet(body: &Brep) -> bool {
    body.faces().any(|f| bare(body, f))
}

/// The bodies of `body`'s groups, or `body` alone where it is not taken apart. What `body` records as
/// left out goes with the first, where `carries`, and with none else: a result lists it once.
fn bodies<'a>(
    body: &'a Brep,
    found: Option<&Apart>,
    carries: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Cow<'a, Brep>>, BooleanError> {
    let Some(found) = found.filter(|f| f.touches()) else {
        if carries || body.removed().is_empty() {
            return Ok(vec![Cow::Borrowed(body)]);
        }
        let all = body.faces().map(scx_brep::Face::id).collect();
        return Ok(vec![Cow::Owned(part(body, &all, false, budget, cx)?)]);
    };
    (found.groups().iter().enumerate())
        .map(|(i, faces)| part(body, faces, carries && i == 0, budget, cx).map(Cow::Owned))
        .collect()
}

/// A cut or an intersection, group by group.
fn by_groups(
    a: &Brep,
    b: &Brep,
    found: [Option<&Apart>; 2],
    op: BooleanOp,
    across: MergeFaces,
    steps: &mut Steps,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, Failed> {
    // the edit the results are put into has what `a` records
    let of_a = bodies(a, found[0], false, steps.budget, cx).map_err(self::steps)?;
    let mut of_b = bodies(b, found[1], true, steps.budget, cx).map_err(self::steps)?;
    let mut all = Joined::new(a);
    for (i, x) in of_a.iter().enumerate() {
        if i == 1 && !b.removed().is_empty() {
            of_b = bodies(b, found[1], false, steps.budget, cx).map_err(self::steps)?;
        }
        if op == BooleanOp::Intersect {
            for y in &of_b {
                let done = steps.one(x, y, op, across, cx)?;
                (all.put(done, false, steps.budget, cx.stop)).map_err(self::steps)?;
            }
            continue;
        }
        let mut made: Option<Done<NoItems>> = None;
        for y in &of_b {
            let next = match &made {
                None => steps.one(x, y, op, across, cx)?,
                // the first operand of a later step is the step's before, not the caller's
                Some(m) => {
                    (steps.one(&m.body, y, op, across, cx)).map_err(|f| self::steps(f.error))?
                }
            };
            made = Some(match made {
                None => next,
                Some(m) => then(m, next),
            });
        }
        let done = made.ok_or_else(|| self::steps(defect()))?;
        (all.put(done, false, steps.budget, cx.stop)).map_err(self::steps)?;
    }
    let asked: BTreeSet<FaceId> = a.faces().map(scx_brep::Face::id).collect();
    pay(asked.len() as u64, steps.budget, cx.stop).map_err(self::steps)?;
    all.finish(&asked, &[a, b], cx).map_err(self::steps)
}

/// A body a union is asked of: one near piece of an operand, or all its others together.
struct Node<'a> {
    first: bool,
    /// The piece, where it is one of several; `None` for the others together.
    piece: Option<usize>,
    /// Its group among the operand's pieces.
    group: usize,
    faces: BTreeSet<FaceId>,
    body: Cow<'a, Brep>,
    /// Whether the other operand's box meets it.
    near: bool,
    /// Whether what the second operand records as left out goes with it.
    carries: bool,
}

/// The nodes of one operand: each near piece by itself, and then the others.
fn nodes<'a>(
    body: &'a Brep,
    found: Option<&Apart>,
    first: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Node<'a>>, BooleanError> {
    let Some(found) = found else {
        pay(body.faces().len() as u64, budget, cx.stop)?;
        return Ok(vec![Node {
            first,
            piece: None,
            group: 0,
            faces: body.faces().map(scx_brep::Face::id).collect(),
            body: Cow::Borrowed(body),
            near: true,
            carries: !first,
        }]);
    };
    pay(body.faces().len() as u64, budget, cx.stop)?;
    let far: BTreeSet<FaceId> = (found.pieces.iter().enumerate())
        .filter(|(i, _)| !found.near.contains(i))
        .flat_map(|(_, faces)| faces.iter().copied())
        .collect();
    let lists = (found.near.iter())
        .filter_map(|&i| Some((Some(i), *found.group.get(i)?, found.pieces.get(i)?.clone())))
        .chain((!far.is_empty()).then_some((None, 0, far)));
    let mut out = Vec::with_capacity(found.near.len() + 1);
    for (piece, group, faces) in lists {
        let carries = !first && out.is_empty();
        let made = alone(body, &faces, carries, budget, cx)?.ok_or_else(defect)?;
        out.push(Node {
            first,
            piece,
            group,
            faces,
            body: Cow::Owned(made),
            near: piece.is_some(),
            carries,
        });
    }
    Ok(out)
}

fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

/// Which nodes a union makes one: the set of each, and the unions already made of two.
struct Joins {
    parent: Vec<usize>,
    held: BTreeMap<[usize; 2], Done<NoItems>>,
}

/// Which of `all` become one (module docs). Each pair is asked by itself and the places that are only
/// shared are judged together, so the answer doesn't depend on the order of the pieces.
fn joins(
    all: &[Node<'_>],
    found: [Option<&Apart>; 2],
    across: MergeFaces,
    steps: &mut Steps<'_>,
    cx: &mut Cx<'_>,
) -> Result<Joins, Failed> {
    let coin = cx.doc.resolution().zone().mm();
    let boxes: Vec<Option<Extent3d>> = all.iter().map(|n| n.body.bounding_box()).collect();
    let meet = |i: usize, j: usize| match (boxes.get(i), boxes.get(j)) {
        (Some(Some(p)), Some(Some(q))) => !p.are_disjoint(q, coin),
        _ => true,
    };
    let mut parent: Vec<usize> = (0..all.len()).collect();
    let mut held = BTreeMap::new();
    // those that only share an edge or a vertex in their union
    let mut slight: Vec<[usize; 2]> = Vec::new();
    for (i, x) in all.iter().enumerate().filter(|(_, n)| n.first && n.near) {
        for (j, y) in all.iter().enumerate().filter(|(_, n)| !n.first) {
            pay(1, steps.budget, cx.stop).map_err(self::steps)?;
            if !y.near || !meet(i, j) {
                continue;
            }
            let done = steps.one(&x.body, &y.body, BooleanOp::Union, across, cx)?;
            if solids(&done.body) < solids(&x.body) + solids(&y.body) {
                union_find::join(&mut parent, i, j);
            } else if pieces(&done.body, steps.budget, cx.stop)
                .map_err(self::steps)?
                .is_none()
            {
                slight.push([i, j]);
            } else {
                continue;
            }
            held.insert([i, j], done);
        }
    }
    if slight.is_empty() {
        return Ok(Joins { parent, held });
    }
    // Would the shared places take away a wall between two pieces of one operand that nothing else
    // joins?
    let mut with = parent.clone();
    for &[i, j] in &slight {
        union_find::join(&mut with, i, j);
    }
    let at: BTreeMap<(bool, usize), usize> = (all.iter().enumerate())
        .filter_map(|(k, n)| Some(((n.first, n.piece?), k)))
        .collect();
    let mut walls: BTreeSet<usize> = BTreeSet::new();
    for (first, found) in [(true, found[0]), (false, found[1])] {
        for pair in found.into_iter().flat_map(|f| f.touching.keys()) {
            pay(1, steps.budget, cx.stop).map_err(self::steps)?;
            let [Some(&m), Some(&n)] = pair.map(|p| at.get(&(first, p))) else {
                continue;
            };
            let root = union_find::root(&mut with, m);
            if root != union_find::root(&mut with, n)
                || union_find::root(&mut parent, m) == union_find::root(&mut parent, n)
                || walls.contains(&root)
            {
                continue;
            }
            let [Some(x), Some(y)] = [m, n].map(|k| all.get(k)) else {
                return Err(self::steps(defect()));
            };
            let both = (steps.one(&x.body, &y.body, BooleanOp::Union, across, cx))
                .map_err(|f| self::steps(f.error))?;
            if solids(&both.body) < solids(&x.body) + solids(&y.body) {
                walls.insert(root);
            }
        }
    }
    for [i, j] in slight {
        if !walls.contains(&union_find::root(&mut with, i)) {
            union_find::join(&mut parent, i, j);
        }
    }
    Ok(Joins { parent, held })
}

/// The union: the nodes that join, one body for each set of them; the others as they are.
fn union(
    [a, b]: [&Brep; 2],
    found: [Option<&Apart>; 2],
    across: MergeFaces,
    steps: &mut Steps<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, Failed> {
    let mut all_nodes = nodes(a, found[0], true, steps.budget, cx).map_err(self::steps)?;
    all_nodes.extend(nodes(b, found[1], false, steps.budget, cx).map_err(self::steps)?);
    let Joins {
        mut parent,
        mut held,
    } = joins(&all_nodes, found, across, steps, cx)?;
    let mut sets: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in 0..all_nodes.len() {
        sets.entry(union_find::root(&mut parent, i))
            .or_default()
            .push(i);
    }
    let mut all = Joined::new(a);
    let mut asked: BTreeSet<FaceId> = BTreeSet::new();
    let mut standing: Vec<Standing<'_>> = Vec::new();
    for set in sets.into_values() {
        let of: Vec<&Node<'_>> = set.iter().filter_map(|&i| all_nodes.get(i)).collect();
        if let [one] = of.as_slice() {
            let to = if one.first {
                None
            } else {
                let made = copied(&one.body);
                Some(
                    all.put(made, true, steps.budget, cx.stop)
                        .map_err(self::steps)?,
                )
            };
            standing.push(Standing {
                body: Cow::Borrowed(&*one.body),
                to,
            });
            continue;
        }
        for n in of.iter().filter(|n| n.first) {
            asked.extend(&n.faces);
        }
        let ready = match set.as_slice() {
            &[i, j] => held.remove(&[i, j]),
            _ => None,
        };
        let made = match ready {
            Some(made) => made,
            None => joined([a, b], &of, across, steps, cx)?,
        };
        let body = Cow::Owned(made.body.clone());
        let to = all
            .put(made, false, steps.budget, cx.stop)
            .map_err(self::steps)?;
        standing.push(Standing { body, to: Some(to) });
    }
    if !place(&standing, &mut all, steps.budget, cx.stop).map_err(self::steps)? {
        let named = (found.into_iter().flatten()).find_map(|f| f.refusal(None));
        return Err(self::steps(named.unwrap_or_else(defect)));
    }
    pay(a.faces().len() as u64, steps.budget, cx.stop).map_err(self::steps)?;
    all.finish(&asked, &[a, b], cx).map_err(self::steps)
}

/// The nodes `set` made one: those of each group of each operand in one body, one after the other.
fn joined(
    [a, b]: [&Brep; 2],
    set: &[&Node<'_>],
    across: MergeFaces,
    steps: &mut Steps<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, Failed> {
    // (of the second operand, group), so that the first is one of the first operand's
    let mut groups: BTreeMap<(bool, usize), (BTreeSet<FaceId>, bool)> = BTreeMap::new();
    for n in set {
        let (faces, carries) = groups.entry((!n.first, n.group)).or_default();
        faces.extend(&n.faces);
        *carries |= n.carries;
    }
    let (mut of_a, mut of_b) = (Vec::new(), Vec::new());
    for ((second, _), (faces, carries)) in groups {
        let body = alone(
            if second { b } else { a },
            &faces,
            carries,
            steps.budget,
            cx,
        )
        .and_then(|made| made.ok_or_else(defect))
        .map_err(self::steps)?;
        if second { &mut of_b } else { &mut of_a }.push(body);
    }
    let mut of_a = of_a.into_iter();
    // the second operand's first: each of them stands on one of the first's, maybe of a later group
    let base = of_a.next().ok_or_else(|| self::steps(defect()))?;
    let mut made: Option<Done<NoItems>> = None;
    for (tool, own) in
        (of_b.iter().map(|t| (Cow::Borrowed(t), false))).chain(of_a.map(|t| (Cow::Owned(t), true)))
    {
        made = Some(match made {
            None => steps.one(&base, &tool, BooleanOp::Union, across, cx)?,
            Some(m) => {
                let mut next = (steps.one(&m.body, &tool, BooleanOp::Union, across, cx))
                    .map_err(|f| self::steps(f.error))?;
                if own {
                    let one = Operand::from_raw(1);
                    next.changes = crate::rejoin::own(next.changes, one, &BTreeMap::new(), true);
                }
                then(m, next)
            }
        });
    }
    let mut made = made.ok_or_else(|| self::steps(defect()))?;
    made.changes = crate::rejoin::settled(made.changes, &made.body);
    Ok(made)
}

/// `body`, a part of the second operand, as a result of its own.
fn copied(body: &Brep) -> Done<NoItems> {
    let mut changes = Changes::default();
    let one = Operand::from_raw(1);
    let from = |x: Entity| Origins::new(vec![Origin::Operand(one, x)]);
    changes.faces.created = body
        .faces()
        .map(|f| (f.id(), from(f.id().into())))
        .collect();
    changes.edges.created = body
        .edges()
        .map(|e| (e.id(), from(e.id().into())))
        .collect();
    changes.vertices.created = (body.vertices())
        .map(|v| (v.id(), from(v.id().into())))
        .collect();
    Done::new(body.clone(), changes, Report::empty(0))
}

/// A body that stands in a union's result, and where its entities went, `None` for one that stays as
/// the first operand has it.
struct Standing<'n> {
    body: Cow<'n, Brep>,
    to: Option<Moved>,
}

/// Puts each piece of each of `standing` into the space it stands in: the innermost hollow of another
/// of them that holds it, else the outside. `false` where that isn't told for one. A piece in a hollow
/// of its own body is there already.
fn place(
    standing: &[Standing<'_>],
    all: &mut Joined<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let coin = all.body.resolution().zone().mm();
    let mut hollows: Vec<(usize, RegionId, Extent3d)> = Vec::new();
    for (k, s) in standing.iter().enumerate() {
        pay(s.body.faces().len() as u64, budget, stop)?;
        let mut of: BTreeMap<RegionId, Extent3d> = BTreeMap::new();
        for f in s.body.faces() {
            for side in f.record().sides {
                let Some(r) = s.body.shell(side).map(scx_brep::Shell::region) else {
                    continue;
                };
                if !r.is_solid()
                    && !r.is_outside()
                    && let Some(b) = f.bounding_box()
                {
                    of.entry(r.id())
                        .and_modify(|o| *o = o.union(b))
                        .or_insert(b);
                }
            }
        }
        hollows.extend(of.into_iter().map(|(r, b)| (k, r, b)));
    }
    if hollows.is_empty() {
        return Ok(true);
    }
    for (k, s) in standing.iter().enumerate() {
        let list = pieces(&s.body, budget, stop)?
            .unwrap_or_else(|| vec![s.body.faces().map(scx_brep::Face::id).collect()]);
        for piece in &list {
            pay((piece.len() + hollows.len()) as u64, budget, stop)?;
            let mut shells: BTreeSet<ShellId> = BTreeSet::new();
            let mut whole: Option<Extent3d> = None;
            for f in piece.iter().filter_map(|&f| s.body.face(f)) {
                let open = |x: &ShellId| s.body.shell(*x).is_some_and(|x| x.region().is_outside());
                shells.extend(f.record().sides.into_iter().filter(open));
                if let Some(b) = f.bounding_box() {
                    whole = Some(whole.map_or(b, |w| w.union(b)));
                }
            }
            let Some(whole) = whole.filter(|_| !shells.is_empty()) else {
                continue;
            };
            // the hollows that hold it, at most one of each body
            let mut holds: Vec<(usize, RegionId, Extent3d)> = Vec::new();
            let mut told: BTreeMap<usize, RegionId> = BTreeMap::new();
            for &(h, r, b) in hollows.iter().filter(|x| x.0 != k) {
                if !whole.is_contained_by(&b, coin) {
                    continue;
                }
                let space = if let Some(&space) = told.get(&h) {
                    space
                } else {
                    let Some(other) = standing.get(h) else {
                        return Ok(false);
                    };
                    let Some(space) = space_of(&s.body, piece, &other.body, budget, stop)? else {
                        return Ok(false);
                    };
                    told.insert(h, space);
                    space
                };
                if space == r {
                    holds.push((h, r, b));
                }
            }
            // of two hollows that hold one piece, one lies in the other
            let inner = (holds.iter())
                .find(|x| holds.iter().all(|y| x.2.is_contained_by(&y.2, 0.0)))
                .copied();
            let home = match inner {
                Some((h, r, _)) => (standing.get(h).and_then(|s| s.to.as_ref()))
                    .and_then(|to| to.regions.get(&r).copied())
                    .unwrap_or(r),
                None if holds.is_empty() => RegionId::OUTSIDE,
                None => return Ok(false),
            };
            for x in shells {
                let x = (s.to.as_ref())
                    .and_then(|to| to.shells.get(&x).copied())
                    .unwrap_or(x);
                let was = all.draft.shell(x).map(|s| s.record().region);
                if was != Some(home)
                    && let Some(rec) = all.draft.shell_mut(x)
                {
                    all.left.insert(core::mem::replace(&mut rec.region, home));
                }
            }
        }
    }
    Ok(true)
}

/// The space of `other` that the piece `faces` of `body` stands in, read at the first place of it that
/// is off `other`'s faces: a corner, the middle of an edge or a point inside a face. `None` where none
/// tells. The two touch at most, so one place speaks for the whole piece.
fn space_of(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    other: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RegionId>, BooleanError> {
    let at = |p: Point3, budget: &mut Budget| {
        pay(1, budget, stop)?;
        match classify_point(other, p, budget, stop).map_err(query) {
            Ok(PointClass::In(r)) => Ok(Some(r)),
            Err(e @ (BooleanError::Exhausted { .. } | BooleanError::Cancelled)) => Err(e),
            // on a face, or not told
            _ => Ok(None),
        }
    };
    let (mut ends, mut edges) = (BTreeSet::new(), BTreeSet::new());
    for f in faces.iter().filter_map(|&f| body.face(f)) {
        for u in f.uses() {
            pay(1, budget, stop)?;
            edges.insert(u.record().edge);
        }
    }
    for e in edges.iter().filter_map(|&e| body.edge(e)) {
        for v in e.geometry().ends {
            if ends.insert(v)
                && let Some(v) = body.vertex(v)
                && let Some(r) = at(v.point(), budget)?
            {
                return Ok(Some(r));
            }
        }
    }
    for e in edges.iter().filter_map(|&e| body.edge(e)) {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let p = curve.point(interval.mid());
        if let Some(r) = at(p, budget)? {
            return Ok(Some(r));
        }
    }
    for f in faces.iter().filter_map(|&f| body.face(f)) {
        if let Some(p) = f.inner_point_by(|n| pay(n, budget, stop))?
            && let Some(r) = at(p, budget)?
        {
            return Ok(Some(r));
        }
    }
    Ok(None)
}

/// Where a result's regions went, and what was said beside it.
pub(crate) type Told<T> = (BTreeMap<RegionId, RegionId>, T);

/// Each group of `body` by itself under `f`, put into one body, and what `f` says beside each
/// result: for an operation that edits one operand, as a split.
///
/// # Errors
///
/// `f`'s.
pub(crate) fn each<T>(
    body: &Brep,
    found: &Apart,
    spent: u64,
    cx: &mut Cx<'_>,
    mut f: impl FnMut(&Brep, &mut Cx<'_>) -> Result<(Done<NoItems>, T), BooleanError>,
) -> Result<(Done<NoItems>, Vec<Told<T>>), BooleanError> {
    let limit = cx.settings.budget;
    cx.own_budget(|budget, cx| {
        budget.charge(spent)?;
        let mut all = Joined::new(body);
        let mut told = Vec::new();
        for x in bodies(body, Some(found), false, budget, cx)? {
            let settings = cx.settings.with_budget(limit.saturating_sub(budget.used()));
            let mut step = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
            let (done, tells) = f(&x, &mut step).map_err(|e| match e {
                BooleanError::Exhausted { .. } => BooleanError::Exhausted { limit },
                other => other,
            })?;
            budget.charge(done.report.work)?;
            told.push((all.put(done, false, budget, cx.stop)?.regions, tells));
        }
        let asked = body.faces().map(scx_brep::Face::id).collect();
        pay(body.faces().len() as u64, budget, cx.stop)?;
        let mut done = all.finish(&asked, &[body], cx)?;
        done.report.work = budget.used();
        Ok((done, told))
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// An internal error is given as the pieces' only where two touch for certain, and stays readable
    /// there; any other error is itself.
    #[test]
    fn a_fault_keeps_its_cause() {
        let faces = [1, 2].map(FaceId::from_raw);
        let found = |certain| Apart {
            operand: Operand::from_raw(1),
            pieces: faces.map(|f| BTreeSet::from([f])).to_vec(),
            near: BTreeSet::from([0, 1]),
            touching: BTreeMap::from([([0, 1], certain)]),
            group: vec![0, 1],
        };
        let fault = BooleanError::Defect(BooleanDefect::Build);
        assert_eq!(found(false).named(fault), fault);
        let BooleanError::Unsupported(BooleanUnsupported::TouchingPieces {
            operand,
            faces: named,
            cause,
        }) = found(true).named(fault)
        else {
            unreachable!("not the pieces' refusal");
        };
        assert_eq!((operand.raw(), named), (1, faces));
        assert_eq!(cause, Some(BooleanDefect::Build));
        let stopped = BooleanError::Cancelled;
        assert_eq!(found(true).named(stopped), stopped);
    }
}
