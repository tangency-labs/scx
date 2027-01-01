// Written for solidcorex. Apache-2.0.
//! The single-body operations (74 §4.3 step 7, ST5): [`open_edges`], [`gather`] and
//! [`sew`].
//!
//! [`sew`] stitches a body's own open edges by [`stitch`](crate::stitch)'s rules. It cuts
//! the body into *pieces*, the connected sets of faces that already share edges (an edge
//! with two or more fins joins its faces), and stitches the pieces as sheets. Piece 0 keeps
//! the body's ids (it is edited in place, so what it keeps keeps its id); every other piece
//! numbers its entities densely, in the order of the body's ids, and the result's lineage
//! and report are mapped back through it, so operand `i` names the body's own entities, the
//! faces of `pieces[i]`. A piece so costs its own size, not the body's. The edges the body already shares, the edges of
//! three or more faces it came with among them, stay as they are: only open edges are
//! proved, joined or cut.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{
    Brep, Changes, Draft, Drafting, EdgeId, EdgeShape, Entity, EntityKind, Face, FaceId, Fin,
    Operand, Origin, Origins, RegionId, ShellId, ShellRecord, VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;

use crate::error::{StitchDefect, StitchError, StitchUnsupported, too_large};
use crate::report::{NoItems, OneSided, StitchReport, Stitched, Want, Wanted};
use crate::stitch::{EdgeNames, gathered, same_document, stitched};

/// Work charged per entity read or copied.
const UNIT: u64 = 1;

/// The body's open edges: the curve edges used by exactly one face use, in id order.
///
/// An edge a face uses twice (a seam) and an edge of two or more fins are not open; a
/// collapsed edge (a pole) is not an edge to join. This is the set a [`sew`] works on, and
/// [`Want::Solid`] refuses a body that has any left.
#[must_use]
pub fn open_edges(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| e.fins().len() == 1 && matches!(e.shape(), EdgeShape::Curve { .. }))
        .map(scx_brep::Edge::id)
        .collect()
}

/// The bodies gathered into one, unsewn: body 0 edited in place, every other body copied in
/// beside it, so that nothing is identified or joined (use [`stitch`](crate::stitch) to
/// gather and join, or [`sew`] on the result).
///
/// Body `i` is operand `i` of the result's lineage, as for [`stitch`](crate::stitch): body
/// 0's entities keep their ids, and every entity copied from another is derived from its
/// operand's. Regions and shells are copied whole, so solids stay solids. A body given
/// twice is gathered twice, which gives the result two coincident copies. Nothing checks
/// that the bodies' solids keep clear of each other: that is the check's.
///
/// # Errors
///
/// [`StitchRefusal::OtherDocument`](crate::StitchRefusal::OtherDocument) for a body
/// finished under another resolution than `cx.doc`'s; [`StitchUnsupported::TooLarge`] past
/// the ids; [`StitchError::Exhausted`] and [`StitchError::Cancelled`] from `cx`; and
/// [`StitchError::Defect`] for the method's own failure. No bodies give an empty body.
pub fn gather(bodies: &[&Brep], cx: &mut Cx<'_>) -> Result<Done<NoItems>, StitchError> {
    gathered(bodies, cx)
}

/// A sewn body: the stitch of the pieces a body was cut into.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Sewn {
    /// The sewn body and its [`Changes`](scx_brep::Changes). Piece `i` is operand `i`;
    /// its lineage names the input body's entities (the pieces after the first are numbered
    /// densely and mapped back, see the module).
    pub done: Done<NoItems>,
    /// What the stitch joined, cut and left.
    pub report: StitchReport,
    /// The input body's faces in each piece, by lowest face id; piece `i` is operand `i`.
    /// One piece holding every face when the body had no open edge (nothing is cut then).
    pub pieces: Vec<Vec<FaceId>>,
    /// The result's open edges, in id order ([`open_edges`] of the result).
    pub open: Vec<EdgeId>,
    /// Each curve edge of the result the stitch cut or joined, and the input body's edge it
    /// is (a piece of): a joined edge names the input edge it kept.
    pub inputs: BTreeMap<EdgeId, EdgeId>,
}

impl Outcome for Sewn {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// A body's open edges stitched, by [`stitch`](crate::stitch)'s rules (74 §4.3 step 7).
///
/// The body is cut into pieces (see the [module](self)): the connected sets of faces that
/// share edges already. The pieces are stitched as sheets, so vertices of different
/// pieces within coincidence are one vertex, and open edges of different pieces with the
/// same ends within coincidence of each other (certified) are one edge. Whatever the
/// stitch proves not joined is [`Sewn::open`], never guessed. A body with no open edge is
/// returned as it is (one piece, empty changes), unless `want` is [`Want::Solid`] and the
/// body is a sheet to orient.
///
/// # Errors
///
/// - [`StitchError`] as [`stitch`](crate::stitch) gives for its pieces: a piece's own
///   vertices within coincidence of each other are one vertex and its own coincident open
///   edges one seam (the own pass), a short open edge between two squeezed away, but two
///   joined by a short edge it does not squeeze are
///   [`StitchRefusal::VerticesWithinCoincidence`](crate::StitchRefusal::VerticesWithinCoincidence),
///   naming the piece as the operand; an open edge left for `want` [`Want::Solid`] is
///   [`StitchRefusal::NotSolid`](crate::StitchRefusal::NotSolid).
/// - [`StitchUnsupported::Loose`] for a body with a wire edge or a lone vertex: a piece
///   holds faces only, and sewing would lose them.
pub fn sew(body: &Brep, want: impl Into<Wanted>, cx: &mut Cx<'_>) -> Result<Sewn, StitchError> {
    sewn(body, want.into(), None, cx)
}

/// [`sew`] within `gap`: open edges and their vertices reach at least `gap`, so ends and
/// open edges of different pieces that far apart are one (RP5's sew, 75 §7).
///
/// Vertices identified are raised, `Measured`, to the farthest end the merge moves, as in
/// [`stitch`](crate::stitch). Of a joined pair the curve kept is the stitch's (the smaller
/// reach, then the lower midpoint); its uses on the faces of the piece dropped are written
/// as at coincidence, exactly where the curve lies on the face, otherwise as the curve's
/// projection with the certified gap as the use's bound (`Certified`,
/// [`Claim::PcurveOnSurface`](scx_num::cert::Claim::PcurveOnSurface), through
/// [`Draft::write_pcurves_projecting`](scx_brep::Draft::write_pcurves_projecting)). The
/// kept edge's accuracy is then raised, `Measured`, to the largest such gap where that is
/// beyond its reach, and is in the report's raises. Nothing else changes: the body's
/// resolution, its other edges and their accuracies. Whatever is not within `gap` stays
/// open ([`Sewn::open`]).
///
/// # Errors
///
/// As [`sew`]; [`EdgePending::Fit`](crate::EdgePending::Fit) for a joined pair whose kept
/// curve has no projection onto a dropped face the pcurve writer can give. Two vertices of one
/// piece within `gap` of each other are
/// [`StitchRefusal::VerticesWithinCoincidence`](crate::StitchRefusal::VerticesWithinCoincidence).
/// `gap` must be finite and above zero; otherwise the result is [`sew`]'s.
pub fn sew_within(
    body: &Brep,
    gap: Length,
    want: impl Into<Wanted>,
    cx: &mut Cx<'_>,
) -> Result<Sewn, StitchError> {
    let g = gap.mm();
    sewn(
        body,
        want.into(),
        (g.is_finite() && g > 0.0).then_some(g),
        cx,
    )
}

fn sewn(body: &Brep, want: Wanted, gap: Option<f64>, cx: &mut Cx<'_>) -> Result<Sewn, StitchError> {
    same_document(&[body], cx)?;
    for shell in body.shells() {
        let rec = shell.record();
        if let Some(&w) = rec.wires.first() {
            return Err(StitchError::Unsupported(StitchUnsupported::Loose {
                at: Entity::Edge(w),
            }));
        }
        if let Some(&v) = rec.lone_vertices.first() {
            return Err(StitchError::Unsupported(StitchUnsupported::Loose {
                at: Entity::Vertex(v),
            }));
        }
    }
    let mut budget = cx.budget();
    let open = open_edges(body);
    let solid = body.regions().any(scx_brep::Region::is_solid);
    let looks = want.one_sided == OneSided::Sew && want.want != Want::Solid;
    if open.is_empty() && (want.want == Want::Sheets || solid) && !looks {
        let (sewn, changes) = body
            .edit()
            .finish(cx.doc)
            .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))?;
        let faces: Vec<FaceId> = sewn.faces().map(Face::id).collect();
        return Ok(Sewn {
            done: Done::new(sewn, changes, Report::empty(budget.used())),
            report: StitchReport::default(),
            pieces: if faces.is_empty() {
                Vec::new()
            } else {
                vec![faces]
            },
            open,
            inputs: BTreeMap::new(),
        });
    }
    let pieces = pieces(body, &mut budget, cx.stop)?;
    let mut sheets = Vec::with_capacity(pieces.len());
    let mut held = Vec::with_capacity(pieces.len());
    for (k, faces) in pieces.iter().enumerate() {
        budget.charge(UNIT)?;
        let (sheet, ids) = piece(body, faces, !solid, k == 0, &mut |_| Ok(()), cx).map_err(
            |e| match u32::try_from(k) {
                Ok(k) => e.of_sheet(Operand::from_raw(k)),
                Err(_) => StitchError::Unsupported(StitchUnsupported::TooLarge),
            },
        )?;
        sheets.push(sheet);
        held.push(ids);
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    // A refusal names the pieces' entities too.
    let (mut stitched, mut names) =
        stitched(&refs, want, gap, cx).map_err(|e| e.named(&|op, x| (op, named(&held, op, x))))?;
    drop(refs);
    drop(sheets);
    named_back(&mut stitched, &mut names, &held);
    let open = open_edges(&stitched.done.body);
    let inputs = names
        .into_iter()
        .filter(|(e, _)| stitched.done.body.edge(*e).is_some())
        .map(|(e, (_, input))| (e, input))
        .collect();
    Ok(Sewn {
        done: stitched.done,
        report: stitched.report,
        pieces,
        open,
        inputs,
    })
}

/// The body's faces in connected sets: two faces are connected when an edge with two or
/// more fins has both. Each set in id order, the sets by their lowest face.
fn pieces(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Vec<Vec<FaceId>>, StitchError> {
    let mut parent: Vec<usize> = (0..body.face_slots()).collect();
    for e in body.edges() {
        budget.charge(UNIT)?;
        let mut fins = e.fins();
        let Some(first) = fins.next() else { continue };
        for fin in fins {
            union_find::join(&mut parent, first.face.index(), fin.face.index());
        }
    }
    stop.check()?;
    let mut sets: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
    for f in body.faces() {
        sets.entry(union_find::root(&mut parent, f.id().index()))
            .or_default()
            .push(f.id());
    }
    Ok(sets.into_values().collect())
}

/// What a caller of [`piece`] does with each of its new faces, as paying for the first read of it.
pub(crate) type Read<'a> = dyn FnMut(Face<'_, Drafting<'_>>) -> Result<(), StitchError> + 'a;

/// The body's ids of a densely numbered piece: entry `i` of each list is the body's id of the
/// piece's entity `i` (region 0 is the outside in both).
#[derive(Default)]
pub(crate) struct Held {
    regions: Vec<RegionId>,
    shells: Vec<ShellId>,
    faces: Vec<FaceId>,
    edges: Vec<EdgeId>,
    vertices: Vec<VertexId>,
}

impl Held {
    /// The body's entity of the piece's `e`; `e` itself where the piece holds none such.
    fn back(&self, e: Entity) -> Entity {
        fn at<I: Copy>(list: &[I], i: usize) -> Option<I> {
            list.get(i).copied()
        }
        match e {
            Entity::Region(r) => at(&self.regions, r.index()).map_or(e, Entity::Region),
            Entity::Shell(s) => at(&self.shells, s.index()).map_or(e, Entity::Shell),
            Entity::Face(f) => at(&self.faces, f.index()).map_or(e, Entity::Face),
            Entity::Edge(x) => at(&self.edges, x.index()).map_or(e, Entity::Edge),
            Entity::Vertex(v) => at(&self.vertices, v.index()).map_or(e, Entity::Vertex),
        }
    }
}

/// The body's entity that operand `op`'s `e` is, through the pieces' [`Held`] ids (piece 0
/// keeps the body's).
fn named(held: &[Option<Held>], op: Operand, e: Entity) -> Entity {
    usize::try_from(op.raw())
        .ok()
        .and_then(|k| held.get(k))
        .and_then(Option::as_ref)
        .map_or(e, |h| h.back(e))
}

/// The names of the pieces' entities in one kind's changes put in the body's ids: the origins
/// by `origin`, a coincidence's operand entity by `id`.
fn renamed<I: Copy>(
    ch: &mut scx_brep::EntityChanges<I>,
    origin: &impl Fn(Origin) -> Origin,
    id: impl Fn(Operand, I) -> I,
) {
    for (_, o) in &mut ch.created {
        *o = Origins::new(o.iter().map(|&x| origin(x)).collect());
    }
    for m in &mut ch.merged {
        for t in &mut m.taken {
            *t = origin(*t);
        }
    }
    for co in &mut ch.coincident {
        co.entity = id(co.operand, co.entity);
    }
}

/// The stitch of the pieces with every name of a piece's entity (its lineage's origins,
/// coincidences and merges, the report's members, cuts and removals, and the edge names)
/// put in the body's ids. The pieces number in the body's order, so every sorted list stays
/// sorted.
fn named_back(stitched: &mut Stitched, names: &mut EdgeNames, held: &[Option<Held>]) {
    let origin = |o: Origin| match o {
        Origin::Operand(op, e) => Origin::Operand(op, named(held, op, e)),
        other => other,
    };
    let c = &mut stitched.done.changes;
    let face = |op, f| match named(held, op, Entity::Face(f)) {
        Entity::Face(x) => x,
        _ => f,
    };
    let edge = |op, e| match named(held, op, Entity::Edge(e)) {
        Entity::Edge(x) => x,
        _ => e,
    };
    let vertex = |op, v| match named(held, op, Entity::Vertex(v)) {
        Entity::Vertex(x) => x,
        _ => v,
    };
    renamed(&mut c.faces, &origin, face);
    renamed(&mut c.edges, &origin, edge);
    renamed(&mut c.vertices, &origin, vertex);
    let r = &mut stitched.report;
    for i in &mut r.identified {
        for (op, v) in &mut i.members {
            *v = vertex(*op, *v);
        }
        i.kept.1 = vertex(i.kept.0, i.kept.1);
    }
    for sp in &mut r.split {
        sp.from.1 = edge(sp.from.0, sp.from.1);
    }
    for (op, f) in r.removed.iter_mut().chain(&mut r.inside) {
        *f = face(*op, *f);
    }
    for (op, e) in names.values_mut() {
        *e = edge(*op, *e);
    }
}

/// How far a table has been filled, to keep ids.
struct Slot(u32);

impl Slot {
    /// Leaves the ids before `want` unused, then takes `want`.
    fn take(&mut self, d: &mut Draft, kind: EntityKind, want: u32) -> Result<(), StitchError> {
        if want > self.0 {
            d.skip(kind, want - self.0).map_err(too_large)?;
        }
        self.0 = want + 1;
        Ok(())
    }
}

/// Each shell on a side of `faces` of `body`, to the least of the shells its connected set of
/// faces lies between: the two sides of a face go together, and faces that meet have a shell
/// in common. A closed sheet inside another shares none with it. `None` for a face `body` does
/// not hold.
fn joined_shells(body: &Brep, faces: &[FaceId]) -> Option<BTreeMap<ShellId, ShellId>> {
    // Each shell to one of its set, itself or a lesser one, the least of a set to itself.
    let mut least: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    for &f in faces {
        let sides = body.face(f)?.record().sides;
        for s in sides {
            least.entry(s).or_insert(s);
        }
        let [a, b] = sides.map(|s| least_of(&mut least, s));
        least.insert(a.max(b), a.min(b));
    }
    let shells: Vec<ShellId> = least.keys().copied().collect();
    for s in shells {
        least_of(&mut least, s);
    }
    Some(least)
}

/// The least shell of the set `s` is in by `up` ([`joined_shells`]), each shell passed on the
/// way put straight to the one two above it, so that a long chain is walked once.
fn least_of(up: &mut BTreeMap<ShellId, ShellId>, mut s: ShellId) -> ShellId {
    let start = s;
    while let Some(&above) = up.get(&s)
        && above != s
    {
        let next = up.get(&above).copied().unwrap_or(above);
        up.insert(s, next);
        s = next;
    }
    up.insert(start, s);
    s
}

/// The sheet of `faces` of `body`: those faces, the edges and vertices they use and the
/// shells and regions they lie in, with the body's radial order on each edge. The first
/// piece (`first`) keeps the body's ids ([`kept_ids`]); any other is numbered densely in the
/// order of the body's ids, and its [`Held`] gives the body's id of each of its entities.
///
/// Where `sheet` (a body with no solid region), each connected set of the faces lies in one
/// shell of the outside on both sides, the least of the set's ([`joined_shells`]): a closed
/// shell that came in with its void sides apart (a union of sheets, PF2252) is then the sheet
/// the stitch orients, so the space it encloses becomes the solid, as a stitch that closed the
/// shell itself makes it (the pin's `fill_closed_shell`, `solidcore-ops/src/stitch.rs`, which
/// sets such a body's void flags
/// by nesting).
///
/// `read` is given each new face once it is in the piece's draft, before that is finished.
///
/// The first piece carries the features `body` left out, so the stitch's result answers for
/// them once (PF2821).
pub(crate) fn piece(
    body: &Brep,
    faces: &[FaceId],
    sheet: bool,
    first: bool,
    read: &mut Read<'_>,
    cx: &Cx<'_>,
) -> Result<(Brep, Option<Held>), StitchError> {
    let defect = || StitchError::Defect(StitchDefect::Draft);
    let mut shells: BTreeSet<ShellId> = BTreeSet::new();
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in faces {
        let face = body.face(f).ok_or_else(defect)?;
        shells.extend(face.record().sides);
        edges.extend(face.uses().map(|u| u.record().edge));
    }
    let one = if sheet {
        let least = joined_shells(body, faces).ok_or_else(defect)?;
        shells = least.values().copied().collect();
        Some(least)
    } else {
        None
    };
    let mut vertices: BTreeSet<VertexId> = BTreeSet::new();
    for &e in &edges {
        vertices.extend(body.edge(e).ok_or_else(defect)?.geometry().ends);
    }
    let mut regions: BTreeSet<RegionId> = BTreeSet::new();
    if one.is_none() {
        for &s in &shells {
            regions.insert(body.shell(s).ok_or_else(defect)?.record().region);
        }
    }
    regions.remove(&RegionId::OUTSIDE);
    if first {
        return kept_ids(
            body,
            faces,
            one.as_ref(),
            (&regions, &shells, &vertices, &edges),
            read,
            cx,
        )
        .map(|sheet| (sheet, None));
    }
    let mut d = Draft::new();
    // Each set is in the body's id order, so the piece's ids rise with the body's.
    let mut held = Held {
        regions: vec![RegionId::OUTSIDE],
        ..Held::default()
    };
    let mut region_at: BTreeMap<RegionId, RegionId> =
        BTreeMap::from([(RegionId::OUTSIDE, RegionId::OUTSIDE)]);
    for &r in &regions {
        let solid = body.region(r).ok_or_else(defect)?.is_solid();
        region_at.insert(r, d.add_region(solid).map_err(too_large)?);
        held.regions.push(r);
    }
    let mut shell_at: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    for &sh in &shells {
        let region = match &one {
            Some(_) => RegionId::OUTSIDE,
            None => body.shell(sh).ok_or_else(defect)?.record().region,
        };
        let region = *region_at.get(&region).ok_or_else(defect)?;
        shell_at.insert(
            sh,
            d.add_shell(ShellRecord::new(region)).map_err(too_large)?,
        );
        held.shells.push(sh);
    }
    let mut vertex_at: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    for &v in &vertices {
        let rec = body.vertex(v).ok_or_else(defect)?.record().clone();
        vertex_at.insert(v, d.add_vertex(rec).map_err(too_large)?);
        held.vertices.push(v);
    }
    let mut edge_at: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for &e in &edges {
        let mut geom = body.edge(e).ok_or_else(defect)?.geometry().clone();
        for end in &mut geom.ends {
            *end = *vertex_at.get(end).ok_or_else(defect)?;
        }
        edge_at.insert(e, d.add_edge(geom).map_err(too_large)?);
        held.edges.push(e);
    }
    let mut face_at: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for &f in faces {
        let mut rec = body.face(f).ok_or_else(defect)?.record().clone();
        if let Some(least) = &one {
            let s = *least.get(&rec.sides[0]).ok_or_else(defect)?;
            rec.sides = [s, s];
        }
        for side in &mut rec.sides {
            *side = *shell_at.get(side).ok_or_else(defect)?;
        }
        for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
            u.edge = *edge_at.get(&u.edge).ok_or_else(defect)?;
        }
        let new = d.add_face(rec).map_err(too_large)?;
        read(d.face(new).ok_or_else(defect)?)?;
        face_at.insert(f, new);
        held.faces.push(f);
    }
    for &e in &edges {
        let fins = body
            .edge(e)
            .ok_or_else(defect)?
            .fins()
            .map(|fin| {
                face_at
                    .get(&fin.face)
                    .map(|&face| Fin::new(face, fin.sense))
            })
            .collect::<Option<Vec<_>>>()
            .ok_or_else(defect)?;
        let at = *edge_at.get(&e).ok_or_else(defect)?;
        d.adjacency_mut(at).ok_or_else(defect)?.fins = fins;
    }
    d.finish(cx.doc)
        .map(|(sheet, _)| (sheet, Some(held)))
        .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))
}

/// The first piece, `faces` of `body` with the `regions`, `shells`, `vertices` and `edges`
/// they use, each keeping its id in the body (the ids between are left unused): the stitch
/// edits it in place, so an entity it keeps keeps the body's id. It carries the features
/// `body` left out, so the stitch's result answers for them once (PF2821).
fn kept_ids(
    body: &Brep,
    faces: &[FaceId],
    one: Option<&BTreeMap<ShellId, ShellId>>,
    (regions, shells, vertices, edges): (
        &BTreeSet<RegionId>,
        &BTreeSet<ShellId>,
        &BTreeSet<VertexId>,
        &BTreeSet<EdgeId>,
    ),
    read: &mut Read<'_>,
    cx: &Cx<'_>,
) -> Result<Brep, StitchError> {
    let defect = || StitchError::Defect(StitchDefect::Draft);
    let mut d = Draft::new();
    d.carry(body);
    let mut at = Slot(1);
    for &r in regions {
        at.take(&mut d, EntityKind::Region, r.raw())?;
        let solid = body.region(r).ok_or_else(defect)?.is_solid();
        d.add_region(solid).map_err(too_large)?;
    }
    let mut at = Slot(0);
    for &s in shells {
        at.take(&mut d, EntityKind::Shell, s.raw())?;
        let region = match one {
            Some(_) => RegionId::OUTSIDE,
            None => body.shell(s).ok_or_else(defect)?.record().region,
        };
        d.add_shell(ShellRecord::new(region)).map_err(too_large)?;
    }
    let mut at = Slot(0);
    for &v in vertices {
        at.take(&mut d, EntityKind::Vertex, v.raw())?;
        let rec = body.vertex(v).ok_or_else(defect)?.record().clone();
        d.add_vertex(rec).map_err(too_large)?;
    }
    let mut at = Slot(0);
    for &e in edges {
        at.take(&mut d, EntityKind::Edge, e.raw())?;
        let geom = body.edge(e).ok_or_else(defect)?.geometry().clone();
        d.add_edge(geom).map_err(too_large)?;
    }
    let mut at = Slot(0);
    for &f in faces {
        at.take(&mut d, EntityKind::Face, f.raw())?;
        let mut rec = body.face(f).ok_or_else(defect)?.record().clone();
        if let Some(least) = one {
            let s = *least.get(&rec.sides[0]).ok_or_else(defect)?;
            rec.sides = [s, s];
        }
        let new = d.add_face(rec).map_err(too_large)?;
        read(d.face(new).ok_or_else(defect)?)?;
    }
    for &e in edges {
        let fins: Vec<_> = body.edge(e).ok_or_else(defect)?.fins().collect();
        d.adjacency_mut(e).ok_or_else(defect)?.fins = fins;
    }
    d.finish(cx.doc)
        .map(|(sheet, _)| sheet)
        .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))
}
