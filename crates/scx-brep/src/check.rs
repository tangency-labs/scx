// Written for solidcorex. Apache-2.0.
//! The checks `finish` runs (01 §2.3), in order: every curve attached, [`references`]
//! (what the views' totality needs), [`structure`] (the body invariants), then the cheap
//! [`geometry`] check. Each walks records in kind order, then id order, and stops at the
//! first failure, so the cause is the same on every run.
//!
//! A draft made from a finished body checks only the records its edit could have changed
//! ([`run_touched`], research 63 §6.14): every rule is a pass over records of one kind, each
//! record's instance reading a few others, and the body it was made from passed every
//! instance. An instance none of whose inputs changed passes again, so walking the changed
//! instances in the same order finds the same first failure. [`Touched`] says which they
//! are.

pub(crate) mod geometry;

pub(crate) use geometry::{
    Corner, along_collapsed, clear_corner, edge_short, ends_on_vertices, farthest_vertex,
    joint_beside_pole, joint_off_pole, reach_over,
};
pub use geometry::{
    edge_too_short, edge_within, ends_rounding, farthest, least_pole_reach, shortest_edge,
};
mod orient;
pub(crate) use orient::shells_enclose;
pub(crate) mod radial;

pub(crate) use geometry::{dog_legs, jumps, one_use, past_a_period};

use std::collections::BTreeSet;

use scx_base::union_find;
use scx_num::budget::Stopped;
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::Resolution;

use crate::finish::{FinishCause, StructureCause};
use crate::id::{EdgeId, Entity, FaceId, RegionId, ShellId, VertexId};
use crate::paying::{Purse, READ_PER_UNIT};
use crate::record::{
    EdgeAdj, EdgeGeom, EdgeShape, FaceRecord, FaceSide, Fin, ShellRecord, UseGeom,
};
use crate::table::{Id, Table};
use crate::tables::Tables;
use crate::touched::Touched;

/// The records of one kind a pass walks: every live one, or the live ones of a sorted list.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Sel<'a, I> {
    All,
    Only(&'a [I]),
}

/// `f` on each selected live record, in id order, up to the first failure.
fn each<I: Id, T, E>(
    table: &Table<I, T>,
    sel: Sel<'_, I>,
    mut f: impl FnMut(I, &T) -> Result<(), E>,
) -> Result<(), E> {
    match sel {
        Sel::All => {
            for (id, r) in table.iter() {
                f(id, r)?;
            }
        }
        Sel::Only(ids) => {
            for &id in ids {
                if let Some(r) = table.get(id) {
                    f(id, r)?;
                }
            }
        }
    }
    Ok(())
}

/// The slots gone through between two looks at the stop, where they may hold no record.
const SLOTS: usize = 1024;

/// [`each`] with a purse, which pays for going through the deleted slots and hears the stop among
/// them; `f` pays for the records.
fn each_by<I: Id, T>(
    table: &Table<I, T>,
    sel: Sel<'_, I>,
    purse: &mut Purse<'_>,
    mut f: impl FnMut(I, &T, &mut Purse<'_>) -> Result<(), FinishCause>,
) -> Result<(), FinishCause> {
    match sel {
        Sel::All => {
            purse.count::<FinishCause>(|| table.slots() - table.live())?;
            for slot in 0..table.slots() {
                if slot % SLOTS == SLOTS - 1 {
                    purse.look()?;
                }
                if let Some((id, r)) = table.at(slot) {
                    f(id, r, purse)?;
                }
            }
            Ok(())
        }
        // No list holds more ids than were paid for when it was made.
        Sel::Only(_) => each(table, sel, |id, r| f(id, r, purse)),
    }
}

/// [`each_by`] of the structure checks, every record paid for before `f` reads it: itself, and the
/// entries `reads` says it holds.
fn each_paid<I: Id, T>(
    table: &Table<I, T>,
    sel: Sel<'_, I>,
    purse: &mut Purse<'_>,
    reads: impl Fn(&T) -> usize,
    mut f: impl FnMut(I, &T) -> Result<(), StructureCause>,
) -> Result<(), FinishCause> {
    each_by(table, sel, purse, |id, r, purse| {
        purse.record::<FinishCause>(|| reads(r))?;
        f(id, r).map_err(FinishCause::Structure)
    })
}

/// [`face_refs`] of the selected faces: the first pass over their loops and uses, so the loops are
/// paid for before the uses in them are counted.
fn each_face_refs(
    t: &Tables,
    sel: Sel<'_, FaceId>,
    purse: &mut Purse<'_>,
) -> Result<(), FinishCause> {
    each_by(&t.faces, sel, purse, |id, r, purse| {
        purse.record::<FinishCause>(|| r.loops.len())?;
        purse.count::<FinishCause>(|| uses_in(r))?;
        face_refs(t, id, r).map_err(FinishCause::Structure)
    })
}

/// The uses of a face. An empty loop, which only a draft that will be refused has, counts as a unit's
/// worth of them: it is looked at all the same.
pub(crate) fn uses_in(face: &FaceRecord) -> usize {
    let uses = face.loops.iter().map(|l| match l.uses.len() {
        0 => READ_PER_UNIT,
        n => n,
    });
    uses.sum()
}

/// The wires and lone vertices of a shell.
const fn listed(shell: &ShellRecord) -> usize {
    shell.wires.len() + shell.lone_vertices.len()
}

/// What a pass over every shell goes through: the slots, and what the records list.
fn shells_listed(t: &Tables) -> usize {
    t.shells.slots() + t.shells.iter().map(|(_, s)| listed(s)).sum::<usize>()
}

/// The slots of every table, the deleted ones' too.
fn slots(t: &Tables) -> usize {
    t.regions.slots() + t.shells.slots() + t.faces.slots() + t.edges.slots() + t.vertices.slots()
}

/// Pays for what [`stored`] goes through to count, where the checks have not been over every record.
pub(crate) fn pay_to_count(t: &Tables, purse: &mut Purse<'_>) -> Result<(), FinishCause> {
    purse.count::<FinishCause>(|| slots(t))?;
    purse.count::<FinishCause>(|| t.faces.iter().map(|(_, f)| f.loops.len()).sum())
}

/// What a pass over every table goes through: the slots, the deleted ones' too, and the uses, fins,
/// wires and lone vertices the records hold.
pub(crate) fn stored(t: &Tables) -> usize {
    slots(t)
        + t.shells.iter().map(|(_, s)| listed(s)).sum::<usize>()
        + t.faces.iter().map(|(_, f)| uses_in(f)).sum::<usize>()
        + t.adjacency.iter().map(|(_, a)| a.fins.len()).sum::<usize>()
}

/// The passes [`shells`] makes over [`stored`]: the sets and the roots, the edges' fins, the pieces at
/// each vertex gathered from both sides of every face, sorted and joined, and each piece's root.
const SHELL_PASSES: usize = 8;

/// What is asked before anything is paid for, in the same order of a whole body and of an edit: the
/// stop, an edge without its curve, and the outside region.
fn entry(t: &Tables, pending: &BTreeSet<EdgeId>, purse: &mut Purse<'_>) -> Result<(), FinishCause> {
    purse.look()?;
    if let Some(&edge) = pending.first() {
        return Err(FinishCause::MissingCurve { edge });
    }
    outside(t).map_err(FinishCause::Structure)
}

/// Every check over the whole body, in order; the first failure is the cause. `purse` pays for the
/// structure checks, the geometry and the radial order before each step of them, not yet for the
/// orientation.
pub(crate) fn run(
    t: &Tables,
    pending: &BTreeSet<EdgeId>,
    res: Resolution,
    oriented: bool,
    purse: &mut Purse<'_>,
) -> Result<Option<Owed>, FinishCause> {
    entry(t, pending, purse)?;
    // What an earlier read left of a face may save work, but not where it would change what is paid.
    let kept = purse.both().is_none();
    references(t, purse)?;
    structure(t, purse)?;
    let pay = &mut |points| purse.units::<FinishCause>(|| points);
    geometry::check(t, res, Sel::All, Sel::All, kept, pay)?;
    let owed = radial::check(t, res, Sel::All, purse)?;
    if oriented {
        orient::check(t, Sel::All).map_err(FinishCause::Orientation)?;
    }
    Ok(owed)
}

/// Every check over the instances `touched` names, in the order [`run`] takes them, with
/// the same first failure; the orientation check only where `oriented`, as in [`run`]. On
/// success, the faces whose geometry check ran: those whose boxes may differ from the body
/// the draft was made from. `purse` as in [`run`].
pub(crate) fn run_touched(
    t: &Tables,
    pending: &BTreeSet<EdgeId>,
    res: Resolution,
    touched: &Touched,
    oriented: bool,
    schedule: Option<&Schedule<'_>>,
    purse: &mut Purse<'_>,
) -> Result<(Vec<FaceId>, Option<Owed>), FinishCause> {
    entry(t, pending, purse)?;
    // What an earlier read left of a face may save work, but not where it would change what is paid.
    let kept = purse.both().is_none();
    purse.pass::<FinishCause>(|| touched.reads(t))?;
    let plan = touched.plan(t);
    let some_shells = plan.shells.as_deref().map_or(Sel::All, Sel::Only);
    let s = |e| FinishCause::Structure(e);
    each_paid(&t.shells, some_shells, purse, listed, |id, r| {
        shell_refs(t, id, r)
    })?;
    each_face_refs(t, Sel::Only(&plan.faces), purse)?;
    each_paid(
        &t.edges,
        Sel::Only(&plan.edges),
        purse,
        |_| 0,
        |id, r| edge_refs(t, id, r),
    )?;
    // The uses of every face a selected fin names, sorted as `references` sorts them all.
    let fins = || {
        let adj = plan.edges.iter().filter_map(|&e| t.adjacency.get(e));
        adj.flat_map(|a| &a.fins)
    };
    purse.pass::<FinishCause>(|| plan.edges.len() + fins().count())?;
    let mut named: Vec<FaceId> = fins().map(|f| f.face).collect();
    named.sort_unstable();
    named.dedup();
    let named = || {
        let faces = named.iter();
        faces.filter_map(|&f| Some((f, t.faces.get(f)?.as_ref())))
    };
    purse.count::<FinishCause>(|| named().map(|(_, r)| r.loops.len()).sum())?;
    purse.pass::<FinishCause>(|| named().map(|(_, r)| 1 + uses_in(r)).sum())?;
    let uses = use_keys(named(), purse)?;
    each_paid(
        &t.adjacency,
        Sel::Only(&plan.edges),
        purse,
        |a| a.fins.len(),
        |id, a| fin_refs(t, id, a, &uses),
    )?;
    each_paid(&t.shells, some_shells, purse, listed, |id, r| {
        shell_wires(t, id, r)
    })?;
    each_paid(
        &t.faces,
        Sel::Only(&plan.faces),
        purse,
        |r| reads_of(t, r),
        |id, r| faces(t, id, r),
    )?;
    purse.count::<FinishCause>(|| t.shells.slots())?;
    purse.pass::<FinishCause>(|| shells_listed(t))?;
    let mut wires: Option<Vec<EdgeId>> = None;
    each(&t.edges, Sel::Only(&plan.edges), |id, r| {
        purse.record::<FinishCause>(|| fins_at(t, id))?;
        edge_structure(t, id, r, |e| {
            let w = wires.get_or_insert_with(|| {
                let mut w: Vec<EdgeId> = t
                    .shells
                    .iter()
                    .flat_map(|(_, s)| s.wires.iter().copied())
                    .collect();
                w.sort_unstable();
                w
            });
            w.binary_search(&e).is_ok()
        })
        .map_err(s)
    })?;
    let uses_now = || {
        let now = plan.faces.iter().filter_map(|&f| t.faces.get(f));
        now.map(|r| uses_in(r)).sum::<usize>()
    };
    purse.pass::<FinishCause>(|| {
        touched.reads(t) + plan.edges.len() + uses_now() + shells_listed(t)
    })?;
    if let Some(vertex) = touched.first_loose(t, &plan) {
        return Err(s(StructureCause::LooseVertex { vertex }));
    }
    // A face's starts are read for both its sides, and a shell it names lists its wires and vertices.
    purse.pass::<FinishCause>(|| touched.reads(t) + 2 * uses_now() + shells_listed(t))?;
    if !touched.shells_unchanged(t, purse)? {
        pay_to_count(t, purse)?;
        purse.pass::<FinishCause>(|| SHELL_PASSES * stored(t))?;
        shells(t, purse)?;
    }
    purse.pass::<FinishCause>(|| t.shells.slots() + t.regions.slots())?;
    regions(t).map_err(s)?;
    purse.pass::<FinishCause>(|| touched.reads(t))?;
    let (edges, faces) = touched.geometry(t, &plan, purse)?;
    if let Some(schedule) = schedule.filter(|_| edges.len().saturating_add(faces.len()) >= 64) {
        geometry::grouped(t, res, &edges, &faces, schedule).map_err(FinishCause::Geometry)?;
    } else {
        let pay = &mut |points| purse.units::<FinishCause>(|| points);
        geometry::check(t, res, Sel::Only(&edges), Sel::Only(&faces), kept, pay)?;
    }
    // The radial order reads an edge's curve and fins and its faces' surfaces and uses:
    // a write to any of them marks the edge (research 63 §6.15).
    let owed = radial::check(t, res, Sel::Only(&plan.edges), purse)?;
    // The orientation of a shell reads its faces' surfaces and uses and which shells they
    // name: a changed face marks both its shells.
    if !oriented {
        return Ok((faces, owed));
    }
    match plan.shells.as_deref() {
        None => orient::check(t, Sel::All),
        Some(named) => {
            let mut some: Vec<ShellId> = named.to_vec();
            for &f in &plan.faces {
                if let Some(face) = t.faces.get(f) {
                    some.extend(face.sides);
                }
            }
            some.sort_unstable();
            some.dedup();
            orient::check(t, Sel::Only(&some))
        }
    }
    .map_err(FinishCause::Orientation)?;
    Ok((faces, owed))
}

/// The face sides of each shell, in face then side order: found by one pass over the faces.
fn shell_faces(t: &Tables) -> ShellFaces {
    let mut all: Vec<(ShellId, FaceId, FaceSide)> = Vec::new();
    for (id, face) in t.faces.iter() {
        for side in FaceSide::BOTH {
            all.push((face.side(side), id, side));
        }
    }
    // Stable: each shell's faces stay in the tables' order.
    all.sort_by_key(|e| e.0);
    ShellFaces {
        keys: all.iter().map(|e| e.0).collect(),
        parts: all.into_iter().map(|e| (e.1, e.2)).collect(),
    }
}

/// Each shell's face sides, in the tables' order: [`shell_faces`].
pub(crate) struct ShellFaces {
    keys: Vec<ShellId>,
    parts: Vec<(FaceId, FaceSide)>,
}

impl ShellFaces {
    /// The face sides of `shell`, `None` for a shell no face bounds.
    pub(crate) fn get(&self, shell: ShellId) -> Option<&[(FaceId, FaceSide)]> {
        let a = self.keys.partition_point(|&k| k < shell);
        let b = self.keys.partition_point(|&k| k <= shell);
        self.parts.get(a..b).filter(|p| !p.is_empty())
    }
}

/// The outside region is there and void.
fn outside(t: &Tables) -> Result<(), StructureCause> {
    if t.regions.get(RegionId::OUTSIDE).is_none_or(|r| r.solid) {
        return Err(StructureCause::Outside);
    }
    Ok(())
}

fn dangling(from: Entity, to: Entity) -> StructureCause {
    StructureCause::Dangling { from, to }
}

/// The shell's region, wires and lone vertices are live.
fn shell_refs(t: &Tables, id: ShellId, shell: &ShellRecord) -> Result<(), StructureCause> {
    if t.regions.get(shell.region).is_none() {
        return Err(dangling(id.into(), shell.region.into()));
    }
    if let Some(&e) = shell.wires.iter().find(|&&e| t.edges.get(e).is_none()) {
        return Err(dangling(id.into(), e.into()));
    }
    if let Some(&v) = shell
        .lone_vertices
        .iter()
        .find(|&&v| t.vertices.get(v).is_none())
    {
        return Err(dangling(id.into(), v.into()));
    }
    Ok(())
}

/// The face's sides and its uses' edges are live.
fn face_refs(t: &Tables, id: FaceId, face: &FaceRecord) -> Result<(), StructureCause> {
    if let Some(&s) = face.sides.iter().find(|&&s| t.shells.get(s).is_none()) {
        return Err(dangling(id.into(), s.into()));
    }
    let mut uses = face.loops.iter().flat_map(|l| &l.uses);
    if let Some(u) = uses.find(|u| t.edges.get(u.edge).is_none()) {
        return Err(dangling(id.into(), u.edge.into()));
    }
    Ok(())
}

/// The edge's end vertices are live.
fn edge_refs(t: &Tables, id: EdgeId, edge: &EdgeGeom) -> Result<(), StructureCause> {
    if let Some(&v) = edge.ends.iter().find(|&&v| t.vertices.get(v).is_none()) {
        return Err(dangling(id.into(), v.into()));
    }
    Ok(())
}

/// Every use of the faces given as `(face, edge, forward)`, sorted, so each fin finds its
/// use by a binary search: linear in the faces' uses up to a log, where scanning the face's
/// uses for each fin is quadratic in a long loop's length.
///
/// # Errors
///
/// Of the stop of `purse`, which has paid for the pass.
fn use_keys<'a>(
    faces: impl Iterator<Item = (FaceId, &'a FaceRecord)>,
    purse: &mut Purse<'_>,
) -> Result<Vec<(FaceId, EdgeId, bool)>, Stopped> {
    let mut uses: Vec<(FaceId, EdgeId, bool)> = Vec::new();
    for (id, face) in faces {
        purse.look()?;
        for l in &face.loops {
            let of = l.uses.iter();
            uses.extend(of.map(|u| (id, u.edge, u.sense == Sense::Forward)));
        }
    }
    uses.sort_unstable();
    Ok(uses)
}

/// Each of the edge's fins names a live face that uses the edge in the fin's sense; `uses`
/// holds the uses of every face the fins name.
fn fin_refs(
    t: &Tables,
    id: EdgeId,
    adj: &EdgeAdj,
    uses: &[(FaceId, EdgeId, bool)],
) -> Result<(), StructureCause> {
    for &fin in &adj.fins {
        if t.faces.get(fin.face).is_none() {
            return Err(dangling(id.into(), fin.face.into()));
        }
        let key = (fin.face, id, fin.sense == Sense::Forward);
        if uses.binary_search(&key).is_err() {
            return Err(StructureCause::FinWithoutUse { edge: id, fin });
        }
    }
    Ok(())
}

/// The outside region is there and void, every id a record names is live, and every fin has
/// its use: what lets a finished body's views look across records without an `Option`.
/// Records are walked in kind order, then id order.
pub(crate) fn references(t: &Tables, purse: &mut Purse<'_>) -> Result<(), FinishCause> {
    outside(t).map_err(FinishCause::Structure)?;
    each_paid(&t.shells, Sel::All, purse, listed, |id, r| {
        shell_refs(t, id, r)
    })?;
    each_face_refs(t, Sel::All, purse)?;
    each_paid(
        &t.edges,
        Sel::All,
        purse,
        |_| 0,
        |id, r| edge_refs(t, id, r),
    )?;
    purse.pass::<FinishCause>(|| {
        t.faces.slots() + t.faces.iter().map(|(_, f)| uses_in(f)).sum::<usize>()
    })?;
    let uses = use_keys(t.faces.iter().map(|(id, f)| (id, f.as_ref())), purse)?;
    each_paid(
        &t.adjacency,
        Sel::All,
        purse,
        |a| a.fins.len(),
        |id, a| fin_refs(t, id, a, &uses),
    )
}

/// The side of a face a fin's use faces next, turning about the edge by the right-hand
/// rule: a forward use has its face on the left of the edge seen from the front, so the
/// front comes next; a reversed use, the back.
pub(crate) const fn after(sense: Sense) -> FaceSide {
    match sense {
        Sense::Forward => FaceSide::Front,
        Sense::Reversed => FaceSide::Back,
    }
}

/// The shell's wires have no fins.
fn shell_wires(t: &Tables, id: ShellId, shell: &ShellRecord) -> Result<(), StructureCause> {
    for &e in &shell.wires {
        if t.adjacency.get(e).is_some_and(|a| !a.fins.is_empty()) {
            return Err(StructureCause::WireWithFins { shell: id, edge: e });
        }
    }
    Ok(())
}

/// Whether `interval` lies inside the curve's domain, exactly: a curve with an end (a NURBS
/// curve's knot range) is not defined past it, and `Curve::nurbs_form` refuses an extent
/// past it by no tolerance. A periodic or unbounded domain holds every interval.
fn within_domain(domain: ParamDomain, interval: Extent1d) -> bool {
    match domain {
        ParamDomain::Bounded(d) => d.min() <= interval.min() && interval.max() <= d.max(),
        ParamDomain::AtLeast { from, .. } => from <= interval.min(),
        ParamDomain::AtMost { to, .. } => interval.max() <= to,
        _ => true,
    }
}

/// One edge: a collapsed edge's ends are one vertex, the edge has a fin or is a wire, and
/// each pair of fins meeting across a sector agrees on the shell between them.
fn edge_structure(
    t: &Tables,
    id: EdgeId,
    edge: &EdgeGeom,
    mut is_wire: impl FnMut(EdgeId) -> bool,
) -> Result<(), StructureCause> {
    if edge.shape == EdgeShape::Collapsed && edge.ends[0] != edge.ends[1] {
        return Err(StructureCause::CollapsedEnds { edge: id });
    }
    if let EdgeShape::Curve { curve, interval } = &edge.shape
        && !within_domain(curve.domain(), *interval)
    {
        return Err(StructureCause::EdgeOutsideDomain { edge: id });
    }
    let fins = t.adjacency.get(id).map_or(&[][..], |a| &a.fins);
    if fins.is_empty() && !is_wire(id) {
        return Err(StructureCause::LooseEdge { edge: id });
    }
    for (fin, next) in radial(t, id) {
        let shell = |f: Fin, side: FaceSide| t.faces.get(f.face).map(|r| r.side(side));
        if shell(fin, after(fin.sense)) != shell(next, after(next.sense).other()) {
            return Err(StructureCause::SidesDisagree {
                edge: id,
                fins: [fin, next],
            });
        }
    }
    Ok(())
}

/// The body invariants, after [`references`] has made every id resolve. First what each
/// record must hold with its neighbours, in kind order (shells' wires, faces' loops and
/// uses, edges' fins, vertices), then what holds of shells and regions as wholes, which
/// relies on the sides the edge pass checked.
pub(crate) fn structure(t: &Tables, purse: &mut Purse<'_>) -> Result<(), FinishCause> {
    each_paid(&t.shells, Sel::All, purse, listed, |id, r| {
        shell_wires(t, id, r)
    })?;
    purse.pass::<FinishCause>(|| t.edges.slots() + shells_listed(t))?;
    let mut wire = vec![false; t.edges.slots()];
    for (_, shell) in t.shells.iter() {
        for &e in &shell.wires {
            if let Some(w) = wire.get_mut(e.index()) {
                *w = true;
            }
        }
    }
    each_paid(
        &t.faces,
        Sel::All,
        purse,
        |r| reads_of(t, r),
        |id, r| faces(t, id, r),
    )?;
    each_by(&t.edges, Sel::All, purse, |id, r, purse| {
        purse.record::<FinishCause>(|| fins_at(t, id))?;
        edge_structure(t, id, r, |e| wire.get(e.index()).copied().unwrap_or(false))
            .map_err(FinishCause::Structure)
    })?;
    purse.pass::<FinishCause>(|| 2 * t.vertices.slots() + t.edges.slots() + shells_listed(t))?;
    let mut ends = vec![false; t.vertices.slots()];
    let lone = t
        .shells
        .iter()
        .flat_map(|(_, s)| s.lone_vertices.iter().copied());
    for v in t.edges.iter().flat_map(|(_, e)| e.ends).chain(lone) {
        if let Some(e) = ends.get_mut(v.index()) {
            *e = true;
        }
    }
    if let Some((vertex, _)) = t
        .vertices
        .iter()
        .find(|(v, _)| !ends.get(v.index()).copied().unwrap_or(false))
    {
        return Err(FinishCause::Structure(StructureCause::LooseVertex {
            vertex,
        }));
    }
    purse.pass::<FinishCause>(|| SHELL_PASSES * stored(t))?;
    shells(t, purse)?;
    purse.pass::<FinishCause>(|| t.shells.slots() + t.regions.slots())?;
    regions(t).map_err(FinishCause::Structure)
}

/// The fins at edge `id`.
fn fins_at(t: &Tables, id: EdgeId) -> usize {
    t.adjacency.get(id).map_or(0, |a| a.fins.len())
}

/// What [`faces`] goes through for one face: its uses, sorted twice, and for each every fin of its edge.
fn reads_of(t: &Tables, face: &FaceRecord) -> usize {
    let uses = face.loops.iter().flat_map(|l| &l.uses);
    uses.map(|u| 3 + fins_at(t, u.edge)).sum()
}

/// One face's loops and uses: loops present, non-empty and connected end to start; each
/// use's geometry of its edge's kind, over its interval, with exactly one fin; no edge used
/// twice in one sense; no vertex on two loops.
fn faces(t: &Tables, id: FaceId, face: &FaceRecord) -> Result<(), StructureCause> {
    if face.loops.is_empty() {
        return Err(StructureCause::FaceWithoutLoop { face: id });
    }
    // (edge, sense) of every use, sorted, to find a repeat without a map.
    let mut seen: Vec<(EdgeId, bool)> = Vec::new();
    // (vertex, loop) of every use's start, for Face 39.
    let mut on: Vec<(VertexId, usize)> = Vec::new();
    for (lp, l) in face.loops.iter().enumerate() {
        let Some(last) = l.uses.last() else {
            return Err(StructureCause::EmptyLoop { face: id, lp });
        };
        let mut prev_end = t.edges.get(last.edge).map(|e| e.end(last.sense));
        let n = l.uses.len();
        for (i, u) in l.uses.iter().enumerate() {
            let Some(edge) = t.edges.get(u.edge) else {
                continue;
            };
            let start = edge.start(u.sense);
            if prev_end != Some(start) {
                // The previous use, cyclically, is the one whose end is wrong.
                return Err(StructureCause::LoopNotConnected {
                    face: id,
                    lp,
                    at: (i + n - 1) % n,
                });
            }
            prev_end = Some(edge.end(u.sense));
            on.push((start, lp));
            match (&edge.shape, &u.geom) {
                (EdgeShape::Curve { .. }, UseGeom::Point(_)) => {
                    return Err(StructureCause::PointUseOfCurve {
                        face: id,
                        edge: u.edge,
                    });
                }
                (EdgeShape::Curve { interval, .. }, UseGeom::Pcurve { interval: p, .. })
                    if p != interval =>
                {
                    return Err(StructureCause::PcurveInterval {
                        face: id,
                        edge: u.edge,
                        sense: u.sense,
                    });
                }
                _ => {}
            }
            seen.push((u.edge, u.sense == Sense::Forward));
        }
    }
    seen.sort_unstable();
    if let Some(&(edge, forward)) = seen.windows(2).find_map(|w| match w {
        [a, b] if a == b => Some(a),
        _ => None,
    }) {
        let sense = if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        return Err(StructureCause::RepeatedUse {
            face: id,
            edge,
            sense,
        });
    }
    for u in face.loops.iter().flat_map(|l| &l.uses) {
        let fin = Fin::new(id, u.sense);
        let fins = t.adjacency.get(u.edge).map_or(&[][..], |a| &a.fins);
        match fins.iter().filter(|&&f| f == fin).count() {
            0 => {
                return Err(StructureCause::UseWithoutFin {
                    face: id,
                    edge: u.edge,
                    sense: u.sense,
                });
            }
            1 => {}
            _ => return Err(StructureCause::RepeatedFin { edge: u.edge, fin }),
        }
    }
    on.sort_unstable();
    on.dedup();
    if let Some(vertex) = on.windows(2).find_map(|w| match *w {
        [(a, _), (b, _)] if a == b => Some(a),
        _ => None,
    }) {
        return Err(StructureCause::VertexOnTwoLoops { face: id, vertex });
    }
    Ok(())
}

/// Disjoint sets over slots: a [`union_find`] list.
pub(crate) struct Sets(Vec<usize>);

impl Sets {
    pub(crate) fn new(n: usize) -> Self {
        Self((0..n).collect())
    }

    pub(crate) fn root(&mut self, i: usize) -> usize {
        union_find::root(&mut self.0, i)
    }

    /// Joins the sets of `a` and `b`; whether they were two.
    pub(crate) fn join(&mut self, a: usize, b: usize) -> bool {
        let (a, b) = (self.root(a), self.root(b));
        union_find::join(&mut self.0, a, b);
        a != b
    }
}

/// Each fin of the edge with the next, cyclically: the pairs that meet across a sector.
/// A collapsed edge has no length to turn about, so no radial order and no pairs: a pole's
/// single fin has its face on both sides.
fn radial(t: &Tables, id: EdgeId) -> impl Iterator<Item = (Fin, Fin)> + '_ {
    let collapsed = t
        .edges
        .get(id)
        .is_none_or(|e| e.shape == EdgeShape::Collapsed);
    let fins = match t.adjacency.get(id) {
        Some(a) if !collapsed => &a.fins[..],
        _ => &[][..],
    };
    fins.iter()
        .copied()
        .zip(fins.iter().copied().cycle().skip(1))
}

/// Every shell bounds something and is one piece. The pieces are face sides, wires and
/// lone vertices; two face sides are joined across an edge where they meet radially (the
/// sides [`structure`] checked), and any two pieces of one shell at a common vertex. The caller has
/// paid for [`SHELL_PASSES`]; `purse` hears the stop at the edges and faces.
fn shells(t: &Tables, purse: &mut Purse<'_>) -> Result<(), FinishCause> {
    let nf = t.faces.slots() * 2;
    let ne = t.edges.slots();
    let side_slot = |f: FaceId, side: FaceSide| f.index() * 2 + side as usize;
    let wire_slot = |e: EdgeId| nf + e.index();
    let lone_slot = |v: VertexId| nf + ne + v.index();
    let mut sets = Sets::new(nf + ne + t.vertices.slots());
    for (id, _) in t.edges.iter() {
        purse.look()?;
        for (fin, next) in radial(t, id) {
            sets.join(
                side_slot(fin.face, after(fin.sense)),
                side_slot(next.face, after(next.sense).other()),
            );
        }
    }
    // (shell, vertex, piece) for every piece at a vertex; pieces of one shell at one
    // vertex are joined.
    let mut at: Vec<(ShellId, VertexId, usize)> = Vec::new();
    for (id, face) in t.faces.iter() {
        purse.look()?;
        for side in FaceSide::BOTH {
            let shell = face.side(side);
            for u in face.loops.iter().flat_map(|l| &l.uses) {
                if let Some(e) = t.edges.get(u.edge) {
                    at.push((shell, e.start(u.sense), side_slot(id, side)));
                }
            }
        }
    }
    for (id, shell) in t.shells.iter() {
        for &e in &shell.wires {
            if let Some(edge) = t.edges.get(e) {
                for v in edge.ends {
                    at.push((id, v, wire_slot(e)));
                }
            }
        }
        for &v in &shell.lone_vertices {
            at.push((id, v, lone_slot(v)));
        }
    }
    at.sort_unstable();
    for w in at.windows(2) {
        if let [(s0, v0, a), (s1, v1, b)] = *w
            && (s0, v0) == (s1, v1)
        {
            sets.join(a, b);
        }
    }
    // The root of each shell's first piece; another root is a second piece.
    let mut root: Vec<Option<usize>> = vec![None; t.shells.slots()];
    let mut split: Option<ShellId> = None;
    let mut piece = |shell: ShellId, slot: usize, sets: &mut Sets| {
        let r = sets.root(slot);
        if let Some(seen) = root.get_mut(shell.index()) {
            match *seen {
                None => *seen = Some(r),
                Some(s) if s != r => split = Some(split.map_or(shell, |x| x.min(shell))),
                Some(_) => {}
            }
        }
    };
    for (id, face) in t.faces.iter() {
        purse.look()?;
        for side in FaceSide::BOTH {
            piece(face.side(side), side_slot(id, side), &mut sets);
        }
    }
    for (id, shell) in t.shells.iter() {
        for &e in &shell.wires {
            piece(id, wire_slot(e), &mut sets);
        }
        for &v in &shell.lone_vertices {
            piece(id, lone_slot(v), &mut sets);
        }
    }
    if let Some((shell, _)) = t
        .shells
        .iter()
        .find(|(s, _)| root.get(s.index()).is_none_or(Option::is_none))
    {
        return Err(FinishCause::Structure(StructureCause::EmptyShell { shell }));
    }
    match split {
        Some(shell) => Err(FinishCause::Structure(StructureCause::ShellNotConnected {
            shell,
        })),
        None => Ok(()),
    }
}

/// Every region but the outside has a shell, and so does the outside once any region has.
fn regions(t: &Tables) -> Result<(), StructureCause> {
    let mut has = vec![false; t.regions.slots()];
    for (_, shell) in t.shells.iter() {
        if let Some(h) = has.get_mut(shell.region.index()) {
            *h = true;
        }
    }
    let any = has.iter().any(|&h| h);
    let bare = t.regions.iter().find(|(id, _)| {
        let h = has.get(id.index()).copied().unwrap_or(false);
        !h && (*id != RegionId::OUTSIDE || any)
    });
    match bare {
        Some((region, _)) => Err(StructureCause::RegionWithoutShell { region }),
        None => Ok(()),
    }
}

/// Caller-provided scope for independent geometry checks.
pub type Schedule<'a> = dyn Fn(usize, &(dyn Fn(usize) + Sync)) + 'a;
