// Written for solidcorex. Apache-2.0.
//! Sheets that close on their own beside a solid (row PF11389): each closed set of sheet faces
//! joined to no solid is made one, as the same sheets are with no solid among the operands, and
//! whatever else is left open. The pin's `StitchFaces` does the same: it sets every region's void
//! flag by nesting, a solid among the bodies or not.
//!
//! A set is read by itself, not by its operand: a face that came in one body with a solid closes
//! with loose faces as if it came alone. Only a sheet that was closed as it came, in a body with
//! material, was given so and stays the sheet it is ([`rims`]).
//!
//! The units, their signs and how they nest in each other are [`Build::solid`]'s. What is new is
//! where they lie against everything else, for a solid that was given stays what it was:
//!
//! - a unit in a void of a solid is material in that void: its outer side is the void's;
//! - a unit in a solid's material is [`NestingPending::Buried`]: filled it would count that
//!   material twice, and a cavity would take from a solid that was given whole. The pin counts it
//!   twice;
//! - anything else in the material the units get (a solid, an open sheet, a lone vertex, a wire)
//!   is buried by it, refused by the same name. The pin refuses it too. In an odd number of
//!   units it is in material; in an even one it stands in a cavity, whose region it gets.
//!
//! In is decided by every vertex: one proved outside says the two are at most in each other's
//! way, which a stitch leaves to the check, as it does for two solids. A vertex on the other's
//! faces says nothing, so sheets that stand on a solid fill; where no vertex says anything the
//! answer is [`NestingPending::Touching`]. A solid is read by its own faces, not by the sheets
//! its body came with. A wire is clear of a unit's faces along all of it, or is not decided.
//!
//! Of several cavities about one thing the inmost has it. A box is only an enclosure and says
//! nothing of that: among units it is read off their nesting, and between voids of given solids,
//! or units in different voids, by which lies in which, each way; where that is not one inside
//! the other the answer is [`NestingPending::Unclear`].

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Draft, Drafting, EdgeShape, Entity, Face, FaceId, RegionId, ShellId, ShellRecord,
    VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::units::Resolution;

use super::fill::{connected, is_sheet};
use super::loose::{Loose, box_floor, place_of};
use super::{Plan, Unit, finish_defect, label, lost, paid_box, pay, pay_face, pay_new, unit_alone};
use crate::error::{NestingPending, StitchError, StitchUnsupported, too_large};
use crate::report::{Left, OneSided};
use crate::stitch::Build;

/// One step of a walk: the stop asked, a unit paid.
fn step(budget: &mut Budget, stop: &Stop) -> Result<(), StitchError> {
    pay(1, budget, stop)
}

/// Where a set of faces is: read once, asked against everything.
struct Spread {
    /// Its vertices, ascending.
    corners: Vec<VertexId>,
    bx: Extent3d,
}

impl Spread {
    /// Whether a vertex lies past `outer`, the box of closed faces, by more than it may stand
    /// from its own: the set is then outside them, or crosses them ([`super::past`]).
    fn past(
        &self,
        body: &Brep,
        outer: &Extent3d,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, StitchError> {
        for &v in &self.corners {
            step(budget, stop)?;
            let v = body.vertex(v).ok_or_else(lost)?;
            if box_floor(outer, v.point()) > scx_brep::need::reach(v.accuracy(), res) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// What stands beside the units, each with the unit whose cavity it is in, if it is in one.
struct Homes {
    /// By set.
    sets: Vec<Option<usize>>,
    loose: Vec<(Loose, Option<usize>)>,
}

/// A connected set of faces, as [`closed_sheets`] reads it.
struct Set {
    faces: Vec<FaceId>,
    /// Sheet faces, every curve edge of two fins.
    closed: bool,
    /// Not all of them were given closed.
    made: bool,
}

/// The faces of the sets of sheet faces of `d` that close on their own, every curve edge of two
/// fins, ascending; and every other connected set. A set of faces that were all `given` closed
/// stays with the others.
fn closed_sheets(
    d: &Draft,
    given: impl Fn(FaceId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<FaceId>, Vec<Unit>), StitchError> {
    let mut set = connected(d, budget, stop)?;
    let mut sets: BTreeMap<usize, Set> = BTreeMap::new();
    for f in d.faces().map(Face::id) {
        step(budget, stop)?;
        let s = sets
            .entry(union_find::root(&mut set, f.index()))
            .or_insert_with(|| Set {
                faces: Vec::new(),
                closed: true,
                made: false,
            });
        s.faces.push(f);
        s.closed &= is_sheet(d, f)?;
        s.made |= !given(f);
    }
    for e in d.edges() {
        step(budget, stop)?;
        let mut fins = e.fins();
        let Some(first) = fins.next() else { continue };
        if matches!(e.shape(), Some(EdgeShape::Curve { .. })) && fins.count() != 1 {
            let root = union_find::root(&mut set, first.face.index());
            sets.get_mut(&root).ok_or_else(lost)?.closed = false;
        }
    }
    let (mut own, mut others) = (Vec::new(), Vec::new());
    for s in sets.into_values() {
        if s.closed && s.made {
            own.extend(s.faces);
        } else {
            others.push(Unit {
                // read by no caller: the set is boxed and its vertices read
                shell: ShellId::from_raw(0),
                faces: s.faces.into_iter().map(|f| (f, false)).collect(),
            });
        }
    }
    own.sort_unstable();
    Ok((own, others))
}

/// The faces of `sheet` with an open edge, where it has material: the others of its sheets were
/// closed as they came. `None` without material, where nothing is told apart.
pub(crate) fn rims(
    sheet: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<FaceId>>, StitchError> {
    if !has_solid(sheet) {
        return Ok(None);
    }
    let mut out = BTreeSet::new();
    for e in sheet.edges() {
        step(budget, stop)?;
        let mut fins = e.fins();
        if let (EdgeShape::Curve { .. }, Some(fin), None) = (e.shape(), fins.next(), fins.next()) {
            out.insert(fin.face);
        }
    }
    Ok(Some(out))
}

fn two_sided(f: &Face<'_, scx_brep::Finished>) -> bool {
    let [front, back] = f.record().sides;
    front != back
}

/// `solid` without the sheets that no material of it is joined to, its ids kept.
fn solid_part<'a>(
    solid: &'a Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Cow<'a, Brep>, StitchError> {
    // every slot, one of a face long gone too: the walks pass it, and the table below has a place
    // for it
    pay(solid.face_slots(), budget, cx.stop)?;
    if solid.faces().all(|f| two_sided(&f)) {
        return Ok(Cow::Borrowed(solid));
    }
    let mut set: Vec<usize> = (0..solid.face_slots()).collect();
    for e in solid.edges() {
        step(budget, cx.stop)?;
        let mut fins = e.fins();
        let Some(first) = fins.next() else { continue };
        for fin in fins {
            step(budget, cx.stop)?;
            union_find::join(&mut set, first.face.index(), fin.face.index());
        }
    }
    let of: BTreeSet<usize> = solid
        .faces()
        .filter(two_sided)
        .map(|f| union_find::root(&mut set, f.id().index()))
        .collect();
    let faces: Vec<FaceId> = solid
        .faces()
        .map(Face::id)
        .filter(|f| of.contains(&union_find::root(&mut set, f.index())))
        .collect();
    for &f in &faces {
        pay_face(solid.face(f).ok_or_else(lost)?.record(), budget, cx.stop)?;
    }
    let mut read = |f: Face<'_, Drafting<'_>>| pay_new(f, budget, cx.stop);
    let (part, _) = crate::single::piece(solid, &faces, false, true, &mut read, cx)?;
    Ok(Cow::Owned(part))
}

/// The box of the faces of `b`; `None` where there is none or one has no box.
fn box_of(b: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Option<Extent3d>, StitchError> {
    let mut bx: Option<Extent3d> = None;
    for f in b.faces() {
        let Some(own) = paid_box(f, budget, stop)? else {
            return Ok(None);
        };
        bx = Some(bx.map_or(own, |b| b.union(own)));
    }
    Ok(bx)
}

/// The vertices of the faces of `b` with a side in `region`, ascending.
fn walls_of(
    b: &Brep,
    region: RegionId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<VertexId>, StitchError> {
    let mut out = Vec::new();
    for f in b.faces() {
        step(budget, stop)?;
        let on = |s: ShellId| b.shell(s).is_some_and(|s| s.record().region == region);
        if !f.record().sides.into_iter().any(on) {
            continue;
        }
        pay_face(f.record(), budget, stop)?;
        for use_ in f.record().loops.iter().flat_map(|l| &l.uses) {
            out.extend(b.edge(use_.edge).ok_or_else(lost)?.ends());
        }
    }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

/// The one of `all` that lies in every other, `lies(a, b)` telling whether `a` is in `b`: each
/// lies in the next, or `None`.
fn inmost<T: Copy>(
    all: &[T],
    mut lies: impl FnMut(T, T) -> Result<bool, StitchError>,
) -> Result<Option<T>, StitchError> {
    let Some((&first, rest)) = all.split_first() else {
        return Ok(None);
    };
    let mut best = first;
    for &x in rest {
        match (lies(x, best)?, lies(best, x)?) {
            (true, false) => best = x,
            (false, true) => {}
            _ => return Ok(None),
        }
    }
    Ok(Some(best))
}

impl Build<'_> {
    /// Makes every closed set of sheet faces that no solid is joined to a solid (see the
    /// [module](self)); `left` is the edge stage's report. Whether there was one.
    ///
    /// # Errors
    ///
    /// As [`Build::solid`] for the sets' signs and nesting, and [`StitchUnsupported::Nesting`]
    /// for one in a solid's material or with something in it.
    pub(crate) fn fill_beside(
        &mut self,
        left: &[Left],
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<bool, StitchError> {
        let stop = cx.stop;
        let given = |f: FaceId| {
            let (operand, f) = self.name_face(f);
            matches!(self.given_rims.get(operand.index()), Some(Some(rims)) if !rims.contains(&f))
        };
        let (mut own, mut others) = closed_sheets(&self.draft, given, budget, stop)?;
        // A one-sided set is no solid's boundary: where it was asked for it stays the sheet it is, and
        // the other sets are made solids beside it.
        if self.one_sided == OneSided::Sew && !own.is_empty() {
            let (sides, _) = self.faces_in_sets(budget, stop)?;
            let (two, one): (Vec<_>, Vec<_>) = own.into_iter().partition(|f| sides.contains_key(f));
            own = two;
            if !one.is_empty() {
                others.push(Unit {
                    // read by no caller, as in [`closed_sheets`]
                    shell: ShellId::from_raw(0),
                    faces: one.into_iter().map(|f| (f, false)).collect(),
                });
            }
        }
        if own.is_empty() {
            return Ok(false);
        }
        // A shell the units share with what stays a sheet, a wire or a lone vertex stays theirs.
        let mut kept: BTreeSet<ShellId> = BTreeSet::new();
        for &(f, _) in others.iter().flat_map(|u| &u.faces) {
            step(budget, stop)?;
            kept.extend(self.draft.face(f).ok_or_else(lost)?.record().sides);
        }
        for s in self.draft.shells() {
            step(budget, stop)?;
            if Loose::in_shell(s.record()).next().is_some() {
                kept.insert(s.id());
            }
        }
        pay(own.len(), budget, stop)?;
        let units = self.units(own.into_iter(), left, budget, stop)?;
        // perf: a trial body is finished to take the signs and the points on (row PF11389)
        for f in self.draft.faces() {
            pay_face(f.record(), budget, stop)?;
        }
        let mut plan = Plan::trivial(units.len());
        let mut trial = self.draft.clone();
        let made = label(&mut trial, &units, &plan, kept.clone())?;
        let (body, _) = trial.finish_unoriented(cx.doc).map_err(finish_defect)?;
        let spread = self.spread(&body, &units, budget, stop)?;
        plan.base = self.placed(&body, &units, &spread, budget, cx)?;
        let plan = self.plan(&body, &units, (&made, plan), cx, budget)?;
        let homes = self.buries_nothing(&body, (&units, &spread), &others, &plan, cx, budget)?;
        let made = label(&mut self.draft, &units, &plan, kept)?;
        self.keep_on_wall(&plan);
        self.rehouse(&others, &homes, &plan, &made, budget, stop)?;
        Ok(true)
    }

    /// Puts what stands in a cavity of the units in that cavity's region. A draft's shell may still
    /// be in pieces: where its faces part ways it is split.
    fn rehouse(
        &mut self,
        others: &[Unit],
        homes: &Homes,
        plan: &Plan,
        made: &[(RegionId, ShellId)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), StitchError> {
        let d = &self.draft;
        // Where what is in `shell` goes from there, by the unit whose cavity has it: a solid's
        // own shells, inside it, stay.
        let to = |shell: ShellId, home: Option<usize>| -> Result<Option<RegionId>, StitchError> {
            let Some(k) = home else { return Ok(None) };
            let own = d.shell(shell).ok_or_else(lost)?.record().region;
            let base = *plan.base.get(k).ok_or_else(lost)?;
            let cavity = made.get(k).ok_or_else(lost)?.0;
            Ok((own == base || own == RegionId::OUTSIDE).then_some(cavity))
        };
        let mut moved: BTreeMap<ShellId, BTreeMap<Option<RegionId>, Vec<FaceId>>> = BTreeMap::new();
        for (o, &home) in others.iter().zip(&homes.sets) {
            for &(f, _) in &o.faces {
                step(budget, stop)?;
                let [front, back] = d.face(f).ok_or_else(lost)?.record().sides;
                for shell in core::iter::once(front).chain((back != front).then_some(back)) {
                    let to = to(shell, home)?;
                    let of = moved.entry(shell).or_default().entry(to).or_default();
                    of.push(f);
                }
            }
        }
        let at: BTreeMap<Loose, Option<usize>> = homes.loose.iter().copied().collect();
        for s in d.shells() {
            step(budget, stop)?;
            for x in Loose::in_shell(s.record()) {
                step(budget, stop)?;
                let to = to(s.id(), at.get(&x).copied().flatten())?;
                moved.entry(s.id()).or_default().entry(to).or_default();
            }
        }
        for (shell, parts) in moved {
            let whole = parts.len() == 1;
            for (to, faces) in parts {
                let Some(region) = to else { continue };
                if whole {
                    self.draft.shell_mut(shell).ok_or_else(lost)?.region = region;
                    continue;
                }
                let new = self.draft.add_shell(ShellRecord::new(region));
                let new = new.map_err(too_large)?;
                for f in faces {
                    for side in &mut self.draft.face_mut(f).ok_or_else(lost)?.sides {
                        if *side == shell {
                            *side = new;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Each set's vertices and box, in `body`.
    fn spread(
        &self,
        body: &Brep,
        sets: &[Unit],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Spread>, StitchError> {
        let mut out = Vec::with_capacity(sets.len());
        for u in sets {
            let mut bx: Option<Extent3d> = None;
            let mut corners = Vec::new();
            for &(f, _) in &u.faces {
                let face = body.face(f).ok_or_else(lost)?;
                let own = paid_box(face, budget, stop)?.ok_or_else(|| self.face_query(f))?;
                bx = Some(bx.map_or(own, |b| b.union(own)));
                for use_ in face.record().loops.iter().flat_map(|l| &l.uses) {
                    corners.extend(body.edge(use_.edge).ok_or_else(lost)?.ends());
                }
            }
            corners.sort_unstable();
            corners.dedup();
            out.push(Spread {
                corners,
                bx: bx.ok_or_else(lost)?,
            });
        }
        Ok(out)
    }

    /// The draft's region each unit lies in, by the solids as they were given: the inmost void
    /// of a solid that has it, the outside where none has.
    fn placed(
        &self,
        body: &Brep,
        units: &[Unit],
        spread: &[Spread],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Vec<RegionId>, StitchError> {
        let (res, stop) = (body.resolution(), cx.stop);
        // The voids each is in, and the solids they are of.
        let mut voids: Vec<Vec<(usize, RegionId)>> = vec![Vec::new(); units.len()];
        let mut parts: BTreeMap<usize, Cow<'_, Brep>> = BTreeMap::new();
        for (i, solid) in self.sheets.iter().enumerate() {
            step(budget, stop)?;
            if !has_solid(solid) {
                continue;
            }
            let all = box_of(solid, budget, stop)?.ok_or_else(lost)?;
            let mut read: Option<(Cow<'_, Brep>, Extent3d)> = None;
            for (k, (s, voids)) in spread.iter().zip(&mut voids).enumerate() {
                step(budget, stop)?;
                if all.are_disjoint(&s.bx, 0.0) {
                    continue;
                }
                if read.is_none() {
                    let part = solid_part(solid, budget, cx)?;
                    let bx = match &part {
                        Cow::Borrowed(_) => all,
                        Cow::Owned(b) => box_of(b, budget, stop)?.ok_or_else(lost)?,
                    };
                    read = Some((part, bx));
                }
                let (part, outer) = read.as_ref().ok_or_else(lost)?;
                if s.past(body, outer, res, budget, stop)? {
                    continue;
                }
                let r = self.region_about(part, body, (units, k), s, budget, stop)?;
                if r != RegionId::OUTSIDE {
                    voids.push((i, r));
                }
            }
            if let Some((part, _)) = read {
                parts.insert(i, part);
            }
        }
        // Whether one void lies in another, all that stands about it.
        let mut known: BTreeMap<[(usize, RegionId); 2], bool> = BTreeMap::new();
        let mut out = Vec::with_capacity(units.len());
        for (k, voids) in voids.iter().enumerate() {
            let (operand, face) = self.first_face(units, k)?;
            let at = (operand, Entity::Face(face));
            let own = *spread
                .get(k)
                .and_then(|s| s.corners.first())
                .ok_or_else(lost)?;
            let best = inmost(voids, |a, b| {
                step(budget, stop)?;
                if let Some(&is) = known.get(&[a, b]) {
                    return Ok(is);
                }
                let part = |i: usize| parts.get(&i).map(Cow::as_ref).ok_or_else(lost);
                let (inner, outer) = (part(a.0)?, part(b.0)?);
                let mut told = None;
                for v in walls_of(inner, a.1, budget, stop)? {
                    step(budget, stop)?;
                    // a failure is named by the unit whose place is asked
                    let r = place_of(outer, inner, v, budget, stop)
                        .map_err(|e| self.nesting_error(e, at, own))?;
                    if let Some(r) = r {
                        told = Some(r == b.1);
                        if r != b.1 {
                            break;
                        }
                    }
                }
                let is = told.ok_or_else(|| nesting(at, NestingPending::Touching))?;
                known.insert([a, b], is);
                Ok(is)
            })?;
            out.push(match best {
                None if voids.is_empty() => RegionId::OUTSIDE,
                None => return Err(nesting(at, NestingPending::Unclear)),
                Some((0, r)) => r,
                Some(x) => *self.region_at.get(&x).ok_or_else(lost)?,
            });
        }
        Ok(out)
    }

    /// The region of `solid` that is no material and has a vertex of unit `k` in it.
    fn region_about(
        &self,
        solid: &Brep,
        body: &Brep,
        (units, k): (&[Unit], usize),
        spread: &Spread,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<RegionId, StitchError> {
        let (operand, face) = self.first_face(units, k)?;
        let at = (operand, Entity::Face(face));
        let mut why = NestingPending::Touching;
        for &v in &spread.corners {
            step(budget, stop)?;
            match place_of(solid, body, v, budget, stop)
                .map_err(|e| self.nesting_error(e, at, v))?
            {
                Some(r) if !solid.region(r).ok_or_else(lost)?.is_solid() => return Ok(r),
                Some(_) => why = NestingPending::Buried,
                None => {}
            }
        }
        Err(nesting(at, why))
    }

    /// The unit each set of `others`, each lone vertex and each wire is in the cavity of, the
    /// inmost that has it, if one has. Refuses where one is in the material `plan` gives the
    /// units.
    fn buries_nothing(
        &self,
        body: &Brep,
        (units, spread): (&[Unit], &[Spread]),
        others: &[Unit],
        plan: &Plan,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Homes, StitchError> {
        let (res, stop) = (body.resolution(), cx.stop);
        let inner = self.spread(body, others, budget, stop)?;
        let mut loose = Vec::new();
        for s in body.shells() {
            step(budget, stop)?;
            for x in Loose::in_shell(s.record()) {
                step(budget, stop)?;
                let bx = x
                    .bounding_box(body)
                    .ok_or_else(|| self.loose_pending(x, NestingPending::Unclear))?;
                loose.push((x, bx));
            }
        }
        // The units each lies in: in an odd number it is in material.
        let mut sets_in: Vec<Vec<usize>> = vec![Vec::new(); others.len()];
        let mut loose_in: Vec<Vec<usize>> = vec![Vec::new(); loose.len()];
        for (k, outer) in spread.iter().enumerate() {
            let read =
                |budget: &mut Budget| unit_alone(body, units, k, plan, *cx.doc, budget, stop);
            let mut alone = None;
            for ((o, own), within) in others.iter().zip(&inner).zip(&mut sets_in) {
                step(budget, stop)?;
                if outer.bx.are_disjoint(&own.bx, 0.0)
                    || own.past(body, &outer.bx, res, budget, stop)?
                {
                    continue;
                }
                if alone.is_none() {
                    alone = Some(read(budget)?);
                }
                let (alone, region) = alone.as_ref().ok_or_else(lost)?;
                if self.all_within(alone, *region, body, (o, own), budget, stop)? {
                    within.push(k);
                }
            }
            for ((x, own), within) in loose.iter().zip(&mut loose_in) {
                step(budget, stop)?;
                if outer.bx.are_disjoint(own, 0.0) {
                    continue;
                }
                if alone.is_none() {
                    alone = Some(read(budget)?);
                }
                let (alone, region) = alone.as_ref().ok_or_else(lost)?;
                if self.stands_in(alone, *region, body, *x, budget, stop)? {
                    within.push(k);
                }
            }
        }
        if let Some(o) = sets_in.iter().position(|w| w.len() % 2 == 1) {
            let (operand, face) = self.first_face(others, o)?;
            return Err(nesting(
                (operand, Entity::Face(face)),
                NestingPending::Buried,
            ));
        }
        if let Some(((x, _), _)) = loose.iter().zip(&loose_in).find(|(_, w)| w.len() % 2 == 1) {
            return Err(self.loose_pending(*x, NestingPending::Buried));
        }
        let mut known: BTreeMap<[usize; 2], bool> = BTreeMap::new();
        let mut home =
            |within: &[usize]| -> Result<Result<Option<usize>, NestingPending>, StitchError> {
                let Some(tops) = deepest(within, plan, budget, stop)? else {
                    return Ok(Err(NestingPending::Unclear));
                };
                // Tops of different voids: which of them the other lies in.
                let best = inmost(&tops, |a, b| {
                    step(budget, stop)?;
                    if let Some(&is) = known.get(&[a, b]) {
                        return Ok(is);
                    }
                    let (alone, region) = unit_alone(body, units, b, plan, *cx.doc, budget, stop)?;
                    let is = self.held(&alone, region, body, units, a, budget, stop)?;
                    known.insert([a, b], is);
                    Ok(is)
                })?;
                let Some(k) = best else {
                    return Ok(if within.is_empty() {
                        Ok(None)
                    } else {
                        Err(NestingPending::Unclear)
                    });
                };
                // A cavity is no material.
                let depth = *plan.depth.get(k).ok_or_else(lost)?;
                Ok(if depth % 2 == 1 {
                    Ok(Some(k))
                } else {
                    Err(NestingPending::Buried)
                })
            };
        let mut homes = Homes {
            sets: Vec::with_capacity(others.len()),
            loose: Vec::with_capacity(loose.len()),
        };
        for (o, within) in sets_in.iter().enumerate() {
            homes.sets.push(match home(within)? {
                Ok(k) => k,
                Err(why) => {
                    let (operand, face) = self.first_face(others, o)?;
                    return Err(nesting((operand, Entity::Face(face)), why));
                }
            });
        }
        for (&(x, _), within) in loose.iter().zip(&loose_in) {
            let k = home(within)?.map_err(|why| self.loose_pending(x, why))?;
            homes.loose.push((x, k));
        }
        Ok(homes)
    }

    /// Whether every vertex of the set that tells a side is in the solid `region` of `alone`.
    fn all_within(
        &self,
        alone: &Brep,
        region: RegionId,
        body: &Brep,
        (u, spread): (&Unit, &Spread),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, StitchError> {
        let &(f, _) = u.faces.first().ok_or_else(lost)?;
        let (operand, face) = self.name_face(f);
        let at = (operand, Entity::Face(face));
        let mut told = false;
        for &v in &spread.corners {
            step(budget, stop)?;
            match place_of(alone, body, v, budget, stop)
                .map_err(|e| self.nesting_error(e, at, v))?
            {
                Some(r) if r != region => return Ok(false),
                Some(_) => told = true,
                None => {}
            }
        }
        if told {
            Ok(true)
        } else {
            Err(nesting(at, NestingPending::Touching))
        }
    }
}

/// Of the units `within`, all that hold one thing, the deepest of each void they lie in, by the
/// nesting in `plan`; `None` where those of one void are not that one and all that hold it.
fn deepest(
    within: &[usize],
    plan: &Plan,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<usize>>, StitchError> {
    let mut by_void: BTreeMap<RegionId, BTreeSet<usize>> = BTreeMap::new();
    for &k in within {
        step(budget, stop)?;
        let base = *plan.base.get(k).ok_or_else(lost)?;
        by_void.entry(base).or_default().insert(k);
    }
    let mut out = Vec::with_capacity(by_void.len());
    for all in by_void.into_values() {
        let top = all.iter().copied().max_by_key(|&k| plan.depth.get(k));
        let top = top.ok_or_else(lost)?;
        let (mut about, mut n) = (Some(top), 0_usize);
        while let Some(k) = about {
            step(budget, stop)?;
            if !all.contains(&k) {
                return Ok(None);
            }
            n += 1;
            about = *plan.parent.get(k).ok_or_else(lost)?;
        }
        if n != all.len() {
            return Ok(None);
        }
        out.push(top);
    }
    Ok(Some(out))
}

fn has_solid(b: &Brep) -> bool {
    b.regions().any(scx_brep::Region::is_solid)
}

fn nesting((operand, at): (scx_brep::Operand, Entity), why: NestingPending) -> StitchError {
    StitchError::Unsupported(StitchUnsupported::Nesting { operand, at, why })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use std::sync::Arc;

    use super::super::{ask_box, ask_read};
    use super::*;
    use scx_brep::op::PlainCx;
    use scx_brep::{
        Document, EdgeGeom, EdgeId, EdgeUse, FaceRecord, LoopRecord, UseGeom, VertexRecord,
    };
    use scx_curve::{Chart, ChartKind, Curve, Curve2, OnChart};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Extrusion, Plane, Procedural, Surface};

    /// Every walk here goes by [`step`] and [`pay`]: each asks the stop, then pays.
    #[test]
    fn a_walk_stops_and_runs_out_at_once() {
        let stop = Stop::new();
        let mut budget = Budget::new(3);
        assert!((0..3).all(|_| step(&mut budget, &stop).is_ok()));
        assert!(matches!(
            step(&mut budget, &stop),
            Err(StitchError::Exhausted { limit: 3 })
        ));
        stop.set();
        let mut budget = Budget::unlimited();
        assert!(matches!(
            step(&mut budget, &stop),
            Err(StitchError::Cancelled)
        ));
        assert!(matches!(
            pay(9, &mut budget, &stop),
            Err(StitchError::Cancelled)
        ));
        assert_eq!(budget.used(), 0);
    }
    /// What had been asked for when `limit` ran out in `f`, the charge it ran out on included.
    fn out_of(limit: u64, f: impl FnOnce(&mut Budget) -> Result<(), StitchError>) -> u64 {
        let mut budget = Budget::new(limit);
        assert!(matches!(f(&mut budget), Err(StitchError::Exhausted { .. })));
        budget.used()
    }

    /// A page of one square about `n` edges is asked nothing before its whole outline is paid
    /// for; and the pages round one spine are paid and the stop asked at each, the table of all
    /// of them before it is made.
    #[test]
    fn a_long_outline_and_a_long_spine_are_paid_for_first() {
        let plane = || Surface::Plane(Plane::new(Frame::WORLD));
        let on = |e: EdgeId| EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::ORIGIN));
        let shell = ShellId::from_raw(0);
        let stop = Stop::new();
        let long = FaceRecord::new(
            plane(),
            [shell; 2],
            vec![LoopRecord::new(vec![on(EdgeId::from_raw(0)); 5000])],
        );
        // the charge that runs out is for the whole outline, asked before any of it is read
        assert_eq!(out_of(5000, |b| pay_face(&long, b, &stop)), 5002);
        assert!(pay_face(&long, &mut Budget::new(5002), &stop).is_ok());

        let mut d = Draft::new();
        let v = d.add_vertex(VertexRecord::new(Point3::ORIGIN)).unwrap();
        let e = d
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
            .unwrap();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let n = 1000_u64;
        for _ in 0..n {
            d.add_face(FaceRecord::new(
                plane(),
                [shell; 2],
                vec![LoopRecord::new(vec![on(e)])],
            ))
            .unwrap();
        }
        // the faces, the table, the edge and its other fins
        let whole = 3 * n;
        assert!(connected(&d, &mut Budget::new(whole), &stop).is_ok());
        // out while faces are counted, before the table, and in the middle of the fins
        for (limit, used) in [(n - 1, n), (n + 1, 2 * n), (whole - 9, whole - 8)] {
            let run = |b: &mut Budget| connected(&d, b, &stop).map(drop);
            assert_eq!(out_of(limit, run), used);
        }
        stop.set();
        let mut budget = Budget::unlimited();
        assert!(matches!(
            connected(&d, &mut budget, &stop),
            Err(StitchError::Cancelled)
        ));
        assert!(matches!(
            pay_face(&long, &mut budget, &stop),
            Err(StitchError::Cancelled)
        ));
        assert_eq!(budget.used(), 0);
    }

    /// A side of a sheet: its curve in uv, in space, and its ends.
    type Side = (Curve2, Curve, [Point3; 2]);

    /// A body of one sheet over `surface`, its one loop the `sides` in turn: each with its curve in
    /// uv and in space over `0..1`, from the first end to the second.
    fn sheet(surface: Surface, sides: Vec<Side>) -> Brep {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let at: Vec<VertexId> = sides
            .iter()
            .map(|(_, _, [p, _])| d.add_vertex(VertexRecord::new(*p)).unwrap())
            .collect();
        let mut uses = Vec::new();
        for (k, (pcurve, curve, _)) in sides.into_iter().enumerate() {
            let shape = EdgeShape::Curve {
                curve,
                interval: over,
            };
            let ends = [at[k], at[(k + 1) % at.len()]];
            let e = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
            let on = UseGeom::Pcurve {
                curve: pcurve,
                interval: over,
            };
            uses.push(EdgeUse::new(e, Sense::Forward, on));
        }
        d.add_face(FaceRecord::new(
            surface,
            [shell; 2],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
        d.finish(&Document::default()).unwrap().0
    }

    fn spline<const D: usize>(degree: usize, points: Vec<[f64; D]>) -> Arc<NurbsCurve<D>> {
        let spans = points.len() - degree;
        let inner = (1..spans).map(|k| k as f64 / spans as f64);
        let ends = |x: f64| core::iter::repeat_n(x, degree + 1);
        let knots = ends(0.0).chain(inner).chain(ends(1.0)).collect();
        let knots = KnotVector::new(degree, knots).unwrap();
        Arc::new(NurbsCurve::new(knots, points, None).unwrap())
    }

    /// A strip `4e-5` wide on a plane between two waves of three cubics, eight uses in all: the sign
    /// of its area takes thousands of parts of them.
    fn thin_wave() -> Brep {
        let side = |points: Vec<[f64; 2]>| {
            let up = points.iter().map(|&[x, y]| [x, y, 0.0]).collect::<Vec<_>>();
            let ends = [up[0], up[up.len() - 1]].map(|[x, y, z]| Point3::new(x, y, z));
            let degree = points.len() - 1;
            let on = Curve2::Nurbs(spline(degree, points));
            (on, Curve::Nurbs(spline(degree, up)), ends)
        };
        let gap = 4e-5;
        let piece = |k: u32, up: f64| {
            let x = 600.0 * f64::from(k);
            vec![
                [x, up],
                [x + 200.0, up + 200.0],
                [x + 400.0, up - 200.0],
                [x + 600.0, up],
            ]
        };
        let mut sides: Vec<_> = (0..3).map(|k| side(piece(k, 0.0))).collect();
        sides.push(side(vec![[1800.0, 0.0], [1800.0, gap]]));
        sides.extend((0..3).rev().map(|k| {
            let mut back = piece(k, gap);
            back.reverse();
            side(back)
        }));
        sides.push(side(vec![[0.0, gap], [0.0, 0.0]]));
        sheet(Surface::Plane(Plane::new(Frame::WORLD)), sides)
    }

    /// A square of four lines on a line of 400 spans drawn along `y`: the surface holds what the
    /// outline doesn't show.
    fn drawn_square() -> Brep {
        let line = (0..=400_u32).map(|k| [2.0 + f64::from(k) / 400.0, 0.0, 0.0]);
        let line = Curve::Nurbs(spline(1, line.collect()));
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let drawn = Extrusion::new(&line, unit, Vec3::Y, unit).unwrap();
        let drawn = Surface::Procedural(Arc::new(Procedural::new(drawn).unwrap()));
        let at = [[0.25, 0.25], [0.75, 0.25], [0.75, 0.75], [0.25, 0.75]];
        let sides = (0..4).map(|k| {
            let ends = [at[k], at[(k + 1) % 4]];
            let up = ends.map(|[u, v]| [2.0 + u, v, 0.0]);
            (
                Curve2::Nurbs(spline(1, ends.to_vec())),
                Curve::Nurbs(spline(1, up.to_vec())),
                up.map(|[x, y, z]| Point3::new(x, y, z)),
            )
        });
        sheet(drawn, sides.collect())
    }

    /// What makes a sheet, the least asked past its outline, and the least number of charges.
    type Cold = (fn() -> Brep, usize, usize);

    /// The box of a face nothing has read before is paid for as it is made, however few uses the
    /// face has: a thin strip's area part by part, and all a drawn surface holds before it is read.
    /// Whatever charge a grant ends or a stop is set at, no more is asked; the next read, and one
    /// of a box at hand, is asked the whole again.
    #[test]
    fn a_box_is_paid_for_before_it_is_made() {
        // the charges of one read, and whether it ended by the stop set at the `halt`th
        let read = |b: &Brep, halt: usize| {
            let (stop, mut asked) = (Stop::new(), Vec::new());
            let mut budget = Budget::unlimited();
            let got = ask_box(b.faces().next().unwrap(), &mut |n| {
                asked.push(n);
                if asked.len() == halt {
                    stop.set();
                }
                pay(n, &mut budget, &stop)
            });
            let ended = matches!(got, Err(StitchError::Cancelled));
            assert!(ended || got.unwrap().is_some());
            (asked, ended)
        };
        let cases: [Cold; 2] = [(thin_wave, 3000, 1000), (drawn_square, 800, 1)];
        for (make, least, charges) in cases {
            let cold = make();
            let (asked, ended) = read(&cold, 0);
            let whole: usize = asked.iter().sum();
            let mut outline = Budget::unlimited();
            let face = cold.faces().next().unwrap();
            pay_face(face.record(), &mut outline, &Stop::new()).unwrap();
            let outline = usize::try_from(outline.used()).unwrap();
            assert!(!ended && whole >= outline + least, "{whole} {outline}");
            assert!(asked.len() > charges);
            // at hand it costs the same
            assert_eq!(read(&cold, 0).0.iter().sum::<usize>(), whole);

            let n = asked.len();
            for halt in [1, n / 2, n - 1, n] {
                let b = make();
                assert_eq!(read(&b, halt), (asked[..halt].to_vec(), true));
                let (again, ended) = read(&b, 0);
                assert!(!ended && again.iter().sum::<usize>() == whole);
                // a boundary not read to its end is not kept
                assert!(charges == 1 || again == asked);
            }
            let whole = whole as u64;
            for limit in [outline as u64, whole / 2, whole - 1] {
                let b = make();
                let f = b.faces().next().unwrap();
                let used = out_of(limit, |g| paid_box(f, g, &Stop::new()).map(drop));
                assert!(used <= whole, "{used} {whole}");
            }
            let b = make();
            let f = b.faces().next().unwrap();
            let got = paid_box(f, &mut Budget::new(whole), &Stop::new());
            assert!(got.unwrap().is_some());
        }
    }

    /// A draft keeps nothing read of a face it is given: a face read before, put in one again, is
    /// paid for as one never read, part by part, but for its outline. So is each copy made to be
    /// asked by itself, before it is finished.
    #[test]
    fn a_copy_s_box_is_paid_for_before_the_copy_is_finished() {
        let doc = Document::default();
        let whole = |b: &Brep| {
            let mut budget = Budget::unlimited();
            let f = b.faces().next().unwrap();
            assert!(paid_box(f, &mut budget, &Stop::new()).unwrap().is_some());
            budget.used()
        };
        for (make, least) in [(thin_wave as fn() -> Brep, 3000), (drawn_square, 800)] {
            let warm = make();
            let whole = whole(&warm);
            let source = warm.faces().next().unwrap();
            let mut outline = Budget::unlimited();
            pay_face(source.record(), &mut outline, &Stop::new()).unwrap();
            let outline = outline.used();
            // the charges for a new copy, the stop set at the `halt`th
            let read = |halt: usize| {
                let mut d = warm.edit();
                let new = d.add_face(source.record().clone()).unwrap();
                let (stop, mut asked) = (Stop::new(), Vec::new());
                let mut budget = Budget::unlimited();
                let got = ask_read(d.face(new).unwrap(), &mut |n| {
                    asked.push(n);
                    if asked.len() == halt {
                        stop.set();
                    }
                    pay(n, &mut budget, &stop)
                });
                (asked, got)
            };
            let (asked, got) = read(0);
            assert!(got.unwrap());
            assert_eq!(asked.iter().sum::<usize>() as u64, whole - outline);
            assert!(whole - outline >= least, "{whole} {outline}");
            for halt in [1, asked.len()] {
                let (some, got) = read(halt);
                assert!(matches!(got, Err(StitchError::Cancelled)));
                assert_eq!(some, asked[..halt]);
            }

            // the copy of a unit, and of a body's part: out at the new face, at the last charge too
            let units = [Unit {
                shell: ShellId::from_raw(0),
                faces: vec![(source.id(), true)],
            }];
            let plan = Plan::trivial(1);
            let alone = |b: &mut Budget| {
                unit_alone(&warm, &units, 0, &plan, doc, b, &Stop::new()).map(drop)
            };
            let mut own = PlainCx::new();
            let cx = own.cx(&doc);
            let part = |b: &mut Budget| {
                let mut read = |f: Face<'_, Drafting<'_>>| pay_new(f, b, cx.stop);
                crate::single::piece(&warm, &[source.id()], false, true, &mut read, &cx).map(drop)
            };
            for limit in [outline, whole - 1] {
                assert!(out_of(limit, alone) <= whole);
                assert!(out_of(limit - outline, part) <= whole - outline);
            }
            let mut budget = Budget::new(whole - outline);
            part(&mut budget).unwrap();
            assert_eq!(budget.used(), whole - outline);
        }
    }

    /// A curve behind a chart is counted with an outline, as a pcurve of its own is.
    #[test]
    fn a_chart_s_curve_is_paid_for() {
        let points = (0..50_u32).map(|k| [f64::from(k), 0.0, 0.0]).collect();
        let chart = Chart::new(Frame::WORLD, Sense::Forward, ChartKind::Plane).unwrap();
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let ends = [Point2::ORIGIN, Point2::new(49.0, 0.0)];
        let on = OnChart::new(Curve::Nurbs(spline(1, points)), chart, over, ends).unwrap();
        let on = UseGeom::Pcurve {
            curve: Curve2::OnChart(Arc::new(on)),
            interval: over,
        };
        let on = EdgeUse::new(EdgeId::from_raw(0), Sense::Forward, on);
        let face = FaceRecord::new(
            Surface::Plane(Plane::new(Frame::WORLD)),
            [ShellId::from_raw(0); 2],
            vec![LoopRecord::new(vec![on])],
        );
        let mut budget = Budget::unlimited();
        pay_face(&face, &mut budget, &Stop::new()).unwrap();
        assert_eq!(budget.used(), 1 + 2 + 50);
    }

    /// A body of one sheet left of 1000, its face the last made: the table of all it ever had is
    /// paid for before it is made, not the one face that is left.
    #[test]
    fn a_table_over_removed_faces_is_paid_for_first() {
        let one = drawn_square();
        let mut d = one.edit();
        let first = one.faces().next().unwrap();
        for _ in 0..1000 {
            let last = d.faces().next().unwrap().id();
            d.add_face(first.record().clone()).unwrap();
            d.remove_face(last).unwrap();
        }
        let doc = Document::default();
        let (body, _) = d.finish(&doc).unwrap();
        assert_eq!((body.faces().len(), body.face_slots()), (1, 1001));
        let mut own = PlainCx::new();
        let cx = own.cx(&doc);
        let run = |b: &mut Budget| solid_part(&body, b, &cx).map(drop);
        assert_eq!(out_of(500, run), 1001);
        assert_eq!(out_of(1001, run), 1002);
    }

    /// The inmost of a chain in any order; none where two lie in neither, or each in the other.
    #[test]
    fn the_inmost_lies_in_every_other() {
        let chain = |a: u32, b: u32| Ok(a > b);
        for all in [[1, 2, 3], [3, 1, 2], [2, 3, 1]] {
            assert_eq!(inmost(&all, chain).unwrap(), Some(3));
        }
        assert_eq!(inmost(&[7], chain).unwrap(), Some(7));
        assert_eq!(inmost(&[], chain).unwrap(), None);
        for both in [true, false] {
            assert_eq!(inmost(&[1_u32, 2], |_, _| Ok(both)).unwrap(), None);
        }
    }
}
