// Written for solidcorex. Apache-2.0.
//! A sheet stitched onto edges two faces of a solid already share (row PF6547): the space it
//! closes off with the solid's faces becomes material, and the faces left inside go.
//!
//! The pin's second pass (`solidcore-ops/src/stitch.rs`, `close_onto_shared_edges` and
//! `remove_faces`): its first pass joins only edges of one face each, so it stitches again with
//! `bAllowSpineEdges`. Here the edge stage joins a sheet's edge onto a solid's in its radial
//! order already, and this pass reads what that made:
//!
//! 1. **Sectors.** The face sides that look into the outside are put in classes: two sides are
//!    one class where they meet across a sector of an edge, in its fins' radial order. A sheet
//!    that closes nothing has both its sides in one class (round its open edge); one that parts
//!    the space about a solid has them in two or more.
//! 2. **Which is outside.** Of the classes of one connected set of faces exactly one bounds the
//!    outside, the others bound spaces closed off. The certified sign of the volume a class
//!    encloses ([`solid_sign`]) says which, under every [`Proofs`](scx_num::cert::Proofs): at
//!    most one fewer signs are taken than there are classes. No ray, no sample.
//! 3. **Material.** Each closed space with a side of a sheet on it is made solid. A face with a
//!    solid on both sides that had not before is inside and is removed, the solids on its two
//!    sides one; a partition the body came with stays.
//! 4. **Crossings.** The faces the stitch brings together, those of one connected set and those
//!    due to go among them, are proved not to cross ([`crossed`](super::crossed)): crossing, or
//!    not settled, they leave every space unfilled. A sheet that ends flat on a face due to go
//!    crosses nothing ([`standing`](super::standing)).
//!
//! The signs settle one connected set of faces. Between sets, a closed space is made material
//! only where every other set, one with a space of its own to fill among them, is proved
//! outside it: by boxes that do not meet; else its faces are proved clear of the space's
//! ([`skin`](super::skin)), and one point then stands for the set: a vertex past the space's
//! box, or one classified against the space. A set inside is
//! [`NestingPending::Buried`], and so is a lone vertex or a wire; one that may touch or cross
//! the space's faces is [`NestingPending::Touching`] ([`loose`](super::loose)), but for one that
//! only stands against the filled solid ([`standing`](super::standing)). A set or a loose
//! piece of another void, such as a closed sheet's beside the solid, is looked at like one of the
//! outside, and that void stays as it was. An answer that cannot be proved is refused by its own name.
//!
//! Everything is done on copies of the draft: where the pass gives nothing, the stitched draft
//! is what it was. A sheet in a solid's cavity, or inside its material, does not get here: its
//! join is [`StitchRefusal::RegionsMeet`](crate::StitchRefusal::RegionsMeet).

use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::BoxTree;
use scx_base::union_find;
use scx_bodyq::BodyqError;
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Draft, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Fin, OpenError, RegionId, ShellId,
    ShellRecord, Voids,
};
use scx_mass::{Sign, solid_sign};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;

use super::crossed::How;
use super::loose::Loose;
use super::skin::Skins;
use super::standing::Lumps;
use super::{Plan, Unit, finish_defect, lost, not_solid, past, pay, unit_alone};
use crate::error::{NestingPending, SolidFault, StitchError, StitchUnsupported, too_large};
use crate::report::Left;
use crate::stitch::Build;

/// What the pass gives.
pub(crate) enum Fill {
    /// The draft with every closed space made material, and the faces removed, ascending.
    Made(Box<Draft>, Vec<FaceId>),
    /// Nothing is closed, or what is cannot be made material (the reason): the stitched draft
    /// stands.
    Nothing(Option<StitchError>),
}

/// A face side: the face and which side.
type Side = (FaceId, FaceSide);

/// A face of a set with a space to fill, and one of another set that is not proved clear of the
/// space's.
type Against = (FaceId, FaceId);

/// The trial body, the classes that bound a space closed off, and what may touch or cross one.
type Closed = (Brep, Vec<Vec<Side>>, Vec<Against>);

/// The sides of one connected set of faces that look into the outside, in their classes.
struct Parted {
    /// The set's faces, ascending.
    faces: Vec<FaceId>,
    /// Each class's sides, ascending; the largest class first.
    classes: Vec<Vec<Side>>,
}

/// A space the sheets close off.
struct Space {
    /// A face of the connected set it is of.
    set: FaceId,
    /// The faces that bound it.
    unit: Unit,
}

/// The faces that bound the space of `class`: each with one side on it. A face with both sides
/// on it hangs into the space and bounds nothing.
fn bounding(class: &[Side]) -> Unit {
    let mut sides: BTreeMap<FaceId, Option<FaceSide>> = BTreeMap::new();
    for &(f, side) in class {
        sides
            .entry(f)
            .and_modify(|s| *s = None)
            .or_insert(Some(side));
    }
    Unit {
        // read by no caller: the unit is boxed and classified against
        shell: ShellId::from_raw(0),
        faces: sides
            .into_iter()
            .filter_map(|(f, side)| Some((f, side? == FaceSide::Front)))
            .collect(),
    }
}

/// The side of a fin's face that the sector after the fin lies on (the draft's rule).
const fn after(sense: Sense) -> FaceSide {
    match sense {
        Sense::Forward => FaceSide::Front,
        Sense::Reversed => FaceSide::Back,
    }
}

const fn slot((f, side): Side) -> usize {
    f.index() * 2 + side as usize
}

/// Each face side's class: sides that meet across a sector of an edge are one.
fn sectors(d: &Draft) -> Vec<usize> {
    let slots = d.faces().map(|f| f.id().index() + 1).max().unwrap_or(0) * 2;
    let mut parent: Vec<usize> = (0..slots).collect();
    for e in d.edges() {
        // a pole has no length to turn about
        if matches!(e.shape(), Some(EdgeShape::Collapsed)) {
            continue;
        }
        let fins: Vec<Fin> = e.fins().collect();
        for (fin, next) in fins.iter().zip(fins.iter().cycle().skip(1)) {
            union_find::join(
                &mut parent,
                slot((fin.face, after(fin.sense))),
                slot((next.face, after(next.sense).other())),
            );
        }
    }
    parent
}

/// Each face's connected set: faces that share an edge are one set.
pub(super) fn connected(
    d: &Draft,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<usize>, StitchError> {
    let mut slots = 0;
    for f in d.faces() {
        pay(1, budget, stop)?;
        slots = slots.max(f.id().index() + 1);
    }
    pay(slots, budget, stop)?;
    let mut parent: Vec<usize> = (0..slots).collect();
    for e in d.edges() {
        pay(1, budget, stop)?;
        let mut fins = e.fins();
        let Some(first) = fins.next() else { continue };
        for fin in fins {
            pay(1, budget, stop)?;
            union_find::join(&mut parent, first.face.index(), fin.face.index());
        }
    }
    Ok(parent)
}

pub(super) fn region_of(d: &Draft, (f, side): Side) -> Result<RegionId, StitchError> {
    let shell = d.face(f).ok_or_else(lost)?.record().side(side);
    Ok(d.shell(shell).ok_or_else(lost)?.record().region)
}

pub(super) fn is_solid(d: &Draft, r: RegionId) -> Result<bool, StitchError> {
    Ok(d.region(r).ok_or_else(lost)?.record().solid)
}

/// Whether `f` has one shell on both sides: a sheet's face.
pub(super) fn is_sheet(d: &Draft, f: FaceId) -> Result<bool, StitchError> {
    let [front, back] = d.face(f).ok_or_else(lost)?.record().sides;
    Ok(front == back)
}

fn set_shell(d: &mut Draft, (f, side): Side, to: ShellId) -> Result<(), StitchError> {
    let sides = &mut d.face_mut(f).ok_or_else(lost)?.sides;
    let k = match side {
        FaceSide::Front => 0,
        FaceSide::Back => 1,
    };
    *sides.get_mut(k).ok_or_else(lost)? = to;
    Ok(())
}

/// `class` given a shell and a solid region of its own.
fn make_solid(d: &mut Draft, class: &[Side]) -> Result<(RegionId, ShellId), StitchError> {
    let region = d.add_region(true).map_err(too_large)?;
    let shell = d.add_shell(ShellRecord::new(region)).map_err(too_large)?;
    for &s in class {
        set_shell(d, s, shell)?;
    }
    Ok((region, shell))
}

impl Build<'_> {
    /// The spaces the stitched sheets close off with the solids they are joined to made
    /// material, and the faces that leaves inside removed (see the [module](self)).
    ///
    /// # Errors
    ///
    /// [`StitchError::Exhausted`], [`StitchError::Cancelled`] and [`StitchError::Defect`]. A
    /// space that is closed but cannot be made material is [`Fill::Nothing`] with its reason.
    pub(crate) fn fill(&self, cx: &mut Cx<'_>, budget: &mut Budget) -> Result<Fill, StitchError> {
        let parted = self.parted(budget, cx.stop)?;
        if parted.is_empty() {
            return Ok(Fill::Nothing(None));
        }
        let (body, closed, against) = match self.closed_spaces(&parted, cx, budget) {
            Err(e @ StitchError::Unsupported(_)) => return Ok(Fill::Nothing(Some(e))),
            r => r?,
        };
        if closed.is_empty() {
            return Ok(Fill::Nothing(None));
        }
        let made = self.filled(&closed)?;
        // What may touch or cross a space: a solid that only stands against the filled one stays
        // beside it.
        let mut lumps = match &made {
            Fill::Made(made, gone) => {
                let set = connected(&self.draft, budget, cx.stop)?;
                Some(Lumps::new(&body, (self, made), gone, set))
            }
            Fill::Nothing(_) => None,
        };
        for &(of, f) in &against {
            let only_stands = match &mut lumps {
                Some(lumps) => lumps.stand_apart(of, f, cx, budget)?,
                None => false,
            };
            if !only_stands {
                return Ok(Fill::Nothing(Some(self.at_fault(f, How::Touch))));
            }
        }
        if let Some(lumps) = &mut lumps {
            let of: BTreeSet<FaceId> = closed.iter().flatten().map(|s| s.0).collect();
            let sets = parted
                .iter()
                .filter(|p| p.faces.iter().any(|f| of.contains(f)))
                .flat_map(|p| p.faces.iter().copied())
                .collect();
            if let Some(why) = self.crossed(&body, &sets, lumps, cx, budget)? {
                return Ok(Fill::Nothing(Some(why)));
            }
        }
        Ok(made)
    }

    /// The connected sets of faces with a sheet joined to a solid whose sides in the outside
    /// are in two or more classes.
    fn parted(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<Parted>, StitchError> {
        let d = &self.draft;
        let mut set = connected(d, budget, stop)?;
        let mut sets: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
        for f in d.faces() {
            sets.entry(union_find::root(&mut set, f.id().index()))
                .or_default()
                .push(f.id());
        }
        let mut class = None;
        let mut out = Vec::new();
        for faces in sets.into_values() {
            let (mut sheet, mut solid) = (false, false);
            for &f in &faces {
                if is_sheet(d, f)? {
                    sheet = true;
                } else {
                    solid = true;
                }
            }
            if !sheet || !solid {
                continue;
            }
            let class = class.get_or_insert_with(|| sectors(d));
            let mut classes: BTreeMap<usize, Vec<Side>> = BTreeMap::new();
            for &f in &faces {
                for side in FaceSide::BOTH {
                    if region_of(d, (f, side))? == RegionId::OUTSIDE {
                        classes
                            .entry(union_find::root(class, slot((f, side))))
                            .or_default()
                            .push((f, side));
                    }
                }
            }
            if classes.len() < 2 {
                continue;
            }
            let mut classes: Vec<_> = classes.into_values().collect();
            // The largest is most likely the outside, whose sign is then never taken.
            classes.sort_by_key(|c| core::cmp::Reverse(c.len()));
            out.push(Parted { faces, classes });
        }
        Ok(out)
    }

    // perf: a trial body is finished to take the signs on, besides the result (row PF6547)
    /// The trial body, whose ids are the draft's, and the classes of `parted` that bound a
    /// space closed off with a sheet's side on it.
    fn closed_spaces(
        &self,
        parted: &[Parted],
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Closed, StitchError> {
        let (doc, stop) = (*cx.doc, cx.stop);
        let zone = doc.resolution().zone().mm();
        // The trial: every class but its set's first has a region of its own.
        let mut trial = self.draft.clone();
        let mut touched = BTreeSet::new();
        let mut made = Vec::new();
        for p in parted {
            for &f in &p.faces {
                touched.extend(self.draft.face(f).ok_or_else(lost)?.record().sides);
            }
            let shells = p
                .classes
                .iter()
                .skip(1)
                .map(|c| make_solid(&mut trial, c).map(|m| m.1))
                .collect::<Result<Vec<_>, _>>()?;
            made.push(shells);
        }
        for &s in &touched {
            let rec = self.draft.shell(s).ok_or_else(lost)?.record();
            if let Some(&e) = rec.wires.first() {
                let (operand, edge) = self.name_edge(e);
                return Err(StitchError::Unsupported(StitchUnsupported::Edges {
                    operand,
                    edge,
                    why: crate::error::EdgePending::Wire,
                }));
            }
        }
        trial.split_shells(&touched).map_err(open_error)?;
        let (body, _) = trial.finish_unoriented(&doc).map_err(finish_defect)?;
        let mut closed: Vec<Space> = Vec::new();
        let mut spaces = Vec::new();
        for (p, shells) in parted.iter().zip(&made) {
            // The class that bounds the outside: the first, unless another's sign says so.
            let mut outside = 0;
            for (k, &shell) in (1..).zip(shells) {
                stop.check()?;
                let unit = |k: usize| -> Result<Unit, StitchError> {
                    let class = p.classes.get(k).ok_or_else(lost)?;
                    Ok(Unit {
                        shell,
                        faces: class
                            .iter()
                            .map(|&(f, side)| (f, side == FaceSide::Front))
                            .collect(),
                    })
                };
                match solid_sign(&body, shell, zone, cx.scratch, budget, stop) {
                    Ok(Sign::Positive) => {}
                    // The one class that bounds the outside: the rest are closed spaces.
                    Ok(Sign::Negative) => {
                        outside = k;
                        break;
                    }
                    // Only sheets with both sides on it, which bound nothing.
                    Ok(Sign::Zero) => return Err(lost()),
                    Err(e) => return Err(self.sign_error(e, &unit(k)?)),
                }
            }
            for (k, class) in p.classes.iter().enumerate() {
                if k == outside {
                    continue;
                }
                let mut sheet = false;
                for &(f, _) in class {
                    sheet |= is_sheet(&self.draft, f)?;
                }
                if !sheet {
                    continue;
                }
                closed.push(Space {
                    set: *p.faces.first().ok_or_else(lost)?,
                    unit: bounding(class),
                });
                spaces.push(class.clone());
            }
        }
        let against = self.nothing_held(&body, closed, cx, budget)?;
        Ok((body, spaces, against))
    }

    /// Refuses where another connected set of faces lies in a space of `closed`: made
    /// material, the space would bury it. The other sets are the free bodies and sheets, and
    /// the sets with a space of their own in `closed`. Every set whose box meets the space's is
    /// proved clear of the space's faces first, and classified by a vertex, but one with a vertex
    /// past the space's box: a box is only an enclosure, so one that reaches past the space's
    /// does not put its set outside. A lone vertex or a wire is no set of faces: each is
    /// put outside on its own. A set not proved clear is not refused here but given back, the
    /// space's set first: whether it only stands against the filled solid is asked of that solid. A
    /// set or a loose piece counts whatever region it is in, for the
    /// regions of bodies stitched together say nothing of where one lies against another.
    fn nothing_held(
        &self,
        body: &Brep,
        closed: Vec<Space>,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Vec<Against>, StitchError> {
        let mut against = Vec::new();
        if closed.is_empty() {
            return Ok(against);
        }
        let d = &self.draft;
        // Each connected set of faces, whatever regions it parts: one of another void may be in
        // the space as well as one of the outside.
        let mut set = connected(d, budget, cx.stop)?;
        let mut sets: BTreeMap<usize, Unit> = BTreeMap::new();
        for f in d.faces() {
            let f = f.id();
            sets.entry(union_find::root(&mut set, f.index()))
                .or_insert_with(|| Unit {
                    shell: ShellId::from_raw(0),
                    faces: Vec::new(),
                })
                .faces
                .push((f, false));
        }
        let loose = Loose::of(body);
        if sets.len() < 2 && loose.is_empty() {
            return Ok(against);
        }
        let res = cx.doc.resolution();
        let others = sets.len();
        let (roots, mut units): (Vec<usize>, Vec<Unit>) = sets.into_iter().unzip();
        let mut own = Vec::with_capacity(closed.len());
        for s in closed {
            own.push((union_find::root(&mut set, s.set.index()), s.set));
            units.push(s.unit);
        }
        let skins = units
            .iter()
            .map(|u| Skins::of(body, u).map_err(|f| f.map_or_else(lost, |f| self.face_query(f))))
            .collect::<Result<Vec<_>, _>>()?;
        let boxes: Vec<Extent3d> = skins.iter().take(others).map(|s| s.bx).collect();
        let tree = BoxTree::new(&boxes);
        let loose_boxes = loose
            .iter()
            .map(|&x| {
                x.bounding_box(body)
                    .ok_or_else(|| self.loose_pending(x, NestingPending::Unclear))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let loose_tree = BoxTree::new(&loose_boxes);
        let plan = Plan::trivial(units.len());
        for ((k, space), own) in skins.iter().enumerate().skip(others).zip(own) {
            let outer = &space.bx;
            let mut walls = None;
            let mut alone = None;
            for j in tree.overlapping(outer, 0.0) {
                budget.charge(1)?;
                if roots.get(j) == Some(&own.0) {
                    continue;
                }
                cx.stop.check()?;
                // One point tells the side of the whole set only where no face of it meets the
                // space's.
                let walls = walls.get_or_insert_with(|| space.tree());
                let set = skins.get(j).ok_or_else(lost)?;
                match set.not_clear(space, walls, body, budget, cx.stop) {
                    Ok(None) => {}
                    Ok(Some(f)) => {
                        against.push((own.1, f));
                        continue;
                    }
                    Err(BodyqError::Exhausted { limit }) => {
                        return Err(StitchError::Exhausted { limit });
                    }
                    Err(BodyqError::Cancelled) => return Err(StitchError::Cancelled),
                    Err(_) => return Err(lost()),
                }
                if past(body, units.get(j).ok_or_else(lost)?, outer, res)? {
                    continue;
                }
                if alone.is_none() {
                    alone = Some(unit_alone(
                        body, &units, k, &plan, *cx.doc, budget, cx.stop,
                    )?);
                }
                let (space, region) = alone.as_ref().ok_or_else(lost)?;
                if self.held(space, *region, body, &units, j, budget, cx.stop)? {
                    let (operand, face) = self.first_face(&units, j)?;
                    return Err(StitchError::Unsupported(StitchUnsupported::Nesting {
                        operand,
                        at: Entity::Face(face),
                        why: NestingPending::Buried,
                    }));
                }
            }
            for j in loose_tree.overlapping(outer, 0.0) {
                budget.charge(1)?;
                cx.stop.check()?;
                if alone.is_none() {
                    alone = Some(unit_alone(
                        body, &units, k, &plan, *cx.doc, budget, cx.stop,
                    )?);
                }
                let (space, region) = alone.as_ref().ok_or_else(lost)?;
                let x = *loose.get(j).ok_or_else(lost)?;
                self.keeps_out(space, *region, body, x, budget, cx.stop)?;
            }
        }
        Ok(against)
    }

    /// A copy of the stitched draft with the spaces `closed` made material and the faces left
    /// inside removed.
    fn filled(&self, closed: &[Vec<Side>]) -> Result<Fill, StitchError> {
        let nothing = |at: EdgeId, why: SolidFault| {
            let (operand, edge) = self.name_edge(at);
            Ok(Fill::Nothing(Some(not_solid(
                operand,
                Entity::Edge(edge),
                why,
            ))))
        };
        let was = &self.draft;
        let mut d = was.clone();
        let mut touched: BTreeSet<ShellId> = BTreeSet::new();
        let mut new: BTreeSet<Side> = BTreeSet::new();
        for class in closed {
            for &(f, side) in class {
                touched.insert(was.face(f).ok_or_else(lost)?.record().side(side));
                new.insert((f, side));
            }
            let (_, shell) = make_solid(&mut d, class)?;
            touched.insert(shell);
        }
        // The faces now between two solids, and the shells and solids they part.
        let mut gone: BTreeSet<FaceId> = BTreeSet::new();
        let faces: BTreeSet<FaceId> = new.iter().map(|s| s.0).collect();
        for &f in &faces {
            let [front, back] = FaceSide::BOTH.map(|side| region_of(&d, (f, side)));
            if !is_solid(&d, front?)? || !is_solid(&d, back?)? {
                continue;
            }
            if is_sheet(&d, f)? {
                // A sheet that hangs into the closed space: it would stand in the material.
                return nothing(self.first_edge(f)?, SolidFault::Open);
            }
            gone.insert(f);
        }
        let edges: BTreeSet<EdgeId> = faces
            .iter()
            .filter_map(|&f| d.face(f))
            .flat_map(|f| f.record().loops.iter().flat_map(|l| &l.uses))
            .map(|u| u.edge)
            .collect();
        // The faces go, the solids they part are one, and the shells are read again. No void is
        // opened: each stays what it was, a closed sheet's beside the solid too.
        d.remove_faces(&gone, &BTreeSet::new(), &touched, Voids::Kept)
            .map_err(open_error)?;
        // The edges about the closed spaces: none left hanging in the material, and none of
        // more than two faces that the solids did not have.
        for &e in &edges {
            // one only the faces removed used went with them
            let Some(edge) = d.edge(e) else { continue };
            let fins: Vec<Fin> = edge.fins().collect();
            let curve = !matches!(edge.shape(), Some(EdgeShape::Collapsed));
            match fins.as_slice() {
                [fin] if curve && !is_sheet(was, fin.face)? => {
                    return nothing(e, SolidFault::Open);
                }
                [] | [_] | [_, _] => {}
                _ => {
                    let mut own = 0;
                    for fin in was.edge(e).ok_or_else(lost)?.fins() {
                        own += usize::from(!is_sheet(was, fin.face)?);
                    }
                    if own <= 2 {
                        return nothing(e, SolidFault::Spine);
                    }
                }
            }
        }
        // A partition whose two solids the closed space joins would stand in one solid.
        let one = |d: &Draft, f: FaceId| -> Result<bool, StitchError> {
            let front = region_of(d, (f, FaceSide::Front))?;
            Ok(front == region_of(d, (f, FaceSide::Back))? && is_solid(d, front)?)
        };
        if !gone.is_empty() {
            for f in d.faces().map(scx_brep::Face::id) {
                if one(&d, f)? && !one(was, f)? {
                    return nothing(self.first_edge(f)?, SolidFault::Spine);
                }
            }
        }
        Ok(Fill::Made(Box::new(d), gone.into_iter().collect()))
    }

    /// The least edge of the face `f`.
    fn first_edge(&self, f: FaceId) -> Result<EdgeId, StitchError> {
        self.draft
            .face(f)
            .ok_or_else(lost)?
            .record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .map(|u| u.edge)
            .min()
            .ok_or_else(lost)
    }

    /// Whether the draft is solids and nothing else, every face with material on a side of it;
    /// what is left open or a sheet otherwise, as [`Want::Solid`](crate::Want::Solid) refuses it.
    pub(crate) fn solids_only(
        &self,
        left: &[Left],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), StitchError> {
        let d = &self.draft;
        for e in d.edges() {
            if !matches!(e.shape(), Some(EdgeShape::Collapsed)) && e.fins().count() == 1 {
                return Err(self.open(e.id(), left, budget, stop));
            }
        }
        self.nothing_loose()?;
        // A sheet closed on its own passes all of that with material on neither side.
        for f in d.faces().map(scx_brep::Face::id) {
            let [front, back] = FaceSide::BOTH.map(|side| region_of(d, (f, side)));
            if !is_solid(d, front?)? && !is_solid(d, back?)? {
                let (operand, face) = self.name_face(f);
                return Err(not_solid(operand, Entity::Face(face), SolidFault::Sheet));
            }
        }
        Ok(())
    }
}

fn open_error(e: OpenError) -> StitchError {
    match e {
        OpenError::Full(e) => too_large(e),
        OpenError::Absent(_) => lost(),
    }
}
