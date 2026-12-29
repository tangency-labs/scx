// Written for solidcorex. Apache-2.0.
//! [`History`]: a body's chain of edits, and the walks that follow names along it.

use std::collections::BTreeSet;

use scx_brep::{Brep, Changes, Entity, EntityChanges, FaceId, Operand, Origin, Tracked};

use crate::alive::Alive;
use crate::error::{Conflict, FateError};
use crate::{Fate, Role, Roles, Source, Step};

#[cfg(test)]
mod tests;

/// A chain of edits of one body: body 0 (the start), then step `i` taking body `i` to body
/// `i + 1`. Bodies are numbered `0..=len()`; only the start's ids and the steps' `Changes`
/// are kept, never the bodies.
///
/// Every query names an entity by id together with the body it is an id of, and refuses one
/// that body does not hold ([`FateError::UnknownEntity`]): a stale name is an error, never
/// read as kept.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct History {
    pub(crate) start: Alive,
    pub(crate) head: Alive,
    pub(crate) steps: Vec<Step>,
}

/// Step number `at`, checked against what the body before it holds and entered there. After an
/// error `held` is neither body.
pub(crate) fn enter(step: &Step, held: &mut Alive, at: usize) -> Result<(), FateError> {
    let c = step.changes();
    fits(&c.faces, held, at)?;
    fits(&c.edges, held, at)?;
    fits(&c.vertices, held, at)?;
    apply(&c.faces, held);
    apply(&c.edges, held);
    apply(&c.vertices, held);
    check_result(&c.faces, held, at)?;
    check_result(&c.edges, held, at)?;
    check_result(&c.vertices, held, at)?;
    if let Some(roles) = step.roles() {
        for (f, _) in roles.iter() {
            check_held(held, at, f.into())?;
        }
    }
    Ok(())
}

impl History {
    /// A history starting at `start`, with no steps. [`History::default`] starts at the
    /// empty body.
    #[must_use]
    pub fn new(start: &Brep) -> Self {
        let start = Alive::of(start);
        Self {
            head: start.clone(),
            start,
            steps: Vec::new(),
        }
    }

    /// How many steps it holds.
    #[must_use]
    pub fn len(&self) -> usize {
        self.steps.len()
    }

    /// Whether it holds no steps.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.steps.is_empty()
    }

    /// The steps, in order.
    #[must_use]
    pub fn steps(&self) -> &[Step] {
        &self.steps
    }

    /// Appends `step` to the history. The last body must hold everything the step
    /// changes, removes, merges, splits or names as an origin. New entities take IDs
    /// no body of the history has used. The result must hold each coincidence target
    /// (kept or newly made) and every face named by [`Roles`].
    /// Each split must list at least two distinct pieces held by the result, including
    /// the source if still held.
    ///
    /// # Errors
    ///
    /// [`FateError::Conflict`] for the first entity that does not fit; the history is
    /// unchanged.
    pub fn push(&mut self, step: Step) -> Result<(), FateError> {
        let mut next = self.head.clone();
        enter(&step, &mut next, self.steps.len())?;
        self.head = next;
        self.steps.push(step);
        Ok(())
    }

    /// Checks that `body` and the history's last body have the same live face, edge
    /// and vertex IDs. IDs have meaning within one line of descent. Unrelated bodies
    /// can match, and a missing edit that only moved geometry can go undetected.
    /// The caller must pair the body with its history before following a reference.
    ///
    /// # Errors
    ///
    /// [`FateError::Head`] for the first entity, by kind then id, held by one and not the
    /// other.
    pub fn check_head(&self, body: &Brep) -> Result<(), FateError> {
        let given = Alive::of(body);
        let mut ours = self.head.iter();
        let mut theirs = given.iter();
        let (mut a, mut b) = (ours.next(), theirs.next());
        loop {
            match (a, b) {
                (None, None) => return Ok(()),
                (Some(x), Some(y)) if x == y => (a, b) = (ours.next(), theirs.next()),
                (Some(x), Some(y)) => {
                    return Err(FateError::Head {
                        entity: x.min(y),
                        in_body: y < x,
                    });
                }
                (Some(x), None) => {
                    return Err(FateError::Head {
                        entity: x,
                        in_body: false,
                    });
                }
                (None, Some(y)) => {
                    return Err(FateError::Head {
                        entity: y,
                        in_body: true,
                    });
                }
            }
        }
    }

    /// The roles step `step` recorded for the faces of the body it made (body `step + 1`),
    /// if it recorded any.
    ///
    /// # Errors
    ///
    /// [`FateError::StepOutOfRange`] for `step` not a step.
    pub fn roles(&self, step: usize) -> Result<Option<&Roles>, FateError> {
        Ok(self.step(step)?.roles())
    }

    /// The role step `step` recorded for `face`, if it recorded one. A later step may since
    /// have changed the face; [`follow`](Self::follow) says where it went.
    ///
    /// # Errors
    ///
    /// [`FateError::StepOutOfRange`] for `step` not a step.
    pub fn role(&self, face: FaceId, step: usize) -> Result<Option<Role>, FateError> {
        Ok(self.roles(step)?.and_then(|r| r.role(face)))
    }

    /// Whether body `at` holds `id`.
    ///
    /// # Errors
    ///
    /// [`FateError::StepOutOfRange`] for `at` past the last body.
    pub fn holds<I: Tracked>(&self, id: I, at: usize) -> Result<bool, FateError> {
        let steps = self.upto(at)?;
        Ok(alive(&self.start, steps, id.into()))
    }

    /// What step `at` did to `id`, an entity of body `at`.
    ///
    /// # Errors
    ///
    /// [`FateError::StepOutOfRange`] for `at` not a step, [`FateError::UnknownEntity`] for
    /// `id` not held by body `at`.
    pub fn fate<I: Tracked>(&self, id: I, at: usize) -> Result<Fate<I>, FateError> {
        let step = self.step(at)?;
        self.known(id.into(), at)?;
        Ok(step.fate(id))
    }

    /// What step `at` did to each entity of kind `I` that body `at` holds, by id.
    ///
    /// # Errors
    ///
    /// [`FateError::StepOutOfRange`] for `at` not a step.
    pub fn fates<I: Tracked>(&self, at: usize) -> Result<Vec<(I, Fate<I>)>, FateError> {
        let step = self.step(at)?;
        let mut held = self.start.clone();
        for s in self.upto(at)? {
            let c = s.changes();
            apply(&c.faces, &mut held);
            apply(&c.edges, &mut held);
            apply(&c.vertices, &mut held);
        }
        Ok(held
            .iter()
            .filter_map(I::of)
            .map(|id| (id, step.fate(id)))
            .collect())
    }

    /// The entities of body `to` that `id`, an entity of body `from`, lives on in: the
    /// pieces of its splits, the survivors that absorbed it, and the new entities of its
    /// kind made from it, step by step in order. Empty when it is gone with nothing of its
    /// kind made from it. Ascending.
    ///
    /// Each step is read once; a caller following many names across the same steps can
    /// [`fold`](Self::fold) them first.
    ///
    /// # Errors
    ///
    /// [`FateError::StepOutOfRange`] for `to` past the last body, [`FateError::Reversed`]
    /// for `to` before `from`, [`FateError::UnknownEntity`] for `id` not held by body
    /// `from`.
    pub fn follow<I: Tracked>(&self, id: I, from: usize, to: usize) -> Result<Vec<I>, FateError> {
        let steps = self.between(from, to)?;
        self.known(id.into(), from)?;
        let mut now: BTreeSet<Entity> = BTreeSet::from([id.into()]);
        for step in steps {
            let mut next = BTreeSet::new();
            for &e in &now {
                step.heirs_into(e, &mut next);
            }
            now = next;
        }
        Ok(now.into_iter().filter_map(I::of).collect())
    }

    /// Where `id`, an entity of body `at`, came from, in the terms of body `back_to`, step
    /// by step back in order. At each step a new entity stands for its declared origins, and
    /// a kept one for itself, the entities it absorbed and what the new entities merged
    /// into it came from. Origins of any kind are followed (a face made along an edge
    /// names the edge). Ascending.
    ///
    /// The walk contains every entity `id` was [`follow`](Self::follow)ed from: following an
    /// entity forward and its heirs back gives it again.
    ///
    /// # Errors
    ///
    /// [`FateError::StepOutOfRange`] for `at` past the last body, [`FateError::Reversed`]
    /// for `back_to` after `at`, [`FateError::UnknownEntity`] for `id` not held by body
    /// `at`.
    pub fn origins<I: Tracked>(
        &self,
        id: I,
        at: usize,
        back_to: usize,
    ) -> Result<Vec<Source>, FateError> {
        let steps = self.between(back_to, at)?;
        self.known(id.into(), at)?;
        let mut now: BTreeSet<Source> = Source::of(id.into()).into_iter().collect();
        for (i, step) in steps.iter().enumerate().rev() {
            let n = back_to + i;
            let mut next = BTreeSet::new();
            for s in now {
                match s {
                    Source::Face(_) | Source::Edge(_) | Source::Vertex(_) => {
                        let Some(e) = s.entity() else { continue };
                        next.extend(step.back(e).into_iter().map(|o| Source::at(o, n)));
                    }
                    Source::Offset(e) => {
                        next.extend(step.back(e).into_iter().map(|o| Source::offset_at(o, n)));
                    }
                    Source::Operand { .. } | Source::Made { .. } => {
                        next.insert(s);
                    }
                }
            }
            now = next;
        }
        if now.iter().any(|s| !matches!(s, Source::Made { .. })) {
            now.retain(|s| !matches!(s, Source::Made { .. }));
        }
        Ok(now.into_iter().collect())
    }

    /// The shared split `id`, an entity of body `at`, is a piece of, as the pin's
    /// `mark_shared_split` finds it (`solidcore-record/src/brep/history.rs`, READ) but as a
    /// query: when `id` comes from exactly one entity of its own kind of body `since`, and
    /// that entity lives on in two or more entities of body `at`, those entities
    /// (ascending, `id` among them). `None` otherwise. This catches a piece whose own steps
    /// only kept or modified it, such as the half of a face an earlier step cut that a
    /// later step touched.
    ///
    /// # Errors
    ///
    /// As [`origins`](Self::origins).
    pub fn shared_split<I: Tracked>(
        &self,
        id: I,
        at: usize,
        since: usize,
    ) -> Result<Option<Vec<I>>, FateError> {
        let sources = self.origins(id, at, since)?;
        let [one] = sources.as_slice() else {
            return Ok(None);
        };
        let Some(from) = one.entity().and_then(I::of) else {
            return Ok(None);
        };
        let pieces = self.follow(from, since, at)?;
        Ok((pieces.len() > 1 && pieces.contains(&id)).then_some(pieces))
    }

    /// Steps `from..from + results.len()` folded by [`Changes::then`] into one step, as a
    /// history of its own starting at body `from`. `results` are the bodies those steps made,
    /// in order (`then` orders composed splits by them); `operand(i, k)` numbers step `i`'s
    /// operand `k` in the fold.
    ///
    /// The fold answers many queries at the cost of one composition, and answers them as
    /// the walk does: [`follow`](Self::follow) and the body sources of
    /// [`origins`](Self::origins) agree (86 §2.4; the crate's tests check every run of
    /// steps, and scx-brep's random chains check `then` itself).
    ///
    /// # Errors
    ///
    /// [`FateError::StepOutOfRange`] for steps past the last; [`FateError::Conflict`] if
    /// `results` are not the steps' bodies so the fold does not fit body `from`.
    pub fn fold(
        &self,
        from: usize,
        results: &[&Brep],
        operand: impl Fn(usize, Operand) -> Operand,
    ) -> Result<Self, FateError> {
        let to = from
            .checked_add(results.len())
            .ok_or(FateError::StepOutOfRange {
                step: usize::MAX,
                len: self.len(),
            })?;
        let steps = self.between(from, to)?;
        let mut start = self.start.clone();
        for s in self.upto(from)? {
            let c = s.changes();
            apply(&c.faces, &mut start);
            apply(&c.edges, &mut start);
            apply(&c.vertices, &mut start);
        }
        let mut folded = Changes::default();
        for (i, (step, body)) in steps.iter().zip(results).enumerate() {
            folded = folded.then(step.changes().clone(), body, |k| operand(from + i, k));
        }
        let mut out = Self {
            head: start.clone(),
            start,
            steps: Vec::new(),
        };
        out.push(Step::new(folded))?;
        Ok(out)
    }

    /// Step `at`.
    fn step(&self, at: usize) -> Result<&Step, FateError> {
        self.steps.get(at).ok_or(FateError::StepOutOfRange {
            step: at,
            len: self.len(),
        })
    }

    /// The steps before body `at`.
    fn upto(&self, at: usize) -> Result<&[Step], FateError> {
        self.steps.get(..at).ok_or(FateError::StepOutOfRange {
            step: at,
            len: self.len(),
        })
    }

    /// The steps from body `from` to body `to`.
    fn between(&self, from: usize, to: usize) -> Result<&[Step], FateError> {
        if to < from {
            return Err(FateError::Reversed { from, to });
        }
        self.upto(to)?;
        self.steps.get(from..to).ok_or(FateError::StepOutOfRange {
            step: to,
            len: self.len(),
        })
    }

    /// `e` is held by body `at`, which exists.
    fn known(&self, e: Entity, at: usize) -> Result<(), FateError> {
        if self.holds_entity(e, at)? {
            Ok(())
        } else {
            Err(FateError::UnknownEntity { entity: e, at })
        }
    }

    fn holds_entity(&self, e: Entity, at: usize) -> Result<bool, FateError> {
        Ok(alive(&self.start, self.upto(at)?, e))
    }
}

/// Whether `e` is held after `steps` from `start`.
fn alive(start: &Alive, steps: &[Step], e: Entity) -> bool {
    let mut held = start.has(e);
    for s in steps {
        if s.made(e) {
            held = true;
        } else if held && s.gone(e) {
            held = false;
        }
    }
    held
}

fn check_held(body: &Alive, step: usize, entity: Entity) -> Result<(), FateError> {
    if body.has(entity) {
        Ok(())
    } else {
        Err(FateError::Conflict {
            step,
            entity,
            cause: Conflict::NotAlive,
        })
    }
}

/// Check the references to the body the step acts on.
fn fits<I: Tracked>(k: &EntityChanges<I>, head: &Alive, step: usize) -> Result<(), FateError> {
    let held = |e| check_held(head, step, e);
    let origin = |o: Origin| -> Result<(), FateError> {
        match o {
            Origin::Face(_) | Origin::Edge(_) | Origin::Vertex(_) => {
                o.part_of().map_or(Ok(()), held)
            }
            Origin::Offset(e) if Source::of(e).is_some() => held(e),
            _ => Ok(()),
        }
    };
    for &(id, _) in &k.replaced {
        held(id.into())?;
    }
    for &id in &k.removed {
        held(id.into())?;
    }
    for m in &k.merged {
        held(m.survivor.into())?;
        for &a in &m.absorbed {
            held(a.into())?;
        }
        for &o in &m.taken {
            origin(o)?;
        }
    }
    for s in &k.split {
        held(s.from.into())?;
    }
    for (id, origins) in &k.created {
        let e: Entity = (*id).into();
        if head.has(e) || !head.fresh(e) {
            return Err(FateError::Conflict {
                step,
                entity: e,
                cause: Conflict::Reused,
            });
        }
        for &o in origins.as_slice() {
            origin(o)?;
        }
    }
    Ok(())
}

/// Check the result before committing it. Reuse the marks across splits and clear
/// only the pieces just visited. The order of the pieces belongs to the operation.
fn check_result<I: Tracked>(
    k: &EntityChanges<I>,
    next: &Alive,
    step: usize,
) -> Result<(), FateError> {
    // The source belongs to the operand. Only the target belongs to this body.
    for c in &k.coincident {
        check_held(next, step, c.onto.into())?;
    }
    let mut seen = Alive::default();
    for split in &k.split {
        let from = split.from.into();
        let invalid = FateError::Conflict {
            step,
            entity: from,
            cause: Conflict::InvalidSplit,
        };
        if split.pieces.len() < 2 {
            return Err(invalid);
        }
        for &piece in &split.pieces {
            let entity = piece.into();
            check_held(next, step, entity)?;
            if seen.has(entity) {
                return Err(invalid);
            }
            seen.make(entity);
        }
        if next.has(from) && !seen.has(from) {
            return Err(invalid);
        }
        for &piece in &split.pieces {
            seen.drop(piece.into());
        }
    }
    Ok(())
}

/// `k`'s removals, absorptions and creations applied to `held`.
fn apply<I: Tracked>(k: &EntityChanges<I>, held: &mut Alive) {
    for &id in &k.removed {
        held.drop(id.into());
    }
    for m in &k.merged {
        for &a in &m.absorbed {
            held.drop(a.into());
        }
    }
    for (id, _) in &k.created {
        held.make((*id).into());
    }
}
