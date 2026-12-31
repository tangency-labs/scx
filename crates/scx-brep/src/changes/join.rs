// Written for solidcorex. Apache-2.0.
//! [`Changes::join`]: two operands' histories joined through the Boolean of them,
//! [`Changes::join_all`], any number through a merge, [`Changes::of_operand`], a
//! history's source (research 90 N6), and [`Changes::reunite`], two edits of one body.

use std::collections::BTreeMap;

use super::then::{First, fate, fate_by, free, unpaid};
use super::{Changes, Coincidence, EntityChanges, Merge, Operand, Origin, Origins, Tracked};
use crate::brep::Brep;
use crate::content::{Pay, in_blocks};
use crate::id::Entity;

impl Changes {
    /// `body` as operand `k` of a history that starts from nothing: every live face, edge
    /// and vertex created, each from itself in operand `k`. The source a node graph starts a
    /// leaf's history from (a maker's or a loader's body), where [`Changes::made`] would name
    /// every entity `Free`.
    #[must_use]
    pub fn of_operand(body: &Brep, k: Operand) -> Self {
        fn tagged<I: Tracked>(ids: impl Iterator<Item = I>, k: Operand) -> EntityChanges<I> {
            EntityChanges {
                created: ids
                    .map(|id| (id, Origins(vec![Origin::Operand(k, id.into())])))
                    .collect(),
                ..EntityChanges::default()
            }
        }
        Self {
            faces: tagged(body.faces().map(crate::Face::id), k),
            edges: tagged(body.edges().map(crate::Edge::id), k),
            vertices: tagged(body.vertices().map(crate::Vertex::id), k),
        }
    }

    /// This history of a Boolean's operand A, an edit of the body A started from, joined
    /// with `tool`, the history of its operand B, through `boolean`, the Boolean's
    /// changes (A edited, B its operand 1), whose result is `body`: one history of `body`
    /// from A's start, each change tagged by the operand it came from.
    ///
    /// - A's side is [`Changes::then`]: this history's operands keep their numbers.
    /// - B's entity stands for its origins in `tool`: `tool`'s operands keep their
    ///   numbers, and an entity of the body B started from (kept by `tool`, or named as a
    ///   part or an offset of) is `Operand(b, ·)`. An offset is read as coming from its
    ///   entity: there is no offset of an operand's entity. B's `Free` entities stay `Free`.
    /// - A coincidence from B is read through `tool` too. Onto an entity new in the joined
    ///   history, it joins that entity's origins (both operands' tags); onto an entity of
    ///   A's start, it stays a [`Coincidence`], one per operand entity of its kind it
    ///   stands for.
    ///
    /// A graph that starts each leaf with [`Changes::of_operand`] under its own number never
    /// names a start body, so `b` is only read for a `tool` with one. What the Boolean made
    /// names no entity of its own kind: an edge where the operands meet names the face of
    /// each it lies on. Every face is a piece of an operand's face.
    #[must_use]
    pub fn join(self, tool: &Self, boolean: Self, body: &Brep, b: Operand) -> Self {
        self.join_all(&[(tool, b)], boolean, body)
    }

    /// [`Changes::join`] for an edit of any number of operands, a merge's: `boolean`'s
    /// operand `k + 1` is read through `tools[k]`, its history and the operand its start
    /// body is, as `join` reads B's. An operand past `tools` keeps its number.
    ///
    /// With every history empty it renumbers the operands: `tools[k]` as
    /// `(&Changes::default(), n)` names `boolean`'s operand `k + 1` as operand `n`. A
    /// fold that merges bodies a group at a time joins each group's history so, to name
    /// the bodies it started from.
    #[must_use]
    pub fn join_all(self, tools: &[(&Self, Operand)], mut boolean: Self, body: &Brep) -> Self {
        let firsts: Vec<(First, Operand)> = tools.iter().map(|&(t, b)| (First::of(t), b)).collect();
        // Operand `k`'s entity `e` in the joined history's terms, `None` past `tools`.
        let through = |k: Operand, e: Entity| -> Option<Vec<Origin>> {
            let at = usize::try_from(k.raw()).ok()?.checked_sub(1)?;
            let (first, b) = firsts.get(at)?;
            Some(
                first
                    .own(e)
                    .into_iter()
                    .map(|o| match o {
                        Origin::Operand(..) | Origin::Free => o,
                        Origin::Offset(x) => Origin::Operand(*b, x),
                        o => o.part_of().map_or(Origin::Free, |x| Origin::Operand(*b, x)),
                    })
                    .collect(),
            )
        };
        let count = u32::try_from(tools.len()).unwrap_or(u32::MAX);
        let faces = read_tool(&mut boolean.faces, count, &through);
        let edges = read_tool(&mut boolean.edges, count, &through);
        let vertices = read_tool(&mut boolean.vertices, count, &through);
        let mut out = self.then(boolean, body, |k| k);
        fold(&mut out.faces, faces);
        fold(&mut out.edges, edges);
        fold(&mut out.vertices, vertices);
        out
    }

    /// Two edits of one body, this one and `other`, joined through `boolean`, the Boolean of
    /// their results (this one's its operand 0, edited; `other`'s its operand 1), whose result
    /// is `body`: one edit of the body both started from (row `PF7095`).
    ///
    /// [`Changes::join`] reads the tool's start as another body, an operand. Here it is the
    /// same body, so an entity of `other`'s result stands for the start's own: one `other`
    /// kept for itself and all it took in, one it made for its origins. An entity that
    /// reaches the result by both ways is itself, not a second one: found lying on this
    /// edit's copy of it, it says nothing new. One found lying on another entity is a piece of
    /// that one's lineage: an origin where that one is new, taken in ([`Merge::taken`]) where
    /// it is the start's.
    ///
    /// An entity this edit removed and `other` kept comes back with a new id: it is in
    /// `removed`, and an origin of what it came back as ([`EntityChanges::kept`] gives it).
    #[must_use]
    pub fn reunite(self, other: &Self, boolean: Self, body: &Brep) -> Self {
        unpaid(self.reunite_shared(other, boolean, body, &mut free))
    }

    /// [`Changes::reunite`] for a caller with a budget and a stop: `pay` is told of each piece of the work
    /// before it is done, as in [`Changes::then_by`].
    ///
    /// # Errors
    ///
    /// The one `pay` gives; this history and `boolean` are used up then.
    pub fn reunite_by<E>(
        self,
        other: &Self,
        boolean: Self,
        body: &Brep,
        mut pay: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Self, E> {
        self.reunite_shared(other, boolean, body, &mut pay)
    }

    fn reunite_shared<E>(
        self,
        other: &Self,
        mut boolean: Self,
        body: &Brep,
        pay: &mut Pay<'_, E>,
    ) -> Result<Self, E> {
        onto_lineage(&mut boolean.faces, pay)?;
        onto_lineage(&mut boolean.edges, pay)?;
        onto_lineage(&mut boolean.vertices, pay)?;
        let (one, two) = (First::of_by(&self, pay)?, First::of_by(other, pay)?);
        self.composed(
            boolean,
            body,
            &|o, pay| match o {
                Origin::Operand(OTHER, e) => two.own_by(e, pay),
                o => one.resolve(o, &|k| k, pay),
            },
            &|k| k,
            pay,
        )
    }
}

/// The operand of [`Changes::reunite`]'s Boolean that is the other edit's result.
const OTHER: Operand = Operand::from_raw(1);

/// `k`'s coincidences from the other edit's result, as origins of what they lie on, each entry and each list
/// it is added to paid for before it is read.
fn onto_lineage<I: Tracked, E>(k: &mut EntityChanges<I>, pay: &mut Pay<'_, E>) -> Result<(), E> {
    if k.coincident.is_empty() {
        return Ok(());
    }
    let to = fate_by(k, pay)?;
    in_blocks(k.coincident.len(), pay)?;
    let (theirs, rest): (Vec<_>, Vec<_>) = core::mem::take(&mut k.coincident)
        .into_iter()
        .partition(|c| c.operand == OTHER);
    k.coincident = rest;
    // what comes onto each, so that a list is copied once however many do
    let mut onto: BTreeMap<I, Vec<Origin>> = BTreeMap::new();
    for c in theirs {
        pay(1)?;
        if let Some(y) = to.get(&c.onto).copied().unwrap_or(Some(c.onto)) {
            let origin = Origin::Operand(OTHER, c.entity.into());
            onto.entry(y).or_default().push(origin);
        }
    }
    let mut new: Vec<Merge<I>> = Vec::new();
    for (y, taken) in onto {
        pay(1)?;
        if let Ok(at) = k.created.binary_search_by(|(x, _)| x.cmp(&y)) {
            if let Some((_, o)) = k.created.get_mut(at) {
                in_blocks(o.as_slice().len() + taken.len(), pay)?;
                *o = Origins::normal(o.iter().copied().chain(taken).collect());
            }
        } else if let Ok(at) = k.merged.binary_search_by(|m| m.survivor.cmp(&y)) {
            in_blocks(taken.len(), pay)?;
            if let Some(m) = k.merged.get_mut(at) {
                m.taken.extend(taken);
            }
        } else {
            new.push(Merge {
                survivor: y,
                absorbed: Vec::new(),
                taken,
            });
        }
    }
    if !new.is_empty() {
        in_blocks(k.merged.len() + new.len(), pay)?;
        k.merged.extend(new);
        k.merged.sort_by_key(|m| m.survivor);
    }
    Ok(())
}

/// `boolean`'s origins in its tools (operands 1 to `tools`) read through `through`, and its
/// coincidences from them taken out: each as the entity it lies on after the Boolean and the
/// origins it stands for.
fn read_tool<I: Tracked>(
    k: &mut EntityChanges<I>,
    tools: u32,
    through: &impl Fn(Operand, Entity) -> Option<Vec<Origin>>,
) -> Vec<(I, Vec<Origin>)> {
    let read = |list: &[Origin]| -> Vec<Origin> {
        list.iter()
            .flat_map(|&o| match o {
                Origin::Operand(t, e) => through(t, e).unwrap_or_else(|| vec![o]),
                o => vec![o],
            })
            .collect()
    };
    let tool = |t: Operand| (1..=tools).contains(&t.raw());
    let tagged = |list: &[Origin]| {
        list.iter()
            .any(|o| matches!(o, Origin::Operand(t, _) if tool(*t)))
    };
    for (_, origins) in &mut k.created {
        if tagged(origins.as_slice()) {
            *origins = Origins::normal(read(origins.as_slice()));
        }
    }
    for m in &mut k.merged {
        if tagged(&m.taken) {
            let mut taken: Vec<Origin> = read(&m.taken)
                .into_iter()
                .filter(|&o| o != Origin::Free)
                .collect();
            taken.sort_unstable();
            taken.dedup();
            m.taken = taken;
        }
    }
    if !k.coincident.iter().any(|c| tool(c.operand)) {
        return Vec::new();
    }
    let to = fate(k);
    let (from_tool, rest): (Vec<_>, Vec<_>) = core::mem::take(&mut k.coincident)
        .into_iter()
        .partition(|c| tool(c.operand));
    k.coincident = rest;
    from_tool
        .into_iter()
        .filter_map(|c| {
            let onto = to.get(&c.onto).copied().unwrap_or(Some(c.onto))?;
            Some((onto, through(c.operand, c.entity.into())?))
        })
        .collect()
}

/// The coincidences from the tools, read through their histories, into the joined history `k`.
fn fold<I: Tracked>(k: &mut EntityChanges<I>, coincident: Vec<(I, Vec<Origin>)>) {
    if coincident.is_empty() {
        return;
    }
    for (onto, origins) in coincident {
        match k.created.binary_search_by(|(c, _)| c.cmp(&onto)) {
            Ok(at) => {
                if let Some((_, o)) = k.created.get_mut(at) {
                    let mut list = o.as_slice().to_vec();
                    list.extend(origins);
                    *o = Origins::normal(list);
                }
            }
            Err(_) => k
                .coincident
                .extend(origins.into_iter().filter_map(|o| match o {
                    Origin::Operand(operand, e) => Some(Coincidence {
                        operand,
                        entity: I::of(e)?,
                        onto,
                    }),
                    _ => None,
                })),
        }
    }
    k.coincident.sort_unstable();
    k.coincident.dedup();
}
