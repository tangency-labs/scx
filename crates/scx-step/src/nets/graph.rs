// Written for solidcorex (scx#561). Apache-2.0.
//! The unused records of a file, and what each holds.
//!
//! A record holds what it refers to, and the links that say something about it
//! ([`Links`]). The anchors are in no net, so nothing goes through them. A net is
//! what its root holds, and a root is what nothing holds.
//!
//! The records are numbered in the order of their ids; a number is a place in [`Graph::records`].

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::sync::Arc;

use scx_base::hash::FixedState;
use scx_p21::protocol::Ap242Edition;
use scx_p21::{Exchange, Instance, Param, Record};

use super::anchors::{bodies, item};
use super::{Anchor, Limit, Limits, Net, PartRecord};
use crate::read::Whole;
use crate::unused::editions::Editions;
use crate::unused::subjects::Links;
use crate::unused::{Group, Kinds, refs};

/// How the import reports a record.
#[derive(Clone, Copy)]
struct Reported {
    /// Its group, a place in [`Graph::groups`].
    group: usize,
    /// Whether the report counts it, and not as part of another.
    counted: bool,
}

pub(super) struct Graph<'a> {
    editions: Editions,
    records: Vec<(u64, &'a Instance)>,
    /// The unused records, by number.
    reported: HashMap<u32, Reported, FixedState>,
    /// The names of their groups, in the order of the report.
    groups: Vec<Arc<str>>,
    /// The anchors by entity id, without the items of the bodies.
    anchors: BTreeMap<u64, Anchor>,
    /// The faces, edges and vertices of the bodies of the read, by entity id.
    items: HashMap<u64, Anchor, FixedState>,
    /// What the import took, or what that is made of, by number: it holds no net.
    taken: HashSet<u32, FixedState>,
    /// The links about each record, by number.
    links: HashMap<u32, Vec<u32>, FixedState>,
}

impl<'a> Graph<'a> {
    pub(super) fn new(
        ex: &'a Exchange,
        kinds: &mut Kinds<'a>,
        whole: &Whole,
        unused: Vec<(u64, Group<'a>)>,
        used: &HashSet<u64, FixedState>,
        mut anchors: BTreeMap<u64, Anchor>,
    ) -> Self {
        let held = kinds.held(&unused, used);
        let items = kinds.made_of(bodies(whole).map(|b| b.entity)).into_iter();
        let mut graph = Self {
            editions: Editions::new(),
            records: ex.in_id_order().iter().collect(),
            reported: HashMap::with_hasher(FixedState),
            groups: Vec::new(),
            anchors: BTreeMap::new(),
            items: HashMap::with_hasher(FixedState),
            taken: HashSet::with_hasher(FixedState),
            links: HashMap::with_hasher(FixedState),
        };
        graph.items.extend(items.filter_map(|id| {
            let (_, e) = graph.records.get(place(&graph.records, id)?)?;
            Some((id, item(ex, e, id)?))
        }));
        let groups: BTreeSet<Group<'_>> = unused.iter().map(|(_, group)| *group).collect();
        let groups: BTreeMap<Group<'_>, usize> = groups.into_iter().zip(0..).collect();
        graph.groups = groups.keys().map(|g| g.name().into()).collect();
        for (id, group) in unused {
            anchors.remove(&id);
            graph.items.remove(&id);
            if let (Some(at), Some(group)) = (graph.number(id), groups.get(&group)) {
                let (group, counted) = (*group, !held.contains_key(&id));
                graph.reported.insert(at, Reported { group, counted });
            }
        }
        graph.anchors = anchors;
        let taken = &whole.taken;
        let ids = taken.bodies.iter().chain(&taken.meshes);
        let ids = ids.chain(&taken.layers).chain(&taken.files).chain(used);
        let numbers: Vec<u32> = ids.filter_map(|id| graph.number(*id)).collect();
        graph.taken.extend(numbers);
        graph.link();
        graph
    }

    /// Fills [`Self::links`]. A link that is itself unused goes only with a record that is in a net
    /// without it: else what two of them are about, a shape aspect say, would make them one net.
    fn link(&mut self) {
        let kinds = Links::new();
        let mut links: HashMap<u32, Vec<u32>, FixedState> = HashMap::with_hasher(FixedState);
        let mut unused = Vec::new();
        for (link, (id, e)) in (0..).zip(&self.records) {
            if self.anchor(*id).is_some() {
                continue;
            }
            for to in kinds.about(e).flat_map(refs) {
                if let To::Record(at) = self.to(to) {
                    if !self.reported.contains_key(&link) {
                        links.entry(at).or_default().push(link);
                    } else if at != link {
                        unused.push((at, link));
                    }
                }
            }
        }
        self.links = links;
        if unused.is_empty() {
            return;
        }
        let (parts, state) = self.components();
        for (at, link) in unused {
            if let Some(State::In(part)) = state.get(at as usize)
                && parts.get(*part as usize).is_some_and(|p| p.reaches)
            {
                self.links.entry(at).or_default().push(link);
            }
        }
    }

    /// How many records the import report counts.
    pub(super) fn counted(&self) -> usize {
        self.reported.values().filter(|r| r.counted).count()
    }

    fn number(&self, id: u64) -> Option<u32> {
        u32::try_from(place(&self.records, id)?).ok()
    }

    fn record(&self, at: u32) -> Option<(u64, &'a Instance)> {
        self.records.get(at as usize).copied()
    }

    /// The entity id of the record `at`.
    pub(super) fn id(&self, at: u32) -> u64 {
        self.record(at).map_or(0, |(id, _)| id)
    }

    /// The anchor `#id`, if it is one.
    pub(super) fn anchor(&self, id: u64) -> Option<Anchor> {
        let known = self.anchors.get(&id).copied();
        known.or_else(|| self.items.get(&id).copied())
    }

    /// What a reference to `#id` leads to.
    fn to(&self, id: u64) -> To {
        match self.number(id) {
            None => To::Missing(id),
            Some(_) if self.anchor(id).is_some() => To::Anchor(id),
            Some(at) => To::Record(at),
        }
    }

    /// What the record `at` holds: all it refers to, and the links about it.
    fn holds(&self, at: u32) -> impl Iterator<Item = To> {
        let records = self.record(at).map_or(&[][..], |(_, e)| e.records());
        let refers = records.iter().flat_map(|r| &r.params).flat_map(refs);
        let links = self.links.get(&at).into_iter().flatten();
        refers
            .map(|id| self.to(id))
            .chain(links.map(|link| To::Record(*link)))
    }

    /// The roots, by number, ascending: one for each group of records that hold one another and
    /// that nothing else holds, where it holds an unused record.
    pub(super) fn roots(&self) -> Vec<u32> {
        let (parts, _) = self.components();
        let roots = parts.iter().filter(|p| p.reaches && !p.held);
        let mut roots: Vec<u32> = roots.map(|p| p.first).collect();
        roots.sort_unstable();
        roots
    }

    /// The groups of records that hold one another, and which each record is in: those that a net
    /// can start at, and what they hold.
    ///
    /// Tarjan's search for the strongly connected components: a component is closed after all it
    /// leads to, so whether it holds an unused record is known then.
    fn components(&self) -> (Vec<Component>, Vec<State>) {
        let mut parts: Vec<Component> = Vec::new();
        let mut state = vec![State::Unmet; self.records.len()];
        let mut met = 0;
        // The records met and not in a component yet, and those that are being gone through.
        let mut loose: Vec<u32> = Vec::new();
        let mut open: Vec<Step> = Vec::new();
        for start in (0..).take(self.records.len()) {
            if !matches!(state.get(start as usize), Some(State::Unmet)) || !self.can_start(start) {
                continue;
            }
            let mut next = Some(start);
            loop {
                if let Some(at) = next.take() {
                    if let Some(s) = state.get_mut(at as usize) {
                        *s = State::Loose(met);
                    }
                    loose.push(at);
                    open.push(self.step(at, met));
                    met += 1;
                }
                let Some(step) = open.last_mut() else { break };
                if let Some(to) = step.to.next() {
                    match state.get(to as usize) {
                        Some(State::Unmet) => next = Some(to),
                        Some(State::Loose(other)) => step.low = step.low.min(*other),
                        Some(State::In(part)) => {
                            if let Some(part) = parts.get_mut(*part as usize) {
                                part.held = true;
                                step.reaches |= part.reaches;
                            }
                        }
                        None => {}
                    }
                    continue;
                }
                let (at, low, reaches) = (step.at, step.low, step.reaches);
                let closed = low == step.met;
                open.pop();
                if closed {
                    let part = u32::try_from(parts.len()).unwrap_or(u32::MAX);
                    let from = loose.iter().rposition(|l| *l == at).unwrap_or(0);
                    let mut first = (true, at);
                    for member in loose.drain(from..) {
                        if let Some(s) = state.get_mut(member as usize) {
                            *s = State::In(part);
                        }
                        let counted = self.reported.get(&member).is_some_and(|r| r.counted);
                        first = first.min((!counted, member));
                    }
                    parts.push(Component {
                        first: first.1,
                        held: !open.is_empty(),
                        reaches,
                    });
                }
                if let Some(up) = open.last_mut() {
                    up.reaches |= reaches;
                    if !closed {
                        up.low = up.low.min(low);
                    }
                }
            }
        }
        (parts, state)
    }

    /// Whether a net can start at the record `at`: at an unused one, and at any that is no anchor
    /// and that the import did not take for another reader.
    fn can_start(&self, at: u32) -> bool {
        let taken = || self.taken.contains(&at) || self.anchor(self.id(at)).is_some();
        self.reported.contains_key(&at) || !taken()
    }

    /// The start of [`Self::components`]' way through the record `at`.
    fn step(&self, at: u32, met: u32) -> Step {
        let to = self.holds(at).filter_map(|to| match to {
            To::Record(at) => Some(at),
            _ => None,
        });
        let to: Vec<u32> = to.collect();
        Step {
            at,
            met,
            low: met,
            reaches: self.reported.contains_key(&at),
            to: to.into_iter(),
        }
    }

    /// The net of the record `root`, where `room` has room for it.
    pub(super) fn net(&self, root: u32, room: &mut Room) -> Result<Net, Limit> {
        if room.nets == 0 {
            return Err(Limit::Nets);
        }
        let mut records = BTreeSet::from([root]);
        let mut anchors = BTreeSet::new();
        let mut missing = BTreeSet::new();
        let mut new = Vec::new();
        let mut bytes = 0;
        let (mut lowest, mut highest) = (Ap242Edition::First, Some(Ap242Edition::Fourth));
        let mut open = vec![root];
        while let Some(at) = open.pop() {
            if records.len() > room.records {
                return Err(Limit::Records);
            }
            let look = self.look(at, room).ok_or(Limit::Records)?;
            if !room.given.contains(&at) {
                bytes += look.bytes;
                if bytes > room.bytes {
                    return Err(Limit::Bytes);
                }
                new.push(at);
            }
            lowest = lowest.max(look.editions.map_or(lowest, |(first, _)| first));
            highest = highest.min(look.editions.map(|(_, last)| last));
            for to in self.holds(at) {
                match to {
                    To::Record(to) => {
                        if records.insert(to) {
                            open.push(to);
                        }
                    }
                    To::Anchor(id) => {
                        anchors.insert(id);
                    }
                    To::Missing(id) => {
                        missing.insert(id);
                    }
                }
            }
        }
        room.nets -= 1;
        room.records -= records.len();
        room.bytes -= bytes;
        room.given.extend(new);
        Ok(Net {
            root: self.id(root),
            what: self.what(root, &records),
            edition: highest.is_some_and(|h| lowest <= h).then_some(lowest),
            records: records.into_iter().map(|at| self.id(at)).collect(),
            anchors: anchors.into_iter().collect(),
            missing: missing.into_iter().collect(),
        })
    }

    /// The record `at` for a net. All of a file's records are gone through once for nothing; what
    /// several nets share is taken from `room` each time after: `None` where that is used up.
    fn look(&self, at: u32, room: &mut Room) -> Option<Look> {
        if let Some(look) = room.looks.get(&at) {
            room.values = room.values.checked_sub(look.values)?;
            return Some(*look);
        }
        let (_, e) = self.record(at)?;
        let (values, bytes) = size(e);
        let look = Look {
            values: values + self.links.get(&at).map_or(0, Vec::len),
            bytes,
            editions: self.editions.all(e),
            context: e.records().iter().any(|r| r.name.ends_with("_CONTEXT")),
        };
        room.looks.insert(at, look);
        Some(look)
    }

    /// The names of the groups that the report counts `records` in, that of `root` first.
    fn what(&self, root: u32, records: &BTreeSet<u32>) -> Vec<Arc<str>> {
        let group = |at: &u32| {
            let reported = self.reported.get(at)?;
            reported.counted.then_some(reported.group)
        };
        let first = group(&root);
        let groups: BTreeSet<usize> = records.iter().filter_map(group).collect();
        let others = groups.into_iter().filter(|g| Some(*g) != first);
        let all = first.into_iter().chain(others);
        all.filter_map(|g| self.groups.get(g).cloned()).collect()
    }

    /// The records of the nets given.
    pub(super) fn given(&self, room: &Room) -> Vec<(u64, Instance)> {
        let mut given: Vec<u32> = room.given.iter().copied().collect();
        given.sort_unstable();
        let records = given.iter().filter_map(|at| self.record(*at));
        records.map(|(id, e)| (id, e.clone())).collect()
    }

    /// By the records of the nets given, the anchors that name them: not the bodies and meshes,
    /// and not for a context, which every representation has.
    pub(super) fn named(&self, room: &Room) -> BTreeMap<u64, Vec<u64>> {
        let mut named: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        for (anchor, kind) in &self.anchors {
            if matches!(kind, Anchor::Body(_) | Anchor::Mesh(_)) {
                continue;
            }
            let e = self.number(*anchor).and_then(|at| self.record(at));
            let records = e.map_or(&[][..], |(_, e)| e.records());
            for id in records.iter().flat_map(|r| &r.params).flat_map(refs) {
                let given = self.number(id).filter(|at| room.given.contains(at));
                let look = given.and_then(|at| room.looks.get(&at));
                if look.is_none_or(|l| l.context) {
                    continue;
                }
                let by = named.entry(id).or_default();
                if by.last() != Some(anchor) {
                    by.push(*anchor);
                }
            }
        }
        named
    }
}

impl Graph<'_> {
    /// The lists among the anchors of `named`, each without what it lists, and the contexts of
    /// the representations with what these need: as far as `room` has room for them.
    pub(super) fn lists(
        &self,
        named: &BTreeMap<u64, Vec<u64>>,
        room: &mut Room,
    ) -> Vec<(u64, Instance)> {
        let anchors: BTreeSet<u64> = named.values().flatten().copied().collect();
        let mut out = BTreeMap::new();
        // What is looked at in vain is not looked at without end either.
        let mut work = room.bytes;
        for id in anchors {
            let lists = matches!(
                self.anchor(id),
                Some(
                    Anchor::List
                        | Anchor::Part {
                            record: PartRecord::Representation,
                            ..
                        }
                )
            );
            let e = self.number(id).filter(|_| lists);
            let Some(list) = e.and_then(|at| emptied(self.record(at)?.1)) else {
                continue;
            };
            let (_, bytes) = size(&list);
            let params = list.records().iter().flat_map(|r| &r.params);
            let needs: Vec<u64> = params.flat_map(refs).collect();
            let mut needs = needs.into_iter();
            if needs.all(|n| self.context(n, room, &mut work, &mut out)) && bytes <= room.bytes {
                room.bytes -= bytes;
                out.insert(id, list);
            }
        }
        out.into_iter().collect()
    }

    /// Puts the record `id` and all it holds into `out`, if there is no anchor among them, the
    /// file has them all and `room` has room for them. What it looks at is taken from `work`.
    fn context(
        &self,
        id: u64,
        room: &mut Room,
        work: &mut usize,
        out: &mut BTreeMap<u64, Instance>,
    ) -> bool {
        let To::Record(start) = self.to(id) else {
            return false;
        };
        let (mut more, mut bytes, mut open) = (BTreeSet::new(), 0, vec![start]);
        while let Some(at) = open.pop() {
            if out.contains_key(&self.id(at)) || !more.insert(at) {
                continue;
            }
            let Some(look) = self.look(at, room) else {
                return false;
            };
            bytes += look.bytes;
            if bytes > room.bytes || look.bytes > *work {
                return false;
            }
            *work -= look.bytes;
            for to in self.holds(at) {
                match to {
                    To::Record(at) => open.push(at),
                    To::Anchor(_) | To::Missing(_) => return false,
                }
            }
        }
        room.bytes -= bytes;
        let more = more.into_iter().filter_map(|at| self.record(at));
        out.extend(more.map(|(id, e)| (id, e.clone())));
        true
    }
}

/// `e` with nothing in its list, where it has one.
fn emptied(e: &Instance) -> Option<Instance> {
    let is_list = |p: &&Param| matches!(p, Param::List(_));
    let params = e.records().iter().flat_map(|r| &r.params);
    if params.filter(is_list).count() != 1 {
        return None;
    }
    let param = |p: &Param| match p {
        Param::List(_) => Param::List(Vec::new()),
        p => p.clone(),
    };
    let record = |r: &Record| Record::new(&*r.name, r.params.iter().map(param).collect());
    Some(match e {
        Instance::Simple(r) => Instance::Simple(record(r)),
        Instance::Complex(parts) => Instance::Complex(parts.iter().map(record).collect()),
    })
}

/// How much `e` is: its values at every depth, and its bytes, as [`Limits::bytes`] counts them.
pub(super) fn size(e: &Instance) -> (usize, usize) {
    let (mut values, mut bytes) = (0, 0);
    let mut open = Vec::new();
    for r in e.records() {
        values += 1;
        bytes += r.name.len();
        open.extend(&r.params);
        while let Some(p) = open.pop() {
            values += 1;
            bytes += match p {
                Param::Str(s) | Param::Enum(s) | Param::Binary(s) => s.len(),
                Param::List(l) => {
                    open.extend(l);
                    8
                }
                Param::Typed { name, value } => {
                    open.push(value);
                    name.len()
                }
                _ => 8,
            };
        }
    }
    (values, bytes)
}

/// Where a reference leads.
enum To {
    /// To a record that a net can have, by number.
    Record(u32),
    /// To an anchor, by entity id.
    Anchor(u64),
    /// Nowhere: the file has no record of this id.
    Missing(u64),
}

/// How far [`Graph::roots`] is with a record.
#[derive(Clone, Copy)]
enum State {
    Unmet,
    /// Met as this one, in no component yet.
    Loose(u32),
    /// In this component.
    In(u32),
}

/// A record that [`Graph::roots`] goes through.
struct Step {
    at: u32,
    met: u32,
    /// The first met of the loose records it leads to.
    low: u32,
    reaches: bool,
    /// The records it holds that are still to be gone to.
    to: std::vec::IntoIter<u32>,
}

/// Records that hold one another.
struct Component {
    /// The first of them, of those the report counts where there are some.
    first: u32,
    /// Whether another component holds it.
    held: bool,
    /// Whether it holds an unused record.
    reaches: bool,
}

/// What is left of the [`Limits`], and what was given.
pub(super) struct Room {
    nets: usize,
    records: usize,
    bytes: usize,
    /// The values that may still be gone through again, for nets that fit or not.
    values: usize,
    /// The records gone through, by number.
    looks: HashMap<u32, Look, FixedState>,
    /// The records of the nets given, by number.
    given: HashSet<u32, FixedState>,
}

impl Room {
    pub(super) fn new(limits: &Limits) -> Self {
        Self {
            nets: limits.nets,
            records: limits.records,
            bytes: limits.bytes,
            values: limits.records.saturating_mul(16),
            looks: HashMap::with_hasher(FixedState),
            given: HashSet::with_hasher(FixedState),
        }
    }

    /// The bytes of what was given out of `limits`.
    pub(super) fn bytes_given(&self, limits: &Limits) -> usize {
        limits.bytes.saturating_sub(self.bytes)
    }
}

/// What a net needs of a record beside what it holds.
#[derive(Clone, Copy)]
struct Look {
    /// How much there is to go through: its values at every depth, and the links about it.
    values: usize,
    /// Its bytes, as [`Limits::bytes`] counts them.
    bytes: usize,
    /// The first and the last edition of AP242 that has all its entity types; the last can be
    /// before the first. `None` where one has none.
    editions: Option<(Ap242Edition, Ap242Edition)>,
    /// Whether it is a context.
    context: bool,
}

/// The place of the record `#id` in `records`.
fn place(records: &[(u64, &Instance)], id: u64) -> Option<usize> {
    records.binary_search_by_key(&id, |(id, _)| *id).ok()
}
