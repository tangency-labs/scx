// Written for solidcorex. Apache-2.0.
//! The faces, edges and vertices one body holds, as bits by id, and the next id of each kind
//! a new entity may take.

use scx_brep::{Brep, EdgeId, Entity, FaceId, VertexId};

/// A set of ids of one kind, a bit per id. Equal sets compare equal whatever zero words
/// trail them.
#[derive(Debug, Clone, Default)]
struct Bits(Vec<u64>);

impl PartialEq for Bits {
    fn eq(&self, other: &Self) -> bool {
        let n = self.0.len().max(other.0.len());
        (0..n).all(|i| self.0.get(i).unwrap_or(&0) == other.0.get(i).unwrap_or(&0))
    }
}

impl Eq for Bits {}

impl Bits {
    fn has(&self, raw: u32) -> bool {
        let (word, bit) = (raw as usize / 64, raw % 64);
        self.0.get(word).is_some_and(|w| w >> bit & 1 == 1)
    }

    fn set(&mut self, raw: u32, on: bool) {
        let (word, bit) = (raw as usize / 64, raw % 64);
        if on && word >= self.0.len() {
            self.0.resize(word + 1, 0);
        }
        if let Some(w) = self.0.get_mut(word) {
            if on {
                *w |= 1 << bit;
            } else {
                *w &= !(1 << bit);
            }
        }
    }

    /// The ids held, ascending.
    fn iter(&self) -> impl Iterator<Item = u32> + '_ {
        self.0.iter().enumerate().flat_map(|(i, &w)| {
            (0..64u32)
                .filter(move |b| w >> b & 1 == 1)
                .map(move |b| i as u32 * 64 + b)
        })
    }
}

/// The kinds a history tracks, as an index: faces, edges, vertices.
pub(crate) const KINDS: usize = 3;

/// The kind index and raw id of a tracked entity; `None` for a region or shell.
pub(crate) const fn slot(e: Entity) -> Option<(usize, u32)> {
    match e {
        Entity::Face(f) => Some((0, f.raw())),
        Entity::Edge(e) => Some((1, e.raw())),
        Entity::Vertex(v) => Some((2, v.raw())),
        Entity::Region(_) | Entity::Shell(_) => None,
    }
}

/// The entity of kind index `kind` numbered `raw`.
pub(crate) const fn entity(kind: usize, raw: u32) -> Option<Entity> {
    match kind {
        0 => Some(Entity::Face(FaceId::from_raw(raw))),
        1 => Some(Entity::Edge(EdgeId::from_raw(raw))),
        2 => Some(Entity::Vertex(VertexId::from_raw(raw))),
        _ => None,
    }
}

/// What one body holds, by kind, and the least id each kind may still create.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct Alive {
    held: [Bits; KINDS],
    next: [u32; KINDS],
}

impl Alive {
    /// What `body` holds.
    pub(crate) fn of(body: &Brep) -> Self {
        let mut a = Self::default();
        for f in body.faces() {
            a.make(f.id().into());
        }
        for e in body.edges() {
            a.make(e.id().into());
        }
        for v in body.vertices() {
            a.make(v.id().into());
        }
        a
    }

    /// Whether `e` is held; never a region or shell.
    pub(crate) fn has(&self, e: Entity) -> bool {
        slot(e).is_some_and(|(k, raw)| self.held.get(k).is_some_and(|b| b.has(raw)))
    }

    /// Whether `e` may be created: never held here or before.
    pub(crate) fn fresh(&self, e: Entity) -> bool {
        slot(e).is_some_and(|(k, raw)| self.next.get(k).is_some_and(|&n| raw >= n))
    }

    /// `e` made.
    pub(crate) fn make(&mut self, e: Entity) {
        if let Some((k, raw)) = slot(e) {
            if let Some(b) = self.held.get_mut(k) {
                b.set(raw, true);
            }
            if let Some(n) = self.next.get_mut(k) {
                *n = (*n).max(raw.saturating_add(1));
            }
        }
    }

    /// `e` gone.
    pub(crate) fn drop(&mut self, e: Entity) {
        if let Some((k, raw)) = slot(e)
            && let Some(b) = self.held.get_mut(k)
        {
            b.set(raw, false);
        }
    }

    /// Kind `kind`'s table by id for a record: one slot per id below the next id, a live one
    /// where the id is held.
    pub(crate) fn table(
        &self,
        kind: usize,
    ) -> impl ExactSizeIterator<Item = Option<&'static ()>> + '_ {
        let n = self.next.get(kind).copied().unwrap_or(0);
        let held = self.held.get(kind);
        (0..n).map(move |i| held.filter(|b| b.has(i)).map(|_| &()))
    }

    /// The table length is the next id, even if the last or every slot was deleted.
    pub(crate) fn fill(&mut self, kind: usize, table: &[Option<()>]) {
        if let (Some(bits), Some(next)) = (self.held.get_mut(kind), self.next.get_mut(kind)) {
            // The slot count in the record is a u32.
            *next = table.len() as u32;
            for (raw, slot) in (0..*next).zip(table) {
                if slot.is_some() {
                    bits.set(raw, true);
                }
            }
        }
    }

    /// The entities held, by kind then id.
    pub(crate) fn iter(&self) -> impl Iterator<Item = Entity> + '_ {
        self.held
            .iter()
            .enumerate()
            .flat_map(|(k, b)| b.iter().filter_map(move |raw| entity(k, raw)))
    }
}
