// Written for solidcorex. Apache-2.0.
//! The history record (research 86 FA3): a [`History`] as bytes or text through `scx-record`'s
//! primitives, under the magic `SCXH` and format version 1.
//!
//! - **What is stored.** The start's live ids and next id per kind, as tables by id.
//!   Deleted slots count towards the length even at the end. Then each step:
//!   its [`Changes`] (every list as the operation returned it, ids only) and its [`Roles`] when
//!   it has them. Ids are never positions: a face is the number it has in its body, as in the
//!   body record. The caller pairs the records by document, body and revision.
//! - **What is not.** The heirs of each step ([`Step::new`] finds them again), the history's
//!   last body ([`History::push`] finds it again) and the bodies themselves. Nothing derived.
//! - **Reading checks everything.** Every list the `Changes` documents as sorted must be, a
//!   new entity's origins must be the normal form, and a roles table must be each face once
//!   in ascending order and each role once. A record that is not is `NonCanonical`, so each
//!   history has one spelling and `encode(decode(x)) == x`. Then each step is pushed, so a
//!   step that does not fit the one before it is [`LoadError::Fit`] with the typed
//!   [`FateError`], and a decoded history is one `push` could have built.
//! - **What the writer trusts.** `Changes` whose lists are unsorted (hand-built, since the
//!   fields are public) are written as given and refused on reading. Operations return them
//!   sorted, so only a hand-built value meets it.

use core::fmt;

use scx_brep::{
    Changes, Coincidence, EdgeId, Entity, EntityChanges, FaceId, Merge, Operand, Origin, Origins,
    RegionId, ShellId, Touch, Tracked, VertexId,
};
use scx_num::error::ErrorKind;
use scx_record::{
    HISTORY, Limits, ReadCause, ReadError, Sink, Source, TextReader, TextWriter, WriteError,
    Writer, tags,
};

use crate::alive::{Alive, KINDS};
use crate::error::FateError;
use crate::history::enter;
use crate::{End, History, Part, Role, Roles, Step};

/// Why a history record did not load.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LoadError {
    /// The bytes or text are not a history record, or one of its values is not canonical:
    /// the offset and the typed cause.
    Read(ReadError),
    /// The record reads, but its step number `step` does not fit the steps before it
    /// ([`History::push`]'s refusal).
    Fit(FateError),
}

impl LoadError {
    /// What the caller does next: the cause's kind.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Read(e) => e.kind(),
            Self::Fit(e) => e.kind(),
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Read(_) => "read",
            Self::Fit(_) => "fit",
        }
    }
}

impl fmt::Display for LoadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Read(_) => f.write_str("the history record does not read"),
            Self::Fit(_) => f.write_str("a step of the history record does not fit the one before"),
        }
    }
}

impl core::error::Error for LoadError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Read(e) => Some(e),
            Self::Fit(e) => Some(e),
        }
    }
}

impl From<ReadError> for LoadError {
    fn from(e: ReadError) -> Self {
        Self::Read(e)
    }
}

impl History {
    /// The history as a binary record.
    ///
    /// # Errors
    ///
    /// [`WriteError`] when a list has more than `u32::MAX` entries.
    pub fn to_bytes(&self) -> Result<Vec<u8>, WriteError> {
        let mut w = Writer::new();
        self.put(&mut w)?;
        Ok(w.finish())
    }

    /// The history as a text record: the binary record's fields, one word each.
    ///
    /// # Errors
    ///
    /// As [`History::to_bytes`].
    pub fn to_text(&self) -> Result<String, WriteError> {
        let mut w = TextWriter::new();
        self.put(&mut w)?;
        Ok(w.finish())
    }

    /// The history a binary record holds. A start table over `limits`, and an entity a step
    /// makes whose id lies past them, are refused before anything is allocated for them.
    ///
    /// The record does not identify a body. Pair it with the right revision before
    /// following a reference. [`History::check_head`] compares only live IDs, which
    /// can match across unrelated bodies or when a move was left out.
    ///
    /// # Errors
    ///
    /// [`LoadError::Read`] when the bytes are not a canonical history record,
    /// [`LoadError::Fit`] when a step does not fit the one before it.
    pub fn from_bytes(bytes: &[u8], limits: Limits) -> Result<Self, LoadError> {
        let mut r = scx_record::Reader::new(bytes);
        let h = Self::take(&mut r, limits)?;
        r.finish()?;
        Ok(h)
    }

    /// The history a text record holds. As with [`History::from_bytes`], the caller
    /// must pair the records. [`History::check_head`] compares only live IDs.
    ///
    /// # Errors
    ///
    /// As [`History::from_bytes`].
    pub fn from_text(text: &str, limits: Limits) -> Result<Self, LoadError> {
        let mut r = TextReader::new(text);
        let h = Self::take(&mut r, limits)?;
        r.finish()?;
        Ok(h)
    }

    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        w.header(HISTORY);
        for kind in 0..KINDS {
            w.line();
            w.slots(self.start.table(kind), |_, ()| Ok(()))?;
        }
        w.line();
        w.list(self.steps(), put_step)
    }

    fn take<R: Source>(r: &mut R, limits: Limits) -> Result<Self, LoadError> {
        let version = r.header(HISTORY)?;
        // Every version so far has this layout (later versions change only what a body record
        // holds); one that changes it adds a `match` on it here (01 §7.4).
        debug_assert!((1..=scx_record::FORMAT_VERSION).contains(&version));
        let mut start = Alive::default();
        for kind in 0..KINDS {
            r.line();
            let table = r.slots(limits.slots, |_, _| Ok(()))?;
            start.fill(kind, &table);
        }
        r.line();
        let n = r.count()?;
        let mut h = Self {
            head: start.clone(),
            start,
            steps: Vec::new(),
        };
        for at in 0..n {
            let step = take_step(r, limits.slots)?;
            // Entered in place, not by `push`, which copies the ids held for each step: a
            // record that fails is dropped whole.
            enter(&step, &mut h.head, at).map_err(LoadError::Fit)?;
            h.steps.push(step);
        }
        Ok(h)
    }
}

fn not_canonical(at: usize, record: &'static str) -> ReadError {
    ReadError::new(at, ReadCause::NonCanonical { record })
}

// ---- tags --------------------------------------------------------------------------------

tags! {
    /// An [`Entity`]'s kind on the wire.
    enum EntityTag: "entity" {
        Region = 0, "region";
        Shell = 1, "shell";
        Face = 2, "face";
        Edge = 3, "edge";
        Vertex = 4, "vertex";
    }
}

tags! {
    /// An [`Origin`]'s kind on the wire.
    enum OriginTag: "origin" {
        Face = 0, "face";
        Edge = 1, "edge";
        Vertex = 2, "vertex";
        Offset = 3, "offset";
        Operand = 4, "operand";
        Free = 5, "free";
    }
}

tags! {
    /// A [`Touch`] on the wire.
    enum TouchTag: "touch" {
        Boundary = 0, "boundary";
        Geometry = 1, "geometry";
    }
}

tags! {
    /// A [`Role`]'s kind on the wire.
    enum RoleTag: "role" {
        Wall = 0, "wall";
        Side = 1, "side";
        Cap = 2, "cap";
    }
}

tags! {
    /// A [`Part`] on the wire.
    enum PartTag: "part" {
        Whole = 0, "whole";
        Before = 1, "before";
        After = 2, "after";
        Piece = 3, "piece";
    }
}

tags! {
    /// An [`End`] on the wire.
    enum EndTag: "end" {
        Start = 0, "start";
        Finish = 1, "finish";
    }
}

// ---- ids and entities --------------------------------------------------------------------

/// The three tracked id kinds, by number.
trait Raw: Tracked {
    fn number(self) -> u32;
    fn numbered(raw: u32) -> Self;
}

macro_rules! raw {
    ($($id:ident),+) => {$(
        impl Raw for $id {
            fn number(self) -> u32 {
                self.raw()
            }
            fn numbered(raw: u32) -> Self {
                Self::from_raw(raw)
            }
        }
    )+};
}
raw!(FaceId, EdgeId, VertexId);

fn put_id<I: Raw, S: Sink>(w: &mut S, id: I) {
    w.u32(id.number());
}

fn take_id<I: Raw, R: Source>(r: &mut R) -> Result<I, ReadError> {
    r.u32().map(I::numbered)
}

fn put_ids<I: Raw, S: Sink>(w: &mut S, ids: &[I]) -> Result<(), WriteError> {
    w.list(ids, |w, &id| {
        put_id(w, id);
        Ok(())
    })
}

fn take_ids<I: Raw, R: Source>(r: &mut R) -> Result<Vec<I>, ReadError> {
    r.list(take_id)
}

fn put_entity<S: Sink>(w: &mut S, e: Entity) {
    match e {
        Entity::Region(x) => {
            w.tag(EntityTag::Region);
            w.u32(x.raw());
        }
        Entity::Shell(x) => {
            w.tag(EntityTag::Shell);
            w.u32(x.raw());
        }
        Entity::Face(x) => {
            w.tag(EntityTag::Face);
            w.u32(x.raw());
        }
        Entity::Edge(x) => {
            w.tag(EntityTag::Edge);
            w.u32(x.raw());
        }
        Entity::Vertex(x) => {
            w.tag(EntityTag::Vertex);
            w.u32(x.raw());
        }
    }
}

fn take_entity<R: Source>(r: &mut R) -> Result<Entity, ReadError> {
    let tag = r.tag()?;
    let raw = r.u32()?;
    Ok(match tag {
        EntityTag::Region => Entity::Region(RegionId::from_raw(raw)),
        EntityTag::Shell => Entity::Shell(ShellId::from_raw(raw)),
        EntityTag::Face => Entity::Face(FaceId::from_raw(raw)),
        EntityTag::Edge => Entity::Edge(EdgeId::from_raw(raw)),
        EntityTag::Vertex => Entity::Vertex(VertexId::from_raw(raw)),
    })
}

fn put_origin<S: Sink>(w: &mut S, o: Origin) {
    match o {
        Origin::Face(x) => {
            w.tag(OriginTag::Face);
            w.u32(x.raw());
        }
        Origin::Edge(x) => {
            w.tag(OriginTag::Edge);
            w.u32(x.raw());
        }
        Origin::Vertex(x) => {
            w.tag(OriginTag::Vertex);
            w.u32(x.raw());
        }
        Origin::Offset(e) => {
            w.tag(OriginTag::Offset);
            put_entity(w, e);
        }
        Origin::Operand(op, e) => {
            w.tag(OriginTag::Operand);
            w.u32(op.raw());
            put_entity(w, e);
        }
        Origin::Free => w.tag(OriginTag::Free),
    }
}

fn put_origins<S: Sink>(w: &mut S, list: &[Origin]) -> Result<(), WriteError> {
    w.list(list, |w, &o| {
        put_origin(w, o);
        Ok(())
    })
}

fn take_origin<R: Source>(r: &mut R) -> Result<Origin, ReadError> {
    Ok(match r.tag()? {
        OriginTag::Face => Origin::Face(FaceId::from_raw(r.u32()?)),
        OriginTag::Edge => Origin::Edge(EdgeId::from_raw(r.u32()?)),
        OriginTag::Vertex => Origin::Vertex(VertexId::from_raw(r.u32()?)),
        OriginTag::Offset => Origin::Offset(take_entity(r)?),
        OriginTag::Operand => {
            let op = Operand::from_raw(r.u32()?);
            Origin::Operand(op, take_entity(r)?)
        }
        OriginTag::Free => Origin::Free,
    })
}

/// A list of origins as the record keeps it: sorted, with `Free` alone.
fn take_origin_list<R: Source>(r: &mut R, strict: bool) -> Result<Vec<Origin>, ReadError> {
    let at = r.at();
    let list = r.list(take_origin)?;
    let ok = if strict {
        // A new entity's: exactly the normal form, never empty.
        Origins::new(list.clone()).as_slice() == list.as_slice()
    } else {
        // What a merge took: sorted. (`Free` never stands in `taken`; sorted is what
        // `Changes::then` and the operations keep.)
        ascending(&list, |o| *o, false)
    };
    if ok {
        Ok(list)
    } else {
        Err(not_canonical(at, "origins"))
    }
}

/// Whether `v`'s keys ascend: strictly, or at least not downward.
fn ascending<T, K: Ord>(v: &[T], key: impl Fn(&T) -> K, strict: bool) -> bool {
    v.windows(2).all(|w| match w {
        [a, b] if strict => key(a) < key(b),
        [a, b] => key(a) <= key(b),
        _ => true,
    })
}

// ---- Changes -----------------------------------------------------------------------------

fn put_changes<S: Sink>(w: &mut S, c: &Changes) -> Result<(), WriteError> {
    put_kind(w, &c.faces)?;
    put_kind(w, &c.edges)?;
    put_kind(w, &c.vertices)
}

fn take_changes<R: Source>(r: &mut R, limit: u32) -> Result<Changes, ReadError> {
    let mut c = Changes::default();
    c.faces = take_kind(r, limit)?;
    c.edges = take_kind(r, limit)?;
    c.vertices = take_kind(r, limit)?;
    Ok(c)
}

fn put_kind<I: Raw, S: Sink>(w: &mut S, k: &EntityChanges<I>) -> Result<(), WriteError> {
    w.line();
    w.list(&k.replaced, |w, &(id, touch)| {
        put_id(w, id);
        w.tag(match touch {
            Touch::Boundary => TouchTag::Boundary,
            Touch::Geometry => TouchTag::Geometry,
        });
        Ok(())
    })?;
    w.list(&k.created, |w, (id, origins)| {
        put_id(w, *id);
        put_origins(w, origins.as_slice())
    })?;
    w.list(&k.merged, |w, m| {
        put_id(w, m.survivor);
        put_ids(w, &m.absorbed)?;
        put_origins(w, &m.taken)
    })?;
    w.list(&k.coincident, |w, c| {
        w.u32(c.operand.raw());
        put_id(w, c.entity);
        put_id(w, c.onto);
        Ok(())
    })?;
    put_ids(w, &k.removed)?;
    w.list(&k.split, |w, s| {
        put_id(w, s.from);
        put_ids(w, &s.pieces)
    })
}

fn take_kind<I: Raw, R: Source>(r: &mut R, limit: u32) -> Result<EntityChanges<I>, ReadError> {
    r.line();
    let mut k = EntityChanges::default();
    let at = r.at();
    k.replaced = r.list(|r| {
        let id = take_id(r)?;
        let touch = match r.tag()? {
            TouchTag::Boundary => Touch::Boundary,
            TouchTag::Geometry => Touch::Geometry,
        };
        Ok((id, touch))
    })?;
    check(at, "replaced", ascending(&k.replaced, |&(id, _)| id, true))?;
    let at = r.at();
    k.created = r.list(|r| {
        let at = r.at();
        let id: I = take_id(r)?;
        // An id is a place in its kind's table, as a slot of the start's is.
        if id.number() >= limit {
            let count = id.number().saturating_add(1);
            return Err(ReadError::new(at, ReadCause::TooMany { count, limit }));
        }
        let origins = take_origin_list(r, true)?;
        Ok((id, Origins::new(origins)))
    })?;
    check(at, "created", ascending(&k.created, |(id, _)| *id, true))?;
    let at = r.at();
    k.merged = r.list(|r| {
        let survivor = take_id(r)?;
        let at = r.at();
        let absorbed: Vec<I> = take_ids(r)?;
        check(at, "absorbed", ascending(&absorbed, |&a| a, true))?;
        let taken = take_origin_list(r, false)?;
        Ok(Merge {
            survivor,
            absorbed,
            taken,
        })
    })?;
    check(at, "merged", ascending(&k.merged, |m| m.survivor, true))?;
    let at = r.at();
    k.coincident = r.list(|r| {
        let operand = Operand::from_raw(r.u32()?);
        let entity = take_id(r)?;
        let onto = take_id(r)?;
        Ok(Coincidence {
            operand,
            entity,
            onto,
        })
    })?;
    check(
        at,
        "coincident",
        // An operand's entity can lie on several of the body's: one long edge on two.
        ascending(&k.coincident, |c| (c.operand, c.entity, c.onto), true),
    )?;
    let at = r.at();
    k.removed = take_ids(r)?;
    check(at, "removed", ascending(&k.removed, |&x| x, true))?;
    let at = r.at();
    k.split = r.list(|r| {
        let from = take_id(r)?;
        let pieces = take_ids(r)?;
        Ok(scx_brep::Split { from, pieces })
    })?;
    check(at, "split", ascending(&k.split, |s| s.from, true))?;
    Ok(k)
}

fn check(at: usize, record: &'static str, ok: bool) -> Result<(), ReadError> {
    if ok {
        Ok(())
    } else {
        Err(not_canonical(at, record))
    }
}

// ---- Roles and steps ---------------------------------------------------------------------

fn put_role<S: Sink>(w: &mut S, role: Role) {
    match role {
        Role::Wall {
            piece,
            lp,
            segment,
            part,
        } => {
            w.tag(RoleTag::Wall);
            w.u32(piece);
            w.u32(lp);
            w.u32(segment);
            w.tag(match part {
                Part::Whole => PartTag::Whole,
                Part::Before => PartTag::Before,
                Part::After => PartTag::After,
                Part::Piece(_) => PartTag::Piece,
            });
            // the place in the segment's list follows its tag
            if let Part::Piece(k) = part {
                w.u32(k);
            }
        }
        Role::Side(j) => {
            w.tag(RoleTag::Side);
            w.u32(j);
        }
        Role::Cap(end) => {
            w.tag(RoleTag::Cap);
            w.tag(match end {
                End::Start => EndTag::Start,
                End::Finish => EndTag::Finish,
            });
        }
    }
}

fn take_role<R: Source>(r: &mut R) -> Result<Role, ReadError> {
    Ok(match r.tag()? {
        RoleTag::Wall => {
            let piece = r.u32()?;
            let lp = r.u32()?;
            let segment = r.u32()?;
            let part = match r.tag()? {
                PartTag::Whole => Part::Whole,
                PartTag::Before => Part::Before,
                PartTag::After => Part::After,
                PartTag::Piece => Part::Piece(r.u32()?),
            };
            Role::Wall {
                piece,
                lp,
                segment,
                part,
            }
        }
        RoleTag::Side => Role::Side(r.u32()?),
        RoleTag::Cap => Role::Cap(match r.tag()? {
            EndTag::Start => End::Start,
            EndTag::Finish => End::Finish,
        }),
    })
}

fn put_step<S: Sink>(w: &mut S, step: &Step) -> Result<(), WriteError> {
    w.line();
    put_changes(w, step.changes())?;
    w.line();
    w.bool(step.roles().is_some());
    if let Some(roles) = step.roles() {
        let all: Vec<(FaceId, Role)> = roles.iter().collect();
        w.list(&all, |w, &(face, role)| {
            put_id(w, face);
            put_role(w, role);
            Ok(())
        })?;
    }
    Ok(())
}

/// A step, whose new entities' ids lie below `limit`.
fn take_step<R: Source>(r: &mut R, limit: u32) -> Result<Step, ReadError> {
    r.line();
    let step = Step::new(take_changes(r, limit)?);
    r.line();
    if !r.bool()? {
        return Ok(step);
    }
    let at = r.at();
    let all = r.list(|r| {
        let face = take_id::<FaceId, R>(r)?;
        Ok((face, take_role(r)?))
    })?;
    check(at, "roles", ascending(&all, |&(f, _)| f, true))?;
    let mut roles = Roles::new();
    for (face, role) in all {
        roles
            .insert(face, role)
            .map_err(|_| not_canonical(at, "roles"))?;
    }
    Ok(step.with_roles(roles))
}

impl scx_brep::Located for LoadError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Read(c0) => c0.loci(),
            Self::Fit(c0) => c0.loci(),
        }
    }
}
