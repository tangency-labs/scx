// Written for solidcorex. Apache-2.0.
//! Faces taken out of a draft with the gap left open: [`Draft::remove_faces`], the one rule for
//! an operation that removes faces and heals nothing (the pin's `DeleteFace` with region
//! nesting, `brep::p3::delete_face`, and its batch `delete_faces_batch`).
//!
//! 1. The faces go, with their fins ([`Draft::remove_face`]).
//! 2. An edge only they used goes, unless it is to stay as a wire, and so does a vertex only
//!    such edges ended at.
//! 3. The regions on the two sides of each removed face become one, and so, repeatedly, where
//!    the caller asks for it ([`Voids::Joined`]), do two void regions on the two sides of a face
//!    left. The survivor is the outside where it is one of them, else the lowest; it is solid
//!    when all of them were ([`JoinedRegions`]).
//! 4. Each shell splits into its connected pieces: faces that share an edge or a vertex, the
//!    two sides of a face in one region, wires and lone vertices at their vertices. The shells
//!    of joined regions are one where a face removed or left between them has one region on
//!    both sides. A piece
//!    keeps the lowest shell it was in that no earlier piece took, so a shell that is still
//!    what it was is not rewritten.

use std::collections::{BTreeMap, BTreeSet};

use crate::brep::Brep;
use crate::check::Sets;
use crate::draft::Draft;
use crate::error::{Absent, TableFull};
use crate::id::{EdgeId, Entity, FaceId, RegionId, ShellId, VertexId};
use crate::record::{FaceSide, ShellRecord};
use crate::tables::Tables;

/// Why faces could not be removed, or shells not read again: the draft's own faults, none of a
/// draft made from a finished body whose ids have not run out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OpenError {
    /// The shell ids have run out.
    Full(TableFull),
    /// A record names an entity the draft does not hold.
    Absent(Absent),
}

impl From<TableFull> for OpenError {
    fn from(e: TableFull) -> Self {
        Self::Full(e)
    }
}

impl core::fmt::Display for OpenError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Full(e) => e.fmt(f),
            Self::Absent(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for OpenError {}

impl crate::Located for OpenError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Full(_) => Vec::new(),
            Self::Absent(c0) => c0.loci(),
        }
    }
}

fn absent(entity: impl Into<Entity>) -> OpenError {
    OpenError::Absent(Absent {
        entity: entity.into(),
    })
}

/// What becomes of two void regions that a face left parts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Voids {
    /// They are one, the face a sheet's in it: what a face parts is only material. This holds of
    /// every face of the body, one far from the faces removed among them.
    Joined,
    /// They stay as they are: only the regions the faces removed parted are joined.
    Kept,
}

/// The regions of a body joined across faces removed from it: each region's survivor, and
/// whether each survivor is solid (step 3 of the [module](self)).
#[derive(Debug, Clone)]
pub struct JoinedRegions {
    to: BTreeMap<RegionId, RegionId>,
    solid: BTreeMap<RegionId, bool>,
}

impl JoinedRegions {
    /// The regions of `body` joined across `removed`, and its voids joined ([`Voids::Joined`]):
    /// for a draft of it that removed them in its own way ([`Draft::reshell`]).
    #[must_use]
    pub fn across(body: &Brep, removed: &BTreeSet<FaceId>) -> Self {
        Self::of(body.tables(), removed, Voids::Joined)
    }

    fn of(t: &Tables, removed: &BTreeSet<FaceId>, voids: Voids) -> Self {
        // In id order, so the outside is first and each set's root its lowest region.
        let ids: Vec<(RegionId, bool)> = t.regions.iter().map(|(r, x)| (r, x.solid)).collect();
        let at: BTreeMap<RegionId, usize> = ids.iter().enumerate().map(|(i, r)| (r.0, i)).collect();
        let region_at = |s: ShellId| at.get(&t.shells.get(s)?.region).copied();
        let sides = |[a, b]: [ShellId; 2]| Some((region_at(a)?, region_at(b)?));
        let mut sets = Sets::new(ids.len());
        for &f in removed {
            if let Some((a, b)) = t.faces.get(f).and_then(|f| sides(f.sides)) {
                sets.join(a, b);
            }
        }
        // Each round reads the voids the last one joined.
        let mut again = voids == Voids::Joined;
        while again {
            let mut void = vec![false; ids.len()];
            for (i, &(_, solid)) in ids.iter().enumerate() {
                let root = sets.root(i);
                if !solid && let Some(slot) = void.get_mut(root) {
                    *slot = true;
                }
            }
            let is_void = |i: usize| void.get(i).copied().unwrap_or(false);
            again = false;
            for (_, f) in t.faces.iter().filter(|f| !removed.contains(&f.0)) {
                let Some((a, b)) = sides(f.sides) else {
                    continue;
                };
                let (a, b) = (sets.root(a), sets.root(b));
                if a != b && is_void(a) && is_void(b) {
                    sets.join(a, b);
                    again = true;
                }
            }
        }
        let (mut to, mut solid) = (BTreeMap::new(), BTreeMap::new());
        for (i, &(r, was)) in ids.iter().enumerate() {
            let Some(&(survivor, _)) = ids.get(sets.root(i)) else {
                continue;
            };
            to.insert(r, survivor);
            *solid.entry(survivor).or_insert(true) &= was;
        }
        Self { to, solid }
    }

    /// No region joined to another.
    fn none(t: &Tables) -> Self {
        Self {
            to: BTreeMap::new(),
            solid: t.regions.iter().map(|(r, x)| (r, x.solid)).collect(),
        }
    }

    fn survivor(&self, r: RegionId) -> RegionId {
        self.to.get(&r).copied().unwrap_or(r)
    }
}

/// A piece of a shell: one side of a face left, a wire edge or a lone vertex.
#[derive(Clone, Copy)]
enum Piece {
    Side(FaceId, FaceSide),
    Wire(EdgeId),
    Lone(VertexId),
}

/// What joins two pieces of one group of shells: a face (its two sides), an edge or a vertex.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Face(FaceId),
    Edge(EdgeId),
    Vertex(VertexId),
}

/// A shell to write: the old one it reuses (else a new one), its record and the face sides on
/// it.
type NewShell = (Option<ShellId>, ShellRecord, Vec<(FaceId, FaceSide)>);

/// What joins `piece` to the others of its group.
fn keys(t: &Tables, piece: Piece) -> Vec<Key> {
    let edge_keys = |e: EdgeId| {
        let ends = t.edges.get(e).map(|g| g.ends);
        core::iter::once(Key::Edge(e)).chain(ends.into_iter().flatten().map(Key::Vertex))
    };
    match piece {
        Piece::Side(f, _) => {
            let mut keys = vec![Key::Face(f)];
            if let Some(face) = t.faces.get(f) {
                for u in face.loops.iter().flat_map(|l| &l.uses) {
                    keys.extend(edge_keys(u.edge));
                }
            }
            keys
        }
        Piece::Wire(e) => edge_keys(e).collect(),
        Piece::Lone(v) => vec![Key::Vertex(v)],
    }
}

/// What the faces removed leave behind them.
#[derive(Default)]
struct Behind {
    /// The shells of each one's two sides, in regions that are one now.
    sides: Vec<[ShellId; 2]>,
    /// The edges that stay as wires, each with the shell of a removed face it bounded.
    wired: Vec<(EdgeId, ShellId)>,
}

/// The shells the pieces of the shells `read` are given, the wires `behind` left among them.
fn shells_of(
    t: &Tables,
    read: &BTreeSet<ShellId>,
    behind: &Behind,
    regions: &JoinedRegions,
) -> Result<Vec<NewShell>, OpenError> {
    let at: BTreeMap<ShellId, usize> = read.iter().enumerate().map(|(i, &s)| (s, i)).collect();
    let region_of = |s: ShellId| Some(regions.survivor(t.shells.get(s)?.region));
    let mut groups = Sets::new(read.len());
    for [a, b] in &behind.sides {
        if let (Some(&i), Some(&j)) = (at.get(a), at.get(b)) {
            groups.join(i, j);
        }
    }
    // Each piece, with the shell it was in, and whether it was on it (a new wire was not).
    let mut pieces: Vec<(Piece, ShellId, bool)> = Vec::new();
    for (f, face) in t.faces.iter() {
        let [a, b] = face.sides;
        if let (Some(&i), Some(&j)) = (at.get(&a), at.get(&b))
            && region_of(a) == region_of(b)
        {
            groups.join(i, j);
        }
        for side in FaceSide::BOTH {
            let shell = face.side(side);
            if at.contains_key(&shell) {
                pieces.push((Piece::Side(f, side), shell, true));
            }
        }
    }
    for &s in read {
        let rec = t.shells.get(s).ok_or_else(|| absent(s))?;
        pieces.extend(rec.wires.iter().map(|&e| (Piece::Wire(e), s, true)));
        pieces.extend(rec.lone_vertices.iter().map(|&v| (Piece::Lone(v), s, true)));
    }
    pieces.extend(
        behind
            .wired
            .iter()
            .map(|&(e, s)| (Piece::Wire(e), s, false)),
    );

    let mut links = Sets::new(pieces.len());
    let mut first: BTreeMap<(usize, Key), usize> = BTreeMap::new();
    for (i, &(piece, shell, _)) in pieces.iter().enumerate() {
        let group = groups.root(*at.get(&shell).ok_or_else(|| absent(shell))?);
        for key in keys(t, piece) {
            let j = *first.entry((group, key)).or_insert(i);
            links.join(i, j);
        }
    }

    // The pieces of each shell, by their lowest piece.
    let mut parts: BTreeMap<usize, Vec<(Piece, ShellId, bool)>> = BTreeMap::new();
    for (i, &piece) in pieces.iter().enumerate() {
        parts.entry(links.root(i)).or_default().push(piece);
    }
    let mut claimed: BTreeSet<ShellId> = BTreeSet::new();
    let mut out = Vec::new();
    for members in parts.into_values() {
        let Some(region) = members.first().and_then(|m| region_of(m.1)) else {
            continue;
        };
        let mut rec = ShellRecord::new(region);
        let mut sides = Vec::new();
        let mut olds: BTreeSet<ShellId> = BTreeSet::new();
        for (piece, shell, on) in members {
            if on {
                olds.insert(shell);
            }
            match piece {
                Piece::Wire(e) => rec.wires.push(e),
                Piece::Lone(v) => rec.lone_vertices.push(v),
                Piece::Side(f, side) => sides.push((f, side)),
            }
        }
        let reuse = olds.into_iter().find(|s| !claimed.contains(s));
        claimed.extend(reuse);
        out.push((reuse, rec, sides));
    }
    Ok(out)
}

impl Draft {
    /// Takes the faces `faces` out and leaves the gap open, as the [module](self) says. An edge
    /// of `keep` only they used stays, a wire. Every face left keeps its surface, loops, edges
    /// and pcurves. An id the draft does not hold is passed over.
    ///
    /// `changed` names shells the caller has given sides to or taken sides from in this edit:
    /// they are read again too. Shells that are neither those, nor on a removed face, nor in a
    /// region joined to another are left as they are.
    ///
    /// `voids` says what becomes of two voids that a face left parts.
    ///
    /// Returns the open edges, ascending: those that bounded a face removed and a face left.
    ///
    /// # Errors
    ///
    /// [`OpenError`].
    pub fn remove_faces(
        &mut self,
        faces: &BTreeSet<FaceId>,
        keep: &BTreeSet<EdgeId>,
        changed: &BTreeSet<ShellId>,
        voids: Voids,
    ) -> Result<Vec<EdgeId>, OpenError> {
        let regions = JoinedRegions::of(&self.t, faces, voids);
        let mut read = changed.clone();
        let mut behind = Behind::default();
        // Edges of the removed faces: open when a face left uses them, else a wire or gone.
        let mut edges: BTreeMap<EdgeId, ShellId> = BTreeMap::new();
        for &f in faces {
            let Some(face) = self.t.faces.get(f) else {
                continue;
            };
            read.extend(face.sides);
            behind.sides.push(face.sides);
            for u in face.loops.iter().flat_map(|l| &l.uses) {
                edges.entry(u.edge).or_insert(face.sides[0]);
            }
        }
        let (mut open, mut gone) = (Vec::new(), BTreeSet::new());
        for (&e, &shell) in &edges {
            let Some(adj) = self.t.adjacency.get(e) else {
                continue;
            };
            if adj.fins.iter().any(|fin| !faces.contains(&fin.face)) {
                open.push(e);
            } else if keep.contains(&e) {
                behind.wired.push((e, shell));
            } else {
                gone.insert(e);
            }
        }
        for &f in faces {
            self.remove_face(f);
        }
        // A vertex goes when every edge that ended at it goes.
        let mut ends: BTreeSet<VertexId> = BTreeSet::new();
        for &e in &gone {
            if let Some((geom, _)) = self.remove_edge(e) {
                ends.extend(geom.ends);
            }
        }
        if !ends.is_empty() {
            for (_, g) in self.t.edges.iter() {
                for v in g.ends {
                    ends.remove(&v);
                }
            }
        }
        for v in ends {
            self.remove_vertex(v);
        }
        let mut members: BTreeMap<RegionId, usize> = BTreeMap::new();
        for r in regions.to.values() {
            *members.entry(*r).or_default() += 1;
        }
        read.extend(
            self.t
                .shells
                .iter()
                .filter(|(_, s)| {
                    members
                        .get(&regions.survivor(s.region))
                        .is_some_and(|&n| n > 1)
                })
                .map(|(s, _)| s),
        );
        self.shells_again(&read, &behind, &regions)?;
        Ok(open)
    }

    /// Reads every shell again, the regions joined as `regions` says: for a draft whose edit
    /// removed the faces in its own way (steps 3 and 4 of [`Draft::remove_faces`]).
    ///
    /// # Errors
    ///
    /// [`OpenError`].
    pub fn reshell(&mut self, regions: &JoinedRegions) -> Result<(), OpenError> {
        let all = self.t.shells.iter().map(|(s, _)| s).collect();
        self.shells_again(&all, &Behind::default(), regions)
    }

    /// Splits each of `shells` into its connected pieces, a shell a piece; one with nothing on
    /// it goes, and its region with it where nothing else bounds that.
    ///
    /// # Errors
    ///
    /// [`OpenError`].
    pub fn split_shells(&mut self, shells: &BTreeSet<ShellId>) -> Result<(), OpenError> {
        let regions = JoinedRegions::none(&self.t);
        self.shells_again(shells, &Behind::default(), &regions)
    }

    /// Step 4 over the shells `read`, and the regions joined away removed.
    fn shells_again(
        &mut self,
        read: &BTreeSet<ShellId>,
        behind: &Behind,
        regions: &JoinedRegions,
    ) -> Result<(), OpenError> {
        let shells = shells_of(&self.t, read, behind, regions)?;
        let mut claimed: BTreeSet<ShellId> = BTreeSet::new();
        let mut sides: BTreeMap<(FaceId, usize), ShellId> = BTreeMap::new();
        for (reuse, rec, members) in shells {
            let shell = if let Some(s) = reuse {
                if self.t.shells.get(s) != Some(&rec) {
                    *self.shell_mut(s).ok_or_else(|| absent(s))? = rec;
                }
                s
            } else {
                self.add_shell(rec)?
            };
            claimed.insert(shell);
            sides.extend(members.into_iter().map(|(f, s)| ((f, s as usize), shell)));
        }
        for ((f, side), shell) in sides {
            let has = self.t.faces.get(f).and_then(|x| x.sides.get(side));
            if has != Some(&shell)
                && let Some(slot) = self.face_mut(f).and_then(|x| x.sides.get_mut(side))
            {
                *slot = shell;
            }
        }
        for &s in read.difference(&claimed) {
            self.remove_shell(s);
        }
        let bounded: BTreeSet<RegionId> = self.t.shells.iter().map(|(_, s)| s.region).collect();
        let was: Vec<(RegionId, bool)> = self.t.regions.iter().map(|(r, x)| (r, x.solid)).collect();
        for (r, solid) in was {
            if regions.survivor(r) != r || !(r == RegionId::OUTSIDE || bounded.contains(&r)) {
                self.remove_region(r);
            } else if let Some(&now) = regions.solid.get(&r)
                && now != solid
            {
                self.region_mut(r).ok_or_else(|| absent(r))?.solid = now;
            }
        }
        Ok(())
    }
}
