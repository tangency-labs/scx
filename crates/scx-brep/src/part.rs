// Written for solidcorex. Apache-2.0.
//! A body's lumps (its bounded solid regions): how they meet ([`Brep::region_contacts`]), the
//! body of some of them ([`Brep::part`]), and bodies apart from each other as one body
//! ([`compound`]).
//!
//! Ported from the pin's `solidcore-record` `brep/part.rs`. The pin renumbers a record into
//! its canonical order and returns where each item came from. Here ids are kept: a part is
//! an edit of the body, and its [`Changes`] name what was removed.
//!
//! Which spaces a part has is read from the topology alone, as the pin reads it from its
//! record's order. A face with no kept lump on either side goes, and the regions on its two
//! sides become one space.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::fmt;

use scx_num::error::ErrorKind;

use crate::changes::Changes;
use crate::document::Document;
use crate::error::TableFull;
use crate::finish::Unfinished;
use crate::id::{EdgeId, FaceId, RegionId, ShellId, VertexId};
use crate::record::{EdgeShape, FaceRecord, FaceSide, Fin, ShellRecord};
use crate::table::{Id, Table};
use crate::{Brep, Draft, IdMap};

/// The most two lumps of a body share, least first: a point, a curve, an area.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Contact {
    /// A vertex and no edge or face: they touch at a point.
    Vertex,
    /// An edge and no face: they touch along a curve.
    Edge,
    /// A face: they meet over an area.
    Face,
}

/// Two lumps that meet (the lower id first) and the most they share.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RegionContact {
    /// The two solid regions.
    pub regions: [RegionId; 2],
    /// The most they share.
    pub contact: Contact,
}

/// Why [`Brep::part`] or [`compound`] refused.
#[derive(Debug)]
#[non_exhaustive]
pub enum PartError {
    /// The region asked for is not a lump: it is not in the body, is a void, or is the
    /// outside.
    NotLump {
        /// The region.
        region: RegionId,
    },
    /// The removed region has a face on no space, nor on a removed lump that has one: kept
    /// lumps touch it face to face all round (material filling another lump's cavity), so
    /// removing it leaves a void the body does not have. The pin refuses
    /// this too ("a closed inner shell of material encloses a void").
    Uncontained {
        /// The region.
        region: RegionId,
    },
    /// An id table ran out.
    TableFull(TableFull),
    /// The edited body does not finish.
    Unfinished(Box<Unfinished>),
}

impl PartError {
    /// The kind: [`ErrorKind::Refused`] for a region that is not a lump,
    /// [`ErrorKind::Unsupported`] for one with no space around it, and the cause's own
    /// otherwise.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotLump { .. } => ErrorKind::Refused,
            Self::Uncontained { .. } => ErrorKind::Unsupported,
            Self::TableFull(e) => e.kind(),
            Self::Unfinished(e) => e.kind(),
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotLump { .. } => "part_not_lump",
            Self::Uncontained { .. } => "part_uncontained",
            Self::TableFull(_) => "part_table_full",
            Self::Unfinished(e) => e.name(),
        }
    }
}

impl fmt::Display for PartError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotLump { region } => write!(f, "part: region {region} is not a lump"),
            Self::Uncontained { region } => {
                write!(f, "part: no space lies around region {region}")
            }
            Self::TableFull(e) => write!(f, "part: {e}"),
            Self::Unfinished(e) => write!(f, "part: {e}"),
        }
    }
}

impl core::error::Error for PartError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::TableFull(e) => Some(e),
            Self::Unfinished(e) => Some(e.as_ref()),
            _ => None,
        }
    }
}

impl From<TableFull> for PartError {
    fn from(e: TableFull) -> Self {
        Self::TableFull(e)
    }
}

impl Brep {
    /// The lumps: the bounded solid regions, in id order.
    pub fn lumps(&self) -> impl Iterator<Item = RegionId> + '_ {
        self.regions()
            .filter(|r| r.is_solid() && !r.is_outside())
            .map(crate::view::Region::id)
    }

    /// How the lumps meet: each pair that shares a face, an edge or a vertex, with the most
    /// they share, sorted by pair. Pairs not listed are apart.
    ///
    /// A lump has a face when the face has it on a side, an edge when one of its faces uses
    /// the edge or one of its shells holds it as a wire, and a vertex at the ends of its
    /// edges and as a lone vertex of its shells. As in the pin, lumps also share an edge
    /// where each has a copy of it (the same curve over the same interval between vertices
    /// at the same points), and a vertex where each has one at the same point: a producer
    /// that keeps each solid's boundary closed on its own writes such copies.
    #[must_use]
    pub fn region_contacts(&self) -> Vec<RegionContact> {
        let lump = |s: ShellId| {
            let r = self.tables().shells.get(s)?.region;
            let rec = self.tables().regions.get(r)?;
            (rec.solid && r != RegionId::OUTSIDE).then_some(r)
        };
        let mut faces: Vec<Vec<RegionId>> = Vec::new();
        let mut on_edge: BTreeMap<EdgeId, Vec<RegionId>> = BTreeMap::new();
        let mut on_vertex: BTreeMap<VertexId, Vec<RegionId>> = BTreeMap::new();
        let mark = |owners: &mut Vec<RegionId>, r: RegionId| {
            if !owners.contains(&r) {
                owners.push(r);
            }
        };
        for (_, f) in self.tables().faces.iter() {
            let mut owners = Vec::new();
            for s in f.sides {
                if let Some(r) = lump(s) {
                    mark(&mut owners, r);
                }
            }
            for u in f.loops.iter().flat_map(|l| &l.uses) {
                for &r in &owners {
                    mark(on_edge.entry(u.edge).or_default(), r);
                }
            }
            faces.push(owners);
        }
        for (s, shell) in self.tables().shells.iter() {
            let Some(r) = lump(s) else { continue };
            for &e in &shell.wires {
                mark(on_edge.entry(e).or_default(), r);
            }
            for &v in &shell.lone_vertices {
                mark(on_vertex.entry(v).or_default(), r);
            }
        }
        for (&e, owners) in &on_edge {
            let Some(g) = self.tables().edges.get(e) else {
                continue;
            };
            for v in g.ends {
                let list = on_vertex.entry(v).or_default();
                for &r in owners {
                    mark(list, r);
                }
            }
        }
        // Copies: vertices at the same point, edges of the same shape between them.
        let bits = |v: VertexId| {
            self.tables()
                .vertices
                .get(v)
                .map(|x| [x.point.x, x.point.y, x.point.z].map(f64::to_bits))
        };
        let mut at_point: BTreeMap<[u64; 3], Vec<RegionId>> = BTreeMap::new();
        for (&v, owners) in &on_vertex {
            if let Some(p) = bits(v) {
                at_point.entry(p).or_default().extend(owners);
            }
        }
        let mut same_shape: BTreeMap<EdgeKey, Vec<(&EdgeShape, Vec<RegionId>)>> = BTreeMap::new();
        for (&e, owners) in &on_edge {
            let Some(g) = self.tables().edges.get(e) else {
                continue;
            };
            let interval = match &g.shape {
                EdgeShape::Curve { interval, .. } => {
                    Some([interval.min().to_bits(), interval.max().to_bits()])
                }
                EdgeShape::Collapsed => None,
            };
            let same = same_shape.entry((g.ends.map(bits), interval)).or_default();
            match same.iter_mut().find(|(shape, _)| **shape == g.shape) {
                Some((_, all)) => all.extend(owners),
                None => same.push((&g.shape, owners.clone())),
            }
        }
        let copies = |lists: Vec<Vec<RegionId>>| -> Vec<Vec<RegionId>> {
            lists
                .into_iter()
                .map(|mut l| {
                    l.sort_unstable();
                    l.dedup();
                    l
                })
                .collect()
        };
        let edge_copies = copies(
            same_shape
                .into_values()
                .flatten()
                .map(|(_, owners)| owners)
                .collect(),
        );
        let vertex_copies = copies(at_point.into_values().collect());
        let mut pairs: BTreeMap<[RegionId; 2], Contact> = BTreeMap::new();
        let lists: [(Vec<&Vec<RegionId>>, Contact); 5] = [
            (faces.iter().collect(), Contact::Face),
            (on_edge.values().collect(), Contact::Edge),
            (edge_copies.iter().collect(), Contact::Edge),
            (on_vertex.values().collect(), Contact::Vertex),
            (vertex_copies.iter().collect(), Contact::Vertex),
        ];
        for (owners, contact) in lists {
            for list in owners.into_iter().filter(|l| l.len() > 1) {
                for (i, &a) in list.iter().enumerate() {
                    for &b in list.iter().skip(i + 1) {
                        let most = pairs.entry([a.min(b), a.max(b)]).or_insert(contact);
                        *most = (*most).max(contact);
                    }
                }
            }
        }
        pairs
            .into_iter()
            .map(|(regions, contact)| RegionContact { regions, contact })
            .collect()
    }

    /// The body of the lumps `regions`: each with the voids inside it, and every lump inside
    /// one of those voids that is among `regions`. Everything else is removed, and the space
    /// it leaves joins every space it had a face on: a void with a wall on a removed lump is
    /// open to the space that lump leaves. Faces, edges and vertices keep their ids; the
    /// outside's shells and the kept voids' are made again around what is left, keeping a
    /// shell's id where it bounds the same faces as before. Wires and lone vertices in space
    /// are removed, as the pin keeps only its regions' shells.
    ///
    /// # Errors
    ///
    /// [`PartError::NotLump`] for a region that is not a lump, [`PartError::Uncontained`]
    /// where a removed lump leaves a space that joins none of the body's, and the edit's [`TableFull`] or
    /// [`Unfinished`].
    pub fn part(&self, regions: &[RegionId], doc: &Document) -> Result<(Self, Changes), PartError> {
        let kept: BTreeSet<RegionId> = regions.iter().copied().collect();
        for &r in &kept {
            if !self.tables().regions.get(r).is_some_and(|x| x.solid) || r == RegionId::OUTSIDE {
                return Err(PartError::NotLump { region: r });
            }
        }
        // The region each old region's cell belongs to in the part.
        let fate = Nesting::of(self).fates(self, &kept)?;
        let new_region = |s: ShellId| {
            let r = self.tables().shells.get(s).map(|x| x.region)?;
            fate.get(&r).copied()
        };
        let mut d = self.edit();
        // Faces with kept material on a side stay; the rest go.
        let mut space_sides: Vec<(FaceId, FaceSide, RegionId)> = Vec::new();
        let mut gone: BTreeSet<FaceId> = BTreeSet::new();
        for (f, rec) in self.tables().faces.iter() {
            let sides = rec.sides.map(new_region);
            let material = |n: Option<RegionId>| n.is_some_and(|n| kept.contains(&n));
            if !sides.iter().any(|&n| material(n)) {
                d.remove_face(f);
                gone.insert(f);
                continue;
            }
            for (side, n) in [FaceSide::Front, FaceSide::Back].into_iter().zip(sides) {
                match n {
                    Some(n) if !kept.contains(&n) => space_sides.push((f, side, n)),
                    _ => {}
                }
            }
        }
        // The space sides joined across their edges into shells, one region each.
        let mut sets = UnionFind::new(space_sides.len());
        let mut at_edge: BTreeMap<(EdgeId, RegionId), usize> = BTreeMap::new();
        for (i, &(f, _, n)) in space_sides.iter().enumerate() {
            let Some(rec) = self.tables().faces.get(f) else {
                continue;
            };
            for u in rec.loops.iter().flat_map(|l| &l.uses) {
                match at_edge.get(&(u.edge, n)) {
                    Some(&j) => sets.union(i, j),
                    None => {
                        at_edge.insert((u.edge, n), i);
                    }
                }
            }
        }
        let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for i in 0..space_sides.len() {
            groups.entry(sets.find(i)).or_default().push(i);
        }
        // Each group's shell: the old one where it is the group's alone and whole, else a new
        // one. Every other shell of a space or removed region goes.
        let old_side = |f: FaceId, side: FaceSide| self.tables().faces.get(f).map(|r| r.side(side));
        let mut sides_of: BTreeMap<ShellId, usize> = BTreeMap::new();
        for (_, rec) in self.tables().faces.iter() {
            for s in rec.sides {
                *sides_of.entry(s).or_default() += 1;
            }
        }
        let mut reused: BTreeSet<ShellId> = BTreeSet::new();
        for members in groups.values() {
            let Some(&(_, _, n)) = members.first().and_then(|&i| space_sides.get(i)) else {
                continue;
            };
            let olds: BTreeSet<Option<ShellId>> = members
                .iter()
                .filter_map(|&i| space_sides.get(i))
                .map(|&(f, side, _)| old_side(f, side))
                .collect();
            let whole = match olds.iter().next() {
                Some(&Some(s)) if olds.len() == 1 => {
                    let same_region = self.tables().shells.get(s).is_some_and(|x| x.region == n);
                    (same_region && sides_of.get(&s) == Some(&members.len())).then_some(s)
                }
                _ => None,
            };
            let shell = match whole {
                Some(s) => {
                    if let Some(rec) = d.shell_mut(s) {
                        rec.wires.clear();
                        rec.lone_vertices.clear();
                    }
                    s
                }
                None => d.add_shell(ShellRecord::new(n))?,
            };
            reused.insert(shell);
            if whole.is_none() {
                for &i in members {
                    let Some(&(f, side, _)) = space_sides.get(i) else {
                        continue;
                    };
                    if let Some(rec) = d.face_mut(f) {
                        let slot = match side {
                            FaceSide::Front => 0,
                            FaceSide::Back => 1,
                        };
                        if let Some(x) = rec.sides.get_mut(slot) {
                            *x = shell;
                        }
                    }
                }
            }
        }
        for (s, rec) in self.tables().shells.iter() {
            if !kept.contains(&rec.region) && !reused.contains(&s) {
                d.remove_shell(s);
            }
        }
        for (r, _) in self.tables().regions.iter() {
            if fate.get(&r) != Some(&r) {
                d.remove_region(r);
            }
        }
        let closed = self.close_parted_slits(&mut d, &gone);
        // Edges and vertices nothing left uses.
        let mut used_edges: BTreeSet<EdgeId> = BTreeSet::new();
        let mut used_vertices: BTreeSet<VertexId> = BTreeSet::new();
        for (s, rec) in self.tables().shells.iter() {
            if kept.contains(&rec.region) && d.shell(s).is_some() {
                used_edges.extend(rec.wires.iter().copied());
                used_vertices.extend(rec.lone_vertices.iter().copied());
            }
        }
        for (f, rec) in self.tables().faces.iter() {
            if d.face(f).is_some() {
                used_edges.extend(rec.loops.iter().flat_map(|l| &l.uses).map(|u| u.edge));
            }
        }
        for e in &closed {
            used_edges.remove(e);
        }
        for (e, g) in self.tables().edges.iter() {
            if used_edges.contains(&e) {
                used_vertices.extend(g.ends);
            } else {
                d.remove_edge(e);
            }
        }
        for (v, _) in self.tables().vertices.iter() {
            if !used_vertices.contains(&v) {
                d.remove_vertex(v);
            }
        }
        d.finish(doc).map_err(PartError::Unfinished)
    }

    /// Two parts of this body ([`Brep::part`]) that are worked on apart and joined again, each
    /// feature the body left out ([`Brep::removed`]) on one of them alone. A part carries the whole
    /// list, and a join adds its operands' lists, so each would come back twice. A feature stays
    /// with the part that still names its contact ([`Brep::removed_on`]), so a later union that
    /// fills the contact can tell, and with the first where the second names none, or both do.
    /// Where only the second names any, it takes the whole list. Each part's list keeps the order
    /// of the body's.
    ///
    /// Both parts must still carry this body's list, whole and in its order, as [`Brep::part`]
    /// makes them: a feature is told by its place in the list. A part that was worked on since,
    /// or whose list was shortened, is not to be given.
    ///
    /// `pay` is asked for each piece of work before it is done, and its error ends the call:
    /// each part's contacts, read once; the list; and for each part whose list is shortened its
    /// contacts, their edges and the body's slots, which the edit walks. Nothing is asked where the
    /// body left nothing out. An edit that does not finish ([`Unfinished`]) is told as `unfinished`
    /// says.
    ///
    /// # Errors
    ///
    /// Those of `pay` and `unfinished`.
    pub fn removed_once<E>(
        &self,
        parts: [Self; 2],
        doc: &Document,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
        unfinished: impl Fn(Box<Unfinished>) -> E,
    ) -> Result<[Self; 2], E> {
        let count = self.removed().len();
        if count == 0 {
            return Ok(parts);
        }
        debug_assert!(
            parts.iter().all(|p| p.removed().len() == count),
            "a part's list is the body's"
        );
        let mut named = [vec![false; count], vec![false; count]];
        for (part, named) in parts.iter().zip(&mut named) {
            let along = part.tables().along();
            pay(along.len())?;
            for x in along {
                if let Some(n) = named.get_mut(x.feature) {
                    *n = true;
                }
            }
        }
        pay(count)?;
        let [on_first, on_second] = &named;
        let whole = !on_first.contains(&true) && on_second.contains(&true);
        let second: Vec<bool> = (on_first.iter().zip(on_second))
            .map(|(&a, &b)| whole || (b && !a))
            .collect();
        let mut kept = |part: Self, seconds: bool| {
            let keep = |i: usize| second.get(i).is_some_and(|&s| s == seconds);
            if second.iter().all(|&s| s == seconds) {
                return Ok(part);
            }
            let along = part.tables().along();
            pay(count + along.len())?;
            pay(along.iter().map(|x| x.edges.len()).sum())?;
            pay(part.region_slots()
                + part.shell_slots()
                + part.face_slots()
                + part.edge_slots()
                + part.vertex_slots())?;
            let mut d = part.edit();
            d.retain_removed(keep);
            d.finish(doc).map(|(b, _)| b).map_err(&unfinished)
        };
        let [a, b] = parts;
        Ok([kept(a, false)?, kept(b, true)?])
    }
}

impl Brep {
    /// Takes out of the kept faces the slits that only a removed lump's faces parted (row
    /// `PF3770`). Where two lumps touch along a line (an edge of four fins, PF3404), a face of
    /// one that runs on across the line uses the edge twice, out and back on one pcurve, and
    /// the other lump's fins part the two uses. With that lump removed the edge bounds
    /// nothing: the face lies on both sides of it, a slit no valid solid holds, and the part
    /// itself has no edge there (a cylinder lying along a slab, parted from it, is a
    /// cylinder). So an edge whose every fin left is one kept face's, used twice in opposite
    /// senses with pcurves naming one place of the surface (under half its wrap apart along
    /// both directions, not a seam's period), and which had a fin on a removed face, goes:
    /// its uses are taken out where the run between them runs out and back (a spur, or
    /// nothing), as [`Draft::take_out_slits`] takes them (`crate::slit`). A slit across a
    /// face's loop from one side to another comes out where the runs' areas say which is the
    /// outer, and is left as it is otherwise, for the check to name. Returns the edges taken
    /// out; they and their ends then go with the other unused entities.
    fn close_parted_slits(&self, d: &mut Draft, gone: &BTreeSet<FaceId>) -> BTreeSet<EdgeId> {
        let mut closed = BTreeSet::new();
        // Only edges a removed face used can have been parted: walk those faces alone. Such
        // an edge has a removed fin and two kept ones, so an edge of two fins is never one.
        let three = |e: EdgeId| {
            self.tables()
                .adjacency
                .get(e)
                .is_some_and(|a| a.fins.len() >= 3)
        };
        let mut parted: BTreeSet<EdgeId> = BTreeSet::new();
        for &f in gone {
            if let Some(rec) = self.tables().faces.get(f) {
                let uses = rec.loops.iter().flat_map(|l| &l.uses);
                parted.extend(uses.map(|u| u.edge).filter(|&e| three(e)));
            }
        }
        let mut by_face: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
        for e in parted {
            let Some(adj) = self.tables().adjacency.get(e) else {
                continue;
            };
            let mut left = adj
                .fins
                .iter()
                .map(|x| x.face)
                .filter(|x| !gone.contains(x));
            if let (Some(a), Some(b), None) = (left.next(), left.next(), left.next())
                && a == b
                && crate::slit::slit_in(self.tables(), a, e)
            {
                by_face.entry(a).or_default().insert(e);
            }
        }
        for (f, slits) in by_face {
            let Some(rec) = self.tables().faces.get(f) else {
                continue;
            };
            // Every slit of the face comes out whole, or none does: an edge no out-and-back
            // run parts must not go while the face still uses it.
            let held = crate::slit::Held {
                t: self.tables(),
                zone: self.resolution().zone(),
            };
            let Some(loops) = crate::slit::without(rec, &slits, &held) else {
                continue;
            };
            if let Some(face) = d.face_mut(f) {
                face.loops = loops;
                closed.extend(slits);
            }
        }
        closed
    }
}

/// An edge's ends' points and interval, as bits.
type EdgeKey = ([Option<[u64; 3]>; 2], Option<[u64; 2]>);

/// Where each region lies: its depth in faces from the outside, and its neighbours.
struct Nesting {
    depth: BTreeMap<RegionId, usize>,
    next: BTreeMap<RegionId, BTreeSet<RegionId>>,
}

impl Nesting {
    fn of(b: &Brep) -> Self {
        let mut next: BTreeMap<RegionId, BTreeSet<RegionId>> = BTreeMap::new();
        let region = |s: ShellId| b.tables().shells.get(s).map(|x| x.region);
        for (_, f) in b.tables().faces.iter() {
            if let [Some(a), Some(c)] = f.sides.map(region)
                && a != c
            {
                next.entry(a).or_default().insert(c);
                next.entry(c).or_default().insert(a);
            }
        }
        let mut depth = BTreeMap::from([(RegionId::OUTSIDE, 0)]);
        let mut queue = VecDeque::from([RegionId::OUTSIDE]);
        while let Some(r) = queue.pop_front() {
            let d = depth.get(&r).copied().unwrap_or(0);
            for &n in next.get(&r).into_iter().flatten() {
                if let std::collections::btree_map::Entry::Vacant(slot) = depth.entry(n) {
                    slot.insert(d + 1);
                    queue.push_back(n);
                }
            }
        }
        Self { depth, next }
    }

    /// The region of the part each region's cell belongs to. A kept lump is its own. Every
    /// other region is space in the part, and two of them that share a face are one space,
    /// for that face goes (no kept material lies on it): a void any of whose walls goes with
    /// a removed lump is one with the space the lump leaves, though its other walls stay
    /// (PF8275). Each such space is named by the outside where it reaches it, else by its void
    /// nearest the outside, the least id first.
    fn fates(
        &self,
        b: &Brep,
        kept: &BTreeSet<RegionId>,
    ) -> Result<BTreeMap<RegionId, RegionId>, PartError> {
        let mut fate: BTreeMap<RegionId, RegionId> = kept.iter().map(|&r| (r, r)).collect();
        let mut spaces: Vec<(usize, RegionId)> = b
            .tables()
            .regions
            .iter()
            .filter(|(r, x)| !x.solid || *r == RegionId::OUTSIDE)
            .map(|(r, _)| (self.depth.get(&r).copied().unwrap_or(usize::MAX), r))
            .collect();
        spaces.sort_unstable();
        for (_, space) in spaces {
            if fate.contains_key(&space) {
                continue;
            }
            fate.insert(space, space);
            let mut open = vec![space];
            while let Some(r) = open.pop() {
                for &n in self.next.get(&r).into_iter().flatten() {
                    if let std::collections::btree_map::Entry::Vacant(slot) = fate.entry(n) {
                        slot.insert(space);
                        open.push(n);
                    }
                }
            }
        }
        match b
            .tables()
            .regions
            .iter()
            .find(|(r, _)| !fate.contains_key(r))
        {
            Some((region, _)) => Err(PartError::Uncontained { region }),
            None => Ok(fate),
        }
    }
}

/// Disjoint sets over `0..n`.
struct UnionFind(Vec<usize>);

impl UnionFind {
    fn new(n: usize) -> Self {
        Self((0..n).collect())
    }

    fn find(&mut self, i: usize) -> usize {
        scx_base::union_find::root(&mut self.0, i)
    }

    fn union(&mut self, a: usize, b: usize) {
        scx_base::union_find::join(&mut self.0, a, b);
    }
}

/// Bodies apart from each other as one body: every region, shell, face, edge and vertex of
/// each, the outsides made one. The first body keeps its ids; each body's [`IdMap`] says
/// where its entities went. Each body's removed features ([`Brep::removed`]) and notes
/// ([`Brep::noted`]) are the compound's, in body order. The caller vouches that the bodies are
/// apart: nothing here looks at their geometry.
///
/// # Errors
///
/// [`TableFull`] when an id table runs out, and [`Unfinished`] when the joined body does not
/// finish.
pub fn compound(bodies: &[&Brep], doc: &Document) -> Result<(Brep, Vec<IdMap>), PartError> {
    let mut d = bodies.first().map_or_else(Draft::new, |b| b.edit());
    let mut maps = Vec::with_capacity(bodies.len());
    for (k, b) in bodies.iter().enumerate() {
        maps.push(if k == 0 {
            IdMap {
                regions: same(&b.tables().regions),
                shells: same(&b.tables().shells),
                faces: same(&b.tables().faces),
                edges: same(&b.tables().edges),
                vertices: same(&b.tables().vertices),
            }
        } else {
            // each body's removed features and notes are the compound's too (PF3476)
            d.carry(b);
            append(&mut d, b)?
        });
    }
    let (body, _) = d.finish(doc).map_err(PartError::Unfinished)?;
    Ok((body, maps))
}

/// Each live slot of `table` mapped to itself.
fn same<I: Id, T>(table: &Table<I, T>) -> Vec<Option<u32>> {
    let mut map = vec![None; table.slots()];
    for (id, _) in table.iter() {
        if let Some(slot) = map.get_mut(id.slot()) {
            *slot = u32::try_from(id.slot()).ok();
        }
    }
    map
}

/// Writes `new` at `old`'s slot of `map`.
fn put<I: Id>(map: &mut [Option<u32>], old: I, new: I) {
    if let Some(slot) = map.get_mut(old.slot()) {
        *slot = u32::try_from(new.slot()).ok();
    }
}

impl Draft {
    /// Adds every entity of `b`, its outside's shells bounding the draft's outside, and says where
    /// each went: a part made on its own put into an edit. What `b` left out or notes is not
    /// carried ([`Draft::carry`]). The caller vouches that `b` lies apart from what the draft
    /// holds.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when an id table runs out.
    pub fn append(&mut self, b: &Brep) -> Result<IdMap, TableFull> {
        append(self, b)
    }
}

/// Adds every entity of `b` to `d`, its outside's shells bounding `d`'s outside, and where
/// each went. Each edge's fins keep `b`'s radial order.
fn append(d: &mut Draft, b: &Brep) -> Result<IdMap, TableFull> {
    let mut map = IdMap {
        regions: vec![None; b.tables().regions.slots()],
        shells: vec![None; b.tables().shells.slots()],
        faces: vec![None; b.tables().faces.slots()],
        edges: vec![None; b.tables().edges.slots()],
        vertices: vec![None; b.tables().vertices.slots()],
    };
    for (r, rec) in b.tables().regions.iter() {
        let new = if r == RegionId::OUTSIDE {
            RegionId::OUTSIDE
        } else {
            d.add_region(rec.solid)?
        };
        put(&mut map.regions, r, new);
    }
    for (v, rec) in b.tables().vertices.iter() {
        let new = d.add_vertex(rec.clone())?;
        put(&mut map.vertices, v, new);
    }
    // Every id below is one `b` holds, so each look-up finds it.
    let vertex = |m: &IdMap, v: VertexId| m.vertex(v).unwrap_or(v);
    let edge = |m: &IdMap, e: EdgeId| m.edge(e).unwrap_or(e);
    for (e, g) in b.tables().edges.iter() {
        let mut g = g.clone();
        g.ends = g.ends.map(|v| vertex(&map, v));
        let new = d.add_edge(g)?;
        put(&mut map.edges, e, new);
    }
    for (s, rec) in b.tables().shells.iter() {
        let mut rec = rec.clone();
        rec.region = map.region(rec.region).unwrap_or(rec.region);
        rec.wires.iter_mut().for_each(|e| *e = edge(&map, *e));
        rec.lone_vertices
            .iter_mut()
            .for_each(|v| *v = vertex(&map, *v));
        let new = d.add_shell(rec)?;
        put(&mut map.shells, s, new);
    }
    for (f, rec) in b.tables().faces.iter() {
        let mut rec = FaceRecord::clone(rec);
        rec.sides = rec.sides.map(|s| map.shell(s).unwrap_or(s));
        for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
            u.edge = edge(&map, u.edge);
        }
        let new = d.add_face(rec)?;
        put(&mut map.faces, f, new);
    }
    for (e, adj) in b.tables().adjacency.iter() {
        if adj.fins.len() <= 2 {
            continue;
        }
        let fins: Vec<Fin> = adj
            .fins
            .iter()
            .map(|fin| Fin::new(map.face(fin.face).unwrap_or(fin.face), fin.sense))
            .collect();
        if let Some(new) = d.adjacency_mut(edge(&map, e)) {
            new.fins = fins;
        }
    }
    Ok(map)
}

impl crate::Located for PartError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Unfinished(c0) => c0.loci(),
            Self::NotLump { .. } | Self::Uncontained { .. } | Self::TableFull(..) => Vec::new(),
        }
    }
}
