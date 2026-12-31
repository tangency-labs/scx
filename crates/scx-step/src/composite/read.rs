// Written for solidcorex. Apache-2.0.
//! The read of the tables: first every table's chain, then what its entries are.

mod instruction;
#[cfg(test)]
mod tests;

pub use instruction::{Document, DocumentLink, Instruction, InstructionLocation, Located};

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_p21::P21Error;
use scx_p21::error::EntityCause;
use scx_p21::exchange::Exchange;
use scx_p21::part42::geom::{P3, Surface};

use super::graph::{
    Categories, Graph, Property, Role, Usage, any_composite, definition, items, plain, product_of,
    representation, role, text,
};
use super::orientation::{self, Guides, Orientation, item_name};
use super::parts::{Border, border};
use super::shape::{Consumed, Geometry, Links, Unsaid, normalised};
use super::unit::{NoValue, Stated, angle, length, one_of, ratio};
use super::{
    BaseSurface, Composites, Fault, LaminateTable, MAX_LINKS, Material, Ply, PlyKind, Sequence,
    Shape, ShapeKind, TableFault, TableKind, UnreadKind,
};
use crate::ReadOptions;
use crate::material::{self, Target};

/// The composite data `ex` has: every table that can be followed with its plies, what cannot
/// be followed, and what is not read ([`Composites`]). `opts` gives the units of a context that
/// names none, as for [`read`](crate::read); without them the geometry in such a context is
/// [`Composites::unread`].
///
/// A file with neither tables nor instructions costs one walk of its instances.
#[must_use]
pub fn read(ex: &Exchange, opts: &ReadOptions) -> Composites {
    if !any_composite(ex, true) {
        return Composites::default();
    }
    let graph = Graph::new(ex);
    let normal = normalised(ex);
    let border = border(ex, &graph, opts.assume_units);
    let mut r = Reading::new(ex, &graph, &normal, border, opts, false);
    r.stated = stated_materials(ex);
    r.walk();
    r.finish()
}

/// What of the file's records (entity ids) [`read`] takes, or names as not read: the tables it
/// follows, their sequences and layers, what gives each its thickness, share, angle, basis and
/// shape, and the relationships between them. It is the same walk with no geometry read. What
/// stands beside these in a representation and is of no use to it is not among them, nor is a
/// table it only lists, nor what a limit leaves out, and of a table that is a fault only the
/// table is.
pub(super) fn taken(ex: &Exchange, graph: &Graph<'_>, border: Border) -> BTreeSet<u64> {
    let (normal, opts) = (Exchange::default(), ReadOptions::default());
    let mut r = Reading::new(ex, graph, &normal, border, &opts, true);
    r.walk();
    r.taken()
}

/// The values [`read`] gives, by the same walk: the thickness, the share and the angles of each
/// ply, and the lengths and angles of the shapes. What it looks at and does not give, for its name
/// or because another disagrees, is not among them.
pub(super) fn values(ex: &Exchange, graph: &Graph<'_>, border: Border) -> BTreeSet<Consumed> {
    let (normal, opts) = (Exchange::default(), ReadOptions::default());
    let mut r = Reading::new(ex, graph, &normal, border, &opts, true);
    r.walk();
    r.unread.consumed
}

/// The parts table `#id` may describe, once each: the definitions made from it, else the other
/// plain one of its formation where there is only one.
pub(super) fn parts_of(ex: &Exchange, graph: &Graph<'_>, id: u64) -> Vec<u64> {
    let mut seen = BTreeSet::new();
    let made = graph.made_into.get(&id).into_iter().flatten().copied();
    let made: Vec<u64> = made
        .filter(|d| ex.get(*d).and_then(role) == Some(Role::Plain) && seen.insert(*d))
        .collect();
    if !made.is_empty() {
        return made;
    }
    let formation = ex.get(id).and_then(|e| definition(e).get(2)?.as_ref_id());
    match formation.and_then(|f| graph.of_formation.get(&f)) {
        Some(of) if of.len() == 1 => of.clone(),
        _ => Vec::new(),
    }
}

/// The material each definition states as a property of its own.
fn stated_materials(ex: &Exchange) -> BTreeMap<u64, material::Stated> {
    material::read(ex)
        .into_iter()
        .filter_map(|s| match s.target {
            Target::Definition(d) => Some((d, s)),
            Target::Items { .. } => None,
        })
        .collect()
}

/// Every occurrence whose description is that of a thickness table, by the definition it leads
/// on from and that description: a zone is not charged for the others' occurrences.
fn zoned<'a>(ex: &'a Exchange, graph: &Graph<'a>) -> BTreeMap<(u64, &'a str), Vec<Usage<'a>>> {
    let zones: BTreeSet<&str> = graph
        .tables
        .iter()
        .filter(|t| t.1 == Role::Table(TableKind::Thickness))
        .filter_map(|t| Some(text(definition(ex.get(t.0)?), 1)))
        .filter(|z| !z.is_empty())
        .collect();
    let mut out: BTreeMap<(u64, &str), Vec<Usage<'_>>> = BTreeMap::new();
    for (&from, used) in &graph.below {
        for u in used.iter().filter(|u| zones.contains(u.description)) {
            out.entry((from, u.description)).or_default().push(*u);
        }
    }
    out
}

/// One layer as the chain gives it: its sequence, and the definitions in it.
struct Layer {
    sequence: Option<u64>,
    entries: Vec<u64>,
}

/// The names of a thickness and of a share, as [`plain`] writes them. The practice gives none;
/// these are its own words for them.
const THICKNESS: [&str; 4] = [
    "thickness",
    "ply thickness",
    "core thickness",
    "total thickness",
];
const SHARE: [&str; 2] = ["percentage", "percent"];

/// A measure: where the file states it, the names of the item, its representation and its
/// property, and its value.
type Measured = (Consumed, [String; 3], Result<f64, NoValue>);

struct Reading<'a> {
    ex: &'a Exchange,
    graph: &'a Graph<'a>,
    geometry: Geometry<'a>,
    /// The occurrences that carry the description of a zone, by where they lead on from.
    zoned: BTreeMap<(u64, &'a str), Vec<Usage<'a>>>,
    /// What the tables' chains, what plies share and what their shapes list may still take.
    links: Links,
    steps: Links,
    items: Links,
    /// The plies (indices) that state a thickness which is none.
    rejected: BTreeSet<usize>,
    guides: Guides,
    out: Composites,
    unread: Unsaid,
    /// The index of each definition, basis and material read.
    plies: BTreeMap<u64, usize>,
    rosettes: BTreeMap<u64, Option<usize>>,
    materials: BTreeMap<u64, usize>,
    stated: BTreeMap<u64, material::Stated>,
    /// Which representations are the parts', and those of layers whose bodies are not met yet.
    border: Border,
    /// The representations a property gives.
    attached: BTreeSet<u64>,
}

impl<'a> Reading<'a> {
    fn new(
        ex: &'a Exchange,
        graph: &'a Graph<'a>,
        normal: &'a Exchange,
        border: Border,
        opts: &'a ReadOptions,
        dry: bool,
    ) -> Self {
        Self {
            ex,
            graph,
            border,
            geometry: if dry {
                Geometry::dry(ex, normal, opts)
            } else {
                Geometry::new(ex, normal, opts)
            },
            zoned: zoned(ex, graph),
            links: Links(MAX_LINKS),
            steps: Links(MAX_LINKS),
            items: Links(MAX_LINKS),
            rejected: BTreeSet::new(),
            guides: Guides::new(),
            out: Composites::default(),
            unread: Unsaid::new(dry),
            plies: BTreeMap::new(),
            rosettes: BTreeMap::new(),
            materials: BTreeMap::new(),
            stated: BTreeMap::new(),
            attached: graph
                .properties
                .values()
                .flatten()
                .map(|p| p.representation)
                .collect(),
        }
    }

    /// Reads every table that can be followed, with its layers and their pieces.
    fn walk(&mut self) {
        // Every zone's chain first: its occurrences join plies, which would otherwise look like
        // the pieces of one another.
        let mut chained = BTreeSet::new();
        let mut chains = Vec::new();
        let dry = self.geometry.dry;
        let graph = self.graph;
        for &(id, role) in &graph.tables {
            match role {
                Role::Table(kind) => match self.chain(id, kind, &mut chained) {
                    Ok(chain) => chains.push((id, kind, chain)),
                    Err(why) => self.out.faults.push(TableFault { table: id, why }),
                },
                // Its records are the import's to name.
                _ if dry => {}
                Role::OldTable(name) => self.unread.say(id, UnreadKind::OldTable(name)),
                _ => self.unread.say(id, UnreadKind::Smeared),
            }
        }
        for (id, kind, chain) in chains {
            self.table(id, kind, chain);
        }
        self.pieces(&chained);
        self.instructions();
    }

    /// What the walk took or said, with the tables and the shapes [`finish`](Self::finish) says.
    fn taken(self) -> BTreeSet<u64> {
        let mut taken = self.unread.taken.unwrap_or_default();
        taken.extend(self.border.bodies);
        taken.extend(self.graph.followed());
        taken
    }

    /// Takes the relationships that say `made` is made from `from`.
    fn takes_make(&mut self, made: u64, from: u64) {
        for id in self.graph.makes(made, from) {
            self.unread.takes(id);
        }
    }

    fn role(&self, id: u64) -> Option<Role> {
        self.ex.get(id).and_then(role)
    }

    /// The layers of table `#id`, and into `chained` the occurrences that join a zone's plies.
    fn chain(
        &mut self,
        id: u64,
        kind: TableKind,
        chained: &mut BTreeSet<u64>,
    ) -> Result<Vec<Layer>, Fault> {
        match kind {
            TableKind::Ply | TableKind::CompositeAssembly => self.sequences(id),
            TableKind::Thickness => self.zone(id, chained),
            TableKind::Percentage => {
                let mut entries = Vec::new();
                for u in self.graph.used_by(id) {
                    if !self.links.one() {
                        return Err(Fault::TooMany);
                    }
                    let child = u.child.filter(|c| self.role(*c).is_some());
                    entries.push(child.ok_or(Fault::Missing {
                        occurrence: u.entity,
                    })?);
                }
                Ok(if entries.is_empty() {
                    Vec::new()
                } else {
                    vec![Layer {
                        sequence: None,
                        entries,
                    }]
                })
            }
        }
    }

    /// The chain of sequences below table `#id`.
    fn sequences(&mut self, id: u64) -> Result<Vec<Layer>, Fault> {
        let mut layers: Vec<Layer> = Vec::new();
        let mut seen = BTreeSet::new();
        let mut at = id;
        loop {
            let mut next: Option<(u64, u64)> = None;
            let mut entries = Vec::new();
            for u in self.graph.used_by(at) {
                if !self.links.one() {
                    return Err(Fault::TooMany);
                }
                let child = u.child.filter(|c| self.role(*c).is_some());
                let child = child.ok_or(Fault::Missing {
                    occurrence: u.entity,
                })?;
                match self.role(child) {
                    Some(Role::Sequence) if next.is_none_or(|(_, n)| n == child) => {
                        next = Some((u.entity, child));
                    }
                    Some(Role::Sequence) => return Err(Fault::Branches { at }),
                    _ if at == id => {
                        return Err(Fault::NoSequence {
                            occurrence: u.entity,
                        });
                    }
                    _ => entries.push(child),
                }
            }
            if at != id {
                layers.push(Layer {
                    sequence: Some(at),
                    entries,
                });
            }
            let Some((occurrence, sequence)) = next else {
                return Ok(layers);
            };
            if !seen.insert(sequence) {
                return Err(Fault::Loops { occurrence });
            }
            at = sequence;
        }
    }

    /// The chain of plies below zone `#id`. Where an occurrence from the table carries the
    /// table's own description, so does every one of its chain (the practice's figure 9).
    fn zone(&mut self, id: u64, chained: &mut BTreeSet<u64>) -> Result<Vec<Layer>, Fault> {
        let zone = self.ex.get(id).map_or("", |e| text(definition(e), 1));
        let graph = self.graph;
        let marked = self.zoned.contains_key(&(id, zone));
        let mut layers = Vec::new();
        let mut seen = BTreeSet::new();
        // Of a chain that is a fault none is taken from the plies' pieces.
        let mut joins = Vec::new();
        let mut at = id;
        loop {
            let mut next = None;
            let used = if marked {
                self.zoned.get(&(at, zone)).map_or(&[][..], Vec::as_slice)
            } else {
                graph.used_by(at)
            };
            for u in used {
                if !self.links.one() {
                    return Err(Fault::TooMany);
                }
                if next.is_some_and(|(_, n)| n != u.child) {
                    return Err(Fault::Branches { at });
                }
                joins.push(u.entity);
                next = Some((u.entity, u.child));
            }
            let Some((occurrence, ply)) = next else {
                chained.extend(joins);
                return Ok(layers);
            };
            let ply = ply.filter(|p| self.role(*p).is_some());
            let ply = ply.ok_or(Fault::Missing { occurrence })?;
            if !seen.insert(ply) {
                return Err(Fault::Loops { occurrence });
            }
            layers.push(Layer {
                sequence: None,
                entries: vec![ply],
            });
            at = ply;
        }
    }

    fn table(&mut self, id: u64, kind: TableKind, chain: Vec<Layer>) {
        let sequences = chain
            .into_iter()
            .map(|l| Sequence {
                entity: l.sequence,
                name: l.sequence.map_or_default(|s| {
                    self.unread.takes(s);
                    let e = self.ex.get(s);
                    let name = e.map_or("", |e| text(definition(e), 0));
                    self.geometry.copied(s, name)
                }),
                entries: l
                    .entries
                    .into_iter()
                    .map(|d| self.ply(d, kind == TableKind::Percentage))
                    .collect(),
            })
            .collect();
        let graph = self.graph;
        let mut rosettes: Vec<usize> = graph
            .properties_of(id)
            .iter()
            .filter_map(|p| self.rosette(p.representation))
            .collect();
        rosettes.sort_unstable();
        rosettes.dedup();
        let thickness = match kind {
            TableKind::Percentage => self.thickness(id).and_then(Result::ok),
            _ => None,
        };
        let mut shapes = self.shapes(id);
        let base_surface = self.base_surface(id, &mut shapes);
        let own = self.ex.get(id).map_or_default(definition);
        let parts = parts_of(self.ex, graph, id);
        for &part in &parts {
            self.takes_make(part, id);
        }
        let part = match parts[..] {
            [only] => Some(only),
            [] => None,
            _ => {
                self.unread.say(id, UnreadKind::Part);
                None
            }
        };
        self.out.tables.push(LaminateTable {
            entity: id,
            part,
            kind,
            name: text(own, 0).to_owned(),
            description: text(own, 1).to_owned(),
            sequences,
            thickness,
            base_surface,
            shapes,
            rosettes,
        });
    }

    /// Takes the base surface out of the shapes of table `#table`: the one whose aspect is named
    /// so, else the one whose surface is; of several surfaces the one named so. Where they name
    /// several, all stay among the shapes, as does what else the shape has.
    fn base_surface(&mut self, table: u64, shapes: &mut Vec<Shape>) -> Option<BaseSurface> {
        let ex = self.ex;
        let is_named = |id: u64| {
            ex.get(id)
                .is_some_and(|e| plain(item_name(e)) == "base surface")
        };
        let named = |s: &Shape| s.surfaces.iter().any(|s| is_named(s.0));
        let by_kind = |s: &Shape| s.kind == ShapeKind::BaseSurface && !s.surfaces.is_empty();
        let any = shapes.iter().any(by_kind);
        let is = |s: &Shape| if any { by_kind(s) } else { named(s) };
        let at = shapes.iter().position(is)?;
        let of = || shapes.iter().filter(|s| is(s));
        let any = of().any(named);
        let surfaces = || {
            let all = of().flat_map(|s| &s.surfaces);
            all.filter(|s| !any || is_named(s.0))
        };
        // One entity read in two units is two surfaces.
        // The reader gives it once for each, and their geometry is not compared: what stands on
        // shared entities would be met far more often than the file has it.
        let first = surfaces().next()?;
        let same = |s: &(u64, Arc<Surface>)| s.0 == first.0 && Arc::ptr_eq(&s.1, &first.1);
        let (entity, differ) = (first.0, surfaces().any(|s| !same(s)));
        if differ {
            self.unread.say(table, UnreadKind::BaseSurface);
            return None;
        }
        let side = of().find_map(|s| s.directions.first()).copied();
        let sides = of()
            .flat_map(|s| &s.directions)
            .any(|d| !side.is_some_and(|s| one_sense(s, *d)));
        let at = shapes
            .get(at..)?
            .iter()
            .position(|s| is(s) && s.surfaces.iter().any(|s| s.0 == entity))?
            + at;
        let s = shapes.get_mut(at)?;
        let surface = s.surfaces.iter().find(|s| s.0 == entity)?.1.clone();
        s.surfaces.retain(|s| s.0 != entity);
        if sides {
            self.unread.say(s.representation, UnreadKind::Side);
        }
        if s.surfaces.is_empty()
            && s.bodies.is_empty()
            && s.curves.is_empty()
            && s.points.is_empty()
            && s.placements.is_empty()
            && s.length.is_none()
            && s.angle.is_none()
            && !sides
        {
            shapes.remove(at);
        }
        Some(BaseSurface {
            entity,
            surface,
            side: side.filter(|_| !sides),
        })
    }

    /// The shapes of definition `#d`.
    fn shapes(&mut self, d: u64) -> Vec<Shape> {
        let graph = self.graph;
        let mut out = Vec::new();
        for (aspect, property) in graph.shapes_of(d) {
            let rep = property.representation;
            // A shape is often a frame, its bodies in a representation related to it, however
            // many others stand between: all that are no part's and no shape of their own.
            let mut of = vec![rep];
            let mut seen = BTreeSet::from([rep]);
            let mut at = 0;
            while let Some(&from) = of.get(at) {
                at += 1;
                for &r in graph.related.get(&from).into_iter().flatten() {
                    if !self.items.one() {
                        self.unread.say(rep, UnreadKind::TooMany);
                        at = of.len();
                        break;
                    }
                    // Of a ply that is a part too the shape is a part's.
                    let part = self.border.parts.contains(&r) && self.border.is_layer(d);
                    let own = !self.attached.contains(&r) && !part;
                    if own && seen.insert(r) {
                        of.push(r);
                    }
                }
            }
            for &r in &of {
                self.border.bodies.remove(&r);
                if graph.moved.contains(&r) {
                    self.unread.say(r, UnreadKind::Transformed);
                }
            }
            let more = of.get(1..).unwrap_or_default();
            let shape = self
                .geometry
                .shape(aspect, rep, more, &mut self.items, &mut self.unread);
            if let Some(shape) = &shape {
                self.measured(property, shape);
            }
            out.extend(shape);
        }
        out
    }

    /// Takes note of the measures in the representation of `property` that `shape`, which it gives,
    /// has.
    fn measured(&mut self, property: Property<'_>, shape: &Shape) {
        if self.unread.taken.is_none() || (shape.length.is_none() && shape.angle.is_none()) {
            return;
        }
        let (ex, rep) = (self.ex, property.representation);
        // The shape has read them all: each was counted.
        for id in ex.get(rep).into_iter().flat_map(items) {
            let has = |e: &scx_p21::Instance| {
                let has = |stated: Stated<f64>, own: Option<f64>| matches!((stated, own), (Some(Ok(v)), Some(own)) if v == own);
                has(length(ex, e), shape.length) || has(angle(ex, e), shape.angle)
            };
            if ex.get(id).is_some_and(has) {
                self.unread.consumes((property.entity, rep, id));
            }
        }
    }

    /// The index of basis `#id`, read once; `None` for a representation that is none.
    fn rosette(&mut self, id: u64) -> Option<usize> {
        if let Some(&r) = self.rosettes.get(&id) {
            return r;
        }
        let read = orientation::rosette(
            self.ex,
            self.graph,
            &mut self.geometry,
            &mut self.guides,
            id,
            &mut self.unread,
        );
        for id in core::mem::take(&mut self.guides.used) {
            self.unread.takes(id);
        }
        let at = read.map(|r| {
            self.out.rosettes.push(r);
            self.out.rosettes.len() - 1
        });
        self.rosettes.insert(id, at);
        at
    }

    /// The measure items of the plain representations of `#d` that `value` reads, each with the
    /// names it goes by. A shape's or an angle's are not among them. One with no value is said.
    fn measures(
        &mut self,
        d: u64,
        value: impl Fn(&Exchange, &scx_p21::Instance) -> Stated<f64>,
    ) -> Vec<Measured> {
        let (ex, graph) = (self.ex, self.graph);
        let mut found = Vec::new();
        // What a property for validation states is a check, and no value of the ply.
        let stated = graph.properties_of(d).iter();
        for p in stated.filter(|p| !plain(p.name).ends_with("validation property")) {
            let Some(rep) = ex.get(p.representation) else {
                continue;
            };
            let named = representation(rep).map_or("", |r| text(r, 0));
            let mut met = BTreeSet::new();
            for id in items(rep) {
                if !self.steps.one() {
                    // What is left may be the value: there is none, rather than another's.
                    self.unread.say(d, UnreadKind::TooMany);
                    return vec![((d, d, d), Default::default(), Err(NoValue))];
                }
                if !met.insert(id) {
                    continue;
                }
                let Some(item) = ex.get(id) else { continue };
                if let Some(v) = value(ex, item) {
                    if v.is_err() {
                        self.unread.say(id, UnreadKind::Unit);
                    }
                    self.unread.takes(p.representation);
                    self.unread.takes(id);
                    let at = (p.entity, p.representation, id);
                    found.push((at, [item_name(item), named, p.name].map(plain), v));
                }
            }
        }
        found
    }

    /// The one value of `found`, the measures of one kind: of those one of whose names is one of
    /// `own_names`, else of those with no name, which the practice asks none for. One of another name is not taken
    /// for it, and is said where there is nothing else.
    fn stated(&mut self, found: Vec<Measured>, own_names: &[&str]) -> Stated<f64> {
        let named = |n: &[String; 3]| n.iter().any(|n| own_names.contains(&n.as_str()));
        let any = found.iter().any(|f| named(&f.1));
        let is = |n: &[String; 3]| {
            if any {
                named(n)
            } else {
                n.iter().all(String::is_empty)
            }
        };
        let (own, others): (Vec<_>, Vec<_>) = found.into_iter().partition(|f| is(&f.1));
        if own.is_empty() {
            for other in others {
                self.unread.say(other.0.2, UnreadKind::OtherMeasure);
            }
        }
        let values: Vec<_> = own.iter().map(|f| (String::new(), f.2)).collect();
        let value = one_of(&values, "")?;
        if value.is_ok() {
            // A property of another name says the same of something else: beside one that has the
            // name, or beside the first where none has, it is not given here.
            let known = |f: &Measured| own_names.contains(&f.1[2].as_str());
            let any = own.iter().any(known);
            let first = own.first().map(|f| &f.1[2]);
            let gives = |f: &Measured| {
                if any {
                    known(f)
                } else {
                    Some(&f.1[2]) == first
                }
            };
            for f in own.iter().filter(|f| gives(f)) {
                self.unread.consumes(f.0);
            }
        }
        Some(value)
    }

    /// The thickness definition `#d` states (mm); `Err` where it states one that is none.
    fn thickness(&mut self, d: u64) -> Stated<f64> {
        let mut found = self.measures(d, length);
        for (_, _, v) in &mut found {
            *v = v.and_then(|v| if v >= 0.0 { Ok(v) } else { Err(NoValue) });
        }
        let thickness = self.stated(found, &THICKNESS)?;
        if thickness.is_err() {
            self.unread.say(d, UnreadKind::Thickness);
        }
        Some(thickness)
    }

    /// The index of the ply, core or laminate `#d`, read once.
    fn ply(&mut self, d: u64, percentage: bool) -> usize {
        if let Some(&p) = self.plies.get(&d) {
            return p;
        }
        self.unread.takes(d);
        let graph = self.graph;
        let (product, name) = self.product(d);
        let categories = product.and_then(|p| graph.categories.get(&p));
        let role = self.role(d);
        let is = |n: &str| categories.is_some_and(|c| c.is(n));
        let is_table = |r: Option<Role>| matches!(r, Some(Role::Table(_)));
        let mut tables = BTreeSet::new();
        let mut material = None;
        for source in graph.sources(d) {
            let of = self.role(source);
            if matches!(of, Some(Role::Table(_) | Role::Plain)) {
                self.takes_make(d, source);
            }
            match of {
                Some(Role::Table(_)) => {
                    tables.insert(source);
                }
                Some(Role::Plain) if material.is_none() => {
                    material = Some(self.material(source));
                }
                Some(Role::Plain) => self.unread.say(source, UnreadKind::OtherMaterial),
                _ => {}
            }
        }
        // A percentage ply is a definition of the part's own product: its name is its own.
        let own = self.ex.get(d).map_or("", |e| text(definition(e), 0));
        let name = if percentage && !own.is_empty() {
            own.to_owned()
        } else {
            name
        };
        if percentage {
            // Its makeup is a zone's table that it uses (the practice's figure 11).
            let used = graph.used_by(d).iter().filter_map(|u| u.child);
            tables.extend(used.filter(|&u| is_table(self.role(u))));
        }
        let laminate = is_table(role) || !tables.is_empty();
        let table = if is_table(role) {
            Some(d)
        } else {
            if tables.len() > 1 {
                self.unread.say(d, UnreadKind::Table);
            }
            tables.first().copied().filter(|_| tables.len() == 1)
        };
        let kind = if percentage || role == Some(Role::PercentagePly) {
            PlyKind::Percentage
        } else if is("processed core") {
            PlyKind::Core
        } else if is("filament laminate") {
            PlyKind::FilamentLaminate
        } else if laminate || is("ply laminate") || is("composite assembly") {
            PlyKind::Laminate
        } else {
            PlyKind::Ply
        };
        // One stated of the ply itself is its material. Of a laminate with a table it is the whole
        // part's, as any part has one ([`crate::material::read`]), and no stock.
        let part = laminate && kind == PlyKind::Laminate;
        if material.is_none() && !part && self.stated.contains_key(&d) {
            material = Some(self.material(d));
        }
        let shapes = self.shapes(d);
        // One stated and rejected is not settled by another.
        let stated = self.thickness(d);
        let height = if kind == PlyKind::Core && stated.is_none() {
            let bevelled = |s: &&Shape| {
                let mut from = s.representations.iter().filter_map(|r| self.ex.get(*r));
                from.any(|e| e.has("BEVELED_SHEET_REPRESENTATION"))
            };
            let sheets = || shapes.iter().filter(bevelled);
            let mut heights = sheets().filter_map(|s| s.length);
            let height = heights.next();
            let none = |s: &Shape| s.length_rejected || s.length.is_some_and(|h| h < 0.0);
            if heights.any(|h| Some(h) != height) || sheets().any(none) {
                self.unread.say(d, UnreadKind::Thickness);
                None
            } else {
                height
            }
        } else {
            None
        };
        if matches!(stated, Some(Err(_))) {
            self.rejected.insert(self.out.plies.len());
        }
        let thickness = stated.map_or(height, Result::ok);
        let percentage = if kind == PlyKind::Percentage {
            let found = self.measures(d, ratio);
            // Of one with no value that is said already.
            let sound = found.iter().all(|f| f.2.is_ok());
            let share = self.stated(found, &SHARE);
            if matches!(share, Some(Err(_))) && sound {
                self.unread.say(d, UnreadKind::Percentage);
            }
            share.and_then(Result::ok)
        } else {
            None
        };
        let orientations = self.orientations(d);
        self.out.plies.push(Ply {
            definition: d,
            kind,
            name,
            material,
            thickness,
            percentage,
            orientations,
            shapes,
            table,
            pieces: Vec::new(),
        });
        let at = self.out.plies.len() - 1;
        self.plies.insert(d, at);
        at
    }

    /// The angles of definition `#d`, one per representation, kind and basis. None of them where a
    /// limit ends the reading: those read by then would pass for all there are.
    fn orientations(&mut self, d: u64) -> Vec<Orientation> {
        let graph = self.graph;
        let mut out = Vec::new();
        let mut said = BTreeSet::new();
        // Taken and consumed once all is read.
        let (mut takes, mut consumes) = (Vec::new(), Vec::new());
        for p in graph.properties_of(d) {
            let id = p.representation;
            let Some(rep) = self
                .ex
                .get(id)
                .filter(|e| e.has("PLY_ANGLE_REPRESENTATION"))
            else {
                continue;
            };
            let mut read: Option<(&str, f64)> = None;
            let mut met = BTreeSet::new();
            let mut stating = Vec::new();
            let mut one = true;
            for i in items(rep) {
                if !self.steps.one() {
                    self.unread.say(d, UnreadKind::TooMany);
                    return Vec::new();
                }
                if !met.insert(i) {
                    continue;
                }
                let Some(e) = self.ex.get(i) else { continue };
                let stated = angle(self.ex, e);
                if stated.is_some() {
                    takes.extend([id, i]);
                    stating.push(i);
                }
                match stated {
                    Some(Ok(a)) if read.is_none_or(|(_, first)| first == a) => {
                        read = read.or_else(|| Some((item_name(e), a)));
                    }
                    Some(Ok(_)) => {
                        self.unread.say(id, UnreadKind::Angle);
                        one = false;
                    }
                    Some(Err(_)) => {
                        self.unread.say(i, UnreadKind::Unit);
                        one = false;
                    }
                    None => {}
                }
            }
            let Some((name, angle)) = read.filter(|_| one) else {
                continue;
            };
            let name = if name.is_empty() {
                representation(rep).map_or("", |r| text(r, 0))
            } else {
                name
            };
            let bases = graph.bases.get(&id).map_or(&[][..], Vec::as_slice);
            let mut own = Vec::new();
            for link in bases {
                if !self.steps.one() {
                    self.unread.say(d, UnreadKind::TooMany);
                    return Vec::new();
                }
                let rosette = link.basis.and_then(|basis| self.rosette(basis));
                if rosette.is_some() {
                    takes.push(link.entity);
                }
                own.extend(link.kinds.into_iter().flatten().map(|kind| (kind, rosette)));
            }
            if own.is_empty() {
                own.push((orientation::OrientationKind::default(), None));
            }
            let mut given = false;
            for (kind, rosette) in own {
                if said.insert((id, kind, rosette)) {
                    given = true;
                    out.push(Orientation {
                        entity: id,
                        kind,
                        name: self.geometry.copied(id, name),
                        angle,
                        rosette,
                    });
                }
            }
            // Another property of the ply that gives the same representation adds nothing here.
            if given {
                consumes.extend(stating.into_iter().map(|i| (p.entity, id, i)));
            }
        }
        for id in takes {
            self.unread.takes(id);
        }
        for of in consumes {
            self.unread.consumes(of);
        }
        out
    }

    /// The product of definition `#d` and the name it goes by.
    fn product(&mut self, d: u64) -> (Option<u64>, String) {
        let product = || {
            let formation = definition(self.ex.get(d)?).get(2)?.as_ref_id()?;
            product_of(self.ex.get(formation)?)
        };
        let product = product();
        let p = product
            .and_then(|p| self.ex.get(p)?.record("PRODUCT"))
            .unwrap_or_default();
        let name = if text(p, 1).is_empty() {
            text(p, 0)
        } else {
            text(p, 1)
        };
        (product, self.geometry.copied(d, name))
    }

    /// The index of the material `#d`, read once.
    fn material(&mut self, d: u64) -> usize {
        if let Some(&m) = self.materials.get(&d) {
            return m;
        }
        let (product, name) = self.product(d);
        let stated = self.stated.get(&d);
        let id = product
            .and_then(|p| self.ex.get(p)?.record("PRODUCT"))
            .map_or("", |p| text(p, 0));
        let category = product
            .and_then(|p| self.graph.categories.get(&p))
            .and_then(|c: &Categories<'_>| c.material);
        // A ply that states its material as a property is not itself the material.
        let own = self.graph.sources(d).is_empty() && !self.graph.made_into.contains_key(&d);
        let stands = own || name.is_empty();
        let by_name = stated.filter(|_| stands);
        self.out.materials.push(Material {
            definition: d,
            id: self.geometry.copied(d, id),
            name: by_name.and_then(|s| s.name.clone()).unwrap_or(name),
            name_too_long: by_name.is_some_and(|s| s.name_too_long),
            category: self.geometry.copied(d, category.unwrap_or("")),
            density: stated.and_then(|s| s.density),
        });
        let at = self.out.materials.len() - 1;
        self.materials.insert(d, at);
        at
    }

    /// Fills in the pieces of every ply and core read so far, by the occurrences below it that
    /// are not in `chained`.
    fn pieces(&mut self, chained: &BTreeSet<u64>) {
        let graph = self.graph;
        for at in 0..self.out.plies.len() {
            let Some(p) = self.out.plies.get(at) else {
                continue;
            };
            if p.kind == PlyKind::Laminate {
                continue;
            }
            let whole = p.definition;
            // A piece is listed for each occurrence; one on its own way down is a loop.
            let mut way = BTreeSet::from([whole]);
            let mut found = Vec::new();
            let mut next = vec![(whole, graph.used_by(whole).iter())];
            while let Some((of, level)) = next.last_mut() {
                let Some(u) = level.next() else {
                    way.remove(of);
                    next.pop();
                    continue;
                };
                if !self.steps.one() {
                    self.unread.say(whole, UnreadKind::TooMany);
                    break;
                }
                if chained.contains(&u.entity) {
                    continue;
                }
                let child = match u.child.map(|c| (c, self.role(c))) {
                    Some((child, Some(Role::Plain))) => child,
                    Some((_, Some(_))) => continue,
                    _ => {
                        let index = 4;
                        let expected = "a piece that is a product definition";
                        let why = EntityCause::BadParam { index, expected };
                        let why = P21Error::entity(u.entity, why);
                        self.unread.say(u.entity, UnreadKind::of(why));
                        continue;
                    }
                };
                if !way.insert(child) {
                    self.unread.say(u.entity, UnreadKind::PiecesLoop);
                    continue;
                }
                found.push(self.ply(child, false));
                next.push((child, graph.used_by(child).iter()));
            }
            if let Some(p) = self.out.plies.get_mut(at) {
                p.pieces = found;
            }
        }
    }

    /// The thickness of each table from those of its entries, and the result.
    fn finish(mut self) -> Composites {
        thicknesses(&mut self.out, &self.rejected);
        for rep in core::mem::take(&mut self.border.bodies) {
            self.unread.say(rep, UnreadKind::Shape);
        }
        for id in core::mem::take(&mut self.geometry.unnamed) {
            self.unread.say(id, UnreadKind::TooMany);
        }
        self.out.unread = self.unread.unread;
        self.out.unread.sort_by_key(|u| u.entity);
        self.out
    }
}

/// Whether two directions, neither of length 0, are of one sense, whatever their lengths.
fn one_sense(a: P3, b: P3) -> bool {
    let unit = |d: P3| {
        let most = d.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        d.map(|x| x / most)
    };
    let (a, b) = (unit(a), unit(b));
    // Scaled so that the largest part is 1, two of one sense are the same but for rounding.
    a.iter().zip(&b).all(|(x, y)| (x - y).abs() <= 1e-12)
}

/// Gives each table of `c` its thickness, those a table's laminates are made from before it. A
/// table that is a layer of itself, and one that has such a table, have none. A laminate that
/// states no thickness gets its table's; one of `rejected` states several, or none that reads.
fn thicknesses(c: &mut Composites, rejected: &BTreeSet<usize>) {
    let table_of = |c: &Composites, p: usize| {
        let ply = c.plies.get(p).filter(|_| !rejected.contains(&p))?;
        let of = ply
            .table
            .filter(|_| ply.kind == PlyKind::Laminate && ply.thickness.is_none())?;
        c.tables.binary_search_by_key(&of, |t| t.entity).ok()
    };
    // How many of its laminates' thicknesses each table waits for, and which wait for it.
    let mut open = vec![0_usize; c.tables.len()];
    let mut above: Vec<Vec<usize>> = vec![Vec::new(); c.tables.len()];
    for (t, table) in c.tables.iter().enumerate() {
        for &p in table.sequences.iter().flat_map(|s| &s.entries) {
            if let Some(below) = table_of(c, p)
                && let (Some(n), Some(a)) = (open.get_mut(t), above.get_mut(below))
            {
                *n += 1;
                a.push(t);
            }
        }
    }
    let mut ready: Vec<usize> = (0..open.len())
        .filter(|&t| open.get(t) == Some(&0))
        .collect();
    while let Some(t) = ready.pop() {
        if let Some(table) = c.tables.get(t)
            && table.kind != TableKind::Percentage
        {
            let layer = |s: &Sequence| {
                let mut thickest: Option<f64> = None;
                for &p in &s.entries {
                    let own = match table_of(c, p) {
                        Some(of) => c.tables.get(of)?.thickness?,
                        None => c.plies.get(p)?.thickness?,
                    };
                    thickest = Some(thickest.map_or(own, |t| t.max(own)));
                }
                thickest
            };
            let mut layers = table.sequences.iter();
            let sum = layers.try_fold(0.0, |sum, s| Some(sum + layer(s)?));
            let sum = sum.filter(|sum| !table.sequences.is_empty() && sum.is_finite());
            if let Some(table) = c.tables.get_mut(t) {
                table.thickness = sum;
            }
        }
        for &a in above.get(t).into_iter().flatten() {
            if let Some(n) = open.get_mut(a) {
                *n -= 1;
                if *n == 0 {
                    ready.push(a);
                }
            }
        }
    }
    for p in 0..c.plies.len() {
        let table = table_of(c, p).and_then(|t| c.tables.get(t));
        let thickness = table.and_then(|t| t.thickness);
        if let Some(p) = c.plies.get_mut(p).filter(|_| thickness.is_some()) {
            p.thickness = thickness;
        }
    }
}
