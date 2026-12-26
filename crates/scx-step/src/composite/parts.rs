// Written for solidcorex. Apache-2.0.
//! Which products of a file are layers, and the product structure without them. A layer hangs on
//! its table by the records an assembly is built of, so the assembly's walk would take it for a
//! part.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::Exchange;
use scx_p21::product::{self, ItemKind, ProductStructure};
use scx_p21::units::Units;

use super::graph::{Graph, Role, any_table, items, role};
use super::read::{parts_of, taken};
use crate::report::ImportWarning;

/// A file's product structure without the layers of its composite parts.
pub(crate) struct Parted {
    pub structure: ProductStructure,
    /// What is left out.
    pub warning: ImportWarning,
    /// The records of the tables (entity ids) that [`read`](super::read()) takes, or names as not
    /// read.
    pub taken: BTreeSet<u64>,
}

/// `ps` without the plies, cores, laminates and stock materials of the file's laminate tables,
/// their occurrences and the faults of those. A product stays that is also a component of a part
/// or, where laminates are made of one another in a loop, that nothing outside the loop uses.
///
/// The representations of layers alone keep their place and list nothing: the bodies in them are
/// no part's, and a body a part lists too is read in the part's own representation.
///
/// `None` for a file with no table that [`read`](super::read()) follows: the layers of one it
/// only lists stay parts, or nothing would have them. The warning says what is left out.
pub(crate) fn without_layers(ex: &Exchange, ps: &ProductStructure) -> Option<Parted> {
    if !any_table(ex) {
        return None;
    }
    let graph = Graph::new(ex);
    graph.followed().next()?;
    let w = Walk { ex, graph: &graph };
    let mut found = w.layers(ps);
    w.add_materials(&mut found, ps);
    let Shown {
        parts,
        layers: representations,
        ..
    } = w.representations(ps, &found);
    let shown = &representations;
    let listed = |hidden: bool| {
        let of = ps.representations.iter();
        of.filter(move |r| shown.contains(&r.entity) == hidden)
            .flat_map(|r| &r.items)
            .filter(|i| matches!(i.kind, ItemKind::Body(_)))
            .map(|i| i.entity)
    };
    let mut seen: BTreeSet<u64> = listed(false).collect();
    let warning = ImportWarning::PliesNotParts {
        tables: graph.followed().collect(),
        definitions: ps
            .definitions
            .iter()
            .map(|d| d.entity)
            .filter(|d| found.layers.contains(d))
            .collect(),
        bodies: listed(true).filter(|b| seen.insert(*b)).collect(),
    };
    let structure = w.filtered(ps.clone(), &found, &representations);
    let border = Border::new(ps, parts, representations, found.both);
    Some(Parted {
        structure,
        warning,
        taken: taken(ex, &graph, border).0,
    })
}

/// The representations (entity ids) that show layers of the file's laminate tables and no part, by
/// the rule of [`without_layers`]: also those that list no body and that the product structure
/// does not reach, as the shape aspect of a ply whose one item is a mesh.
///
/// Empty for a file with no table that [`read`](super::read()) follows, or whose product structure
/// does not read.
pub(crate) fn layer_representations(ex: &Exchange, assume: Option<Units>) -> BTreeSet<u64> {
    if !any_table(ex) {
        return BTreeSet::new();
    }
    let graph = Graph::new(ex);
    if graph.followed().next().is_none() {
        return BTreeSet::new();
    }
    let Ok(ps) = product::read_assuming(ex, assume) else {
        return BTreeSet::new();
    };
    let w = Walk { ex, graph: &graph };
    let mut found = w.layers(&ps);
    w.add_materials(&mut found, &ps);
    let shown = w.representations(&ps, &found);
    let mut all = shown.layers;
    all.extend(shown.unreached);
    all
}

/// What of the file's records (entity ids) [`read`](super::read()) gives or names as not read, as
/// [`taken`] has it, without the values it passes over. One that is a thickness of one ply and
/// passed over for another is not among them: rather given twice than lost. Empty for a file with
/// no table that it follows, or whose product structure does not read.
pub(crate) fn taken_records(ex: &Exchange) -> BTreeSet<u64> {
    if !any_table(ex) {
        return BTreeSet::new();
    }
    let graph = Graph::new(ex);
    if graph.followed().next().is_none() {
        return BTreeSet::new();
    }
    let border = border(ex, &graph, None);
    let (mut taken, passed) = taken(ex, &graph, border);
    taken.retain(|id| !passed.contains(id));
    taken
}

/// Where the parts' shapes end and the layers' begin, as the import has it: what is read as a
/// layer's is what the import leaves out, no more and no less.
#[derive(Default)]
pub(super) struct Border {
    /// The representations of parts.
    pub parts: BTreeSet<u64>,
    /// The representations of layers that list bodies.
    pub bodies: BTreeSet<u64>,
    /// The plain definitions that tables have and that are parts too.
    both: BTreeSet<u64>,
}

impl Border {
    /// Of `ps`: the representations `parts` of parts and `layers` of layers, and the layers `both`
    /// that are parts too.
    fn new(
        ps: &ProductStructure,
        parts: BTreeSet<u64>,
        layers: BTreeSet<u64>,
        both: BTreeSet<u64>,
    ) -> Self {
        let mut bodies = layers;
        bodies.retain(|id| {
            let at = ps.representations.binary_search_by_key(id, |r| r.entity);
            let rep = at.ok().and_then(|r| ps.representations.get(r));
            rep.is_some_and(|r| r.items.iter().any(|i| matches!(i.kind, ItemKind::Body(_))))
        });
        Self {
            parts,
            bodies,
            both,
        }
    }

    /// Whether definition `#d` of a table's structure is no part.
    pub fn is_layer(&self, d: u64) -> bool {
        !self.both.contains(&d)
    }
}

pub(super) fn border(ex: &Exchange, graph: &Graph<'_>, assume: Option<Units>) -> Border {
    let Ok(ps) = product::read_assuming(ex, assume) else {
        return Border::default();
    };
    let w = Walk { ex, graph };
    let found = w.layers(&ps);
    let shown = w.representations(&ps, &found);
    Border::new(&ps, shown.parts, shown.layers, found.both)
}

/// What the tables read are made of.
struct Found {
    /// The definitions that are layers and no parts.
    layers: BTreeSet<u64>,
    /// The definitions of a loop that stay parts.
    loose: BTreeSet<u64>,
    /// The definitions of tables that are parts too.
    both: BTreeSet<u64>,
    /// What the tables only listed use: it stays.
    kept: BTreeSet<u64>,
    /// The tables, their sequences and what else of theirs is no plain definition.
    structure: BTreeSet<u64>,
}

/// Whose the representations (entity ids) are.
struct Shown {
    /// The parts'.
    parts: BTreeSet<u64>,
    /// Those that show layers, tables or sequences of the tables and no part.
    layers: BTreeSet<u64>,
    /// The same of those the product structure does not reach: they list no body, and no
    /// relationship names them.
    unreached: BTreeSet<u64>,
}

struct Walk<'a> {
    ex: &'a Exchange,
    graph: &'a Graph<'a>,
}

impl Walk<'_> {
    fn role(&self, id: u64) -> Option<Role> {
        self.ex.get(id).and_then(role)
    }

    /// Adds to `reached` every definition below `from`: what each uses, and the layers of a
    /// laminate among them. `from` itself is added only where the walk leads back to it.
    fn below(&self, from: u64, reached: &mut BTreeSet<u64>) {
        let mut next = vec![from];
        while let Some(at) = next.pop() {
            let tables = self.graph.made_from.get(&at).into_iter().flatten();
            let tables = tables
                .map(|&(_, t)| t)
                .filter(|&t| !matches!(self.role(t), Some(Role::Plain) | None));
            let used = self.graph.used_by(at).iter().filter_map(|u| u.child);
            for d in tables.chain(used) {
                if reached.insert(d) {
                    next.push(d);
                }
            }
        }
    }

    fn layers(&self, ps: &ProductStructure) -> Found {
        let tables = || self.graph.followed();
        // Everything a table uses, at any depth, up to a table only listed: the parts laminates
        // are made for among it.
        let mut all = BTreeSet::new();
        let mut next: Vec<u64> = tables().collect();
        while let Some(at) = next.pop() {
            for child in self.graph.used_by(at).iter().filter_map(|u| u.child) {
                let listed = matches!(self.role(child), Some(Role::OldTable(_) | Role::Smeared));
                if !listed && all.insert(child) {
                    next.push(child);
                }
            }
        }
        // From the parts no table uses, down.
        let (mut reached, mut loose) = (BTreeSet::new(), BTreeSet::new());
        let owners: Vec<(u64, Vec<u64>)> = tables()
            .map(|t| (t, parts_of(self.ex, self.graph, t)))
            .collect();
        for (t, of) in &owners {
            if (of.is_empty() || of.iter().any(|o| !all.contains(o))) && reached.insert(*t) {
                self.below(*t, &mut reached);
            }
        }
        // What is left is in a loop, or below one: its first part stays.
        for (t, of) in &owners {
            if let Some(&first) = of.first()
                && !reached.contains(t)
                && !of.iter().any(|o| reached.contains(o))
            {
                loose.insert(first);
                reached.insert(*t);
                self.below(*t, &mut reached);
            }
        }
        let (mut layers, mut structure): (BTreeSet<u64>, BTreeSet<u64>) = all
            .into_iter()
            .partition(|d| self.role(*d) == Some(Role::Plain));
        layers.retain(|d| !loose.contains(d));
        structure.retain(|d| self.role(*d).is_some());
        structure.extend(tables());
        // A layer that is also a component of a part is one, and so is what it is built of.
        let entity = |i: usize| ps.definitions.get(i).map(|d| d.entity);
        let ends = |o: &product::Occurrence| Some((entity(o.parent)?, entity(o.child)?));
        // So is one a table only listed has.
        let kept = self.kept();
        let mut components: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        let mut next: Vec<u64> = kept.iter().copied().collect();
        let mut both = BTreeSet::new();
        for (parent, child) in ps.occurrences.iter().filter_map(ends) {
            components.entry(parent).or_default().push(child);
            if !layers.contains(&parent) {
                next.push(child);
            }
        }
        while let Some(d) = next.pop() {
            if layers.remove(&d) {
                both.insert(d);
                next.extend(components.get(&d).into_iter().flatten());
            }
        }
        Found {
            layers,
            loose,
            both,
            kept,
            structure,
        }
    }

    /// The plain definitions the tables only listed use, through their sequences.
    fn kept(&self) -> BTreeSet<u64> {
        let listed = |r: Option<Role>| matches!(r, Some(Role::OldTable(_) | Role::Smeared));
        let tables = self.graph.tables.iter().map(|t| t.0);
        let mut next: Vec<u64> = tables.filter(|&t| listed(self.role(t))).collect();
        let mut seen: BTreeSet<u64> = next.iter().copied().collect();
        let mut out = BTreeSet::new();
        while let Some(at) = next.pop() {
            for child in self.graph.used_by(at).iter().filter_map(|u| u.child) {
                match self.role(child) {
                    Some(Role::Plain) => {
                        out.insert(child);
                    }
                    Some(Role::Table(_)) | None => {}
                    Some(_) if seen.insert(child) => next.push(child),
                    Some(_) => {}
                }
            }
        }
        out
    }

    /// Adds the stock materials: products made into layers, or of a stock material's category,
    /// that are made into nothing else, have no shape and are in no assembly.
    fn add_materials(&self, found: &mut Found, ps: &ProductStructure) {
        let layers = &found.layers;
        let mut assembled = BTreeSet::new();
        for o in &ps.occurrences {
            for d in [o.parent, o.child] {
                assembled.extend(ps.definitions.get(d).map(|d| d.entity));
            }
        }
        let made_into = |m: u64| self.graph.made_into.get(&m).map_or(&[][..], Vec::as_slice);
        let materials: Vec<u64> = ps
            .definitions
            .iter()
            .filter(|d| {
                let of = d.product.and_then(|p| ps.products.get(p));
                let categories = of.and_then(|p| self.graph.categories.get(&p.entity));
                let stock = categories.is_some_and(|c| c.stock);
                let made = made_into(d.entity);
                (stock || !made.is_empty())
                    && !found.kept.contains(&d.entity)
                    && !assembled.contains(&d.entity)
                    && !self.graph.made_from.contains_key(&d.entity)
                    && self.graph.shapes_of(d.entity).next().is_none()
                    && made
                        .iter()
                        .all(|d| layers.contains(d) || self.role(*d) == Some(Role::PercentagePly))
            })
            .map(|d| d.entity)
            .collect();
        found.layers.extend(materials);
    }

    /// The representations `from` as `index` has them; of one it has not, which the product
    /// structure does not reach, those it maps. Beside them those it has not (entity ids).
    fn reached(
        &self,
        from: impl Iterator<Item = u64>,
        index: impl Fn(u64) -> Option<usize>,
    ) -> (BTreeSet<usize>, BTreeSet<u64>) {
        let mut out = BTreeSet::new();
        let mut unreached = BTreeSet::new();
        let mut seen = BTreeSet::new();
        let mut next: Vec<u64> = from.collect();
        while let Some(rep) = next.pop() {
            if !seen.insert(rep) {
                continue;
            }
            if let Some(r) = index(rep) {
                out.insert(r);
                continue;
            }
            unreached.insert(rep);
            let second = |id: u64, name: &str| {
                let p = self.ex.get(id)?.record(name)?;
                p.get(1)?.as_ref_id()
            };
            next.extend(
                self.ex
                    .get(rep)
                    .into_iter()
                    .flat_map(items)
                    .filter_map(|i| {
                        let map = second(i, "MAPPED_ITEM")
                            .filter(|_| self.ex.get(i).is_some_and(|e| !e.is_complex()))?;
                        second(map, "REPRESENTATION_MAP")
                    }),
            );
        }
        (out, unreached)
    }

    /// The representations of the parts, and those of what is `of` the tables.
    fn representations(&self, ps: &ProductStructure, of: &Found) -> Shown {
        // Each representation's plain relations and the representations it maps.
        let n = ps.representations.len();
        let mut related: Vec<Vec<usize>> = vec![Vec::new(); n];
        for (i, l) in ps.links.iter().enumerate() {
            if l.transformation.is_none() && ps.placing.binary_search(&i).is_err() {
                for (a, b) in [(l.rep_1, l.rep_2), (l.rep_2, l.rep_1)] {
                    if let Some(r) = related.get_mut(a) {
                        r.push(b);
                    }
                }
            }
        }
        let index = |id: u64| {
            ps.representations
                .binary_search_by_key(&id, |r| r.entity)
                .ok()
        };
        let mapped = |at: usize| {
            let items = ps
                .representations
                .get(at)
                .into_iter()
                .flat_map(|r| &r.items);
            items.filter_map(|i| match i.kind {
                ItemKind::Mapped { map, .. } => ps.maps.get(map).map(|m| m.representation),
                _ => None,
            })
        };
        // What a part's shape, an aspect of it or a property of the part gives is the part's.
        let shown = |d: u64| self.graph.shapes_of(d).map(|s| s.1);
        let kept = ps.definitions.iter().map(|d| d.entity);
        let kept = kept.filter(|d| !of.layers.contains(d)).flat_map(|d| {
            let stated = self.graph.properties_of(d).iter();
            shown(d).chain(stated.map(|p| p.representation))
        });
        let (mut parts, parts_unreached) = self.reached(kept, index);
        for d in &ps.definitions {
            if !of.layers.contains(&d.entity) {
                parts.extend(&d.shapes);
            }
        }
        let structural = of.layers.iter().chain(&of.structure);
        let (mut hidden, mut unreached) = self.reached(structural.flat_map(|&d| shown(d)), index);
        hidden.retain(|r| !parts.contains(r));
        unreached.retain(|r| !parts_unreached.contains(r));
        // A part's shape goes on through its relations up to a layer's own representation, and
        // through every mapped item; a layer's goes on the same way up to a part's.
        let mut next: Vec<usize> = parts.iter().copied().collect();
        while let Some(at) = next.pop() {
            for &r in related.get(at).into_iter().flatten() {
                if !hidden.contains(&r) && parts.insert(r) {
                    next.push(r);
                }
            }
            for r in mapped(at) {
                if parts.insert(r) {
                    hidden.remove(&r);
                    next.push(r);
                }
            }
        }
        let mut next: Vec<usize> = hidden.iter().copied().collect();
        while let Some(at) = next.pop() {
            for r in related
                .get(at)
                .into_iter()
                .flatten()
                .copied()
                .chain(mapped(at))
            {
                if !parts.contains(&r) && hidden.insert(r) {
                    next.push(r);
                }
            }
        }
        let entities = |of: BTreeSet<usize>| {
            let of = of.into_iter().filter_map(|r| ps.representations.get(r));
            of.map(|r| r.entity).collect()
        };
        Shown {
            parts: entities(parts),
            layers: entities(hidden),
            unreached,
        }
    }

    /// `ps` without the layers `found`; those of a loop that stay become roots.
    fn filtered(
        &self,
        ps: ProductStructure,
        found: &Found,
        representations: &BTreeSet<u64>,
    ) -> ProductStructure {
        let Found { layers, loose, .. } = found;
        let mut out = ps;
        // Links between a part's shape and a layer's say where the layer lies, not that the two
        // are one shape.
        let hidden = |r: usize| {
            out.representations
                .get(r)
                .is_some_and(|r| representations.contains(&r.entity))
        };
        let keep: Vec<bool> = out
            .links
            .iter()
            .enumerate()
            .map(|(i, l)| {
                l.transformation.is_some()
                    || out.placing.binary_search(&i).is_ok()
                    || hidden(l.rep_1) == hidden(l.rep_2)
            })
            .collect();
        let links = renumbered(&keep);
        let link = |l: &usize| links.get(*l).copied().flatten();
        retain(&mut out.links, &keep);
        out.placing = out.placing.iter().filter_map(link).collect();
        for r in &mut out.representations {
            if representations.contains(&r.entity) {
                r.items.clear();
            }
        }
        for o in &mut out.occurrences {
            o.placements = o.placements.iter().filter_map(link).collect();
        }
        let keep: Vec<bool> = out
            .definitions
            .iter()
            .map(|d| !layers.contains(&d.entity))
            .collect();
        let definitions = renumbered(&keep);
        let definition = |d: usize| definitions.get(d).copied().flatten();
        let mut roots: BTreeSet<usize> = out.roots.iter().filter_map(|&d| definition(d)).collect();
        for (i, d) in out.definitions.iter().enumerate() {
            if loose.contains(&d.entity) {
                roots.extend(definition(i));
            }
        }
        out.roots = roots.into_iter().collect();
        retain(&mut out.definitions, &keep);
        // A higher usage goes with a usage it stands on: an upper one may be a higher one itself.
        let mut keep: Vec<bool> = out
            .occurrences
            .iter()
            .map(|o| definition(o.parent).is_some() && definition(o.child).is_some())
            .collect();
        let mut above: Vec<Vec<usize>> = vec![Vec::new(); keep.len()];
        for (i, o) in out.occurrences.iter().enumerate() {
            for of in o.higher.iter().flat_map(|h| [h.upper, h.next]) {
                if let Some(a) = above.get_mut(of) {
                    a.push(i);
                }
            }
        }
        let mut gone: Vec<usize> = (0..keep.len())
            .filter(|&i| keep.get(i) == Some(&false))
            .collect();
        while let Some(i) = gone.pop() {
            for &on in above.get(i).map_or(&[][..], Vec::as_slice) {
                if keep
                    .get_mut(on)
                    .is_some_and(|k| core::mem::replace(k, false))
                {
                    gone.push(on);
                }
            }
        }
        let occurrences = renumbered(&keep);
        let occurrence = |o: usize| occurrences.get(o).copied().flatten();
        retain(&mut out.occurrences, &keep);
        for o in &mut out.occurrences {
            if let (Some(parent), Some(child)) = (definition(o.parent), definition(o.child)) {
                (o.parent, o.child) = (parent, child);
            }
            o.higher = o.higher.and_then(|h| {
                let (upper, next) = (occurrence(h.upper)?, occurrence(h.next)?);
                Some(product::HigherUsage { upper, next })
            });
        }
        // What a table, a sequence or a layer uses is no occurrence the assembly lacks, but for
        // one that leads to no product definition: nothing has what it names. What a part uses
        // is, whatever it names.
        let of_layers: BTreeSet<u64> = self
            .graph
            .below
            .iter()
            .flat_map(|(parent, used)| used.iter().map(move |u| (*parent, u)))
            .filter(|(parent, u)| {
                (layers.contains(parent) || found.structure.contains(parent))
                    && u.child.and_then(|c| self.role(c)).is_some()
            })
            .map(|(_, u)| u.entity)
            .collect();
        out.left_out
            .retain(|e| e.id().is_none_or(|id| !of_layers.contains(&id)));
        out
    }
}

/// The new index of each entry kept.
fn renumbered(keep: &[bool]) -> Vec<Option<usize>> {
    let mut n = 0;
    keep.iter()
        .map(|&k| {
            let at = k.then_some(n);
            n += usize::from(k);
            at
        })
        .collect()
}

fn retain<T>(all: &mut Vec<T>, keep: &[bool]) {
    let mut keep = keep.iter();
    all.retain(|_| keep.next().copied().unwrap_or(true));
}
