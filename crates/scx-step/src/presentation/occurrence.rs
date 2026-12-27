// Written for solidcorex. Apache-2.0.
//! Placement looks (ISO 10303-46). The path names relationships, the product tree names
//! usages. A relationship may be used twice, and an inner usage can have many parents.

use std::borrow::Cow;
use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet};

use scx_p21::product::{self, ProductStructure, representation_params};
use scx_p21::{Exchange, Instance, Param};

use super::{Long, Presentation, Style, surface};
use crate::callouts::{definition_of, refs};
use crate::products::Related;
use crate::{tessellated, unused};

pub(super) const OVERRIDE: &str = "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM";

/// As for the product tree's shape searches, a file-wide limit on repeated visits.
const MAX_VISITS: usize = 100 * product::MAX_VISITS;

/// What one placement changes about one shared item.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct OccurrenceStyle {
    /// Its own surface look. A visibility assignment alone keeps the definition's colour.
    pub style: Option<Style>,
    /// An invisibility of the placement. Fully transparent is still distinct from hidden.
    pub hidden: bool,
}

fn by_context<'a>(ex: &'a Exchange, list: Option<&'a Param>) -> impl Iterator<Item = u64> + 'a {
    refs(list).filter(move |&id| {
        ex.get(id)
            .is_some_and(|e| e.has("PRESENTATION_STYLE_BY_CONTEXT"))
    })
}

pub(super) struct Context {
    path: Vec<u64>,
    assignments: Vec<u64>,
    complete: bool,
    /// Only the placement's assignments. None for an explicit path, whose whole list is its.
    selection: Option<Param>,
    /// Whether the same styled item also styles the part.
    pub(super) shared: bool,
}

#[derive(Default)]
pub(super) struct Contexts {
    paths: OnceCell<Paths>,
    /// The members of each presentation, layer and body asked about.
    members: BTreeMap<u64, BTreeSet<u64>>,
    /// The visits made below the bodies asked about, of [`MAX_VISITS`].
    visited: usize,
}

impl Contexts {
    fn paths(&self, ex: &Exchange) -> &Paths {
        self.paths.get_or_init(|| Paths::new(ex))
    }

    fn own(&mut self, ex: &Exchange, rep: u64, styled: u64, item: u64) -> bool {
        let Some(e) = ex.get(rep) else { return false };
        if e.has("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") || e.has("DRAUGHTING_MODEL") {
            return false;
        }
        let paths = self.paths(ex);
        // A usage can itself have a shape listing the target. Even two usages
        // claiming it must keep it out of the shared definition.
        if paths.steps.contains_key(&rep) {
            return false;
        }
        if e.records()
            .iter()
            .any(|r| r.name.ends_with("PRESENTATION_REPRESENTATION"))
        {
            return self
                .members
                .entry(rep)
                .or_insert_with(|| refs(representation_params(e).and_then(|p| p.get(1))).collect())
                .contains(&styled);
        }
        // A layer and a body name no placement either: the layer the look is on, and the
        // body that is the target or holds it.
        if e.name() == "PRESENTATION_LAYER_ASSIGNMENT" {
            let on = self
                .members
                .entry(rep)
                .or_insert_with(|| refs(e.params().get(2)).collect());
            return on.contains(&styled) || on.contains(&item);
        }
        if product::body_kind(e.name()).is_some() {
            let visited = &mut self.visited;
            return self
                .members
                .entry(rep)
                .or_insert_with(|| within(ex, rep, visited))
                .contains(&item);
        }
        shape(e)
            && paths.groups.get(&rep).is_some_and(|group| {
                paths
                    .items
                    .get(&item)
                    .is_some_and(|groups| groups.contains(group))
            })
    }

    /// Split the assignments before searching for colour and opacity. An ordinary one, and
    /// one in a context of the part's own, is the definition's, in the file's order. Only
    /// one bound to a placement leaves it. An explicit path always wins.
    pub(super) fn split<'a>(
        &mut self,
        ex: &Exchange,
        id: u64,
        e: &'a Instance,
    ) -> (Option<Cow<'a, Param>>, Option<Context>) {
        let p = e.params();
        let original = p.get(1).map(Cow::Borrowed);
        let mut assignments: Vec<_> = by_context(ex, p.get(1)).collect();
        if e.name() == OVERRIDE {
            let path: Vec<_> = refs(p.get(4)).collect();
            let complete = p
                .get(4)
                .and_then(Param::as_list)
                .is_some_and(|v| v.len() == path.len());
            return (
                None,
                Some(Context {
                    path,
                    assignments,
                    complete,
                    selection: None,
                    shared: false,
                }),
            );
        }
        let context = |a| ex.get(a)?.params().get(1)?.as_ref_id();
        if let Some(item) = p.get(2).and_then(Param::as_ref_id) {
            assignments.retain(|&a| !context(a).is_some_and(|rep| self.own(ex, rep, id, item)));
        }
        let Some(&first) = assignments.first() else {
            return (original, None);
        };
        let one = context(first);
        let complete = assignments.iter().all(|&a| context(a) == one);
        let placed: BTreeSet<u64> = assignments.iter().copied().collect();
        let rest: Vec<_> = refs(p.get(1))
            .filter(|a| !placed.contains(a))
            .map(Param::Ref)
            .collect();
        let shared = !rest.is_empty();
        let selection = assignments.iter().copied().map(Param::Ref).collect();
        (
            shared.then_some(Cow::Owned(Param::List(rest))),
            Some(Context {
                path: one.into_iter().collect(),
                assignments,
                complete,
                selection: Some(Param::List(selection)),
                shared,
            }),
        )
    }
}

fn shape(e: &Instance) -> bool {
    e.records().iter().any(|r| {
        r.name != "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"
            && (r.name.ends_with("SHAPE_REPRESENTATION")
                || r.name == "TESSELLATED_SHAPE_REPRESENTATION_WITH_ACCURACY_PARAMETERS")
    })
}

#[derive(Default)]
pub(super) struct Pending {
    pub(super) styles: BTreeMap<u64, Context>,
    pub(super) visibility: Vec<u64>,
}

impl Pending {
    pub(super) fn apply(
        self,
        ex: &Exchange,
        contexts: &Contexts,
        long: &mut Long,
        out: &mut Presentation,
    ) -> BTreeSet<u64> {
        let mut used = BTreeSet::new();
        if self.styles.is_empty() && self.visibility.is_empty() {
            return used;
        }
        // View-local overrides belong to the saved view, including its invisibility.
        let mut in_view = BTreeSet::new();
        for (_, e) in ex.instances().filter(|(_, e)| e.has("DRAUGHTING_MODEL")) {
            in_view.extend(refs(representation_params(e).and_then(|p| p.get(1))));
        }
        let target = |id| {
            let e = ex.get(id).filter(|e| e.name().ends_with("STYLED_ITEM"))?;
            e.params().get(2)?.as_ref_id()
        };
        let paths = contexts.paths(ex);
        let mut groups = BTreeMap::<(Vec<u64>, u64), Vec<u64>>::new();
        for (&id, context) in &self.styles {
            if in_view.contains(&id) {
                continue;
            }
            if context.complete
                && let Some(item) = target(id)
                && let Some(path) = paths.resolve(&context.path, item)
            {
                groups.entry((path, item)).or_default().push(id);
            } else {
                out.unresolved.insert(id, context.path.clone());
            }
        }
        for ((path, item), ids) in groups {
            // A chain of overrides is ordered by its references. Two independent ends
            // are ambiguous: neither may win on the strength of its record number.
            if let Some(id) = last(ex, &ids, item)
                && let Some(e) = ex.get(id)
            {
                let selected = self.styles.get(&id).and_then(|c| c.selection.as_ref());
                let style = surface(ex, long, selected.or_else(|| e.params().get(1)));
                // Replacing a colour does not cancel a hide earlier on the same path.
                let hidden = ids.iter().any(|i| out.invisible.contains(i));
                if style.is_some() || hidden {
                    let look = OccurrenceStyle { style, hidden };
                    out.occurrences.entry(path).or_default().insert(item, look);
                    for i in ids {
                        used.insert(i);
                        if let Some(c) = self.styles.get(&i) {
                            used.extend(&c.assignments);
                        }
                    }
                    continue;
                }
            }
            for i in ids {
                if let Some(c) = self.styles.get(&i) {
                    out.unresolved.insert(i, c.path.clone());
                }
            }
        }
        for id in self.styles.keys().filter(|id| !in_view.contains(*id)) {
            out.invisible.remove(id);
        }
        for id in self.visibility {
            let Some(e) = ex.get(id) else { continue };
            let p = e.params();
            let path: Vec<_> = p.get(1).and_then(Param::as_ref_id).into_iter().collect();
            // Validate the entire list before hiding anything. A scoped target must
            // be on this path as well, never on a sibling's path or in a saved view.
            let resolve = |param: &Param| {
                let named = param.as_ref_id()?;
                let item = target(named)?;
                let at = paths.resolve(&path, item)?;
                if let Some(c) = self.styles.get(&named)
                    && (!used.contains(&named)
                        || c.path.len() != at.len()
                        || paths.resolve(&c.path, item)? != at)
                {
                    return None;
                }
                Some((at, item))
            };
            let list = p.first().and_then(Param::as_list).unwrap_or_default();
            if !list.is_empty()
                && let Some(all) = list.iter().map(resolve).collect::<Option<Vec<_>>>()
            {
                for (at, item) in all {
                    let items = out.occurrences.entry(at).or_default();
                    items
                        .entry(item)
                        .or_insert(OccurrenceStyle {
                            style: None,
                            hidden: true,
                        })
                        .hidden = true;
                }
                used.insert(id);
            } else {
                out.unresolved.insert(id, path);
            }
        }
        used
    }
}

/// A single connected chain ending at an item's base, or at an unspecified base.
fn last(ex: &Exchange, ids: &[u64], item: u64) -> Option<u64> {
    let previous = |i| ex.get(i)?.params().get(3)?.as_ref_id();
    let replaced: BTreeSet<_> = ids.iter().copied().filter_map(previous).collect();
    let &end = ids.iter().find(|i| !replaced.contains(*i))?;
    let mut at = end;
    let mut count = 1;
    while let Some(parent) = previous(at) {
        if ids.binary_search(&parent).is_err() {
            let base = ex.get(parent)?;
            if !matches!(base.name(), "STYLED_ITEM" | "OVER_RIDING_STYLED_ITEM")
                || base.params().get(2)?.as_ref_id()? != item
            {
                return None;
            }
            break;
        }
        count += 1;
        if count > ids.len() {
            return None;
        }
        at = parent;
    }
    (count == ids.len()).then_some(end)
}

/// Each relationship names at most one usage. Keep the error where two claim it.
/// Groups are representations joined without a placement, as in the assembly reader.
#[derive(Default)]
struct Paths {
    steps: BTreeMap<u64, Option<usize>>,
    products: ProductStructure,
    groups: BTreeMap<u64, usize>,
    shapes: BTreeMap<usize, BTreeSet<usize>>,
    items: BTreeMap<u64, BTreeSet<usize>>,
}

impl Paths {
    fn bind(&mut self, id: u64, usage: usize) {
        let step = self.steps.entry(id).or_insert(Some(usage));
        if *step != Some(usage) {
            *step = None;
        }
    }

    // perf: only for files with scoped styles. Index the usages and shape groups once.
    // Neither repeated subassemblies nor their Cartesian product are expanded.
    fn new(ex: &Exchange) -> Self {
        let mut paths = Self::default();
        let ps = product::read(ex).unwrap_or_default();
        let mut wanted = BTreeSet::new();
        let related = Related::new(|id| ex.get(id), &ps);
        for (k, d) in ps.definitions.iter().enumerate() {
            paths
                .shapes
                .insert(k, d.shapes.iter().map(|&r| related.own_group(r)).collect());
        }
        for (k, rep) in ps.representations.iter().enumerate() {
            paths.groups.insert(rep.entity, related.own_group(k));
        }
        for (i, o) in ps
            .occurrences
            .iter()
            .enumerate()
            .filter(|(_, o)| o.is_placement())
        {
            paths.bind(o.entity, i);
            for link in o.placements.iter().filter_map(|&k| ps.links.get(k)) {
                paths.bind(link.entity, i);
            }
        }
        for (id, e) in ex.instances() {
            let p = e.params();
            let at = |k: usize| p.get(k)?.as_ref_id();
            if e.name() == "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"
                && let Some(i) = at(0).and_then(|r| paths.steps.get(&r).copied().flatten())
                && at(1).and_then(|s| definition_of(ex, s))
                    == ps.occurrences.get(i).map(|o| o.entity)
            {
                paths.bind(id, i);
            }
            // A representation of a usage names a step. Keep even a broken
            // binding reserved so it cannot become the part's own context.
            if e.name() == "SHAPE_DEFINITION_REPRESENTATION"
                && let Some(rep) = at(1)
            {
                let owner = at(0).and_then(|s| definition_of(ex, s));
                if owner
                    .and_then(|k| ex.get(k))
                    .is_some_and(|d| product::is_definition(d.name()))
                {
                    continue;
                }
                let step = owner.and_then(|k| paths.steps.get(&k)).copied().flatten();
                if let Some(i) = step {
                    paths.bind(rep, i);
                } else {
                    paths.steps.insert(rep, None);
                }
            }
            match e.name() {
                "STYLED_ITEM" | "OVER_RIDING_STYLED_ITEM" | OVERRIDE
                    if e.name() == OVERRIDE || by_context(ex, p.get(1)).next().is_some() =>
                {
                    wanted.extend(at(2));
                }
                "CONTEXT_DEPENDENT_INVISIBILITY" => {
                    wanted.extend(
                        refs(p.first()).filter_map(|s| ex.get(s)?.params().get(2)?.as_ref_id()),
                    );
                }
                // Files without products can still have styled tessellated shapes.
                _ if shape(e) => {
                    let next = paths.groups.len();
                    paths.groups.entry(id).or_insert(next);
                }
                _ => {}
            }
        }
        paths.index(ex, &wanted);
        paths.products = ps;
        paths
    }

    /// Keep only the groups of targets that a style or hide actually names.
    fn index(&mut self, ex: &Exchange, wanted: &BTreeSet<u64>) {
        let face = |e: &Instance| e.has("ADVANCED_FACE") || e.has("FACE_SURFACE");
        let (mut meshes, mut bodies, mut below_faces) = (false, false, false);
        for e in wanted.iter().filter_map(|&id| ex.get(id)) {
            if tessellated::is_item(e) {
                meshes = true;
            } else if product::body_kind(e.name()).is_none() && !shape(e) {
                bodies = true;
                below_faces |= !face(e);
            }
        }
        let mut roots = BTreeMap::<usize, Vec<u64>>::new();
        for (&rep, &group) in &self.groups {
            if self.steps.contains_key(&rep) {
                continue;
            }
            if wanted.contains(&rep) {
                self.items.entry(rep).or_default().insert(group);
            }
            let p = ex.get(rep).and_then(representation_params);
            for item in refs(p.and_then(|p| p.get(1))) {
                let Some(e) = ex.get(item) else { continue };
                if wanted.contains(&item) {
                    self.items.entry(item).or_default().insert(group);
                }
                if (bodies && product::body_kind(e.name()).is_some())
                    || (meshes && tessellated::is_item(e))
                {
                    roots.entry(group).or_default().push(item);
                }
            }
        }
        // A shared shell or mesh set can occur in many groups, or in a cycle.
        // Read each child list once and charge each traversal against one file
        // budget. Beyond it an unproven membership stays unresolved.
        let mut left = MAX_VISITS;
        let mut children = BTreeMap::new();
        for (group, mut open) in roots {
            let mut seen = BTreeSet::new();
            while let Some(id) = open.pop() {
                if left == 0 {
                    return;
                }
                left -= 1;
                if !seen.insert(id) {
                    continue;
                }
                let Some(e) = ex.get(id) else { continue };
                if wanted.contains(&id) {
                    self.items.entry(id).or_default().insert(group);
                }
                if !below_faces && face(e) {
                    continue;
                }
                let room = left.saturating_sub(open.len());
                if room == 0 {
                    continue;
                }
                let next = children.entry(id).or_insert_with(|| contents(ex, e));
                open.extend(next.iter().take(room).copied());
            }
        }
    }

    fn resolve(&self, context: &[u64], item: u64) -> Option<Vec<u64>> {
        let mut path = Vec::new();
        let mut part = None;
        let mut seen = BTreeSet::new();
        for id in context {
            let o = self.products.occurrences.get((*self.steps.get(id)?)?)?;
            let follows = match part {
                None => self.products.roots.binary_search(&o.parent).is_ok(),
                Some(parent) => o.parent == parent,
            };
            if !follows || !seen.insert(o.parent) {
                return None;
            }
            path.push(o.entity);
            part = Some(o.child);
        }
        let part = part?;
        let shapes = self.shapes.get(&part)?;
        let items = self.items.get(&item)?;
        (!seen.contains(&part) && !shapes.is_disjoint(items)).then_some(path)
    }
}

/// The body `body` and what it holds, as far as `visited` stays under [`MAX_VISITS`].
fn within(ex: &Exchange, body: u64, visited: &mut usize) -> BTreeSet<u64> {
    let mut seen = BTreeSet::new();
    let mut open = vec![body];
    while let Some(id) = open.pop() {
        if *visited >= MAX_VISITS {
            break;
        }
        *visited += 1;
        if seen.insert(id)
            && let Some(e) = ex.get(id)
        {
            open.extend(contents(ex, e));
        }
    }
    seen
}

/// Follow containment only. In particular a mesh's link to exact geometry
/// and a mapped item's source representation are not children of the item.
fn contents(ex: &Exchange, e: &Instance) -> Vec<u64> {
    if tessellated::is_item(e) {
        return tessellated::items_of(e)
            .iter()
            .filter_map(Param::as_ref_id)
            .filter(|&id| ex.get(id).is_some_and(tessellated::is_item))
            .collect();
    }
    let geometry = |child: &Instance| {
        child.records().iter().any(|r| {
            let name = r.name.as_str();
            matches!(name, "DIRECTION" | "CARTESIAN_POINT")
                || unused::CURVES.contains(&name)
                || unused::SURFACES.contains(&name)
                || (unused::THROUGH.contains(&name)
                    && !matches!(
                        name,
                        "MAPPED_ITEM" | "REPRESENTATION_MAP" | "SYMBOL_REPRESENTATION_MAP"
                    ))
        })
    };
    e.records()
        .iter()
        .flat_map(|r| &r.params)
        .flat_map(unused::refs)
        .filter(|&id| ex.get(id).is_some_and(geometry))
        .collect()
}
