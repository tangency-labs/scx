// Written for solidcorex. Apache-2.0.
//! The bodies a view shows: what the representations its model maps come to in the product tree,
//! without what the view or the file hides.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::{Exchange, Param};
use scx_p21::product::representation_params;

use super::{Override, Views};
use crate::callouts::{Shapes, definition_of, instances_of};
use crate::import::Built;
use crate::products::ProductTree;
use crate::read::Imported;

/// Most bodies and meshes looked at for the models of one file, one that many models show once
/// for each, and again for each thing a model hides.
pub const MAX_SHOWN: usize = 10_000_000;

/// The geometry of the parts that a model shows.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Shown {
    /// The bodies, in the order of the product tree.
    pub bodies: Vec<ShownBody>,
    /// The meshes, by their places in [`ProductTree::meshes`](crate::ProductTree::meshes), of
    /// alternative shapes too.
    pub meshes: Vec<usize>,
}

/// A body a view shows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ShownBody {
    /// The body, by entity id.
    pub entity: u64,
    /// Where it is: its place in [`ProductTree::placed`](crate::ProductTree::placed). None for a
    /// file without a product structure.
    pub placed: Option<usize>,
    /// The body as built: its place among those given. None where it did not build.
    pub built: Option<usize>,
}

impl Views {
    /// The bodies and meshes each model shows, by the model's entity id, of the file `ex` that `read` and
    /// `built` ([`Import::built`](crate::Import::built), or none of them) are of too:
    ///
    /// - those a representation it maps lists, itself or by a mapped item (§9.4.2.1);
    /// - where that is a part's own shape and lists none itself, those of the representations
    ///   related to it, which are all of the part's; and where it is an assembly's, all of its
    ///   components' (§9.4.2.3);
    /// - without those hidden by an override of it or of a global model of the same part, or by
    ///   an `INVISIBILITY` of the whole file.
    ///
    /// A part that is used several times is shown in its first use: every use looks the same.
    /// Its construction geometry is shown only where the model's representations list it: the
    /// meshes, as a body of it is none of the part's. Its alternative shapes are not looked at. A
    /// model that maps no representation says nothing of geometry, as the views of AP203 files
    /// do not, and is not here; nor is one past [`MAX_SHOWN`].
    #[must_use]
    pub fn shown(&self, ex: &Exchange, read: &Imported, built: &[Built]) -> BTreeMap<u64, Shown> {
        let tree = &read.products;
        let shapes = Shapes::new(ex);
        // The definition a representation is the shape of, itself: the whole part with its
        // components, and not one of its representations.
        let whole = |rep: u64| definition_of(ex, shapes.itself(rep)?);
        let invisible = crate::presentation::presentation(ex).invisible;
        let mut place: BTreeMap<u64, usize> = BTreeMap::new();
        for (k, b) in built.iter().enumerate() {
            place.entry(b.entity).or_insert(k);
        }
        let mut globals: BTreeMap<Option<u64>, Vec<&Override>> = BTreeMap::new();
        for m in self.models.iter().filter(|m| m.global) {
            globals.entry(m.shape).or_default().extend(&m.overrides);
        }
        // The first use of each part.
        let mut uses: BTreeMap<u64, Option<usize>> = BTreeMap::new();
        let mut left = MAX_SHOWN;
        let mut out = BTreeMap::new();
        // A body or mapped item is listed again for each model that maps it.
        let listed = |rep: u64| {
            let p = ex.get(rep).and_then(representation_params);
            p.and_then(|p| p.get(1)?.as_list()).unwrap_or(&[])
        };
        let bodies = read.bodies.iter().map(|b| b.entity);
        let is_body: BTreeSet<u64> = bodies.chain(read.meshes.iter().map(|m| m.entity)).collect();
        // The mapped items that place a body or mesh of the part's own (not a component).
        let bodies = tree.placed.iter().filter_map(|p| p.mapped_by.first());
        let meshes = tree.meshes.iter().filter_map(|p| p.mapped_by.first());
        let places: BTreeSet<u64> = bodies.chain(meshes).copied().collect();
        for model in &self.models {
            if model.representations.is_empty() {
                continue;
            }
            let of_global = globals.get(&model.shape).filter(|_| !model.global);
            let hidden: Vec<&Override> = model
                .overrides
                .iter()
                .chain(of_global.into_iter().flatten().copied())
                .filter(|o| o.hidden)
                .collect();
            let items = model.representations.iter().map(|r| listed(*r).len());
            let placed = (tree.placed.len() + tree.meshes.len()).max(read.bodies.len());
            let work = placed.saturating_mul(1 + hidden.len());
            let Some(less) = left.checked_sub(work.saturating_add(items.sum())) else {
                break;
            };
            left = less;
            let root = model.shape.and_then(|s| {
                *uses
                    .entry(s)
                    .or_insert_with(|| instances_of(ex, s, tree).first().copied())
            });
            let shown = |entity: u64, placed: Option<usize>| ShownBody {
                entity,
                placed,
                built: place.get(&entity).copied(),
            };
            let seen = |body: u64| !invisible.contains(&body);
            // The bodies and meshes the representations list, and the mapped items of them.
            let mut bodies_of: BTreeSet<u64> = BTreeSet::new();
            // The parts whose own shape is mapped, and those of them that list no body there.
            let (mut assemblies, mut related) = (BTreeSet::new(), BTreeSet::new());
            for &rep in &model.representations {
                let items = listed(rep).iter().filter_map(Param::as_ref_id);
                let mut lists = false;
                for item in items.filter(|i| is_body.contains(i) || places.contains(i)) {
                    bodies_of.insert(item);
                    lists = true;
                }
                if let Some(shape) = shapes.itself(rep) {
                    assemblies.extend(definition_of(ex, shape));
                    if !lists {
                        related.insert(shape);
                    }
                }
            }
            let mapped_here = |item: u64, by: &[u64]| {
                bodies_of.contains(&item) || by.first().is_some_and(|m| bodies_of.contains(m))
            };
            let out_of_view = |item: u64, representation: u64, by: &[u64], way: &Way| {
                let mapped = mapped_here(item, by)
                    || shapes
                        .of(representation)
                        .is_some_and(|s| related.contains(&s))
                    || way.within(&assemblies);
                !mapped
                    || !seen(item)
                    || !by.iter().all(|m| seen(*m))
                    || hidden
                        .iter()
                        .any(|o| hides(o, &whole, [item, representation], way))
            };
            let shown = if let Some(root) = root {
                let of = Below { tree, root };
                let is = |item, representation, by: &[u64], instance| {
                    let way = of.way(instance);
                    way.is_some_and(|way| !out_of_view(item, representation, by, &way))
                };
                let bodies = tree.placed.iter().enumerate();
                let meshes = tree.meshes.iter().enumerate();
                Shown {
                    bodies: bodies
                        .filter(|(_, p)| is(p.body, p.representation, &p.mapped_by, p.instance))
                        .map(|(k, p)| shown(p.body, Some(k)))
                        .collect(),
                    // A sketch is no part of the shape: a view shows it where it lists it itself.
                    meshes: meshes
                        .filter(|(_, p)| !p.construction || mapped_here(p.mesh, &p.mapped_by))
                        .filter(|(_, p)| is(p.mesh, p.representation, &p.mapped_by, p.instance))
                        .map(|(k, _)| k)
                        .collect(),
                }
            } else {
                // No product structure says where they are.
                let bodies = read.bodies.iter().map(|b| b.entity);
                let hides = |o: &&&Override| model.representations.contains(&o.item);
                let of_hidden: BTreeSet<u64> = hidden
                    .iter()
                    .filter(hides)
                    .flat_map(|o| listed(o.item).iter().filter_map(Param::as_ref_id))
                    .collect();
                Shown {
                    bodies: bodies
                        .filter(|b| bodies_of.contains(b) && seen(*b))
                        .filter(|b| !of_hidden.contains(b) && !hidden.iter().any(|o| o.item == *b))
                        .map(|b| shown(b, None))
                        .collect(),
                    meshes: Vec::new(),
                }
            };
            out.insert(model.entity, shown);
        }
        out
    }
}

/// The uses in the product tree below one of them.
struct Below<'a> {
    tree: &'a ProductTree,
    root: usize,
}

/// The way from the root to an instance.
#[derive(Default)]
struct Way {
    /// The occurrences on it, the outermost first.
    occurrences: Vec<u64>,
    /// The definitions of the instances on it, the root's first and its own last: one more.
    definitions: Vec<u64>,
}

impl Below<'_> {
    /// The way to `instance`; `None` where it is not below the root.
    fn way(&self, instance: usize) -> Option<Way> {
        let mut out = Way::default();
        let mut at = instance;
        loop {
            let i = self.tree.instances.get(at)?;
            out.definitions
                .push(self.tree.parts.get(i.part)?.definition);
            if at == self.root {
                break;
            }
            out.occurrences.push(i.by.as_ref()?.entity);
            at = i.parent?;
        }
        out.occurrences.reverse();
        out.definitions.reverse();
        Some(out)
    }
}

impl Way {
    /// Whether one of `assemblies` is above the end of it.
    fn within(&self, assemblies: &BTreeSet<u64>) -> bool {
        let above = self.definitions.iter().take(self.occurrences.len());
        above.into_iter().any(|d| assemblies.contains(d))
    }
}

/// Whether `o` hides the body or mesh `of`, with the representation that lists it, at the end of
/// `way`: it is one of the two at that place, or the shape of a component on the way there.
fn hides(o: &Override, whole: &impl Fn(u64) -> Option<u64>, of: [u64; 2], way: &Way) -> bool {
    let Some(to) = o
        .occurrences
        .as_ref()
        .filter(|to| way.occurrences.starts_with(to))
    else {
        return false;
    };
    let there = to.len() == way.occurrences.len();
    let component = way.definitions.get(to.len()).copied();
    there && of.contains(&o.item) || component.is_some() && whole(o.item) == component
}
