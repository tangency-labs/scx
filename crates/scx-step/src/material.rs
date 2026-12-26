// Written for solidcorex (row PF4945). Ports the pin's `solidcore_step::material` (#25702).
//! The physical materials a STEP file states for its parts (the CAx-IF recommended practices for
//! material identification and density, "material as property", their section 4): a material's
//! name and its density, which the writing system adds so that a reader can weigh what it built.
//! [`read`] takes them from the parsed [`Exchange`], the density in grams per cubic centimetre;
//! [`crate::write`] writes them ([`crate::write::Material`]).
//!
//! A material is stated by `PROPERTY_DEFINITION`s named `material property`, each with a
//! `PROPERTY_DEFINITION_REPRESENTATION` that gives a representation of its values:
//! - a `DESCRIPTIVE_REPRESENTATION_ITEM`, whose description is the material's name and whose name
//!   is its id (the name is the id when the description is empty);
//! - a `MEASURE_REPRESENTATION_ITEM` whose unit is a `DERIVED_UNIT` of a mass unit to the power 1
//!   and length units to the powers -3 in all: the density, in that unit.
//!
//! The name and the density usually come in two properties of the same definition. A property is
//! of a part: its `PRODUCT_DEFINITION` or that definition's `PRODUCT_DEFINITION_SHAPE`; or of some
//! of its solids: a `SHAPE_ASPECT` whose own shape (a `PROPERTY_DEFINITION` of the aspect) a
//! `SHAPE_DEFINITION_REPRESENTATION` gives as a representation of those solids. One of an
//! occurrence, its `NEXT_ASSEMBLY_USAGE_OCCURRENCE` or that one's `PRODUCT_DEFINITION_SHAPE`, says
//! nothing of the part, so [`read`] leaves it out and [`occurrences`] gives it.
//!
//! A material may also be a product of its own ([`products`]), which the part is made from: a
//! `MAKE_FROM_USAGE_OPTION` from the part's `PRODUCT_DEFINITION` to the material's (the PDM schema
//! usage guide 4.3, section 4.5.3; the CAx-IF recommended practices for composite materials 4.4,
//! section 3.1.3). It is given as the part's material, under the name its own properties state or
//! else the product's; what a property states of the part itself goes before it.
//!
//! A density in a unit whose size is not stated is not read. Nothing here fails: what is not a
//! material the reader can read is not one.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::fmath;
use scx_p21::exchange::{Exchange, InIdOrder, Instance, Param};
use scx_p21::product::representation_params;
use scx_p21::units;

use crate::attributes::filled;

/// The name every material property carries.
pub(crate) const NAME: &str = "material property";

/// The categories of a product that is a material: the PDM schema usage guide's, and the stock
/// materials of the composite materials practice (its section 3.1.3.1), with a space for `_`.
const CATEGORIES: [&str; 8] = [
    "raw material",
    "isotropic material",
    "anisotropic material",
    "filament assembly",
    "discontinuous fiber assembly",
    "braided assembly",
    "woven assembly",
    "stock core",
];

/// The relations of an assembly to a component, as the product reader has them
/// ([`scx_p21::product::OccurrenceKind`]).
const ASSEMBLY: [&str; 4] = [
    "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
    "ASSEMBLY_COMPONENT_USAGE",
    "QUANTIFIED_ASSEMBLY_COMPONENT_USAGE",
    "SPECIFIED_HIGHER_USAGE_OCCURRENCE",
];

/// The items of aspects read in all, for each entity of the file: a file whose aspects each list
/// solids of their own needs one, and many aspects may share one long list.
const ITEMS_PER_ENTITY: usize = 4;

/// The most bytes of a material's name, as many as [`crate::attributes`] reads of a text: each part
/// that shares a material has its name once more.
const MAX_NAME: usize = 4096;

/// What a material property is about.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Target {
    /// A part: its `PRODUCT_DEFINITION` (entity id), every body of it.
    Definition(u64),
    /// Some of a part's solids: the `PRODUCT_DEFINITION` whose shape the `SHAPE_ASPECT` is of
    /// (`None` when it is not of a part's shape), and the items (entity ids) the aspect's
    /// representations list. The material is theirs where that part holds them, not where
    /// another part shares them.
    Items {
        /// The part whose shape the aspect is of.
        definition: Option<u64>,
        /// The items the aspect's shape lists.
        items: Vec<u64>,
    },
}

/// A material a file states, by what it is about.
#[derive(Clone, Debug, PartialEq)]
pub struct Stated {
    /// What it is about.
    pub target: Target,
    /// The material's name; `None` when the file gives only a density, or the name is too long.
    pub name: Option<String>,
    /// Its density in grams per cubic centimetre; `None` when the file gives only a name.
    pub density: Option<f64>,
    /// The file gives a name here of more than 4,096 bytes, which is not in [`Self::name`]. Which
    /// material it is is not known, so what is missing here is not to be taken from elsewhere.
    pub name_too_long: bool,
}

/// A material one occurrence of a part has, and no other.
#[derive(Clone, Debug, PartialEq)]
pub struct OnOccurrence {
    /// Its `NEXT_ASSEMBLY_USAGE_OCCURRENCE` (entity id), as [`Use::entity`](crate::Use::entity).
    pub occurrence: u64,
    /// The material's name; `None` when the file gives only a density, or the name is too long.
    pub name: Option<String>,
    /// Its density in grams per cubic centimetre; `None` when the file gives only a name.
    pub density: Option<f64>,
    /// As [`Stated::name_too_long`]: the part's own material does not stand in for it.
    pub name_too_long: bool,
}

/// Every material the file states, one per target, in the order of the first
/// `PROPERTY_DEFINITION_REPRESENTATION` of each; a target's name and density come from its first
/// property that gives each. First means lowest id, over all DATA sections as one
/// ([`Exchange::in_id_order`], the pin's one map): where the file is split, a section's place
/// does not change which statement wins. The parts whose material is a product alone come last, in
/// id order. A material of one occurrence is not among these ([`occurrences`]).
///
/// A part takes what its own properties do not state from the product it is made from. Of several
/// the one of the lowest ranking counts; one without a ranking comes after all that have one. Of
/// those ranked alike a material goes before a casting or another part, and among materials the
/// usage of the lowest id counts. Where a casting is ranked before every material the part has none
/// from there: its material is the casting's, which is not followed.
///
/// Many aspects may share one long list of solids. So the lists of all aspects together are read
/// up to four items for each entity of the file; the material of an aspect whose list goes past
/// that is not given. Nor is a name of more than 4,096 bytes: [`Stated::name_too_long`] says so, the
/// density beside it is given, and the part takes nothing from a product. Where it is the
/// product's material whose name is too long, a part with no name of its own is given the
/// product's label or id in its place, and a part with one takes nothing from there.
#[must_use]
pub fn read(ex: &Exchange) -> Vec<Stated> {
    let all = ex.in_id_order();
    let mut stated = properties(ex);
    let made_from = MadeFrom::new(ex, &all, &stated);
    let of_parts: BTreeMap<u64, usize> = stated
        .iter()
        .enumerate()
        .filter_map(|(at, s)| match s.target {
            Target::Definition(id) => Some((id, at)),
            Target::Items { .. } => None,
        })
        .collect();
    // The name of each product, looked through once: many parts may be made from it.
    let mut names: BTreeMap<u64, (Option<&str>, bool)> = BTreeMap::new();
    for (&part, &material) in &made_from.parts {
        let own = of_parts.get(&material).and_then(|&at| stated.get(at));
        let mut name = own.and_then(|s| s.name.clone());
        let mut source_too_long = own.is_some_and(|s| s.name_too_long);
        if name.is_none()
            && let Some(product) = product(ex, material)
        {
            let (given, too_long) = *names
                .entry(product)
                .or_insert_with(|| product_name(ex, product));
            name = given.map(str::to_owned);
            source_too_long |= too_long;
        }
        // The product's label or id is then there to show, and is not the material's name.
        let name_too_long = source_too_long && name.is_none();
        let density = own.and_then(|s| s.density);
        match of_parts.get(&part).and_then(|&at| stated.get_mut(at)) {
            // For all that is known the part's own name is that of another material.
            Some(s) if s.name_too_long => {}
            // Another material's density is not the part's, and a name that is too long is not the
            // part's own, whatever its product is called.
            Some(s) if s.name.is_none() || (!source_too_long && s.name == name) => {
                s.name_too_long = s.name.is_none() && name_too_long;
                s.name = s.name.take().or(name);
                s.density = s.density.or(density);
            }
            Some(_) => {}
            None if name.is_none() && density.is_none() && !name_too_long => {}
            None => stated.push(Stated {
                target: Target::Definition(part),
                name,
                density,
                name_too_long,
            }),
        }
    }
    stated
}

/// The products of the file that are materials and no parts, each its `PRODUCT_DEFINITION`, in id
/// order. An import has each among its parts all the same; a caller that leaves them out of its
/// tree loses no body and no component.
///
/// A material is in a category that says so (`raw material`, or one of the composite materials
/// practice such as `isotropic_material`), or a part is made from it and it states a material
/// property. One with a shape, or that an assembly has as a component or is itself, is not listed:
/// of those in such a category [`read`] still gives the material to the parts made from them, and
/// any other is a part, such as a casting. A shape in a file of its own is not asked for: a caller
/// looks at [`Part::external_files`](crate::Part::external_files) for that.
#[must_use]
pub fn products(ex: &Exchange) -> Vec<u64> {
    let all = ex.in_id_order();
    let stated = properties(ex);
    let MadeFrom {
        materials, present, ..
    } = MadeFrom::new(ex, &all, &stated);
    materials.difference(&present).copied().collect()
}

/// The materials the file states of one occurrence each, in the order [`read`] gives those of
/// parts. There such a material goes before the part's own.
#[must_use]
pub fn occurrences(ex: &Exchange) -> Vec<OnOccurrence> {
    Gather::new(ex, |found, of| occurrence(found.ex, of))
        .stated()
        .into_iter()
        .map(|(occurrence, m)| OnOccurrence {
            occurrence,
            name: m.name,
            density: m.density,
            name_too_long: m.name_too_long,
        })
        .collect()
}

/// The materials that are products, and the parts made from them.
struct MadeFrom {
    /// The `PRODUCT_DEFINITION`s that are materials.
    materials: BTreeSet<u64>,
    /// The `PRODUCT_DEFINITION`s that have a shape or are in an assembly, as the whole or as a
    /// component.
    present: BTreeSet<u64>,
    /// Each part made from one: its `PRODUCT_DEFINITION` with the material's.
    parts: BTreeMap<u64, u64>,
}

impl MadeFrom {
    fn new(ex: &Exchange, all: &InIdOrder<'_>, stated: &[Stated]) -> Self {
        let reference = |p: &[Param], at: usize| p.get(at).and_then(Param::as_ref_id);
        let mut categorised = BTreeSet::new();
        let mut present = BTreeSet::new();
        // Of each usage in id order: the part, its ranking, what it is made from.
        let mut usages = Vec::new();
        for (_, e) in all.iter() {
            // What a complex instance inherits is in the supertype's record, before its own.
            if let Some(p) = e.record("PRODUCT_RELATED_PRODUCT_CATEGORY") {
                let inherited = e.record("PRODUCT_CATEGORY").unwrap_or(p);
                let name = inherited.first().and_then(Param::as_str).unwrap_or("");
                if is_material(name) {
                    let products = p.last().and_then(Param::as_list).unwrap_or(&[]);
                    categorised.extend(products.iter().filter_map(Param::as_ref_id));
                }
            } else if let Some(p) = shape_link(e) {
                present.extend(reference(p, 0).and_then(|shape| shaped_part(ex, shape)));
            } else if ASSEMBLY.iter().any(|name| e.has(name)) {
                let relates = e.record("PRODUCT_DEFINITION_RELATIONSHIP");
                let relates = relates.unwrap_or_else(|| e.params());
                present.extend([3, 4].into_iter().filter_map(|at| reference(relates, at)));
            } else if let Some(p) = e.record("MAKE_FROM_USAGE_OPTION") {
                let (relates, own) = match e.record("PRODUCT_DEFINITION_RELATIONSHIP") {
                    Some(relates) => (relates, p),
                    None => (p, p.get(5..).unwrap_or(&[])),
                };
                if let (Some(made), Some(from)) = (reference(relates, 3), reference(relates, 4)) {
                    let ranking = own.first().and_then(Param::as_i64).unwrap_or(i64::MAX);
                    usages.push((made, ranking, from));
                }
            }
        }
        let mut materials = BTreeSet::new();
        for (id, _) in all.iter() {
            if part(ex, id) == Some(id) && product(ex, id).is_some_and(|p| categorised.contains(&p))
            {
                materials.insert(id);
            }
        }
        let with_property: BTreeSet<u64> = stated
            .iter()
            .filter_map(|s| match s.target {
                Target::Definition(id) => Some(id),
                Target::Items { .. } => None,
            })
            .collect();
        let bare = |id: &u64| with_property.contains(id) && !present.contains(id);
        materials.extend(usages.iter().map(|u| u.2).filter(bare));
        let is_part = |id: u64| part(ex, id) == Some(id);
        usages.retain(|&(made, _, from)| {
            made != from && !materials.contains(&made) && is_part(made) && is_part(from)
        });
        // The most preferred of a part's, a lower ranking; of equal ones a material, the first.
        usages.sort_by_key(|(made, ranking, from)| (*made, *ranking, !materials.contains(from)));
        usages.dedup_by_key(|u| u.0);
        usages.retain(|(_, _, from)| materials.contains(from));
        Self {
            materials,
            present,
            parts: usages.into_iter().map(|(made, _, of)| (made, of)).collect(),
        }
    }
}

/// Whether a product category named `name` is one of a material ([`CATEGORIES`]).
fn is_material(name: &str) -> bool {
    let same = |a: &str| {
        let bytes = name.trim().bytes().map(|b| match b {
            b'_' => b' ',
            b => b.to_ascii_lowercase(),
        });
        bytes.eq(a.bytes())
    };
    CATEGORIES.into_iter().any(same)
}

/// The `PRODUCT` of `PRODUCT_DEFINITION` `#definition`.
fn product(ex: &Exchange, definition: u64) -> Option<u64> {
    // A complex instance has them in the supertype's record.
    let next = |id: u64, record: &str| {
        let e = ex.get(id)?;
        let p = e.record(record).unwrap_or_else(|| e.params());
        p.get(2)?.as_ref_id()
    };
    let formation = next(definition, "PRODUCT_DEFINITION")?;
    next(formation, "PRODUCT_DEFINITION_FORMATION")
}

/// The name of `PRODUCT` `#product`, or its id where it has none or one past [`MAX_NAME`]; and
/// whether the first it has of the two is past it.
fn product_name(ex: &Exchange, product: u64) -> (Option<&str>, bool) {
    let p = ex.get(product).and_then(|e| e.record("PRODUCT"));
    let text = |at: usize| {
        p?.get(at)?
            .as_str()
            .map(str::trim)
            .filter(|t| !t.is_empty())
    };
    let texts = [text(1), text(0)];
    let mut given = texts.into_iter().flatten();
    let too_long = given.clone().next().is_some_and(|t| t.len() > MAX_NAME);
    (given.find(|t| t.len() <= MAX_NAME), too_long)
}

/// The materials that properties state of parts and their solids, as [`read`] gives them.
fn properties(ex: &Exchange) -> Vec<Stated> {
    Gather::new(ex, Gather::part_or_solids)
        .stated()
        .into_iter()
        .map(|(target, m)| Stated {
            target,
            name: m.name,
            density: m.density,
            name_too_long: m.name_too_long,
        })
        .collect()
}

/// What of a file's properties [`read`] and [`occurrences`] give.
pub(crate) struct Given<'a> {
    of_parts: Gather<'a, Target>,
    of_occurrences: Gather<'a, u64>,
}

impl<'a> Given<'a> {
    pub(crate) fn new(ex: &'a Exchange) -> Self {
        Self {
            of_parts: Gather::new(ex, Gather::part_or_solids),
            of_occurrences: Gather::new(ex, |found, of| occurrence(found.ex, of)),
        }
    }

    /// Whether they give every value of the `PROPERTY_DEFINITION` `#property`: each is its target's
    /// name or density, or says the same again. Not so for one with another name than the target's
    /// or with one that is too long, with a value that is neither, or of a target that is none, or
    /// whose solids [`read`] does not come to.
    pub(crate) fn whole(&self, property: u64) -> bool {
        let all = |given: &BTreeMap<u64, bool>| given.get(&property) == Some(&true);
        all(&self.of_parts.given) || all(&self.of_occurrences.given)
    }

    /// Whether they give the value that item `#item` of that property says, whatever else it has.
    pub(crate) fn says(&self, property: u64, item: u64) -> bool {
        self.of_parts.says(property, item) || self.of_occurrences.says(property, item)
    }
}

/// What the file states of a target.
struct Material {
    name: Option<String>,
    density: Option<f64>,
    name_too_long: bool,
}

/// What a target keeps of the values stated of it.
#[derive(Default)]
struct Kept {
    /// The first item with its name, also with one that is too long: a later one is another's.
    name: Option<u64>,
    /// Its density.
    density: Option<f64>,
    /// The place in id order of what gave the first of these; `None` when nothing did.
    first: Option<usize>,
}

/// What the items of a representation say of a material.
#[derive(Clone, Copy, Default)]
struct Said {
    /// The first name among them, as [`Gather::value`] gives it.
    name: Option<u64>,
    /// The first density.
    density: Option<f64>,
    /// Whether there are items, and each says that name or that density.
    whole: bool,
}

/// The materials of a file, gathered from its properties in id order, by what they are about.
struct Gather<'a, T> {
    ex: &'a Exchange,
    /// What a property of an entity is about, if it is one of these.
    target: fn(&mut Self, u64) -> Option<T>,
    /// Each aspect to the representations of its shape ([`aspect_shapes`]).
    shapes: BTreeMap<u64, Vec<u64>>,
    /// The items of aspects that may still be read.
    looks: usize,
    /// Each target to its place in `kept`.
    targets: BTreeMap<T, usize>,
    kept: Vec<Kept>,
    /// Each property of a material to whether every value of it is kept.
    given: BTreeMap<u64, bool>,
    /// What each property asked about is of, where it is a material's.
    properties: BTreeMap<u64, Option<u64>>,
    /// Each entity a property is of to the place of its target.
    places: BTreeMap<u64, Option<usize>>,
    /// Each name to the first item that gives it, but for those past [`MAX_NAME`].
    names: BTreeMap<&'a str, u64>,
    /// The items whose name is past [`MAX_NAME`].
    too_long: BTreeSet<u64>,
    /// Each item to the item in `names` and to its density.
    values: BTreeMap<u64, (Option<u64>, Option<f64>)>,
    /// Each representation to what its items say; `None` when it is not one.
    said: BTreeMap<u64, Option<Said>>,
    /// Each unit of a density to its size ([`grams_per_cm3`]).
    units: BTreeMap<u64, Option<(f64, f64)>>,
}

impl<'a, T: Ord> Gather<'a, T> {
    /// Gathers the materials of `ex` that are about a `target`.
    fn new(ex: &'a Exchange, target: fn(&mut Self, u64) -> Option<T>) -> Self {
        let all = ex.in_id_order();
        let mut out = Self {
            ex,
            target,
            shapes: aspect_shapes(ex, &all),
            looks: ex.len().saturating_mul(ITEMS_PER_ENTITY),
            targets: BTreeMap::new(),
            kept: Vec::new(),
            given: BTreeMap::new(),
            properties: BTreeMap::new(),
            places: BTreeMap::new(),
            names: BTreeMap::new(),
            too_long: BTreeSet::new(),
            values: BTreeMap::new(),
            said: BTreeMap::new(),
            units: BTreeMap::new(),
        };
        for (at, (_, e)) in all.iter().enumerate() {
            if let Some(link) = e.record("PROPERTY_DEFINITION_REPRESENTATION")
                && let Some(property) = link.first().and_then(Param::as_ref_id)
                && let Some(rep) = link.get(1).and_then(Param::as_ref_id)
                && let Some(of) = out.definition(property)
            {
                let all = out.link(at, of, rep);
                *out.given.entry(property).or_insert(true) &= all;
            }
        }
        out
    }

    /// Each target of which something is stated, with its material, in the order of the first
    /// statement of each.
    fn stated(self) -> Vec<(T, Material)> {
        // The name each kept item gives, not looked through again for each target that has it.
        let names: BTreeMap<u64, &str> = self.names.into_iter().map(|(n, id)| (id, n)).collect();
        let mut stated: Vec<(usize, _)> = self
            .targets
            .into_iter()
            .filter_map(|(target, place)| {
                let kept = self.kept.get(place)?;
                let name = kept.name.and_then(|item| names.get(&item));
                let material = Material {
                    name: name.map(|name| (*name).to_owned()),
                    density: kept.density,
                    name_too_long: kept.name.is_some_and(|item| self.too_long.contains(&item)),
                };
                Some((kept.first?, (target, material)))
            })
            .collect();
        stated.sort_unstable_by_key(|(first, _)| *first);
        stated.into_iter().map(|(_, s)| s).collect()
    }

    /// Whether item `#item` of property `#property` says the name or the density that is kept of
    /// what the property is of.
    fn says(&self, property: u64, item: u64) -> bool {
        let of = self.properties.get(&property).copied().flatten();
        let place = of.and_then(|of| self.places.get(&of).copied().flatten());
        let kept = place.and_then(|place| self.kept.get(place));
        let (Some(kept), Some(&(name, density))) = (kept, self.values.get(&item)) else {
            return false;
        };
        let named = name.is_some_and(|name| !self.too_long.contains(&name));
        (named && name == kept.name) || (density.is_some() && density == kept.density)
    }

    /// What property `#id` is of, where it is a material's.
    fn definition(&mut self, id: u64) -> Option<u64> {
        let ex = self.ex;
        *self.properties.entry(id).or_insert_with(|| {
            let p = ex.get(id)?.record("PROPERTY_DEFINITION")?;
            let name = p.first().and_then(Param::as_str)?;
            let of = p.get(2).and_then(Param::as_ref_id)?;
            name.trim().eq_ignore_ascii_case(NAME).then_some(of)
        })
    }

    /// Takes the values representation `#rep` gives of `#of`, the property's link being the one at
    /// `at` in id order; whether the target keeps every one.
    fn link(&mut self, at: usize, of: u64, rep: u64) -> bool {
        let Some(place) = self.place(of) else {
            return false;
        };
        let Some(said) = self.said(rep) else {
            return false;
        };
        let Some(kept) = self
            .kept
            .get_mut(place)
            .filter(|_| said.name.is_some() || said.density.is_some())
        else {
            return false;
        };
        kept.first.get_or_insert(at);
        keep(&mut kept.name, said.name) & keep(&mut kept.density, said.density) & said.whole
    }

    /// What the items of representation `#rep` say, looked through once: many properties may share
    /// it.
    fn said(&mut self, rep: u64) -> Option<Said> {
        if let Some(said) = self.said.get(&rep) {
            return *said;
        }
        let said = self.ex.get(rep).and_then(listed).map(|items| {
            let mut said = Said {
                whole: !items.is_empty(),
                ..Said::default()
            };
            for item in items {
                let (name, density) = item.as_ref_id().map_or((None, None), |id| self.value(id));
                said.whole &= (name.is_some() || density.is_some())
                    & name.is_none_or(|item| !self.too_long.contains(&item))
                    & keep(&mut said.name, name)
                    & keep(&mut said.density, density);
            }
            said
        });
        self.said.insert(rep, said);
        said
    }

    /// The place of the target `#of` stands for, if it is one.
    fn place(&mut self, of: u64) -> Option<usize> {
        if let Some(place) = self.places.get(&of) {
            return *place;
        }
        let place = (self.target)(self, of).map(|target| {
            let next = self.kept.len();
            let place = *self.targets.entry(target).or_insert(next);
            if place == next {
                self.kept.push(Kept::default());
            }
            place
        });
        self.places.insert(of, place);
        place
    }

    /// The name item `#id` gives, as the first item that gives it (itself, for one past
    /// [`MAX_NAME`]), and the density, in grams per
    /// cubic centimetre: that of a `MEASURE_REPRESENTATION_ITEM` whose unit is a density
    /// ([`grams_per_cm3`]) and whose value is a finite number above 0.
    fn value(&mut self, id: u64) -> (Option<u64>, Option<f64>) {
        if let Some(value) = self.values.get(&id) {
            return *value;
        }
        let ex = self.ex;
        let name = material_name(ex, id).map(|name| {
            if name.len() > MAX_NAME {
                self.too_long.insert(id);
                return id;
            }
            *self.names.entry(name).or_insert(id)
        });
        let density = measure(ex, id).and_then(|(value, unit)| {
            let size = self
                .units
                .entry(unit)
                .or_insert_with(|| grams_per_cm3(ex, unit));
            let (above, below) = (*size)?;
            let v = value.as_f64()? * above / below;
            (v.is_finite() && v > 0.0).then_some(v)
        });
        self.values.insert(id, (name, density));
        (name, density)
    }
}

impl Gather<'_, Target> {
    /// The part or the solids a property of `#of` is about.
    fn part_or_solids(&mut self, of: u64) -> Option<Target> {
        let ex = self.ex;
        if let Some(definition) = part(ex, of) {
            return Some(Target::Definition(definition));
        }
        let (mut items, mut seen) = (Vec::new(), BTreeSet::new());
        for rep in self.shapes.get(&of).cloned()? {
            let Some(list) = ex.get(rep).and_then(listed) else {
                continue;
            };
            self.looks = self.looks.checked_sub(list.len())?;
            let ids = list.iter().filter_map(Param::as_ref_id);
            items.extend(ids.filter(|&id| seen.insert(id)));
        }
        let definition = ex
            .get(of)
            .and_then(|e| e.record("SHAPE_ASPECT"))
            .and_then(|a| a.get(2))
            .and_then(Param::as_ref_id);
        (!items.is_empty()).then(|| Target::Items {
            definition: definition.and_then(|d| part(ex, d)),
            items,
        })
    }
}

/// Keeps `value` where nothing is kept yet; whether what is kept says the same.
fn keep<T: Copy + PartialEq>(kept: &mut Option<T>, value: Option<T>) -> bool {
    value.is_none_or(|value| *kept.get_or_insert(value) == value)
}

/// The list of items of representation `e`; `None` when it is not a representation.
fn listed(e: &Instance) -> Option<&[Param]> {
    representation_params(e)?.get(1)?.as_list()
}

/// The product definition `#id` is, or whose shape it is: a `PRODUCT_DEFINITION` itself, or a
/// `PRODUCT_DEFINITION_SHAPE` of one (not of an occurrence). `None` for anything else.
fn part(ex: &Exchange, id: u64) -> Option<u64> {
    let is_definition = |id: u64| {
        ex.get(id).is_some_and(|d| {
            d.has("PRODUCT_DEFINITION") || d.has("PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS")
        })
    };
    if is_definition(id) {
        return Some(id);
    }
    let definition = shape_of(ex.get(id)?)?;
    is_definition(definition).then_some(definition)
}

/// The part whose shape property `#id` of a `SHAPE_DEFINITION_REPRESENTATION` is: also a plain
/// `PROPERTY_DEFINITION` of the part, as the product reader has it ([`scx_p21::product::read`]).
fn shaped_part(ex: &Exchange, id: u64) -> Option<u64> {
    part(ex, id).or_else(|| {
        let p = ex.get(id)?.record("PROPERTY_DEFINITION")?;
        let of = p.get(2)?.as_ref_id()?;
        part(ex, of).filter(|part| *part == of)
    })
}

/// The occurrence `#id` is, or whose shape it is.
fn occurrence(ex: &Exchange, id: u64) -> Option<u64> {
    let is_occurrence = |id: &u64| {
        ex.get(*id)
            .is_some_and(|e| e.has("NEXT_ASSEMBLY_USAGE_OCCURRENCE"))
    };
    Some(id)
        .filter(is_occurrence)
        .or_else(|| shape_of(ex.get(id)?).filter(is_occurrence))
}

/// What `PRODUCT_DEFINITION_SHAPE` `e` is the shape of. A complex instance has it in the
/// supertype's record.
fn shape_of(e: &Instance) -> Option<u64> {
    let shape = Some(e).filter(|e| e.has("PRODUCT_DEFINITION_SHAPE"))?;
    filled(shape, ["PROPERTY_DEFINITION", "PRODUCT_DEFINITION_SHAPE"])?
        .get(2)?
        .as_ref_id()
}

/// The property and the representation that `SHAPE_DEFINITION_REPRESENTATION` `e` links.
fn shape_link(e: &Instance) -> Option<&[Param]> {
    let records = [
        "PROPERTY_DEFINITION_REPRESENTATION",
        "SHAPE_DEFINITION_REPRESENTATION",
    ];
    e.has("SHAPE_DEFINITION_REPRESENTATION")
        .then(|| filled(e, records))
        .flatten()
}

/// Each `SHAPE_ASPECT` with the representations of its shape: those a
/// `SHAPE_DEFINITION_REPRESENTATION` gives for a `PROPERTY_DEFINITION` of the aspect, in id
/// order (`all`, as [`read`] walks it).
fn aspect_shapes(ex: &Exchange, all: &InIdOrder<'_>) -> BTreeMap<u64, Vec<u64>> {
    let mut out: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    for (_, e) in all.iter() {
        let Some(link) = shape_link(e) else {
            continue;
        };
        let (Some(shape), Some(rep)) = (
            link.first().and_then(Param::as_ref_id),
            link.get(1).and_then(Param::as_ref_id),
        ) else {
            continue;
        };
        let aspect = ex
            .get(shape)
            .and_then(|e| e.record("PROPERTY_DEFINITION"))
            .and_then(|p| p.get(2))
            .and_then(Param::as_ref_id)
            .filter(|&aspect| ex.get(aspect).is_some_and(|e| e.has("SHAPE_ASPECT")));
        if let Some(aspect) = aspect {
            out.entry(aspect).or_default().push(rep);
        }
    }
    out
}

/// The material name item `#id` gives: a `DESCRIPTIVE_REPRESENTATION_ITEM`'s description, else
/// its name (the id), trimmed; `None` for anything else or a blank name.
fn material_name(ex: &Exchange, id: u64) -> Option<&str> {
    let e = ex.get(id)?;
    let item = e.record("DESCRIPTIVE_REPRESENTATION_ITEM")?;
    // A complex instance has its name in the supertype's record, and the description alone here.
    let (name, description) = match e.record("REPRESENTATION_ITEM") {
        Some(inherited) => (inherited.first(), item.first()),
        None => (item.first(), item.get(1)),
    };
    [description, name]
        .into_iter()
        .filter_map(|p| Some(p?.as_str()?.trim()))
        .find(|t| !t.is_empty())
}

/// The value and the unit of `MEASURE_REPRESENTATION_ITEM` `#id`.
fn measure(ex: &Exchange, id: u64) -> Option<(&Param, u64)> {
    let e = ex.get(id)?;
    let item = e.record("MEASURE_REPRESENTATION_ITEM")?;
    // A simple item is (name, value, unit); a complex one keeps its value and unit in
    // MEASURE_WITH_UNIT.
    let (value, unit) = if e.is_complex() {
        let measure = e.record("MEASURE_WITH_UNIT")?;
        (measure.first(), measure.get(1))
    } else {
        (item.get(1), item.get(2))
    };
    Some((value?, unit?.as_ref_id()?))
}

/// Grams per cubic centimetre in unit `#id`, as a quotient (above, below): a `DERIVED_UNIT` of one
/// mass unit to the power 1 and length units whose whole-number powers add up to -3. `None` for
/// any other unit, or one with a length whose size is not stated ([`units::length_mm`]).
///
/// The caller multiplies by `above` and then divides by `below`, so that a unit of whole
/// multiples (kilograms per cubic metre: 1000 g over 100³ cm³) scales a density without the
/// rounding of a power of a tenth: 7850 kg/m³ reads as the number 7.85 is.
fn grams_per_cm3(ex: &Exchange, id: u64) -> Option<(f64, f64)> {
    let elements = ex.get(id)?.record("DERIVED_UNIT")?.first()?.as_list()?;
    let (mut above, mut below, mut length, mut masses) = (1.0, 1.0, 0, 0);
    for element in elements {
        let p = ex
            .get(element.as_ref_id()?)?
            .record("DERIVED_UNIT_ELEMENT")?;
        let unit = p.first()?.as_ref_id()?;
        let exponent = p.get(1)?.as_i64().filter(|x| (-3..=3).contains(x))?;
        if let Some(grams) = units::grams(ex, unit) {
            if exponent != 1 {
                return None;
            }
            masses += 1;
            above *= grams;
        } else {
            let mm = units::length_mm(ex, unit)?;
            length += exponent;
            // The unit in centimetres (10 mm), to the power's size.
            let power = fmath::powi(mm / 10.0, i32::try_from(exponent.abs()).ok()?);
            if exponent < 0 {
                below *= power;
            } else {
                above *= power;
            }
        }
    }
    let fine = |x: f64| x.is_finite() && x > 0.0;
    (masses == 1 && length == -3 && fine(above) && fine(below)).then_some((above, below))
}

#[cfg(test)]
#[path = "material_tests.rs"]
mod tests;
