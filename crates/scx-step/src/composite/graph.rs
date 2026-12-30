// Written for solidcorex. Apache-2.0.
//! The records a composite part is spread over, indexed once: which definition uses which,
//! which is made from which, and the properties, shapes and categories of each. Every list is in
//! entity order, over all DATA sections as one.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::product::representation_params;

use super::instruction::{Rule, is_rule, rule};
use super::{OrientationKind, TableKind};

/// The tables of the practice.
const TABLES: [TableKind; 4] = [
    TableKind::Ply,
    TableKind::CompositeAssembly,
    TableKind::Thickness,
    TableKind::Percentage,
];

/// The tables' names before the second edition of AP209 (the practice's table 1, which spells
/// the last as `percentage_laminte_definition`; AP209 edition 1 has it right).
const OLD_TABLES: [&str; 5] = [
    "PLY_LAMINATE_DEFINITION",
    "COMPOSITE_ASSEMBLY_DEFINITION",
    "THICKNESS_LAMINATE_DEFINITION",
    "PERCENTAGE_LAMINATE_DEFINITION",
    "PERCENTAGE_LAMINTE_DEFINITION",
];

const SMEARED: &str = "SMEARED_MATERIAL_DEFINITION";

const SEQUENCES: [&str; 2] = [
    "PLY_LAMINATE_SEQUENCE_DEFINITION",
    "COMPOSITE_ASSEMBLY_SEQUENCE_DEFINITION",
];

/// The percentage ply's name in AP209 (a plain product definition in AP242).
const PERCENTAGE_PLY: [&str; 2] = ["PERCENTAGE_PLY_DEFINITION", "PERCENTAGE_PLY"];

const DEFINITIONS: [&str; 2] = [
    "PRODUCT_DEFINITION",
    "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS",
];

/// The kinds of angle the relationship `e` to a basis states, with its parameters: the subtypes
/// it is, both for a complex instance of both, else the general one.
fn oriented(e: &Instance) -> Option<([Option<OrientationKind>; 2], &[Param])> {
    let of = |kind: OrientationKind| record(e, kind.entity(), "REPRESENTATION_RELATIONSHIP");
    let (laid, draped) = (of(OrientationKind::Laid), of(OrientationKind::Draped));
    let kinds = [
        laid.map(|_| OrientationKind::Laid),
        draped.map(|_| OrientationKind::Draped),
    ];
    if let Some(p) = laid.or(draped) {
        return Some((kinds, p));
    }
    let general = OrientationKind::Unspecified;
    Some(([Some(general), None], of(general)?))
}

/// The kinds of occurrence of a component, as the product structure reads them: what a
/// `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` gives one is its place.
const OCCURRENCES: [&str; 6] = [
    "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
    "ASSEMBLY_COMPONENT_USAGE",
    "QUANTIFIED_ASSEMBLY_COMPONENT_USAGE",
    "SPECIFIED_HIGHER_USAGE_OCCURRENCE",
    "MULTI_LEVEL_REFERENCE_DESIGNATOR",
    "PROMISSORY_USAGE_OCCURRENCE",
];

/// The relationship of an instruction to the document that specifies it.
const RELATED: &str = "PRODUCT_DEFINITION_RELATIONSHIP";

const TRANSFORMED: &str = "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION";

/// The records that give a property its representation.
const REPRESENTED: [&str; 4] = [
    "PROPERTY_DEFINITION_REPRESENTATION",
    "SHAPE_DEFINITION_REPRESENTATION",
    "MATERIAL_PROPERTY_REPRESENTATION",
    "FEA_MATERIAL_PROPERTY_REPRESENTATION",
];

/// What a product definition is in a laminate table's structure.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Role {
    Table(TableKind),
    OldTable(&'static str),
    Smeared,
    Sequence,
    /// A plain `PRODUCT_DEFINITION`: a part, a ply, a core or a material.
    Plain,
    /// A `PERCENTAGE_PLY_DEFINITION`.
    PercentagePly,
}

/// The categories of the practice, as [`plain`] writes them: of a stock material (its section
/// 3.1.3.1), and of a layer (3.1.2).
const STOCK: [&str; 7] = [
    "isotropic material",
    "anisotropic material",
    "filament assembly",
    "discontinuous fiber assembly",
    "braided assembly",
    "woven assembly",
    "stock core",
];
const LAYER: [&str; 4] = [
    "processed core",
    "filament laminate",
    "ply laminate",
    "composite assembly",
];

/// The categories that say nothing of a material, as [`plain`] writes them.
const NO_MATERIAL: [&str; 2] = ["part", "ply"];

/// Whether `category`, given to a material, is not read back as its own ([`Categories::material`]).
pub(crate) fn no_material(category: &str) -> bool {
    NO_MATERIAL.contains(&plain(category).as_str())
}

/// What the categories of a product say. A file can put one product in any number of them.
#[derive(Debug, Default)]
pub(super) struct Categories<'a> {
    /// Those of a layer.
    layer: BTreeSet<&'static str>,
    /// It is in one of a stock material.
    pub stock: bool,
    /// As the file writes it, the first of a stock material, else the first that is not `part`
    /// or `ply`.
    pub material: Option<&'a str>,
    /// It is in the category `document`.
    pub document: bool,
}

impl<'a> Categories<'a> {
    /// Adds the category `name`, `plain` as [`plain`] writes it.
    fn add(&mut self, name: &'a str, plain: &str) {
        self.layer.extend(LAYER.iter().find(|n| **n == plain));
        let stock = STOCK.contains(&plain);
        let other = !NO_MATERIAL.contains(&plain) && !plain.is_empty();
        if (stock && !self.stock) || (other && self.material.is_none()) {
            self.material = Some(name);
        }
        self.stock |= stock;
        self.document |= plain == "document";
    }

    pub fn is(&self, layer: &str) -> bool {
        self.layer.contains(layer)
    }
}

/// A `NEXT_ASSEMBLY_USAGE_OCCURRENCE`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Usage<'a> {
    pub entity: u64,
    pub description: &'a str,
    /// `None` where it names none.
    pub child: Option<u64>,
}

/// A representation a property gives, and the property's name.
#[derive(Clone, Copy, Debug)]
pub(super) struct Property<'a> {
    /// The property (entity id), or the aspect that is given the representation itself.
    pub entity: u64,
    pub name: &'a str,
    pub representation: u64,
    /// Given by a `SHAPE_DEFINITION_REPRESENTATION`, rather than a general property.
    pub shape_definition: bool,
}

/// The relationship of a ply angle representation to its basis.
#[derive(Clone, Copy, Debug)]
pub(super) struct AngleLink {
    pub entity: u64,
    /// The kinds it states: one, or both subtypes.
    pub kinds: [Option<OrientationKind>; 2],
    pub basis: Option<u64>,
}

#[derive(Debug, Default)]
pub(super) struct Graph<'a> {
    /// The tables, read or not, and the smeared materials.
    pub tables: Vec<(u64, Role)>,
    /// The instructions for a region of a ply and what specifies them: product definitions,
    /// also in complex instances.
    pub rules: Vec<(u64, Rule)>,
    /// The `PRODUCT_DEFINITION_RELATIONSHIP`s of each instruction that is read, by entity id,
    /// each with the definition at its other end. `None` where it names none.
    pub related_to: BTreeMap<u64, Vec<(u64, Option<u64>)>>,
    /// Each definition's occurrences.
    pub below: BTreeMap<u64, Vec<Usage<'a>>>,
    /// Each definition's `MAKE_FROM_USAGE_OPTION`s: (ranking, what it is made from).
    pub made_from: BTreeMap<u64, Vec<(i64, u64)>>,
    /// The same relationships: (what is made, what from, entity id).
    makes: BTreeSet<(u64, u64, u64)>,
    /// The definitions made from each.
    pub made_into: BTreeMap<u64, Vec<u64>>,
    /// The plain definitions of each formation.
    pub of_formation: BTreeMap<u64, Vec<u64>>,
    /// The properties of anything; those of a definition's shape are the shape's.
    pub properties: BTreeMap<u64, Vec<Property<'a>>>,
    /// The `PRODUCT_DEFINITION_SHAPE`s of each definition.
    pub shapes: BTreeMap<u64, Vec<u64>>,
    /// The `SHAPE_ASPECT`s of each shape.
    pub aspects: BTreeMap<u64, Vec<u64>>,
    /// The categories of each product.
    pub categories: BTreeMap<u64, Categories<'a>>,
    /// The links to the bases of each ply angle representation.
    pub bases: BTreeMap<u64, Vec<AngleLink>>,
    /// The representations that list each `CURVE_11`.
    pub curve_11: BTreeMap<u64, Vec<u64>>,
    /// The relationships by a transformation, flat patterns apart, each with its two
    /// representations, and those of them that place a component in an assembly.
    moving: Vec<(u64, [Option<u64>; 2])>,
    placing: BTreeSet<u64>,
    /// The relationships without a transformation, each with its two representations.
    joining: Vec<(u64, u64, u64)>,
    /// The representations of the others: one of two stands in the other.
    pub moved: BTreeSet<u64>,
    /// The representations related to each without a transformation, but by a relationship that
    /// places a component: that does not say the two are one shape.
    pub related: BTreeMap<u64, Vec<u64>>,
}

/// The record `name` of `e`, whose attributes a complex instance keeps in `inherited`.
fn record<'a>(e: &'a Instance, name: &str, inherited: &str) -> Option<&'a [Param]> {
    let own = e.record(name)?;
    if e.is_complex() {
        e.record(inherited)
    } else {
        Some(own)
    }
}

fn reference(p: &[Param], index: usize) -> Option<u64> {
    p.get(index).and_then(Param::as_ref_id)
}

/// The longest text (bytes) that is trimmed or compared as a name of the practice: a file can
/// list one entity of a long name any number of times.
pub(super) const LONG: usize = 256;

pub(super) fn text(p: &[Param], index: usize) -> &str {
    let text = p.get(index).and_then(Param::as_str).unwrap_or("");
    if text.len() > LONG { text } else { text.trim() }
}

/// The name, description and shape of a `SHAPE_ASPECT`. The schema has over a hundred subtypes,
/// which a simple instance writes under its own name: one is told by its attributes, a name, a
/// description, a shape and whether it is on the product.
pub(super) fn aspect<'a>(ex: &Exchange, e: &'a Instance) -> Option<&'a [Param]> {
    if let Some(p) = e.record("SHAPE_ASPECT") {
        return Some(p);
    }
    let p = e.params();
    let shape = ex.get(reference(p, 2)?)?;
    let is = !e.is_complex()
        && shape.has("PRODUCT_DEFINITION_SHAPE")
        && p.first()?.as_str().is_some()
        && p.get(3)?.as_enum().is_some();
    is.then_some(p)
}

/// Whether the `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` of attributes `p` places a component, as
/// [`scx_p21::product::ProductStructure::placing`] has it: one that says it is of something other
/// than an occurrence does not.
fn of_occurrence(ex: &Exchange, p: &[Param]) -> bool {
    let shape = reference(p, 1).and_then(|s| ex.get(s));
    let of = shape.and_then(|e| {
        let own = ["PRODUCT_DEFINITION_SHAPE", "PROPERTY_DEFINITION"];
        let p = own
            .iter()
            .find_map(|n| record(e, n, "PROPERTY_DEFINITION"))?;
        ex.get(reference(p, 2)?)
    });
    of.is_none_or(|e| OCCURRENCES.iter().any(|n| e.has(n)))
}

/// The product of a formation, simple or complex.
pub(super) fn product_of(formation: &Instance) -> Option<u64> {
    let p = if formation.is_complex() {
        formation.record("PRODUCT_DEFINITION_FORMATION")?
    } else {
        formation.params()
    };
    reference(p, 2)
}

/// The name, items and context of a representation, the ones the practice adds included.
pub(super) fn representation(e: &Instance) -> Option<&[Param]> {
    representation_params(e).or_else(|| e.record("REINFORCEMENT_ORIENTATION_BASIS"))
}

/// The items (entity ids) of a representation.
pub(super) fn items(e: &Instance) -> impl Iterator<Item = u64> + '_ {
    representation(e)
        .and_then(|p| p.get(1))
        .and_then(Param::as_list)
        .unwrap_or_default()
        .iter()
        .filter_map(Param::as_ref_id)
}

/// `name` in lower case with its underscores as spaces: the practice writes `processed core` and
/// `processed_core` for one thing. A long name is none of the practice's, and no blank one.
pub(super) fn plain(name: &str) -> String {
    if name.len() > LONG {
        return "...".to_owned();
    }
    name.trim().to_ascii_lowercase().replace('_', " ")
}

/// What `e` is in a table's structure; `None` for anything but a product definition.
pub(super) fn role(e: &Instance) -> Option<Role> {
    if let Some(&t) = TABLES.iter().find(|t| e.has(t.entity())) {
        return Some(Role::Table(t));
    }
    if let Some(&t) = OLD_TABLES.iter().find(|t| e.has(t)) {
        return Some(Role::OldTable(t));
    }
    if e.has(SMEARED) {
        return Some(Role::Smeared);
    }
    if SEQUENCES.iter().any(|n| e.has(n)) {
        return Some(Role::Sequence);
    }
    if PERCENTAGE_PLY.iter().any(|n| e.has(n)) {
        return Some(Role::PercentagePly);
    }
    DEFINITIONS.iter().any(|n| e.has(n)).then_some(Role::Plain)
}

/// The attributes of a product definition of any kind: id, description, formation, context.
pub(super) fn definition(e: &Instance) -> &[Param] {
    if e.is_complex() {
        e.record("PRODUCT_DEFINITION").unwrap_or_default()
    } else {
        e.params()
    }
}

/// Whether the file has a laminate table under any of its names.
pub(super) fn any_table(ex: &Exchange) -> bool {
    any_composite(ex, false)
}

/// A reader can also report an orphan instruction when there is no table to filter from a part.
pub(super) fn any_composite(ex: &Exchange, include_rules: bool) -> bool {
    ex.instances().any(|(_, e)| {
        e.records().iter().any(|r| {
            TABLES.iter().any(|t| t.entity() == r.name)
                || OLD_TABLES.contains(&r.name.as_str())
                || r.name == SMEARED
        }) || (include_rules && is_rule(e))
    })
}

impl<'a> Graph<'a> {
    pub fn new(ex: &'a Exchange) -> Self {
        let mut g = Self::default();
        let mut property: BTreeMap<u64, (&str, u64)> = BTreeMap::new();
        let mut represented = Vec::new();
        let all = ex.in_id_order();
        for (id, e) in all.iter() {
            g.add(ex, id, e, &mut property, &mut represented);
        }
        let shape_of: BTreeMap<u64, u64> = g
            .shapes
            .iter()
            .flat_map(|(d, shapes)| shapes.iter().map(move |s| (*s, *d)))
            .collect();
        for (id, reps) in &g.moving {
            if !g.placing.contains(id) {
                g.moved.extend(reps.iter().flatten());
            }
        }
        for &(id, a, b) in &g.joining {
            if !g.placing.contains(&id) {
                g.related.entry(a).or_default().push(b);
                g.related.entry(b).or_default().push(a);
            }
        }
        for (p, representation, shape_definition) in represented {
            // One given to an aspect itself, with no property between, is the aspect's.
            let direct = || ex.get(p).and_then(|e| aspect(ex, e)).map(|_| ("", p));
            let Some((name, of)) = property.get(&p).copied().or_else(direct) else {
                continue;
            };
            // What a property of a product's shape states is the product's; only what
            // represents the shape itself (whose entry is its own) is a shape.
            let of = match shape_of.get(&of) {
                Some(&definition) if of != p => definition,
                _ => of,
            };
            g.properties.entry(of).or_default().push(Property {
                entity: p,
                name,
                representation,
                shape_definition,
            });
        }
        g
    }

    fn add(
        &mut self,
        ex: &'a Exchange,
        id: u64,
        e: &'a Instance,
        property: &mut BTreeMap<u64, (&'a str, u64)>,
        represented: &mut Vec<(u64, u64, bool)>,
    ) {
        if let Some(rule) = rule(e) {
            self.rules.push((id, rule));
        } else if let Some(role) = role(e) {
            if matches!(role, Role::Table(_) | Role::OldTable(_) | Role::Smeared) {
                self.tables.push((id, role));
            }
            if role == Role::Plain
                && let Some(f) = reference(definition(e), 2)
            {
                self.of_formation.entry(f).or_default().push(id);
            }
        } else if let Some(p) = record(
            e,
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
            "PRODUCT_DEFINITION_RELATIONSHIP",
        ) {
            // One that says no child is a layer the file does not say, and no layer less.
            if let Some(parent) = reference(p, 3) {
                let child = reference(p, 4);
                self.below.entry(parent).or_default().push(Usage {
                    entity: id,
                    description: text(p, 2),
                    child,
                });
            }
        } else if let Some(p) = record(
            e,
            "MAKE_FROM_USAGE_OPTION",
            "PRODUCT_DEFINITION_RELATIONSHIP",
        ) {
            let ranking = if e.is_complex() {
                e.record("MAKE_FROM_USAGE_OPTION").and_then(<[_]>::first)
            } else {
                p.get(5)
            };
            if let (Some(made), Some(from)) = (reference(p, 3), reference(p, 4)) {
                let ranking = ranking.and_then(Param::as_i64).unwrap_or(i64::MAX);
                self.made_from
                    .entry(made)
                    .or_default()
                    .push((ranking, from));
                self.made_into.entry(from).or_default().push(made);
                self.makes.insert((made, from, id));
            }
        } else if let Some(p) = record(e, RELATED, RELATED) {
            // Either end may be the instruction: the practice's figures do not say which.
            for (own, other) in [(3, 4), (4, 3)] {
                if let Some(of) = reference(p, own)
                    && let Some(Rule::Read(_)) = ex.get(of).and_then(rule)
                {
                    let link = (id, reference(p, other));
                    self.related_to.entry(of).or_default().push(link);
                }
            }
        } else if let Some(p) = record(e, "PRODUCT_RELATED_PRODUCT_CATEGORY", "PRODUCT_CATEGORY") {
            let products = if e.is_complex() {
                e.record("PRODUCT_RELATED_PRODUCT_CATEGORY")
                    .and_then(<[_]>::first)
            } else {
                p.get(2)
            };
            // One category can have any number of products.
            let (name, plain) = (text(p, 0), plain(text(p, 0)));
            for product in products.and_then(Param::as_list).unwrap_or_default() {
                if let Some(product) = product.as_ref_id() {
                    let of = self.categories.entry(product).or_default();
                    of.add(name, &plain);
                }
            }
        } else if let Some((kinds, p)) = oriented(e) {
            if let Some(angle) = reference(p, 3) {
                self.bases.entry(angle).or_default().push(AngleLink {
                    entity: id,
                    kinds,
                    basis: reference(p, 2),
                });
            }
        } else if let Some(p) = aspect(ex, e) {
            if let Some(shape) = reference(p, 2) {
                self.aspects.entry(shape).or_default().push(id);
            }
        } else if let Some(p) = REPRESENTED
            .iter()
            .find_map(|n| record(e, n, "PROPERTY_DEFINITION_REPRESENTATION"))
        {
            if let (Some(of), Some(rep)) = (reference(p, 0), reference(p, 1)) {
                represented.push((of, rep, e.has("SHAPE_DEFINITION_REPRESENTATION")));
            }
        } else if let Some(p) = [
            "PROPERTY_DEFINITION",
            "PRODUCT_DEFINITION_SHAPE",
            "MATERIAL_PROPERTY",
        ]
        .iter()
        .find_map(|n| record(e, n, "PROPERTY_DEFINITION"))
        {
            if let Some(of) = reference(p, 2) {
                // What represents a shape is the shape's, and no other property of the product.
                let shape = e.has("PRODUCT_DEFINITION_SHAPE");
                property.insert(id, (text(p, 0), if shape { id } else { of }));
                if shape {
                    self.shapes.entry(of).or_default().push(id);
                }
            }
        } else if let Some(p) = e.record("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
            if of_occurrence(ex, p) {
                self.placing.extend(reference(p, 0));
            }
        } else if let Some(p) = record(e, TRANSFORMED, "REPRESENTATION_RELATIONSHIP") {
            if !e.has("FLAT_PATTERN_PLY_REPRESENTATION_RELATIONSHIP") {
                let reps = [reference(p, 2), reference(p, 3)];
                self.moving.push((id, reps));
            }
        } else if let Some(p) = [
            "SHAPE_REPRESENTATION_RELATIONSHIP",
            "REPRESENTATION_RELATIONSHIP",
        ]
        .iter()
        .find_map(|n| record(e, n, "REPRESENTATION_RELATIONSHIP"))
        {
            if !e.has(TRANSFORMED)
                && let (Some(a), Some(b)) = (reference(p, 2), reference(p, 3))
            {
                self.joining.push((id, a, b));
            }
        } else {
            for item in items(e) {
                if ex.get(item).is_some_and(|i| i.has("CURVE_11")) {
                    let of = self.curve_11.entry(item).or_default();
                    if of.last() != Some(&id) {
                        of.push(id);
                    }
                }
            }
        }
    }

    /// The tables that are read, in entity order: not those under an old name or a smeared
    /// material, which are only listed.
    pub fn followed(&self) -> impl Iterator<Item = u64> + '_ {
        let read = self.tables.iter();
        read.filter(|t| matches!(t.1, Role::Table(_))).map(|t| t.0)
    }

    pub fn used_by(&self, definition: u64) -> &[Usage<'a>] {
        self.below.get(&definition).map_or(&[], Vec::as_slice)
    }

    pub fn properties_of(&self, id: u64) -> &[Property<'a>] {
        self.properties.get(&id).map_or(&[], Vec::as_slice)
    }

    /// The representations of the shape of definition `d` as properties give them, each with the
    /// `SHAPE_ASPECT` it is of (`None`: the whole shape).
    pub fn shapes_of(&self, d: u64) -> impl Iterator<Item = (Option<u64>, Property<'a>)> + '_ {
        self.shape_links(d).map(|(_, aspect, p)| (aspect, p))
    }

    /// Like `shapes_of`, retaining the product definition shape each link comes from.
    pub fn shape_links(
        &self,
        d: u64,
    ) -> impl Iterator<Item = (u64, Option<u64>, Property<'a>)> + '_ {
        let shapes = self.shapes.get(&d).map_or(&[][..], Vec::as_slice);
        shapes.iter().flat_map(move |&shape| {
            let aspects = self.aspects.get(&shape).map_or(&[][..], Vec::as_slice);
            let whole = self.properties_of(shape).iter();
            whole
                .map(move |p| (shape, None, *p))
                .chain(aspects.iter().flat_map(move |a| {
                    let of = self.properties_of(*a).iter();
                    of.map(move |p| (shape, Some(*a), *p))
                }))
        })
    }

    /// Whether the shape of definition `d` has an aspect, with a representation or without.
    pub fn has_aspect(&self, d: u64) -> bool {
        let mut shapes = self.shapes.get(&d).into_iter().flatten();
        shapes.any(|shape| self.aspects.contains_key(shape))
    }

    /// The relationships (entity ids) that say `made` is made from `from`.
    pub fn makes(&self, made: u64, from: u64) -> impl Iterator<Item = u64> + '_ {
        let all = self.makes.range((made, from, 0)..=(made, from, u64::MAX));
        all.map(|m| m.2)
    }

    /// What `d` is made from, first in rank first.
    pub fn sources(&self, d: u64) -> Vec<u64> {
        let mut from = self.made_from.get(&d).cloned().unwrap_or_default();
        // One made from the same thing twice says it once.
        let mut seen = BTreeSet::new();
        from.sort_by_key(|&(rank, _)| rank);
        from.retain(|&(_, id)| seen.insert(id));
        from.into_iter().map(|(_, id)| id).collect()
    }
}
