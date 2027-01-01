// Written for solidcorex. Apache-2.0.
//! The representations a file gives one part's shape in, and which of them are alternatives.
//!
//! A part's shape is the representation its `SHAPE_DEFINITION_REPRESENTATION` names, with
//! those a relationship without a transformation says are the same shape (an exact body and its
//! tessellation often stand so side by side). A part can also be given in further shapes, one
//! `SHAPE_DEFINITION_REPRESENTATION` each, marked by a `NAME_ATTRIBUTE` of the value
//! `alternative shape representation` (CAx-IF Recommended Practices for Alternative Shapes 1.0,
//! section 5): the same part once more, coarser or simplified, under its representation's name.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_p21::product::{Definition, ItemKind, ProductStructure};
use scx_p21::{Exchange, Param};

use crate::complete::Later;
use crate::products::{ProductTree, Related};

/// What the `NAME_ATTRIBUTE` of an alternative says.
const ALTERNATIVE: &str = "alternative shape representation";

/// One representation of a part's shape that lists a body or a mesh, itself or through mapped
/// items ([`ProductTree::shapes`]).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct PartShape {
    /// The part (index into [`ProductTree::parts`]).
    pub part: usize,
    /// The representation (entity id).
    pub representation: u64,
    /// The one a `SHAPE_DEFINITION_REPRESENTATION` names that it is, or is related to as the same
    /// shape (entity id): the same for all the representations of one alternative.
    pub root: u64,
    /// Its name, or that of the representation it is related to as the same shape where it
    /// has none: what a system calls the shape, such as `LOD_1`.
    pub name: Arc<str>,
    /// Whether it is kept apart from the part's main shape, as an alternative to it. A part is its
    /// main shape or one of its alternatives, never both at once.
    ///
    /// This says how the shape is used, not only how the file marks it. An alternative always has
    /// the mark. A shape that has it can be the main one all the same, and is `false` here: of a
    /// part without components whose other shapes have no body, the first marked one that has a
    /// body, or the first where none has one and all are marked.
    pub alternative: bool,
}

/// Shapes that are alternatives: the `PRODUCT_DEFINITION` and the representation of each.
pub(crate) type Alternatives = BTreeSet<(u64, u64)>;

/// The shapes `ex` marks as alternatives, and the `NAME_ATTRIBUTE`s that mark them.
pub(crate) fn alternatives(ex: &Exchange, ps: &ProductStructure) -> (Alternatives, BTreeSet<u64>) {
    let given: Alternatives = ps
        .definitions
        .iter()
        .flat_map(|d| d.shapes.iter().map(move |&s| (d.entity, s)))
        .filter_map(|(d, s)| Some((d, ps.representations.get(s)?.entity)))
        .collect();
    if given.is_empty() {
        return Default::default();
    }
    let marked = |p: &[Param]| {
        let value = p.first()?.as_str()?.trim();
        if !value.eq_ignore_ascii_case(ALTERNATIVE) {
            return None;
        }
        let p = ex.get(p.get(1)?.as_ref_id()?)?;
        let p = p.record("SHAPE_DEFINITION_REPRESENTATION")?;
        let shape = ex.get(p.first()?.as_ref_id()?)?;
        let definition = shape.record("PRODUCT_DEFINITION_SHAPE")?.get(2)?;
        Some((definition.as_ref_id()?, p.get(1)?.as_ref_id()?)).filter(|of| given.contains(of))
    };
    ex.instances()
        .filter_map(|(id, e)| Some((marked(e.record("NAME_ATTRIBUTE")?)?, id)))
        .unzip()
}

/// `marked`, the shapes the file marks as alternatives, without those that are main shapes all the
/// same. This alone decides it.
///
/// A part without components is placed with a body where the file gives it one: where none of its
/// other shapes lists one, itself or through mapped items, the first marked one that does is a
/// main shape. Where none does and all are marked, the first is. A part with components has its
/// shape from them, and a marked shape of it is another picture of the whole: it stays an
/// alternative, also where the file gives no shape without the mark.
pub(crate) fn kept_apart(
    ps: &ProductStructure,
    related: &Related,
    marked: Alternatives,
    later: &Later,
) -> Alternatives {
    let mut alternatives = marked;
    if alternatives.is_empty() {
        return alternatives;
    }
    let apart = apart(ps, related, &alternatives);
    let constructs = |rep: usize| ps.construction.binary_search(&rep).is_ok();
    // The representations that map each, and those that list a body.
    let mut mapped_by: Vec<Vec<usize>> = vec![Vec::new(); ps.representations.len()];
    let mut has = vec![false; ps.representations.len()];
    let mut todo = Vec::new();
    for (rep, r) in ps.representations.iter().enumerate() {
        for item in &r.items {
            match item.kind {
                // One that was not read once changes no shape's place.
                ItemKind::Body(_) if later.is_new(item) => {}
                ItemKind::Body(_) => todo.push(rep),
                ItemKind::Mapped { map, .. } => {
                    let of = ps.maps.get(map).map(|m| m.representation);
                    if let Some(by) = of.and_then(|of| mapped_by.get_mut(of)) {
                        by.push(rep);
                    }
                }
                _ => {}
            }
        }
    }
    while let Some(rep) = todo.pop() {
        match has.get_mut(rep) {
            // Construction geometry is no body of a shape, nor what only it leads to.
            Some(has) if !*has && !constructs(rep) => *has = true,
            _ => continue,
        }
        todo.extend(mapped_by.get(rep).into_iter().flatten());
        let next = related.links(rep).iter();
        todo.extend(next.filter(|&&r| apart.get(r) == apart.get(rep)));
    }
    let marked: BTreeSet<u64> = alternatives.iter().map(|&(d, _)| d).collect();
    let assemblies: BTreeSet<usize> = ps.occurrences.iter().map(|o| o.parent).collect();
    for (at, d) in ps.definitions.iter().enumerate() {
        if !marked.contains(&d.entity) || assemblies.contains(&at) {
            continue;
        }
        let all = given(ps, d, related, &alternatives);
        let mut with = all
            .iter()
            .filter(|g| !g.sketched && has.get(g.rep) == Some(&true));
        let first = match with.next() {
            // Those of the main shape are before the others.
            Some(first) => first.alternative.then_some(first.root),
            None if all.iter().all(|g| g.alternative) => d.shapes.first().copied(),
            None => None,
        };
        if let Some(r) = first.and_then(|root| ps.representations.get(root)) {
            alternatives.remove(&(d.entity, r.entity));
        }
    }
    alternatives
}

/// A representation of a part's shape (indices into [`ProductStructure::representations`]).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Given {
    pub(crate) rep: usize,
    /// The one a `SHAPE_DEFINITION_REPRESENTATION` names that it is related to, or is.
    root: usize,
    pub(crate) alternative: bool,
    /// Whether only construction geometry joins it to the shape: it is of the sketch, such as
    /// the shape of another part that shares it.
    pub(crate) sketched: bool,
}

impl Given {
    /// The alternative that it is of, by its representation; `None` for the main shape.
    pub(crate) fn shape(self) -> Option<usize> {
        self.alternative.then_some(self.root)
    }
}

/// The representations of `d`'s shape, each once: those of the main shape by id, then each
/// alternative with those related to it and to no shape before it. What a shape is related to
/// through construction geometry only is its own where no other shape is without that.
pub(crate) fn given(
    ps: &ProductStructure,
    d: &Definition,
    related: &Related,
    alternatives: &Alternatives,
) -> Vec<Given> {
    let alternative = |rep: usize| {
        let r = ps.representations.get(rep);
        r.is_some_and(|r| alternatives.contains(&(d.entity, r.entity)))
    };
    let (others, main): (Vec<usize>, Vec<usize>) = d.shapes.iter().partition(|&&s| alternative(s));
    // A shape of its own is not reached from another, whatever relates the two.
    let mut met: BTreeSet<usize> = d.shapes.iter().copied().collect();
    let mut roots = met.clone();
    let constructs = |rep: usize| ps.construction.binary_search(&rep).is_ok();
    let links = |rep: usize| related.links(rep).iter().copied();
    let mut all: Vec<Given> = Vec::new();
    // Each shape's place among the shapes, the main ones all in one.
    let mut order: BTreeMap<usize, usize> = BTreeMap::new();
    let mut sketches = Vec::new();
    let roots_of = main.iter().map(|&r| (r, false));
    for (at, (root, alternative)) in roots_of
        .chain(others.iter().map(|&r| (r, true)))
        .enumerate()
    {
        if !roots.remove(&root) {
            continue;
        }
        order.insert(root, if alternative { at + 1 } else { 0 });
        let mut todo = vec![root];
        while let Some(rep) = todo.pop() {
            let given = Given {
                rep,
                root,
                alternative,
                sketched: false,
            };
            all.push(given);
            if constructs(rep) {
                sketches.push(given);
            } else {
                todo.extend(links(rep).filter(|&next| met.insert(next)));
            }
        }
    }
    for from in sketches {
        let mut todo = vec![from.rep];
        while let Some(rep) = todo.pop() {
            for next in links(rep).filter(|&next| met.insert(next)) {
                all.push(Given {
                    rep: next,
                    sketched: true,
                    ..from
                });
                todo.push(next);
            }
        }
    }
    all.sort_by_key(|g| (order.get(&g.root).copied(), g.rep));
    related.looked_at(all.len());
    all
}

/// Those of `asked`, representations by their definition, that are of an alternative of it (entity
/// ids). The shape of each definition is looked through once and not kept.
pub(crate) fn of_alternatives(
    ps: &ProductStructure,
    related: &Related,
    alternatives: &Alternatives,
    asked: &BTreeMap<u64, BTreeSet<u64>>,
) -> Alternatives {
    let marked: BTreeSet<u64> = alternatives.iter().map(|&(d, _)| d).collect();
    let mut of = Alternatives::new();
    for d in ps.definitions.iter().filter(|d| marked.contains(&d.entity)) {
        let Some(asked) = asked.get(&d.entity) else {
            continue;
        };
        let given = given(ps, d, related, alternatives).into_iter();
        let reps = given.filter(|g| g.alternative);
        let reps = reps.filter_map(|g| Some(ps.representations.get(g.rep)?.entity));
        of.extend(reps.filter(|r| asked.contains(r)).map(|r| (d.entity, r)));
    }
    of
}

/// A number for each representation, by its place, that is another for two of one part where
/// one is of the part's main shape and one of an alternative, or both of two alternatives. Two
/// that are related as the same shape and have one number are one shape of every part.
pub(crate) fn apart(
    ps: &ProductStructure,
    related: &Related,
    alternatives: &Alternatives,
) -> Vec<usize> {
    let mut numbers = vec![0; ps.representations.len()];
    let mut last = 0;
    let marked: BTreeSet<u64> = alternatives.iter().map(|&(d, _)| d).collect();
    for d in ps.definitions.iter().filter(|d| marked.contains(&d.entity)) {
        // Those of one number so far that this part keeps apart have two after it.
        let mut new = BTreeMap::new();
        for g in given(ps, d, related, alternatives) {
            if let Some(number) = numbers.get_mut(g.rep) {
                *number = *new.entry((*number, g.shape())).or_insert_with(|| {
                    last += 1;
                    last
                });
            }
        }
    }
    numbers
}

/// The shapes the walk of the tree met.
#[derive(Debug, Default)]
pub(crate) struct Shapes {
    pub(crate) met: Vec<PartShape>,
    /// The place in `met` of a part's representation.
    at: BTreeMap<(usize, usize), usize>,
    /// The names, by representation, so that a name many parts share is kept once.
    names: BTreeMap<usize, Arc<str>>,
}

impl Shapes {
    /// The place of `given`, a representation of part `part`'s shape.
    pub(crate) fn place(&mut self, ps: &ProductStructure, part: usize, given: Given) -> usize {
        let place = self.met.len();
        let at = *self.at.entry((part, given.rep)).or_insert(place);
        if at == place {
            let entity = |rep: usize| ps.representations.get(rep).map_or(0, |r| r.entity);
            let name = |rep: usize| ps.representations.get(rep).map_or("", |r| r.name.as_str());
            let named = if name(given.rep).trim().is_empty() {
                given.root
            } else {
                given.rep
            };
            let name = self
                .names
                .entry(named)
                .or_insert_with(|| name(named).into());
            self.met.push(PartShape {
                part,
                representation: entity(given.rep),
                root: entity(given.root),
                name: name.clone(),
                alternative: given.alternative,
            });
        }
        at
    }
}

impl ProductTree {
    /// The shapes of the part `part` (index into [`ProductTree::parts`]) that list a body or a
    /// mesh, the main one's first.
    pub fn shapes_of(&self, part: usize) -> impl Iterator<Item = &PartShape> {
        self.shapes.iter().filter(move |s| s.part == part)
    }
}
