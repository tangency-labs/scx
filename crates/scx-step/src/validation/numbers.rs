// Written for solidcorex. Apache-2.0.
//! Which items of a file state its own numbers of attributes, and which are values of the user's:
//! the one rule for [`crate::attributes::read`] and [`super::compare`], so that no item is both.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::Exchange;
use scx_p21::exchange::{Instance, Param};

use super::attributes::{AttributeCount, NAME};
use super::outcome::Kind;
use super::{Unread, count, item_name, kind, named};
use crate::attributes::filled;

/// What an item of a property is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Says {
    /// One of the file's numbers of attributes, and no attribute.
    Number,
    /// None of them: an attribute's value, if the property is one.
    Value,
    /// The file does not tell. The reader gives it, not to lose a value, and no number it may be
    /// in, or may itself be, is known by it.
    Open,
}

/// The names and links of a file's properties that tell its numbers of attributes from values.
#[derive(Default)]
pub(crate) struct Numbers {
    /// The entities with the name of a number of attributes (`REPRESENTATION_ITEM.name`), and which
    /// it is. Each name is looked through once, however long it is and however many share it.
    named: BTreeMap<u64, AttributeCount>,
    /// The properties, general or of an element, that decompose into others; and with them the
    /// properties an association gives such a general one.
    groups: BTreeSet<u64>,
    /// The attribute validation properties.
    checks: BTreeSet<u64>,
    /// Each property a `GENERAL_PROPERTY_ASSOCIATION` names, to the first one that does.
    associated: BTreeMap<u64, u64>,
    /// The properties with a representation of their own.
    represented: BTreeSet<u64>,
    /// Those of [`Self::associated`] whose attribute has the name of a group's number itself.
    same_name: BTreeSet<u64>,
}

/// What [`Numbers`] is made from, gathered in one walk of the file in id order.
#[derive(Default)]
pub(crate) struct Gathered {
    out: Numbers,
    /// The general property, if any, and the property of each association.
    links: Vec<(Option<u64>, u64)>,
    /// The properties with the name of a group's number (`true`), and those with none.
    names: BTreeMap<u64, bool>,
}

/// The group and the member of `e`, where it is a `decomposition` between two properties (section
/// 5.2.2) or two general ones (5.2.1).
pub(crate) fn decomposition(e: &Instance) -> Option<(u64, u64)> {
    let p = e
        .record("GENERAL_PROPERTY_RELATIONSHIP")
        .or_else(|| e.record("PROPERTY_DEFINITION_RELATIONSHIP"))?;
    let at = |k: usize| p.get(k).and_then(Param::as_ref_id);
    named(p.first(), "decomposition")
        .then(|| Some((at(2)?, at(3)?)))
        .flatten()
}

impl Gathered {
    /// Takes in entity `#id`.
    pub(crate) fn add(&mut self, id: u64, e: &Instance) {
        if let Some(of) = AttributeCount::of(item_name(e)) {
            self.out.named.insert(id, of);
        }
        let at = |p: &[Param], k: usize| p.get(k).and_then(Param::as_ref_id);
        let name = if let Some(p) = e.record("GENERAL_PROPERTY_ASSOCIATION") {
            if let Some(own) = at(p, 3) {
                self.out.associated.entry(own).or_insert(id);
                self.links.push((at(p, 2), own));
            }
            return;
        } else if let Some(p) = e.record("PROPERTY_DEFINITION_REPRESENTATION") {
            self.out.represented.extend(at(p, 0));
            return;
        } else if let Some((group, _)) = decomposition(e) {
            self.out.groups.insert(group);
            return;
        } else if let Some(p) = e.record("GENERAL_PROPERTY") {
            p.get(1)
        } else if let Some(p) = filled(e, ["PROPERTY_DEFINITION", "PRODUCT_DEFINITION_SHAPE"]) {
            if kind(p) == Some(NAME) {
                self.out.checks.insert(id);
            }
            p.first()
        } else {
            return;
        };
        let name = name.and_then(Param::as_str).unwrap_or("");
        if AttributeCount::of(name) == Some(AttributeCount::InGroup) {
            self.names.insert(id, true);
        } else if name.trim().is_empty() {
            self.names.insert(id, false);
        }
    }

    /// The rule for the file `ex`, all of which was taken in.
    pub(crate) fn finish(self, ex: &Exchange) -> Numbers {
        let Self {
            mut out,
            links,
            names,
        } = self;
        let mut other = BTreeSet::new();
        let mut of_groups = Vec::new();
        for (general, own) in links {
            if general.is_some_and(|g| out.groups.contains(&g)) {
                of_groups.push(own);
            }
            // An attribute's name is its general property's, or without one its property's.
            let named = general
                .filter(|&g| ex.get(g).is_some_and(|e| e.has("GENERAL_PROPERTY")))
                .filter(|g| names.get(g) != Some(&false))
                .unwrap_or(own);
            if names.get(&named) == Some(&true) {
                out.same_name.insert(own);
            } else {
                other.insert(own);
            }
        }
        out.groups.extend(of_groups);
        out.same_name.retain(|own| !other.contains(own));
        out
    }
}

impl Numbers {
    /// The rule for the file `ex`.
    pub(super) fn new(ex: &Exchange) -> Self {
        let mut all = Gathered::default();
        for (id, e) in ex.in_id_order().iter() {
            all.add(id, e);
        }
        all.finish(ex)
    }

    /// Whether property `#id` is a group of attributes, by its own `decomposition` or its general
    /// property's.
    pub(crate) fn is_group(&self, id: u64) -> bool {
        self.groups.contains(&id)
    }

    /// Whether property `#id` is an `attribute validation property`.
    pub(crate) fn is_check(&self, id: u64) -> bool {
        self.checks.contains(&id)
    }

    /// The first `GENERAL_PROPERTY_ASSOCIATION` that names property `#id`: without one it is not in
    /// the practice's form of an attribute (section 5.1).
    pub(crate) fn association(&self, id: u64) -> Option<u64> {
        self.associated.get(&id).copied()
    }

    /// The number of attributes that item `#item` has the name of.
    pub(super) fn count_of(&self, item: u64) -> Option<AttributeCount> {
        self.named.get(&item).copied()
    }

    /// The items with the name of number `of`.
    pub(super) fn items_of(&self, of: AttributeCount) -> impl Iterator<Item = u64> {
        let named = self.named.iter();
        named.filter(move |(_, is)| **is == of).map(|(&id, _)| id)
    }

    /// The number of attributes item `#item` states.
    pub(super) fn stated<'e>(
        &self,
        ex: &'e Exchange,
        item: u64,
    ) -> Result<(AttributeCount, u64), Unread<'e>> {
        let e = ex.get(item).ok_or(Unread::Value(Kind::Other))?;
        let of = self
            .count_of(item)
            .ok_or_else(|| Unread::Name(item_name(e)))?;
        let n = count(e).ok_or(Unread::Value(Kind::Attributes(of)))?;
        Ok((of, n))
    }

    /// What item `#item`, one of the values of property `#property`, is (section 8).
    ///
    /// It states a number of attributes if it has the practice's name for one, reads as one and
    /// stands where the practice has it: any of them in an `attribute validation property`,
    /// `group user attributes` in a property that a `decomposition` makes a group. A property with
    /// that item and no association is no attribute, so it is a group too, with no member. With an
    /// association and no `decomposition` it may be an attribute or an empty group, unless the
    /// attribute itself is called `group user attributes`, whose value then repeats its name.
    pub(crate) fn says(&self, ex: &Exchange, property: u64, item: u64) -> Says {
        let check = self.is_check(property);
        match self.count_of(item) {
            Some(of) if check || of == AttributeCount::InGroup => {}
            _ => return Says::Value,
        }
        let placed = check || self.is_group(property);
        if !placed && self.same_name.contains(&property) {
            return Says::Value;
        }
        // The comparison goes by a property's own representations, not its general one's.
        let reads = self.represented.contains(&property) && self.stated(ex, item).is_ok();
        if reads && (placed || self.association(property).is_none()) {
            Says::Number
        } else {
            Says::Open
        }
    }
}
