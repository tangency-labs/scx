// Written for solidcorex. Apache-2.0.
//! The numbers of user attributes a file states, against those read from it (the CAx-IF
//! recommended practices for user defined attributes 1.8, section 8).
//!
//! - **By element and by type.** An `attribute validation property` on a part's
//!   `PRODUCT_DEFINITION` with the number of attribute values on the part, on its geometry, on its
//!   PMI and on the occurrences it holds, and the number of each type of value. A measure is
//!   counted as a real number too.
//! - **Groups.** How many groups of attribute values the part has, there too, and how many
//!   attributes each has, on the `PROPERTY_DEFINITION` that defines the group.
//!
//! What counts is what [`crate::attributes::read`] gives, so an attribute it leaves out shows as
//! a number that is short.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_p21::Exchange;
use scx_p21::exchange::{Instance, Param};

use super::group_range::{Member, Range};
use super::numbers::{Numbers, Says, decomposition};
use super::outcome::{On, Why};
use super::{Judged, counted, is_definition, is_occurrence, shape_of};
use crate::attributes::{Attribute, Item, LeftOut, On as Place, Read, Reason, Value, filled};

/// The name every attribute validation property carries.
pub(super) const NAME: &str = "attribute validation property";

/// Which user attributes a number is of.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum AttributeCount {
    /// Those on the part itself.
    Part,
    /// Those on the occurrences the part holds.
    Instance,
    /// Those on its bodies: solids, and shells.
    Solid,
    /// Those on its faces and on other surfaces.
    Face,
    /// Those on its edges and on other curves.
    Edge,
    /// Those on its vertices and on other points.
    Vertex,
    /// Those on its PMI.
    Pmi,
    /// Whole numbers.
    Integer,
    /// Real numbers, measures among them.
    Real,
    /// Texts.
    Text,
    /// Yes or no.
    Boolean,
    /// Numbers with a unit.
    Measure,
    /// The part's groups of attributes.
    Groups,
    /// The attributes of one group ([`On::Group`]).
    InGroup,
}

impl AttributeCount {
    const ALL: [Self; 14] = [
        Self::Part,
        Self::Instance,
        Self::Solid,
        Self::Face,
        Self::Edge,
        Self::Vertex,
        Self::Pmi,
        Self::Integer,
        Self::Real,
        Self::Text,
        Self::Boolean,
        Self::Measure,
        Self::Groups,
        Self::InGroup,
    ];

    /// The name of the item that states it.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Part => "part user attributes",
            Self::Instance => "instance user attributes",
            Self::Solid => "solid user attributes",
            Self::Face => "face user attributes",
            Self::Edge => "edge user attributes",
            Self::Vertex => "vertex user attributes",
            Self::Pmi => "pmi user attributes",
            Self::Integer => "integer user attributes",
            Self::Real => "real user attributes",
            Self::Text => "text user attributes",
            Self::Boolean => "boolean user attributes",
            Self::Measure => "measure value user attributes",
            Self::Groups => "user attribute groups",
            Self::InGroup => "group user attributes",
        }
    }

    /// How a message names it.
    pub(super) const fn words(self) -> &'static str {
        match self {
            Self::Part => "number of attributes of its own",
            Self::Instance => "number of attributes on occurrences",
            Self::Solid => "number of attributes on bodies",
            Self::Face => "number of attributes on faces",
            Self::Edge => "number of attributes on edges",
            Self::Vertex => "number of attributes on vertices",
            Self::Pmi => "number of attributes on PMI",
            Self::Integer => "number of integer attributes",
            Self::Real => "number of real attributes",
            Self::Text => "number of text attributes",
            Self::Boolean => "number of yes or no attributes",
            Self::Measure => "number of attributes with a unit",
            Self::Groups => "number of attribute groups",
            Self::InGroup => "number of attributes",
        }
    }

    /// The one an item named `name` states, whatever its case and the spaces around it.
    pub(super) fn of(name: &str) -> Option<Self> {
        let name = name.trim();
        Self::ALL
            .into_iter()
            .find(|c| name.eq_ignore_ascii_case(c.name()))
    }

    /// Those of the values of one type.
    const TYPES: [Self; 5] = [
        Self::Integer,
        Self::Real,
        Self::Text,
        Self::Boolean,
        Self::Measure,
    ];

    /// The numbers a value of the type of `value` is in.
    const fn of_value(value: &Value) -> &'static [Self] {
        match value {
            Value::Text(_) => &[Self::Text],
            Value::Integer(_) => &[Self::Integer],
            Value::Real(_) => &[Self::Real],
            Value::Boolean(_) => &[Self::Boolean],
            Value::Measure(_) => &[Self::Real, Self::Measure],
        }
    }

    /// The number an attribute on the geometry `e` is in, that of points, curves or surfaces:
    /// the practice counts them with the vertices, edges and faces.
    fn of_geometry(e: &Instance) -> Option<Self> {
        let of = |name: &str| match name {
            "PLANE" => Some(Self::Face),
            "LINE" | "CIRCLE" | "ELLIPSE" | "HYPERBOLA" | "PARABOLA" | "POLYLINE" => {
                Some(Self::Edge)
            }
            _ if name.ends_with("_POINT") || name.starts_with("POINT_ON_") => Some(Self::Vertex),
            _ if name.ends_with("SURFACE") => Some(Self::Face),
            _ if name.contains("CURVE") => Some(Self::Edge),
            _ if name.contains("SURFACE") => Some(Self::Face),
            _ => None,
        };
        e.records().iter().find_map(|r| of(&r.name))
    }
}

/// Values that a file may count, or may not.
#[derive(Clone, Copy, Default)]
struct Loose {
    values: u64,
    /// The first one's attribute.
    first: Option<u64>,
}

impl Loose {
    fn add(&mut self, entity: u64, values: u64) {
        self.values = self.values.saturating_add(values);
        self.first.get_or_insert(entity);
    }
}

/// The numbers one attribute may be in by what it is on: one where that is certain.
type Kinds = BTreeSet<AttributeCount>;

/// The numbers of attributes on geometry.
const GEOMETRY: [AttributeCount; 4] = [
    AttributeCount::Solid,
    AttributeCount::Face,
    AttributeCount::Edge,
    AttributeCount::Vertex,
];

/// What was gone through while counting.
#[derive(Default)]
struct Seen {
    /// The values counted, by property and item: two associations can name one property.
    values: BTreeSet<(u64, u64)>,
    /// The attributes whose groups were gone through: one can have several values.
    grouped: BTreeSet<u64>,
    /// Their properties, each with the groups it may be in.
    properties: BTreeMap<u64, Member>,
    /// The parts for which the file leaves open in which group something is, and the first
    /// attribute it is so for.
    tangled: BTreeMap<u64, u64>,
    /// The groups counted, which can have several members: by the definition, or by the general
    /// property and the part.
    groups: BTreeSet<(u64, Option<u64>)>,
    /// How many of them have been come to.
    steps: usize,
    /// The numbers an attribute on each aspect may be in, and one on each item that is no face,
    /// edge, vertex or body: many can share one with many items.
    elements: BTreeMap<u64, Kinds>,
}

impl Seen {
    /// The numbers an attribute on `items` of aspect `#aspect` may be in: the one of all of them, or
    /// each of theirs. Of an aspect that names none it may be any but the one of occurrences.
    fn element(&mut self, ex: &Exchange, aspect: u64, items: &[Item]) -> Kinds {
        if let Some(known) = self.elements.get(&aspect) {
            return known.clone();
        }
        let mut kinds = Kinds::new();
        for item in items {
            match *item {
                Item::Face(_) => kinds.extend([AttributeCount::Face]),
                Item::Edge(_) => kinds.extend([AttributeCount::Edge]),
                Item::Vertex(_) => kinds.extend([AttributeCount::Vertex]),
                Item::Body(_) => kinds.extend([AttributeCount::Solid]),
                Item::Other(id) => {
                    kinds.extend(
                        self.elements
                            .entry(id)
                            .or_insert_with(|| other(ex, id))
                            .iter(),
                    );
                }
            }
        }
        if items.is_empty() {
            kinds.extend(GEOMETRY);
            kinds.extend([AttributeCount::Part, AttributeCount::Pmi]);
        }
        self.elements.insert(aspect, kinds.clone());
        kinds
    }
}

/// The numbers an attribute on item `#id`, some geometry or a set of it, may be in.
fn other(ex: &Exchange, id: u64) -> Kinds {
    let known = || {
        let e = ex.get(id)?;
        let sets = ["GEOMETRIC_CURVE_SET", "GEOMETRIC_SET"];
        if !sets.iter().any(|n| e.has(n)) {
            return Some(Kinds::from([AttributeCount::of_geometry(e)?]));
        }
        // Of a complex one the GEOMETRIC_SET has the list alone.
        let at = usize::from(!e.is_complex());
        let list = sets.iter().find_map(|n| e.record(n)?.get(at)?.as_list())?;
        let of = |x: &Param| AttributeCount::of_geometry(ex.get(x.as_ref_id()?)?);
        list.iter().map(of).collect::<Option<Kinds>>()
    };
    known()
        .filter(|kinds| !kinds.is_empty())
        .unwrap_or_else(|| Kinds::from(GEOMETRY))
}

/// The groups of a file, by the `decomposition`s of its properties (section 5.2.2) or of their
/// general ones (section 5.2.1), as [`crate::attributes::read`] has them: of several that decompose
/// into one property the first by id.
///
/// Both forms give the same groups: one is known by the `PROPERTY_DEFINITION` that defines it, where
/// the file has its own number of attributes. A general property can be the group of many parts and
/// have such a definition on each. One without any is a group of each part all the same.
#[derive(Default)]
pub(super) struct Groups {
    /// Each property, general or of an element, to the groups that decompose into it.
    above: BTreeMap<u64, Vec<u64>>,
    /// Each `PROPERTY_DEFINITION` to its `GENERAL_PROPERTY`, by the first association.
    general: BTreeMap<u64, u64>,
    /// The first `PROPERTY_DEFINITION` of a group's general property on each element.
    on_element: BTreeMap<(u64, u64), u64>,
    /// And on each part, by its definition or its shape.
    on_part: BTreeMap<(u64, u64), u64>,
}

impl Groups {
    fn new(ex: &Exchange) -> Self {
        let mut out = Self::default();
        // Any association of a property can make it the definition of a group.
        let mut links = BTreeSet::new();
        let at = |p: &[Param], k: usize| p.get(k).and_then(Param::as_ref_id);
        for (_, e) in ex.in_id_order().iter() {
            if let Some(p) = e.record("GENERAL_PROPERTY_ASSOCIATION") {
                if let (Some(general), Some(own)) = (at(p, 2), at(p, 3)) {
                    out.general.entry(own).or_insert(general);
                    links.insert((own, general));
                }
            } else if let Some((group, member)) = decomposition(e) {
                out.above.entry(member).or_default().push(group);
            }
        }
        let groups: BTreeSet<u64> = out.above.values().flatten().copied().collect();
        for (own, general) in links {
            if !groups.contains(&general) {
                continue;
            }
            if let Some(element) = element_of(ex, own) {
                out.on_element.entry((general, element)).or_insert(own);
                if let Some(On::Part(part)) = on(ex, element) {
                    out.on_part.entry((general, part)).or_insert(own);
                }
            }
        }
        out
    }

    /// The groups that name property `#own`, or its general property `general`; that of the
    /// property itself, which decides, comes first.
    fn all(&self, own: u64, general: Option<u64>) -> impl Iterator<Item = u64> {
        let of = |id| self.above.get(&id).into_iter().flatten().copied();
        of(own).chain(general.into_iter().flat_map(of))
    }

    /// The groups that property `#own` may be in at part `#part`, the one the reader takes first;
    /// one can come twice.
    pub(super) fn around(
        &self,
        ex: &Exchange,
        own: u64,
        general: Option<u64>,
        part: Option<u64>,
    ) -> impl Iterator<Item = u64> {
        self.all(own, general)
            .map(move |group| self.at(ex, group, own, part))
    }

    /// The general property of property `#own`.
    pub(super) fn general(&self, own: u64) -> Option<u64> {
        self.general.get(&own).copied()
    }

    /// What group `#group` of property `#own` is at part `#part`: its definition, or its general
    /// property where the file has no definition of it there.
    fn at(&self, ex: &Exchange, group: u64, own: u64, part: Option<u64>) -> u64 {
        let there = || self.on_element.get(&(group, element_of(ex, own)?));
        there()
            .or_else(|| self.on_part.get(&(group, part?)))
            .copied()
            .unwrap_or(group)
    }
}

/// Whether group `#group` counts at part `#part` and at no other: it is defined there, or nowhere.
pub(super) fn is_at(ex: &Exchange, group: u64, part: u64) -> bool {
    element_of(ex, group).is_none_or(|id| part_of(ex, id) == Some(part))
}

/// What property `#id` is of.
fn element_of(ex: &Exchange, id: u64) -> Option<u64> {
    let records = ["PROPERTY_DEFINITION", "PRODUCT_DEFINITION_SHAPE"];
    filled(ex.get(id)?, records)?.get(2)?.as_ref_id()
}

/// The part that `#element`, what a property is of, belongs to: itself, the one its shape or its
/// aspect is of, or the assembly in which it is an occurrence.
fn part_of(ex: &Exchange, element: u64) -> Option<u64> {
    match on(ex, element) {
        Some(On::Part(part)) => Some(part),
        Some(On::Occurrence(id)) => holder(ex, id),
        Some(_) => None,
        None => {
            let e = ex.get(element)?;
            let aspect = e.record("SHAPE_ASPECT").unwrap_or_else(|| e.params());
            match shape_of(ex, aspect.get(2)?.as_ref_id()?)? {
                On::Part(part) => Some(part),
                _ => None,
            }
        }
    }
}

/// An attribute, its property and that one's general one.
type Association = (u64, u64, Option<u64>);

/// How sure it is that a file counts an attribute.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Counted {
    /// It was read.
    Read,
    /// It was read, or is known, as something else, and the file may count it.
    Perhaps,
    /// The reader lost it.
    Lost,
}

/// The attributes read, counted as the practice counts them.
pub(super) struct Attributes {
    /// The numbers of each part (its `PRODUCT_DEFINITION`) and of each group.
    counts: BTreeMap<(u64, AttributeCount), u64>,
    /// What the file may count in each of them besides.
    more: BTreeMap<(u64, AttributeCount), Loose>,
    /// And in those of any part: attributes of parts the file does not say.
    anywhere: BTreeMap<AttributeCount, Loose>,
    /// Those counted in a number that the file may not count there: read as real numbers and whole
    /// ones to the file, or in a group and to the file in another.
    fewer: BTreeMap<(u64, AttributeCount), Loose>,
    /// Those of [`Self::more`] that may be the file's own number of a group and no attribute
    /// ([`Says::Open`]): of what they may be in nothing is known, so nothing matches either.
    open: BTreeMap<(u64, AttributeCount), Loose>,
    /// How many attributes the reader lost of each number for certain.
    lost: BTreeMap<(u64, AttributeCount), u64>,
    /// How many groups each part may have for which the file leaves that open; `None`: more than
    /// were gone through.
    ranges: BTreeMap<u64, Option<Range>>,
    /// Whether not all groups were counted: general properties in each other can make many groups
    /// of each of many parts.
    cut: bool,
    /// Whether not all the groups an attribute may be in were gone through.
    cut_members: bool,
    /// Which items are the file's numbers of its attributes.
    numbers: Numbers,
}

impl Attributes {
    /// Without `read` only the file's own numbers are known.
    pub(super) fn new(ex: &Exchange, read: Option<&Read>) -> Self {
        let mut out = Self {
            counts: BTreeMap::new(),
            more: BTreeMap::new(),
            anywhere: BTreeMap::new(),
            fewer: BTreeMap::new(),
            lost: BTreeMap::new(),
            ranges: BTreeMap::new(),
            cut: false,
            cut_members: false,
            open: BTreeMap::new(),
            numbers: Numbers::new(ex),
        };
        let Some(read) = read else { return out };
        let groups = Groups::new(ex);
        let mut seen = Seen::default();
        // Those of parts the file does not say last: a group of theirs can be known by another.
        let mut unsure = Vec::new();
        let mut open = Vec::new();
        for a in &read.attributes {
            if out.is_open(ex, a) {
                open.push(a);
            } else {
                unsure.extend(out.add(ex, a, true, &groups, &mut seen));
            }
        }
        // After the others: of an attribute that has a value for certain only the number is open.
        let more = core::mem::take(&mut out.more);
        for a in open {
            unsure.extend(out.add(ex, a, false, &groups, &mut seen));
        }
        out.open = core::mem::replace(&mut out.more, more);
        for (&of, loose) in &out.open {
            let more = out.more.entry(of).or_default();
            if let Some(first) = loose.first {
                more.add(first, loose.values);
            }
        }
        for of in unsure {
            out.group(ex, of, None, Counted::Perhaps, &groups, &mut seen);
        }
        for left in &read.left_out {
            out.leave(ex, left, &groups, &mut seen);
        }
        let mut members: BTreeMap<u64, Vec<&Member>> = BTreeMap::new();
        for member in seen.properties.values() {
            if let Some(part) = member.part.filter(|part| seen.tangled.contains_key(part)) {
                members.entry(part).or_default().push(member);
            }
        }
        // So many groups may be gone through in all: more come of a file made to have them.
        let mut steps = ex.len().saturating_mul(4);
        for (&part, &entity) in &seen.tangled {
            let of = members.get(&part).map_or(&[][..], Vec::as_slice);
            let range = Range::new(ex, &groups, part, entity, of, &mut steps);
            out.ranges.insert(part, range);
        }
        out
    }

    /// Adds `values` values that the file may count in number `count` of `of` (`None`: of any
    /// part).
    fn loosen(&mut self, of: Option<u64>, count: AttributeCount, entity: u64, values: u64) {
        let loose = match of {
            Some(of) => self.more.entry((of, count)).or_default(),
            None => self.anywhere.entry(count).or_default(),
        };
        loose.add(entity, values);
    }

    /// Takes note that the file may not count one that is counted in number `count` of `#of`.
    fn less(&mut self, of: u64, count: AttributeCount, entity: u64) {
        self.fewer.entry((of, count)).or_default().add(entity, 1);
    }

    /// Takes note of one the reader lost from number `count` of `#of`.
    fn lose(&mut self, of: u64, count: AttributeCount) {
        let n = self.lost.entry((of, count)).or_default();
        *n = n.saturating_add(1);
    }

    fn one(&mut self, of: u64, count: AttributeCount) {
        let n = self.counts.entry((of, count)).or_default();
        *n = n.saturating_add(1);
    }

    /// Whether value `a` may be the file's own number of a group.
    fn is_open(&self, ex: &Exchange, a: &Attribute) -> bool {
        let own = associated(ex, a.entity).map(|(own, _)| own);
        own.is_some_and(|own| self.numbers.says(ex, own, a.item) == Says::Open)
    }

    /// Counts a value read, for certain only if it is `sure` that it is one. Gives what
    /// [`Self::group`] needs where the file does not say its part.
    fn add(
        &mut self,
        ex: &Exchange,
        a: &Attribute,
        sure: bool,
        groups: &Groups,
        seen: &mut Seen,
    ) -> Option<Association> {
        // The practice counts attributes in its own form (section 5.1), which a property that
        // stands alone does not have.
        let (own, general) = associated(ex, a.entity)?;
        let (part, kinds) = place(ex, &a.on, seen);
        // A second association of the same property gives its values again. The file may count them
        // twice or once.
        let first = seen.values.insert((own, a.item)) && sure;
        let whole = may_be_whole(ex, a);
        for &count in AttributeCount::of_value(&a.value) {
            match part {
                Some(part) if first => self.one(part, count),
                _ => self.loosen(part, count, a.entity, 1),
            }
        }
        if whole {
            self.loosen(part, AttributeCount::Integer, a.entity, 1);
            if let (Some(part), true) = (part, first) {
                self.less(part, AttributeCount::Real, a.entity);
            }
        }
        let mut each = kinds.iter().copied();
        match (part, each.next(), each.next()) {
            (Some(part), Some(count), None) if first => self.one(part, count),
            _ => {
                for &count in &kinds {
                    self.loosen(part, count, a.entity, 1);
                }
            }
        }
        if !seen.grouped.insert(a.entity) {
            return None;
        }
        let of = (a.entity, own, general);
        if part.is_none() {
            return Some(of);
        }
        let sure = if sure {
            Counted::Read
        } else {
            Counted::Perhaps
        };
        self.group(ex, of, part, sure, groups, seen);
        None
    }

    /// Takes in values the reader left out: of a material, a note's text or a geometric set, which
    /// the file may count as attributes, or of an attribute that is lost.
    fn leave(&mut self, ex: &Exchange, left: &LeftOut, groups: &Groups, seen: &mut Seen) {
        let Some((own, general)) = associated(ex, left.entity) else {
            return;
        };
        let values = u64::try_from(left.values).unwrap_or(u64::MAX);
        let (types, sure): (&[AttributeCount], _) = match left.reason {
            Reason::Note => (&[AttributeCount::Text], Counted::Perhaps),
            Reason::Material => (
                &[
                    AttributeCount::Text,
                    AttributeCount::Real,
                    AttributeCount::Measure,
                ],
                Counted::Perhaps,
            ),
            Reason::GeometricSet => (&AttributeCount::TYPES, Counted::Perhaps),
            // No attribute, or one the file need not count.
            Reason::Group | Reason::Validation | Reason::NoValue => return,
            _ => (&[], Counted::Lost),
        };
        let (part, kinds) = if let Some(on) = &left.on {
            place(ex, on, seen)
        } else {
            let part = element_of(ex, own).and_then(|id| part_of(ex, id));
            (part, Kinds::new())
        };
        for &count in types {
            self.loosen(part, count, left.entity, values);
        }
        if sure == Counted::Perhaps {
            for &count in &kinds {
                self.loosen(part, count, left.entity, values);
            }
        } else if let (Some(part), 1) = (part, kinds.len()) {
            for &count in &kinds {
                self.lose(part, count);
            }
        }
        if seen.grouped.insert(left.entity) {
            self.group(ex, (left.entity, own, general), part, sure, groups, seen);
        }
    }

    /// Counts the attribute `entity` in its group, by its property `own` and that one's general
    /// one, and that group and those it is in among the groups of `part`.
    fn group(
        &mut self,
        ex: &Exchange,
        (entity, own, general): Association,
        part: Option<u64>,
        sure: Counted,
        groups: &Groups,
        seen: &mut Seen,
    ) {
        let around = self.around(ex, (own, general), part, groups, seen);
        self.member((entity, own), part, sure, &around, seen);
        // Of a part the file does not say all the groups count that it may be in: any part may
        // have them. Of another the first, and `Range` has the rest.
        let on = |around: Vec<u64>| {
            let most = if part.is_some() { 1 } else { usize::MAX };
            around.into_iter().take(most)
        };
        let mut next: Vec<u64> = on(around).collect();
        while let Some(group) = next.pop() {
            if seen.steps >= ex.len() {
                self.cut = true;
                return;
            }
            seen.steps += 1;
            let defined = element_of(ex, group).is_some();
            if !seen.groups.insert((group, part.filter(|_| !defined))) {
                continue;
            }
            match (part, sure) {
                (Some(part), Counted::Read) => self.one(part, AttributeCount::Groups),
                (Some(part), Counted::Lost) => self.lose(part, AttributeCount::Groups),
                (None, Counted::Lost) => {}
                _ => self.loosen(part, AttributeCount::Groups, entity, 1),
            }
            let around = self.around(ex, (group, groups.general(group)), part, groups, seen);
            if let (Some(part), true) = (part, around.len() > 1) {
                seen.tangled.entry(part).or_insert(entity);
            }
            next.extend(on(around));
        }
    }

    /// Counts the attribute `entity`, whose property `#own` may be in the groups `around`, in
    /// their numbers of attributes: in the first if it was read. Where the file names several, or
    /// has the property twice, each may have it, and none has it for certain.
    fn member(
        &mut self,
        (entity, own): (u64, u64),
        part: Option<u64>,
        sure: Counted,
        around: &[u64],
        seen: &mut Seen,
    ) {
        const COUNT: AttributeCount = AttributeCount::InGroup;
        let first = around.first().copied();
        let mut options: BTreeSet<Option<u64>> = around.iter().copied().map(Some).collect();
        if options.is_empty() {
            options.insert(None);
        }
        let of = match seen.properties.entry(own) {
            Entry::Vacant(new) => {
                match (around, sure) {
                    (&[group], Counted::Read) => self.one(group, COUNT),
                    (&[group], Counted::Lost) => self.lose(group, COUNT),
                    (&[group, ref others @ ..], Counted::Read) => {
                        self.one(group, COUNT);
                        self.less(group, COUNT, entity);
                        for &other in others {
                            self.loosen(Some(other), COUNT, entity, 1);
                        }
                    }
                    _ => {
                        for &group in around {
                            self.loosen(Some(group), COUNT, entity, 1);
                        }
                    }
                }
                new.insert(Member {
                    part,
                    sure,
                    first,
                    options,
                })
            }
            // Of two associations of one property the file may count one, or both.
            Entry::Occupied(earlier) => {
                let of = earlier.into_mut();
                for &group in around {
                    self.loosen(Some(group), COUNT, entity, 1);
                }
                if let (1, Some(group), true) = (of.options.len(), of.first, of.options != options)
                {
                    match of.sure {
                        Counted::Read => self.less(group, COUNT, entity),
                        Counted::Lost => {
                            if let Some(n) = self.lost.get_mut(&(group, COUNT)) {
                                *n = n.saturating_sub(1);
                            }
                            self.loosen(Some(group), COUNT, entity, 1);
                        }
                        Counted::Perhaps => {}
                    }
                }
                of.options.extend(options);
                of
            }
        };
        if let (Some(part), true) = (part, of.options.len() > 1) {
            seen.tangled.entry(part).or_insert(entity);
        }
    }

    /// The groups that property `own` may be in at `part`, each once: the one the reader takes
    /// comes first.
    fn around(
        &mut self,
        ex: &Exchange,
        (own, general): (u64, Option<u64>),
        part: Option<u64>,
        groups: &Groups,
        seen: &mut Seen,
    ) -> Vec<u64> {
        let mut out = Vec::new();
        let mut known = BTreeSet::new();
        for group in groups.around(ex, own, general, part) {
            if !out.is_empty() {
                if seen.steps >= ex.len() {
                    (self.cut, self.cut_members) = (true, true);
                    break;
                }
                seen.steps += 1;
            }
            if known.insert(group) {
                out.push(group);
            }
        }
        out
    }

    /// Which items are the file's numbers of its attributes.
    pub(super) const fn numbers(&self) -> &Numbers {
        &self.numbers
    }

    /// The outcome for `stated` attributes of `count`, of part or group `#of`. A number that is not
    /// the one found is no difference where attributes the file may count another way make up for
    /// it, unless the reader lost one of just that number.
    pub(super) fn judged(&self, of: u64, count: AttributeCount, stated: u64) -> Judged {
        if count == AttributeCount::Groups && self.cut {
            return Judged::Skipped(Why::TooMany);
        }
        let found = self.counts.get(&(of, count)).copied().unwrap_or(0);
        let differs = counted(stated, found);
        if stated == found {
            let open = self.open.get(&(of, count)).and_then(|loose| loose.first);
            return open.map_or(differs, |entity| Judged::Skipped(Why::Attribute { entity }));
        }
        if count == AttributeCount::InGroup && self.cut_members {
            return Judged::Skipped(Why::TooMany);
        }
        let anywhere = self.anywhere.get(&count).copied();
        let anywhere = anywhere.filter(|_| count != AttributeCount::InGroup);
        let anywhere = anywhere.unwrap_or_default();
        let range = self.ranges.get(&of);
        if let Some(range) = range.filter(|_| count == AttributeCount::Groups) {
            let Some(range) = range else {
                return Judged::Skipped(Why::TooMany);
            };
            let may = if stated < found {
                stated >= range.least
            } else {
                !range.lost && stated <= range.most.saturating_add(anywhere.values)
            };
            let entity = range.entity;
            return if may {
                Judged::Skipped(Why::Attribute { entity })
            } else {
                differs
            };
        }
        let of = (of, count);
        let lost = self.lost.get(&of).copied().unwrap_or(0);
        let loose = if stated < found {
            // The file counts those the reader lost: they make up for some it counts elsewhere.
            let mut fewer = self.fewer.get(&of).copied().unwrap_or_default();
            fewer.values = fewer.values.saturating_sub(lost);
            fewer
        } else if lost > 0 {
            Loose::default()
        } else {
            let mut loose = self.more.get(&of).copied().unwrap_or_default();
            if let Some(first) = anywhere.first {
                loose.add(first, anywhere.values);
            }
            loose
        };
        match loose.first {
            Some(entity) if stated.abs_diff(found) <= loose.values => {
                Judged::Skipped(Why::Attribute { entity })
            }
            _ => differs,
        }
    }

    /// The numbers of each part that are not 0, but for its groups, which not every system has.
    pub(super) fn of_parts(&self) -> impl Iterator<Item = (u64, AttributeCount)> {
        self.counts
            .keys()
            .copied()
            .filter(|(_, count)| !matches!(count, AttributeCount::Groups | AttributeCount::InGroup))
    }
}

/// The property that association `#id` gives a general one, and that one; `None`: it is no
/// association.
fn associated(ex: &Exchange, id: u64) -> Option<(u64, Option<u64>)> {
    let link = ex.get(id)?.record("GENERAL_PROPERTY_ASSOCIATION")?;
    let at = |k: usize| link.get(k).and_then(Param::as_ref_id);
    Some((at(3)?, at(2)))
}

/// The part in whose numbers an attribute on `on` is, if the file says it, and the numbers it may
/// be in by what it is on.
fn place(ex: &Exchange, on: &Place, seen: &mut Seen) -> (Option<u64>, Kinds) {
    match on {
        Place::Part(id) => (Some(*id), Kinds::from([AttributeCount::Part])),
        // At the part in which the occurrence is one, whichever level it is of.
        Place::Occurrence(id) => (holder(ex, *id), Kinds::from([AttributeCount::Instance])),
        Place::Shape {
            definition,
            aspect,
            items,
        } => (*definition, seen.element(ex, *aspect, items)),
        Place::Pmi { definition, .. } => (*definition, Kinds::from([AttributeCount::Pmi])),
    }
}

/// Whether `a`, read as a real number, may be a whole one to the file: older schemas have no items
/// for either, and some write both as a `NUMERIC_MEASURE`.
fn may_be_whole(ex: &Exchange, a: &Attribute) -> bool {
    let Value::Real(x) = a.value else {
        return false;
    };
    let value = ex
        .get(a.item)
        .and_then(|e| e.record("VALUE_REPRESENTATION_ITEM"))
        .and_then(|p| p.last());
    let measure =
        matches!(value, Some(Param::Typed { name, .. }) if name.as_str() == "NUMERIC_MEASURE");
    measure && x.fract() == 0.0
}

/// The part in which `#id`, a use of a part on this level or on one below it, is one.
fn holder(ex: &Exchange, id: u64) -> Option<u64> {
    let e = ex.get(id)?;
    let usage = e
        .record("PRODUCT_DEFINITION_RELATIONSHIP")
        .unwrap_or_else(|| e.params());
    usage
        .get(3)
        .and_then(Param::as_ref_id)
        .filter(|&of| is_definition(ex, of))
}

/// The name of group `#id`.
pub(super) fn group_name(ex: &Exchange, id: u64) -> Option<&str> {
    ex.get(id)?.record("PROPERTY_DEFINITION")?.first()?.as_str()
}

/// What an attribute validation property of `#id` is of: a part, by its definition or its shape,
/// or the group `#id` defines.
pub(super) fn on(ex: &Exchange, id: u64) -> Option<On> {
    if is_definition(ex, id) {
        return Some(On::Part(id));
    }
    if is_occurrence(ex, id) {
        return Some(On::Occurrence(id));
    }
    // A shape is a PROPERTY_DEFINITION too, and says so where it is a complex instance.
    shape_of(ex, id).or_else(|| {
        let e = ex.get(id)?;
        let group = e.has("PROPERTY_DEFINITION") && !e.has("PRODUCT_DEFINITION_SHAPE");
        group.then_some(On::Group(id))
    })
}
