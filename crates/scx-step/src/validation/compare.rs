// Written for solidcorex. Apache-2.0.
//! The comparison of what a file's validation properties state with what was built from it
//! ([`compare`]), with an answer for every value, the ones that could not be checked too.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_num::extent3d::Extent3d;
use scx_num::fmath::cbrt;
use scx_p21::Exchange;
use scx_p21::exchange::Param;

use super::assembly::{self, Placed};
use super::attributes::{self, AttributeCount, Attributes};
use super::items::{self, Aspects, Group};
use super::meshes::{self, Meshes};
use super::numbers::Says;
use super::outcome::{Answer, Compared, Kind, On, Outcome, Report, Value, Why};
use super::pmi::{self, Records};
use super::{
    Figure, Judged, Limits, Measured, NAME, PartBodies, PartItem, Property, Scales, Sizes, Sum,
    Totals, Unchecked, Unread, Walk, box_by_digits, corners, diagonal, figure, is_definition,
    is_occurrence, judged, judged_box, judged_of_part, properties, properties_that, scalar,
    shape_of, solid, totals,
};
use crate::presentation::presentation;
use crate::products::ProductTree;
use crate::tessellated::ImportedMesh;
use crate::turned::{Digits, Places};

/// What the caller built from a file, for [`compare`].
#[derive(Clone, Copy, Debug)]
pub struct Found<'a> {
    /// The parts, as for [`check`](super::check).
    parts: &'a [PartBodies],
    /// The bodies measured in their part's coordinates, as for [`check`](super::check).
    measured: &'a BTreeMap<usize, Measured>,
    /// Where the parts are.
    tree: Option<&'a ProductTree>,
    /// The bodies' boxes in their part's coordinates.
    boxes: Option<&'a BTreeMap<usize, Extent3d>>,
    /// The areas of faces and lengths of edges.
    sizes: Option<&'a BTreeMap<u64, f64>>,
    /// The meshes read.
    meshes: Option<&'a [ImportedMesh]>,
    /// The user attributes read.
    attributes: Option<&'a crate::attributes::Read>,
    /// The PMI read.
    pmi: Option<&'a crate::pmi::Read>,
    limits: Limits,
}

impl<'a> Found<'a> {
    /// The parts the caller read, and what it measured of the bodies it built of them
    /// ([`needed`] says which bodies that needs).
    #[must_use]
    pub const fn new(parts: &'a [PartBodies], measured: &'a BTreeMap<usize, Measured>) -> Self {
        Self {
            parts,
            measured,
            tree: None,
            boxes: None,
            sizes: None,
            meshes: None,
            attributes: None,
            pmi: None,
            limits: Limits::PRACTICE,
        }
    }

    /// And where they are: the file's product tree as it was read
    /// ([`Imported::products`](crate::Imported::products)). Without it no value of an assembly or
    /// of a placed part is checked, and it is not known where a part's bodies are not all there.
    #[must_use]
    pub const fn placed_by(mut self, tree: &'a ProductTree) -> Self {
        self.tree = Some(tree);
        self
    }

    /// And the box about each body in its part's coordinates, by the index `measured` has it
    /// under: the tight one (`scx_bodyq::tight_body_box`), since a looser one is not what a file
    /// states. Without them no bounding box is checked, and the size a centre's limit goes by is
    /// taken from the volume or the area ([`compare`]).
    #[must_use]
    pub const fn boxed(mut self, boxes: &'a BTreeMap<usize, Extent3d>) -> Self {
        self.boxes = Some(boxes);
        self
    }

    /// And the area (mm²) of faces and the length (mm) of edges, by entity id
    /// ([`measure_items`](super::measure_items)). Without them no value of a face or an edge is
    /// checked.
    #[must_use]
    pub const fn sizes(mut self, sizes: &'a BTreeMap<u64, f64>) -> Self {
        self.sizes = Some(sizes);
        self
    }

    /// And the meshes read from the file's tessellated shapes
    /// ([`Import::meshes`](crate::Import::meshes)). Without them no value of a tessellated
    /// shape is checked, and without the product tree ([`Self::placed_by`]) none of a part's.
    #[must_use]
    pub const fn meshes(mut self, meshes: &'a [ImportedMesh]) -> Self {
        self.meshes = Some(meshes);
        self
    }

    /// And the user attributes read from the file ([`attributes::read`](crate::attributes::read)).
    /// Without them no number of attributes is checked. One the reader left out, over
    /// [`Limits::attributes`](crate::attributes::Limits::attributes) of a part for example, is
    /// not among those found.
    #[must_use]
    pub const fn attributes(mut self, read: &'a crate::attributes::Read) -> Self {
        self.attributes = Some(read);
        self
    }

    /// And the PMI read from the file ([`pmi::read`](crate::pmi::read)). Without it no number of
    /// PMI records is checked.
    #[must_use]
    pub const fn pmi(mut self, read: &'a crate::pmi::Read) -> Self {
        self.pmi = Some(read);
        self
    }

    /// With these limits in place of the default ones.
    #[must_use]
    pub const fn within(mut self, limits: Limits) -> Self {
        self.limits = limits;
        self
    }
}

/// A part the caller read, its body items by entity id.
struct PartRead<'a> {
    bodies: &'a PartBodies,
    items: BTreeMap<u64, Vec<&'a PartItem>>,
}

/// How far the digits of the mapped items that place a body leave open where its centre is, and how far
/// a point of it, mm.
type Open = (Digits, f64);

/// That of each body, by the definition of its part and the caller's index, where mapped items place
/// it. The caller does not say which of several places a body is at: no less than the most of them then.
fn open<'a>(
    placed: &Placed<'a>,
    tree: &'a ProductTree,
    found: &Found<'_>,
    parts: &BTreeMap<u64, PartRead<'_>>,
) -> BTreeMap<(u64, usize), Open> {
    let mut out = BTreeMap::new();
    let bodies = || tree.placed.iter().chain(&tree.alternatives);
    if !bodies().any(|b| b.through.any()) {
        return out;
    }
    let mut places: BTreeMap<(usize, u64), Places<'a>> = BTreeMap::new();
    for b in bodies() {
        let of = places.entry((b.instance, b.body)).or_default();
        of.add(&b.through);
    }
    let places: BTreeMap<_, _> = places.into_iter().map(|(k, of)| (k, of.around())).collect();
    for (&definition, part) in parts {
        let Some((instance, _)) = placed.part(definition) else {
            continue;
        };
        for i in &part.bodies.items {
            let (Some(k), Some(of)) = (i.body, places.get(&(instance, i.item))) else {
                continue;
            };
            let centre = found.measured.get(&k).map(|m| of.digits(m.centroid, 0.0));
            let around = found.boxes.and_then(|boxes| boxes.get(&k)).map(|&one| {
                let [[ax, ay, az], [bx, by, bz]] = corners(one);
                let middle = [0.5 * (ax + bx), 0.5 * (ay + by), 0.5 * (az + bz)];
                of.digits(middle, 0.5 * diagonal(one)).open
            });
            let open = (centre.unwrap_or(Digits::NONE), around.unwrap_or(0.0));
            out.insert((definition, k), open);
        }
    }
    out
}

/// The box about bodies, and how far the digits of their places leave open where these are, mm.
type Boxed = (Extent3d, f64);

/// What the items an aspect names add up to.
#[derive(Clone, Copy)]
#[allow(clippy::large_enum_variant)] // a plain `Copy` value, one for each aspect answered for
enum Named {
    /// Bodies of a part: their solids, their sheets, and the box about them.
    Bodies([Totals; 2], Result<Boxed, Why>),
    /// The area of faces, the first of which is `item`.
    Faces { item: u64, area: Result<f64, Why> },
    /// The length of edges, the first of which is `item`.
    Edges { item: u64, length: Result<f64, Why> },
    /// Nothing any value is compared for.
    Not(Why),
}

/// What a property's values are of.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Family {
    /// Exact geometry.
    Geometry,
    /// An assembly's structure.
    Assembly,
    /// Tessellated shapes.
    Mesh,
    /// The numbers of user attributes.
    Attributes,
    /// The numbers of PMI records.
    Pmi,
}

impl Family {
    /// Each with the name of its properties, in the order they are answered for.
    const ALL: [(Self, &str); 5] = [
        (Self::Geometry, NAME),
        (Self::Assembly, assembly::NAME),
        (Self::Mesh, meshes::NAME),
        (Self::Attributes, attributes::NAME),
        (Self::Pmi, pmi::NAME),
    ];
}

/// An item as something has it: of what (and of which entity, where the answer goes by that), in
/// which representation, whose context has the units
/// of its points, and the item. What several properties have in common is answered for once.
type Shared = (On, Option<u64>, Option<u64>, u64);

/// The answers so far, and what they were made from.
struct Comparison<'a> {
    ex: &'a Exchange,
    found: Found<'a>,
    /// The first of the caller's parts for each definition.
    parts: BTreeMap<u64, PartRead<'a>>,
    placed: Option<Placed<'a>>,
    /// What the digits of the mapped items leave open.
    open: BTreeMap<(u64, usize), Open>,
    /// Why the solids (`false`) or sheets of a definition's own shape are not all in the tree,
    /// where they are not.
    lacking: BTreeMap<(u64, bool), Why>,
    /// The first item of each definition's own shape that is not in the file.
    dangling: BTreeMap<u64, u64>,
    /// The definitions that place a body that is not in the tree. With nothing else in one the
    /// caller does not know it for an assembly.
    placing: BTreeSet<u64>,
    meshes: Option<Meshes<'a>>,
    attributes: Attributes,
    pmi: Option<Records>,
    /// What the tessellated items each aspect names add up to.
    named_meshes: BTreeMap<u64, Result<Sizes, Why>>,
    /// What the file's aspects name, once one is asked for.
    aspects: Option<Aspects<'a>>,
    /// What each aspect answered for names.
    named: BTreeMap<u64, Named>,
    /// The box about each definition's own bodies.
    boxed: BTreeMap<u64, Result<Boxed, Why>>,
    /// The items the file hides, once a part's box is asked for.
    hidden: Option<BTreeSet<u64>>,
    /// The names of the parts, occurrences and aspects answered for.
    names: BTreeMap<u64, Arc<str>>,
    /// The totals of each definition's own solids (`false`) and sheets.
    own: BTreeMap<(u64, bool), Totals>,
    /// Those of all in and below each instance.
    below: BTreeMap<bool, Vec<Totals>>,
    scales: Scales,
    answers: Vec<Answer>,
}

impl<'a> Comparison<'a> {
    fn new(ex: &'a Exchange, found: Found<'a>) -> Self {
        let mut parts = BTreeMap::new();
        for part in found.parts {
            parts.entry(part.definition).or_insert_with(|| {
                let mut items: BTreeMap<u64, Vec<&PartItem>> = BTreeMap::new();
                for i in &part.items {
                    items.entry(i.item).or_default().push(i);
                }
                PartRead {
                    bodies: part,
                    items,
                }
            });
        }
        let placed = found.tree.map(|tree| Placed::new(ex, tree));
        let of = placed.as_ref().zip(found.tree);
        Self {
            ex,
            found,
            open: of.map_or_default(|(placed, tree)| open(placed, tree, &found, &parts)),
            parts,
            placed,
            lacking: found.tree.map_or_default(lacking),
            dangling: found.tree.map_or_default(dangling),
            placing: found.tree.map_or_default(placing),
            meshes: found.meshes.map(|m| Meshes::new(m, found.tree)),
            attributes: Attributes::new(ex, found.attributes),
            pmi: found.pmi.map(|read| Records::new(ex, read)),
            named_meshes: BTreeMap::new(),
            aspects: None,
            named: BTreeMap::new(),
            boxed: BTreeMap::new(),
            hidden: None,
            names: BTreeMap::new(),
            own: BTreeMap::new(),
            below: BTreeMap::new(),
            scales: Scales::new(),
            answers: Vec::new(),
        }
    }

    /// Adds the answer for a value the item of `by` states, or its property as a whole.
    fn answer(
        &mut self,
        on: On,
        kind: Kind,
        by: Option<(&Property<'_>, Option<u64>)>,
        said: impl Into<Said>,
    ) {
        let Said(outcome, compared) = said.into();
        let name = match on {
            On::Part(id) | On::Occurrence(id) | On::Aspect(id) | On::Group(id) => {
                Arc::clone(self.names.entry(id).or_insert_with(|| {
                    let part = self.parts.get(&id).map(|p| p.bodies.name.as_str());
                    let name = part
                        .or_else(|| items::name(self.ex, id))
                        .or_else(|| attributes::group_name(self.ex, id))
                        .or_else(|| self.placed.as_ref()?.name(id));
                    Arc::from(name.unwrap_or_default().trim())
                }))
            }
            On::Other(_) => Arc::default(),
        };
        self.answers.push(Answer {
            on,
            name,
            kind,
            property: by.map(|b| b.0.id),
            representation: by.and_then(|b| b.0.representation),
            item: by.and_then(|b| b.1),
            outcome,
            compared,
        });
    }

    /// The totals of definition `#definition`'s own solids, or sheets.
    fn own(&mut self, definition: u64, sheets: bool) -> Totals {
        let Some(part) = self.parts.get(&definition) else {
            return Totals::Unknown(Why::NotRead);
        };
        let (ex, items, measured) = (self.ex, &part.bodies.items, self.found.measured);
        let lacks = self.lacking.get(&(definition, sheets));
        let dangling = self.dangling.get(&definition).copied();
        let open = |k| self.open.get(&(definition, k)).map(|open| open.0);
        *self.own.entry((definition, sheets)).or_insert_with(|| {
            match (totals(ex, items, sheets, measured, open), lacks) {
                (Totals::Known(_), Some(&why)) => Totals::Unknown(why),
                (Totals::Known(sum), None) => Totals::Known(Sum { dangling, ..sum }),
                (own, _) => own,
            }
        })
    }

    /// The totals of the solids, or sheets, that occurrence `#occurrence` places.
    fn placed(&mut self, occurrence: u64, sheets: bool) -> Totals {
        let Some(placed) = self.placed.take() else {
            return Totals::Unknown(Why::NotRead);
        };
        if !self.below.contains_key(&sheets) {
            let sums = placed.sums(sheets, |definition| self.own(definition, sheets));
            self.below.insert(sheets, sums);
        }
        let sums = self.below.get(&sheets).map_or(&[][..], Vec::as_slice);
        let total = placed.of_occurrence(occurrence, sums);
        self.placed = Some(placed);
        total
    }

    /// What aspect `#aspect` names.
    fn group(&mut self, aspect: u64, walk: &mut Walk) -> Result<Group, Why> {
        let ex = self.ex;
        let aspects = self.aspects.get_or_insert_with(|| Aspects::new(ex));
        aspects.group(ex, aspect, walk)
    }

    /// What the items aspect `#aspect` names add up to.
    fn named(&mut self, aspect: u64, walk: &mut Walk) -> Named {
        if let Some(named) = self.named.get(&aspect) {
            return *named;
        }
        let first = |ids: &BTreeSet<u64>| ids.first().copied().unwrap_or(aspect);
        let named = match self.group(aspect, walk) {
            Ok(Group::Faces(ids)) => Named::Faces {
                item: first(&ids),
                area: self.size(&ids),
            },
            Ok(Group::Edges(ids)) => Named::Edges {
                item: first(&ids),
                length: self.size(&ids),
            },
            Ok(Group::Bodies(ids)) => match self.bodies(aspect, &ids, walk) {
                Ok((definition, items)) => {
                    let of = || items.iter().copied();
                    let open = |k| self.open.get(&(definition, k)).map(|open| open.0);
                    let sum = |sheets| totals(self.ex, of(), sheets, self.found.measured, open);
                    Named::Bodies([sum(false), sum(true)], self.boxed(definition, of()))
                }
                Err(why) => Named::Not(why),
            },
            Ok(Group::Meshes(ids)) => Named::Not(Why::Item { item: first(&ids) }),
            Err(why) => Named::Not(why),
        };
        self.named.insert(aspect, named);
        named
    }

    /// The outcome for a figure of tessellated shapes that reads.
    fn mesh(&mut self, on: On, stated: Figure, walk: &mut Walk) -> Judged {
        let found = match on {
            On::Part(definition) => match (&mut self.meshes, &self.placed) {
                (None, _) => Err(Why::NoMeshes),
                (Some(_), None) => Err(Why::NotRead),
                (Some(meshes), Some(placed)) => meshes.part(placed, definition, stated.0),
            },
            On::Occurrence(_) => Err(Why::Unsupported),
            On::Aspect(aspect) => self.named_meshes(aspect, walk),
            On::Group(_) | On::Other(_) => Err(Why::NotOfAPart),
        };
        meshes::judged(stated, &found, &self.found.limits)
    }

    /// What the tessellated items aspect `#aspect` names add up to.
    fn named_meshes(&mut self, aspect: u64, walk: &mut Walk) -> Result<Sizes, Why> {
        if let Some(sizes) = self.named_meshes.get(&aspect) {
            return *sizes;
        }
        let sizes = match self.group(aspect, walk) {
            Ok(Group::Meshes(ids)) => match &mut self.meshes {
                Some(meshes) => meshes.named(ids),
                None => Err(Why::NoMeshes),
            },
            Ok(Group::Bodies(ids) | Group::Faces(ids) | Group::Edges(ids)) => Err(Why::Item {
                item: ids.first().copied().unwrap_or(aspect),
            }),
            Err(why) => Err(why),
        };
        self.named_meshes.insert(aspect, sizes);
        sizes
    }

    /// The total size of the faces, or edges, `ids`.
    fn size(&self, ids: &BTreeSet<u64>) -> Result<f64, Why> {
        let mut total = 0.0;
        for &item in ids {
            let size = self.found.sizes.and_then(|sizes| sizes.get(&item));
            let size = size.filter(|x| x.is_finite());
            total += size.ok_or(Why::ItemUnmeasured { item })?;
        }
        Ok(total)
    }

    /// The part whose aspect `#aspect` is, and the body items `ids` of it: a surface model is its shells
    /// where the caller read those.
    fn bodies(
        &self,
        aspect: u64,
        ids: &BTreeSet<u64>,
        walk: &mut Walk,
    ) -> Result<(u64, Vec<&'a PartItem>), Why> {
        let shape = items::shape(self.ex, aspect).and_then(|shape| shape_of(self.ex, shape));
        let Some(On::Part(definition)) = shape else {
            return Err(Why::NotOfAPart);
        };
        let part = self.parts.get(&definition).ok_or(Why::NotRead)?;
        let mut out = Vec::new();
        // Many aspects can name one item that became many bodies: each time they are gone through
        // counts.
        let take = |out: &mut Vec<&'a PartItem>, read: &[&'a PartItem], walk: &mut Walk| {
            for &item in read {
                if !walk.step() {
                    return Err(Why::TooMany);
                }
                out.push(item);
            }
            Ok(())
        };
        for &id in ids {
            let own = part.items.get(&id).map_or(&[][..], Vec::as_slice);
            let before = out.len();
            take(&mut out, own, walk)?;
            if out.len() == before {
                for shell in items::shells(self.ex, id)? {
                    if !walk.step() {
                        return Err(Why::TooMany);
                    }
                    let shell = shell.as_ref_id().ok_or(Why::Unreadable { entity: id })?;
                    // One the caller has nothing of is missing from the total of the others.
                    let read = part.items.get(&shell).ok_or(Why::Item { item: shell })?;
                    take(&mut out, read, walk)?;
                }
            }
            if out.len() == before {
                return Err(Why::Item { item: id });
            }
        }
        Ok((definition, out))
    }

    /// The box about definition `#definition`'s own `items`: those the file does not hide, as
    /// the practice has it (section 4.11).
    fn extent(&mut self, definition: u64, items: &'a [PartItem]) -> Result<Boxed, Why> {
        if let Some(extent) = self.boxed.get(&definition) {
            return *extent;
        }
        let lacks = |sheets| self.lacking.get(&(definition, sheets)).copied();
        let lacks = lacks(false).or_else(|| lacks(true));
        let extent = if self.found.boxes.is_some() {
            let ex = self.ex;
            let hidden = self
                .hidden
                .get_or_insert_with(|| presentation(ex).invisible);
            let shown: Vec<&PartItem> =
                items.iter().filter(|i| !hidden.contains(&i.item)).collect();
            match (self.boxed(definition, shown), lacks) {
                (Ok(_) | Err(Why::NoBodies), Some(why)) => Err(why),
                (all, _) => all,
            }
        } else {
            Err(Why::NoBoxes)
        };
        self.boxed.insert(definition, extent);
        extent
    }

    /// The box about `items` of the part of definition `#definition`.
    fn boxed(
        &self,
        definition: u64,
        items: impl IntoIterator<Item = &'a PartItem>,
    ) -> Result<Boxed, Why> {
        let boxes = self.found.boxes.ok_or(Why::NoBoxes)?;
        let mut all: Option<Boxed> = None;
        for i in items {
            let bodies = |why| Why::Bodies { why, item: i.item };
            let k = i.body.ok_or_else(|| bodies(Unchecked::NotImported))?;
            let one = *boxes.get(&k).ok_or_else(|| bodies(Unchecked::Unmeasured))?;
            let open = self.open.get(&(definition, k)).map_or(0.0, |open| open.1);
            all = Some(all.map_or((one, open), |(all, most)| (all.union(one), open.max(most))));
        }
        all.ok_or(Why::NoBodies)
    }

    /// The outcome for a figure that reads.
    fn figure(&mut self, on: On, stated: Figure, walk: &mut Walk) -> Judged {
        let (kind, value) = stated;
        let sheets = matches!(kind, Kind::SheetArea | Kind::SheetCentre);
        let limits = self.found.limits;
        let (sum, extent) = match on {
            On::Part(definition) => {
                let Some(part) = self.parts.get(&definition) else {
                    return Judged::Skipped(Why::NotRead);
                };
                if part.bodies.assembly || self.placing.contains(&definition) {
                    return Judged::Skipped(Why::Assembly);
                }
                let items = &part.bodies.items;
                let extent = self.extent(definition, items);
                (self.own(definition, sheets), extent)
            }
            On::Occurrence(occurrence) => (self.placed(occurrence, sheets), Err(Why::Unsupported)),
            On::Aspect(aspect) => match self.named(aspect, walk) {
                Named::Bodies([solids, open], extent) => {
                    (if sheets { open } else { solids }, extent)
                }
                Named::Faces { item, area } => {
                    let compared = matches!(kind, Kind::Area | Kind::SheetArea);
                    return sized(item, value, compared, area, limits.area);
                }
                Named::Edges { item, length } => {
                    return sized(item, value, kind == Kind::Length, length, limits.length);
                }
                Named::Not(why) => return Judged::Skipped(why),
            },
            On::Group(_) | On::Other(_) => return Judged::Skipped(Why::NotOfAPart),
        };
        let dangling = match (on, &sum) {
            (On::Part(definition), _) => self.dangling.get(&definition).copied(),
            (_, Totals::Known(sum)) => sum.dangling,
            _ => None,
        };
        let judged = match (kind, value) {
            (Kind::Length, _) => Judged::Skipped(Why::Unsupported),
            (Kind::BoundingBox, Value::Box(stated)) => match extent {
                Ok((found, open)) => {
                    box_by_digits(judged_box(stated, found, limits.corner), open, 0.0)
                }
                Err(why) => Judged::Skipped(why),
            },
            _ => {
                let size = |sum: &Sum| match extent {
                    Ok((extent, _)) => diagonal(extent),
                    Err(_) if sheets => sum.area.sqrt(),
                    Err(_) => 3.0_f64.sqrt() * cbrt(sum.volume),
                };
                match on {
                    On::Part(definition) => {
                        let sums = |sheets| self.own(definition, sheets);
                        judged_of_part(stated, sums, &limits, size)
                    }
                    _ => judged(stated, &sum, &limits, size),
                }
            }
        };
        // With an item gone that nobody knows, a value that is that of what is there says that
        // nothing it is of is gone. Any other may be right of what was there.
        match (judged, dangling) {
            (Judged::Off { .. }, Some(item)) => Judged::Skipped(Why::Dangling { item }),
            (judged, _) => judged,
        }
    }

    /// What item `#item` of an assembly's property says of `on`.
    fn structural(
        &self,
        on: On,
        property: &Property<'a>,
        item: u64,
    ) -> Result<(Kind, Judged), Unread<'a>> {
        let stated = assembly::stated(self.ex, item, property)?;
        let judged = match (on, &self.placed) {
            (On::Part(definition), Some(placed)) => {
                placed.judged(definition, stated, &self.found.limits)
            }
            (On::Part(_), None) => Judged::Skipped(Why::NotRead),
            _ => Judged::Skipped(Why::NotOfAPart),
        };
        Ok((stated.kind(), judged))
    }

    /// What item `#item` says of the number of user attributes of `on`.
    fn attributes(&self, on: On, item: u64) -> Result<(Kind, Judged), Unread<'a>> {
        let (count, n) = self.attributes.numbers().stated(self.ex, item)?;
        let of = match (on, count) {
            (On::Group(id), AttributeCount::InGroup) => Some(id),
            (_, AttributeCount::InGroup) => None,
            (On::Part(id), _) => Some(id),
            _ => None,
        };
        let judged = match of {
            Some(_) if self.found.attributes.is_none() => Judged::Skipped(Why::NoAttributes),
            Some(of) => self.attributes.judged(of, count, n),
            None => Judged::Skipped(Why::NotOfAPart),
        };
        Ok((Kind::Attributes(count), judged))
    }

    /// What item `#item` of a property of `#shape`, that of `on`, says of its PMI.
    fn pmi(&self, on: On, shape: Option<u64>, item: u64) -> Result<(Kind, Judged), Unread<'a>> {
        let (count, n) = pmi::stated(self.ex, item)?;
        let shape = shape.filter(|_| matches!(on, On::Part(_)));
        let judged = match (&self.pmi, shape) {
            (None, _) => Judged::Skipped(Why::NoPmi),
            (Some(records), Some(shape)) => records.judged(self.ex, shape, count, n),
            (Some(_), None) => Judged::Skipped(Why::NotOfAPart),
        };
        Ok((Kind::Pmi(count), judged))
    }

    /// The answers for how many attributes the file says each of its groups has, where that is
    /// stated of the group's own definition. Which items are such numbers is
    /// [`Numbers::says`](super::Numbers::says)'s to tell, as it is for the attribute reader.
    fn groups(&mut self, walk: &mut Walk) {
        let kind = Kind::Attributes(AttributeCount::InGroup);
        // Anything else there is a value of the group, and none of its attributes'.
        let known = self.attributes.numbers();
        let numbers: BTreeSet<u64> = known.items_of(AttributeCount::InGroup).collect();
        if numbers.is_empty() {
            return;
        }
        // Most representations have none: each is looked through once.
        let mut lists: BTreeMap<Option<u64>, Vec<u64>> = BTreeMap::new();
        let of_groups = properties_that(self.ex, |id, _| known.is_group(id) || !known.is_check(id));
        let mut seen = BTreeSet::new();
        for property in &of_groups {
            let list = lists.entry(property.representation).or_insert_with(|| {
                let items = property.items.unwrap_or(&[]).iter();
                let items = items.filter_map(Param::as_ref_id);
                items.filter(|item| numbers.contains(item)).collect()
            });
            for &item in &*list {
                if !walk.step() {
                    return;
                }
                if !seen.insert((property.id, item)) {
                    continue;
                }
                let on = On::Group(property.id);
                let numbers = self.attributes.numbers();
                let says = numbers.says(self.ex, property.id, item);
                let entity = numbers.association(property.id);
                let read = self.found.attributes.is_some();
                let judged = match (says, entity) {
                    (Says::Value, _) => continue,
                    (Says::Open, Some(entity)) if read => self
                        .attributes(on, item)
                        .map(|(kind, _)| (kind, Judged::Skipped(Why::Attribute { entity }))),
                    _ => self.attributes(on, item),
                };
                let outcome: Said = match judged {
                    Ok((_, judged)) => judged.into(),
                    Err(_) => Outcome::NotChecked {
                        why: Why::Unreadable { entity: item },
                    }
                    .into(),
                };
                self.answer(on, kind, Some((property, Some(item))), outcome);
            }
        }
    }

    /// The outcome for a figure of `family` that reads.
    fn judged(&mut self, family: Family, on: On, stated: Figure, walk: &mut Walk) -> Judged {
        if family == Family::Mesh {
            self.mesh(on, stated, walk)
        } else {
            self.figure(on, stated, walk)
        }
    }

    /// The answers for what `property`, one of `family`, states.
    fn property(
        &mut self,
        property: &Property<'a>,
        family: Family,
        seen: &mut BTreeSet<Shared>,
        walk: &mut Walk,
    ) {
        // An assembly's number of children is a property of its definition, not of its shape.
        let of = |of| match family {
            Family::Assembly | Family::Pmi if is_definition(self.ex, of) => Some(On::Part(of)),
            Family::Attributes => attributes::on(self.ex, of),
            Family::Pmi if is_occurrence(self.ex, of) => Some(On::Occurrence(of)),
            _ => shape_of(self.ex, of),
        };
        let on = property.of.and_then(of).unwrap_or(On::Other(property.of));
        // What a file states of a single PMI record is `crate::pmi::elements`'.
        let of_a_record =
            |of| self.ex.get(of).is_some() && !matches!(on, On::Part(_) | On::Occurrence(_));
        if family == Family::Pmi && property.of.is_some_and(of_a_record) {
            return;
        }
        let unreadable = Outcome::NotChecked {
            why: Why::Unreadable {
                entity: property.representation.unwrap_or(property.id),
            },
        };
        let Some(items) = property.items else {
            self.answer(on, Kind::Other, Some((property, None)), unreadable);
            return;
        };
        // The values of names this crate does not compare are said once for each name, and a
        // cloud of sampling points, which has a point per item, once.
        let unsupported = Outcome::NotChecked {
            why: Why::Unsupported,
        };
        if property.is_cloud() {
            self.answer(on, Kind::Other, Some((property, None)), unsupported);
            return;
        }
        let mut names: BTreeSet<&str> = BTreeSet::new();
        // The corners of a box, which are compared together.
        let mut corners: Vec<Result<[f64; 3], Why>> = Vec::new();
        let (kinds, about) = match family {
            Family::Mesh => (&Kind::TESSELLATED, Kind::MeshBox),
            _ => (&Kind::GEOMETRIC, Kind::BoundingBox),
        };
        // PMI is counted by the shape it is on: a part can have several, and its definition none.
        let target = property.of.filter(|_| family == Family::Pmi);
        let mut all_refer = true;
        for item in items {
            if !walk.step() {
                return;
            }
            let Some(item) = item.as_ref_id() else {
                // The representation lists something that is no item: said once for it.
                if all_refer {
                    self.answer(on, Kind::Other, Some((property, None)), unreadable);
                }
                all_refer = false;
                continue;
            };
            if !seen.insert((on, target, property.representation, item)) {
                continue;
            }
            let read = match family {
                Family::Assembly => self.structural(on, property, item),
                Family::Attributes => self.attributes(on, item),
                Family::Pmi => self.pmi(on, property.of, item),
                Family::Geometry | Family::Mesh => {
                    match figure(self.ex, item, property.length, kinds, &mut self.scales) {
                        Ok((kind, Value::Point(corner))) if kind.is_box() => {
                            corners.push(Ok(corner));
                            continue;
                        }
                        Ok(stated) => Ok((stated.0, self.judged(family, on, stated, walk))),
                        Err(unread) => Err(unread),
                    }
                }
            };
            let (kind, outcome) = match read {
                Ok((kind, judged)) => (kind, judged.into()),
                Err(Unread::Name(name)) => {
                    if !names.insert(name) {
                        continue;
                    }
                    (Kind::Other, unsupported.into())
                }
                Err(Unread::Value(kind)) => {
                    let why = Why::Unreadable { entity: item };
                    (kind, Outcome::NotChecked { why }.into())
                }
                Err(Unread::Unit(kind, unit)) => {
                    let unit = if kind.is_point() {
                        property.context
                    } else {
                        unit
                    };
                    let why = Why::Unit { unit };
                    (kind, Outcome::NotChecked { why }.into())
                }
            };
            if let (true, Said(Outcome::NotChecked { why }, _)) = (kind.is_box(), &outcome) {
                corners.push(Err(*why));
                continue;
            }
            self.answer(on, kind, Some((property, Some(item))), outcome);
        }
        if corners.is_empty() {
            return;
        }
        let why = |why| Said::from(Outcome::NotChecked { why });
        let corners: Result<Vec<[f64; 3]>, Why> = corners.into_iter().collect();
        let outcome = match corners.as_deref() {
            Ok(&[a, b]) => {
                let stated = (about, Value::Box(box_of(a, b)));
                self.judged(family, on, stated, walk).into()
            }
            Ok(_) => why(Why::Unreadable {
                entity: property.representation.unwrap_or(property.id),
            }),
            Err(cause) => why(*cause),
        };
        self.answer(on, about, Some((property, None)), outcome);
    }

    /// An answer for each value the practice has every file state and this file does not: of a
    /// part (section 4.5's "important agreement") its solids' volume, area and centre and its
    /// surface models' area and centre; of an assembly (section 7) its number of children and
    /// its notional solids centroid; of a part with triangles their number, area and centre (the
    /// practice for tessellated geometry, section 8.4); of a part with user attributes how many
    /// there are of each kind it has.
    fn not_stated(&mut self) {
        let mut stated: BTreeSet<(On, Kind)> = BTreeSet::new();
        for a in &self.answers {
            // A wetted area stands for the surface area (the practice's figure 21).
            let kind = match a.kind {
                Kind::WettedArea => Kind::Area,
                kind => kind,
            };
            stated.insert((a.on, kind));
        }
        let mut wanted: Vec<(u64, &[Kind])> = Vec::new();
        for (&definition, part) in &self.parts {
            let part = part.bodies;
            if part.assembly || self.placing.contains(&definition) {
                continue;
            }
            if part.items.iter().any(|i| solid(self.ex, i.item)) {
                wanted.push((definition, &[Kind::Volume, Kind::Area, Kind::Centre]));
            }
            if part.items.iter().any(|i| !solid(self.ex, i.item)) {
                wanted.push((definition, &[Kind::SheetArea, Kind::SheetCentre]));
            }
        }
        for definition in self.placed.iter().flat_map(Placed::assemblies) {
            wanted.push((definition, &[Kind::Children, Kind::NotionalCentre]));
        }
        if let (Some(meshes), Some(placed)) = (&self.meshes, &self.placed) {
            for (definition, _) in placed.parts() {
                if meshes.has_facets(placed, definition) {
                    wanted.push((
                        definition,
                        &[Kind::Facets, Kind::MeshArea, Kind::MeshCentre],
                    ));
                }
            }
        }
        let mut wanted: Vec<(On, Kind)> = wanted
            .into_iter()
            .flat_map(|(part, kinds)| kinds.iter().map(move |&kind| (On::Part(part), kind)))
            .collect();
        let numbers = self.attributes.of_parts();
        wanted.extend(numbers.map(|(part, count)| (On::Part(part), Kind::Attributes(count))));
        for (on, kind) in wanted {
            if !stated.contains(&(on, kind)) {
                self.answer(on, kind, None, Outcome::NotStated);
            }
        }
    }
}

/// An outcome, and how near it was where two values were compared.
struct Said(Outcome, Option<Compared>);

impl From<Outcome> for Said {
    fn from(outcome: Outcome) -> Self {
        Self(outcome, None)
    }
}

impl From<Judged> for Said {
    fn from(judged: Judged) -> Self {
        match judged {
            Judged::Matches(compared) => Self(Outcome::Matches, compared),
            Judged::Off {
                stated,
                found,
                compared,
            } => Self(Outcome::Differs { stated, found }, compared),
            Judged::Skipped(why) => Outcome::NotChecked { why }.into(),
        }
    }
}

/// The file's `stated` against the total size of faces or edges, the first of which is `item`;
/// `compared`: it is the value of them this crate compares.
fn sized(item: u64, stated: Value, compared: bool, found: Result<f64, Why>, limit: f64) -> Judged {
    match (stated, found) {
        (Value::Number(stated), Ok(found)) if compared => scalar(stated, found, limit),
        (Value::Number(_), Err(why)) if compared => Judged::Skipped(why),
        _ => Judged::Skipped(Why::Item { item }),
    }
}

/// The box two opposite corners give, by its least and its greatest.
fn box_of(a: [f64; 3], b: [f64; 3]) -> [[f64; 3]; 2] {
    let ([ax, ay, az], [bx, by, bz]) = (a, b);
    [
        [ax.min(bx), ay.min(by), az.min(bz)],
        [ax.max(bx), ay.max(by), az.max(bz)],
    ]
}

/// The definition of each part's first instance in `tree`, by that instance: it is where the parts
/// have what is compared.
fn first(tree: &ProductTree) -> BTreeMap<usize, u64> {
    let mut first: BTreeMap<usize, usize> = BTreeMap::new();
    for (i, instance) in tree.instances.iter().enumerate() {
        first.entry(instance.part).or_insert(i);
    }
    let first = first.into_iter();
    first
        .filter_map(|(part, i)| Some((i, tree.parts.get(part)?.definition)))
        .collect()
}

/// Why the solids (`false`) or sheets of a definition's own shape are not all in `tree`, for those
/// that lack some.
fn lacking(tree: &ProductTree) -> BTreeMap<(u64, bool), Why> {
    let first = first(tree);
    let definition = |i: usize| first.get(&i).copied();
    let mut out = BTreeMap::new();
    for l in tree.lacking.iter().filter(|l| l.alternative.is_none()) {
        for (sheets, item) in [(false, l.solid), (true, l.sheet)] {
            if let Some((definition, item)) = definition(l.instance).zip(item) {
                out.insert((definition, sheets), Why::LeftOut { item });
            }
        }
    }
    for c in &tree.bodies_cut {
        for (sheets, cut) in [(false, c.solids), (true, c.sheets)] {
            if let Some(definition) = definition(c.instance).filter(|_| cut) {
                out.entry((definition, sheets)).or_insert(Why::TooMany);
            }
        }
    }
    out
}

/// The first item of each definition's own shape that is not in the file, for those with one.
fn dangling(tree: &ProductTree) -> BTreeMap<u64, u64> {
    let first = first(tree);
    let all = tree.dangling.iter();
    all.filter_map(|d| Some((*first.get(&d.instance)?, d.item)))
        .collect()
}

/// The definitions that place a body that is not in `tree`.
fn placing(tree: &ProductTree) -> BTreeSet<u64> {
    let mut out = BTreeSet::new();
    for l in &tree.lacking_uses {
        let part = tree.instances.get(l.instance).map(|i| i.part);
        let part = part.and_then(|part| tree.parts.get(part));
        if l.solids.or(l.sheets).is_some() {
            out.extend(part.map(|part| part.definition));
        }
    }
    out
}

/// The name the file gives unit `#id`, or else the first unit it is derived from that has one: a
/// `CONVERSION_BASED_UNIT`'s or a `CONTEXT_DEPENDENT_UNIT`'s (for a message about
/// [`Why::Unit`]). `None` when there is none. It goes through the unit's elements, of which a
/// file can have many: ask once for each unit, not for each value.
#[must_use]
pub fn unit_name(ex: &Exchange, id: u64) -> Option<&str> {
    let own = |id: u64| {
        let e = ex.get(id)?;
        ["CONVERSION_BASED_UNIT", "CONTEXT_DEPENDENT_UNIT"]
            .into_iter()
            .find_map(|n| e.record(n)?.iter().find_map(Param::as_str))
    };
    own(id).or_else(|| {
        super::elements(ex, id)?
            .iter()
            .filter_map(|x| {
                let element = ex.get(x.as_ref_id()?)?;
                element.record("DERIVED_UNIT_ELEMENT")?.first()?.as_ref_id()
            })
            .find_map(own)
    })
}

/// The bodies [`compare`] needs measured, in index order: those of the parts `ex` has a geometric
/// validation property of, whatever is in it, those it has one of by themselves, and with `tree`
/// those of the parts in and below each occurrence it has one of. `parts` and `tree` are what
/// [`Found`] is given. ([`covered`](super::covered) says which [`check`](super::check) needs, by
/// the figures [`read`](super::read) gives.)
#[must_use]
pub fn needed(ex: &Exchange, parts: &[PartBodies], tree: Option<&ProductTree>) -> Vec<usize> {
    let none = BTreeMap::new();
    let mut found = Found::new(parts, &none);
    found.tree = tree;
    let mut c = Comparison::new(ex, found);
    let mut walk = Walk::new(ex);
    let (mut definitions, mut occurrences) = (BTreeSet::new(), Vec::new());
    let mut bodies: BTreeSet<usize> = BTreeSet::new();
    let mut aspects: BTreeSet<u64> = BTreeSet::new();
    for property in properties(ex, NAME) {
        match property.of.and_then(|of| shape_of(ex, of)) {
            // An assembly's own bodies are only looked at where an occurrence places it, or a
            // value names them.
            Some(On::Part(definition)) => {
                if c.parts.get(&definition).is_some_and(|p| !p.bodies.assembly) {
                    definitions.insert(definition);
                }
            }
            Some(On::Occurrence(occurrence)) => occurrences.push(occurrence),
            Some(On::Aspect(aspect)) => {
                if !aspects.insert(aspect) {
                    continue;
                }
                if let Ok(Group::Bodies(ids)) = c.group(aspect, &mut walk) {
                    let (_, items) = c.bodies(aspect, &ids, &mut walk).unwrap_or_default();
                    bodies.extend(items.iter().filter_map(|i| i.body));
                }
            }
            _ => {}
        }
    }
    if let Some(placed) = c.placed.as_ref().filter(|_| !occurrences.is_empty()) {
        definitions.extend(placed.below(&occurrences));
    }
    for part in definitions.iter().filter_map(|d| c.parts.get(d)) {
        bodies.extend(part.bodies.items.iter().filter_map(|i| i.body));
    }
    bodies.into_iter().collect()
}

/// What `ex`'s validation properties, geometric, of assemblies, of tessellated shapes, of user
/// attributes and of PMI, state against what was built from it: an [`Answer`] for each value, so
/// that one not checked (in a unit this reader cannot size, of a body that did not come in, of a
/// name this crate does not compare) is told from one that is right. Two kinds of value have one
/// answer together: a cloud of sampling points, and the values of one representation that share a
/// name this crate does not compare.
///
/// The parts and the totals of the geometric ones are [`check`](super::check)'s, and
/// what `check` passes over in silence is an answer here. A measure in a unit whose size the file
/// does not state (a `CONTEXT_DEPENDENT_UNIT`), or a point in a context of such a length, is
/// [`Outcome::NotChecked`]. The two can differ on an item that several representations of a part
/// list: it has an answer here for each, in that one's units, and `check` takes it once, from the
/// first that gives it a size.
///
/// Each kind of value has a limit of its own ([`Limits`], [`Found::within`]). They are wider by
/// default than `check`'s one, so a value can match here that `check` has a mismatch for. A
/// centre's limit goes by the size of what it is the centre of: the space diagonal of its box
/// where the caller gave the boxes ([`Found::boxed`]). Without them, and for a placed part, it is
/// the least diagonal the volume allows, a cube's (√3 times the cube root), or for sheets the
/// side of a square of their area.
///
/// Compared too, with what the caller gives for it:
/// - an assembly's number of children, which must be the same, and its notional solids centroid
///   ([`Found::placed_by`]);
/// - the figures of a placed part: those of all it places, in the assembly's coordinates
///   ([`Found::placed_by`]);
/// - a part's bounding box ([`Found::boxed`]): about the bodies the file does not hide, which are
///   the ones the practice asks for (section 4.11);
/// - the figures of some of a part's bodies, the area of faces and the length of edges
///   ([`Found::sizes`]): the values of [`On::Aspect`]. A centre of faces or edges is not checked;
/// - of a part's tessellated shapes and of single ones ([`Found::meshes`]) the number of facets,
///   the area and centre, the number of segments, the length and centre of curves, the centre of
///   points, and the box;
/// - the numbers of a part's user attributes, by what they are on and by type, and of the
///   attributes in each group ([`Found::attributes`]);
/// - the numbers of a part's PMI records ([`Found::pmi`]). The values a file states of a single
///   record are not among the answers: [`pmi::elements`](crate::pmi::elements) reads those.
///
/// A total is compared only where all it is of is there, as far as the product tree tells: not of
/// a part whose shape has something left out that may be a body ([`Why::LeftOut`]), nor of an
/// assembly with a use of a part left out ([`Why::UseLeftOut`]), nor where a limit ended the read
/// before ([`Why::TooMany`]). Where a shape lists an item that is not in the file, a value that
/// does not match is not said to differ, as the item may have been what it lacks.
///
/// A file whose properties list more than four times as many items as it has entities is compared
/// to there: the last answer is then a [`Why::TooMany`] of the file, and no value is said not to
/// be stated.
#[must_use]
pub fn compare(ex: &Exchange, found: &Found<'_>) -> Report {
    let mut c = Comparison::new(ex, *found);
    let mut walk = Walk::new(ex);
    for (family, name) in Family::ALL {
        let mut seen = BTreeSet::new();
        for property in properties(ex, name) {
            c.property(&property, family, &mut seen, &mut walk);
            if walk.over() {
                break;
            }
        }
    }
    c.groups(&mut walk);
    if walk.over() {
        let why = Why::TooMany;
        let outcome = Outcome::NotChecked { why };
        c.answer(On::Other(None), Kind::Other, None, outcome);
    } else {
        // Cut off, the walk may not have come to where a value is stated.
        c.not_stated();
    }
    Report { answers: c.answers }
}
