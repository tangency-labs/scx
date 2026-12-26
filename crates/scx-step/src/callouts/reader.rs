// Written for solidcorex. Apache-2.0.
//! The read of the callouts: one pass that gathers what refers to what, then each callout.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::budget::Stop;
use scx_p21::Exchange;
use scx_p21::exchange::{Instance, Param};
use scx_p21::part42::read::Reader as P42;
use scx_p21::product::representation_params;
use scx_p21::units::{Units, UnitsFault};

use super::component::path as path_to;
use super::placeholder::{boxed, frame, placeholder};
use super::shapes::{Shapes, mapped, one};
use super::strokes::{path, take};
use super::tessellated::{Tessellation, tessellation};
use super::{
    Budget, Callout, Drawing, Link, LinkTo, Look, MAX_CALLOUTS, MAX_ENTRIES, MAX_ITEMS, MAX_POINTS,
    MAX_TRIANGLES, Plane, Read, Skip, Skipped, word,
};
use crate::ReadOptions;
use crate::pmi::{Reader as PmiReader, Skip as PmiSkip, ToleranceKind};
use crate::presentation::{Line, Long};
use crate::tessellated::Contexts;

/// Longest chain of references followed from a PMI record to its part.
const MAX_STEPS: usize = 8;

/// The drawn PMI of `ex`, in millimetres; `opts` gives the units a representation leaves out. A
/// file with none reads as none; what is not read is listed in [`Read::skipped`].
#[must_use]
pub fn read(ex: &Exchange, opts: &ReadOptions) -> Read {
    read_until(ex, opts, &Stop::new())
}

/// [`read`], until `stop` is set: each callout after that has no drawings and no placeholders and
/// is listed as [`Skip::Cancelled`], and so is each aspect that was still to be followed.
#[must_use]
pub fn read_until(ex: &Exchange, opts: &ReadOptions, stop: &Stop) -> Read {
    let g = Graph::new(ex);
    let mut out = Read::default();
    out.skipped.extend(g.broken.iter().map(|&entity| Skipped {
        entity,
        why: Skip::Broken,
    }));
    let mut groups = g.callouts(&mut out.skipped);
    for c in groups.split_off(groups.len().min(MAX_CALLOUTS)) {
        out.skipped.push(Skipped {
            entity: c.entity,
            why: Skip::TooMuch,
        });
    }
    // Each callout, and each occurrence in it, to the callout's place in `groups`.
    let mut owner: BTreeMap<u64, usize> = BTreeMap::new();
    for (k, c) in groups.iter().enumerate() {
        for id in core::iter::once(&c.entity).chain(&c.contents) {
            owner.entry(*id).or_insert(k);
        }
    }
    let mut readers = Readers::new(ex, opts);
    let mut left = Budget {
        points: MAX_POINTS,
        triangles: MAX_TRIANGLES,
        entries: MAX_ENTRIES,
    };
    planes(&g, &groups, &owner, &mut readers, &mut out);
    let mut links = links(&g, &groups, &owner, &mut out.skipped);
    let mut related: BTreeMap<usize, BTreeSet<u64>> = BTreeMap::new();
    for &(entity, a, b) in &g.relations {
        let (Some(&x), Some(&y)) = (owner.get(&a), owner.get(&b)) else {
            out.skipped.push(Skipped {
                entity,
                why: Skip::NoCallout,
            });
            continue;
        };
        for (from, to) in [(x, y), (y, x)] {
            if let Some(c) = groups.get(to).filter(|_| from != to) {
                related.entry(from).or_default().insert(c.entity);
            }
        }
    }
    let invisible = crate::presentation::presentation(ex).invisible;
    let mut said = BTreeSet::new();
    for (k, c) in groups.iter().enumerate() {
        let holders = || core::iter::once(&c.entity).chain(&c.contents);
        // A plane's models are those of every callout on it.
        let mut shown = |of: &BTreeMap<u64, Vec<u64>>, on: &BTreeSet<u64>| {
            let lists = || holders().chain(on).filter_map(|i| of.get(i));
            if take(&mut left.entries, lists().map(Vec::len).sum()).is_err() {
                out.skipped.push(Skipped {
                    entity: c.entity,
                    why: Skip::TooMuch,
                });
                return BTreeSet::new();
            }
            lists().flatten().copied().collect::<BTreeSet<u64>>()
        };
        let on = shown(&g.on_plane, &BTreeSet::new());
        let models = shown(&g.in_models, &on);
        let links = links.remove(&k).unwrap_or_default();
        let context = holders()
            .chain(&on)
            .find_map(|i| g.context.get(i))
            .copied()
            .or_else(|| {
                let used = links.iter().find_map(|l| g.used.get(&l.entity))?;
                g.contexts.get(used).copied()
            })
            .or_else(|| holders().find_map(|i| g.coordinates.get(i)).copied())
            .flatten();
        // Its links say whose it is, else what its models show, else the context.
        let shape = links
            .iter()
            .find_map(|l| shape_of(ex, l.definition))
            .or_else(|| g.mapped_shape(&models))
            .or_else(|| context.and_then(|c| g.shapes.only(c)));
        let mut callout = Callout {
            entity: c.entity,
            name: ex.get(c.entity).map_or_else(String::new, name),
            shape,
            models: models.into_iter().collect(),
            planes: on.into_iter().collect(),
            drawings: Vec::new(),
            placeholders: Vec::new(),
            links,
            related: related
                .remove(&k)
                .map_or_else(Vec::new, |r| r.into_iter().collect()),
            // The first of a group of occurrences stands for them, but does not hide them.
            hidden: (invisible.contains(&c.entity) && ex.get(c.entity).is_some_and(is_callout))
                || (!c.contents.is_empty() && c.contents.iter().all(|i| invisible.contains(i))),
        };
        // A tessellated drawing may have units where the rest of the callout has none.
        let fault = readers.get(context).err();
        let has_units = |id: &u64| fault.is_none() || is_tessellated(ex, *id);
        if let Some(fault) = fault
            && (c.contents.is_empty() || !c.contents.iter().all(has_units))
        {
            out.skipped.push(Skipped {
                entity: c.entity,
                why: Skip::Units(fault),
            });
        }
        for &id in c.contents.iter().filter(|id| has_units(id)) {
            if stop.is_set() {
                out.skipped.push(Skipped {
                    entity: c.entity,
                    why: Skip::Cancelled,
                });
                callout.drawings.clear();
                callout.placeholders.clear();
                break;
            }
            let mut skipped = Skips {
                list: &mut out.skipped,
                said: &mut said,
            };
            if let Err(why) = occurrence(
                &g,
                &mut readers,
                context,
                id,
                &mut left,
                &mut callout,
                &mut skipped,
            ) {
                skipped.push(Skipped { entity: id, why });
            }
        }
        out.callouts.push(callout);
    }
    aspects(ex, stop, &mut out);
    paths(ex, &mut left.entries, &mut out);
    out
}

/// What was not read of the drawings, each entity once for each kind of cause: a set that many
/// callouts share would else be listed for each of them, more often than the file is long.
pub(super) struct Skips<'a> {
    list: &'a mut Vec<Skipped>,
    said: &'a mut BTreeSet<(u64, &'static str)>,
}

impl Skips<'_> {
    pub(super) fn push(&mut self, s: Skipped) {
        // What the budget has no room for it may have had room for before: that is said each time.
        if s.why == Skip::TooMuch || self.said.insert((s.entity, s.why.name())) {
            self.list.push(s);
        }
    }
}

/// A callout before it is read: its entity and its contents, in the order of the file.
struct Group {
    entity: u64,
    contents: Vec<u64>,
}

/// What an annotation occurrence is, by its entity type.
#[derive(Clone, Copy, PartialEq)]
enum Occurrence {
    /// Drawn: what with is its item's to say.
    Drawn,
    Placeholder,
    /// Characters, a symbol or a picture.
    Other,
}

fn occurrence_kind(e: &Instance) -> Option<Occurrence> {
    let of = |name: &str| match name {
        "ANNOTATION_OCCURRENCE"
        | "ANNOTATION_CURVE_OCCURRENCE"
        | "ANNOTATION_FILL_AREA_OCCURRENCE"
        | "TESSELLATED_ANNOTATION_OCCURRENCE"
        | "LEADER_CURVE"
        | "DIMENSION_CURVE"
        | "PROJECTION_CURVE" => Some(Occurrence::Drawn),
        "ANNOTATION_PLACEHOLDER_OCCURRENCE"
        | "ANNOTATION_PLACEHOLDER_OCCURRENCE_WITH_LEADER_LINE" => Some(Occurrence::Placeholder),
        "ANNOTATION_TEXT_OCCURRENCE"
        | "ANNOTATION_SYMBOL_OCCURRENCE"
        | "ANNOTATION_POINT_OCCURRENCE"
        | "ANNOTATION_SUBFIGURE_OCCURRENCE"
        | "TERMINATOR_SYMBOL"
        | "LEADER_TERMINATOR"
        | "DIMENSION_CURVE_TERMINATOR"
        | "EXTERNAL_IMAGE_PLACEMENT_IN_CALLOUT" => Some(Occurrence::Other),
        _ => None,
    };
    // A complex one has its supertypes' records too, which say less.
    let kinds = || e.records().iter().filter_map(|r| of(&r.name));
    kinds()
        .find(|k| *k != Occurrence::Drawn)
        .or_else(|| kinds().next())
}

/// Whether an entity type is a `DRAUGHTING_CALLOUT` or a subtype of it (ISO 10303-101 and 242).
fn is_callout(e: &Instance) -> bool {
    e.records().iter().any(|r| {
        r.name.ends_with("_CALLOUT") && r.name != "EXTERNAL_IMAGE_PLACEMENT_IN_CALLOUT"
            || matches!(
                r.name.as_str(),
                "DRAUGHTING_ELEMENTS"
                    | "ANGULAR_DIMENSION"
                    | "CURVE_DIMENSION"
                    | "DIAMETER_DIMENSION"
                    | "LEADER_DIRECTED_DIMENSION"
                    | "LINEAR_DIMENSION"
                    | "ORDINATE_DIMENSION"
                    | "RADIUS_DIMENSION"
            )
    })
}

/// The name of a representation item: a simple instance's first attribute, a complex one's
/// `REPRESENTATION_ITEM`.
pub(crate) fn name_of(e: &Instance) -> &str {
    let p = if e.is_complex() {
        e.record("REPRESENTATION_ITEM").unwrap_or(&[])
    } else {
        e.params()
    };
    p.first().and_then(Param::as_str).unwrap_or("")
}

/// [`name_of`], owned.
fn name(e: &Instance) -> String {
    name_of(e).to_owned()
}

/// `text`, which any number of callouts may share, taken from `left`.
pub(super) fn text(text: &str, left: &mut Budget) -> Result<String, Skip> {
    take(&mut left.entries, text.len() / 16)?;
    Ok(text.to_owned())
}

/// The elements of a set of geometry: a simple instance's second attribute, those of a complex
/// one's `record`.
pub(super) fn elements<'a>(set: &'a Instance, record: &str) -> Option<&'a [Param]> {
    if set.is_complex() {
        set.record(record)?.first()
    } else {
        set.params().get(1)
    }?
    .as_list()
}

/// The styles and the item of a styled item: a simple instance's second and third attribute, a
/// complex one's `STYLED_ITEM`.
pub(crate) fn styled(e: &Instance) -> (Option<&Param>, Option<u64>) {
    let p = if e.is_complex() {
        e.record("STYLED_ITEM").unwrap_or(&[])
    } else {
        e.params().get(1..).unwrap_or(&[])
    };
    (p.first(), p.get(1).and_then(Param::as_ref_id))
}

/// The references of a list.
pub(crate) fn refs(p: Option<&Param>) -> impl Iterator<Item = u64> + '_ {
    p.and_then(Param::as_list)
        .unwrap_or(&[])
        .iter()
        .filter_map(Param::as_ref_id)
}

/// Whether `p` is a list of references alone.
fn all_refs(p: Option<&Param>) -> bool {
    p.and_then(Param::as_list)
        .is_some_and(|l| l.iter().all(|p| p.as_ref_id().is_some()))
}

const LINK: &str = "DRAUGHTING_MODEL_ITEM_ASSOCIATION";
const LINK_PLACED: &str = "DRAUGHTING_MODEL_ITEM_ASSOCIATION_WITH_PLACEHOLDER";

/// The attributes of a `DRAUGHTING_MODEL_ITEM_ASSOCIATION`: name, description, definition, model
/// and callout. A simple one's subtype has its placeholder after them.
pub(crate) fn association(e: &Instance) -> Option<&[Param]> {
    if !e.has(LINK) && !e.has(LINK_PLACED) {
        None
    } else if e.is_complex() {
        e.record("ITEM_IDENTIFIED_REPRESENTATION_USAGE")
            .or(Some(&[]))
    } else {
        Some(e.params())
    }
}

/// What refers to what, gathered in one pass.
struct Graph<'a> {
    ex: &'a Exchange,
    /// Each callout's contents.
    contents: BTreeMap<u64, Vec<u64>>,
    /// Every annotation occurrence but the planes.
    occurrences: BTreeMap<u64, Occurrence>,
    /// The annotation planes.
    planes: Vec<u64>,
    /// Each element of a plane, to the planes.
    on_plane: BTreeMap<u64, Vec<u64>>,
    /// Each annotation entity a `DRAUGHTING_MODEL` lists, to the models.
    in_models: BTreeMap<u64, Vec<u64>>,
    /// The context of the first representation that lists an annotation entity.
    context: BTreeMap<u64, Option<u64>>,
    /// The context that gives a tessellated drawing's coordinates, plain numbers, their unit: that
    /// of the `TESSELLATED_SHAPE_REPRESENTATION` that lists the occurrence (§8.2) or its set.
    coordinates: BTreeMap<u64, Option<u64>>,
    /// The context of each `DRAUGHTING_MODEL`.
    contexts: BTreeMap<u64, Option<u64>>,
    /// The associations.
    links: Vec<u64>,
    /// The representation each association names.
    used: BTreeMap<u64, u64>,
    /// The callout relationships: the entity and its two ends.
    relations: Vec<(u64, u64, u64)>,
    /// The occurrence relationships, likewise.
    occurrence_relations: Vec<(u64, u64)>,
    shapes: Shapes,
    /// The part whose shape each `DRAUGHTING_MODEL` maps; two of them where it maps more.
    maps: BTreeMap<u64, BTreeSet<u64>>,
    /// The callouts and planes whose list is none, or has something that is no entity.
    broken: Vec<u64>,
}

impl<'a> Graph<'a> {
    fn new(ex: &'a Exchange) -> Self {
        let mut g = Self {
            ex,
            contents: BTreeMap::new(),
            occurrences: BTreeMap::new(),
            planes: Vec::new(),
            on_plane: BTreeMap::new(),
            in_models: BTreeMap::new(),
            context: BTreeMap::new(),
            coordinates: BTreeMap::new(),
            contexts: BTreeMap::new(),
            links: Vec::new(),
            used: BTreeMap::new(),
            relations: Vec::new(),
            occurrence_relations: Vec::new(),
            shapes: Shapes::new(ex),
            maps: BTreeMap::new(),
            broken: Vec::new(),
        };
        // Of two sections' entities of one id the first counts, as for `Exchange::get`.
        for (id, e) in ex.in_id_order().iter() {
            let p = e.params();
            let at = |k: usize| p.get(k).and_then(Param::as_ref_id);
            if let Some(link) = association(e) {
                g.links.push(id);
                if let Some(rep) = link.get(3).and_then(Param::as_ref_id) {
                    g.used.insert(id, rep);
                }
                continue;
            }
            let shape_link = e.name() == "SHAPE_DEFINITION_REPRESENTATION";
            if let Some(rep) = representation_params(e).filter(|_| !shape_link) {
                let context = rep.get(2).and_then(Param::as_ref_id);
                let model = e.has("DRAUGHTING_MODEL");
                if model {
                    g.contexts.insert(id, context);
                    let mut parts = BTreeSet::new();
                    for item in refs(rep.get(1)).filter_map(|i| ex.get(i)) {
                        if parts.len() < 2 {
                            parts.extend(mapped(ex, item).and_then(|r| g.shapes.of(r)));
                        }
                    }
                    g.maps.insert(id, parts);
                }
                let tessellated = !model
                    && e.records()
                        .iter()
                        .any(|r| r.name.starts_with("TESSELLATED_SHAPE_REPRESENTATION"));
                for item in refs(rep.get(1)) {
                    if tessellated {
                        let is = |i: &Instance| {
                            i.has("TESSELLATED_ANNOTATION_OCCURRENCE")
                                || i.has("TESSELLATED_GEOMETRIC_SET")
                        };
                        if ex.get(item).is_some_and(is) {
                            g.coordinates.entry(item).or_insert(context);
                        }
                        continue;
                    }
                    let annotation = ex.get(item).is_some_and(|i| {
                        i.has("ANNOTATION_PLANE") || is_callout(i) || occurrence_kind(i).is_some()
                    });
                    if annotation {
                        g.context.entry(item).or_insert(context);
                        if model {
                            g.in_models.entry(item).or_default().push(id);
                        }
                    }
                }
            } else if e.has("ANNOTATION_PLANE") {
                g.planes.push(id);
                let elements = if e.is_complex() {
                    e.record("ANNOTATION_PLANE").and_then(|p| p.first())
                } else {
                    p.get(3)
                };
                // A plane need not say what is on it: the list is optional.
                if !matches!(elements, Some(Param::Unset)) && !all_refs(elements) {
                    g.broken.push(id);
                }
                for element in refs(elements) {
                    g.on_plane.entry(element).or_default().push(id);
                }
            } else if let Some(kind) = occurrence_kind(e) {
                g.occurrences.insert(id, kind);
            } else if is_callout(e) {
                let list = if e.is_complex() {
                    e.record("DRAUGHTING_CALLOUT").and_then(|p| p.first())
                } else {
                    p.get(1)
                };
                if !all_refs(list) {
                    g.broken.push(id);
                }
                let mut seen = BTreeSet::new();
                let list = refs(list).filter(|i| seen.insert(*i)).collect();
                g.contents.insert(id, list);
            } else {
                match e.name() {
                    "ANNOTATION_OCCURRENCE_RELATIONSHIP"
                    | "ANNOTATION_OCCURRENCE_ASSOCIATIVITY" => {
                        if let (Some(a), Some(b)) = (at(2), at(3)) {
                            g.occurrence_relations.push((a, b));
                        }
                    }
                    n if n.starts_with("DRAUGHTING_CALLOUT_RELATIONSHIP") => {
                        if let (Some(a), Some(b)) = (at(2), at(3)) {
                            g.relations.push((id, a, b));
                        }
                    }
                    _ => {}
                }
            }
        }
        g
    }

    /// The one part whose shapes the models `of` map, if it is one.
    fn mapped_shape(&self, of: &BTreeSet<u64>) -> Option<u64> {
        one(of
            .iter()
            .filter_map(|m| self.maps.get(m))
            .flatten()
            .copied())
    }

    /// The callouts by id: the file's own, and the occurrences in none that a model or a plane
    /// shows, those of one name that are related taken together.
    fn callouts(&self, skipped: &mut Vec<Skipped>) -> Vec<Group> {
        let owned: BTreeSet<u64> = self.contents.values().flatten().copied().collect();
        let mut out: Vec<Group> = self
            .contents
            .iter()
            .map(|(id, contents)| Group {
                entity: *id,
                contents: contents.clone(),
            })
            .collect();
        // Union of the related occurrences, each to a lower one of its set.
        let mut lower: BTreeMap<u64, u64> = BTreeMap::new();
        for (id, _) in self.occurrences.iter().filter(|o| !owned.contains(o.0)) {
            let shown = self.in_models.contains_key(id) || self.on_plane.contains_key(id);
            let restyles = self
                .ex
                .get(*id)
                .is_some_and(|e| e.has("OVER_RIDING_STYLED_ITEM"));
            if restyles || !shown {
                skipped.push(Skipped {
                    entity: *id,
                    why: if restyles {
                        Skip::Restyled
                    } else {
                        Skip::NotShown
                    },
                });
            } else {
                lower.insert(*id, *id);
            }
        }
        let named = numbers(self.ex, lower.keys().copied());
        for &(a, b) in &self.occurrence_relations {
            if let (Some(x), Some(y)) = (root(&mut lower, a), root(&mut lower, b))
                && x != y
                && named.get(&a).is_some_and(|n| named.get(&b) == Some(n))
            {
                lower.insert(x.max(y), x.min(y));
            }
        }
        let ids: Vec<u64> = lower.keys().copied().collect();
        let mut lone: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        for id in ids {
            if let Some(r) = root(&mut lower, id) {
                lone.entry(r).or_default().push(id);
            }
        }
        out.extend(
            lone.into_iter()
                .map(|(entity, contents)| Group { entity, contents }),
        );
        out.sort_by_key(|g| g.entity);
        out
    }
}

/// A number for the name of each of `ids` that has one, the same for the same name: each name is
/// looked at once here, and not for each relationship it is compared for.
pub(super) fn numbers(ex: &Exchange, ids: impl Iterator<Item = u64>) -> BTreeMap<u64, usize> {
    let mut known: BTreeMap<&str, usize> = BTreeMap::new();
    let mut out = BTreeMap::new();
    for id in ids {
        let name = ex.get(id).map_or("", name_of);
        if !name.is_empty() {
            let next = known.len();
            out.insert(id, *known.entry(name).or_insert(next));
        }
    }
    out
}

/// The lowest of `id`'s set, the way to it halved.
fn root(lower: &mut BTreeMap<u64, u64>, mut id: u64) -> Option<u64> {
    loop {
        let up = *lower.get(&id)?;
        if up == id {
            return Some(id);
        }
        let next = *lower.get(&up)?;
        lower.insert(id, next);
        id = next;
    }
}

/// The part 42 readers of the file's contexts, each made once.
pub(crate) struct Readers<'a> {
    ex: &'a Exchange,
    opts: &'a ReadOptions,
    by_context: BTreeMap<Option<u64>, Result<P42<'a>, UnitsFault>>,
    /// Those that need no angle unit.
    by_length: BTreeMap<Option<u64>, Result<P42<'a>, UnitsFault>>,
    contexts: Contexts<'a>,
    /// The long styles the drawings share.
    long: Long,
    /// How each occurrence draws its lines, the width in the file's unit: any number of callouts
    /// may have one, each in a context of its own.
    lines: BTreeMap<u64, Line<'a>>,
}

impl<'a> Readers<'a> {
    pub(crate) fn new(ex: &'a Exchange, opts: &'a ReadOptions) -> Self {
        Self {
            ex,
            opts,
            by_context: BTreeMap::new(),
            by_length: BTreeMap::new(),
            contexts: Contexts::new(ex, opts),
            long: Long::default(),
            lines: BTreeMap::new(),
        }
    }

    /// How the occurrence `id` draws its lines: its style list is walked the first time.
    pub(super) fn line(&mut self, id: u64) -> Line<'a> {
        let (ex, long) = (self.ex, &mut self.long);
        *self.lines.entry(id).or_insert_with(|| {
            crate::presentation::line(ex, long, ex.get(id).and_then(|e| styled(e).0))
        })
    }

    /// The reader of what has points, directions and lengths alone, for which a context need not
    /// name an angle unit: tessellated items and their placements, as the meshes of a part are
    /// read. It reads no curve.
    pub(crate) fn lengths(&mut self, context: Option<u64>) -> Result<&P42<'a>, UnitsFault> {
        let (ex, contexts) = (self.ex, &mut self.contexts);
        self.by_length
            .entry(context)
            .or_insert_with(|| {
                let len = contexts.length(context)?;
                Ok(P42::new(ex, Units { len, ang: 1.0 }))
            })
            .as_ref()
            .map_err(|f| *f)
    }

    pub(crate) fn get(&mut self, context: Option<u64>) -> Result<&mut P42<'a>, UnitsFault> {
        let (ex, opts) = (self.ex, self.opts);
        self.by_context
            .entry(context)
            .or_insert_with(|| {
                crate::units::resolve(ex, context, opts.assume_units).map(|r| P42::new(ex, r.units))
            })
            .as_mut()
            .map_err(|f| *f)
    }
}

fn planes(
    g: &Graph<'_>,
    groups: &[Group],
    owner: &BTreeMap<u64, usize>,
    readers: &mut Readers<'_>,
    out: &mut Read,
) {
    let mut on: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
    for (element, planes) in &g.on_plane {
        let Some(c) = owner.get(element).and_then(|k| groups.get(*k)) else {
            continue;
        };
        for p in planes {
            on.entry(*p).or_default().insert(c.entity);
        }
    }
    for &id in &g.planes {
        let read = || -> Result<Plane, Skip> {
            let e = g.ex.get(id).ok_or(Skip::Broken)?;
            let item = styled(e).1.ok_or(Skip::Placement)?;
            let surface = g.ex.get(item).ok_or(Skip::Broken)?;
            let context = g.context.get(&id).copied().flatten();
            let p42 = readers.get(context).map_err(Skip::Units)?;
            let (at, size) = match surface.name() {
                "PLANE" => {
                    let at = surface.params().get(1).and_then(Param::as_ref_id);
                    (frame(p42, at.ok_or(Skip::Placement)?)?, None)
                }
                "PLANAR_BOX" => {
                    let b = boxed(g.ex, p42, item)?;
                    (b.at, Some(b.size))
                }
                _ => return Err(Skip::Placement),
            };
            Ok(Plane {
                entity: id,
                name: name(e),
                at,
                size,
                callouts: on
                    .remove(&id)
                    .map_or_else(Vec::new, |c| c.into_iter().collect()),
            })
        }();
        match read {
            Ok(p) => out.planes.push(p),
            Err(why) => out.skipped.push(Skipped { entity: id, why }),
        }
    }
}

/// The links of each callout, by its place in `groups`.
fn links(
    g: &Graph<'_>,
    groups: &[Group],
    owner: &BTreeMap<u64, usize>,
    skipped: &mut Vec<Skipped>,
) -> BTreeMap<usize, Vec<Link>> {
    let mut out: BTreeMap<usize, Vec<Link>> = BTreeMap::new();
    for &entity in &g.links {
        let e = g.ex.get(entity);
        let p = e.and_then(association).unwrap_or(&[]);
        let placed = e
            .filter(|e| e.is_complex())
            .and_then(|e| e.record(LINK_PLACED));
        let definition = p.get(2).and_then(Param::as_ref_id);
        let Some(definition) = definition.filter(|d| g.ex.get(*d).is_some()) else {
            skipped.push(Skipped {
                entity,
                why: Skip::Broken,
            });
            continue;
        };
        let link = Link {
            entity,
            definition,
            to: link_to(g.ex, definition),
            placeholder: placed
                .map_or_else(|| p.get(5), |p| p.first())
                .and_then(Param::as_ref_id),
        };
        // One callout, or a set of them as the supertype allows.
        let set = match p.get(4) {
            Some(Param::Typed { value, .. }) => Some(&**value),
            x => x,
        };
        let one = set.and_then(Param::as_ref_id);
        let to: BTreeSet<usize> = one
            .into_iter()
            .chain(refs(set))
            .filter_map(|i| owner.get(&i).copied())
            .filter(|k| *k < groups.len())
            .collect();
        if to.is_empty() {
            skipped.push(Skipped {
                entity,
                why: Skip::NoCallout,
            });
        }
        for k in to {
            out.entry(k).or_default().push(link);
        }
    }
    out
}

/// The shape aspects derived from others (ISO 10303-47) that their name does not say it of.
const DERIVED: [&str; 8] = [
    "APEX",
    "CENTRE_OF_SYMMETRY",
    "EXTENSION",
    "GEOMETRIC_ALIGNMENT",
    "GEOMETRIC_INTERSECTION",
    "PARALLEL_OFFSET",
    "PERPENDICULAR_TO",
    "TANGENT",
];

fn link_to(ex: &Exchange, id: u64) -> LinkTo {
    let Some(e) = ex.get(id) else {
        return LinkTo::Other;
    };
    let is = |names: &[&str]| names.iter().any(|n| e.has(n));
    if e.records()
        .iter()
        .any(|r| r.name == "GEOMETRIC_TOLERANCE" || ToleranceKind::of(&r.name).is_some())
    {
        LinkTo::Tolerance
    } else if is(&[
        "DIMENSIONAL_SIZE",
        "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE",
        "DIMENSIONAL_SIZE_WITH_PATH",
        "ANGULAR_SIZE",
        "DIMENSIONAL_LOCATION",
        "DIMENSIONAL_LOCATION_WITH_PATH",
        "DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE",
        "DIRECTED_DIMENSIONAL_LOCATION",
        "ANGULAR_LOCATION",
    ]) {
        LinkTo::Dimension
    } else if is(&["DATUM_FEATURE", "DATUM"]) {
        LinkTo::Datum
    } else if is(&["PLACED_DATUM_TARGET_FEATURE", "DATUM_TARGET"]) {
        LinkTo::DatumTarget
    } else if is(&["PRODUCT_DEFINITION_SHAPE"]) {
        LinkTo::Part
    } else if e.has("COMPONENT_PATH_SHAPE_ASPECT") {
        let aspect = if e.is_complex() {
            e.record("COMPONENT_PATH_SHAPE_ASPECT")
                .and_then(|p| p.get(1))
        } else {
            e.params().get(5)
        };
        aspect
            .and_then(Param::as_ref_id)
            .map_or(LinkTo::Other, |aspect| LinkTo::Component { aspect })
    } else if is(&["PROPERTY_DEFINITION"]) {
        LinkTo::Property
    } else if e
        .records()
        .iter()
        .any(|r| r.name.ends_with("SHAPE_ASPECT") || DERIVED.contains(&r.name.as_str()))
    {
        LinkTo::Geometry
    } else {
        LinkTo::Other
    }
}

/// The part a PMI record, a shape aspect or a property is of: its `PRODUCT_DEFINITION_SHAPE`,
/// followed through the aspect a dimension or tolerance is on.
fn shape_of(ex: &Exchange, mut id: u64) -> Option<u64> {
    for _ in 0..MAX_STEPS {
        let e = ex.get(id)?;
        if e.has("PRODUCT_DEFINITION_SHAPE") {
            return Some(id);
        }
        let simple = |own: &str, at: usize| {
            if e.is_complex() {
                e.record(own).and_then(|p| p.get(at))
            } else {
                e.params().get(at)
            }
        };
        let next = match link_to(ex, id) {
            LinkTo::Tolerance => simple("GEOMETRIC_TOLERANCE", 3),
            LinkTo::Dimension if e.has("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE") => {
                simple("SHAPE_ASPECT", 2)
            }
            LinkTo::Dimension
                if e.has("DIMENSIONAL_SIZE")
                    || e.has("ANGULAR_SIZE")
                    || e.has("DIMENSIONAL_SIZE_WITH_PATH") =>
            {
                simple("DIMENSIONAL_SIZE", 0)
            }
            LinkTo::Dimension => simple("SHAPE_ASPECT_RELATIONSHIP", 2),
            LinkTo::Property => simple("PROPERTY_DEFINITION", 2),
            LinkTo::Datum | LinkTo::DatumTarget | LinkTo::Geometry | LinkTo::Component { .. } => {
                simple("SHAPE_ASPECT", 2)
            }
            LinkTo::Part | LinkTo::Other => None,
        };
        id = next.and_then(Param::as_ref_id)?;
    }
    None
}

/// Whether `set` is tessellated, and no set of curves.
fn tessellated_set(set: &Instance) -> bool {
    let curves = [
        "ANNOTATION_FILL_AREA",
        "GEOMETRIC_CURVE_SET",
        "GEOMETRIC_SET",
    ];
    let mut names = set.records().iter().map(|r| r.name.as_str());
    !curves.iter().any(|n| set.has(n)) && names.any(crate::tessellated::is_name)
}

/// Whether the occurrence `id` is drawn with a tessellated item.
fn is_tessellated(ex: &Exchange, id: u64) -> bool {
    let e = ex.get(id);
    e.is_some_and(|e| occurrence_kind(e) == Some(Occurrence::Drawn))
        && e.and_then(|e| ex.get(styled(e).1?))
            .is_some_and(tessellated_set)
}

/// Reads the occurrence `id` into `c`, whose representation has the context `context`.
fn occurrence(
    g: &Graph<'_>,
    readers: &mut Readers<'_>,
    context: Option<u64>,
    id: u64,
    left: &mut Budget,
    c: &mut Callout,
    skipped: &mut Skips<'_>,
) -> Result<(), Skip> {
    let e = g.ex.get(id).ok_or(Skip::Broken)?;
    match occurrence_kind(e) {
        Some(Occurrence::Placeholder) => {
            let p42 = readers.get(context).map_err(Skip::Units)?;
            c.placeholders
                .push(placeholder(g.ex, p42, id, left, skipped)?);
        }
        Some(Occurrence::Drawn) => {
            c.drawings
                .push(drawing(g, readers, context, id, left, skipped)?);
        }
        Some(Occurrence::Other) | None => return Err(Skip::Content(word(e.name()))),
    }
    Ok(())
}

fn drawing(
    g: &Graph<'_>,
    readers: &mut Readers<'_>,
    context: Option<u64>,
    id: u64,
    left: &mut Budget,
    skipped: &mut Skips<'_>,
) -> Result<Drawing, Skip> {
    let ex = g.ex;
    let item = styled(ex.get(id).ok_or(Skip::Broken)?).1;
    let item = item.ok_or(Skip::Broken)?;
    let set = ex.get(item).ok_or(Skip::Broken)?;
    let presents = text(name_of(set), left)?;
    let filled = set.has("ANNOTATION_FILL_AREA");
    let mut tessellated = Tessellation::default();
    let curves = if filled {
        elements(set, "ANNOTATION_FILL_AREA")
    } else if set.has("GEOMETRIC_CURVE_SET") || set.has("GEOMETRIC_SET") {
        elements(set, "GEOMETRIC_SET")
    } else {
        None
    };
    let own = [Param::Ref(item)];
    let mut mm = None;
    let curves = if let Some(curves) = curves {
        curves
    } else if filled || set.has("GEOMETRIC_CURVE_SET") || set.has("GEOMETRIC_SET") {
        return Err(Skip::Broken);
    } else if tessellated_set(set) {
        let unit = [id, item].iter().find_map(|i| g.coordinates.get(i));
        let unit = unit.copied().flatten().or(context);
        let p42 = readers.lengths(unit).map_err(Skip::Units)?;
        tessellation(ex, p42, item, left, &mut tessellated, skipped);
        // The width of its lines is a length of the model's, where that has a unit.
        let own = p42.units().len;
        mm = Some(readers.lengths(context).map_or(own, |p42| p42.units().len));
        &[]
    } else {
        // An `ANNOTATION_CURVE_OCCURRENCE` may be of one curve.
        &own[..]
    };
    take(&mut left.entries, curves.len())?;
    let mut paths = tessellated.paths;
    let mm = if let Some(mm) = mm {
        mm
    } else {
        let p42 = readers.get(context).map_err(Skip::Units)?;
        for c in curves {
            let Some(c) = c.as_ref_id() else {
                skipped.push(Skipped {
                    entity: item,
                    why: Skip::Broken,
                });
                continue;
            };
            match path(ex, p42, c, &mut left.points) {
                Ok(p) => paths.push(p),
                Err(why) => skipped.push(Skipped { entity: c, why }),
            }
        }
        p42.units().len
    };
    let line = readers.line(id);
    Ok(Drawing {
        entity: id,
        presents,
        paths,
        filled,
        triangles: tessellated.triangles,
        look: Look {
            colour: line.colour,
            width: line
                .width
                .map(|w| w * mm)
                .filter(|w| w.is_finite() && *w >= 0.0),
            font: match line.font {
                Some(font) => Some(text(font, left)?),
                None => None,
            },
        },
    })
}

/// The ways to the components the links name, each once.
fn paths(ex: &Exchange, left: &mut usize, out: &mut Read) {
    let links = out.callouts.iter().flat_map(|c| &c.links);
    let named: BTreeSet<u64> = links
        .filter(|l| matches!(l.to, LinkTo::Component { .. }))
        .map(|l| l.definition)
        .collect();
    for id in named {
        match ex
            .get(id)
            .ok_or(Skip::Broken)
            .and_then(|e| path_to(ex, e, left))
        {
            Ok(path) => {
                out.paths.insert(id, path);
            }
            Err(why) => out.skipped.push(Skipped { entity: id, why }),
        }
    }
}

/// The items of the shape aspects the links name, each aspect once.
fn aspects(ex: &Exchange, stop: &Stop, out: &mut Read) {
    // Whether each has to name something: a datum's own aspect leaves that to its feature.
    let named: BTreeMap<u64, bool> = out
        .callouts
        .iter()
        .flat_map(|c| &c.links)
        .filter_map(|l| match l.to {
            LinkTo::Datum | LinkTo::DatumTarget => Some((l.definition, false)),
            LinkTo::Geometry => Some((l.definition, true)),
            LinkTo::Component { aspect } => Some((aspect, true)),
            _ => None,
        })
        .collect();
    if named.is_empty() {
        return;
    }
    let pmi = PmiReader::new(ex);
    let mut left = MAX_ITEMS;
    for (aspect, needed) in named {
        let read = || pmi.items_within(aspect, &mut left);
        let items = match (!stop.is_set()).then(read) {
            None => Err(Skip::Cancelled),
            Some(None) => Err(Skip::TooMuch),
            Some(Some(Ok(items))) => Ok(items),
            Some(Some(Err(PmiSkip::NotAnItem { entity }))) => Err(Skip::NotAnItem(entity)),
            Some(Some(Err(_))) => Err(Skip::NoItems),
        };
        match items {
            Ok(items) => {
                out.aspects.insert(aspect, items);
            }
            Err(Skip::NoItems) if !needed => {}
            Err(why) => out.skipped.push(Skipped {
                entity: aspect,
                why,
            }),
        }
    }
}
