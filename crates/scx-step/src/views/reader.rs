// Written for solidcorex. Apache-2.0.
//! The read of the saved views: one pass that gathers the models, then each model's cameras.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::part42::read::Reader as P42;
use scx_p21::product::representation_params;

use super::camera::camera;
use super::section::{MAX_SECTION_PARTS, section};
use super::{MAX_ENTRIES, Model, Override, Skip, Skipped, View, Views};
use crate::ReadOptions;
use crate::callouts::{self, Readers, Shapes, association, mapped, name_of, refs, styled, word};

/// The saved views of `ex` with the callouts `drawn` ([`crate::callouts::read`] of the same
/// file); `opts` gives the units a representation leaves out. What is not read is listed in
/// [`Views::skipped`].
#[must_use]
pub fn read(ex: &Exchange, opts: &ReadOptions, drawn: &callouts::Read) -> Views {
    let g = Graph::new(ex);
    let mut out = Views::default();
    if g.models.is_empty() {
        out.unshown = drawn.callouts.iter().map(|c| c.entity).collect();
        return out;
    }
    let invisible = crate::presentation::presentation(ex).invisible;
    let mut callouts: BTreeMap<u64, Vec<&callouts::Callout>> = BTreeMap::new();
    for c in &drawn.callouts {
        for m in &c.models {
            callouts.entry(*m).or_default().push(c);
        }
    }
    let mut readers = Readers::new(ex, opts);
    let mut in_view = BTreeSet::new();
    let mut left = MAX_SECTION_PARTS;
    let mut entries = MAX_ENTRIES;
    for &model in &g.models {
        let p = ex
            .get(model)
            .and_then(representation_params)
            .unwrap_or_default();
        let context = p.get(2).and_then(Param::as_ref_id);
        let shown = callouts.remove(&model).unwrap_or_default();
        let mut representations = BTreeSet::new();
        let mut overrides = Vec::new();
        let mut cameras = Vec::new();
        let mut seen = BTreeSet::new();
        for item in refs(p.get(1)).filter(|i| seen.insert(*i)) {
            let Some(e) = ex.get(item) else { continue };
            if e.records()
                .iter()
                .any(|r| r.name.starts_with("CAMERA_MODEL"))
            {
                cameras.push((item, e));
            } else if e.name() == "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM" {
                match over_ride(ex, item, e, &g, &invisible, &mut entries) {
                    Ok(o) => overrides.extend(o),
                    Err(why) => out.skipped.push(Skipped { entity: item, why }),
                }
            } else if let Some(rep) = mapped(ex, e).filter(|_| {
                // A hidden styled item is known by what it styles.
                let styles = e.has("STYLED_ITEM").then(|| styled(e).1).flatten();
                ![Some(item), styles]
                    .iter()
                    .flatten()
                    .any(|i| invisible.contains(i))
            }) {
                representations.insert(rep);
            }
        }
        let shape = representations
            .iter()
            .find_map(|r| g.shapes.of(*r))
            .or_else(|| shown.iter().find_map(|c| c.shape))
            .or_else(|| g.shapes.only(context?));
        out.models.push(Model {
            entity: model,
            name: p.first().and_then(Param::as_str).unwrap_or("").to_owned(),
            shape,
            global: cameras.is_empty() && g.collects.contains(&model),
            callouts: shown.iter().map(|c| c.entity).collect(),
            representations: representations.into_iter().collect(),
            overrides,
        });
        if cameras.is_empty() {
            continue;
        }
        in_view.extend(shown.iter().map(|c| c.entity));
        let p42 = match readers.lengths(context) {
            Ok(p42) => p42,
            Err(fault) => {
                out.skipped.push(Skipped {
                    entity: model,
                    why: Skip::Units(fault),
                });
                continue;
            }
        };
        for (id, e) in cameras {
            let named = g.named.get(&(id, model));
            let own = named.map_or("", |n| n.name.as_str());
            // Many models may show one camera, and each has its name: paid for, then copied.
            let (own, shared) = if own.is_empty() {
                let own = name_of(e);
                (own, own.len() / 16)
            } else {
                (own, 0)
            };
            let read = take(&mut entries, shared)
                .and_then(|()| view(ex, p42, id, e, &mut left, &mut out.skipped));
            match read {
                Ok((at, section)) => {
                    out.views.push(View {
                        entity: named.map(|n| n.entity),
                        camera: id,
                        model,
                        name: own.to_owned(),
                        default: named.is_some_and(|n| n.default),
                        at,
                        section,
                    });
                }
                Err(why) => out.skipped.push(Skipped { entity: id, why }),
            }
        }
    }
    let all = drawn.callouts.iter().map(|c| c.entity);
    out.unshown = all.filter(|c| !in_view.contains(c)).collect();
    out
}

/// The camera `id` and its section.
fn view(
    ex: &Exchange,
    p42: &P42<'_>,
    id: u64,
    e: &Instance,
    left: &mut usize,
    skipped: &mut Vec<Skipped>,
) -> Result<(super::Camera, Option<super::Section>), Skip> {
    // Name, view reference system, view volume, then what a subtype adds.
    if e.is_complex() || !e.name().starts_with("CAMERA_MODEL_D3") {
        return Err(Skip::Kind(word(e.name())));
    }
    let p = e.params();
    let at = |k: usize| p.get(k).and_then(Param::as_ref_id).ok_or(Skip::Camera);
    let camera = camera(ex, p42, at(1)?, at(2)?)?;
    let cut = if e.name() == "CAMERA_MODEL_D3_MULTI_CLIPPING" {
        section(ex, p42, p.get(3), left)
            .map_err(|why| skipped.push(Skipped { entity: id, why }))
            .ok()
    } else {
        None
    };
    Ok((camera, cut))
}

fn take(left: &mut usize, n: usize) -> Result<(), Skip> {
    *left = left.checked_sub(n).ok_or(Skip::TooMuch)?;
    Ok(())
}

fn over_ride(
    ex: &Exchange,
    id: u64,
    e: &Instance,
    g: &Graph,
    invisible: &BTreeSet<u64>,
    left: &mut usize,
) -> Result<Option<Override>, Skip> {
    // Name, styles, item, the style it overrides, and the context.
    let p = e.params();
    let Some(item) = p.get(2).and_then(Param::as_ref_id) else {
        return Ok(None);
    };
    take(
        left,
        p.get(4).and_then(Param::as_list).map_or(0, <[_]>::len),
    )?;
    Ok(Some(Override {
        entity: id,
        item,
        path: refs(p.get(4)).collect(),
        occurrences: refs(p.get(4))
            .filter(|i| ex.get(*i).is_none_or(|e| e.name() != "MAPPED_ITEM"))
            .map(|i| g.occurrences.get(&i).copied())
            .collect(),
        hidden: invisible.contains(&id) || no_style(ex, p.get(1), left)?,
    }))
}

/// Whether every style of a style list is a `NULL_STYLE`, and there is one.
fn no_style(ex: &Exchange, styles: Option<&Param>, left: &mut usize) -> Result<bool, Skip> {
    take(left, styles.and_then(Param::as_list).map_or(0, <[_]>::len))?;
    let mut one = false;
    for s in refs(styles).filter_map(|s| ex.get(s)) {
        let each = s.params().first().and_then(Param::as_list).unwrap_or(&[]);
        take(left, each.len())?;
        for s in each {
            if !matches!(s, Param::Typed { name, .. } if name == "NULL_STYLE") {
                return Ok(false);
            }
            one = true;
        }
    }
    Ok(one)
}

/// A `MODEL_GEOMETRIC_VIEW`.
struct Named {
    entity: u64,
    name: String,
    default: bool,
}

/// The name, camera and model of a `MODEL_GEOMETRIC_VIEW`: its first, third and fourth
/// attributes, or those of a complex one's `CHARACTERIZED_OBJECT` and
/// `CHARACTERIZED_ITEM_WITHIN_REPRESENTATION`.
fn geometric_view(e: &Instance) -> Option<(&str, u64, u64)> {
    if !e.has("MODEL_GEOMETRIC_VIEW") && !e.has("DEFAULT_MODEL_GEOMETRIC_VIEW") {
        return None;
    }
    let (named, within) = if e.is_complex() {
        (
            e.record("CHARACTERIZED_OBJECT").unwrap_or(&[]),
            e.record("CHARACTERIZED_ITEM_WITHIN_REPRESENTATION")?,
        )
    } else {
        (e.params(), e.params().get(2..)?)
    };
    let word = named.first().and_then(Param::as_str).unwrap_or("");
    let at = |k: usize| within.get(k).and_then(Param::as_ref_id);
    Some((word, at(0)?, at(1)?))
}

/// What refers to what, gathered in one pass.
#[derive(Default)]
struct Graph {
    models: Vec<u64>,
    /// The `MODEL_GEOMETRIC_VIEW` of each camera and model.
    named: BTreeMap<(u64, u64), Named>,
    /// The models a view's model is related to, or an association names.
    collects: BTreeSet<u64>,
    shapes: Shapes,
    /// The occurrence each relationship of two representations places a component for.
    occurrences: BTreeMap<u64, u64>,
}

impl Graph {
    fn new(ex: &Exchange) -> Self {
        let mut g = Self {
            shapes: Shapes::new(ex),
            ..Self::default()
        };
        for (id, e) in ex.instances() {
            let p = e.params();
            let at = |k: usize| p.get(k).and_then(Param::as_ref_id);
            if e.has("DRAUGHTING_MODEL") {
                g.models.push(id);
                continue;
            }
            if let Some(link) = association(e) {
                g.collects.extend(link.get(3).and_then(Param::as_ref_id));
                continue;
            }
            if let Some((word, camera, model)) = geometric_view(e) {
                g.named.entry((camera, model)).or_insert_with(|| Named {
                    entity: id,
                    name: word.to_owned(),
                    default: e.has("DEFAULT_MODEL_GEOMETRIC_VIEW"),
                });
                continue;
            }
            if e.name() == "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"
                && let (Some(by), Some(of)) = (at(0), at(1))
                && let Some(occurrence) = callouts::definition_of(ex, of)
            {
                g.occurrences.insert(by, occurrence);
            }
            if e.name() == "MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP" {
                g.collects.extend(at(3));
            }
        }
        // A file of several data sections has its ids in the order of each.
        g.models.sort_unstable();
        g
    }
}
