// Written for solidcorex. Apache-2.0.
//! What a file says about how its items look (PT29, the pin's `step_in` styles and layers):
//! each styled item's surface colour, its colour's name and its opacity; each presentation
//! layer and the items it holds; and the items the file marks invisible.
//!
//! - **Styles.** A `STYLED_ITEM` (or `OVER_RIDING_STYLED_ITEM`) styles its item with the
//!   first surface colour its style list reaches: a `COLOUR_RGB` (its name kept when the
//!   file gives one) or a `DRAUGHTING_PRE_DEFINED_COLOUR` (its name, the eight basic
//!   colours, white otherwise). A curve, point, symbol, text or null style, and a surface
//!   style's boundary, silhouette, segmentation, control-grid or parameter lines, are not
//!   the surface's colour and are not followed. The first definition style of an item wins.
//!   A style in a shape containing the target or in the presentation listing its styled item
//!   is the definition's, unless that representation identifies a usage. So is one in the
//!   context of a body that is or holds the target, or of a layer it is on.
//!   One styled item may hold both kinds: its placement's assignments go to that placement,
//!   the others stay the definition's, and hiding it hides the part on every placement.
//!   A context-dependent override belongs to one path through the assembly, even where
//!   several placements share the very same styled item. See [`Presentation::occurrences`].
//!   `SURFACE_STYLE_TRANSPARENT` gives its opacity (`1 - transparency`).
//! - **Layers.** Each `PRESENTATION_LAYER_ASSIGNMENT`: its name, description and the items
//!   assigned to it (a styled item stands for its item).
//! - **Invisibility.** An `INVISIBILITY` lists styled items, representations or layers: a
//!   representation hides every item it lists and those of the representations linked to it
//!   (`SHAPE_REPRESENTATION_RELATIONSHIP`), a layer every item assigned to it.
//!   A presentation hides what its styled items style (ISO 10303-46:2021, 6.4.32: the elements
//!   of an invisible presentation are not presented). One of them that a second, visible
//!   presentation lists too is hidden as well: the standard does not settle that case.
//!
//! Each search through a style list is bounded (the pin's 64 entities, 4 levels of nesting).
//! Membership searches below bodies and mesh containers share a limit of 10 million visits.
//! A target whose membership cannot be established stays in [`Presentation::unresolved`].

mod holds;
mod occurrence;

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_p21::product::representation_params;
use scx_p21::{Exchange, Param};

pub use occurrence::OccurrenceStyle;

/// Most entities one style search visits.
const MAX_STYLE_ENTITIES: usize = 64;
/// Deepest list nesting a style search follows.
const MAX_STYLE_DEPTH: usize = 4;

/// An item's surface look.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Style {
    /// sRGB, each in `[0, 1]`.
    pub colour: [f64; 3],
    /// The colour's name in the file (a `COLOUR_RGB`'s non-empty name, or a pre-defined
    /// colour's).
    pub name: Option<String>,
    /// Its opacity in `[0, 1]` (1 opaque), where the file gives a transparency.
    pub opacity: Option<f64>,
}

/// A presentation layer.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Layer {
    /// The `PRESENTATION_LAYER_ASSIGNMENT`.
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// Its description.
    pub description: String,
    /// The items assigned to it, in the file's order (a styled item as its item).
    pub items: Vec<u64>,
}

/// What a file says about how its items look.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Presentation {
    /// Each styled item's surface look, by item.
    pub styles: BTreeMap<u64, Style>,
    /// Overrides by occurrence path (outermost [`crate::Use::entity`] first), then by
    /// target item. Removing an entry restores the definition's look.
    pub occurrences: BTreeMap<Vec<u64>, BTreeMap<u64, OccurrenceStyle>>,
    /// A contextual look not applied, by styled item or invisibility record. Its value
    /// is the original context path, including any unresolved relationship ids.
    pub unresolved: BTreeMap<u64, Vec<u64>>,
    /// The layers, by entity id.
    pub layers: Vec<Layer>,
    /// The items the file marks invisible.
    pub invisible: BTreeSet<u64>,
}

impl Presentation {
    /// The surface style on this occurrence, falling back to the shared item's.
    #[must_use]
    pub fn style_at(&self, path: &[u64], item: u64) -> Option<&Style> {
        self.occurrences
            .get(path)
            .and_then(|items| items.get(&item))
            .and_then(|a| a.style.as_ref())
            .or_else(|| self.styles.get(&item))
    }

    /// A shared hide applies to every placement. A placement may also be hidden on
    /// its own. Neither a colour nor its opacity changes either assignment.
    #[must_use]
    pub fn hidden_at(&self, path: &[u64], item: u64) -> bool {
        self.invisible.contains(&item)
            || self
                .occurrences
                .get(path)
                .and_then(|items| items.get(&item))
                .is_some_and(|a| a.hidden)
    }
}

/// The file's styles, layers and invisible items.
#[must_use]
pub fn presentation(ex: &Exchange) -> Presentation {
    read(ex).0
}

fn surface(ex: &Exchange, long: &mut Long, styles: Option<&Param>) -> Option<Style> {
    let (colour, name) = colour(ex, long, styles)?;
    Some(Style {
        colour,
        name,
        opacity: transparency(ex, long, styles).map(|t| 1.0 - t),
    })
}

/// The presentation and the placement records it used, for the import report and unused nets.
pub(crate) fn read(ex: &Exchange) -> (Presentation, BTreeSet<u64>) {
    let mut contexts = occurrence::Contexts::default();
    let mut scoped = occurrence::Pending::default();
    let mut styled: BTreeMap<u64, u64> = BTreeMap::new();
    let mut styles: BTreeMap<u64, Style> = BTreeMap::new();
    let mut long = Long::default();
    let mut layers = Vec::new();
    let mut reps: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    let mut links: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    let mut queue: Vec<u64> = Vec::new();
    // By id and not section by section: of two looks of an item the first counts.
    for (id, e) in ex.in_id_order().iter() {
        let p = e.params();
        let rf = |i: usize| p.get(i).and_then(Param::as_ref_id);
        let name = e.name();
        match name {
            "STYLED_ITEM" | "OVER_RIDING_STYLED_ITEM" | occurrence::OVERRIDE if !e.is_complex() => {
                let (definition, placement) = contexts.split(ex, id, e);
                if let Some(context) = placement {
                    scoped.styles.insert(id, context);
                }
                let Some(item) = rf(2) else { continue };
                styled.insert(id, item);
                if let Some(list) = definition.as_deref()
                    && let std::collections::btree_map::Entry::Vacant(slot) = styles.entry(item)
                    && let Some(style) = surface(ex, &mut long, Some(list))
                {
                    slot.insert(style);
                }
            }
            "CONTEXT_DEPENDENT_INVISIBILITY" => scoped.visibility.push(id),
            "PRESENTATION_LAYER_ASSIGNMENT" => {
                let s = |i: usize| p.get(i).and_then(Param::as_str).unwrap_or("").to_owned();
                layers.push(Layer {
                    entity: id,
                    name: s(0),
                    description: s(1),
                    items: crate::callouts::refs(p.get(2)).collect(),
                });
            }
            "INVISIBILITY" => queue.extend(crate::callouts::refs(p.first())),
            "SHAPE_REPRESENTATION_RELATIONSHIP" | "REPRESENTATION_RELATIONSHIP"
                if !e.is_complex() =>
            {
                if let (Some(a), Some(b)) = (rf(2), rf(3)) {
                    links.entry(a).or_default().push(b);
                    links.entry(b).or_default().push(a);
                }
            }
            // A draughting model's items are drawn annotations: it hides as itself.
            _ if e.record("DRAUGHTING_MODEL").is_none() => {
                let items = representation_params(e).and_then(|p| p.get(1)?.as_list());
                if let Some(items) = items {
                    reps.insert(id, items.iter().filter_map(Param::as_ref_id).collect());
                }
            }
            _ => {}
        }
    }
    let item_of = |i: u64| styled.get(&i).copied().unwrap_or(i);
    let by_layer: BTreeMap<u64, &Layer> = layers.iter().map(|l| (l.entity, l)).collect();
    let mut invisible = BTreeSet::new();
    let mut seen = BTreeSet::new();
    // Keep a placement's own ids through invisibility, even inside a layer. Substituting
    // their targets here would hide the shared item on every path. A styled item that also
    // styles the part hides it on every path, as one without a placement does.
    let hidden = |id| {
        if scoped.styles.get(&id).is_some_and(|c| !c.shared) {
            id
        } else {
            item_of(id)
        }
    };
    while let Some(id) = queue.pop() {
        let t = hidden(id);
        if !seen.insert(t) {
            continue;
        }
        if let Some(l) = by_layer.get(&t) {
            queue.extend(l.items.iter().copied());
        } else if let Some(items) = reps.get(&t) {
            invisible.extend(items.iter().copied().map(hidden));
            queue.extend(links.get(&t).into_iter().flatten().copied());
        } else {
            invisible.insert(t);
        }
    }
    for layer in &mut layers {
        for id in &mut layer.items {
            *id = item_of(*id);
        }
    }
    let mut out = Presentation {
        styles,
        layers,
        invisible,
        ..Presentation::default()
    };
    let used = scoped.apply(ex, &contexts, &mut long, &mut out);
    (out, used)
}

/// The look of each item a `STYLED_ITEM` gives a curve style or a point style, by item: the
/// colour of the first such style its list reaches. The first styled item of an item wins.
pub(crate) fn curve_styles(ex: &Exchange) -> BTreeMap<u64, Style> {
    let mut out = BTreeMap::new();
    let mut long = Long::default();
    let mut contexts = occurrence::Contexts::default();
    for (id, e) in ex.instances() {
        if !matches!(e.name(), "STYLED_ITEM" | "OVER_RIDING_STYLED_ITEM") || e.is_complex() {
            continue;
        }
        let p = e.params();
        let Some(item) = p.get(2).and_then(Param::as_ref_id) else {
            continue;
        };
        if out.contains_key(&item) {
            continue;
        }
        let (definition, _) = contexts.split(ex, id, e);
        // CURVE_STYLE: (name, font, width, colour); POINT_STYLE: (name, marker, size, colour).
        let own = search(
            ex,
            &mut long,
            definition.as_deref(),
            |n| n.starts_with("SURFACE_"),
            |e| match e.name() {
                "CURVE_STYLE" | "POINT_STYLE" => e.params().get(3).cloned(),
                _ => None,
            },
        );
        if let Some((colour, name)) = colour(ex, &mut long, own.as_ref()) {
            out.insert(
                item,
                Style {
                    colour,
                    name,
                    opacity: None,
                },
            );
        }
    }
    out
}

/// The entities a style search does not follow: not the surface's colour.
fn not_surface(name: &str) -> bool {
    matches!(
        name,
        "CURVE_STYLE"
            | "CURVE_STYLE_RENDERING"
            | "POINT_STYLE"
            | "SYMBOL_STYLE"
            | "TEXT_STYLE"
            | "NULL_STYLE"
            | "SURFACE_STYLE_BOUNDARY"
            | "SURFACE_STYLE_SILHOUETTE"
            | "SURFACE_STYLE_SEGMENTATION_CURVE"
            | "SURFACE_STYLE_CONTROL_GRID"
            | "SURFACE_STYLE_PARAMETER_LINE"
    )
}

/// Pushes every reference in `p` (lists and typed values to [`MAX_STYLE_DEPTH`]).
fn refs(p: &Param, out: &mut VecDeque<u64>, depth: usize) {
    match p {
        Param::Ref(r) => out.push_back(*r),
        Param::List(v) if depth < MAX_STYLE_DEPTH => {
            for x in v {
                refs(x, out, depth + 1);
            }
        }
        Param::Typed { value, .. } if depth < MAX_STYLE_DEPTH => refs(value, out, depth + 1),
        _ => {}
    }
}

/// The references of the long entities styles go through. Any number of items may share a style,
/// so a long one is walked once and not for each of them. Nothing a search would reach is lost:
/// it stops after [`MAX_STYLE_ENTITIES`], so of one entity it needs no more than the first
/// different ones.
#[derive(Default)]
pub(crate) struct Long(BTreeMap<u64, Vec<u64>>);

/// Most parameters and list entries of an entity that is walked anew each time.
const SHORT: usize = 256;

impl Long {
    /// Pushes the references of entity `id`.
    fn refs(&mut self, id: u64, e: &scx_p21::Instance, out: &mut VecDeque<u64>) {
        if let Some(known) = self.0.get(&id) {
            out.extend(known);
            return;
        }
        // The second argument of a context assignment names its scope, never a source
        // of colour or opacity. Keep the same bound on shared style lists.
        let limit = if e.name() == "PRESENTATION_STYLE_BY_CONTEXT" {
            1
        } else {
            usize::MAX
        };
        let params = || e.records().iter().flat_map(|r| &r.params).take(limit);
        let mut left = SHORT;
        if params().all(|p| short(p, 0, &mut left)) {
            params().for_each(|p| refs(p, out, 0));
            return;
        }
        let mut all = VecDeque::new();
        params().for_each(|p| refs(p, &mut all, 0));
        let mut seen = BTreeSet::new();
        all.retain(|r| seen.len() <= MAX_STYLE_ENTITIES + 1 && seen.insert(*r));
        out.extend(&all);
        self.0.insert(id, all.into());
    }
}

/// Whether `p` is walked with `left` more parameters, which it takes.
fn short(p: &Param, depth: usize, left: &mut usize) -> bool {
    let Some(less) = left.checked_sub(1) else {
        return false;
    };
    *left = less;
    match p {
        Param::List(v) if depth < MAX_STYLE_DEPTH => v.iter().all(|x| short(x, depth + 1, left)),
        Param::Typed { value, .. } if depth < MAX_STYLE_DEPTH => short(value, depth + 1, left),
        _ => true,
    }
}

/// The bounded breadth-first search from a style list, in the file's order: the first
/// entity `hit` takes, skipping what `skip`
/// names (and not descending into it).
fn search<'a, T>(
    ex: &'a Exchange,
    long: &mut Long,
    styles: Option<&Param>,
    skip: impl Fn(&str) -> bool,
    hit: impl Fn(&'a scx_p21::Instance) -> Option<T>,
) -> Option<T> {
    let mut queue: VecDeque<u64> = VecDeque::new();
    refs(styles?, &mut queue, 0);
    search_from(ex, long, queue, skip, hit)
}

/// [`search`] from the references of a style list.
fn search_from<'a, T>(
    ex: &'a Exchange,
    long: &mut Long,
    mut queue: VecDeque<u64>,
    skip: impl Fn(&str) -> bool,
    hit: impl Fn(&'a scx_p21::Instance) -> Option<T>,
) -> Option<T> {
    let mut seen = BTreeSet::new();
    while let Some(id) = queue.pop_front() {
        if seen.len() > MAX_STYLE_ENTITIES {
            break;
        }
        if !seen.insert(id) {
            continue;
        }
        let Some(e) = ex.get(id) else { continue };
        if skip(e.name()) {
            continue;
        }
        if let Some(t) = hit(e) {
            return Some(t);
        }
        long.refs(id, e, &mut queue);
    }
    None
}

/// The surface colour a style list reaches first, with its name in the file.
fn colour(
    ex: &Exchange,
    long: &mut Long,
    styles: Option<&Param>,
) -> Option<([f64; 3], Option<String>)> {
    search(ex, long, styles, not_surface, colour_of)
}

/// The colour a colour entity gives, with its name in the file.
fn colour_of(e: &scx_p21::Instance) -> Option<([f64; 3], Option<String>)> {
    let name = e.params().first().and_then(Param::as_str);
    let rgb = rgb_of(e)?;
    Some((rgb, name.filter(|s| !s.is_empty()).map(str::to_owned)))
}

/// The colour alone.
fn rgb_of(e: &scx_p21::Instance) -> Option<[f64; 3]> {
    match e.name() {
        "COLOUR_RGB" => {
            let p = e.params();
            let c = |i: usize| p.get(i).and_then(Param::as_f64).map(|x| x.clamp(0.0, 1.0));
            Some([c(1)?, c(2)?, c(3)?])
        }
        "DRAUGHTING_PRE_DEFINED_COLOUR" => {
            let named = e.params().first().and_then(Param::as_str).unwrap_or("");
            Some(match named {
                "red" => [1.0, 0.0, 0.0],
                "green" => [0.0, 1.0, 0.0],
                "blue" => [0.0, 0.0, 1.0],
                "yellow" => [1.0, 1.0, 0.0],
                "magenta" => [1.0, 0.0, 1.0],
                "cyan" => [0.0, 1.0, 1.0],
                "black" => [0.0, 0.0, 0.0],
                _ => [1.0, 1.0, 1.0],
            })
        }
        _ => None,
    }
}

/// How a style list draws lines: the first colour it reaches, and the first `CURVE_STYLE`'s
/// width, in the file's unit, and font, which is the file's own text: many lines may share it.
#[derive(Clone, Copy, Default)]
pub(crate) struct Line<'a> {
    pub(crate) colour: Option<[f64; 3]>,
    pub(crate) width: Option<f64>,
    pub(crate) font: Option<&'a str>,
}

pub(crate) fn line<'a>(ex: &'a Exchange, long: &mut Long, styles: Option<&Param>) -> Line<'a> {
    // The list is walked once for the two searches.
    let mut from = VecDeque::new();
    if let Some(styles) = styles {
        refs(styles, &mut from, 0);
    }
    let curve = search_from(
        ex,
        long,
        from.clone(),
        |_| false,
        |e| {
            (e.name() == "CURVE_STYLE").then(|| {
                let p = e.params();
                let font = p
                    .get(1)
                    .and_then(Param::as_ref_id)
                    .and_then(|f| ex.get(f))
                    .and_then(|f| f.params().first())
                    .and_then(Param::as_str);
                let width = match p.get(2) {
                    Some(Param::Typed { value, .. }) => value.as_f64(),
                    p => p.and_then(Param::as_f64),
                };
                (width, font)
            })
        },
    );
    let (width, font) = curve.unwrap_or_default();
    Line {
        colour: search_from(ex, long, from, |_| false, rgb_of),
        width,
        font,
    }
}

/// The transparency in `[0, 1]` a style list reaches first (0 opaque).
fn transparency(ex: &Exchange, long: &mut Long, styles: Option<&Param>) -> Option<f64> {
    search(
        ex,
        long,
        styles,
        |n| n == "COLOUR_RGB",
        |e| {
            (e.name() == "SURFACE_STYLE_TRANSPARENT").then(|| {
                e.params()
                    .first()
                    .and_then(Param::as_f64)
                    .filter(|x| x.is_finite())
                    .map(|x| x.clamp(0.0, 1.0))
            })?
        },
    )
}
