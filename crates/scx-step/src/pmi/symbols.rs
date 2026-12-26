// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The surface texture and weld symbols a file only draws. A drawn annotation may state its
//! text in its validation property, the `equivalent unicode string` (CAx-IF recommended
//! practice 4.1 §10.2.3.3.1). It is a symbol's where the annotation's geometry is named one of
//! Table 18's [`Kind`]s, or where the text starts with `SRF` or `WLD`.
//!
//! [`drawn`] gives each as the [`Note`] it would be, on the features the annotation is linked to,
//! apart from the notes of [`read`](super::read): it is no `semantic text` of the file, so the
//! counts of notes do not have it. A symbol that is one too is not given twice.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::Exchange;
use scx_p21::exchange::{Instance, Param, Record};
use scx_p21::product::representation_params;

use super::counts::PROPERTY;
use super::losses::{attributes, is_callout, members};
use super::notes::{Notes, described, is_aspect};
use super::{
    FileItem, Line, NOWHERE, Note, NoteOn, Reader, Skip, Skipped, Symbol, Why, is_note, refers,
};

/// The name of the figure a drawn annotation states its text in.
const TEXT: &str = "equivalent unicode string";

/// What a drawn annotation shows, of the names of RP 4.1 Table 18 (§8.4) that no other record is
/// for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Kind {
    /// `surface roughness`.
    SurfaceRoughness,
    /// `weld symbol`.
    WeldSymbol,
    /// `general tolerance`.
    GeneralTolerance,
}

impl Kind {
    const ALL: [Self; 3] = [
        Self::SurfaceRoughness,
        Self::WeldSymbol,
        Self::GeneralTolerance,
    ];

    /// Its name in Table 18.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::SurfaceRoughness => "surface roughness",
            Self::WeldSymbol => "weld symbol",
            Self::GeneralTolerance => "general tolerance",
        }
    }

    /// The kind of a name.
    #[must_use]
    pub fn of(name: &str) -> Option<Self> {
        let name = name.trim();
        Self::ALL
            .into_iter()
            .find(|k| k.name().eq_ignore_ascii_case(name))
    }

    /// The kind of a text, by its keyword.
    fn of_text(text: &str) -> Option<Self> {
        Symbol::is_one(text).then(|| {
            if text.trim_start().starts_with("SRF") {
                Self::SurfaceRoughness
            } else {
                Self::WeldSymbol
            }
        })
    }
}

/// A symbol a file only draws.
#[derive(Clone, Debug, PartialEq)]
pub struct Drawn {
    /// Its validation property (entity id).
    pub entity: u64,
    /// What it is: by its geometry's name, or else by its text.
    pub kind: Kind,
    /// The part, by its `PRODUCT_DEFINITION_SHAPE`; `None` where the drawing is linked to
    /// nothing that says so.
    pub shape: Option<u64>,
    /// Its text and what it is on: every item the drawing is linked to, or the part.
    /// [`Note::symbol`] reads the text.
    pub note: Note<FileItem>,
}

/// What [`drawn`] finds.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Drawings {
    /// The symbols, in the order of their properties.
    pub symbols: Vec<Drawn>,
    /// Those left out, by their properties: one whose text or features pass what is read of a
    /// file (as for notes), a feature the file does not give whole, or a drawing or a text it
    /// refers to and does not have. Each once; the texts before the cause are in `symbols`.
    pub skipped: Vec<Skipped>,
}

/// The surface texture, weld and general tolerance symbols the drawn annotations of `ex` state as
/// text.
#[must_use]
pub fn drawn(ex: &Exchange) -> Drawings {
    let all = ex.in_id_order();
    // Many files state none, so nothing else is gathered before a property is found.
    let states = |e: &Instance| {
        e.record("PROPERTY_DEFINITION")
            .is_some_and(|p| named(p, PROPERTY))
    };
    if !all.iter().any(|(_, e)| states(e)) {
        return Drawings::default();
    }
    // Each drawn element to what it is linked to.
    let mut links: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    for (_, e) in all.iter() {
        if let Some(p) = association(e)
            && let Some(to) = reference(p, 2)
        {
            for element in elements(p.get(4)) {
                links.entry(element).or_default().push(to);
            }
        }
    }
    let reader = Reader::new(ex);
    let mut notes = reader.gather_notes(BTreeMap::new());
    let mut out = Drawings::default();
    let mut texts_of: BTreeMap<u64, Texts<'_>> = BTreeMap::new();
    let mut items = Items::new();
    for (id, e) in all.iter() {
        // Another property may state its text by the same name: a note does, as `read` has it.
        let Some(on) = e
            .record("PROPERTY_DEFINITION")
            .filter(|p| named(p, PROPERTY))
            .and_then(|p| reference(p, 2))
        else {
            continue;
        };
        let element = element_of(ex, on);
        let linked = links.contains_key(&element);
        let drawing = ex.get(element);
        if !linked && drawing.is_some_and(|e| !is_drawn(e)) {
            continue;
        }
        let reps = notes.representations.get(&id).cloned().unwrap_or_default();
        // Each representation is gone through once, however many properties share it.
        for rep in &reps {
            texts_of
                .entry(*rep)
                .or_insert_with(|| texts(ex, *rep, &mut items));
        }
        let has = || reps.iter().filter_map(|rep| texts_of.get(rep));
        let drawn_as = drawn_kind(ex, element);
        let mut texts = has().flat_map(|t| &t.known);
        // Whether it draws a symbol that is no note of the file.
        let mut symbol = drawn_as.is_some();
        let read = texts.try_for_each(|&(text, says)| {
            notes.budget.take(1, 0)?;
            let Some(kind) = drawn_as.or(says) else {
                return Ok(());
            };
            notes.budget.take(0, text.len())?;
            // A link to a drawing that is not there says nothing of what was drawn.
            if drawing.is_none() {
                return Err(Skip::Broken);
            }
            if let Some((shape, on)) = reader.features(element, &links, &mut notes)? {
                let line = Line {
                    name: String::new(),
                    text: text.to_owned(),
                };
                symbol = true;
                out.symbols.push(Drawn {
                    entity: id,
                    kind,
                    shape,
                    note: Note {
                        lines: vec![line],
                        on,
                    },
                });
            }
            Ok(())
        });
        // A symbol of which a text is not there.
        let lost = symbol && has().any(|t| t.missing);
        let read = read.and(if lost { Err(Skip::Broken) } else { Ok(()) });
        // What stops one text stops those after it, so a property is named once.
        if let Err(why) = read {
            out.skipped.push(Skipped {
                entity: id,
                why,
                lost: Vec::new(),
            });
        }
    }
    out
}

/// Whether the first of `p` is `name`.
fn named(p: &[Param], name: &str) -> bool {
    p.first()
        .and_then(Param::as_str)
        .is_some_and(|n| n.trim().eq_ignore_ascii_case(name))
}

/// Whether `e` is a drawn element: a callout or an annotation, of any kind.
fn is_drawn(e: &Instance) -> bool {
    is_callout(e) || e.records().iter().any(|r| r.name.contains("ANNOTATION"))
}

/// The drawn elements a link names: one, or a set or list of them, which are typed.
fn elements(p: Option<&Param>) -> impl Iterator<Item = u64> {
    let p = match p {
        Some(Param::Typed { value, .. }) => Some(&**value),
        p => p,
    };
    members(p).iter().filter_map(Param::as_ref_id)
}

/// The text each item gone through states, with the kind of symbol it says: a text is read for
/// that once, however many representations have the item and however often.
type Items<'e> = BTreeMap<u64, Option<(&'e str, Option<Kind>)>>;

/// What a representation states.
struct Texts<'e> {
    known: Vec<(&'e str, Option<Kind>)>,
    /// It, or an item of it, is not in the file.
    missing: bool,
}

/// The texts that representation `rep` states.
fn texts<'e>(ex: &'e Exchange, rep: u64, known: &mut Items<'e>) -> Texts<'e> {
    let items = ex
        .get(rep)
        .and_then(representation_params)
        .and_then(|p| p.get(1)?.as_list());
    let mut out = Texts {
        known: Vec::new(),
        missing: items.is_none(),
    };
    for item in items.unwrap_or(&[]) {
        match item.as_ref_id().and_then(|id| Some((id, ex.get(id)?))) {
            Some((id, e)) => {
                let text = || stated(e).map(|text| (text, Kind::of_text(text)));
                out.known.extend(*known.entry(id).or_insert_with(text));
            }
            None => out.missing = true,
        }
    }
    out
}

/// The text of `e`, where it is the item an annotation states its text in.
fn stated(e: &Instance) -> Option<&str> {
    let (name, text) = described(e)?;
    name.trim().eq_ignore_ascii_case(TEXT).then_some(text)
}

/// The attributes of the link of a drawn element to what it is of: a complex instance has them
/// in the record of the usage it is a kind of.
fn association(e: &Instance) -> Option<&[Param]> {
    let link = |r: &Record| r.name.starts_with("DRAUGHTING_MODEL_ITEM_ASSOCIATION");
    let own = e.records().iter().find(|r| link(r))?;
    let usage = e.record("ITEM_IDENTIFIED_REPRESENTATION_USAGE");
    Some(usage.unwrap_or(&own.params))
}

fn reference(p: &[Param], at: usize) -> Option<u64> {
    p.get(at).and_then(Param::as_ref_id)
}

/// The drawn element a property of `on` is on: that, or what it is in a drawing.
fn element_of(ex: &Exchange, on: u64) -> u64 {
    ex.get(on)
        .filter(|e| e.has("CHARACTERIZED_ITEM_WITHIN_REPRESENTATION"))
        .map(|e| attributes(e, "CHARACTERIZED_ITEM_WITHIN_REPRESENTATION", 2))
        .map_or(on, |p| p.first().map_or(NOWHERE, refers))
}

/// The most annotations of a callout that are looked at for its kind; the first is to be its
/// main one (RP 4.1 §8.3.1).
const LOOKS: usize = 16;

/// The kind the geometry of the drawn `element`, a callout or an annotation, is named.
fn drawn_kind(ex: &Exchange, element: u64) -> Option<Kind> {
    let e = ex.get(element)?;
    let annotations: Vec<u64> = if is_callout(e) {
        let contents = members(attributes(e, "DRAUGHTING_CALLOUT", 1).first()).iter();
        contents.take(LOOKS).filter_map(Param::as_ref_id).collect()
    } else {
        vec![element]
    };
    annotations.into_iter().find_map(|a| {
        let a = ex.get(a)?;
        // A simple annotation's third is its geometry; a complex one's is its styled item's
        // second.
        let geometry = match a.record("STYLED_ITEM") {
            Some(p) if a.is_complex() => p.get(1),
            _ => a.params().get(2),
        };
        let geometry = ex.get(geometry?.as_ref_id()?)?;
        let name = geometry
            .record("REPRESENTATION_ITEM")
            .and_then(|p| p.first())
            .or_else(|| geometry.params().first());
        Kind::of(name?.as_str()?)
    })
}

impl Reader<'_> {
    /// The part's shape and the features the drawn `element` is linked to; `None` where it draws
    /// a note of the file. A feature that cannot be read whole is a cause: on the others alone,
    /// or on the part, the symbol would say something else.
    fn features(
        &self,
        element: u64,
        links: &BTreeMap<u64, Vec<u64>>,
        notes: &mut Notes,
    ) -> Why<Option<(Option<u64>, NoteOn<FileItem>)>> {
        let (mut shape, mut items) = (None, Vec::new());
        let mut has = BTreeSet::new();
        let links = links.get(&element).map_or(&[][..], Vec::as_slice);
        notes.budget.take(links.len(), 0)?;
        for &to in links {
            if self.find(to).is_some_and(is_note) {
                return Ok(None);
            }
            match self.note_on(to, notes) {
                Ok((of, on)) => {
                    // The items of two parts are no feature of either.
                    if shape.is_some_and(|shape| shape != of) {
                        return Err(Skip::NotePlace { entity: to });
                    }
                    shape = Some(of);
                    if let NoteOn::Items(more) = on {
                        items.extend(more.into_iter().filter(|i| has.insert(i.clone())));
                    }
                }
                // A link to a dimension beside it, or to nothing, says nothing of the symbol's.
                // One to a feature or a shape does, also where the file does not give what of
                // the part that is.
                Err(Skip::NotePlace { .. } | Skip::Broken) if !self.is_place(to) => {}
                Err(why) => return Err(why),
            }
        }
        let on = if items.is_empty() {
            NoteOn::Part
        } else {
            NoteOn::Items(items)
        };
        Ok(Some((shape, on)))
    }

    /// Whether the entity `id` is a shape or a shape aspect, whatever it is of.
    fn is_place(&self, id: u64) -> bool {
        self.find(id)
            .is_some_and(|e| is_aspect(e) || e.has("PRODUCT_DEFINITION_SHAPE"))
    }
}
