// Written for solidcorex. Apache-2.0.
//! How written items look: surface colours as `STYLED_ITEM` chains and presentation layers
//! (the pin's `solidcore_step::write::product::{Colour, style}` and the layer assignment of
//! `products_with_face_names`). [`crate::presentation`] reads both back.
//!
//! SolidCraft's STEP export (`crates/kernel/src/step_out.rs`, `export_body`) passes each body's
//! colour with its paint's opacity and name, its faces' own colours and its layer.

use core::fmt;
use std::collections::BTreeMap;

use scx_brep::FaceId;

use scx_num::error::ErrorKind;
use scx_p21::exchange::{Instance, Param};
use scx_p21::{P21Error, Writer};

use super::{
    Item, Omitted, On, OnUnwritable, Part, Target, WriteError, WriteOptions, ids, r, refs, s,
};

/// A surface colour to write: sRGB, its opacity and its name (`COLOUR_RGB`'s name).
///
/// Made only by [`Colour::new`] or [`Colour::opaque`], so every colour holds numbers the file
/// can state (the pin refuses the same values at export, `ExportError::Colour`).
#[derive(Clone, Debug, PartialEq)]
pub struct Colour {
    rgb: [f64; 3],
    opacity: f64,
    name: String,
}

/// A colour component or opacity that is not a number from 0 to 1.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum BadColour {
    /// A red, green or blue component (its index) outside `[0, 1]` or not a number.
    Component(usize),
    /// The opacity outside `[0, 1]` or not a number.
    Opacity,
}

impl Colour {
    /// The colour `rgb` (each component in `[0, 1]`) at `opacity` (0 invisible, 1 opaque), named
    /// `name` in the file (empty for none).
    ///
    /// # Errors
    ///
    /// [`BadColour`]: a component or the opacity is not a number from 0 to 1.
    pub fn new(rgb: [f64; 3], opacity: f64, name: impl Into<String>) -> Result<Self, BadColour> {
        let unit = |x: f64| (0.0..=1.0).contains(&x);
        if let Some(i) = rgb.iter().position(|&c| !unit(c)) {
            return Err(BadColour::Component(i));
        }
        if !unit(opacity) {
            return Err(BadColour::Opacity);
        }
        Ok(Self {
            rgb,
            opacity,
            name: name.into(),
        })
    }

    /// The opaque, unnamed colour `rgb`.
    ///
    /// # Errors
    ///
    /// As [`Colour::new`].
    pub fn opaque(rgb: [f64; 3]) -> Result<Self, BadColour> {
        Self::new(rgb, 1.0, String::new())
    }

    /// Red, green and blue, each in `[0, 1]`.
    #[must_use]
    pub const fn rgb(&self) -> [f64; 3] {
        self.rgb
    }

    /// The opacity in `[0, 1]` (1 opaque).
    #[must_use]
    pub const fn opacity(&self) -> f64 {
        self.opacity
    }

    /// The colour's name, empty for none.
    #[must_use]
    pub fn name(&self) -> &str {
        &self.name
    }
}

impl BadColour {
    /// The class of the error (01 §5).
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Component(_) => "step_write_bad_colour_component",
            Self::Opacity => "step_write_bad_opacity",
        }
    }
}

impl fmt::Display for BadColour {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Component(i) => write!(f, "colour component {i} is not a number from 0 to 1"),
            Self::Opacity => f.write_str("the opacity is not a number from 0 to 1"),
        }
    }
}

impl std::error::Error for BadColour {}

/// Styles `item` with `colour`: a `STYLED_ITEM` over a shared chain of `COLOUR_RGB`, fill
/// area, surface side style (with a `SURFACE_STYLE_TRANSPARENT` rendering when not opaque) and
/// style assignment (the pin's `style`). The IGES reader styles its restated faces and solids with
/// it too.
///
/// # Errors
///
/// The writer's refusals.
pub fn style(w: &mut Writer, item: u64, colour: &Colour) -> Result<u64, P21Error> {
    let psa = assignment(w, colour)?;
    w.add_distinct(Instance::simple(
        "STYLED_ITEM",
        vec![s("color"), refs(&[psa]), r(item)],
    ))
}

fn assignment(w: &mut Writer, colour: &Colour) -> Result<u64, P21Error> {
    let [red, green, blue] = colour.rgb;
    let rgb = w.add(Instance::simple(
        "COLOUR_RGB",
        vec![
            s(&colour.name),
            Param::Real(red),
            Param::Real(green),
            Param::Real(blue),
        ],
    ))?;
    let fasc = w.add(Instance::simple(
        "FILL_AREA_STYLE_COLOUR",
        vec![s(""), r(rgb)],
    ))?;
    let fas = w.add(Instance::simple(
        "FILL_AREA_STYLE",
        vec![s(""), refs(&[fasc])],
    ))?;
    let ssfa = w.add(Instance::simple("SURFACE_STYLE_FILL_AREA", vec![r(fas)]))?;
    let mut sides = vec![ssfa];
    if colour.opacity < 1.0 {
        // A transparency is a rendering property (ISO 10303-46): a side style takes it only
        // through a rendering (the pin's #34028).
        let through = w.add(Instance::simple(
            "SURFACE_STYLE_TRANSPARENT",
            vec![Param::Real(1.0 - colour.opacity)],
        ))?;
        sides.push(w.add(Instance::simple(
            "SURFACE_STYLE_RENDERING_WITH_PROPERTIES",
            vec![
                Param::Enum("NORMAL_SHADING".into()),
                r(rgb),
                refs(&[through]),
            ],
        ))?);
    }
    let sss = w.add(Instance::simple(
        "SURFACE_SIDE_STYLE",
        vec![s(""), refs(&sides)],
    ))?;
    let ssu = w.add(Instance::simple(
        "SURFACE_STYLE_USAGE",
        vec![Param::Enum("BOTH".into()), r(sss)],
    ))?;
    w.add(Instance::simple(
        "PRESENTATION_STYLE_ASSIGNMENT",
        vec![refs(&[ssu])],
    ))
}

/// The look of one placed body or face. Remove the assignment to inherit the definition again.
#[derive(Clone, Debug, PartialEq)]
pub struct OccurrenceStyle {
    /// Indices in successive [`Part::children`], starting at the root. Two uses of one
    /// subassembly differ in an earlier index, even when their last index is the same.
    pub path: Vec<usize>,
    /// Index in the last part's bodies.
    pub body: usize,
    /// Its face, or the whole body.
    pub face: Option<FaceId>,
    /// A replacement colour, or none to hide without changing the colour.
    pub colour: Option<Colour>,
    /// Hide this occurrence of the item, independently of opacity.
    pub hidden: bool,
}

/// Why an [`OccurrenceStyle`] cannot be written.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum StyleFault {
    /// The path is empty or a child on it is absent.
    Path,
    /// No such body or face was written in this file.
    Target,
    /// More than one assignment names the same item on the same path.
    Conflict,
    /// Neither a colour nor invisibility was requested.
    Empty,
}

impl OccurrenceStyle {
    fn targets(
        &self,
        parts: &[Part<'_>],
        mut part: usize,
        relationships: &BTreeMap<(usize, usize), u64>,
        entities: &ids::Entities,
    ) -> Result<(Vec<u64>, Vec<u64>), StyleFault> {
        if self.path.is_empty() {
            return Err(StyleFault::Path);
        }
        let mut path = Vec::new();
        for &k in &self.path {
            path.push(*relationships.get(&(part, k)).ok_or(StyleFault::Path)?);
            let child = parts.get(part).and_then(|p| p.children.get(k));
            part = child.ok_or(StyleFault::Path)?.part;
        }
        let body = self.body;
        let target = match self.face {
            Some(face) => Target::Item {
                part,
                on: On {
                    body,
                    item: Item::Face(face),
                },
            },
            None => Target::Body { part, body },
        };
        let items = entities.get(&target);
        if items.is_empty() {
            return Err(StyleFault::Target);
        }
        if self.colour.is_none() && !self.hidden {
            return Err(StyleFault::Empty);
        }
        Ok((path, items))
    }
}

/// A styled item with no colour can still be overridden or listed as invisible.
fn no_colour(w: &mut Writer) -> Result<u64, P21Error> {
    let null = Param::typed("NULL_STYLE", Param::Enum("NULL".into()));
    w.add(Instance::simple(
        "PRESENTATION_STYLE_ASSIGNMENT",
        vec![Param::List(vec![null])],
    ))
}

/// ISO 10303-46: the context is the ordered list of relationships placing the item.
/// Only the styled item in that context is ever named by the invisibility.
// perf: look up each path by its steps, without expanding the product tree.
pub(super) fn occurrences(
    w: &mut Writer,
    parts: &[Part<'_>],
    root: usize,
    opts: &WriteOptions,
    relationships: &BTreeMap<(usize, usize), u64>,
    entities: &ids::Entities,
    styled: &mut Vec<u64>,
    omitted: &mut Vec<(usize, Omitted)>,
) -> Result<(), WriteError> {
    let mut bases = BTreeMap::new();
    for &id in styled.iter() {
        if let Some(item) = w
            .get(id)
            .and_then(|e| e.params().get(2))
            .and_then(Param::as_ref_id)
        {
            bases.entry(item).or_insert(id);
        }
    }
    let key = |a: &OccurrenceStyle| (a.body, a.face);
    let mut counts = BTreeMap::new();
    for a in &opts.occurrence_styles {
        *counts.entry((&a.path, key(a))).or_insert(0_usize) += 1;
    }
    let mut hidden = Vec::new();
    for (at, a) in opts.occurrence_styles.iter().enumerate() {
        let targets = if counts.get(&(&a.path, key(a))) == Some(&1) {
            a.targets(parts, root, relationships, entities)
        } else {
            Err(StyleFault::Conflict)
        };
        let (path, items) = match targets {
            Ok(pair) => pair,
            Err(cause) => {
                let path = a.path.clone();
                if opts.unwritable == OnUnwritable::Refuse {
                    return Err(WriteError::OccurrenceStyle { at, path, cause });
                }
                omitted.push((root, Omitted::OccurrenceStyle { at, path, cause }));
                continue;
            }
        };
        let psa = match &a.colour {
            Some(c) => assignment(w, c)?,
            None => no_colour(w)?,
        };
        for item in items {
            let base = match bases.entry(item) {
                std::collections::btree_map::Entry::Occupied(e) => *e.get(),
                std::collections::btree_map::Entry::Vacant(e) => {
                    let none = no_colour(w)?;
                    let id = w.add_distinct(Instance::simple(
                        "STYLED_ITEM",
                        vec![s(""), refs(&[none]), r(item)],
                    ))?;
                    styled.push(id);
                    *e.insert(id)
                }
            };
            let id = w.add_distinct(Instance::simple(
                "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM",
                vec![s(""), refs(&[psa]), r(item), r(base), refs(&path)],
            ))?;
            styled.push(id);
            if a.hidden {
                hidden.push(id);
            }
        }
    }
    if !hidden.is_empty() {
        w.add_distinct(Instance::simple("INVISIBILITY", vec![refs(&hidden)]))?;
    }
    Ok(())
}
