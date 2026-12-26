// Written for solidcorex. Apache-2.0.
//! How written items look: surface colours as `STYLED_ITEM` chains and presentation layers
//! (the pin's `solidcore_step::write::product::{Colour, style}` and the layer assignment of
//! `products_with_face_names`). [`crate::presentation`] reads both back.
//!
//! SolidCraft's STEP export (`crates/kernel/src/step_out.rs`, `export_body`) passes each body's
//! colour with its paint's opacity and name, its faces' own colours and its layer.

use core::fmt;

use scx_num::error::ErrorKind;
use scx_p21::exchange::{Instance, Param};
use scx_p21::{P21Error, Writer};

use super::{r, refs, s};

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
    let psa = w.add(Instance::simple(
        "PRESENTATION_STYLE_ASSIGNMENT",
        vec![refs(&[ssu])],
    ))?;
    w.add_distinct(Instance::simple(
        "STYLED_ITEM",
        vec![s("color"), refs(&[psa]), r(item)],
    ))
}
