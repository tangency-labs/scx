// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The saved views of a file (RP 4.1 §9.4): from where the model is seen, how much of it, what is
//! cut away and which callouts are shown.
//!
//! - **A view** is a camera and a `DRAUGHTING_MODEL` that lists it (§9.4.2.6): the model says
//!   what is shown, the camera from where. A model with two cameras is two views; a model with
//!   none is a set of callouts and geometry without a view ([`Views::models`] has every model).
//! - **Its name** is the `MODEL_GEOMETRIC_VIEW`'s and, where that is empty or missing, the
//!   camera's (§9.4.2). Names may repeat; [`Views::unique_names`] makes them differ as the
//!   practice says.
//! - **The camera** ([`Camera`]) is a `CAMERA_MODEL_D3` or a subtype with its view volume.
//! - **A section** ([`Section`]) is what a `CAMERA_MODEL_D3_MULTI_CLIPPING` leaves of the model
//!   (§9.4.3): the side of each plane its normal points to stays, the other is cut away.
//!
//! [`read`] takes the callouts of [`crate::callouts`], so a view names them by entity id.
//! [`counts`] compares what a file states of its views and annotations with what was read. Every
//! length is in millimetres, in the coordinates of the part.

use scx_num::vector3d::Point3;
use scx_p21::units::UnitsFault;

mod camera;
pub mod counts;
mod reader;
mod section;
mod shown;

pub use camera::{Camera, Projection, Setup, Window};
pub use reader::read;
pub(crate) use section::MAX_DEPTH;
pub use section::{MAX_SECTION_PARTS, Section};
pub use shown::{MAX_SHOWN, Shown, ShownBody};

/// Most entries of the paths and styles of the overrides of one file's models, one shared by
/// several models counted once for each; a camera's name counts as one for every 16 bytes.
pub const MAX_ENTRIES: usize = 1_000_000;

/// The saved views of a file.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Views {
    /// The views, by their models' entity ids and in the order each model lists its cameras.
    pub views: Vec<View>,
    /// Every `DRAUGHTING_MODEL`, by entity id.
    pub models: Vec<Model>,
    /// The callouts no view shows, by entity id: no model that lists a camera has them.
    pub unshown: Vec<u64>,
    /// What was not read.
    pub skipped: Vec<Skipped>,
}

/// A saved view.
#[derive(Clone, Debug, PartialEq)]
pub struct View {
    /// The `MODEL_GEOMETRIC_VIEW` that names it, if the file has one (AP242 edition 2 on).
    pub entity: Option<u64>,
    /// The camera's entity.
    pub camera: u64,
    /// The `DRAUGHTING_MODEL` that lists the camera: one of [`Views::models`].
    pub model: u64,
    /// Its name.
    pub name: String,
    /// Whether it is the one to open the model with (a `DEFAULT_MODEL_GEOMETRIC_VIEW`).
    pub default: bool,
    /// From where, and how much.
    pub at: Camera,
    /// What is left of the model, if something is cut away. None too where the file's section
    /// does not read; the camera is then in [`Views::skipped`].
    pub section: Option<Section>,
}

/// A `DRAUGHTING_MODEL`: callouts and geometry shown together.
#[derive(Clone, Debug, PartialEq)]
pub struct Model {
    /// The model.
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// The part it shows: the `PRODUCT_DEFINITION_SHAPE` of a representation it maps, else of
    /// its callouts, else the one part of its context; none where nothing says.
    pub shape: Option<u64>,
    /// Whether it collects every annotation of the part (§9.2) and is no view: it lists no
    /// camera, and a view's model or an association names it.
    pub global: bool,
    /// The callouts it shows, itself or with their plane, by entity id.
    pub callouts: Vec<u64>,
    /// The representations it shows, by the entity ids its `MAPPED_ITEM`s name: geometry in none
    /// of them is not shown (§9.4.2.1-2).
    pub representations: Vec<u64>,
    /// What looks different here from the rest of the file (§9.4.2.3).
    pub overrides: Vec<Override>,
}

/// A component or an item that a view hides or gives another look
/// (`CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Override {
    /// The styled item.
    pub entity: u64,
    /// What it is about: a representation or an item of one.
    pub item: u64,
    /// The way to it through the assembly: the mapped item, then the relationships between the
    /// representations down to the component.
    pub path: Vec<u64>,
    /// The same way as the `NEXT_ASSEMBLY_USAGE_OCCURRENCE`s it goes through, the outermost
    /// first; none where a relationship of it places no component.
    pub occurrences: Option<Vec<u64>>,
    /// Whether it is hidden: a null style, or an `INVISIBILITY` of it. If not, its look is
    /// another one.
    pub hidden: bool,
}

/// An entity that was not read, or not whole.
#[derive(Clone, Debug, PartialEq)]
pub struct Skipped {
    /// The entity.
    pub entity: u64,
    /// Why.
    pub why: Skip,
}

/// Why something of a view was not read.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Skip {
    /// The model's context has no units that read.
    Units(UnitsFault),
    /// The camera is of a kind that is not read: its entity type.
    Kind(String),
    /// The camera has no placement or view volume that reads.
    Camera,
    /// The camera's section does not read, or has more parts than [`MAX_SECTION_PARTS`]; the
    /// view is there without it.
    Section,
    /// It has more entries than the budget of the read has left ([`MAX_ENTRIES`]).
    TooMuch,
}

impl Views {
    /// The model `entity`.
    #[must_use]
    pub fn model(&self, entity: u64) -> Option<&Model> {
        self.models
            .binary_search_by_key(&entity, |m| m.entity)
            .ok()
            .and_then(|k| self.models.get(k))
    }

    /// A name for each view that no other view has (§9.4.2, "into content-led systems"): the
    /// view's own; where several share it, with the model's name after it; where that is still
    /// shared, with `_A`, `_B`, ... after that.
    #[must_use]
    pub fn unique_names(&self) -> Vec<String> {
        use std::collections::{BTreeMap, BTreeSet};
        let count = |names: &[String]| {
            let mut n: BTreeMap<String, usize> = BTreeMap::new();
            for name in names {
                *n.entry(name.clone()).or_default() += 1;
            }
            n
        };
        let mut names: Vec<String> = self.views.iter().map(|v| v.name.clone()).collect();
        let shared = count(&names);
        for (name, v) in names.iter_mut().zip(&self.views) {
            let model = self.model(v.model).map_or("", |m| m.name.as_str());
            if shared.get(name).is_some_and(|n| *n > 1) && !model.is_empty() {
                // A model's name is written once in the file and here for each of its views: of
                // one longer than any reader shows, the start; letters tell the rest apart.
                let model: String = model.chars().take(256).collect();
                *name = format!("{name} {model}");
            }
        }
        let shared = count(&names);
        let mut taken: BTreeSet<String> = shared
            .iter()
            .filter(|n| *n.1 == 1)
            .map(|n| n.0.clone())
            .collect();
        // Where the letters of each name go on, so a name shared by all costs one pass.
        let mut next: BTreeMap<String, usize> = BTreeMap::new();
        for name in &mut names {
            if shared.get(name).is_none_or(|n| *n < 2) {
                continue;
            }
            let k = next.entry(name.clone()).or_default();
            let own = loop {
                let own = format!("{name}_{}", letters(*k));
                *k += 1;
                if !taken.contains(&own) {
                    break own;
                }
            };
            taken.insert(own.clone());
            *name = own;
        }
        names
    }
}

/// `A` to `Z`, then `AA` and on.
fn letters(mut k: usize) -> String {
    let mut out = Vec::new();
    loop {
        out.push(char::from(b'A' + (k % 26) as u8));
        k /= 26;
        if k == 0 {
            break;
        }
        k -= 1;
    }
    out.iter().rev().collect()
}

impl View {
    /// Whether the view's section leaves `p`; a view without one leaves everything.
    #[must_use]
    pub fn keeps(&self, p: Point3) -> bool {
        self.section.as_ref().is_none_or(|s| s.keeps(p))
    }
}
