// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The drawn PMI of a part, to be written ([`WriteOptions::drawn`](super::WriteOptions::drawn)):
//! its annotation planes, callouts and saved views. [`crate::callouts`] and [`crate::views`]
//! read them back.
//!
//! The entities are those the readers' notes name (RP 4.1 §7-9), in the part's coordinates:
//! - lines are polylines, circles, trimmed circles and composite curves; a drawing with triangles
//!   is tessellated as a whole, its lines too (§8.2);
//! - every callout is on an annotation plane and in the part's global draughting model; a view is
//!   a draughting model of its own with one camera, the callouts it shows and the part's shape,
//!   its bodies, meshes and components;
//! - a callout is linked to the PMI records of [`Part::pmi`](super::Part::pmi) it shows, to the
//!   items it is about, or to the whole part.
//!
//! What came with a later edition of AP242 asks for it
//! ([`EditionChoice`](super::EditionChoice)): a placeholder for the third, a default view for the
//! second. The `MODEL_GEOMETRIC_VIEW` that names a view, also of the second, asks for none: a file
//! of the first has the name on the camera.
//!
//! Every piece is checked before the first instance is written. One that does not write is left
//! out with its cause and with what would mean something else without it, or refuses the file, as
//! [`OnUnwritable`](super::OnUnwritable) says:
//! - the callouts on a plane left out go with it;
//! - a placeholder goes alone where the callout is drawn as well, and so does the mark of a
//!   default view; the callout and the view stay;
//! - a placeholder for a PMI record that is left out goes too: nothing says what to draw there;
//! - a callout that is drawn stays when a record it shows is left out, and only the link goes
//!   ([`Omitted::DrawnLink`](super::Omitted::DrawnLink)): what it shows is still what was drawn;
//! - views and relations go on without the callouts left out.

use std::collections::BTreeSet;

use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_p21::protocol::Ap242Edition;

use crate::callouts::{Drawing, Extent, Role, Symbol};
use crate::pmi::{On, Record};
use crate::views::{Camera, Section};

mod check;
mod held;
mod out;

pub use check::DrawnCause;
pub(super) use held::Held;
pub(super) use out::{Context, RecordOut, write};

/// The drawn PMI of one part.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Drawn {
    /// The index of the part in the list of parts.
    pub part: usize,
    /// Its annotation planes.
    pub planes: Vec<Plane>,
    /// Its callouts.
    pub callouts: Vec<Callout>,
    /// Its saved views.
    pub views: Vec<View>,
}

/// An annotation plane.
#[derive(Clone, Debug, PartialEq)]
pub struct Plane {
    /// Its name.
    pub name: String,
    /// Where it is: x the reading direction, y up, z to the reader.
    pub at: Frame,
    /// Its size from the frame's origin along x and y, mm; none for a plane without end.
    pub size: Option<[f64; 2]>,
}

/// A callout: one annotation.
#[derive(Clone, Debug, PartialEq)]
pub struct Callout {
    /// Its name, as its author sees it.
    pub name: String,
    /// The plane it is on, as a place in [`Drawn::planes`]; it lies parallel to it.
    pub plane: usize,
    /// What it is drawn with, the main content first. [`Drawing::entity`] is not looked at.
    pub drawings: Vec<Drawing>,
    /// Where a receiving system draws it itself.
    pub placeholder: Option<Placeholder>,
    /// What it is about.
    pub about: Vec<About>,
    /// The callouts related to it, as places in [`Drawn::callouts`]; one direction is enough.
    pub related: Vec<usize>,
}

/// What a callout is about.
#[derive(Clone, Debug, PartialEq)]
pub enum About {
    /// A record of the part's semantic PMI. A callout with a placeholder for a record is linked
    /// through it to the first of them.
    Record(Record),
    /// Faces, edges and vertices of the part.
    Items(Vec<On>),
    /// The whole part.
    Part,
}

/// A placeholder for an annotation (AP242 edition 3).
#[derive(Clone, Debug, PartialEq)]
pub struct Placeholder {
    /// The kind of PMI it is for, one of RP 4.1 Table 18's names.
    pub presents: String,
    /// What it is a place for: [`Role::Gps`] needs an [`About::Record`].
    pub role: Role,
    /// Its place: the origin at the left end, half way up; x the reading direction, y up.
    pub at: Frame,
    /// The box its text fits in.
    pub extent: Option<Extent>,
    /// The distance from a line of its text to the next, mm.
    pub line_spacing: f64,
    /// Its leader lines.
    pub leaders: Vec<Leader>,
}

/// A leader line of a placeholder.
#[derive(Clone, Debug, PartialEq)]
pub struct Leader {
    /// Where it runs.
    pub to: LeaderTo,
    /// Its points in order, two or more, each with the symbol drawn at it.
    pub points: Vec<(Point3, Symbol)>,
}

/// Where a leader line runs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LeaderTo {
    /// From the annotation to this face of the part.
    Face(On),
    /// From the annotation to another one.
    Annotation,
    /// From free space to this face, beside the line at this place in
    /// [`Placeholder::leaders`], which runs to a face and comes before it.
    Beside(usize, On),
}

/// A saved view.
#[derive(Clone, Debug, PartialEq)]
pub struct View {
    /// Its name: not empty, and no other view's of the file.
    pub name: String,
    /// Whether it is the one to open the part with (AP242 edition 2); one view of a part may be.
    pub default: bool,
    /// The callouts it shows, as places in [`Drawn::callouts`].
    pub callouts: Vec<usize>,
    /// From where: a camera set up as the practice says
    /// ([`Setup::Practice`](crate::views::Setup)), its projection point at its origin.
    pub at: Camera,
    /// What it leaves of the part, if something is cut away.
    pub section: Option<Section>,
}

/// A piece of the drawn PMI of a part, by its place in its list.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Piece {
    /// A plane.
    Plane(usize),
    /// A callout.
    Callout(usize),
    /// A view.
    View(usize),
    /// The placeholder of the callout at this place.
    Placeholder(usize),
    /// That the view at this place is the default one.
    DefaultView(usize),
}

impl Piece {
    /// Whether `other` goes where this piece does.
    pub(super) fn takes(self, other: Self) -> bool {
        self == other
            || matches!(
                (self, other),
                (Self::Callout(a), Self::Placeholder(b)) | (Self::View(a), Self::DefaultView(b))
                    if a == b
            )
    }
}

/// The edition a placeholder needs.
const PLACEHOLDERS: Ap242Edition = Ap242Edition::Third;
/// The edition a `MODEL_GEOMETRIC_VIEW` needs.
const NAMED_VIEWS: Ap242Edition = Ap242Edition::Second;

/// A name for the global draughting model of the part `part` that no model of the file has and
/// no view of `all` wants: none for the first, as files have it, then the part's, numbered
/// where it is taken. It is added to `models`.
pub(super) fn global_name(part: &str, all: &[Drawn], models: &mut BTreeSet<String>) -> String {
    let wanted = |name: &str| all.iter().flat_map(|d| &d.views).any(|v| v.name == name);
    let mut name = String::new();
    let mut k = 0_usize;
    while models.contains(&name) || wanted(&name) {
        k += 1;
        name = if k == 1 {
            part.to_owned()
        } else {
            format!("{part} ({k})")
        };
    }
    models.insert(name.clone());
    name
}
