// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's STEP PMI
// adapter (`kernel-solidcore` `step_out/pmi.rs` and `step_in/pmi.rs`). Apache-2.0.
//! Datum targets: points, lines and limited areas that establish a datum.

use scx_num::frame::Frame;

/// The shape of a placed datum target (RP 4.1 §6.6.1, Table 10), sizes in mm.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TargetShape {
    /// A point of contact.
    Point,
    /// A line of contact, `length` along the placement's x axis.
    Line {
        /// Its length.
        length: f64,
    },
    /// A circular area, `diameter` across.
    Circle {
        /// Its diameter.
        diameter: f64,
    },
    /// The outline of a circle in the placement's x-y plane, `diameter` across.
    CircularCurve {
        /// Its diameter.
        diameter: f64,
    },
    /// A rectangular area, `length` along the placement's x axis and `width` along its y.
    Rectangle {
        /// Its length.
        length: f64,
        /// Its width.
        width: f64,
    },
}

impl TargetShape {
    /// The `description` of its `PLACED_DATUM_TARGET_FEATURE`.
    #[must_use]
    pub const fn word(self) -> &'static str {
        match self {
            Self::Point => "point",
            Self::Line { .. } => "line",
            Self::Circle { .. } => "circle",
            Self::CircularCurve { .. } => "circular curve",
            Self::Rectangle { .. } => "rectangle",
        }
    }

    /// The area the target is, mm²: a circle's or a rectangle's; none for a point, a line or
    /// a curve.
    #[must_use]
    pub fn area(self) -> Option<f64> {
        match self {
            Self::Circle { diameter } => Some(core::f64::consts::FRAC_PI_4 * diameter * diameter),
            Self::Rectangle { length, width } => Some(length * width),
            _ => None,
        }
    }

    /// The length the target is, mm: a line's, or a circular curve's circumference; none for
    /// the rest.
    #[must_use]
    pub fn length(self) -> Option<f64> {
        match self {
            Self::Line { length } => Some(length),
            Self::CircularCurve { diameter } => Some(core::f64::consts::PI * diameter),
            _ => None,
        }
    }
}

/// What a datum target is: a placed shape, or explicit geometry (RP 4.1 §6.6.1-2).
#[derive(Clone, Debug, PartialEq)]
pub enum TargetKind<I> {
    /// A point, line, circle, circular curve or rectangle placed by an `AXIS2_PLACEMENT_3D`
    /// named `orientation`, with its sizes.
    Placed {
        /// Which, and how big.
        shape: TargetShape,
        /// Where it is: the origin is its centre (a point, a circle, a rectangle), its
        /// start-to-end middle (a line), z the surface's normal pointing away from the
        /// material, x its length direction.
        at: Frame,
        /// The features it lies on (`FEATURE_FOR_DATUM_TARGET_RELATIONSHIP`); a file may name
        /// none.
        on: Vec<I>,
        /// The direction it may move in (`movable direction`, §6.6.4); none if fixed.
        movable: Option<[f64; 3]>,
    },
    /// An `area` target: the face or faces that are the area.
    Area(Vec<I>),
    /// A `curve` target: the curves that are the target.
    Curve(Vec<I>),
}

/// A datum target (RP 4.1 §6.6): a point, line or limited area of the part that takes part in
/// establishing a datum.
#[derive(Clone, Debug, PartialEq)]
pub struct Target<I> {
    /// The letters of the datum it helps establish, one of the part's datums or of those its
    /// targets alone establish ([`Pmi::on_targets`](super::Pmi::on_targets)).
    pub datum: String,
    /// Its number in the datum (`A1`'s `1`); not empty, each once per datum.
    pub id: String,
    /// What it is.
    pub kind: TargetKind<I>,
}
