// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! A geometric tolerance that holds for each unit of its feature (CAx-IF recommended practice 4.1
//! §6.9.6).

use super::{ZoneDirection, ZoneWithDatum};

/// The unit a tolerance's value holds for. Sizes are positive, in mm or radians.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PerUnit {
    /// Each length (`0.2/15`).
    Length(f64),
    /// Each square, by its side (`0.2/□25`).
    Square(f64),
    /// Each circle, by its diameter (`0.2/⌀25`).
    Circle(f64),
    /// Each rectangle (`0.2/50X25`).
    Rectangle(f64, f64),
    /// Each cylindrical area, by a length and a plane angle.
    Cylindrical {
        /// The length in mm.
        length_mm: f64,
        /// The angle in radians.
        angle_rad: f64,
    },
    /// Each spherical area, in the orientation of the tolerance's zone.
    Spherical {
        /// The first plane angle in radians.
        first_rad: f64,
        /// The second plane angle in radians.
        second_rad: f64,
    },
}

/// The two alternatives of `length_or_plane_angle_measure_with_unit_select`.
#[derive(Clone, Copy)]
pub(crate) enum UnitSize {
    Length(f64),
    Angle(f64),
}

impl PerUnit {
    /// The word of its `area_unit_type`; none for a length.
    #[must_use]
    pub const fn area(self) -> Option<&'static str> {
        match self {
            Self::Length(_) => None,
            Self::Square(_) => Some("SQUARE"),
            Self::Circle(_) => Some("CIRCULAR"),
            Self::Rectangle(..) => Some("RECTANGULAR"),
            Self::Cylindrical { .. } => Some("CYLINDRICAL"),
            Self::Spherical { .. } => Some("SPHERICAL"),
        }
    }

    /// The sizes in attribute order, each in mm or radians as named by the variant.
    #[must_use]
    pub const fn sizes(self) -> (f64, Option<f64>) {
        match self {
            Self::Length(a) | Self::Square(a) | Self::Circle(a) => (a, None),
            Self::Rectangle(a, b) => (a, Some(b)),
            Self::Cylindrical {
                length_mm,
                angle_rad,
            } => (length_mm, Some(angle_rad)),
            Self::Spherical {
                first_rad,
                second_rad,
            } => (first_rad, Some(second_rad)),
        }
    }

    /// The unit of `area` (an `area_unit_type`, none for a length) given only lengths in mm.
    /// For an area with angles, use the cylindrical or spherical variant directly.
    #[must_use]
    pub fn of(area: Option<&str>, size: f64, second: Option<f64>) -> Option<Self> {
        match (area, second) {
            (None, None) => Some(Self::Length(size)),
            (Some("SQUARE"), None) => Some(Self::Square(size)),
            (Some("CIRCULAR"), None) => Some(Self::Circle(size)),
            (Some("RECTANGULAR"), Some(second)) => Some(Self::Rectangle(size, second)),
            _ => None,
        }
    }

    /// The measure types are part of the area definition (WR1–WR4).
    pub(super) fn from_area(area: &str, first: UnitSize, second: Option<UnitSize>) -> Option<Self> {
        use UnitSize::{Angle, Length};
        match (area, first, second) {
            ("CYLINDRICAL", Length(length_mm), Some(Angle(angle_rad))) => Some(Self::Cylindrical {
                length_mm,
                angle_rad,
            }),
            ("SPHERICAL", Angle(first_rad), Some(Angle(second_rad))) => Some(Self::Spherical {
                first_rad,
                second_rad,
            }),
            (_, Length(a), Some(Length(b))) => Self::of(Some(area), a, Some(b)),
            (_, Length(a), None) => Self::of(Some(area), a, None),
            _ => None,
        }
    }

    /// The two measures to emit, in the units of the writer.
    pub(crate) fn measures(self) -> (UnitSize, Option<UnitSize>) {
        use UnitSize::{Angle, Length};
        let (a, b) = self.sizes();
        match self {
            Self::Cylindrical { .. } => (Length(a), b.map(Angle)),
            Self::Spherical { .. } => (Angle(a), b.map(Angle)),
            _ => (Length(a), b.map(Length)),
        }
    }

    /// WR5 requires an oriented zone on this very tolerance. A directed zone is distinct.
    pub(super) fn fits_zone(self, zone: Option<&ZoneWithDatum>) -> bool {
        use ZoneDirection::{OrientedAngular, OrientedParallel, OrientedPerpendicular};
        !matches!(self, Self::Spherical { .. })
            || matches!(
                zone.map(|z| z.direction),
                Some(OrientedParallel | OrientedPerpendicular | OrientedAngular(_))
            )
    }
}
