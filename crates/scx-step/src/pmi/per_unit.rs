// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! A geometric tolerance that holds for each unit of its feature (CAx-IF recommended practice 4.1
//! §6.9.6).

/// The unit a tolerance's value holds for, sizes in mm, positive.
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
        }
    }

    /// Its size, and a rectangle's second one.
    #[must_use]
    pub const fn sizes(self) -> (f64, Option<f64>) {
        match self {
            Self::Length(a) | Self::Square(a) | Self::Circle(a) => (a, None),
            Self::Rectangle(a, b) => (a, Some(b)),
        }
    }

    /// The unit of `area` (an `area_unit_type`, none for a length) and its sizes; none where
    /// they do not make one.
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
}
