// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! General tolerances: what a drawing's title block says of every dimension without a tolerance
//! of its own (ISO 2768, ISO 22081, a table of ± by decimal places).

/// The general tolerances of a part's dimensions.
///
/// General geometric tolerances, on every face without one of its own, are
/// [`Pmi::overall`](super::part::Pmi::overall).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct General {
    /// The document that gives the values, such as `ISO 2768-1`; may be empty.
    pub standard: String,
    /// The tolerance class that applies, such as `m` or `ISO 2768-mK`; may be empty.
    pub class: String,
    /// The values, in the file's order; none where the standard alone has them.
    pub cells: Vec<Cell>,
}

/// One value of a table of general tolerances.
#[derive(Clone, Debug, PartialEq)]
pub struct Cell {
    /// The tolerance class it is of; may be empty.
    pub class: String,
    /// The dimensions it is for.
    pub of: Applies,
    /// The deviations they get. None only with [`Applies::Decimals`]: every value is given to
    /// that many decimal places, and the cell says nothing of its tolerance. The practice has a
    /// cell of decimal places and AP242's schema has not, so a writer lists it
    /// ([`Omitted::Rule`](crate::write::Omitted::Rule)).
    pub limits: Option<Allowed>,
    /// What else it says; may be empty.
    pub text: String,
}

/// The dimensions a general tolerance is for.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Applies {
    /// Those of a nominal size in a range, in millimetres. Which end is in it is the standard's.
    Sizes {
        /// The lower end.
        from: f64,
        /// The upper end.
        to: f64,
    },
    /// Those written with so many decimal places.
    Decimals(u8),
    /// Those written with so many significant digits.
    Digits(u8),
}

/// The deviations a general tolerance allows, the upper above the lower.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Allowed {
    /// Of a length, in millimetres.
    Length {
        /// The lower deviation.
        lower: f64,
        /// The upper deviation.
        upper: f64,
    },
    /// Of an angle, in radians.
    Angle {
        /// The lower deviation.
        lower: f64,
        /// The upper deviation.
        upper: f64,
    },
}

impl Cell {
    /// Whether its values are in order: a range that goes up from zero or more, deviations of
    /// which the lower is less, or none for decimal places alone.
    pub(crate) fn in_order(&self) -> bool {
        let up = |lower: f64, upper: f64| lower.is_finite() && upper.is_finite() && lower < upper;
        let of = match self.of {
            Applies::Sizes { from, to } => 0.0 <= from && up(from, to),
            Applies::Decimals(_) | Applies::Digits(_) => true,
        };
        of && match self.limits {
            None => matches!(self.of, Applies::Decimals(_)),
            Some(Allowed::Length { lower, upper } | Allowed::Angle { lower, upper }) => {
                up(lower, upper)
            }
        }
    }
}

impl General {
    /// The general tolerance named alone: the class `class` of `standard`.
    #[must_use]
    pub fn new(standard: &str, class: &str) -> Self {
        Self {
            standard: standard.to_owned(),
            class: class.to_owned(),
            cells: Vec::new(),
        }
    }

    /// Whether it says nothing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.standard.is_empty() && self.class.is_empty() && self.cells.is_empty()
    }

    /// The decimal places every value is given to (CAx-IF recommended practice 4.1 §4.1), if it
    /// says so.
    #[must_use]
    pub fn decimals(&self) -> Option<u8> {
        self.cells.iter().find_map(|c| match (c.of, c.limits) {
            (Applies::Decimals(n), None) => Some(n),
            _ => None,
        })
    }
}
