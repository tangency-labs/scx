// Written for solidcorex (docs/research/100-step-pmi.md, slice 20). Apache-2.0.
//! How a dimension's numbers are shown: the digits of RP 4.1 §5.4 and the unit they count in.

use scx_p21::units::LengthUnit;

use super::losses::trimmed;

/// A unit a number is shown in, other than the millimetre and the radian the records hold.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(missing_docs)]
pub enum Unit {
    Micrometre,
    Centimetre,
    Metre,
    Inch,
    Foot,
    Degree,
}

impl Unit {
    /// Every unit.
    pub const ALL: [Self; 6] = [
        Self::Micrometre,
        Self::Centimetre,
        Self::Metre,
        Self::Inch,
        Self::Foot,
        Self::Degree,
    ];

    /// The length unit `file`; none for the millimetre.
    pub(crate) const fn of(file: LengthUnit) -> Option<Self> {
        match file {
            LengthUnit::Millimetre => None,
            LengthUnit::Centimetre => Some(Self::Centimetre),
            LengthUnit::Metre => Some(Self::Metre),
            LengthUnit::Inch => Some(Self::Inch),
            LengthUnit::Foot => Some(Self::Foot),
        }
    }

    /// How many millimetres, or radians, one of it is.
    #[must_use]
    pub const fn scale(self) -> f64 {
        match self {
            Self::Micrometre => 1e-3,
            Self::Centimetre => 10.0,
            Self::Metre => 1e3,
            Self::Inch => 25.4,
            Self::Foot => 304.8,
            Self::Degree => core::f64::consts::PI / 180.0,
        }
    }

    /// Its name, of more than one.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Micrometre => "micrometres",
            Self::Centimetre => "centimetres",
            Self::Metre => "metres",
            Self::Inch => "inches",
            Self::Foot => "feet",
            Self::Degree => "degrees",
        }
    }

    /// Whether it measures an angle.
    #[must_use]
    pub const fn is_angle(self) -> bool {
        matches!(self, Self::Degree)
    }

    /// `v`, millimetres or radians, in this unit. Where a number of 15 digits comes back as `v`
    /// it is that one, so what a file had as `0.425` is `0.425` again.
    #[must_use]
    pub fn from_model(self, v: f64) -> f64 {
        let exact = v / self.scale();
        [12, 14]
            .into_iter()
            .filter_map(|digits| format!("{exact:.digits$e}").parse::<f64>().ok())
            .find(|short| (short * self.scale()).to_bits() == v.to_bits())
            .unwrap_or(exact)
    }
}

/// The number format of a value (RP 4.1 §5.4, Table 9: `NR2 1.3`). The value itself is not
/// rounded.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Format {
    /// The digits before the decimal point; 0 shows `.562`.
    pub before: u8,
    /// The digits after it.
    pub after: u8,
    /// Whether the number is filled with zeros to these digits (`NR2 1.3`: `0.250`) or they are
    /// the most it has (`NR2..1.3`: `0.25`).
    pub padded: bool,
    /// Whether it is shown with its sign (`NR2S`).
    pub signed: bool,
    /// The unit it is shown in and the digits count in; none for the millimetre and the radian.
    pub unit: Option<Unit>,
}

impl Format {
    /// The format of `before` and `after` digits in millimetres or radians, filled with zeros and
    /// without a sign.
    #[must_use]
    pub const fn new(before: u8, after: u8) -> Self {
        Self {
            before,
            after,
            padded: true,
            signed: false,
            unit: None,
        }
    }

    /// Its `value_format_type_qualifier.format_type`.
    #[must_use]
    pub fn text(&self) -> String {
        let sign = if self.signed { "S" } else { "" };
        let gap = if self.padded { " " } else { ".." };
        format!("NR2{sign}{gap}{}.{}", self.before, self.after)
    }

    /// The format a `format_type` gives, its unit left open; none for one that is not of
    /// Table 9's forms, or that has more than 200 bytes, the blanks around it counted. Spaces are free, as ISO 13584-42 has `NR2 S..3.3`.
    #[must_use]
    pub fn of(text: &str) -> Option<Self> {
        let rest = trimmed(text)?.strip_prefix("NR2")?.trim_start();
        let (signed, rest) = rest
            .strip_prefix('S')
            .map_or((false, rest), |r| (true, r.trim_start()));
        let (padded, rest) = rest
            .strip_prefix("..")
            .map_or((true, rest), |r| (false, r.trim_start()));
        let (before, after) = rest.trim_end().split_once('.')?;
        let digits = |s: &str| {
            let plain = !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
            plain.then(|| s.parse().ok()).flatten()
        };
        Some(Self {
            before: digits(before)?,
            after: digits(after)?,
            padded,
            signed,
            unit: None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_forms_of_table_9_are_read_and_written() {
        for (text, padded, signed) in [
            ("NR2 1.3", true, false),
            ("NR2..1.3", false, false),
            ("NR2S 1.3", true, true),
            ("NR2S..1.3", false, true),
        ] {
            let f = Format::of(text).unwrap();
            assert_eq!((f.before, f.after), (1, 3));
            assert_eq!((f.padded, f.signed, f.unit), (padded, signed, None));
            assert_eq!(f.text(), text);
        }
        assert_eq!(
            Format::of("NR2 S..3.3").map(|f| f.text()).as_deref(),
            Some("NR2S..3.3")
        );
        for text in [
            "",
            "NR2",
            "NR2 3",
            "NR2 .3",
            "NR2 -1.3",
            "NR2 1.300",
            "NR2 1.3.3",
            "NR3 1.3",
            "X",
        ] {
            assert_eq!(Format::of(text), None, "{text}");
        }
    }

    #[test]
    fn a_number_goes_back_to_the_one_the_file_had() {
        for unit in Unit::ALL {
            for file in [0.425, 0.1, 10.0, 1.0 / 3.0, 90.0, 0.0312, -0.05] {
                let held = file * unit.scale();
                let back = unit.from_model(held);
                assert!((back - file).abs() <= 4.0 * f64::EPSILON * file.abs());
            }
        }
        assert_eq!(Unit::Inch.from_model(0.425 * 25.4), 0.425);
        assert_eq!(Unit::Degree.from_model(Unit::Degree.scale() * 350.0), 350.0);
    }
}
