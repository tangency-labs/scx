// Written for solidcorex. Apache-2.0.
//! How the readers of designations and names take the text they are given. What they do with its case
//! differs from family to family and stays with them.

use core::str::FromStr;

/// `text` without its white space: `M 8 x 1` as `M8x1`.
pub(crate) fn without_spaces(text: &str) -> String {
    text.chars().filter(|c| !c.is_whitespace()).collect()
}

/// The words of `text` with one space between them and none around them.
pub(crate) fn single_spaced(text: &str) -> String {
    text.split_whitespace().collect::<Vec<_>>().join(" ")
}

/// A whole number of ASCII digits alone. `str::parse` also takes a plus before them, which no designation
/// writes.
pub(crate) fn whole_number<T: FromStr>(s: &str) -> Option<T> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    s.parse().ok()
}

/// A whole number of one to three ASCII digits.
pub(crate) fn up_to_three_digits(s: &str) -> Option<u16> {
    if s.len() > 3 { None } else { whole_number(s) }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Any white space counts, a no-break space and a line end as well, inside the text and around it.
    #[test]
    fn white_space_is_dropped_or_made_one_space() {
        for (text, joined, spaced) in [
            ("", "", ""),
            (" \t\r\n", "", ""),
            ("M8", "M8", "M8"),
            ("  M 8\u{a0}x\t 1 \n", "M8x1", "M 8 x 1"),
            ("1  1/8-7\u{2003}UNC", "11/8-7UNC", "1 1/8-7 UNC"),
        ] {
            assert_eq!(without_spaces(text), joined, "{text:?}");
            assert_eq!(single_spaced(text), spaced, "{text:?}");
        }
    }

    #[test]
    fn a_whole_number_is_digits_alone_and_fits_its_type() {
        assert_eq!(whole_number("0"), Some(0_u8));
        assert_eq!(whole_number("0255"), Some(255_u8));
        assert_eq!(whole_number("4294967295"), Some(u32::MAX));
        assert_eq!(whole_number::<u8>("256"), None);
        assert_eq!(whole_number::<u32>("4294967296"), None);
        for text in ["", "+1", "-1", " 1", "1 ", "1.0", "1e3", "\u{0661}"] {
            assert_eq!(whole_number::<u32>(text), None, "{text:?}");
        }
    }

    #[test]
    fn a_small_number_is_one_to_three_ascii_digits() {
        for (text, n) in [("0", 0), ("7", 7), ("022", 22), ("999", 999)] {
            assert_eq!(up_to_three_digits(text), Some(n), "{text}");
        }
        for text in [
            "", "1000", "0001", "+1", "-1", "1.5", " 1", "1a", "\u{0661}",
        ] {
            assert_eq!(up_to_three_digits(text), None, "{text:?}");
        }
    }
}
