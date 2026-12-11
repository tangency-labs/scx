// Written for solidcorex. Apache-2.0.
//! IGES free-format text: reals, Hollerith strings and the line wrap of the global and parameter
//! sections.

/// A real in IGES free format, always with a decimal point (`1.0`, `2.5E-3`); a value that is not
/// finite is written as zero (the writer refuses those before they get here).
pub(crate) fn real(x: f64) -> String {
    let x = if x.is_finite() { x } else { 0.0 };
    let s = format!("{x:?}").replace('e', "E");
    if s.contains('.') {
        s
    } else if let Some((m, e)) = s.split_once('E') {
        format!("{m}.0E{e}")
    } else {
        format!("{s}.")
    }
}

/// A Hollerith string (`nH...`), any character outside printable ASCII as `_`. An empty string
/// is written as a null field, which IGES reads as the field's default (author and organization:
/// none): a Hollerith count is at least one, so `0H` is not a valid string.
pub(crate) fn holl(s: &str) -> String {
    if s.is_empty() {
        return String::new();
    }
    let clean: String = s
        .chars()
        .map(|c| {
            if c.is_ascii() && !c.is_ascii_control() {
                c
            } else {
                '_'
            }
        })
        .collect();
    format!("{}H{clean}", clean.len())
}

/// Fields joined by `delim` and ended by `end`, broken between fields into lines of at most
/// `width` columns (a longer field is split, as strings may be).
pub(crate) fn wrap(fields: &[String], delim: char, end: char, width: usize) -> Vec<String> {
    let mut lines = Vec::new();
    let mut cur = String::new();
    for (i, f) in fields.iter().enumerate() {
        let sep = if i + 1 == fields.len() { end } else { delim };
        let item = format!("{f}{sep}");
        if cur.len() + item.len() > width && !cur.is_empty() {
            lines.push(std::mem::take(&mut cur));
        }
        if item.len() > width {
            let chars: Vec<char> = item.chars().collect();
            for c in chars.chunks(width) {
                let piece: String = c.iter().collect();
                if piece.len() == width {
                    lines.push(piece);
                } else {
                    cur = piece;
                }
            }
            continue;
        }
        cur.push_str(&item);
    }
    if !cur.is_empty() {
        lines.push(cur);
    }
    lines
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;

    #[test]
    fn reals_always_carry_a_point() {
        assert_eq!(real(1.0), "1.0");
        assert_eq!(real(1e20), "1.0E20");
        assert_eq!(real(-2.5e-7), "-2.5E-7");
        assert_eq!(real(f64::NAN), "0.0");
    }

    #[test]
    fn hollerith_counts_its_characters() {
        assert_eq!(holl("MM"), "2HMM");
        assert_eq!(holl("a\u{e9}"), "2Ha_");
        assert_eq!(holl(""), "");
    }

    #[test]
    fn wrap_breaks_between_fields() {
        let f: Vec<String> = ["aaaa", "bbbb", "cc"]
            .iter()
            .map(|s| (*s).to_owned())
            .collect();
        assert_eq!(wrap(&f, ',', ';', 10), vec!["aaaa,bbbb,", "cc;"]);
        let long = vec!["x".repeat(12)];
        assert_eq!(wrap(&long, ',', ';', 5), vec!["xxxxx", "xxxxx", "xx;"]);
    }
}
