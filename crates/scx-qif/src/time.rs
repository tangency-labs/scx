// Written for solidcorex. Apache-2.0.
//! The date and time of XML Schema (`xs:dateTime`).

/// Whether `t` is `YYYY-MM-DDThh:mm:ss`, with an optional fraction and an optional `Z` or
/// `±hh:mm`. Years are four digits; the schema's longer and negative ones, and its `24:00:00`,
/// are not taken.
pub(crate) fn is_date_time(t: &str) -> bool {
    let b = t.as_bytes();
    let (Some(head), Some(tail)) = (b.get(..19), b.get(19..)) else {
        return false;
    };
    let shape = head.iter().enumerate().all(|(k, c)| match k {
        4 | 7 => *c == b'-',
        10 => *c == b'T',
        13 | 16 => *c == b':',
        _ => c.is_ascii_digit(),
    });
    if !shape {
        return false;
    }
    let year = number(head, 0, 4);
    let day = number(head, 8, 2);
    let last = match number(head, 5, 2) {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        2 if year.is_multiple_of(4) && (!year.is_multiple_of(100) || year.is_multiple_of(400)) => {
            29
        }
        2 => 28,
        _ => return false,
    };
    year > 0
        && (1..=last).contains(&day)
        && number(head, 11, 2) < 24
        && number(head, 14, 2) < 60
        && number(head, 17, 2) < 60
        && is_zone(fraction_off(tail))
}

/// The number of the `n` digits at `from`.
fn number(b: &[u8], from: usize, n: usize) -> u32 {
    b.iter()
        .skip(from)
        .take(n)
        .fold(0, |x, c| x * 10 + u32::from(c.wrapping_sub(b'0')))
}

/// `tail` without a leading fraction of a second.
fn fraction_off(tail: &[u8]) -> &[u8] {
    let Some((b'.', digits)) = tail.split_first() else {
        return tail;
    };
    let n = digits.iter().take_while(|c| c.is_ascii_digit()).count();
    if n == 0 {
        tail
    } else {
        digits.get(n..).unwrap_or_default()
    }
}

fn is_zone(z: &[u8]) -> bool {
    match z {
        [] | [b'Z'] => true,
        [b'+' | b'-', rest @ ..] => {
            rest.len() == 5
                && rest.iter().enumerate().all(|(k, c)| {
                    if k == 2 {
                        *c == b':'
                    } else {
                        c.is_ascii_digit()
                    }
                })
                && number(rest, 3, 2) < 60
                && number(rest, 0, 2) * 60 + number(rest, 3, 2) <= 14 * 60
        }
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::is_date_time;

    #[test]
    fn dates_and_times_of_the_schema_are_told_from_other_text() {
        for good in [
            "2026-12-24T20:54:44",
            "2026-12-24T20:54:44Z",
            "2026-12-24T20:54:44.125+01:00",
            "2024-02-29T00:00:00-14:00",
        ] {
            assert!(is_date_time(good), "{good}");
        }
        for bad in [
            "",
            "2026-12-24",
            "2026-12-24 20:54:44",
            "2026-02-29T00:00:00",
            "2026-13-01T00:00:00",
            "2026-00-01T00:00:00",
            "2026-04-31T00:00:00",
            "2026-12-24T24:00:00",
            "2026-12-24T20:60:00",
            "2026-12-24T20:54:44.",
            "2026-12-24T20:54:44z",
            "2026-12-24T20:54:44+14:01",
            "2026-12-24T20:54:44+1:00",
            "2026-12-24T20:54:4é",
            "0000-01-01T00:00:00",
        ] {
            assert!(!is_date_time(bad), "{bad}");
        }
    }
}
