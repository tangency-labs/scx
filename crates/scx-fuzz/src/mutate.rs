// Written for solidcorex. Apache-2.0.
//! Changing an exchange file: whole records, single tokens and raw bytes.

use std::ops::Range;

/// The longest input a target is given, in bytes.
pub const MAX_INPUT: usize = 64 * 1024;

/// A repeatable stream of numbers (the `SplitMix64` step).
pub struct Rng(u64);

impl Rng {
    /// The stream of `seed`.
    #[must_use]
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    /// The next number.
    pub fn draw(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let z = (self.0 ^ (self.0 >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        let z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// A number under `n`; 0 where `n` is 0.
    pub fn below(&mut self, n: usize) -> usize {
        usize::try_from(self.draw() % (n.max(1) as u64)).unwrap_or(0)
    }

    /// One of `v`.
    pub fn pick<'a, T>(&mut self, v: &'a [T]) -> Option<&'a T> {
        v.get(self.below(v.len()))
    }
}

/// What a token is, as far as the changes tell them apart.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// An integer or a real.
    Number,
    /// `#12`.
    Reference,
    /// An entity or type name.
    Word,
    /// `.T.`.
    Enumeration,
    /// A quoted string or binary.
    Text,
    /// Any other single byte that is not white space.
    Mark,
}

/// The tokens of `s`, in order. Any bytes have some: this is no reader.
#[must_use]
pub fn tokens(s: &[u8]) -> Vec<(Kind, Range<usize>)> {
    let mut out = Vec::new();
    let mut i = 0;
    while let Some(&c) = s.get(i) {
        let run = |from: usize, keep: fn(u8) -> bool| {
            let rest = s.get(from..).unwrap_or(&[]);
            from + rest.iter().take_while(|b| keep(**b)).count()
        };
        let closed = |q: u8| {
            let rest = s.get(i + 1..).unwrap_or(&[]);
            rest.iter().position(|b| *b == q).map(|n| i + n + 2)
        };
        let (kind, end) = match c {
            b'#' => (Kind::Reference, run(i + 1, |b| b.is_ascii_digit())),
            b'0'..=b'9' | b'-' | b'+' => (
                Kind::Number,
                run(i + 1, |b| {
                    b.is_ascii_digit() || matches!(b, b'.' | b'E' | b'-' | b'+')
                }),
            ),
            b'A'..=b'Z' | b'a'..=b'z' | b'_' | b'!' => (
                Kind::Word,
                run(i + 1, |b| b.is_ascii_alphanumeric() || b == b'_'),
            ),
            b'.' => match closed(b'.').filter(|e| e - i < 40) {
                Some(e) => (Kind::Enumeration, e),
                None => (Kind::Mark, i + 1),
            },
            b'\'' | b'"' => closed(c).map_or((Kind::Mark, i + 1), |e| (Kind::Text, e)),
            _ => (Kind::Mark, i + 1),
        };
        if !c.is_ascii_whitespace() {
            out.push((kind, i..end));
        }
        i = end;
    }
    out
}

/// The records of `s`: each up to and with its `;`, a `;` in a string too.
#[must_use]
pub fn records(s: &[u8]) -> Vec<Range<usize>> {
    let mut from = 0;
    let mut out = Vec::new();
    for (i, _) in s.iter().enumerate().filter(|(_, b)| **b == b';') {
        out.push(from..i + 1);
        from = i + 1;
    }
    if from < s.len() {
        out.push(from..s.len());
    }
    out
}

/// Which changes an input is given.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Changes {
    /// Every kind, those that break the grammar too: for the parser.
    All,
    /// Values, names and whole instances: most results still parse, so what reads the exchange
    /// sees them.
    Values,
}

/// Numbers at the edges of what a reader may take a number for.
const NUMBERS: &[&str] = &[
    "0",
    "0.",
    "-0.",
    "1",
    "-1",
    "1.",
    "2",
    "3",
    "1.E-7",
    "1.E-300",
    "4.9E-324",
    "1.E10",
    "1.E308",
    "-1.E308",
    "1.E400",
    "6.283185307179586",
    "3.141592653589793",
    "0.9999999999999999",
    "1000000",
    "2147483647",
    "2147483648",
    "4294967296",
    "9223372036854775807",
    "-9223372036854775808",
    "18446744073709551615",
    "99999999999999999999999999",
];

/// Parameters of every other kind.
const VALUES: &[&str] = &[
    "$",
    "*",
    "()",
    "''",
    "\"0\"",
    ".T.",
    ".F.",
    ".U.",
    ".UNSPECIFIED.",
];

/// What the grammar is made of.
const MARKS: &[&str] = &[
    "(",
    ")",
    ",",
    "'",
    "'\\X2\\D83D\\X0\\'",
    ";",
    "/*",
    "ENDSEC;",
];

/// `s` with `at` replaced by `with`.
fn put(s: &mut Vec<u8>, at: Range<usize>, with: &[u8]) {
    let end = at.end.min(s.len());
    s.splice(at.start.min(end)..end, with.iter().copied());
}

/// The bytes of a place in `s`.
fn part(s: &[u8], at: &Range<usize>) -> Vec<u8> {
    s.get(at.clone()).unwrap_or(&[]).to_vec()
}

/// A random token of `s` of one of `kinds` (of any, where `kinds` is empty).
fn token(rng: &mut Rng, s: &[u8], kinds: &[Kind]) -> Option<Range<usize>> {
    let of: Vec<_> = tokens(s)
        .into_iter()
        .filter(|(k, _)| kinds.is_empty() || kinds.contains(k))
        .collect();
    rng.pick(&of).map(|(_, at)| at.clone())
}

/// A random parenthesised list of `s`, brackets and all.
fn list(rng: &mut Rng, s: &[u8]) -> Option<Range<usize>> {
    let marks = tokens(s);
    let open: Vec<usize> = (0..marks.len())
        .filter(|&i| {
            marks
                .get(i)
                .is_some_and(|(_, r)| s.get(r.start) == Some(&b'('))
        })
        .collect();
    let from = *rng.pick(&open)?;
    let mut depth = 0usize;
    for (_, r) in marks.get(from..)? {
        match s.get(r.start) {
            Some(b'(') => depth += 1,
            Some(b')') => depth = depth.saturating_sub(1),
            _ => {}
        }
        if depth == 0 {
            return Some(marks.get(from)?.1.start..r.end);
        }
    }
    None
}

/// One change of `s`, with `other` to take pieces from.
fn change(rng: &mut Rng, s: &mut Vec<u8>, other: &[u8], changes: Changes) -> Option<()> {
    const REPEATS: &[usize] = &[1, 2, 10, 63, 64, 65, 1000, 20_000];
    const PARAMETERS: &[Kind] = &[Kind::Number, Kind::Reference, Kind::Enumeration, Kind::Text];
    let (kinds, any): (usize, &[Kind]) = match changes {
        Changes::All => (17, &[]),
        Changes::Values => (12, PARAMETERS),
    };
    // The places to cut: every record, or the instances alone.
    let cuts = |s: &[u8]| {
        let mut v = records(s);
        if changes == Changes::Values {
            v.retain(|r| {
                s.get(r.clone())
                    .is_some_and(|t| t.trim_ascii_start().starts_with(b"#"))
            });
        }
        v
    };
    match rng.below(kinds) {
        0 | 1 => {
            let at = token(rng, s, &[Kind::Number])?;
            put(s, at, rng.pick(NUMBERS)?.as_bytes());
        }
        // Another number near this one: one digit, or the sign.
        2 => {
            let at = token(rng, s, &[Kind::Number])?;
            let i = at.start + rng.below(at.len());
            match s.get(i)? {
                b'-' => put(s, i..i + 1, b""),
                b'0'..=b'9' => {
                    let digit = b'0' + u8::try_from(rng.below(10)).unwrap_or(0);
                    put(s, i..i + 1, &[digit]);
                }
                _ => put(s, at.start..at.start, b"-"),
            }
        }
        3 | 4 => {
            let at = token(rng, s, &[Kind::Reference])?;
            let to = token(rng, s, &[Kind::Reference])?;
            let to = part(s, &to);
            put(s, at, if rng.below(20) == 0 { b"#0" } else { &to });
        }
        5 => {
            let at = token(rng, s, &[Kind::Word])?;
            let from = if rng.below(2) == 0 { other } else { &*s };
            let to = token(rng, from, &[Kind::Word])?;
            let to = part(from, &to);
            put(s, at, &to);
        }
        6 => {
            let at = token(rng, s, any)?;
            let to = token(rng, other, any)?;
            put(s, at, &part(other, &to));
        }
        7 => {
            let at = token(rng, s, any)?;
            put(s, at, rng.pick(VALUES)?.as_bytes());
        }
        8 => {
            let at = rng.pick(&cuts(s))?.clone();
            put(s, at, b"");
        }
        9 => {
            let at = rng.pick(&cuts(s))?.clone();
            let to = rng.pick(&cuts(s))?.end;
            let copy = part(s, &at);
            put(s, to..to, &copy);
        }
        10 => {
            let of = cuts(other);
            let first = rng.below(of.len());
            let last = (first + rng.below(20)).min(of.len().saturating_sub(1));
            let to = rng.pick(&cuts(s))?.end;
            let copy = part(other, &(of.get(first)?.start..of.get(last)?.end));
            put(s, to..to, &copy);
        }
        // A list emptied, or repeated beside itself.
        11 => {
            let at = list(rng, s)?;
            let mut with = b"()".to_vec();
            if rng.below(3) != 0 {
                let copy = part(s, &at);
                with.clone_from(&copy);
                for _ in 0..*rng.pick(REPEATS)? {
                    if with.len() + s.len() > MAX_INPUT {
                        break;
                    }
                    with.push(b',');
                    with.extend_from_slice(&copy);
                }
            }
            put(s, at, &with);
        }
        // A token in many brackets.
        12 => {
            let at = token(rng, s, &[])?;
            let deep = *rng.pick(REPEATS)?;
            let mut with = vec![b'('; deep];
            with.extend(part(s, &at));
            with.extend(vec![b')'; deep]);
            put(s, at, &with);
        }
        13 => {
            let i = rng.below(s.len());
            let bit = 1 << rng.below(8);
            *s.get_mut(i)? ^= bit;
        }
        14 => {
            let i = rng.below(s.len());
            let most = 1 << rng.below(8);
            let n = rng.below(most);
            if rng.below(2) == 0 {
                put(s, i..i + n, b"");
            } else {
                let copy = part(s, &(i..(i + n).min(s.len())));
                put(s, i..i, &copy);
            }
        }
        15 => {
            let at = token(rng, s, &[])?;
            put(s, at, rng.pick(MARKS)?.as_bytes());
        }
        _ => {
            if rng.below(4) == 0 {
                s.truncate(rng.below(s.len()));
            }
        }
    }
    Some(())
}

/// `base` with a few changes, at most [`MAX_INPUT`] bytes long.
#[must_use]
pub fn mutate(rng: &mut Rng, base: &str, other: &str, changes: Changes) -> String {
    let mut s = base.as_bytes().to_vec();
    for _ in 0..1usize << rng.below(4) {
        let _ = change(rng, &mut s, other.as_bytes(), changes);
        s.truncate(MAX_INPUT);
    }
    let mut text = String::from_utf8_lossy(&s).into_owned();
    let end = text.floor_char_boundary(MAX_INPUT);
    text.truncate(end);
    text
}
