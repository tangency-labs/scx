// Written for solidcorex. Apache-2.0.
//! The group tokenizer: [`Tokens`] over the bytes of an ASCII or binary DXF file.

use scx_num::budget::{Budget, Stop};

use crate::error::{DxfCause, DxfError, Malformed, Unsupported};

/// The first bytes of a binary DXF file (the reference's "sentinel").
const SENTINEL: &[u8] = b"AutoCAD Binary DXF\r\n\x1a\0";

/// Groups between two looks at the stop flag.
const STOP_EVERY: u64 = 1024;

/// The bytes a charge of one unit covers.
const BYTES_PER_UNIT: usize = 64;

/// The two forms of a DXF file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Format {
    /// Two lines per group: the code, then the value.
    Ascii,
    /// A code and a typed value in bytes. `wide` is the 2-byte code of R13 and later; the
    /// R12 form has a 1-byte code, with 255 followed by a 2-byte code.
    Binary {
        /// Whether group codes are 2 bytes.
        wide: bool,
    },
}

/// A group's value, as its group code types it.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Value<'a> {
    /// Text, borrowed from the input: raw bytes (the file's code page, or UTF-8 from R2007),
    /// an ASCII line without its line end. A binary chunk (310 to 319, 1004) is its hexadecimal
    /// digits in an ASCII file and the bytes themselves in a binary one.
    Text(&'a [u8]),
    /// An integer of 16, 32 or 64 bits, or a flag.
    Int(i64),
    /// A finite real.
    Real(f64),
}

/// One group: a code and its value.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Group<'a> {
    /// The group code.
    pub code: i32,
    /// The value.
    pub value: Value<'a>,
}

/// How a group code types its value.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ValueKind {
    /// Text.
    Text,
    /// A real (a binary double).
    Real,
    /// A 16-bit integer.
    Int16,
    /// A 32-bit integer.
    Int32,
    /// A 64-bit integer.
    Int64,
    /// A one-byte flag.
    Flag,
}

/// The type the reference gives group code `code`, or `None` for a code it does not define.
#[must_use]
pub const fn value_kind(code: i32) -> Option<ValueKind> {
    use ValueKind::{Flag, Int16, Int32, Int64, Real, Text};
    Some(match code {
        0..=9
        | 100..=102
        | 105
        | 300..=369
        | 390..=399
        | 410..=419
        | 430..=439
        | 470..=481
        | 999
        | 1000..=1009 => Text,
        10..=59 | 110..=149 | 210..=239 | 460..=469 | 1010..=1059 => Real,
        60..=79 | 170..=179 | 270..=289 | 370..=389 | 400..=409 | 1060..=1070 => Int16,
        90..=99 | 420..=429 | 440..=459 | 1071 => Int32,
        160..=169 => Int64,
        290..=299 => Flag,
        _ => return None,
    })
}

/// A DXF file read group by group.
#[derive(Clone, Debug)]
pub struct Tokens<'a> {
    rest: &'a [u8],
    format: Format,
    /// The line (ASCII) or place (binary) of the next group.
    line: u64,
    groups: u64,
}

impl<'a> Tokens<'a> {
    /// Starts reading `bytes`: binary when they begin with the binary sentinel, ASCII
    /// otherwise (after a UTF-8 byte order mark if there is one).
    ///
    /// # Errors
    ///
    /// [`Unsupported::Dwg`] for the bytes of a DWG file (`AC10..`).
    pub fn new(bytes: &'a [u8]) -> Result<Self, DxfError> {
        if let Some(rest) = bytes.strip_prefix(SENTINEL) {
            // The form is not announced: the first group's first two bytes read as one wide
            // code name a defined code (a file starts `0 SECTION`, or a comment, 999), or
            // they do not and the codes are narrow. A narrow file whose first group has a
            // defined code in its first two bytes (code 2 and an empty text) is read wide.
            let wide = match rest.split_first_chunk::<2>() {
                Some((&[a, b], _)) => value_kind(i32::from(u16::from_le_bytes([a, b]))).is_some(),
                None => true,
            };
            return Ok(Self {
                rest,
                format: Format::Binary { wide },
                line: 1,
                groups: 0,
            });
        }
        let text = bytes.strip_prefix(b"\xEF\xBB\xBF").unwrap_or(bytes);
        if text.starts_with(b"AC10") {
            return Err(DxfError::at(1, DxfCause::Unsupported(Unsupported::Dwg)));
        }
        Ok(Self {
            rest: text,
            format: Format::Ascii,
            line: 1,
            groups: 0,
        })
    }

    /// The form of the file.
    #[must_use]
    pub const fn format(&self) -> Format {
        self.format
    }

    /// Where the next group is: its code's line in an ASCII file, its place (from 1) in a
    /// binary one.
    #[must_use]
    pub const fn line(&self) -> u64 {
        self.line
    }

    /// The next group, `None` at the end of the file. An error leaves the tokenizer where it
    /// was; reading on after one is not meaningful.
    ///
    /// # Errors
    ///
    /// [`DxfError`]: [`Malformed`] for a group the bytes do not make, [`DxfCause::Exhausted`]
    /// when the budget runs out, [`DxfCause::Cancelled`] when `stop` is set.
    pub fn next_group(
        &mut self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Group<'a>>, DxfError> {
        let at = self.line;
        if self.groups.is_multiple_of(STOP_EVERY) && stop.check().is_err() {
            return Err(DxfError::at(at, DxfCause::Cancelled));
        }
        let before = self.rest.len();
        let group = match self.format {
            Format::Ascii => self.ascii(at)?,
            Format::Binary { wide } => self.binary(wide, at)?,
        };
        let Some(group) = group else {
            return Ok(None);
        };
        let spanned = before.saturating_sub(self.rest.len()) / BYTES_PER_UNIT;
        if budget.charge(1_u64.saturating_add(spanned as u64)).is_err() {
            return Err(DxfError::at(at, DxfCause::Exhausted));
        }
        self.groups += 1;
        Ok(Some(group))
    }

    fn ascii(&mut self, at: u64) -> Result<Option<Group<'a>>, DxfError> {
        let Some(code_line) = take_line(&mut self.rest) else {
            return Ok(None);
        };
        let code_text = trim(code_line);
        if code_text.is_empty() && is_blank(self.rest) {
            // Blank lines, or a Ctrl-Z, after the last group.
            self.rest = &[];
            return Ok(None);
        }
        let code = parse_int(code_text)
            .and_then(|c| i32::try_from(c).ok())
            .ok_or_else(|| DxfError::malformed(at, Malformed::BadCode))?;
        let value_line = take_line(&mut self.rest)
            .ok_or_else(|| DxfError::malformed(at, Malformed::MissingValue))?;
        self.line = self.line.saturating_add(2);
        let value = match value_kind(code) {
            None | Some(ValueKind::Text) => Value::Text(value_line),
            Some(ValueKind::Real) => Value::Real(
                parse_real(trim(value_line))
                    .ok_or_else(|| DxfError::malformed(at, Malformed::BadReal))?,
            ),
            Some(_) => Value::Int(
                parse_int(trim(value_line))
                    .ok_or_else(|| DxfError::malformed(at, Malformed::BadInteger))?,
            ),
        };
        Ok(Some(Group { code, value }))
    }

    fn binary(&mut self, wide: bool, at: u64) -> Result<Option<Group<'a>>, DxfError> {
        if self.rest.is_empty() {
            return Ok(None);
        }
        let truncated = DxfError::malformed(at, Malformed::Truncated);
        let code = if wide {
            u32::from(u16::from_le_bytes(
                take::<2>(&mut self.rest).ok_or(truncated)?,
            ))
        } else {
            let [b] = take::<1>(&mut self.rest).ok_or(truncated)?;
            if b == 255 {
                u32::from(u16::from_le_bytes(
                    take::<2>(&mut self.rest).ok_or(truncated)?,
                ))
            } else {
                u32::from(b)
            }
        };
        let code = i32::try_from(code).unwrap_or(i32::MAX);
        let kind = value_kind(code).ok_or_else(|| {
            DxfError::malformed(
                at,
                Malformed::UnknownGroup {
                    code: code.unsigned_abs(),
                },
            )
        })?;
        let value = match kind {
            ValueKind::Text if is_chunk(code) => {
                let [len] = take::<1>(&mut self.rest).ok_or(truncated)?;
                let (chunk, tail) = self
                    .rest
                    .split_at_checked(usize::from(len))
                    .ok_or(truncated)?;
                self.rest = tail;
                Value::Text(chunk)
            }
            ValueKind::Text => {
                let end = self
                    .rest
                    .iter()
                    .position(|&b| b == 0)
                    .ok_or_else(|| DxfError::malformed(at, Malformed::UnterminatedText))?;
                let (text, tail) = self.rest.split_at(end);
                self.rest = tail.get(1..).unwrap_or(&[]);
                Value::Text(text)
            }
            ValueKind::Real => {
                let x = f64::from_le_bytes(take::<8>(&mut self.rest).ok_or(truncated)?);
                if !x.is_finite() {
                    return Err(DxfError::malformed(at, Malformed::BadReal));
                }
                Value::Real(x)
            }
            ValueKind::Int16 => Value::Int(i64::from(i16::from_le_bytes(
                take::<2>(&mut self.rest).ok_or(truncated)?,
            ))),
            ValueKind::Int32 => Value::Int(i64::from(i32::from_le_bytes(
                take::<4>(&mut self.rest).ok_or(truncated)?,
            ))),
            ValueKind::Int64 => Value::Int(i64::from_le_bytes(
                take::<8>(&mut self.rest).ok_or(truncated)?,
            )),
            ValueKind::Flag => {
                let [b] = take::<1>(&mut self.rest).ok_or(truncated)?;
                Value::Int(i64::from(b))
            }
        };
        self.line = self.line.saturating_add(1);
        Ok(Some(Group { code, value }))
    }
}

/// Whether `code`'s value is a binary chunk: hexadecimal text in an ASCII file, and in a binary
/// one a length byte and that many bytes, any of which may be zero.
const fn is_chunk(code: i32) -> bool {
    matches!(code, 310..=319 | 1004)
}

/// The first `N` bytes of `rest`, which then starts after them.
fn take<const N: usize>(rest: &mut &[u8]) -> Option<[u8; N]> {
    let (head, tail) = rest.split_first_chunk::<N>()?;
    let out = *head;
    *rest = tail;
    Some(out)
}

/// The next line of `rest` without its `\n` or `\r\n`, which then starts after it; `None`
/// when nothing is left. A last line with no line end is a line.
fn take_line<'a>(rest: &mut &'a [u8]) -> Option<&'a [u8]> {
    if rest.is_empty() {
        return None;
    }
    let (line, tail) = match rest.iter().position(|&b| b == b'\n') {
        Some(i) => {
            let (l, t) = rest.split_at(i);
            (l, t.get(1..).unwrap_or(&[]))
        }
        None => (*rest, &[][..]),
    };
    *rest = tail;
    Some(line.strip_suffix(b"\r").unwrap_or(line))
}

/// `text` without leading and trailing spaces and tabs.
fn trim(text: &[u8]) -> &[u8] {
    let start = text
        .iter()
        .position(|&b| b != b' ' && b != b'\t')
        .unwrap_or(text.len());
    let tail = text.get(start..).unwrap_or(&[]);
    let end = tail
        .iter()
        .rposition(|&b| b != b' ' && b != b'\t')
        .map_or(0, |i| i + 1);
    tail.get(..end).unwrap_or(&[])
}

/// Whether `text` holds only whitespace and Ctrl-Z.
fn is_blank(text: &[u8]) -> bool {
    text.iter()
        .all(|&b| matches!(b, b' ' | b'\t' | b'\r' | b'\n' | 0x1a))
}

/// A decimal integer with an optional sign, as `i64`; `None` for anything else.
fn parse_int(text: &[u8]) -> Option<i64> {
    let (neg, digits) = match text.split_first()? {
        (b'-', d) => (true, d),
        (b'+', d) => (false, d),
        _ => (false, text),
    };
    if digits.is_empty() {
        return None;
    }
    let mut v: i64 = 0;
    for &b in digits {
        let d = i64::from(b.checked_sub(b'0').filter(|d| *d < 10)?);
        v = v.checked_mul(10)?.checked_sub(d)?;
    }
    if neg { Some(v) } else { v.checked_neg() }
}

/// A finite real as Rust reads one; `None` for anything else (`inf`, `nan`, text).
fn parse_real(text: &[u8]) -> Option<f64> {
    let x: f64 = core::str::from_utf8(text).ok()?.parse().ok()?;
    x.is_finite().then_some(x)
}
