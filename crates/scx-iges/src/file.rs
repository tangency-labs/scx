// Written for solidcorex. Apache-2.0.
//! The IGES 5.3 fixed (ASCII) form, parsed: the global section's units, resolution and native
//! system, and each directory entry with its parameter fields (the pin's `iges_in.rs` parse).
//!
//! Lines are 80 columns: data in 1 to 72, the section letter in 73, the sequence number in 74 to
//! 80. A directory entry is two lines of nine 8-column fields; a parameter line holds data in
//! columns 1 to 64 and its entry's pointer in 65 to 72. As in the pin, blank or short lines are
//! skipped and an empty integer field reads as zero; a line that has a section column but no
//! section letter, a malformed directory number, or a parameter block outside the section is a
//! typed refusal naming its line.

use std::collections::BTreeMap;
use std::fmt::{self, Write as _};

use crate::error::{IgesError, Malformed};

/// The largest IGES file [`read`] takes by default, in bytes.
pub const MAX_IGES_BYTES: usize = 512 << 20;

/// The most directory entries a file may have.
pub(crate) const MAX_ENTITIES: usize = 2_000_000;

/// The global section's fields the reader uses.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Global {
    /// The parameter delimiter (`,` unless field 1 names another).
    pub delim: char,
    /// The record delimiter (`;` unless field 2 names another).
    pub rdelim: char,
    /// Units flag (field 14), kept as text even if it is not a number.
    pub unit_flag: String,
    /// Units name (field 15), as decoded from the file.
    pub unit_name: String,
    /// The minimum user-intended resolution (field 19), in model units.
    pub resolution: f64,
    /// The native system ID (field 5): the system that wrote the file.
    pub native_system: String,
    /// The program that made the entities and its version (field 6).
    pub preprocessor: String,
    /// The author (field 21); empty when the field is null.
    pub author: String,
    /// The author's organization (field 22); empty when the field is null.
    pub organization: String,
}

impl Global {
    /// Millimetres per model unit, or `None` if the file does not establish a known scale.
    ///
    /// A standard flag sets the scale on its own; flag 3 takes the units name. Two blank fields
    /// are inches, the standard's default (IGES 5.3 §2.2.4.3.14); solidcore reads those as
    /// millimetres.
    ///
    /// A flag that is blank or no units code takes the units name if that is a known one. For a
    /// blank flag this is a deliberate exception to the standard, for compatibility: by its
    /// letter such a file is in inches whatever the name says, but `,2HMM` plainly means
    /// millimetres, and scx used to and solidcore still does take it so.
    #[must_use]
    pub fn unit_mm(&self) -> Option<f64> {
        self.unit().map(|(mm, _)| mm)
    }

    /// [`Global::unit_mm`] with what the two fields leave unclear about it.
    pub(crate) fn unit(&self) -> Option<(f64, Option<UnitNote>)> {
        let name = self.unit_name.trim();
        let named = named_mm(name);
        let flag = units_code(&self.unit_flag);
        if flag == Some(3) {
            return named.map(|mm| (mm, None));
        }
        if self.unit_flag.trim().is_empty() && name.is_empty() {
            return Some((25.4, Some(UnitNote::DefaultInch)));
        }
        let Some(&(_, _, mm)) = UNITS.iter().find(|(code, _, _)| Some(*code) == flag) else {
            return named.map(|mm| (mm, Some(UnitNote::FlagUnusable)));
        };
        let note = match named {
            Some(name_mm) if same_scale(name_mm, mm) => None,
            Some(name_mm) => Some(UnitNote::NameDisagrees { name_mm }),
            None if name.is_empty() => None,
            None => Some(UnitNote::NameUnknown),
        };
        Some((mm, note))
    }
}

/// The units flags (field 14) with their names (field 15) and millimetres per unit.
const UNITS: &[(u32, &[&str], f64)] = &[
    (1, &["IN", "INCH", "INCHES"], 25.4),
    (2, &["MM"], 1.0),
    (4, &["FT", "FEET"], 304.8),
    (5, &["MI"], 1_609_344.0),
    (6, &["M", "METER", "METRE"], 1000.0),
    (7, &["KM"], 1e6),
    (8, &["MIL"], 0.0254),
    (9, &["UM"], 1e-3),
    (10, &["CM"], 10.0),
    (11, &["UIN"], 2.54e-5),
];

/// Millimetres per unit of a units name, in any mix of cases but for `Mm`: that is the
/// megametre, a thousand million times the millimetre, so only `MM` and `mm` are millimetres.
/// No other name here is another length in another case.
fn named_mm(name: &str) -> Option<f64> {
    if name.eq_ignore_ascii_case("MM") && !matches!(name, "MM" | "mm") {
        return None;
    }
    UNITS
        .iter()
        .find(|(_, names, _)| names.iter().any(|n| name.eq_ignore_ascii_case(n)))
        .map(|&(_, _, mm)| mm)
}

/// The units flag a field writes, if it is a whole number from 1 to 99: `2`, `2.`, `0.2E1` or
/// `20D-1`. Read from the digits as written, since `2.0000000000000001` is the number 2 only
/// once it is rounded to a double.
fn units_code(field: &str) -> Option<u32> {
    let text = field.trim();
    let text = text.strip_prefix('+').unwrap_or(text);
    let (mantissa, exponent) = match text.split_once(['E', 'e', 'D', 'd']) {
        Some((m, e)) => (m, i64::from(e.parse::<i32>().ok()?)),
        None => (text, 0),
    };
    let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let digits = format!("{whole}{fraction}");
    if !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    // The number is `core` times ten to the `tens`, `core` ending in a digit other than 0.
    let core = digits.trim_end_matches('0');
    let tens = exponent + i64::try_from(digits.len() - core.len()).ok()?
        - i64::try_from(fraction.len()).ok()?;
    match (core.trim_start_matches('0'), tens) {
        (core, 0) if core.len() <= 2 => core.parse().ok(),
        (core, 1) if core.len() == 1 => core.parse::<u32>().ok().map(|d| 10 * d),
        _ => None,
    }
}

/// Whether two scales are one unit, but for the rounding of a scale somebody worked out.
pub(crate) fn same_scale(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b
}

/// What was unclear about the unit an IGES file was scaled by.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum UnitNote {
    /// The units flag and the units name are both blank; the standard's default, the inch,
    /// gave the scale. Other readers take such a file as millimetres.
    DefaultInch,
    /// The units flag is blank or no units code; the units name gave the scale. For a blank
    /// flag that departs from the standard on purpose ([`Global::unit_mm`]).
    FlagUnusable,
    /// The units name is another unit than the flag's; the flag gave the scale, as the
    /// standard asks.
    NameDisagrees {
        /// Millimetres per unit by the name.
        name_mm: f64,
    },
    /// The units name is not one the reader knows; the flag gave the scale.
    NameUnknown,
    /// The caller gave another scale than the file states; the file's was used.
    ScaleUnused {
        /// The caller's millimetres per unit.
        given_mm: f64,
    },
}

impl fmt::Display for UnitNote {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DefaultInch => {
                f.write_str("the file names no unit; inches, the default of IGES, were used")
            }
            Self::FlagUnusable => f.write_str(
                "the units flag is blank or unknown; the units name was used, though IGES makes \
                 a blank flag inches",
            ),
            Self::NameDisagrees { name_mm } => write!(
                f,
                "the units name says {name_mm} mm per unit, not what the units flag says; the flag was used"
            ),
            Self::NameUnknown => f.write_str("the units name is unknown; the units flag was used"),
            Self::ScaleUnused { given_mm } => write!(
                f,
                "the file states its unit; the given {given_mm} mm per unit was not used"
            ),
        }
    }
}

/// One directory entry and its parameters.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Entity {
    /// The directory entry's sequence number (odd, from 1): the entity's pointer.
    pub de: usize,
    /// The entity type number.
    pub typ: i64,
    /// The form number.
    pub form: i64,
    /// The pointer to its transformation matrix (124), or 0.
    pub xform: i64,
    /// The colour number, or the negated pointer to a colour definition (314).
    pub color: i64,
    /// The entity label (directory field 18).
    pub label: String,
    /// The parameter data's fields, field 0 the entity type, Hollerith strings unwrapped.
    pub params: Vec<String>,
}

impl Entity {
    fn bad(&self, what: Malformed) -> IgesError {
        IgesError::Entity {
            de: self.de,
            typ: self.typ,
            what,
        }
    }

    /// Field `i` as a real (`D` exponents read as `E`).
    ///
    /// # Errors
    ///
    /// [`Malformed::Missing`] past the fields, [`Malformed::Number`] for a field that is not a
    /// finite number.
    pub fn real(&self, i: usize) -> Result<f64, IgesError> {
        let s = self
            .params
            .get(i)
            .ok_or_else(|| self.bad(Malformed::Missing))?;
        num(s).ok_or_else(|| self.bad(Malformed::Number))
    }

    /// Field `i` as an integer (an empty field is 0, as IGES defaults it).
    ///
    /// # Errors
    ///
    /// As [`Entity::real`].
    pub fn int(&self, i: usize) -> Result<i64, IgesError> {
        let s = self
            .params
            .get(i)
            .ok_or_else(|| self.bad(Malformed::Missing))?;
        int(s).ok_or_else(|| self.bad(Malformed::Number))
    }

    /// Field `i` as a count (an integer from 0 to `max`).
    ///
    /// # Errors
    ///
    /// As [`Entity::real`], and [`Malformed::Count`] out of range.
    pub fn count(&self, i: usize, max: usize) -> Result<usize, IgesError> {
        usize::try_from(self.int(i)?)
            .ok()
            .filter(|n| *n <= max)
            .ok_or_else(|| self.bad(Malformed::Count))
    }

    /// Field `i` as text (empty past the fields).
    #[must_use]
    pub fn text(&self, i: usize) -> &str {
        self.params.get(i).map_or("", |s| s.trim())
    }

    /// The refusal of this entity for `what`.
    #[must_use]
    pub fn refuse(&self, what: Malformed) -> IgesError {
        self.bad(what)
    }
}

/// A parsed IGES file.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct File {
    /// The start section's lines, in order, with their trailing blanks removed: free text, which
    /// for a body not certified ends with scx's `not certified: ..` lines
    /// (`scx_step::write::Provenance::read`).
    pub start: Vec<String>,
    /// The global section.
    pub global: Global,
    entities: BTreeMap<usize, Entity>,
}

impl File {
    /// The entity whose directory entry is `de`.
    #[must_use]
    pub fn entity(&self, de: i64) -> Option<&Entity> {
        usize::try_from(de).ok().and_then(|d| self.entities.get(&d))
    }

    /// Every entity, in directory order.
    pub fn entities(&self) -> impl Iterator<Item = &Entity> {
        self.entities.values()
    }
}

/// Splits parameter text into fields at `delim`, stopping at `rdelim`; Hollerith strings
/// (`nH...`) may contain either.
fn tokens(s: &str, delim: char, rdelim: char) -> Vec<String> {
    let chars: Vec<char> = s.chars().collect();
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut i = 0;
    while let Some(&c) = chars.get(i) {
        if c == delim || c == rdelim {
            out.push(cur.trim().to_owned());
            cur.clear();
            if c == rdelim {
                return out;
            }
            i += 1;
            continue;
        }
        let digits = cur.trim();
        if (c == 'H' || c == 'h')
            && !digits.is_empty()
            && digits.chars().all(|d| d.is_ascii_digit())
        {
            let n: usize = digits.parse().unwrap_or(0).min(chars.len());
            let start = i + 1;
            let end = start.saturating_add(n).min(chars.len());
            out.push(chars.get(start..end).unwrap_or(&[]).iter().collect());
            cur.clear();
            i = end;
            // Skip to the next delimiter.
            while chars.get(i).is_some_and(|&c| c != delim && c != rdelim) {
                i += 1;
            }
            match chars.get(i) {
                Some(&c) if c == rdelim => return out,
                Some(_) => i += 1,
                None => {}
            }
            continue;
        }
        cur.push(c);
        i += 1;
    }
    if !cur.trim().is_empty() {
        out.push(cur.trim().to_owned());
    }
    out
}

/// A real field (`D` exponents read as `E`); `None` when empty or not finite.
pub(crate) fn num(s: &str) -> Option<f64> {
    let t = s.trim().replace(['D', 'd'], "E");
    if t.is_empty() {
        return None;
    }
    t.parse::<f64>().ok().filter(|x| x.is_finite())
}

/// An integer field (empty is 0; a real with no fraction is taken).
#[allow(clippy::cast_possible_truncation)] // Whole and under 1e15: exact.
pub(crate) fn int(s: &str) -> Option<i64> {
    let t = s.trim();
    if t.is_empty() {
        return Some(0);
    }
    t.parse::<i64>().ok().or_else(|| {
        num(t)
            .filter(|x| x.fract() == 0.0 && x.abs() < 1e15)
            .map(|x| x as i64)
    })
}

/// The global section's delimiters and its fields from field 3 on (field `k`, from 1, is
/// `[k - 3]`).
fn global_fields(g: &str) -> (char, char, Vec<String>) {
    let gc: Vec<char> = g.chars().collect();
    let (mut delim, mut rdelim, mut pos) = (',', ';', 0usize);
    let hollerith_one =
        |p: usize| gc.get(p) == Some(&'1') && matches!(gc.get(p + 1), Some('H' | 'h'));
    if hollerith_one(0)
        && let Some(&d) = gc.get(2)
    {
        delim = d;
        pos = 3;
    }
    if gc.get(pos) == Some(&delim) {
        pos += 1;
    }
    if hollerith_one(pos)
        && let Some(&d) = gc.get(pos + 2)
    {
        rdelim = d;
        pos += 3;
    }
    if gc.get(pos) == Some(&delim) {
        pos += 1;
    }
    let rest: String = gc.get(pos..).unwrap_or(&[]).iter().collect();
    (delim, rdelim, tokens(&rest, delim, rdelim))
}

/// The 8-column field `i` of a directory line.
fn de_field(s: &[char], i: usize) -> String {
    s.iter().skip(i * 8).take(8).collect()
}

/// Parses IGES text of at most `max_bytes` bytes. Lengths stay in model units even when
/// [`Global::unit_mm`] cannot resolve the scale.
///
/// # Errors
///
/// [`IgesError::TooLarge`]; [`IgesError::Line`] for a line with no section letter
/// ([`Malformed::Section`]), the compressed or binary form ([`Malformed::Compressed`]), a
/// directory field that is not a number ([`Malformed::Directory`]) or a parameter block outside
/// the parameter section ([`Malformed::Parameters`]); [`IgesError::Limit`] past the entity count
/// or when directory entries share their way past the parameter data; [`IgesError::NoGeometry`]
/// for a file with no entities.
#[allow(clippy::too_many_lines)]
pub fn read(text: &str, max_bytes: usize) -> Result<File, IgesError> {
    let limit = max_bytes;
    if text.len() > limit {
        return Err(IgesError::TooLarge {
            bytes: text.len(),
            limit,
        });
    }
    let mut start = Vec::new();
    let mut g = String::new();
    // Each directory line with its line number.
    let mut d_lines: Vec<(usize, Vec<char>)> = Vec::new();
    let mut p_lines: BTreeMap<usize, String> = BTreeMap::new();
    for (n, raw) in text.lines().enumerate() {
        let line_no = n + 1;
        let line = raw.trim_end_matches(['\r', '\n']);
        if line.trim().is_empty() {
            continue;
        }
        let chars: Vec<char> = line.chars().collect();
        let Some(&sect) = chars.get(72) else {
            continue;
        };
        let body = |a: usize, b: usize| -> String {
            chars
                .get(a..b.min(chars.len()))
                .unwrap_or(&[])
                .iter()
                .collect()
        };
        match sect {
            'S' => start.push(body(0, 72).trim_end().to_owned()),
            'G' => g.push_str(&body(0, 72)),
            'D' => d_lines.push((line_no, chars.get(..72).unwrap_or(&[]).to_vec())),
            'P' => {
                let seq: usize = body(73, 80).trim().parse().map_err(|_| IgesError::Line {
                    line: line_no,
                    what: Malformed::Parameters,
                })?;
                p_lines.insert(seq, body(0, 64));
            }
            'T' => break,
            'C' | 'B' => {
                return Err(IgesError::Line {
                    line: line_no,
                    what: Malformed::Compressed,
                });
            }
            _ => {
                return Err(IgesError::Line {
                    line: line_no,
                    what: Malformed::Section,
                });
            }
        }
        if d_lines.len() > 2 * MAX_ENTITIES {
            return Err(IgesError::Limit { what: "entities" });
        }
    }
    let (delim, rdelim, gf) = global_fields(&g);
    let field = |k: usize| gf.get(k.wrapping_sub(3)).map_or("", String::as_str);
    let global = Global {
        delim,
        rdelim,
        unit_flag: field(14).to_owned(),
        unit_name: field(15).to_owned(),
        resolution: num(field(19)).filter(|x| *x > 0.0).unwrap_or(1e-6),
        native_system: field(5).trim().to_owned(),
        preprocessor: field(6).trim().to_owned(),
        author: field(21).trim().to_owned(),
        organization: field(22).trim().to_owned(),
    };
    // Directory: two lines per entity, nine 8-column fields each.
    let mut des: Vec<(Entity, usize, usize)> = Vec::new();
    for (k, pair) in d_lines.chunks(2).enumerate() {
        let [(la, a), (lb, b)] = pair else { break };
        let f = |s: &[char], line: usize, i: usize| {
            int(&de_field(s, i)).ok_or(IgesError::Line {
                line,
                what: Malformed::Directory,
            })
        };
        let pd = usize::try_from(f(a, *la, 1)?.max(0)).unwrap_or(0);
        let lines = usize::try_from(f(b, *lb, 3)?.clamp(0, 1_000_000)).unwrap_or(0);
        let e = Entity {
            de: 2 * k + 1,
            typ: f(a, *la, 0)?,
            form: f(b, *lb, 4)?,
            xform: f(a, *la, 6)?,
            color: f(b, *lb, 2)?,
            label: de_field(b, 7).trim().to_owned(),
            params: Vec::new(),
        };
        des.push((e, pd, lines));
    }
    // Nothing stops thousands of directory entries from naming the same parameter range: keep
    // the total text proportional to the parameter section the file carries.
    let max_lines = p_lines.len().saturating_mul(4).saturating_add(1024);
    let mut lines_used = 0usize;
    let mut entities = BTreeMap::new();
    for (mut e, pd, lines) in des {
        lines_used = lines_used.saturating_add(lines.max(1));
        if lines_used > max_lines {
            return Err(IgesError::Limit {
                what: "parameter data",
            });
        }
        let mut s = String::new();
        for l in pd..pd.saturating_add(lines.max(1)) {
            // Columns 1 to 64 run on (a long string may continue on the next line).
            match p_lines.get(&l) {
                Some(x) => {
                    write!(s, "{x:<64}").ok();
                }
                None => break,
            }
        }
        e.params = tokens(&s, delim, rdelim);
        entities.insert(e.de, e);
    }
    if entities.is_empty() {
        return Err(IgesError::NoGeometry);
    }
    Ok(File {
        start,
        global,
        entities,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;

    #[test]
    fn hollerith_strings_may_hold_delimiters() {
        assert_eq!(
            tokens("406,1,4Ha,b;,5;", ',', ';'),
            vec!["406", "1", "a,b;", "5"]
        );
        assert_eq!(tokens("1.5D2,,3;", ',', ';'), vec!["1.5D2", "", "3"]);
        assert_eq!(num("1.5D2"), Some(150.0));
        assert_eq!(int(""), Some(0));
        assert_eq!(int("3."), Some(3));
        assert_eq!(int("x"), None);
    }

    #[test]
    fn a_units_flag_is_read_from_its_digits() {
        for (text, code) in [
            ("1", Some(1)),
            (" +2. ", Some(2)),
            ("3.0D0", Some(3)),
            ("0.2e1", Some(2)),
            ("110E-1", Some(11)),
            ("1E1", Some(10)),
            ("010", Some(10)),
            ("0", None),
            ("", None),
            (".", None),
            ("-1", None),
            ("2.5", None),
            ("1E2", None),
            ("1E", None),
            ("1E99999999999", None),
            ("1.0000000000000001", None),
            ("2.0000000000000001", None),
            ("1.9999999999999999999", None),
            ("X", None),
        ] {
            assert_eq!(units_code(text), code, "{text:?}");
        }
    }

    #[test]
    fn the_global_section_may_name_its_delimiters() {
        let (d, r, f) = global_fields("1H//1H#/4HABCD/2HMM#");
        assert_eq!((d, r), ('/', '#'));
        assert_eq!(f, vec!["ABCD", "MM"]);
    }
}
