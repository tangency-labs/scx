// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! Surface texture and weld symbols as text: the CAx-IF PMI Unicode String Specification,
//! version 1.0, sections 4, 7 and 8. No STEP entity of the recommended practices carries such a
//! symbol, so a file has it as this text (`SRFMRR\w\w\wTURN\w0.8 / Ra 3.2`).
//!
//! [`Symbol::parse`] reads a text into its keyword and its zones, and [`Symbol::text`] writes the
//! same text again. [`SurfaceTexture::values`] and [`Zone::welds`] take a zone apart as far as the
//! specification says how; what they do not understand they say so of, and the zone keeps it.

use core::fmt;

/// A surface texture or a weld symbol.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Symbol {
    /// A surface texture symbol (`SRF`).
    Surface(SurfaceTexture),
    /// A weld symbol (`WLD`).
    Weld(Weld),
}

/// A surface texture symbol.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SurfaceTexture {
    /// The process it asks for and where; the bare symbol (`SRF`) says neither.
    pub designator: Option<Designator>,
    /// What is written around it, by zone, at most four: above the short leg, left of it, above
    /// the line ([`Self::method`]) and below the line ([`Self::parameters`]).
    pub zones: Vec<Zone>,
}

/// What a surface texture symbol asks of the process, and where it applies.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Designator {
    /// The process.
    pub process: Process,
    /// Where it applies.
    pub extent: Extent,
}

/// Whether material is removed to make a surface.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Process {
    /// `APA`: any process is allowed.
    Any,
    /// `MRR`: material is to be removed.
    RemovalRequired,
    /// `NMR`: no material is to be removed.
    NoRemoval,
}

/// Where a surface texture symbol applies.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Extent {
    /// No letter: where it is attached.
    Unstated,
    /// `N`: where it is attached, not all around.
    There,
    /// `A`: all around.
    AllAround,
    /// `AOS`: all over the part.
    AllOver,
}

/// The direction of a surface's lay.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Lay {
    /// `X`: angular, in two directions.
    Angular,
    /// `C`: circular.
    Circular,
    /// `M`: in many directions.
    MultiDirectional,
    /// `PRL`: parallel to the line of the surface.
    Parallel,
    /// `P`: particulate.
    Particulate,
    /// `PERP`: perpendicular to the line of the surface.
    Perpendicular,
    /// `R`: radial.
    Radial,
}

/// A weld symbol.
#[allow(clippy::struct_excessive_bools)] // independent letters of one keyword, not a state
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Weld {
    /// Whether the keyword states the three below, by a letter each (`WLDFNN`). Without them
    /// (`WLD`) only a reversed one is said (`WLDR`).
    pub stated: bool,
    /// Made outside the workshop (the flag).
    pub field: bool,
    /// All around the joint.
    pub all_around: bool,
    /// Whether zone 2 is the arrow side ([`Self::arrow_side`]) and not zone 3.
    pub reversed: bool,
    /// What is written around it, by zone, at most four: at the arrow, above and below the
    /// reference line, and in the tail ([`Self::tail`]).
    pub zones: Vec<Zone>,
}

/// What a zone says, line by line; none where it is empty.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Zone(pub Vec<Vec<Piece>>);

/// A piece of a line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Piece {
    /// Text.
    Text(String),
    /// Lines that belong together (between two `\u`).
    Group(Vec<String>),
    /// The two sides of a fraction's line (between two `\v`).
    Fraction(Vec<String>),
}

/// Why a text is not a symbol, or a symbol has no text.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SymbolError {
    /// It does not start with `SRF` or `WLD`.
    NotASymbol,
    /// Its keyword goes on with letters the specification does not give.
    Designator,
    /// It has more than four zones, or joins several texts (`\x`).
    Zones,
    /// A group or a fraction is not closed in its zone, or holds another.
    Unclosed,
    /// A piece is empty or has a delimiter in its text, so it would not read back as it is.
    Piece,
}

impl fmt::Display for SymbolError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotASymbol => "not a surface texture or weld symbol",
            Self::Designator => "the symbol's keyword is not one of the specification's",
            Self::Zones => "the text is more than one symbol of four zones",
            Self::Unclosed => "a group or fraction is not closed in its zone",
            Self::Piece => "a piece of text is empty or has a delimiter in it",
        })
    }
}

impl std::error::Error for SymbolError {}

/// Each process and its letters; the specification's table of keywords writes `MRR` as `MMR`
/// too.
const PROCESSES: [(Process, &str); 4] = [
    (Process::Any, "APA"),
    (Process::RemovalRequired, "MRR"),
    (Process::NoRemoval, "NMR"),
    (Process::RemovalRequired, "MMR"),
];

/// Each lay and its letters, and the characters it is drawn as in their place.
const LAYS: [(Lay, &str); 9] = [
    (Lay::Angular, "X"),
    (Lay::Circular, "C"),
    (Lay::MultiDirectional, "M"),
    (Lay::Parallel, "PRL"),
    (Lay::Parallel, "="),
    (Lay::Particulate, "P"),
    (Lay::Perpendicular, "PERP"),
    (Lay::Perpendicular, "\u{23ca}"),
    (Lay::Radial, "R"),
];

impl Symbol {
    /// Whether `text` has a symbol's keyword, so that [`Self::parse`] is to read it.
    #[must_use]
    pub fn is_one(text: &str) -> bool {
        let keyword = text.split(['\\', '\n']).next().unwrap_or("").trim();
        (keyword.starts_with("SRF") || keyword.starts_with("WLD"))
            && keyword.chars().all(|c| c.is_ascii_uppercase())
    }

    /// The symbol `text` is. A line break counts as `\n`.
    ///
    /// # Errors
    /// Where the specification gives the text no meaning.
    pub fn parse(text: &str) -> Result<Self, SymbolError> {
        if !Self::is_one(text) {
            return Err(SymbolError::NotASymbol);
        }
        let mut parts = Compartments(Some(text));
        let keyword = parts.next().unwrap_or("").trim();
        let mut zones = Vec::new();
        for part in parts {
            if zones.len() == ZONES {
                return Err(SymbolError::Zones);
            }
            zones.push(Zone::parse(part)?);
        }
        if let Some(rest) = keyword.strip_prefix("SRF") {
            let designator = match rest {
                "" => None,
                _ => Some(Designator::parse(rest).ok_or(SymbolError::Designator)?),
            };
            return Ok(Self::Surface(SurfaceTexture { designator, zones }));
        }
        let yes = |c: char, letter: char| match c {
            'N' => Ok(false),
            _ if c == letter => Ok(true),
            _ => Err(SymbolError::Designator),
        };
        let letters: Vec<char> = keyword.chars().skip("WLD".len()).collect();
        let (field, all_around, reversed) = match letters[..] {
            [] => (false, false, false),
            ['R'] => (false, false, true),
            [f, a, r] => (yes(f, 'F')?, yes(a, 'A')?, yes(r, 'R')?),
            _ => return Err(SymbolError::Designator),
        };
        Ok(Self::Weld(Weld {
            stated: letters.len() == 3,
            field,
            all_around,
            reversed,
            zones,
        }))
    }

    /// Its text, the one it was read from but for a line break (`\\n`) and for `SRFMMR`, which is
    /// written `SRFMRR`.
    ///
    /// # Errors
    /// [`SymbolError::Piece`] where the text would read back as another symbol.
    pub fn text(&self) -> Result<String, SymbolError> {
        let (mut out, zones) = match self {
            Self::Surface(s) => {
                let designator = s.designator.map(Designator::letters);
                (format!("SRF{}", designator.unwrap_or_default()), &s.zones)
            }
            Self::Weld(w) => {
                let letter = |yes: bool, c: char| if yes { c } else { 'N' };
                let letters = if w.stated {
                    String::from_iter([
                        letter(w.field, 'F'),
                        letter(w.all_around, 'A'),
                        letter(w.reversed, 'R'),
                    ])
                } else {
                    // A field weld or one all around is not said so, and refused below.
                    String::from(if w.reversed { "R" } else { "" })
                };
                (format!("WLD{letters}"), &w.zones)
            }
        };
        for zone in zones {
            out.push_str("\\w");
            zone.write(&mut out);
        }
        match Self::parse(&out) {
            Ok(same) if same == *self => Ok(out),
            _ => Err(SymbolError::Piece),
        }
    }
}

impl Designator {
    fn parse(letters: &str) -> Option<Self> {
        let (process, rest) = PROCESSES
            .iter()
            .find_map(|(p, l)| Some((*p, letters.strip_prefix(l)?)))?;
        let extent = match rest {
            "" => Extent::Unstated,
            "N" => Extent::There,
            "A" => Extent::AllAround,
            "AOS" => Extent::AllOver,
            _ => return None,
        };
        Some(Self { process, extent })
    }

    fn letters(self) -> String {
        let process = PROCESSES.iter().find(|p| p.0 == self.process);
        let extent = match self.extent {
            Extent::Unstated => "",
            Extent::There => "N",
            Extent::AllAround => "A",
            Extent::AllOver => "AOS",
        };
        format!("{}{extent}", process.map_or("", |p| p.1))
    }
}

impl SurfaceTexture {
    /// Zone 3, the manufacturing method, treatment or coating; empty where that is
    /// [`Self::parameters`].
    #[must_use]
    pub fn method(&self) -> &Zone {
        match self.zones.get(2) {
            Some(zone) if !(self.zones.len() == 3 && zone.has_value()) => zone,
            _ => &EMPTY,
        }
    }

    /// Zone 4, the roughness and waviness parameters. The specification's own examples of
    /// section 7.4 have them last of three (`SRFMRR\w\w\w\0.8 / Ra 1.6`): there they are zone 3
    /// where it has a value that can be read.
    #[must_use]
    pub fn parameters(&self) -> &Zone {
        match (self.zones.get(3), self.zones.get(2)) {
            (Some(zone), _) => zone,
            (None, Some(zone)) if zone.has_value() => zone,
            _ => &EMPTY,
        }
    }

    /// What each line of [`Self::parameters`] says, `None` for one that is not understood; an
    /// empty line is none.
    #[must_use]
    pub fn values(&self) -> Vec<Option<Parameter>> {
        let lines = self.parameters().0.iter().map(|l| line_text(l, true));
        lines
            .filter(|l| !l.trim().is_empty())
            .map(|l| Parameter::parse(&l))
            .collect()
    }

    /// The lay: what the second line of [`Self::parameters`] starts with, if it is one.
    #[must_use]
    pub fn lay(&self) -> Option<Lay> {
        lay_before(&line_text(self.parameters().0.get(1)?, true)).0
    }
}

/// One line of a surface texture's parameters: `0.8 / Ra 1.6 / n=3`, each part but the name and
/// value optional. The specification gives no units; ISO's are millimetres for the cut-off and
/// micrometres for the value.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Parameter {
    /// The lay before it.
    pub lay: Option<Lay>,
    /// The cut-off length.
    pub cut_off: Option<f64>,
    /// The parameter's name, such as `Ra`; empty where the line gives none but a lay.
    pub name: String,
    /// Its value; `None` only without a name.
    pub value: Option<f64>,
    /// The number of sampling lengths (`n`).
    pub count: Option<u32>,
}

impl Parameter {
    fn parse(line: &str) -> Option<Self> {
        let (lay, rest) = lay_before(line);
        // The specification's examples have a backslash or `TXT` before some values.
        let rest = rest.trim();
        let rest = rest.strip_prefix('\\').unwrap_or(rest);
        let rest = rest.strip_prefix("TXT").unwrap_or(rest);
        let mut out = Self {
            lay,
            ..Self::default()
        };
        if rest.is_empty() {
            return lay.is_some().then_some(out);
        }
        let mut parts = rest.split('/').map(str::trim);
        let mut part = parts.next()?;
        if let Some(cut_off) = number(part) {
            out.cut_off = Some(cut_off);
            part = parts.next()?;
        }
        let at = part.find(|c: char| !c.is_ascii_alphabetic())?;
        let (name, value) = part.split_at(at);
        // The parameters of a profile's roughness, waviness and primary profile.
        if name.len() < 2 || !name.starts_with(['R', 'W', 'P']) {
            return None;
        }
        name.clone_into(&mut out.name);
        out.value = Some(number(value.trim())?);
        if let Some(count) = parts.next() {
            let count = count.strip_prefix('n')?.trim().strip_prefix('=')?.trim();
            let digits = count.bytes().all(|b| b.is_ascii_digit());
            out.count = Some(count.parse().ok().filter(|_| digits)?);
        }
        parts.next().is_none().then_some(out)
    }
}

/// The number `text` is, of digits with at most one point or comma.
fn number(text: &str) -> Option<f64> {
    let plain = text
        .bytes()
        .all(|b| b.is_ascii_digit() || b == b'.' || b == b',');
    let value: f64 = text.replacen(',', ".", 1).parse().ok()?;
    (plain && value.is_finite()).then_some(value)
}

/// The lay a line starts with, and the rest of it.
fn lay_before(line: &str) -> (Option<Lay>, &str) {
    let line = line.trim();
    let word = line.split_whitespace().next().unwrap_or("");
    match LAYS.iter().find(|l| l.1 == word) {
        Some((lay, word)) => (Some(*lay), line.get(word.len()..).unwrap_or("")),
        None => (None, line),
    }
}

impl Weld {
    /// What is written on the arrow's side of the joint.
    #[must_use]
    pub fn arrow_side(&self) -> &Zone {
        self.zones
            .get(if self.reversed { 1 } else { 2 })
            .unwrap_or(&EMPTY)
    }

    /// What is written on the other side.
    #[must_use]
    pub fn other_side(&self) -> &Zone {
        self.zones
            .get(if self.reversed { 2 } else { 1 })
            .unwrap_or(&EMPTY)
    }

    /// Zone 4: the process, a specification or another reference.
    #[must_use]
    pub fn tail(&self) -> &Zone {
        self.zones.get(3).unwrap_or(&EMPTY)
    }
}

/// An elementary or supplementary weld symbol: its name in section 8.8 and its characters. Where
/// the table gives one sign two names, the name has both.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WeldSign {
    /// Its name.
    pub name: &'static str,
    /// Its characters.
    pub text: &'static str,
}

const fn sign(name: &'static str, text: &'static str) -> WeldSign {
    WeldSign { name, text }
}

/// Every sign of section 8.8, one of two characters before those it starts with.
pub const WELD_SIGNS: [WeldSign; 38] = [
    sign("Overlay", "\u{25e0}\u{25e0}"),
    sign("Backing", "\u{25e0}"),
    sign("Backing (unspecified) or Plug", "\u{25ad}"),
    sign("Between Two Points", "\u{2194}"),
    sign("Bevel Butt", "\u{2a57}"),
    sign(
        "Double Bevel Butt with Broad Root Face and Fillet Welds",
        "\u{25fa}\u{21be}",
    ),
    sign("Bevel Butt (with Broad Root Face)", "\u{21be}"),
    sign("Concave", "\u{2323}"),
    sign("Consumable Insert", "\u{25a1}"),
    sign("Convex", "\u{2322}"),
    sign("Edge", "\u{2980}"),
    sign("Flat / Flush", "\u{2212}"),
    sign("Fillet", "\u{25fa}"),
    sign(
        "Flanged Butt, Flanged Corner or Butt with Raised Edges",
        "\u{25de}\u{25df}",
    ),
    sign("Flare Bevel", "|\u{25dc}"),
    sign("Steep Flanked Bevel Butt", "|/"),
    sign("Flare", "|"),
    sign("Flare V or Butt Weld with Raised Edges", "\u{25dd}\u{25dc}"),
    sign("Fold Joint", "\u{20aa}"),
    sign("Fusion Seam or Resistance Seam", "\u{29c3}"),
    sign("Fusion Spot", "\u{25ef}"),
    sign("Fusion Spot", "\u{235c}"),
    sign("Inclined Joint", "\u{2afd}"),
    sign("J-Butt", "\u{2441}"),
    sign("K-Groove", "\u{25f8}"),
    sign("Permanent Backing", "[M]"),
    sign("Removeable / Temporary Backing", "[MR]"),
    sign("Specified Root Reinforcement", "\u{25d2}"),
    sign("Square Butt", "\u{2016}"),
    sign("Stake", "\u{25bd}"),
    sign("Steep-flanked V Butt", "\\/"),
    sign("Stud", "\u{24cd}"),
    sign("Soldered Joint", "\u{232f}"),
    sign("Surface Joint", "="),
    sign("Toes Blended Smoothly", "\u{22cf}"),
    sign("U-Butt", "\u{2442}"),
    sign("V-Butt", "\u{2304}"),
    sign("V-Butt with Broad Root Face", "Y"),
];

/// The most zones a symbol has.
const ZONES: usize = 4;

static EMPTY: Zone = Zone(Vec::new());

impl Zone {
    /// A zone of the lines of `text`; none if it is empty.
    #[must_use]
    pub fn new(text: &str) -> Self {
        if text.is_empty() {
            return Self::default();
        }
        let line = |l: &str| match l {
            "" => Vec::new(),
            _ => vec![Piece::Text(l.to_owned())],
        };
        Self(text.split('\n').map(line).collect())
    }

    /// Whether a line of it reads as a parameter with a value.
    fn has_value(&self) -> bool {
        let mut lines = self.0.iter().map(|l| line_text(l, true));
        lines.any(|l| Parameter::parse(&l).is_some_and(|p| p.value.is_some()))
    }

    /// The weld signs in it, in order. One of plain letters and marks (`Y`, `=`, `[M]`) is a sign
    /// only where it is all of its line or group line, and is text elsewhere.
    #[must_use]
    pub fn welds(&self) -> Vec<WeldSign> {
        let mut out = Vec::new();
        for line in &self.0 {
            for piece in line {
                match piece {
                    Piece::Text(text) => signs(text, line.len() == 1, &mut out),
                    Piece::Group(lines) | Piece::Fraction(lines) => {
                        for line in lines {
                            signs(line, true, &mut out);
                        }
                    }
                }
            }
        }
        out
    }

    fn parse(text: &str) -> Result<Self, SymbolError> {
        if text.is_empty() {
            return Ok(Self::default());
        }
        let mut lines = vec![Vec::new()];
        // The delimiter that opened a group or fraction, and its lines so far.
        let mut open: Option<(char, Vec<String>)> = None;
        let mut plain = String::new();
        for token in Tokens(text) {
            match (token, &mut open) {
                (Token::Text(c), None) => plain.push(c),
                (Token::Text(c), Some((_, held))) => {
                    if let Some(last) = held.last_mut() {
                        last.push(c);
                    }
                }
                (Token::Mark('n'), Some((_, held))) => held.push(String::new()),
                (Token::Mark(mark), None) => {
                    if !plain.is_empty()
                        && let Some(line) = lines.last_mut()
                    {
                        line.push(Piece::Text(core::mem::take(&mut plain)));
                    }
                    match mark {
                        'n' => lines.push(Vec::new()),
                        'u' | 'v' => open = Some((mark, vec![String::new()])),
                        _ => return Err(SymbolError::Zones),
                    }
                }
                (Token::Mark(mark), Some((opened, held))) => {
                    if mark != *opened {
                        return Err(SymbolError::Unclosed);
                    }
                    let held = core::mem::take(held);
                    if let Some(line) = lines.last_mut() {
                        line.push(match mark {
                            'v' => Piece::Fraction(held),
                            _ => Piece::Group(held),
                        });
                    }
                    open = None;
                }
            }
        }
        if open.is_some() {
            return Err(SymbolError::Unclosed);
        }
        if !plain.is_empty()
            && let Some(line) = lines.last_mut()
        {
            line.push(Piece::Text(plain));
        }
        Ok(Self(lines))
    }

    fn write(&self, out: &mut String) {
        for (k, line) in self.0.iter().enumerate() {
            if k > 0 {
                out.push_str("\\n");
            }
            for piece in line {
                let (mark, lines) = match piece {
                    Piece::Text(text) => {
                        out.push_str(text);
                        continue;
                    }
                    Piece::Group(lines) => ("\\u", lines),
                    Piece::Fraction(lines) => ("\\v", lines),
                };
                out.push_str(mark);
                out.push_str(&lines.join("\\n"));
                out.push_str(mark);
            }
        }
    }
}

/// The weld signs in `text`, which may be the `whole` of its line, added to `out`.
fn signs(text: &str, whole: bool, out: &mut Vec<WeldSign>) {
    let is_all = |s: &&WeldSign| whole && s.text == text.trim();
    if let Some(all) = WELD_SIGNS.iter().find(is_all) {
        out.push(*all);
        return;
    }
    let mut rest = text;
    while let Some(c) = rest.chars().next() {
        let found = WELD_SIGNS
            .iter()
            .find(|s| !s.text.is_ascii() && rest.starts_with(s.text));
        out.extend(found);
        let used = found.map_or_else(|| c.len_utf8(), |s| s.text.len());
        rest = rest.get(used..).unwrap_or("");
    }
}

/// A line as plain text, its pieces `apart` by a space or as they stand.
fn line_text(line: &[Piece], apart: bool) -> String {
    let mut out = String::new();
    for (k, piece) in line.iter().enumerate() {
        if apart && k > 0 {
            out.push(' ');
        }
        match piece {
            Piece::Text(text) => out.push_str(text),
            Piece::Group(lines) | Piece::Fraction(lines) => out.push_str(&lines.join("/")),
        }
    }
    out
}

/// What it says as plain text: its lines, those of a group and the sides of a fraction parted by
/// `/`.
impl fmt::Display for Zone {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for (k, line) in self.0.iter().enumerate() {
            if k > 0 {
                f.write_str("\n")?;
            }
            f.write_str(&line_text(line, false))?;
        }
        Ok(())
    }
}

/// The parts of a text between its `\w`.
struct Compartments<'a>(Option<&'a str>);

impl<'a> Iterator for Compartments<'a> {
    type Item = &'a str;

    fn next(&mut self) -> Option<&'a str> {
        let text = self.0?;
        let (part, rest) = match text.split_once("\\w") {
            Some((part, rest)) => (part, Some(rest)),
            None => (text, None),
        };
        self.0 = rest;
        Some(part)
    }
}

/// A character of a zone, or the letter of a delimiter.
enum Token {
    Text(char),
    Mark(char),
}

/// The tokens of a zone. A backslash before another letter is itself: the specification draws
/// some welds with it (`\/`).
struct Tokens<'a>(&'a str);

impl Iterator for Tokens<'_> {
    type Item = Token;

    fn next(&mut self) -> Option<Token> {
        let mut chars = self.0.chars();
        let c = chars.next()?;
        let after = chars.as_str();
        let mark = chars.next().filter(|m| matches!(m, 'n' | 'u' | 'v' | 'x'));
        let (token, rest) = match (c, mark) {
            ('\\', Some(mark)) => (Token::Mark(mark), chars.as_str()),
            ('\n', _) => (Token::Mark('n'), after),
            _ => (Token::Text(c), after),
        };
        self.0 = rest;
        Some(token)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn surface(text: &str) -> SurfaceTexture {
        match Symbol::parse(text) {
            Ok(Symbol::Surface(s)) => s,
            other => panic!("{text}: {other:?}"),
        }
    }

    fn weld(text: &str) -> Weld {
        match Symbol::parse(text) {
            Ok(Symbol::Weld(w)) => w,
            other => panic!("{text}: {other:?}"),
        }
    }

    fn says(zones: &[Zone]) -> Vec<String> {
        zones.iter().map(ToString::to_string).collect()
    }

    fn text(t: &str) -> Piece {
        Piece::Text(t.to_owned())
    }

    /// The example of section 7.1: zones 1 and 2 blank, the method, the parameters and a lay.
    #[test]
    fn a_surface_texture_is_read_into_its_zones() {
        let s = surface(r"SRFMRR\w\w\wTURN\w0.8 / Ra 3.2\n⏊ 2.5 / Wt 0.8");
        assert_eq!(
            s.designator,
            Some(Designator {
                process: Process::RemovalRequired,
                extent: Extent::Unstated
            })
        );
        assert_eq!(
            says(&s.zones),
            ["", "", "TURN", "0.8 / Ra 3.2\n⏊ 2.5 / Wt 0.8"]
        );
        assert_eq!(s.method(), &Zone::new("TURN"));
        assert_eq!(s.lay(), Some(Lay::Perpendicular));
        // Section 7.2: two lines in zone 1.
        let s = surface(r"SRF\w1.6\n0.8\w\w\w0.8");
        assert_eq!(s.designator, None);
        assert_eq!(s.zones, ["1.6\n0.8", "", "", "0.8"].map(Zone::new));
        assert_eq!(s.lay(), None);
        assert_eq!(surface("SRF"), SurfaceTexture::default());
    }

    /// Section 4.2: groups in zone 4, the lay between them.
    #[test]
    fn a_group_keeps_its_lines_together() {
        let s = surface(r"SRFMRRN\w\w\wTURN\w\u0.8/Ra0.4\u\nX\u2.5/Rt 0.8\u");
        let group = |t: &str| Piece::Group(vec![t.to_owned()]);
        assert_eq!(
            s.parameters().0,
            [
                vec![group("0.8/Ra0.4")],
                vec![text("X"), group("2.5/Rt 0.8")]
            ]
        );
        assert_eq!(s.lay(), Some(Lay::Angular));
        let w = weld(r"WLD\w\w\uG\n⌢\n10°\n5\/\u\w\u|/−\u");
        assert_eq!(
            w.other_side().0,
            [[Piece::Group(
                ["G", "⌢", "10°", r"5\/"].map(str::to_owned).to_vec()
            )]]
        );
        assert_eq!(w.arrow_side().to_string(), "|/−");
        let w = weld(r"WLD\w\w\w\v3\n16\v⌄");
        let side = Piece::Fraction(vec!["3".to_owned(), "16".to_owned()]);
        assert_eq!(w.arrow_side().0, [[side, text("⌄")]]);
    }

    /// Sections 7.4 and 7.5: each process with each extent.
    #[test]
    fn every_designator_reads_and_writes() {
        for (process, letters) in PROCESSES {
            for (extent, suffix) in [
                (Extent::Unstated, ""),
                (Extent::There, "N"),
                (Extent::AllAround, "A"),
                (Extent::AllOver, "AOS"),
            ] {
                let s = surface(&format!("SRF{letters}{suffix}"));
                assert_eq!(s.designator, Some(Designator { process, extent }));
                let again = Symbol::Surface(s).text().unwrap();
                assert_eq!(
                    again,
                    format!("SRF{}{suffix}", letters.replace("MMR", "MRR"))
                );
            }
        }
        let text = |t: &str| Symbol::parse(t).unwrap().text().unwrap();
        assert_eq!(text(r"SRFMMR\w\w"), r"SRFMRR\w\w");
        assert_eq!(text(r"SRFAPAAOS\w\w\w\w0.8"), r"SRFAPAAOS\w\w\w\w0.8");
    }

    /// Section 7.6: every lay, first on the second line of zone 4.
    #[test]
    fn every_lay_is_read() {
        for (lay, letters) in LAYS {
            assert_eq!(
                surface(&format!(r"SRF\w\w\w\w\n{letters}")).lay(),
                Some(lay)
            );
        }
        assert_eq!(surface(r"SRF\w\w\w\w\nPRX 1").lay(), None);
        assert_eq!(surface(r"SRF\w\w\w\wR").lay(), None);
    }

    /// Sections 8.1 to 8.6: the zones, the three letters and which side the arrow is on.
    #[test]
    fn a_weld_is_read_into_its_zones_and_sides() {
        let w = weld(r"WLD\w\w▭\w⌄\n3/16\n45°\w3G");
        assert_eq!(says(&w.zones), ["", "▭", "⌄\n3/16\n45°", "3G"]);
        assert_eq!(w.arrow_side(), &Zone::new("⌄\n3/16\n45°"));
        assert_eq!(w.other_side(), &Zone::new("▭"));
        assert_eq!(w.tail(), &Zone::new("3G"));
        let letters = |w: &Weld| (w.field, w.all_around, w.reversed);
        assert_eq!(letters(&w), (false, false, false));
        assert_eq!(letters(&weld(r"WLDFNN\w\w\w⩗")), (true, false, false));
        assert_eq!(letters(&weld(r"WLDFAN\w\w\w◺")), (true, true, false));
        let w = weld(r"WLDNNR\w\wA\wB");
        assert_eq!(letters(&w), (false, false, true));
        assert_eq!(w.arrow_side(), &Zone::new("A"));
        assert_eq!(w.other_side(), &Zone::new("B"));
        assert!(weld("WLDR").reversed);
    }

    /// The examples of section 8.9 that keep to the specification's own rules read, and write
    /// as they are.
    #[test]
    fn the_specifications_welds_write_as_they_were_read() {
        for t in [
            r"SRFMRR\w\w\w\0.8 / Ra 1.6 / n=3",
            r"SRFMRRN\w1.6\n0.8\w\w0.8",
            r"SRFAPA",
            r"WLD\w\w▭\w⌄\n3/16\n45°\w3G",
            r"WLDR\w\w",
            r"WLDFNN\w\w\w⩗",
            r"WLDNNN\w\w\u1°\n◞◟\u\w‖",
            r"WLDNNN\w\w\u5°\n◝◜\u\w|◜",
            r"WLDNNN\w\w\u7°\n⦀\u",
            r"WLDNNN\w\w\w\u◯\n8°\u",
            r"WLDNNN\w\w\uG\n◠\n10°\n5\n\_/\u\w\u|\\n―\u",
            r"WLDNNN\w\wa4\u12°\n⌯\u",
            r"WLDNNN\w\w\u17°\n/\u⍜\w◠◠",
            r"WLDFNN\w\w\ua4\nc7\u\uC\n23.1°\n6\n◡\n◣\n|◜\uAAA\w\ud8\ns2\u\u\n◣\n⋏\n23.2\n5°\nR\uBBB\w\uline1\nline2\u",
            r"WLDFAN\w\wc1\u―\n14°\nⓍ\u\w◠◠\wtext",
        ] {
            assert_eq!(Symbol::parse(t).unwrap().text().unwrap(), t);
        }
        // The backslash of example 10 is the weld's own, before a line break.
        let w = weld(r"WLDNNN\w\w\w\u|\\n―\u");
        assert_eq!(
            w.arrow_side().0,
            [[Piece::Group(vec![r"|\".to_owned(), "―".to_owned()])]]
        );
    }

    /// A line break of the file is one of the text.
    #[test]
    fn a_line_break_is_a_new_line() {
        let written = r"SRFAPAN\w1.6\n0.8\w\w\w0.8\nM";
        let broken = "SRFAPAN\\w1.6\n0.8\\w\\w\\w0.8\nM";
        assert_eq!(Symbol::parse(broken), Symbol::parse(written));
    }

    #[test]
    fn what_is_no_symbol_is_refused_with_a_cause() {
        for (t, why) in [
            ("", SymbolError::NotASymbol),
            ("SURFACE", SymbolError::NotASymbol),
            (r"FCF\w⏊\w.010\wA", SymbolError::NotASymbol),
            ("SRF 3.2 all over", SymbolError::NotASymbol),
            ("WLDs are below", SymbolError::NotASymbol),
            ("SRFACE", SymbolError::Designator),
            ("SRFMRRX", SymbolError::Designator),
            ("SRFN", SymbolError::Designator),
            ("WLDF", SymbolError::Designator),
            ("WLDNFN", SymbolError::Designator),
            (r"SRF\w1\w2\w3\w4\w5", SymbolError::Zones),
            (r"SRF\w1\x\nDTM\wA", SymbolError::Zones),
            (r"WLDNNN\w\w\w\u◯\n18°u◡◡", SymbolError::Unclosed),
            (r"WLD\w\u1\v2\u", SymbolError::Unclosed),
        ] {
            assert_eq!(Symbol::parse(t), Err(why), "{t}");
        }
    }

    /// A symbol whose text would read back as another is refused, not written.
    #[test]
    fn a_piece_that_would_not_read_back_is_refused() {
        let with = |zone: Zone| {
            let zones = vec![Zone::default(), Zone::default(), zone];
            Symbol::Weld(Weld {
                zones,
                ..Weld::default()
            })
            .text()
        };
        for bad in [
            Zone::new(r"a\wb"),
            Zone::new(r"a\n"),
            Zone(vec![vec![text("")]]),
            Zone(vec![vec![text("a"), text("b")]]),
            Zone(vec![vec![Piece::Group(vec![])]]),
            Zone(vec![vec![]]),
            Zone(vec![vec![Piece::Group(vec!["a\nb".to_owned()])]]),
            Zone(vec![vec![text("a\\"), Piece::Group(vec!["b".to_owned()])]]),
        ] {
            let got = with(bad.clone());
            let kept = got.as_ref().ok().map(|t| weld(t).zones[2].clone());
            assert!(
                got == Err(SymbolError::Piece) || kept == Some(bad.clone()),
                "{bad:?}: {got:?}"
            );
        }
        assert_eq!(with(Zone::new(r"a\wb")), Err(SymbolError::Piece));
        assert_eq!(with(Zone(vec![vec![]])), Err(SymbolError::Piece));
        assert_eq!(with(Zone::new("a/b\nc")).unwrap(), r"WLD\w\w\wa/b\nc");
    }

    /// Any text of the delimiters and letters reads or is refused, and what reads and writes
    /// reads back the same.
    #[test]
    fn any_text_reads_or_is_refused() {
        const PIECES: [&str; 14] = [
            r"\w", r"\n", r"\u", r"\v", r"\x", "\\", "/", "R", " ", "0.8", "◺", "\n", "N", "SRF",
        ];
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = |n: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            usize::try_from(state % n as u64).unwrap()
        };
        let mut read = 0;
        for _ in 0..50_000 {
            let mut t = ["SRF", "WLD", "SRFMRR", "WLDFAR", ""][next(5)].to_owned();
            for _ in 0..next(12) {
                t += PIECES[next(PIECES.len())];
            }
            if let Ok(symbol) = Symbol::parse(&t) {
                read += 1;
                if let Symbol::Surface(s) = &symbol {
                    let _ = (s.values(), s.method(), s.lay());
                }
                let _ = (says(match &symbol {
                    Symbol::Surface(s) => &s.zones,
                    Symbol::Weld(w) => &w.zones,
                }),);
                let again = symbol.text().unwrap_or_else(|e| panic!("{t}: {e}"));
                assert_eq!(Symbol::parse(&again), Ok(symbol), "{t} {again}");
            }
        }
        assert!(read > 5_000, "{read}");
    }

    /// The specification's section 7.4: removal required, a cut-off of 0.8, an Ra of 1.6 and 3
    /// sampling lengths; and any process with no values.
    #[test]
    fn the_parameters_of_a_surface_are_taken_apart() {
        let written = r"SRFMRR\w\w\w\0.8 / Ra 1.6 / n=3";
        let s = surface(written);
        assert_eq!(s.designator.unwrap().process, Process::RemovalRequired);
        let ra = Parameter {
            cut_off: Some(0.8),
            name: "Ra".to_owned(),
            value: Some(1.6),
            count: Some(3),
            lay: None,
        };
        assert_eq!(s.values(), [Some(ra.clone())]);
        assert_eq!(s.method(), &Zone::default());
        assert_eq!(Symbol::Surface(s).text().unwrap(), written);
        let any = surface("SRFAPA");
        assert_eq!(any.designator.unwrap().process, Process::Any);
        assert_eq!((any.values(), any.lay()), (vec![], None));

        let s = surface(r"SRFMRRN\w\w\wTURN\w\u0.8/Ra0.4\u\nX\u2.5/Rt 0.8\u");
        let more = |lay, cut_off: f64, name: &str, value: f64| {
            Some(Parameter {
                lay,
                cut_off: Some(cut_off),
                name: name.to_owned(),
                value: Some(value),
                count: None,
            })
        };
        assert_eq!(s.method(), &Zone::new("TURN"));
        assert_eq!(
            s.values(),
            [
                more(None, 0.8, "Ra", 0.4),
                more(Some(Lay::Angular), 2.5, "Rt", 0.8)
            ]
        );
        let s = surface(r"SRFMRR\w\w\wTURN\w0.8 / Ra 3.2\n⏊ 2.5 / Wt 0,8");
        assert_eq!(
            s.values(),
            [
                more(None, 0.8, "Ra", 3.2),
                more(Some(Lay::Perpendicular), 2.5, "Wt", 0.8)
            ]
        );
        let s = surface(r"SRF\w\w\w\w\nM");
        assert_eq!(
            s.values()[0].as_ref().unwrap().lay,
            Some(Lay::MultiDirectional)
        );
    }

    /// Nothing is guessed: a line of another form is said not to be understood, and stays in its
    /// zone; a method in the last of three zones is no parameter.
    #[test]
    fn a_parameter_of_another_form_is_not_understood() {
        for line in [
            "0.8",
            "1.6 max",
            "Ra",
            "Ra max 1.6",
            "Ra 1.6 / 3",
            "Ra 1.6 / n=3 / x",
            "Ra -1",
            "Ra inf",
            "Ra 1e3",
            "0.8 / 0.4",
            "Q 3",
            "n=3",
            "Ra 1.6 / n=+3",
            "GRIND",
        ] {
            let s = surface(&format!(r"SRF\w\w\w\w{line}"));
            assert_eq!(s.values(), [None], "{line}");
            assert_eq!(s.parameters().to_string(), line);
        }
        let s = surface(r"SRFMRR\w\w\wGRIND");
        assert_eq!(s.method(), &Zone::new("GRIND"));
        assert_eq!((s.parameters(), s.values()), (&Zone::default(), vec![]));
    }

    /// Every sign of section 8.8 is found alone, and those that are no plain letters beside a
    /// size; `⩗` is the table's bevel butt.
    #[test]
    fn weld_signs_are_named_as_the_table_has_them() {
        for sign in WELD_SIGNS {
            assert_eq!(Zone::new(sign.text).welds(), [sign]);
            let beside = Zone::new(&format!("a4 {}2", sign.text)).welds();
            if sign.text.is_ascii() {
                assert_eq!(beside, []);
            } else {
                assert_eq!(beside, [sign]);
            }
        }
        let w = weld(r"WLDFNN\w\w\w⩗");
        assert_eq!((w.field, w.all_around, w.reversed), (true, false, false));
        let names = |z: &Zone| z.welds().iter().map(|s| s.name).collect::<Vec<_>>();
        assert_eq!(names(w.arrow_side()), ["Bevel Butt"]);
        assert_eq!(names(w.other_side()), Vec::<&str>::new());
        let w = weld(r"WLDNNN\w\w\uG\n⌢\n10°\n5\n\/\u\w\u|◜\n―\u");
        assert_eq!(names(w.other_side()), ["Convex", "Steep-flanked V Butt"]);
        assert_eq!(names(w.arrow_side()), ["Flare Bevel"]);
    }
}
