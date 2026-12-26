// Written for solidcorex. Apache-2.0.
//! Test points (PF5896): the committed list of named points of a case, `cases/<case>.points`,
//! and the check CI runs over every point of every published case.
//!
//! A point is a *whole* point of the case's parameter space (every parameter's value, defaults
//! written out), a name, a note, the row (`PFxxxx`) it stands for where it stands for a known
//! bug, a cause signature (PF5894's, kept as an opaque token) and what is expected of it:
//!
//! - the pin's recorded answer ([`Answer`]: outcome, validity, volume, area, counts as
//!   information), taken at
//!   the pin commit the file's `pin` line names and refreshed on a repin
//!   (`scx-lab-pin points refresh`);
//! - scx's expected outcome ([`Expect`]): it `match`es the pin; it is `ahead` (scx builds a
//!   valid body where the pin refuses or is invalid: a pin bug, docs/12); it builds a derived
//!   `truth` the pin misses (a docs/12 entry, PF6093); or it is `known`: an open row owns the
//!   point, and scx's answer is recorded, not approved.
//!
//! [`check`] runs a point on scx and judges it ([`Status`]). A regression fails, and so does a
//! known refusal or invalid body that is now a valid one, matching the pin or ahead of it
//! ([`Status::Fixed`]), until the file is updated (`scx-lab points adopt`), so a fix is
//! credited and recorded in the commit that makes it. A known point that records a valid body
//! is never adopted (PF7099): agreeing with the pin says nothing of a body already judged
//! wrong or open, so a changed one fails until a person judges it and edits the file.
//!
//! The file, line by line (a `#` line is a comment, blank lines and indentation are free):
//!
//! ```text
//! points 1
//! pin 6b3886e7c2
//!
//! point seam_near_corner
//!   note The seam 90% of the way to a corner.
//!   row PF5896
//!   signature round_refused_by_pin
//!   mode sample
//!   param cross face_near_corner
//!   param w 6.0
//!   pin {"area":..,"faces":..,"outcome":"clean","rank":4,"volume":..}
//!   expect ahead
//! ```
//!
//! A `known` point adds the row (`row`, required) and scx's recorded answer:
//! `expect known` then `scx {...}`. It is one of two things, and its note is to say which:
//!
//! - **a measured failure**: scx refuses what can be built, its body fails the check, or its
//!   volume is off one derived from the construction (the note gives both figures);
//! - **an open truth question**: scx builds a valid body and nothing derived says it is wrong. The
//!   right volume is not derived yet. A difference from the pin is not a failure by itself.
//!
//! A note written or changed says "failure" (or "fails") or "open question" in so many words.
//!
//! `runs full` on a point (after its `mode`) marks it *full runs only* (PF8070): a branch's CI run
//! skips it, main, the merge gates and every run by hand do not ([`Runs`]). It is for the few
//! points that cost the most, and says nothing of what is expected of the point.
//!
//! `pin_wrong SLUG truth V` on a known point says the pin's body is wrong though its own check
//! passes it (PF7108, PF7275): SLUG the docs/12 entry, which holds the pin's figure, V and how V,
//! the true volume (mm^3), was derived outside both kernels; `pin_wrong SLUG refuse` where nothing
//! is to be built. The point is scx's gap, not a body only the pin builds, and a valid body of
//! scx's there is judged by hand, never adopted for agreeing with the pin. With `truth V` it may
//! also stand where the pin refuses what can be built (PF6877): a valid body of scx's there is
//! then held against V by hand, not adopted as ahead of the pin.
//!
//! A point with evidence against a kernel's body says how it was judged (PF7075): `wrong scx`,
//! `wrong pin` or `wrong scx pin` where the body is known to be the wrong solid, from the note,
//! its row or the docs/12 entry it names; `undecided` with the same words where nobody knows
//! whether it is right. `pin_wrong` judges the pin's body already, so neither line names the pin
//! beside it. [`passing`] reads all three to say which kernel passes at the point, and an answer that changes under a judgement becomes `undecided` ([`set_pin`], [`adopt`]).
//!
//! A `truth` point (PF6093) is for where both kernels may build but the pin is wrong, and the
//! right answer is derived from the construction: `expect truth V tol T bug SLUG`, V the true
//! volume (mm^3), T the allowance (mm^3, above 0: the derivation's own convergence and scx's
//! resolution), SLUG the docs/12 entry of the pin's miss. The derivation (its method, script
//! and figures) is written in the point's note. It holds only while scx's valid body is within
//! T of V; the pin's distance from V is reported and never fails the point, and the pin
//! reaching V is reported as the time to review the docs/12 entry (one volume does not
//! retire an entry that names other cases).
//!
//! A `free` point (PF7097) is for a corner whose shape is free, so that no one volume is right
//! (a six-sided corner patch, D104), and whose tangency is not. `expect free tol T`, T an
//! allowance (mm^3). The case's script states the tangency (`expect(out, #{ smooth: .. })`,
//! [`crate::case::SmoothNear`]). The point holds while scx's body is valid, that gate was run
//! on it and held (a script without the gate fails the point), and its volume is within T of
//! the pin's. T is a coarse comparison, not a truth: it neither certifies the rest of the body
//! nor says which kernel is right, and errors can cancel in it. The point says nothing of the
//! pin's corner, so it is counted neither ahead of the pin nor a failure. The note says where
//! T comes from.
//!
//! A `refused` point (PF6665) is for where nothing is to be built and the pin builds something:
//! `expect refused KIND NAME at NODE bug SLUG`, KIND and NAME the kernel's error that says so (a
//! trim by a tool that only touches the sheet) and NODE the step it is met at, as in a known
//! failure's `scx` line; SLUG the docs/12 entry of the pin's body. It holds only while scx stops
//! at that step by that error (PF6902). `scx-lab points adopt`
//! never rewrites V or T: a known point becomes a truth point by hand, from a derivation. The writer ([`PointFile::to_text`]) is canonical: parsing
//! its text gives the file back and writing that gives the text back.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::Brep;

use crate::case::{Case, NURBS, Point, Value};
use crate::json::Json;
use crate::run::{Mode, ModeReport, VOLUME_ACCURACY};
use crate::script::load;

/// The format's version, the file's first line.
pub const VERSION: u32 = 1;

/// The most points one file holds, and the longest note: bounds on what is read.
pub const MOST_POINTS: usize = 256;
const MOST_NOTE: usize = 400;

/// The relative gap two volumes (or two areas) may differ by and still be one answer: 1e-4.
/// The kernels integrate to 1e-10 ([`crate::run`]) and the pin keeps its bodies to a
/// tolerance of 1e-5 mm. Measured at the published cases' points (PF5896, pin 6b3886e7c2) the
/// two agree on a volume to 1.6e-7 of it at the worst and on an area to 3.5e-5 (a small
/// square box's corner round), most points to 1e-9; the allowance is three times the worst
/// and still fails a missing or wrong blend, which moves a volume by 5e-4 of it
/// (`sphere_box` with and without its round). Counts are not compared: the pin splits
/// edges and faces its own way (13 faces against scx's 11 on the same body), a difference the
/// bodies' comparison (`scx-lab-pin run`) reports; they are recorded for information.
pub const MEASURE_GAP: f64 = 1e-4;

/// One kernel's answer at a point: what a point's pin line and known-failure line record.
#[derive(Debug, Clone, PartialEq)]
pub struct Answer {
    /// 0 not made, 1 invalid, 2 differs (scx's own expectations unmet), 3 warned, 4 clean.
    /// The pin's are 0, 1, 2 (only how two shapes stand, [`crate::apart`]) and 4.
    pub rank: u8,
    /// The outcome's name: "clean", "warned", "differs", "stands_otherwise", "invalid", or the error's
    /// name.
    pub outcome: String,
    /// Where it was not made: the node, the error's kind and its name.
    pub not_made: Option<(usize, String, String)>,
    /// The shown body's volume.
    pub volume: Option<f64>,
    /// The shown body's boundary area.
    pub area: Option<f64>,
    /// The shown body's faces, edges and vertices.
    pub counts: Option<[usize; 3]>,
    /// The script states a tangency gate for the shown shape ([`crate::case::SmoothNear`]) and
    /// it held (PF7097): what a `free` point rests on. The pin's side judges none.
    pub smooth: bool,
}

impl Answer {
    /// scx's answer from a mode's report.
    #[must_use]
    pub fn of_scx(m: &ModeReport) -> Self {
        Self {
            rank: m.outcome.rank,
            outcome: m.outcome.name.clone(),
            not_made: m
                .not_made
                .as_ref()
                .map(|n| (n.node, n.kind.clone(), n.name.clone())),
            volume: m.volume.map(|v| v.0),
            area: m.area.map(|a| a.0),
            counts: m.counts,
            smooth: m.smooth == Some(true),
        }
    }

    /// Whether a valid body was made (warned or clean).
    #[must_use]
    pub const fn valid(&self) -> bool {
        self.rank >= 3
    }

    /// The answer as one JSON object.
    #[must_use]
    pub fn json(&self) -> Json {
        let mut j = Json::obj()
            .with("outcome", self.outcome.as_str())
            .with("rank", u64::from(self.rank))
            .with("volume", self.volume)
            .with("area", self.area);
        if let Some((node, kind, name)) = &self.not_made {
            j = j
                .with("node", *node)
                .with("kind", kind.as_str())
                .with("name", name.as_str());
        }
        if let Some([f, e, v]) = self.counts {
            j = j.with("faces", f).with("edges", e).with("vertices", v);
        }
        if self.smooth {
            j = j.with("smooth", true);
        }
        j
    }

    /// An answer from its JSON object.
    ///
    /// # Errors
    ///
    /// What is missing or not of its type.
    pub fn from_json(j: &Json) -> Result<Self, String> {
        let text = |k: &str| {
            j.get(k)
                .and_then(Json::text)
                .map(str::to_string)
                .ok_or_else(|| format!("answer: no \"{k}\" text"))
        };
        let count = |k: &str| j.get(k).and_then(Json::count);
        let rank = count("rank")
            .and_then(|r| u8::try_from(r).ok())
            .filter(|r| *r <= 4)
            .ok_or("answer: \"rank\" is 0 to 4")?;
        let not_made = match (count("node"), j.get("kind"), j.get("name")) {
            (Some(n), Some(k), Some(name)) => Some((
                n,
                k.text().ok_or("answer: \"kind\" is text")?.to_string(),
                name.text().ok_or("answer: \"name\" is text")?.to_string(),
            )),
            (None, None, None) => None,
            _ => return Err("answer: \"node\", \"kind\" and \"name\" come together".to_string()),
        };
        let counts = match (count("faces"), count("edges"), count("vertices")) {
            (Some(f), Some(e), Some(v)) => Some([f, e, v]),
            (None, None, None) => None,
            _ => return Err("answer: \"faces\", \"edges\" and \"vertices\" come together".into()),
        };
        let num = |k: &str| match j.get(k) {
            None | Some(Json::Null) => Ok(None),
            Some(v) => v
                .num()
                .filter(|x| x.is_finite())
                .map(Some)
                .ok_or_else(|| format!("answer: \"{k}\" is a number")),
        };
        Ok(Self {
            rank,
            outcome: text("outcome")?,
            not_made,
            volume: num("volume")?,
            area: num("area")?,
            counts,
            smooth: matches!(j.get("smooth"), Some(Json::Bool(true))),
        })
    }
}

/// How far two answers agree.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Agreement {
    /// The same answer: both not made, both invalid, or both made and valid with the same
    /// volume and area (to [`MEASURE_GAP`]; counts are information).
    Match,
    /// scx made a valid body and the pin did not (not made, or invalid).
    Ahead,
    /// Anything else, in words.
    Differ(String),
}

/// Whether `a` is `b` to the lab's measures: within [`MEASURE_GAP`] of `b`'s magnitude.
fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= MEASURE_GAP * b.abs()
}

/// The lab's own refusal of a side (`lab_*`: a selection that found nothing or could not be
/// read, an operand not built by the lab, ...), not a kernel's answer.
fn lab_refusal(a: &Answer) -> Option<&str> {
    a.not_made
        .as_ref()
        .map(|(_, _, name)| name.as_str())
        .filter(|name| name.starts_with("lab_"))
}

/// Compares scx's answer with the pin's. A side the lab itself refused (`lab_*`) is no
/// kernel's answer: it matches only the same lab refusal on the other side and never makes
/// the other side `ahead` (lab-rotate-edges-1).
#[must_use]
pub fn agreement(scx: &Answer, pin: &Answer) -> Agreement {
    match (lab_refusal(scx), lab_refusal(pin)) {
        (None, None) => {}
        (Some(a), Some(b)) if a == b => return Agreement::Match,
        (a, b) => {
            return Agreement::Differ(format!(
                "a lab refusal is no kernel answer: scx {}, the pin {}",
                a.unwrap_or(&scx.outcome),
                b.unwrap_or(&pin.outcome)
            ));
        }
    }
    match (scx.valid(), pin.valid()) {
        (false, true) => Agreement::Differ(format!(
            "scx: {} (rank {}), the pin made a valid body",
            scx.outcome, scx.rank
        )),
        (true, false) => Agreement::Ahead,
        (false, false) => {
            // neither made a valid body: the same kind of not-valid (refused or invalid). A body
            // that is not as the script says (rank 2) agrees with nothing: a miss both share is
            // no success (review 1323T)
            if scx.rank == pin.rank && scx.rank < 2 {
                Agreement::Match
            } else {
                Agreement::Differ(format!(
                    "scx: {} (rank {}), the pin: {} (rank {})",
                    scx.outcome, scx.rank, pin.outcome, pin.rank
                ))
            }
        }
        (true, true) => {
            for (what, a, b) in [
                ("volume", scx.volume, pin.volume),
                ("area", scx.area, pin.area),
            ] {
                match (a, b) {
                    (Some(a), Some(b)) if near(a, b) => {}
                    _ => {
                        return Agreement::Differ(format!(
                            "{what}: scx {a:?}, the pin {b:?} (the allowance is {MEASURE_GAP} of the pin's)"
                        ));
                    }
                }
            }
            Agreement::Match
        }
    }
}

/// What a point expects of scx.
#[derive(Debug, Clone, PartialEq)]
pub enum Expect {
    /// scx's answer matches the pin's.
    Match,
    /// scx builds a valid body where the pin does not (a pin bug).
    Ahead,
    /// Owned by the point's open row: scx's answer is this one, recorded and not approved.
    /// Either a measured failure (against a derived truth, usually one the pin does not share;
    /// where the pin refuses too, scx's refusal of what could be built, a beyond-pin row), or
    /// an open truth question: a valid body nothing derived yet says is right or wrong. The
    /// point's note is to say which.
    Known(Answer),
    /// Both may build but the pin is wrong (a docs/12 entry), and scx builds a derived truth
    /// (PF6093): scx's valid body must be within the truth's allowance of its volume. The
    /// pin's miss is reported, never failed; the pin reaching the truth is reported too, so
    /// the docs/12 entry is due for review.
    Truth(Truth),
    /// A corner whose shape is free ([`Free`]): scx builds a valid body, its corner tangent.
    Free(Free),
    /// Nothing is to be built: scx refuses, by the name that says why, where the pin builds a
    /// body (a docs/12 entry, PF6665).
    Refused(Refused),
}

impl Expect {
    /// Its word in the file.
    #[must_use]
    pub const fn word(&self) -> &'static str {
        match self {
            Self::Match => "match",
            Self::Ahead => "ahead",
            Self::Known(_) => "known",
            Self::Truth(_) => "truth",
            Self::Free(_) => "free",
            Self::Refused(_) => "refused",
        }
    }

    /// Its line in the file after `expect `: the word, and a truth's or a refusal's words.
    #[must_use]
    pub fn line(&self) -> String {
        match self {
            Self::Truth(t) => format!("truth {}", t.words()),
            Self::Free(f) => format!("free {}", f.words()),
            Self::Refused(r) => format!("refused {}", r.words()),
            _ => self.word().to_string(),
        }
    }
}

/// A free corner a point expects of scx (PF7097, the module's docs). In the file:
/// `expect free tol T`, written by hand.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Free {
    /// How far scx's volume may be from the pin's (mm^3).
    pub tol: f64,
}

impl Free {
    /// Its words after `expect free `.
    #[must_use]
    pub fn words(&self) -> String {
        format!("tol {}", self.tol)
    }

    /// The words after `expect free `: `tol T`, T above 0.
    fn parse(rest: &str) -> Option<Self> {
        let w: Vec<&str> = rest.split_whitespace().collect();
        let ["tol", tol] = w.as_slice() else {
            return None;
        };
        tol.parse::<f64>()
            .ok()
            .filter(|t| t.is_finite() && *t > 0.0)
            .map(|tol| Self { tol })
    }

    /// Whether scx's body holds beside the pin's: valid, its script's tangency gate run on it
    /// and held, and its volume within the allowance of the pin's.
    #[must_use]
    pub fn holds(&self, scx: &Answer, pin: &Answer) -> bool {
        scx.valid()
            && scx.smooth
            && matches!((scx.volume, pin.volume), (Some(a), Some(b)) if (a - b).abs() <= self.tol)
    }

    /// The comparison in one line.
    #[must_use]
    pub fn report(&self, scx: &Answer, pin: &Answer) -> String {
        let apart = match (scx.volume, pin.volume) {
            (Some(a), Some(b)) => format!("{:+.6} mm^3 from the pin's", a - b),
            _ => "a volume missing".to_string(),
        };
        format!(
            "free corner: scx {}, {}, {apart} (allowed {})",
            describe(scx),
            if scx.smooth {
                "tangent"
            } else {
                "no tangency gate held on it"
            },
            self.tol
        )
    }
}

/// A refusal a point expects of scx (PF6665): the kernel's own name for why nothing is built,
/// and the docs/12 entry of the body the pin builds instead. In the file:
/// `expect refused KIND NAME at NODE bug SLUG`, written by hand.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Refused {
    /// The error's kind ("refused", "unsupported", ...).
    pub kind: String,
    /// The refusal's name.
    pub name: String,
    /// The node that refuses.
    pub node: usize,
    /// The docs/12 slug of the pin's body.
    pub bug: String,
}

impl Refused {
    /// Its words after `expect refused `.
    #[must_use]
    pub fn words(&self) -> String {
        format!("{} bug {}", self.error(), self.bug)
    }

    /// The error it is and where: `KIND NAME at NODE`.
    fn error(&self) -> String {
        format!("{} {} at {}", self.kind, self.name, self.node)
    }

    /// The words after `expect refused `: `KIND NAME at NODE bug SLUG`, NAME a kernel's (not `lab_*`, the
    /// lab's own).
    fn parse(rest: &str) -> Option<Self> {
        let w: Vec<&str> = rest.split_whitespace().collect();
        let [kind, name, "at", node, "bug", slug] = w.as_slice() else {
            return None;
        };
        // As it is written back: no sign, no leading zero.
        let at = node.parse::<usize>().ok()?;
        let ok = at.to_string() == *node && plain(kind) && plain(name) && plain_slug(slug);
        (ok && !name.starts_with("lab_")).then(|| Self {
            kind: (*kind).to_string(),
            name: (*name).to_string(),
            node: at,
            bug: (*slug).to_string(),
        })
    }

    /// Whether `a` is this refusal: the same error, of the same kind, at the same node.
    #[must_use]
    pub fn holds(&self, a: &Answer) -> bool {
        a.not_made.as_ref().is_some_and(|(node, kind, name)| {
            *node == self.node && *kind == self.kind && *name == self.name
        })
    }

    /// The comparison in one line: what scx and the pin did and, where the pin makes no valid
    /// body either, that the docs/12 entry is due for review.
    #[must_use]
    pub fn report(&self, scx: &Answer, pin: &Answer) -> String {
        format!(
            "nothing to build ({}): scx {}, the pin {}{}",
            self.error(),
            describe(scx),
            describe(pin),
            if pin.valid() {
                format!(" (docs/12 {})", self.bug)
            } else {
                format!("; the pin builds no body now: review docs/12 {}", self.bug)
            }
        )
    }
}

/// A derived truth a point expects of scx (PF6093): the volume `V` the construction gives
/// (its derivation in the point's note: the method and the figures, never a kernel's run), the
/// allowance `tol` (mm^3, absolute, from the derivation's own convergence and scx's resolution)
/// and the docs/12 entry that records the pin's miss. In the file:
/// `expect truth V tol T bug SLUG`. `scx-lab points adopt` never rewrites it: it comes from a
/// derivation, not from a run.
#[derive(Debug, Clone, PartialEq)]
pub struct Truth {
    /// The true volume.
    pub volume: f64,
    /// How far from it a volume may be and still be it.
    pub tol: f64,
    /// The docs/12 slug of the pin's miss.
    pub bug: String,
}

/// Why a pin's body that passes its own check is wrong (PF7275). In the file:
/// `pin_wrong SLUG truth V`, or `pin_wrong SLUG refuse`.
#[derive(Debug, Clone, PartialEq)]
pub struct PinWrong {
    /// The docs/12 entry: the pin's figure, the truth and its derivation.
    pub bug: String,
    /// The true volume (mm^3); `None` where the right answer is to build nothing.
    pub truth: Option<f64>,
}

impl PinWrong {
    /// Its words after `pin_wrong `.
    #[must_use]
    pub fn words(&self) -> String {
        match self.truth {
            Some(v) => format!("{} truth {v}", self.bug),
            None => format!("{} refuse", self.bug),
        }
    }

    /// The words after `pin_wrong `: `SLUG truth V`, V finite, or `SLUG refuse`.
    fn parse(rest: &str) -> Option<Self> {
        let w: Vec<&str> = rest.split_whitespace().collect();
        let (slug, truth) = match w.as_slice() {
            [slug, "refuse"] => (slug, None),
            [slug, "truth", v] => (slug, Some(v.parse::<f64>().ok().filter(|x| x.is_finite())?)),
            _ => return None,
        };
        plain_slug(slug).then(|| Self {
            bug: (*slug).to_string(),
            truth,
        })
    }
}

/// Whose answer reaches a [`Truth`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TruthRight {
    /// scx alone.
    Scx,
    /// The pin alone.
    Pin,
    /// Both.
    Both,
    /// Neither.
    Neither,
}

impl TruthRight {
    /// The words for a report.
    #[must_use]
    pub const fn words(self) -> &'static str {
        match self {
            Self::Scx => "scx is right",
            Self::Pin => "the pin is right",
            Self::Both => "both are right",
            Self::Neither => "neither is right",
        }
    }
}

impl Truth {
    /// Its words after `expect truth `.
    #[must_use]
    pub fn words(&self) -> String {
        format!("{} tol {} bug {}", self.volume, self.tol, self.bug)
    }

    /// The words after `expect truth `: `V tol T bug SLUG`, V finite, T finite and above 0.
    fn parse(rest: &str) -> Option<Self> {
        let w: Vec<&str> = rest.split_whitespace().collect();
        let [v, "tol", t, "bug", slug] = w.as_slice() else {
            return None;
        };
        let volume = v.parse::<f64>().ok().filter(|x| x.is_finite())?;
        let tol = t
            .parse::<f64>()
            .ok()
            .filter(|x| x.is_finite() && *x > 0.0)?;
        plain_slug(slug).then(|| Self {
            volume,
            tol,
            bug: (*slug).to_string(),
        })
    }

    /// How far `a`'s volume is from the truth (signed, `a`'s less the truth's), where `a` made
    /// a valid body with a volume.
    #[must_use]
    pub fn off(&self, a: &Answer) -> Option<f64> {
        a.volume.filter(|_| a.valid()).map(|v| v - self.volume)
    }

    /// Whether `a` is the truth: a valid body within the allowance.
    #[must_use]
    pub fn reaches(&self, a: &Answer) -> bool {
        self.off(a).is_some_and(|d| d.abs() <= self.tol)
    }

    /// Who is right, of scx's answer `scx` and the pin's `pin`.
    #[must_use]
    pub fn right(&self, scx: &Answer, pin: &Answer) -> TruthRight {
        match (self.reaches(scx), self.reaches(pin)) {
            (true, true) => TruthRight::Both,
            (true, false) => TruthRight::Scx,
            (false, true) => TruthRight::Pin,
            (false, false) => TruthRight::Neither,
        }
    }

    /// One kernel's standing against the truth, in words: "at it, +1.2e-5" or "off by
    /// +14.26" or what it did instead of a valid body.
    #[must_use]
    pub fn standing(&self, a: &Answer) -> String {
        match self.off(a) {
            Some(d) if d.abs() <= self.tol => format!("at it ({d:+.3e})"),
            Some(d) => format!("off by {d:+.6}"),
            None => format!("no valid body ({})", describe(a)),
        }
    }

    /// The comparison in one line: the truth, each kernel's distance from it, who is right,
    /// and, where the pin reaches it, that the docs/12 entry is due for review.
    #[must_use]
    pub fn report(&self, scx: &Answer, pin: &Answer) -> String {
        let right = self.right(scx, pin);
        let mut s = format!(
            "truth {} tol {}: scx {}, the pin {} (docs/12 {}); {}",
            self.volume,
            self.tol,
            self.standing(scx),
            self.standing(pin),
            self.bug,
            right.words()
        );
        if matches!(right, TruthRight::Pin | TruthRight::Both) {
            use std::fmt::Write as _;
            let _ = write!(
                s,
                "; the pin reaches the truth now: review docs/12 {} (every case it names) before retiring it",
                self.bug
            );
        }
        s
    }
}

/// One named test point.
#[derive(Debug, Clone, PartialEq)]
pub struct TestPoint {
    /// Its name: letters, digits and `_`, unique in the file.
    pub name: String,
    /// What it stands for, one line.
    pub note: String,
    /// The row (`PFxxxx`) it stands for, where it stands for a known bug.
    pub row: Option<String>,
    /// Its cause signature (PF5894), an opaque token.
    pub signature: Option<String>,
    /// The proof mode it is built under.
    pub mode: Mode,
    /// Full runs only (`runs full`, PF8070): a branch's CI run skips it ([`Runs`]).
    pub full_only: bool,
    /// Every parameter's value.
    pub values: Point,
    /// The pin's recorded answer.
    pub pin: Answer,
    /// Why the pin's answer is wrong, where its check passes its body or it refuses what can be
    /// built: at a known point only (a truth or a refusal names its own).
    pub pin_wrong: Option<PinWrong>,
    /// What scx is expected to do.
    pub expect: Expect,
    /// The kernels with evidence against their body here, and how it was judged (PF7075).
    pub judged: BTreeMap<Kernel, Judged>,
    /// The twin gate's known discrepancies at this point, a NURBS twin ([`twin_compare`]):
    /// each kernel whose nurbs=on answer differs from its nurbs=off one, with the row (or, for
    /// the pin, the row or docs/12 slug) that owns it, the dimensions apart and the side that
    /// is right. Two rows may each own some of one kernel's dimensions, a line each. Empty for
    /// a twin both kernels agree on.
    pub twin_known: Vec<TwinKnown>,
    /// At a NURBS twin with a known discrepancy: whether its two answers must be the same
    /// solid, and why.
    pub equivalence: Option<Equivalence>,
}

/// The kernel a twin gate's known mismatch is on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kernel {
    /// scx.
    Scx,
    /// The pin.
    Pin,
}

impl Kernel {
    /// Its word in the file.
    #[must_use]
    pub const fn word(self) -> &'static str {
        match self {
            Self::Scx => "scx",
            Self::Pin => "pin",
        }
    }
}

/// How a kernel's body with evidence against it was judged at a point (PF7075).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Judged {
    /// The wrong solid: by a truth, a docs/12 entry or a row the note names. A fit's error within
    /// the kernels' accuracy is not a wrong solid.
    Wrong,
    /// Not known: no truth to judge it by, or it is not the body that was judged.
    Undecided,
}

/// Which side of a NURBS twin's discrepancy gives what the user would expect, judged against
/// the shape (derived where it can be). Neither kind is the truth: an analytic face is often
/// only how a surface is held, and the analytic route may follow it where the user's surface
/// never went (Brett, PF6029).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Right {
    /// The point's answer, nurbs=off: the row is against the NURBS route.
    Analytic,
    /// The twin's answer, nurbs=on: the row is against the analytic route.
    Nurbs,
    /// Both: an explained difference (`equivalence explained`), each side a fair answer.
    Both,
    /// Not yet judged either way.
    Undecided,
}

impl Right {
    /// The word in the points file.
    #[must_use]
    pub const fn word(self) -> &'static str {
        match self {
            Self::Analytic => "analytic",
            Self::Nurbs => "nurbs",
            Self::Both => "both",
            Self::Undecided => "undecided",
        }
    }

    /// The side named by `w`.
    #[must_use]
    pub fn from_word(w: &str) -> Option<Self> {
        [Self::Analytic, Self::Nurbs, Self::Both, Self::Undecided]
            .into_iter()
            .find(|r| r.word() == w)
    }
}

/// A known twin-gate discrepancy, keyed to what it is: `twin KERNEL OWNER DIMS right=SIDE`,
/// KERNEL scx (OWNER a row, `PFxxxx`) or pin (a row or a docs/12 slug), DIMS the
/// discrepancy's dimensions ([`Dim`], `,` between), SIDE the side that is right ([`Right`]).
/// It stands only while the gate finds exactly those dimensions.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TwinKnown {
    /// The kernel.
    pub kernel: Kernel,
    /// The row (`PFxxxx`) or, for the pin, a docs/12 slug.
    pub owner: String,
    /// The dimensions the gate finds apart.
    pub dims: BTreeSet<Dim>,
    /// Which side is right.
    pub right: Right,
}

impl TwinKnown {
    /// Its line in the file, without the indent.
    #[must_use]
    pub fn line(&self) -> String {
        format!(
            "twin {} {} {} right={}",
            self.kernel.word(),
            self.owner,
            dims_word(&self.dims),
            self.right.word()
        )
    }

    /// The line's words after `twin`.
    fn parse(rest: &str) -> Option<Self> {
        let w: Vec<&str> = rest.split(' ').collect();
        let [k, o, d, r] = w.as_slice() else {
            return None;
        };
        let kernel = match *k {
            "scx" if row_ok(o) => Kernel::Scx,
            "pin" if plain_slug(o) => Kernel::Pin,
            _ => return None,
        };
        let dims: BTreeSet<Dim> = d.split(',').map(Dim::from_word).collect::<Option<_>>()?;
        let right = r.strip_prefix("right=").and_then(Right::from_word)?;
        (!dims.is_empty()).then(|| Self {
            kernel,
            owner: (*o).to_string(),
            dims,
            right,
        })
    }
}

/// Whether a NURBS twin's two answers must be the same solid, and why: `equivalence required
/// WHY` (the operation stays on the inputs' represented trims, where exact images agree) or
/// `equivalence explained WHY` (it extends a face past them, where the analytic and NURBS
/// routes are different design choices, or another reason the two may differ).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Equivalence {
    /// Whether the two must be the same solid.
    pub required: bool,
    /// Why, in words.
    pub why: String,
}

impl Equivalence {
    /// Its line in the file, without the indent.
    #[must_use]
    pub fn line(&self) -> String {
        format!(
            "equivalence {} {}",
            if self.required {
                "required"
            } else {
                "explained"
            },
            self.why
        )
    }

    /// The line's words after `equivalence`.
    fn parse(rest: &str) -> Option<Self> {
        let (k, why) = rest.split_once(' ')?;
        let required = match k {
            "required" => true,
            "explained" => false,
            _ => return None,
        };
        (!why.trim().is_empty() && why.len() <= MOST_NOTE).then(|| Self {
            required,
            why: why.trim().to_string(),
        })
    }
}

/// A case's points file.
#[derive(Debug, Clone, PartialEq)]
pub struct PointFile {
    /// The pin commit the pin answers were recorded at.
    pub pin_commit: String,
    /// The points, in file order.
    pub points: Vec<TestPoint>,
}

/// A plain name: 1 to 64 of letters, digits and `_`.
fn plain(s: &str) -> bool {
    !s.is_empty() && s.len() <= 64 && s.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

/// A row id: `PF` and digits.
fn row_ok(s: &str) -> bool {
    s.strip_prefix("PF")
        .is_some_and(|d| !d.is_empty() && d.len() <= 9 && d.bytes().all(|b| b.is_ascii_digit()))
}

/// A docs/12 slug or a row: 1 to 64 of letters, digits, `_` and `-`.
fn plain_slug(s: &str) -> bool {
    !s.is_empty()
        && s.len() <= 64
        && s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-')
}

/// A commit: 7 to 40 hex digits.
fn sha_ok(s: &str) -> bool {
    (7..=40).contains(&s.len()) && s.bytes().all(|b| b.is_ascii_hexdigit())
}

fn value_of(s: &str) -> Value {
    s.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .map_or_else(|| Value::Text(s.to_string()), Value::Num)
}

/// A point being read: its fields as the lines give them.
#[derive(Default)]
struct Draft {
    line: usize,
    name: String,
    note: Option<String>,
    row: Option<String>,
    signature: Option<String>,
    mode: Option<Mode>,
    full_only: bool,
    values: Point,
    pin: Option<Answer>,
    pin_wrong: Option<PinWrong>,
    expect: Option<String>,
    scx: Option<Answer>,
    judged: BTreeMap<Kernel, Judged>,
    twin_known: Vec<TwinKnown>,
    equivalence: Option<Equivalence>,
}

impl Draft {
    fn finish(self) -> Result<TestPoint, String> {
        let at = |m: &str| format!("point {} (line {}): {m}", self.name, self.line);
        let pin = self.pin.clone().ok_or_else(|| at("no pin line"))?;
        let expect = match (self.expect.as_deref(), &self.scx) {
            (Some("match"), None) => Expect::Match,
            (Some("ahead"), None) => Expect::Ahead,
            (Some("known"), Some(a)) => Expect::Known(a.clone()),
            (Some("known"), None) => return Err(at("a known failure needs its scx line")),
            (Some(w), None) if w.starts_with("truth ") => {
                Expect::Truth(Truth::parse(&w["truth ".len()..]).ok_or_else(|| {
                    at(
                        "`expect truth V tol T bug SLUG`: V the derived volume, T its allowance \
                        (above 0), SLUG the docs/12 entry of the pin's miss",
                    )
                })?)
            }
            (Some(w), None) if w.starts_with("free ") => Expect::Free(
                Free::parse(&w["free ".len()..])
                    .filter(|_| pin.valid())
                    .ok_or_else(|| {
                        at(
                            "`expect free tol T`: T the allowance from the pin's volume \
                        (above 0; the pin's body valid)",
                        )
                    })?,
            ),
            (Some(w), None) if w.starts_with("refused ") => {
                Expect::Refused(Refused::parse(&w["refused ".len()..]).ok_or_else(|| {
                    at(
                        "`expect refused KIND NAME at NODE bug SLUG`: the kernel's error and the \
                        node it is met at, as in a `scx` line, SLUG the \
                        docs/12 entry of the pin's body",
                    )
                })?)
            }
            (Some(_), Some(_)) => {
                return Err(at("a scx line is for a known failure only"));
            }
            (Some(w), _) => {
                return Err(at(&format!(
                    "expect {w}: match, ahead, known, truth V tol T bug SLUG, free tol T or refused KIND NAME at NODE bug SLUG"
                )));
            }
            (None, _) => return Err(at("no expect line")),
        };
        if matches!(expect, Expect::Known(_)) && self.row.is_none() {
            return Err(at("a known failure is owned by a row: a row line"));
        }
        if self.pin_wrong.as_ref().is_some_and(|w| {
            !matches!(expect, Expect::Known(_)) || (!pin.valid() && w.truth.is_none())
        }) {
            return Err(at(
                "a pin_wrong line is for a known failure, and names a truth where the pin's body does not pass its check",
            ));
        }
        if self.pin_wrong.is_some() && self.judged.contains_key(&Kernel::Pin) {
            return Err(at(
                "a pin_wrong line judges the pin's body: no wrong or undecided pin beside it",
            ));
        }
        let valid = |k: &Kernel| match (k, &expect) {
            // the truth, or a free corner's gate, judges scx's body, and at a refusal there is none
            // to judge
            (_, Expect::Refused(_)) | (Kernel::Scx, Expect::Truth(_) | Expect::Free(_)) => false,
            (Kernel::Scx, Expect::Known(a)) => a.valid(),
            // scx's own answer is not recorded here
            (Kernel::Scx, Expect::Ahead | Expect::Match) => true,
            (Kernel::Pin, _) => pin.valid(),
        };
        if !(self.judged.iter()).all(|(k, j)| *j == Judged::Undecided || valid(k)) {
            return Err(at(
                "a wrong line names a kernel with a valid body no truth or refusal judges",
            ));
        }
        if self.values.is_empty() {
            return Err(at("no param lines (a point is every parameter's value)"));
        }
        if !self.twin_known.is_empty() && self.equivalence.is_none() {
            return Err(at(
                "a twin line needs an equivalence line: required or explained, and why",
            ));
        }
        Ok(TestPoint {
            note: self.note.ok_or_else(|| at("no note line"))?,
            row: self.row,
            signature: self.signature,
            mode: self.mode.unwrap_or(Mode::Sample),
            full_only: self.full_only,
            values: self.values,
            pin,
            pin_wrong: self.pin_wrong,
            expect,
            judged: self.judged,
            twin_known: self.twin_known,
            equivalence: self.equivalence,
            name: self.name,
        })
    }
}

impl PointFile {
    /// Reads a points file.
    ///
    /// # Errors
    ///
    /// The first line that is not of the format, or a point lacking a part, in words.
    pub fn parse(text: &str) -> Result<Self, String> {
        let mut version = false;
        let mut pin_commit: Option<String> = None;
        let mut points: Vec<TestPoint> = Vec::new();
        let mut names = BTreeSet::new();
        let mut cur: Option<Draft> = None;
        let mut flush = |d: Option<Draft>, points: &mut Vec<TestPoint>| -> Result<(), String> {
            if let Some(d) = d {
                if !names.insert(d.name.clone()) {
                    return Err(format!("line {}: point {} twice", d.line, d.name));
                }
                points.push(d.finish()?);
            }
            Ok(())
        };
        for (i, raw) in text.lines().enumerate() {
            let n = i + 1;
            let line = raw.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let (key, rest) = line
                .split_once(' ')
                .map_or((line, ""), |(k, r)| (k, r.trim()));
            let bad = |m: &str| format!("line {n}: {m}");
            match (key, cur.as_mut()) {
                ("points", None) if !version => {
                    if rest != VERSION.to_string() {
                        return Err(bad(&format!("points {rest}: this reads version {VERSION}")));
                    }
                    version = true;
                }
                _ if !version => return Err(bad("the first line is `points 1`")),
                ("pin", None) => {
                    if pin_commit.is_some() || !sha_ok(rest) {
                        return Err(bad("`pin SHA` once, a commit of 7 to 40 hex digits"));
                    }
                    pin_commit = Some(rest.to_string());
                }
                ("point", _) => {
                    flush(cur.take(), &mut points)?;
                    if !plain(rest) {
                        return Err(bad("a point's name is letters, digits and _, 1 to 64"));
                    }
                    if points.len() >= MOST_POINTS {
                        return Err(bad(&format!("more than {MOST_POINTS} points")));
                    }
                    cur = Some(Draft {
                        line: n,
                        name: rest.to_string(),
                        ..Draft::default()
                    });
                }
                (_, None) => return Err(bad(&format!("{key}: outside a point"))),
                (k, Some(d)) => {
                    let once = |slot: bool| {
                        if slot {
                            Err(bad(&format!("{k} given twice")))
                        } else {
                            Ok(())
                        }
                    };
                    match k {
                        "note" => {
                            once(d.note.is_some())?;
                            if rest.is_empty() || rest.len() > MOST_NOTE {
                                return Err(bad(&format!("a note of 1 to {MOST_NOTE} bytes")));
                            }
                            d.note = Some(rest.to_string());
                        }
                        "row" => {
                            once(d.row.is_some())?;
                            if !row_ok(rest) {
                                return Err(bad("a row is PF and digits"));
                            }
                            d.row = Some(rest.to_string());
                        }
                        "signature" => {
                            once(d.signature.is_some())?;
                            if rest.is_empty() || rest.contains(char::is_whitespace) {
                                return Err(bad("a signature is one token"));
                            }
                            d.signature = Some(rest.to_string());
                        }
                        "mode" => {
                            once(d.mode.is_some())?;
                            d.mode = Some(Mode::named(rest).ok_or_else(|| bad("prove or sample"))?);
                        }
                        "runs" => {
                            once(d.full_only)?;
                            if rest != "full" {
                                return Err(bad("`runs full`: a point of full runs only"));
                            }
                            d.full_only = true;
                        }
                        "param" => {
                            let (name, value) = rest
                                .split_once(' ')
                                .map(|(a, b)| (a, b.trim()))
                                .filter(|(a, b)| plain(a) && !b.is_empty())
                                .ok_or_else(|| bad("`param NAME VALUE`"))?;
                            if d.values.insert(name.to_string(), value_of(value)).is_some() {
                                return Err(bad(&format!("param {name} given twice")));
                            }
                        }
                        "pin" | "scx" => {
                            let slot = if k == "pin" { &mut d.pin } else { &mut d.scx };
                            once(slot.is_some())?;
                            let j = Json::parse(rest)
                                .map_err(|at| bad(&format!("{k}: not JSON (byte {at})")))?;
                            *slot = Some(Answer::from_json(&j).map_err(|e| bad(&e))?);
                        }
                        "pin_wrong" => {
                            once(d.pin_wrong.is_some())?;
                            let w = PinWrong::parse(rest).ok_or_else(|| {
                                bad("`pin_wrong SLUG truth V` or `pin_wrong SLUG refuse`: the docs/12 entry")
                            })?;
                            d.pin_wrong = Some(w);
                        }
                        "expect" => {
                            once(d.expect.is_some())?;
                            d.expect = Some(rest.to_string());
                        }
                        "wrong" | "undecided" => {
                            let j = if key == "wrong" {
                                Judged::Wrong
                            } else {
                                Judged::Undecided
                            };
                            once(d.judged.values().any(|v| *v == j))?;
                            let who: &[Kernel] = match rest {
                                "scx" => &[Kernel::Scx],
                                "pin" => &[Kernel::Pin],
                                "scx pin" => &[Kernel::Scx, Kernel::Pin],
                                _ => return Err(bad("a judgement of `scx`, `pin` or `scx pin`")),
                            };
                            for k in who {
                                once(d.judged.insert(*k, j).is_some())?;
                            }
                        }
                        "twin" => {
                            let known = TwinKnown::parse(rest).ok_or_else(|| {
                                bad("`twin scx PFxxxx DIMS right=SIDE` or `twin pin <row or \
                                     docs/12 slug> DIMS right=SIDE`: DIMS of verdict, readback, \
                                     patches, faces:OFF/ON, volume, shape, undecided-patches, \
                                     undecided-volume, undecided-shape (`,` between), SIDE analytic, \
                                     nurbs, both or undecided")
                            })?;
                            let mut same = d.twin_known.iter();
                            if same.any(|t| {
                                t.kernel == known.kernel
                                    && (t.owner == known.owner || !t.dims.is_disjoint(&known.dims))
                            }) {
                                return Err(bad(&format!(
                                    "twin {} given twice for one owner or one dimension",
                                    known.kernel.word()
                                )));
                            }
                            d.twin_known.push(known);
                            let first = |t: &TwinKnown| (t.kernel, t.dims.first().copied());
                            d.twin_known.sort_by_key(first);
                        }
                        "equivalence" => {
                            once(d.equivalence.is_some())?;
                            d.equivalence = Some(Equivalence::parse(rest).ok_or_else(|| {
                                bad("`equivalence required WHY` or `equivalence explained WHY`")
                            })?);
                        }
                        other => return Err(bad(&format!("no line {other}"))),
                    }
                }
            }
        }
        flush(cur.take(), &mut points)?;
        if !version {
            return Err("empty: the first line is `points 1`".to_string());
        }
        Ok(Self {
            pin_commit: pin_commit.ok_or("no `pin SHA` line")?,
            points,
        })
    }

    /// The file's canonical text.
    #[must_use]
    pub fn to_text(&self) -> String {
        use std::fmt::Write as _;
        let mut out = format!("points {VERSION}\npin {}\n", self.pin_commit);
        for p in &self.points {
            let _ = write!(out, "\npoint {}\n  note {}\n", p.name, p.note);
            if let Some(r) = &p.row {
                let _ = writeln!(out, "  row {r}");
            }
            if let Some(s) = &p.signature {
                let _ = writeln!(out, "  signature {s}");
            }
            let _ = writeln!(out, "  mode {}", p.mode.name());
            if p.full_only {
                let _ = writeln!(out, "  runs full");
            }
            for (k, v) in &p.values {
                let _ = writeln!(out, "  param {k} {}", v.text());
            }
            let _ = writeln!(out, "  pin {}", p.pin.json().line());
            if let Some(w) = &p.pin_wrong {
                let _ = writeln!(out, "  pin_wrong {}", w.words());
            }
            let _ = writeln!(out, "  expect {}", p.expect.line());
            if let Expect::Known(a) = &p.expect {
                let _ = writeln!(out, "  scx {}", a.json().line());
            }
            for (j, word) in [(Judged::Wrong, "wrong"), (Judged::Undecided, "undecided")] {
                let of = p.judged.iter().filter(|(_, v)| **v == j);
                let who: Vec<&str> = of.map(|(k, _)| k.word()).collect();
                if !who.is_empty() {
                    let _ = writeln!(out, "  {word} {}", who.join(" "));
                }
            }
            for t in &p.twin_known {
                let _ = writeln!(out, "  {}", t.line());
            }
            if let Some(e) = &p.equivalence {
                let _ = writeln!(out, "  {}", e.line());
            }
        }
        out
    }

    /// The point named `name`.
    #[must_use]
    pub fn get(&self, name: &str) -> Option<&TestPoint> {
        self.points.iter().find(|p| p.name == name)
    }

    /// The points `keep` holds of, and with each NURBS twin among them the point it is gated
    /// against ([`twin_base`]), so that no twin runs without its gate.
    #[must_use]
    fn part(&self, keep: impl Fn(&TestPoint) -> bool) -> Self {
        let bases: BTreeSet<&str> = (self.points.iter().filter(|p| keep(p)))
            .filter_map(|p| twin_base(self, p))
            .map(|b| b.name.as_str())
            .collect();
        Self {
            pin_commit: self.pin_commit.clone(),
            points: (self.points.iter())
                .filter(|p| keep(p) || bases.contains(p.name.as_str()))
                .cloned()
                .collect(),
        }
    }

    /// The regular set: every point not marked full runs only, and a marked one that an
    /// unmarked twin is gated against.
    #[must_use]
    pub fn regular(&self) -> Self {
        self.part(|p| !p.full_only)
    }
}

/// Which test points a run takes (PF8070), from one setting, `SCX_LAB_POINTS`, which CI works
/// out for a branch (`.github/scripts/ci_lane.py`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Runs {
    /// Every point: main, the merge gates, a run by hand, and any doubt.
    All,
    /// The regular set ([`PointFile::regular`]), and every point of the named cases: the ones
    /// whose script or points file the branch changed.
    Regular(BTreeSet<String>),
    /// The points of full runs only, with what their twin gates need: a look at them before a
    /// fix that reaches them lands. CI never sets it for a branch or a gate.
    Marked,
}

impl Runs {
    /// The setting's name.
    pub const SETTING: &'static str = "SCX_LAB_POINTS";

    /// The setting's value: `regular`, `regular:CASE,CASE` or `marked`. Everything else, not set
    /// among it, is every point.
    #[must_use]
    pub fn of(setting: Option<&str>) -> Self {
        match setting {
            Some("regular") => Self::Regular(BTreeSet::new()),
            Some("marked") => Self::Marked,
            Some(s) => (s.strip_prefix("regular:"))
                .map(|names| {
                    names
                        .split(',')
                        .map(str::to_string)
                        .collect::<BTreeSet<_>>()
                })
                .filter(|names| names.iter().all(|n| plain(n)))
                .map_or(Self::All, Self::Regular),
            None => Self::All,
        }
    }

    /// The points of `case`'s file this run takes.
    #[must_use]
    pub fn take(&self, case: &str, file: &PointFile) -> PointFile {
        match self {
            Self::Regular(whole) if !whole.contains(case) => file.regular(),
            Self::All | Self::Regular(_) => file.clone(),
            Self::Marked => file.part(|p| p.full_only),
        }
    }
}

/// How a point stands.
#[derive(Debug, Clone, PartialEq)]
pub enum Status {
    /// scx's answer is the expected one.
    Holds,
    /// scx no longer does what was expected: the expected answer is not met (a `match` or
    /// `ahead` point that does not, or a known failure that is now a different one).
    Regressed(String),
    /// A known refusal or invalid body is now a valid one that matches the pin (or is ahead of
    /// it): the expectation is out of date and fails until the file is updated (`scx-lab
    /// points adopt`). Never a known point whose record is a valid body.
    Fixed(Agreement),
    /// The point cannot be run (a parameter missing or outside its range, the script not
    /// loading): the file is out of date with the case.
    Stale(String),
    /// A NURBS twin's expectation holds but its twin gate does not stand ([`twin_compare`]):
    /// it differs from its point with no known mismatch recorded, or a recorded one is gone.
    Twin(String),
}

impl Status {
    /// Whether the point passes.
    #[must_use]
    pub const fn passes(&self) -> bool {
        matches!(self, Self::Holds)
    }

    /// Its word in a report.
    #[must_use]
    pub const fn word(&self) -> &'static str {
        match self {
            Self::Holds => "holds",
            Self::Regressed(_) => "regressed",
            Self::Fixed(_) => "fixed",
            Self::Stale(_) => "stale",
            Self::Twin(_) => "twin",
        }
    }
}

/// Where a point's values stand against the case's parameters: every parameter given, none
/// extra, each in its range. The case is the script's at its defaults.
///
/// # Errors
///
/// The first thing wrong, in words.
pub fn fits(case: &Case, values: &Point) -> Result<(), String> {
    fits_params(&case.params, values)
}

/// [`fits`] against a list of parameters (the viewer holds only these).
///
/// # Errors
///
/// The first thing wrong, in words.
pub fn fits_params(params: &[crate::case::Param], values: &Point) -> Result<(), String> {
    for p in params {
        match values.get(&p.name) {
            None => return Err(format!("parameter {} is not given", p.name)),
            Some(v) if !p.admits(v) => {
                return Err(format!("{} = {} is outside its range", p.name, v.text()));
            }
            Some(_) => {}
        }
    }
    if let Some(k) = values
        .keys()
        .find(|k| !params.iter().any(|p| &p.name == *k))
    {
        return Err(format!("the case has no parameter {k}"));
    }
    Ok(())
}

/// scx's answer at `p` (the case script `source` run at its values under its mode), or why it
/// cannot be run.
///
/// # Errors
///
/// The script's, or a value that does not fit the case.
pub fn scx_answer(source: &str, p: &TestPoint) -> Result<Answer, String> {
    scx_run(source, p).map(|(a, _)| a)
}

/// [`scx_answer`], with the shown body where it was made.
///
/// # Errors
///
/// As [`scx_answer`].
pub fn scx_run(source: &str, p: &TestPoint) -> Result<(Answer, Option<Brep>), String> {
    let defaults = load(source, &Point::new()).map_err(|e| e.to_string())?;
    fits(&defaults, &p.values)?;
    let case = load(source, &p.values).map_err(|e| e.to_string())?;
    let (report, body) = crate::run::run_mode_body(&case, p.mode);
    Ok((Answer::of_scx(&report), body))
}

/// The suffix a NURBS twin's name takes after its point's name (PF5997).
pub const TWIN_SUFFIX: &str = "_nurbs";

/// `values` with the NURBS switch ([`crate::case::NURBS`]) on, where it is given and off:
/// the values of the point's NURBS twin.
#[must_use]
pub fn twin_values(values: &Point) -> Option<Point> {
    match values.get(NURBS) {
        Some(Value::Text(t)) if t == "off" => {
            let mut v = values.clone();
            v.insert(NURBS.to_string(), Value::Text("on".to_string()));
            Some(v)
        }
        _ => None,
    }
}

/// The point of `file` whose NURBS twin `p` is: under the same mode, at the same values with
/// the switch off. `None` for a point that is not a twin.
#[must_use]
pub fn twin_base<'a>(file: &'a PointFile, p: &TestPoint) -> Option<&'a TestPoint> {
    file.points
        .iter()
        .find(|b| b.mode == p.mode && twin_values(&b.values).is_some_and(|v| v == p.values))
}

/// A dimension the NURBS twin gate compares (PF5997).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Dim {
    /// The verdict: both valid, both not made, or both made and invalid.
    Verdict,
    /// Both valid and a body not read back: the patches and shape go undecided with it
    /// (recorded as their own dimensions), so a known line must name the lost evidence.
    Readback,
    /// The merged topology's patch count ([`crate::split`]: faces joined across seams, poles
    /// and edges between faces on one surface, as the pin's `merged_topology` merges them).
    Patches,
    /// Equal merged patch counts, different raw face counts, `[off, on]` as read back (row
    /// `PF6495`). It says nothing of the patches' shapes, which are their own dimension. The
    /// pair is part of the dimension, so a line recorded for one difference does not stand for
    /// another.
    Faces([usize; 2]),
    /// The volumes, past the warning threshold ([`twin_compare`]).
    Volume,
    /// The shapes, measured apart by sampled distances both ways ([`crate::deviation`]).
    Shape,
    /// The patches not compared: a body not read back, or its merged topology not read.
    UndecidedPatches,
    /// The volumes not compared: a volume or area not measured.
    UndecidedVolume,
    /// The shapes not compared: a body not read back, or a sampled distance not established
    /// (an upper bound past the allowance, a sample not measured, a face with no interior
    /// sample).
    UndecidedShape,
}

impl Dim {
    /// Every dimension but [`Self::Faces`], in order. Each undecided one is kept apart from the
    /// others, so a recorded shape uncertainty cannot waive a newly missing body or measurement
    /// (t2 1220zzKW).
    const PLAIN: [Self; 8] = [
        Self::Verdict,
        Self::Readback,
        Self::Patches,
        Self::Volume,
        Self::Shape,
        Self::UndecidedPatches,
        Self::UndecidedVolume,
        Self::UndecidedShape,
    ];

    /// Its word in the file: the face counts' `faces:OFF/ON`.
    #[must_use]
    pub fn word(self) -> String {
        match self {
            Self::Verdict => "verdict",
            Self::Readback => "readback",
            Self::Patches => "patches",
            Self::Faces([off, on]) => return format!("faces:{off}/{on}"),
            Self::Volume => "volume",
            Self::Shape => "shape",
            Self::UndecidedPatches => "undecided-patches",
            Self::UndecidedVolume => "undecided-volume",
            Self::UndecidedShape => "undecided-shape",
        }
        .to_string()
    }

    /// The dimension named `w`; `None` for face counts that are equal.
    #[must_use]
    pub fn from_word(w: &str) -> Option<Self> {
        if let Some(pair) = w.strip_prefix("faces:") {
            let (off, on) = pair.split_once('/')?;
            let (off, on) = (off.parse().ok()?, on.parse().ok()?);
            return (off != on).then_some(Self::Faces([off, on]));
        }
        Self::PLAIN.into_iter().find(|d| d.word() == w)
    }
}

/// One discrepancy the twin gate found: its dimension and what it is, in words.
#[derive(Debug, Clone, PartialEq)]
pub struct TwinDiff {
    /// The dimension.
    pub dim: Dim,
    /// What differs, in words.
    pub what: String,
}

/// The discrepancies' dimensions.
#[must_use]
pub fn diff_dims(diffs: &[TwinDiff]) -> BTreeSet<Dim> {
    diffs.iter().map(|d| d.dim).collect()
}

/// The discrepancies in words, `; ` between them.
#[must_use]
pub fn diff_text(diffs: &[TwinDiff]) -> String {
    diffs
        .iter()
        .map(|d| format!("{}: {}", d.dim.word(), d.what))
        .collect::<Vec<_>>()
        .join("; ")
}

/// The dimensions in the file: their words, `,` between them.
#[must_use]
pub fn dims_word(dims: &BTreeSet<Dim>) -> String {
    dims.iter().map(|d| d.word()).collect::<Vec<_>>().join(",")
}

/// The NURBS twin gate (PF5997) on one kernel's answer at a point (`off`) and at its NURBS
/// twin (`on`), with the bodies read back: every discrepancy, each dimension compared that
/// applies (none stops the others). Empty where the two agree.
///
/// The twin's inputs are exact NURBS images of the point's inputs over their represented
/// trims, so where the operation stays on those trims it must give the same solid. Where it
/// extends a face past them the two can differ by design: an analytic face continued round
/// its axis and a finite patch extended from its boundary are different choices, and neither
/// side is the truth by its kind. A discrepancy is evidence for the points file to record
/// with the side the user would expect (`twin` lines, `equivalence`), not a verdict on
/// either side.
///
/// - **verdict**: both not made, both invalid, both sound (they pass their check) but not what
///   the case expects, or both valid. Where one is not made or invalid nothing else is
///   compared. Two sound bodies are compared as below whatever the case expects of them (a face
///   count), so what else is apart is not hidden behind the count (t2 1222xO).
/// - both sound: each body read back: a missing body is **readback**, and the patches and
///   shape it leaves uncompared are **undecided-patches** and **undecided-shape**; then
///   - **patches**: the merged topology's patch counts, read whether or not the raw face
///     counts differ (a face cut at a NURBS image's seam is one patch);
///   - **faces**: where the patches agree, the raw face counts of the bodies read back, the
///     pair recorded;
///   - **volume**, a warning threshold: `reach` (mm, the two results' resolutions summed)
///     plus the largest recorded face accuracy of either body, times the larger area (a
///     first-order estimate of the volume between two boundaries that far apart), plus
///     both integrations' errors ([`VOLUME_ACCURACY`] of each volume);
///   - **shape**: [`twin_shape`].
#[must_use]
pub fn twin_compare(
    off: (&Answer, Option<&Brep>),
    on: (&Answer, Option<&Brep>),
    reach: f64,
) -> Vec<TwinDiff> {
    let mut out = Vec::new();
    let mut diff = |dim, what: String| out.push(TwinDiff { dim, what });
    let (a, b) = (off.0, on.0);
    // a body that passed its check, whatever the case expects of it
    let sound = |x: &Answer| x.rank >= 2;
    // not made, made and invalid, sound but not as the case expects, or valid
    if a.rank.min(3) != b.rank.min(3) {
        diff(
            Dim::Verdict,
            format!(
                "off {} (rank {}), on {} (rank {})",
                describe(a),
                a.rank,
                describe(b),
                b.rank
            ),
        );
    }
    if !(sound(a) && sound(b)) {
        return out;
    }
    let raw = match (a.counts, b.counts) {
        (Some([f0, ..]), Some([f1, ..])) => format!("raw faces {f0} off, {f1} on"),
        _ => "raw faces not counted".to_string(),
    };
    match (off.1, on.1) {
        (Some(x), Some(y)) => {
            match crate::split::compare_shape(x, y, crate::pin::Allowance::NONE) {
                Ok(shape) => {
                    let [p0, p1] = [shape.layouts[0].patches, shape.layouts[1].patches];
                    if p0 != p1 {
                        diff(Dim::Patches, format!("{p0} off, {p1} on ({raw})"));
                    }
                    // counted on the bodies read back, so a count missing from an answer is
                    // never read as agreement
                    let faces = shape.layouts.map(|l| l.faces);
                    if p0 == p1 && faces[0] != faces[1] {
                        let by = shape.verdict.name();
                        diff(
                            Dim::Faces(faces),
                            format!("{p0} and {p1} patches, their shapes {by}"),
                        );
                    }
                }
                Err(e) => {
                    diff(Dim::UndecidedPatches, format!("not read: {}", e.0));
                }
            }
        }
        (x, y) => {
            let lost = [(x.is_none(), "off"), (y.is_none(), "on")]
                .into_iter()
                .filter_map(|(gone, side)| gone.then_some(side))
                .collect::<Vec<_>>()
                .join(" and ");
            diff(Dim::Readback, format!("{lost} not read back ({raw})"));
            diff(Dim::UndecidedPatches, format!("no {lost} body to read"));
            diff(Dim::UndecidedShape, format!("no {lost} body to sample"));
        }
    }
    match (a.volume, b.volume, a.area, b.area) {
        (Some(v0), Some(v1), Some(a0), Some(a1)) => {
            let fitted = [off.1, on.1]
                .into_iter()
                .flatten()
                .flat_map(|body| body.faces().map(scx_brep::Face::rim_accuracy))
                .flatten()
                .map(|acc| acc.length().mm())
                .fold(0.0, f64::max);
            let allowed = (reach + fitted) * a0.max(a1) + VOLUME_ACCURACY * (v0.abs() + v1.abs());
            let gap = (v1 - v0).abs();
            if gap > allowed {
                diff(
                    Dim::Volume,
                    format!("{v0} off, {v1} on: {gap:.3e} apart, warning past {allowed:.3e}"),
                );
            }
        }
        _ => diff(
            Dim::UndecidedVolume,
            format!(
                "not measured (volume {}, area {})",
                measured(a.volume, b.volume),
                measured(a.area, b.area)
            ),
        ),
    }
    if let (Some(x), Some(y)) = (off.1, on.1) {
        out.extend(twin_shape(x, y));
    }
    out
}

/// Which of a measurement's two sides were measured, in words.
fn measured(off: Option<f64>, on: Option<f64>) -> &'static str {
    match (off.is_some(), on.is_some()) {
        (true, true) => "both",
        (true, false) => "off only",
        (false, true) => "on only",
        (false, false) => "neither",
    }
}

/// The twin gate's shape check (PF5997): the two bodies are the same shape to their sampled
/// distances both ways ([`crate::deviation`]). A sample measured past its own allowance is a
/// **shape** discrepancy; a distance not established (an upper bound past the allowance, a
/// sample not measured, a face with no interior sample) is **undecided-shape**.
#[must_use]
pub fn twin_shape(off: &Brep, on: &Brep) -> Vec<TwinDiff> {
    use crate::deviation::Verdict as V;
    let d = crate::deviation::deviation(off, on);
    let side = |s: &crate::deviation::Side, way: &str| {
        let say = |label: &str, w: &crate::deviation::Worst| {
            format!(
                ", {label} {:.3e} mm against its {:.3e} at {} ({:.4}, {:.4}, {:.4})",
                w.distance, w.allowed, w.on, w.at.x, w.at.y, w.at.z
            )
        };
        let mut worst = s.worst.as_ref().map_or_else(String::new, |w| {
            say(
                if w.exact {
                    "worst"
                } else {
                    "worst upper bound"
                },
                w,
            )
        });
        if let Some(w) = s
            .worst_past
            .as_ref()
            .filter(|w| Some(*w) != s.worst.as_ref())
        {
            worst.push_str(&say("worst confirmed miss", w));
        }
        format!(
            "{way} {} of {} samples past{worst}, {} bounded only, {} unmeasured, {} faces unsampled",
            s.past,
            s.samples,
            s.bounded,
            s.unmeasured,
            s.unsampled.len()
        )
    };
    let [s0, s1] = &d.sides;
    let what = format!(
        "{}; {} (reach {:.3e})",
        side(s0, "off to on"),
        side(s1, "on to off"),
        d.reach
    );
    match d.verdict {
        V::Same => Vec::new(),
        V::Differ => vec![TwinDiff {
            dim: Dim::Shape,
            what,
        }],
        V::Undecided => vec![TwinDiff {
            dim: Dim::UndecidedShape,
            what,
        }],
    }
}

/// The twin gate's standing at a twin given the discrepancies `diffs` found and the recorded
/// known lines, if any: `Ok` where they are exactly the ones recorded (none and none, or the
/// lines' dimensions together), else why not: a new discrepancy (a regression), or a recorded one gone
/// (resolved: the line is retired or narrowed).
fn twin_standing(diffs: &[TwinDiff], known: &[&TwinKnown]) -> Result<(), String> {
    let now = diff_dims(diffs);
    let was: BTreeSet<Dim> = known.iter().flat_map(|k| k.dims.iter().copied()).collect();
    if was == now {
        return Ok(());
    }
    if known.is_empty() {
        return Err(format!("the NURBS twin differs: {}", diff_text(diffs)));
    }
    let lines = known
        .iter()
        .map(|k| format!("`{}`", k.line()))
        .collect::<Vec<_>>()
        .join(" and ");
    if now.is_empty() {
        return Err(format!(
            "the NURBS twin now agrees: drop its {lines} line so the fix is recorded"
        ));
    }
    let new: Vec<String> = now.difference(&was).map(|d| d.word()).collect();
    let gone: Vec<String> = was.difference(&now).map(|d| d.word()).collect();
    Err(format!(
        "the NURBS twin's discrepancies are now {} where {lines} records {}{}{}: {}",
        dims_word(&now),
        dims_word(&was),
        if new.is_empty() {
            String::new()
        } else {
            format!("; new: {}", new.join(","))
        },
        if gone.is_empty() {
            String::new()
        } else {
            format!("; resolved: {}", gone.join(","))
        },
        diff_text(diffs)
    ))
}

/// [`twin_standing`] for `kernel` at a twin point `p`, its discrepancies `diffs`: public for
/// the pin's side, which rechecks its own recorded lines at refresh.
///
/// # Errors
///
/// As [`twin_standing`].
pub fn twin_stands(p: &TestPoint, kernel: Kernel, diffs: &[TwinDiff]) -> Result<(), String> {
    let known: Vec<&TwinKnown> = p.twin_known.iter().filter(|t| t.kernel == kernel).collect();
    twin_standing(diffs, &known)
}

/// Judges scx's `answer` at `p` against the point's expectation.
#[must_use]
pub fn judge(p: &TestPoint, answer: &Answer) -> Status {
    let now = agreement(answer, &p.pin);
    match &p.expect {
        Expect::Match if now == Agreement::Match => Status::Holds,
        Expect::Ahead if now == Agreement::Ahead => Status::Holds,
        Expect::Match | Expect::Ahead => Status::Regressed(format!(
            "expected {}, now {}: scx {} (rank {}){}",
            p.expect.word(),
            match &now {
                Agreement::Match => "a match".to_string(),
                Agreement::Ahead => "ahead of the pin".to_string(),
                Agreement::Differ(w) => w.clone(),
            },
            answer.outcome,
            answer.rank,
            answer
                .not_made
                .as_ref()
                .map_or_else(String::new, |(n, k, name)| format!(
                    " at node {n}: {k} {name}"
                )),
        )),
        Expect::Known(was) => {
            // the failure as recorded holds, whether or not the pin fails there too (a refusal
            // the pin makes as well is still scx's failure to build the truth)
            if same_failure(answer, was) {
                moved(answer, was).map_or(Status::Holds, Status::Regressed)
            } else if answer.valid() && (was.valid() || lost_measure(answer, was)) {
                // a valid body in place of a valid one, or one that lost a recorded measure:
                // the pin agreeing, or failing, does not say it is right
                Status::Regressed(by_hand(answer, was))
            } else if let (true, Some(w)) = (answer.valid(), &p.pin_wrong) {
                let to = w.truth.map_or_else(
                    || "nothing is to be built there".to_string(),
                    |v| format!("the truth is {v}: judge it by hand and write `expect truth`"),
                );
                Status::Regressed(format!(
                    "scx builds now ({}), and the pin's answer is wrong (docs/12 {}): {to}",
                    describe(answer),
                    w.bug
                ))
            } else if answer.valid() && !matches!(now, Agreement::Differ(_)) {
                // a refusal built, or an invalid body repaired (its volume may move with it)
                Status::Fixed(now)
            } else {
                // another failure (another refusal, another wrong body) is not a fix
                Status::Regressed(format!(
                    "the known failure changed: was {}, now {} (rank {})",
                    describe(was),
                    describe(answer),
                    answer.rank
                ))
            }
        }
        Expect::Truth(t) => {
            if t.reaches(answer) {
                Status::Holds
            } else {
                Status::Regressed(format!("scx left the truth: {}", t.report(answer, &p.pin)))
            }
        }
        Expect::Free(f) => {
            if f.holds(answer, &p.pin) {
                Status::Holds
            } else {
                Status::Regressed(f.report(answer, &p.pin))
            }
        }
        Expect::Refused(r) => {
            if r.holds(answer) {
                Status::Holds
            } else {
                Status::Regressed(r.report(answer, &p.pin))
            }
        }
    }
}

/// Which kernels pass at a point, from its recorded answers ([`passing`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Passing {
    /// Both: the same answer, a valid body.
    Both,
    /// scx alone.
    Scx,
    /// The pin alone.
    Pin,
    /// Neither: each refuses, builds an invalid body or builds a wrong one.
    Neither,
    /// The right answer is a refusal (`expect refused`), so building is no pass.
    Refusal,
    /// Nobody can say: a body judged `undecided`, a match with evidence against one body, two
    /// valid bodies that differ with neither known to be wrong, or a side the lab itself refused,
    /// which is no kernel's answer.
    Undecided,
}

/// How one kernel's answer stands at a point ([`standing`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Standing {
    /// A valid body, not known to be wrong.
    Passes,
    /// No valid body, or a wrong one.
    Fails,
    /// A valid body nobody has judged where there is evidence against it.
    Unknown,
}

/// How `kernel` stands at `p`, where it built a valid body (`made`) or not: by the point's own
/// judgement, else by a NURBS twin's `twin` line. A twin line with the analytic side right makes
/// this body wrong where the verdict, volume or shape is apart; one that is undecided there, or
/// could not compare them, leaves it unknown.
fn standing(p: &TestPoint, kernel: Kernel, made: bool) -> Standing {
    if !made || (kernel == Kernel::Pin && p.pin_wrong.is_some()) {
        return Standing::Fails;
    }
    match p.judged.get(&kernel) {
        Some(Judged::Wrong) => return Standing::Fails,
        Some(Judged::Undecided) => return Standing::Unknown,
        None => {}
    }
    let apart = |d: &Dim| matches!(d, Dim::Verdict | Dim::Volume | Dim::Shape);
    // merged patch counts apart, or equal with different raw face counts: by itself no evidence
    // against the solid. Every dimension has to be one of these
    let patches = |d: &Dim| matches!(d, Dim::Patches | Dim::UndecidedPatches | Dim::Faces(_));
    // each row's line (a kernel's dimensions may be two rows'): one that says wrong is enough
    let twins = || p.twin_known.iter().filter(|t| t.kernel == kernel);
    let wrong = |t: &TwinKnown| t.right == Right::Analytic && t.dims.iter().any(apart);
    let open = |t: &TwinKnown| t.right == Right::Undecided && !t.dims.iter().all(patches);
    if twins().any(wrong) {
        Standing::Fails
    } else if twins().any(open) {
        Standing::Unknown
    } else {
        Standing::Passes
    }
}

/// Which kernels pass at `p` (PF7075), both by one rule: a kernel passes where it built a body
/// its own check calls valid and that is not known to be wrong. A body is known to be wrong
/// where it misses the point's truth, where the point's `wrong` or `pin_wrong` line names it, and at
/// a NURBS twin whose `twin` line has it apart with the analytic side right. A body nobody can call
/// right or wrong (an `undecided` line, or a `twin` line undecided) leaves the point
/// [`Passing::Undecided`]: it is never shown as passing.
///
/// A `match` is agreement to the lab's measure ([`MEASURE_GAP`]), which does not make both bodies
/// right: with one of the two judged against, it is undecided, never one kernel's pass.
/// scx's answer is the one the point expects: the check holds scx to it, so a point whose
/// result changes is sorted anew when its expectation is updated.
#[must_use]
pub fn passing(p: &TestPoint) -> Passing {
    if lab_refusal(&p.pin).is_some() {
        return Passing::Undecided;
    }
    let pin = standing(p, Kernel::Pin, p.pin.valid());
    let scx = |made| standing(p, Kernel::Scx, made);
    let (scx, pin) = match &p.expect {
        Expect::Refused(_) => return Passing::Refusal,
        Expect::Match => {
            let scx = scx(p.pin.valid());
            if scx != pin {
                return Passing::Undecided;
            }
            (scx, pin)
        }
        // the truth is a volume: it settles no evidence against a body's shape
        Expect::Truth(t) if t.reaches(&p.pin) => (scx(true), pin),
        Expect::Truth(_) => (scx(true), Standing::Fails),
        // the point says nothing of the pin's corner (PF7097): two bodies that differ, unless a
        // judgement of its own names one wrong
        Expect::Free(_) => {
            let scx = scx(true);
            if scx == pin {
                return Passing::Undecided;
            }
            (scx, pin)
        }
        Expect::Ahead => (scx(true), pin),
        Expect::Known(a) => {
            let scx = scx(a.valid());
            let both = scx == Standing::Passes && pin == Standing::Passes;
            if lab_refusal(a).is_some() || (both && agreement(a, &p.pin) != Agreement::Match) {
                return Passing::Undecided;
            }
            (scx, pin)
        }
    };
    match (scx, pin) {
        (Standing::Unknown, _) | (_, Standing::Unknown) => Passing::Undecided,
        (Standing::Passes, Standing::Passes) => Passing::Both,
        (Standing::Passes, Standing::Fails) => Passing::Scx,
        (Standing::Fails, Standing::Passes) => Passing::Pin,
        (Standing::Fails, Standing::Fails) => Passing::Neither,
    }
}

/// A point where a body is due and scx builds no right one, though solidcore builds a body
/// ([`missed`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Missed {
    /// solidcore's body passes ([`Passing::Pin`]).
    Pin,
    /// solidcore's body is known to be wrong, or nobody can say whether it is right.
    Doubt,
}

impl Missed {
    /// Its word in a list or a snapshot.
    #[must_use]
    pub const fn word(self) -> &'static str {
        match self {
            Self::Pin => "pin",
            Self::Doubt => "doubt",
        }
    }
}

/// Whether a user who has solidcore's body at `p` would miss one from scx (PF7075): a body is
/// due, solidcore builds one its own check calls valid, and scx refuses or builds an invalid or
/// wrong one. A mark on solidcore's body says only that it is no truth to compare with: it moves
/// the point to [`Missed::Doubt`], never out of both. Not missed is a point where nothing is to
/// be built (`expect refused`, `pin_wrong SLUG refuse`).
#[must_use]
pub fn missed(p: &TestPoint) -> Option<Missed> {
    let nothing_due = p.pin_wrong.as_ref().is_some_and(|w| w.truth.is_none());
    if nothing_due || !p.pin.valid() {
        return None;
    }
    let scx = match &p.expect {
        Expect::Refused(_) => return None,
        // the lab's own refusal is no answer of scx's
        Expect::Known(a) if lab_refusal(a).is_some() => return None,
        Expect::Known(a) => a.valid(),
        // scx's answer is a valid body: the pin's, or its own
        Expect::Match | Expect::Truth(_) | Expect::Free(_) | Expect::Ahead => true,
    };
    if standing(p, Kernel::Scx, scx) != Standing::Fails {
        return None;
    }
    Some(match passing(p) {
        Passing::Pin => Missed::Pin,
        _ => Missed::Doubt,
    })
}

/// What a kernel did, in a word or two for a list: `builds`, `wrong body`, `invalid body`, or
/// the name it refused by.
fn did(a: &Answer, wrong: bool) -> String {
    match &a.not_made {
        Some((_, _, name)) => format!("refuses, {name}"),
        None if !a.valid() => "invalid body".to_string(),
        None if wrong => "wrong body".to_string(),
        None => "builds".to_string(),
    }
}

/// What each kernel did at a point only one of them passes at, or one scx misses
/// ([`missed`]), scx's first, in a few words.
#[must_use]
pub fn passing_text(p: &TestPoint) -> [String; 2] {
    let passing = passing(p);
    let pin = if passing == Passing::Undecided && p.pin.valid() {
        "not judged".to_string()
    } else {
        did(&p.pin, passing != Passing::Pin)
    };
    let scx = match &p.expect {
        Expect::Known(a) => did(a, passing != Passing::Scx),
        Expect::Refused(r) => format!("refuses, {}", r.name),
        _ if passing == Passing::Scx => "builds".to_string(),
        _ if missed(p).is_some() => "wrong body".to_string(),
        _ => did(&p.pin, false),
    };
    [scx, pin]
}

/// The pin's answer at `p` replaced by `answer` (a repin). Where the point carries a judgement
/// of either kernel and the pin's body is another than the one judged (its volume outside both
/// integrations' errors, or a body where there was none), the pin's is `undecided` from here: a
/// refresh never makes a pass. The mark stays while the pin refuses, for the body it may build
/// again. Whether there is a new body to judge.
pub fn set_pin(p: &mut TestPoint, answer: Answer) -> bool {
    let same = match (answer.valid(), p.pin.valid()) {
        (true, true) => match (answer.volume, p.pin.volume) {
            (Some(a), Some(b)) => (a - b).abs() <= VOLUME_ACCURACY * (a.abs() + b.abs()),
            _ => false,
        },
        (a, b) => a == b,
    };
    p.pin = answer;
    let made = p.pin.valid();
    if same || p.judged.is_empty() || !(made || p.judged.contains_key(&Kernel::Pin)) {
        return false;
    }
    p.judged.insert(Kernel::Pin, Judged::Undecided);
    made
}

/// What a point's check reports besides its status: for a truth point (PF6093), the truth,
/// each kernel's distance from it and who is right (the pin reaching it is reported here,
/// never failed, so its docs/12 entry is due for review).
#[must_use]
pub fn remark(p: &TestPoint, answer: &Answer) -> Option<String> {
    match &p.expect {
        Expect::Truth(t) => Some(t.report(answer, &p.pin)),
        Expect::Free(f) => Some(f.report(answer, &p.pin)),
        Expect::Refused(r) => Some(r.report(answer, &p.pin)),
        _ => None,
    }
}

/// An answer in a few words.
fn describe(a: &Answer) -> String {
    match &a.not_made {
        Some((n, k, name)) => format!("not made at node {n}: {k} {name}"),
        None => format!("{} (rank {})", a.outcome, a.rank),
    }
}

/// Whether `now` is the failure `was` records: the same outcome, rank and place, and the same
/// volume and area where it made a body.
fn same_failure(now: &Answer, was: &Answer) -> bool {
    let measure = |a: Option<f64>, b: Option<f64>| match (a, b) {
        (Some(a), Some(b)) => near(a, b),
        (None, None) => true,
        _ => false,
    };
    now.rank == was.rank
        && now.outcome == was.outcome
        && now.not_made == was.not_made
        && measure(now.volume, was.volume)
        && measure(now.area, was.area)
}

/// How far a known point's volume may be from its record and the body still be the recorded
/// one, relative (PF7099): the record and the run are each integrated to [`VOLUME_ACCURACY`].
/// [`MEASURE_GAP`] is for two kernels' bodies; at a known point it hid scx reaching the truth
/// (`cylinder_out_of_nowhere` `f2_3`, 5.5e-7 of its volume from the failure to the ledge).
const RECORD_GAP: f64 = 2.0 * VOLUME_ACCURACY;

/// Why a known point's body is not the one recorded, though its answer is alike
/// ([`same_failure`]): its volume moved past [`RECORD_GAP`]. Whether the new body is the
/// truth, or another to record, is judged by hand.
///
/// The volume alone: `scx_mass` closes each face onto its edges for it where a trim's
/// deviation is recorded, so fitting that trim anew leaves it. An area is of the faces as
/// trimmed, and its stated error is the integration's alone (PF7143): a trim fitted anew
/// within its recorded accuracy moves the area of an unchanged body by more than that error.
/// [`same_failure`] still holds it to [`MEASURE_GAP`].
fn moved(now: &Answer, was: &Answer) -> Option<String> {
    let (v, w) = (now.volume?, was.volume?);
    ((v - w).abs() > RECORD_GAP * w.abs()).then(|| by_hand(now, was))
}

/// Whether `was` records a volume or an area that `now` does not have.
fn lost_measure(now: &Answer, was: &Answer) -> bool {
    (was.volume.is_some() && now.volume.is_none()) || (was.area.is_some() && now.area.is_none())
}

/// What a changed known point asks of a person: both bodies' figures, and the line to record.
fn by_hand(now: &Answer, was: &Answer) -> String {
    let figures = |a: &Answer| {
        let figure = |x: Option<f64>| x.map_or_else(|| "none".to_string(), |x| format!("{x:?}"));
        format!(
            "{} volume {} area {}",
            describe(a),
            figure(a.volume),
            figure(a.area)
        )
    };
    format!(
        "the known point's body changed: was {}, now {}; judge the body against the truth, then \
         expect it or record it: scx {}",
        figures(was),
        figures(now),
        now.json().line()
    )
}

/// One point's result.
#[derive(Debug, Clone, PartialEq)]
pub struct Checked {
    /// The point's name.
    pub name: String,
    /// How it stands.
    pub status: Status,
    /// scx's answer, where it ran.
    pub answer: Option<Answer>,
    /// What it reports besides ([`remark`]).
    pub remark: Option<String>,
}

/// Runs every point of `file` on scx (the case script `source`) and judges each; a NURBS
/// twin ([`twin_base`]) is judged by the twin gate ([`twin_compare`]) against its point's run
/// as well, once its own expectation holds.
#[must_use]
pub fn check(source: &str, file: &PointFile) -> Vec<Checked> {
    let runs: Vec<Result<(Answer, Option<Brep>), String>> =
        file.points.iter().map(|p| scx_run(source, p)).collect();
    file.points
        .iter()
        .zip(&runs)
        .map(|(p, run)| match run {
            Ok((a, body)) => {
                let mut status = judge(p, a);
                let base = twin_base(file, p)
                    .and_then(|b| file.points.iter().position(|q| q.name == b.name))
                    .and_then(|i| runs.get(i))
                    .and_then(|r| r.as_ref().ok());
                if let (Status::Holds, Some((a0, body0))) = (&status, base) {
                    let reach = body0.as_ref().map_or(0.0, crate::pin::resolution)
                        + body.as_ref().map_or(0.0, crate::pin::resolution);
                    let gate = twin_compare((a0, body0.as_ref()), (a, body.as_ref()), reach);
                    if let Err(w) = twin_stands(p, Kernel::Scx, &gate) {
                        status = Status::Twin(w);
                    }
                }
                Checked {
                    name: p.name.clone(),
                    status,
                    answer: Some(a.clone()),
                    remark: remark(p, a),
                }
            }
            Err(e) => Checked {
                name: p.name.clone(),
                status: Status::Stale(e.clone()),
                answer: None,
                remark: None,
            },
        })
        .collect()
}

/// `file` with every [`Status::Fixed`] point of `checked` adopted: its expectation becomes
/// `match` (or `ahead`), the row it stands for kept. Other points are left as they are: a
/// known point that records a valid body is judged by hand (it is never [`Status::Fixed`]); a
/// truth point's volume and allowance come from its derivation, never from a run, so adopting
/// never touches them (a truth point is never [`Status::Fixed`]). Where the point carries a
/// judgement of either kernel ([`Judged`]) the pin's is kept and scx's new answer is
/// `undecided`, so adopting never makes a pass there.
#[must_use]
pub fn adopt(file: &PointFile, checked: &[Checked]) -> PointFile {
    let mut out = file.clone();
    for p in &mut out.points {
        let fixed = checked.iter().find(|c| c.name == p.name).map(|c| &c.status);
        if let Some(Status::Fixed(a)) = fixed {
            p.expect = if *a == Agreement::Ahead {
                Expect::Ahead
            } else {
                Expect::Match
            };
            // the point holds evidence against a body, and scx's is a new one: not judged yet
            if !p.judged.is_empty() {
                p.judged.insert(Kernel::Scx, Judged::Undecided);
            }
        }
    }
    out
}

/// One line of a report: the point, how it stands, and why where it does not hold.
#[must_use]
pub fn report_line(c: &Checked) -> String {
    let why = match &c.status {
        Status::Holds => String::new(),
        Status::Regressed(w) | Status::Stale(w) | Status::Twin(w) => format!(": {w}"),
        Status::Fixed(a) => format!(
            ": now {}; update the expectation (scx-lab points adopt) so the fix is recorded",
            if *a == Agreement::Ahead {
                "ahead of the pin"
            } else {
                "a match with the pin"
            }
        ),
    };
    let remark = match (&c.status, &c.remark) {
        // a regressed truth point's reason already carries it
        (Status::Holds, Some(r)) => format!(" ({r})"),
        _ => String::new(),
    };
    format!("{} {}{why}{remark}", c.status.word(), c.name)
}

/// A new point from the case at `values` (every parameter given or defaulted), with the pin's
/// `pin` answer: its expectation is what scx's answer and the pin's show, a known failure
/// needing `row`. With `known`, scx's answer is recorded as a known failure even where it is
/// the pin's own (both refuse a case that can be built).
///
/// # Errors
///
/// The values not fitting the case, a name not plain, or a failing answer with no row.
pub fn new_point(
    source: &str,
    name: &str,
    note: &str,
    row: Option<&str>,
    signature: Option<&str>,
    mode: Mode,
    values: &Point,
    pin: &Answer,
    known: bool,
) -> Result<TestPoint, String> {
    if !plain(name) {
        return Err("a point's name is letters, digits and _, 1 to 64".to_string());
    }
    let case = load(source, values).map_err(|e| e.to_string())?;
    let point = TestPoint {
        name: name.to_string(),
        note: note.to_string(),
        row: row.map(str::to_string),
        signature: signature.map(str::to_string),
        mode,
        full_only: false,
        values: case.point.clone(),
        pin: pin.clone(),
        pin_wrong: None,
        expect: Expect::Match,
        judged: BTreeMap::new(),
        twin_known: Vec::new(),
        equivalence: None,
    };
    let answer = scx_answer(source, &point)?;
    if known && row.is_none() {
        return Err("a known failure is owned by a row: --row PFxxxx".to_string());
    }
    let expect = match agreement(&answer, pin) {
        _ if known => Expect::Known(answer),
        Agreement::Match => Expect::Match,
        Agreement::Ahead => Expect::Ahead,
        Agreement::Differ(_) if row.is_some() => Expect::Known(answer),
        Agreement::Differ(w) => {
            return Err(format!(
                "scx differs from the pin ({w}): a known failure needs --row PFxxxx"
            ));
        }
    };
    let out = TestPoint { expect, ..point };
    // the values must read back as they are written
    PointFile::parse(
        &PointFile {
            pin_commit: "0000000".to_string(),
            points: vec![out.clone()],
        }
        .to_text(),
    )?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::{
        Agreement, Answer, Checked, Expect, Free, PinWrong, PointFile, Status, TestPoint, Truth,
        TruthRight, adopt, judge, remark, report_line,
    };
    use crate::case::{Point, Value};
    use crate::run::Mode;

    fn clean(volume: f64) -> Answer {
        Answer {
            rank: 4,
            outcome: "clean".to_string(),
            not_made: None,
            volume: Some(volume),
            area: Some(100.0),
            counts: Some([6, 12, 8]),
            smooth: false,
        }
    }

    fn refused(node: usize, name: &str) -> Answer {
        Answer {
            rank: 0,
            outcome: name.to_string(),
            not_made: Some((node, "refused".to_string(), name.to_string())),
            volume: None,
            area: None,
            counts: None,
            smooth: false,
        }
    }

    fn point(pin: Answer, expect: Expect) -> TestPoint {
        let values: Point = [
            ("w".to_string(), Value::Num(6.0)),
            ("cross".to_string(), Value::Text("face_mid".to_string())),
        ]
        .into();
        TestPoint {
            name: "p".to_string(),
            note: "a note".to_string(),
            row: Some("PF5896".to_string()),
            signature: Some("sig_a".to_string()),
            mode: Mode::Sample,
            full_only: false,
            values,
            pin,
            pin_wrong: None,
            expect,
            judged: std::collections::BTreeMap::new(),
            twin_known: Vec::new(),
            equivalence: None,
        }
    }

    /// PF7108: where the pin's valid body is wrong, a body of scx's equal to it is not a fix;
    /// the line reads back, and is for a known point whose pin body passes its check.
    #[test]
    fn a_wrong_pin_body_is_not_a_fix_to_reach() {
        let mut p = point(clean(10.0), Expect::Known(refused(3, "blend_trim")));
        assert!(matches!(judge(&p, &clean(10.0)), Status::Fixed(_)));
        for truth in [None, Some(9.5)] {
            p.pin_wrong = Some(PinWrong {
                bug: "a-slug".to_string(),
                truth,
            });
            assert!(matches!(judge(&p, &clean(10.0)), Status::Regressed(_)));
            let f = PointFile {
                pin_commit: "6b3886e7c2".to_string(),
                points: vec![p.clone()],
            };
            assert_eq!(PointFile::parse(&f.to_text()), Ok(f));
        }
        for bad in [
            "a-slug",
            "a-slug truth",
            "a-slug truth NaN",
            "a slug refuse",
        ] {
            assert_eq!(PinWrong::parse(bad), None, "{bad}");
        }
        assert!(matches!(
            judge(&p, &refused(3, "blend_trim")),
            Status::Holds
        ));
        let file = |p: TestPoint| PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![p],
        };
        for bad in [
            TestPoint {
                expect: Expect::Match,
                ..p.clone()
            },
            TestPoint {
                pin: refused(3, "NoRoom"),
                pin_wrong: Some(PinWrong {
                    bug: "a-slug".to_string(),
                    truth: None,
                }),
                ..p
            },
        ] {
            let e = PointFile::parse(&file(bad).to_text()).unwrap_err();
            assert!(e.contains("pin_wrong"), "{e}");
        }
    }

    /// PF6877: where the pin refuses and the truth is derived, a wrong body of scx's is not
    /// ahead of the pin.
    #[test]
    fn a_wrong_body_where_the_pin_refuses_is_not_ahead() {
        let mut p = point(
            refused(3, "TooLarge"),
            Expect::Known(refused(3, "blend_too_large")),
        );
        assert!(matches!(
            judge(&p, &clean(8.0)),
            Status::Fixed(Agreement::Ahead)
        ));
        p.pin_wrong = Some(PinWrong {
            bug: "a-slug".to_string(),
            truth: Some(9.5),
        });
        assert!(matches!(judge(&p, &clean(8.0)), Status::Regressed(_)));
        assert!(matches!(
            judge(&p, &refused(3, "blend_too_large")),
            Status::Holds
        ));
        let f = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![p],
        };
        assert_eq!(PointFile::parse(&f.to_text()), Ok(f));
    }

    #[test]
    fn a_file_reads_back_as_written() {
        let f = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![
                point(clean(312.5), Expect::Match),
                TestPoint {
                    name: "q".to_string(),
                    row: None,
                    signature: None,
                    mode: Mode::Prove,
                    ..point(refused(3, "NoRoom"), Expect::Ahead)
                },
                TestPoint {
                    name: "r".to_string(),
                    ..point(clean(1.0 / 3.0), Expect::Known(refused(3, "blend_trim")))
                },
            ],
        };
        let text = f.to_text();
        let back = PointFile::parse(&text);
        assert_eq!(back.as_ref(), Ok(&f), "{text}");
        assert_eq!(back.map(|b| b.to_text()), Ok(text));
    }

    /// PF8070: `runs full` reads back as written, right after the mode, is given once and in
    /// no other word, and a file without it reads as before. Adopting a fix keeps it.
    #[test]
    fn the_full_runs_mark_reads_back_and_is_kept() {
        let plain = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![point(clean(10.0), Expect::Known(refused(3, "blend_trim")))],
        };
        assert!(!plain.to_text().contains("runs"));
        let mut f = plain.clone();
        f.points[0].full_only = true;
        let text = f.to_text();
        assert!(
            text.contains("\n  mode sample\n  runs full\n  param "),
            "{text}"
        );
        assert_eq!(PointFile::parse(&text), Ok(f.clone()));
        assert_eq!(text.replace("  runs full\n", ""), plain.to_text());
        for bad in ["  runs\n", "  runs regular\n", "  runs full\n  runs full\n"] {
            let t = text.replace("  runs full\n", bad);
            assert!(PointFile::parse(&t).is_err(), "{bad:?}");
        }
        let fixed = Checked {
            name: "p".to_string(),
            status: Status::Fixed(Agreement::Match),
            answer: Some(clean(10.0)),
            remark: None,
        };
        let after = adopt(&f, &[fixed]);
        assert_eq!(after.points[0].expect, Expect::Match);
        assert!(after.points[0].full_only);
    }

    /// PF8070: what each setting takes. A branch skips the marked points and no others, but
    /// for the point an unmarked twin is gated against; a case it changed runs whole; no
    /// setting, and any that does not read, runs everything.
    #[test]
    fn a_branch_skips_the_marked_points_and_any_doubt_runs_everything() {
        let named = |name: &str, w: f64, on: bool, full_only: bool| {
            let mut p = point(clean(10.0), Expect::Match);
            p.name = name.to_string();
            p.values.insert("w".to_string(), Value::Num(w));
            let nurbs = if on { "on" } else { "off" };
            p.values.insert(
                crate::case::NURBS.to_string(),
                Value::Text(nurbs.to_string()),
            );
            p.full_only = full_only;
            p
        };
        let f = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![
                named("a", 1.0, false, false),
                named("a_nurbs", 1.0, true, true),
                named("b", 2.0, false, true),
                named("b_nurbs", 2.0, true, true),
                named("c", 3.0, false, true),
                named("c_nurbs", 3.0, true, false),
            ],
        };
        let taken = |setting: Option<&str>| {
            let t = super::Runs::of(setting).take("cube", &f);
            assert_eq!(t.pin_commit, f.pin_commit);
            t.points.iter().map(|p| p.name.clone()).collect::<Vec<_>>()
        };
        let all = ["a", "a_nurbs", "b", "b_nurbs", "c", "c_nurbs"];
        let regular = ["a", "c", "c_nurbs"];
        assert_eq!(taken(Some("regular")), regular);
        assert_eq!(taken(Some("regular:other,cube_2")), regular);
        assert_eq!(taken(Some("regular:cube")), all);
        assert_eq!(taken(Some("regular:other,cube")), all);
        for doubt in [
            None,
            Some(""),
            Some("all"),
            Some("Regular"),
            Some("regular "),
            Some("regular:"),
            Some("regular:other,"),
            Some("regular:../x"),
            Some("branch"),
        ] {
            assert_eq!(taken(doubt), all, "{doubt:?}");
        }
        // a marked twin comes with the point it is gated against
        assert_eq!(taken(Some("marked")), ["a", "a_nurbs", "b", "b_nurbs", "c"]);
    }

    #[test]
    fn a_file_out_of_the_format_is_refused_by_line() {
        let ok = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![point(clean(1.0), Expect::Match)],
        }
        .to_text();
        assert!(PointFile::parse(&ok).is_ok());
        let cases = [
            ("a version", ok.replace("points 1", "points 2")),
            ("no pin commit", ok.replace("pin 6b3886e7c2\n", "")),
            ("a bad row", ok.replace("row PF5896", "row 5896")),
            ("no expect", ok.replace("  expect match\n", "")),
            (
                "no params",
                ok.replace("  param w 6.0\n", "")
                    .replace("  param cross face_mid\n", ""),
            ),
            (
                "a repeated param",
                ok.replace("  param w 6.0\n", "  param w 6.0\n  param w 7.0\n"),
            ),
            (
                "known without scx",
                ok.replace("expect match", "expect known"),
            ),
            (
                "a stray scx",
                format!("{ok}  scx {{\"outcome\":\"clean\",\"rank\":4}}\n"),
            ),
            ("an unknown line", format!("{ok}  colour red\n")),
            (
                "a repeated point",
                format!(
                    "{ok}{}",
                    ok.split_once("\npoint")
                        .map_or(String::new(), |(_, r)| format!("\npoint{r}"))
                ),
            ),
        ];
        for (what, text) in cases {
            assert!(PointFile::parse(&text).is_err(), "{what} read");
        }
        // a known failure needs the row that owns it
        let known = point(clean(1.0), Expect::Known(refused(3, "x")));
        let text = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![TestPoint { row: None, ..known }],
        }
        .to_text();
        assert!(PointFile::parse(&text).is_err_and(|e| e.contains("owned by a row")));
    }

    #[test]
    fn answers_agree_as_a_pin_does() {
        assert_eq!(
            super::agreement(&clean(312.5), &clean(312.5)),
            Agreement::Match
        );
        // within the allowance, and beyond it
        assert_eq!(
            super::agreement(&clean(312.5 * 1.00005), &clean(312.5)),
            Agreement::Match
        );
        assert!(matches!(
            super::agreement(&clean(312.5 * 1.001), &clean(312.5)),
            Agreement::Differ(_)
        ));
        // counts are information: the pin splits faces and edges its own way
        let mut other = clean(312.5);
        other.counts = Some([7, 12, 8]);
        assert_eq!(super::agreement(&other, &clean(312.5)), Agreement::Match);
        let mut more_area = clean(312.5);
        more_area.area = Some(100.5);
        assert!(matches!(
            super::agreement(&more_area, &clean(312.5)),
            Agreement::Differ(_)
        ));
        // neither made
        assert_eq!(
            super::agreement(&refused(2, "a"), &refused(3, "b")),
            Agreement::Match
        );
        // both invalid; a miss of the script's own expectation is no match, shared or not
        let ranked = |rank: u8| Answer {
            rank,
            ..clean(312.5)
        };
        assert_eq!(super::agreement(&ranked(1), &ranked(1)), Agreement::Match);
        for (a, b) in [(2, 2), (1, 2), (2, 1), (0, 2), (2, 0), (0, 1)] {
            assert!(
                matches!(
                    super::agreement(&ranked(a), &ranked(b)),
                    Agreement::Differ(_)
                ),
                "{a} {b}"
            );
        }
        // scx builds where the pin refuses; the reverse
        assert_eq!(
            super::agreement(&clean(1.0), &refused(3, "NoRoom")),
            Agreement::Ahead
        );
        assert!(matches!(
            super::agreement(&refused(3, "x"), &clean(1.0)),
            Agreement::Differ(_)
        ));
        // the lab's own refusal of a side is no kernel answer: never ahead, matched only by
        // the same lab refusal
        assert!(matches!(
            super::agreement(&clean(1.0), &refused(3, "lab_bend_unread")),
            Agreement::Differ(_)
        ));
        assert!(matches!(
            super::agreement(&refused(3, "x"), &refused(3, "lab_bend_unread")),
            Agreement::Differ(_)
        ));
        assert_eq!(
            super::agreement(&refused(3, "lab_no_edges"), &refused(3, "lab_no_edges")),
            Agreement::Match
        );
    }

    #[test]
    fn a_point_passes_regresses_or_is_fixed() {
        // match: holds while scx matches, regresses when it refuses
        let m = point(clean(10.0), Expect::Match);
        assert_eq!(judge(&m, &clean(10.0)), Status::Holds);
        assert!(matches!(judge(&m, &refused(3, "x")), Status::Regressed(_)));
        assert!(matches!(judge(&m, &clean(11.0)), Status::Regressed(_)));
        // ahead: holds while the pin is behind
        let a = point(refused(3, "NoRoom"), Expect::Ahead);
        assert_eq!(judge(&a, &clean(1.0)), Status::Holds);
        assert!(matches!(judge(&a, &refused(3, "x")), Status::Regressed(_)));
        // known: holds on the same failure, regresses on another, and a match is a fix that
        // fails until the expectation is updated
        let k = point(clean(10.0), Expect::Known(refused(3, "blend_trim")));
        assert_eq!(judge(&k, &refused(3, "blend_trim")), Status::Holds);
        assert!(matches!(
            judge(&k, &refused(2, "blend_trim")),
            Status::Regressed(_)
        ));
        assert!(matches!(
            judge(&k, &refused(3, "other")),
            Status::Regressed(_)
        ));
        assert_eq!(judge(&k, &clean(10.0)), Status::Fixed(Agreement::Match));
        assert!(!judge(&k, &clean(10.0)).passes());
        // a known wrong body near the pin's holds only as recorded (PF7099): any move is judged
        // by hand, never a match with the pin's wrong body (f2_3's figures: the failure and the
        // truth, 5.5e-7 of the volume apart)
        let wrong = point(
            clean(135_669.260_552),
            Expect::Known(clean(135_669.260_552)),
        );
        assert_eq!(judge(&wrong, &clean(135_669.260_552)), Status::Holds);
        assert_eq!(judge(&wrong, &clean(135_669.260_552 + 1e-5)), Status::Holds);
        assert!(matches!(
            judge(&wrong, &clean(135_669.334_937)),
            Status::Regressed(w) if w.contains("body changed")
        ));
        // the same body with a trim fitted anew: its area moves, its volume does not
        let mut refit = clean(135_669.260_552);
        refit.area = refit.area.map(|a| a * (1.0 + 2.5e-8));
        assert_eq!(judge(&wrong, &refit), Status::Holds);
        // a refusal the pin makes too is still a known failure; building it is ahead of the pin
        let both = point(
            refused(3, "TooLarge"),
            Expect::Known(refused(3, "blend_via_setback")),
        );
        assert_eq!(
            judge(&both, &refused(3, "blend_via_setback")),
            Status::Holds
        );
        assert_eq!(judge(&both, &clean(1.0)), Status::Fixed(Agreement::Ahead));
        assert!(matches!(
            judge(&both, &refused(3, "other")),
            Status::Regressed(_)
        ));
    }

    #[test]
    fn a_twin_gate_compares_every_dimension_and_names_each_missing_piece_of_evidence() {
        use super::{Dim, diff_dims, twin_compare};
        let dims =
            |off: &Answer, on: &Answer| diff_dims(&twin_compare((off, None), (on, None), 1e-6));
        // both valid but no body read back: the lost readback, and the patches and shape it
        // leaves uncompared, each named; never the same
        let lost = [Dim::Readback, Dim::UndecidedPatches, Dim::UndecidedShape];
        assert_eq!(dims(&clean(312.5), &clean(312.5)), lost.into());
        // the volume past its warning threshold is named beside the missing bodies
        let mut far = clean(312.5);
        far.volume = Some(312.5 + 2e-4);
        let mut want = std::collections::BTreeSet::from(lost);
        want.insert(Dim::Volume);
        assert_eq!(dims(&clean(312.5), &far), want);
        let mut near = clean(312.5);
        near.volume = Some(312.5 + 0.5e-4);
        assert_eq!(dims(&clean(312.5), &near), lost.into());
        // a volume not measured is its own undecided dimension
        let mut unmeasured = clean(312.5);
        unmeasured.volume = None;
        let mut want = std::collections::BTreeSet::from(lost);
        want.insert(Dim::UndecidedVolume);
        assert_eq!(dims(&clean(312.5), &unmeasured), want);
        // a verdict differs: built off, refused on; both refused is the same verdict
        assert_eq!(dims(&clean(1.0), &refused(3, "x")), [Dim::Verdict].into());
        assert!(dims(&refused(2, "a"), &refused(3, "b")).is_empty());
    }

    /// Review 1222xO: a face count the case does not expect says nothing of the rest. A volume
    /// apart is reported beside it, and a body that fails its check is told from one that
    /// passes it and only misses the count.
    #[test]
    fn a_count_apart_hides_no_volume_or_check_apart() {
        use super::{Dim, Kernel, Right, TwinKnown, diff_dims, twin_compare, twin_stands};
        let diffs = |off: &Answer, on: &Answer| twin_compare((off, None), (on, None), 1e-6);
        let ranked = |rank, outcome: &str, volume| Answer {
            rank,
            outcome: outcome.to_string(),
            ..clean(volume)
        };
        let lost = [Dim::Readback, Dim::UndecidedPatches, Dim::UndecidedShape];
        let with = |more: &[Dim]| lost.iter().chain(more).copied().collect();
        // the count alone, then the same count with another volume, one or both missing it
        let count = ranked(2, "differs", 312.5);
        let far = ranked(2, "differs", 313.0);
        assert_eq!(
            diff_dims(&diffs(&clean(312.5), &count)),
            with(&[Dim::Verdict])
        );
        let both = diffs(&clean(312.5), &far);
        assert_eq!(diff_dims(&both), with(&[Dim::Verdict, Dim::Volume]));
        assert_eq!(diff_dims(&diffs(&count, &far)), with(&[Dim::Volume]));
        // a line that records the count alone does not stand for the volume
        let mut p = point(clean(312.5), Expect::Match);
        p.twin_known = vec![TwinKnown {
            kernel: Kernel::Scx,
            owner: "PF7235".to_string(),
            dims: with(&[Dim::Verdict]),
            right: Right::Analytic,
        }];
        assert!(twin_stands(&p, Kernel::Scx, &diffs(&clean(312.5), &count)).is_ok());
        assert!(twin_stands(&p, Kernel::Scx, &both).is_err_and(|w| w.contains("new: volume")),);
        // a failed check is a verdict of its own beside a valid body and beside a missed count
        let bad = ranked(1, "invalid", 312.5);
        for good in [&clean(312.5), &count] {
            for d in [diffs(good, &bad), diffs(&bad, good)] {
                assert_eq!(diff_dims(&d), [Dim::Verdict].into());
                assert!(d.iter().any(|x| x.what.contains("(rank 1)")), "{d:?}");
            }
        }
        assert!(diffs(&bad, &bad).is_empty());
    }

    #[test]
    fn a_known_twin_line_stands_only_for_the_discrepancies_it_records() {
        use super::{Dim, Kernel, Right, TwinDiff, TwinKnown, twin_standing};
        let diff = |dim| TwinDiff {
            dim,
            what: "x".to_string(),
        };
        let known = TwinKnown {
            kernel: Kernel::Scx,
            owner: "PF6007".to_string(),
            dims: [Dim::Patches].into(),
            right: Right::Undecided,
        };
        assert_eq!(twin_standing(&[], &[]), Ok(()));
        assert_eq!(twin_standing(&[diff(Dim::Patches)], &[&known]), Ok(()));
        // a new discrepancy beside the recorded one is not hidden by it
        assert!(
            twin_standing(&[diff(Dim::Patches), diff(Dim::Volume)], &[&known])
                .is_err_and(|w| w.contains("new: volume"))
        );
        // another discrepancy in place of the recorded one: new and resolved
        assert!(
            twin_standing(&[diff(Dim::UndecidedPatches)], &[&known]).is_err_and(|w| w
                .contains("new: undecided-patches")
                && w.contains("resolved: patches"))
        );
        // a recorded shape uncertainty does not waive a lost body or measurement
        let shape = TwinKnown {
            dims: [Dim::UndecidedShape].into(),
            ..known.clone()
        };
        for lost in [Dim::Readback, Dim::UndecidedPatches, Dim::UndecidedVolume] {
            assert!(
                twin_standing(&[diff(Dim::UndecidedShape), diff(lost)], &[&shape])
                    .is_err_and(|w| w.contains(&format!("new: {}", lost.word()))),
                "{lost:?}"
            );
        }
        // a recorded face count stands for that pair alone
        let faces = TwinKnown {
            dims: [Dim::Faces([10, 14])].into(),
            ..known.clone()
        };
        assert_eq!(
            twin_standing(&[diff(Dim::Faces([10, 14]))], &[&faces]),
            Ok(())
        );
        assert!(
            twin_standing(&[diff(Dim::Faces([10, 30]))], &[&faces]).is_err_and(|w| w
                .contains("new: faces:10/30")
                && w.contains("resolved: faces:10/14"))
        );
        assert!(twin_standing(&[], &[&known]).is_err_and(|w| w.contains("now agrees")));
        assert!(twin_standing(&[diff(Dim::Shape)], &[]).is_err());
        // two rows, each its own dimensions of one kernel's: together they are the record
        let both = [&known, &shape];
        let (patches, unread) = (diff(Dim::Patches), diff(Dim::UndecidedShape));
        assert_eq!(twin_standing(&[patches.clone(), unread], &both), Ok(()));
        assert!(
            twin_standing(&[patches], &both)
                .is_err_and(|w| w.contains("resolved: undecided-shape"))
        );
    }

    #[test]
    fn twin_lines_read_back_and_a_bad_one_is_refused() {
        let mut t = point(clean(1.0), Expect::Match);
        t.twin_known = vec![
            super::TwinKnown {
                kernel: super::Kernel::Scx,
                owner: "PF6001".to_string(),
                dims: [super::Dim::Verdict].into(),
                right: super::Right::Analytic,
            },
            super::TwinKnown {
                kernel: super::Kernel::Scx,
                owner: "PF6008".to_string(),
                dims: [super::Dim::Volume].into(),
                right: super::Right::Analytic,
            },
            super::TwinKnown {
                kernel: super::Kernel::Pin,
                owner: "round-recognises-planes".to_string(),
                dims: [
                    super::Dim::Faces([10, 9]),
                    super::Dim::Volume,
                    super::Dim::Shape,
                ]
                .into(),
                right: super::Right::Undecided,
            },
        ];
        t.equivalence = Some(super::Equivalence {
            required: true,
            why: "the chamfer stays on the inputs' trims".to_string(),
        });
        let f = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![t],
        };
        let text = f.to_text();
        assert!(
            text.contains(
                "  twin scx PF6001 verdict right=analytic\n  twin scx PF6008 volume \
                 right=analytic\n  twin pin round-recognises-planes \
                 faces:10/9,volume,shape right=undecided\n  equivalence required the chamfer stays on the \
                 inputs' trims\n"
            ),
            "{text}"
        );
        assert_eq!(PointFile::parse(&text).as_ref(), Ok(&f), "{text}");
        for bad in [
            "twin scx slug verdict right=analytic",
            "twin both PF1 verdict right=analytic",
            "twin pin",
            "twin scx PF1 right=analytic",
            "twin scx PF1 verdict",
            "twin scx PF1 faces right=analytic",
            "twin scx PF1 faces:9 right=analytic",
            "twin scx PF1 faces:9/9 right=analytic",
            "twin scx PF1 verdict right=off",
            "twin scx PF1 verdict right=nurbs\n  twin scx PF2 verdict right=nurbs",
        ] {
            let t = text.replace(
                "  twin pin round-recognises-planes faces:10/9,volume,shape right=undecided",
                &format!("  {bad}"),
            );
            assert!(PointFile::parse(&t).is_err(), "{bad} read");
        }
        // a twin line without its equivalence line
        let t = text.replace(
            "  equivalence required the chamfer stays on the inputs' trims\n",
            "",
        );
        assert!(PointFile::parse(&t).is_err_and(|w| w.contains("equivalence")));
    }

    fn truth(v: f64, tol: f64) -> Expect {
        Expect::Truth(Truth {
            volume: v,
            tol,
            bug: "chamfer-held-at-feet-short-on-a-round".to_string(),
        })
    }

    #[test]
    fn a_truth_point_reads_back_as_written_and_a_bad_one_is_refused() {
        let f = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![point(clean(21705.53677), truth(21698.958085, 1e-3))],
        };
        let text = f.to_text();
        assert!(
            text.contains(
                "  expect truth 21698.958085 tol 0.001 bug chamfer-held-at-feet-short-on-a-round\n"
            ),
            "{text}"
        );
        let back = PointFile::parse(&text);
        assert_eq!(back.as_ref(), Ok(&f), "{text}");
        assert_eq!(back.map(|b| b.to_text()), Ok(text.clone()));
        // `2e-4` reads as 0.0002
        let short = text.replace("tol 0.001", "tol 2e-4");
        assert!(PointFile::parse(&short).is_ok_and(|b| matches!(
            &b.points[0].expect,
            Expect::Truth(t) if (t.tol - 2e-4).abs() < 1e-18
        )));
        let line = "expect truth 21698.958085 tol 0.001 bug chamfer-held-at-feet-short-on-a-round";
        for (what, bad) in [
            ("no figures", "expect truth"),
            ("no tol", "expect truth 21698.958085 bug x"),
            ("no slug", "expect truth 21698.958085 tol 0.001"),
            ("a zero allowance", "expect truth 21698.958085 tol 0 bug x"),
            (
                "a negative allowance",
                "expect truth 21698.958085 tol -1 bug x",
            ),
            ("a volume not a number", "expect truth big tol 0.001 bug x"),
            ("a slug not plain", "expect truth 1 tol 0.001 bug docs/12"),
            ("words over", "expect truth 1 tol 0.001 bug x y"),
        ] {
            let t = text.replace(line, bad);
            assert!(
                PointFile::parse(&t).is_err_and(|e| e.contains("expect truth V tol T bug SLUG")
                    || e.contains("match, ahead, known, truth V")),
                "{what} read"
            );
        }
        // a truth point has no scx line
        let stray = text.replace(
            line,
            &format!("{line}\n  scx {{\"outcome\":\"clean\",\"rank\":4}}"),
        );
        assert!(PointFile::parse(&stray).is_err_and(|e| e.contains("known failure only")));
        // and needs no row
        let no_row = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![TestPoint {
                row: None,
                ..point(clean(2.0), truth(1.0, 1e-6))
            }],
        };
        assert!(PointFile::parse(&no_row.to_text()).is_ok());
    }

    #[test]
    fn a_truth_point_holds_only_at_the_truth_and_reports_the_pin_without_failing_on_it() {
        // the pin 6.58 above the truth, its docs/12 miss
        let p = point(clean(21705.53677), truth(21698.958085, 1e-3));
        // scx at the truth: holds, however far the pin is
        let at = clean(21698.958397);
        assert_eq!(judge(&p, &at), Status::Holds);
        let r = remark(&p, &at).unwrap_or_default();
        assert!(r.contains("scx at it"), "{r}");
        assert!(r.contains("the pin off by +6.57"), "{r}");
        assert!(r.contains("scx is right") && !r.contains("retire"), "{r}");
        // scx moved off it (by more than the allowance either way): fails
        for v in [21698.96, 21698.957, 21705.53677] {
            let s = judge(&p, &clean(v));
            assert!(
                matches!(&s, Status::Regressed(w) if w.contains("left the truth")),
                "{v}: {s:?}"
            );
        }
        // no valid body: fails
        assert!(matches!(
            judge(&p, &refused(3, "NoRoom")),
            Status::Regressed(_)
        ));
        let invalid = Answer {
            rank: 1,
            outcome: "invalid".to_string(),
            ..clean(21698.958397)
        };
        assert!(matches!(judge(&p, &invalid), Status::Regressed(_)));
        // the pin reaching the truth is reported, not failed: time to review the entry
        let fixed_pin = point(clean(21698.9584), truth(21698.958085, 1e-3));
        assert_eq!(judge(&fixed_pin, &at), Status::Holds);
        let r = remark(&fixed_pin, &at).unwrap_or_default();
        assert!(r.contains("both are right"), "{r}");
        assert!(
            r.contains(
                "review docs/12 chamfer-held-at-feet-short-on-a-round (every case it names)"
            ),
            "{r}"
        );
        // who is right, each way
        let Expect::Truth(t) = &p.expect else {
            return;
        };
        assert_eq!(t.right(&at, &clean(21705.5)), TruthRight::Scx);
        assert_eq!(t.right(&clean(1.0), &at), TruthRight::Pin);
        assert_eq!(t.right(&clean(1.0), &refused(3, "x")), TruthRight::Neither);
        // a point of another expectation has no remark
        assert_eq!(remark(&point(clean(1.0), Expect::Match), &clean(1.0)), None);
    }

    /// Whether `now` at a point known as `was` is adopted, by the check's own judgement; the
    /// point left alone must be the one recorded.
    fn adopted(pin: Answer, was: Answer, now: &Answer) -> Option<Expect> {
        let p = point(pin, Expect::Known(was));
        let checked = [Checked {
            name: p.name.clone(),
            status: judge(&p, now),
            answer: Some(now.clone()),
            remark: None,
        }];
        assert!(!checked[0].status.passes(), "a change always fails first");
        let file = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![p.clone()],
        };
        let after = adopt(&file, &checked).points.remove(0);
        (after != p).then_some(after.expect)
    }

    #[test]
    fn a_known_valid_body_that_changed_is_never_adopted() {
        // f2_3 (PF7099): recorded warned on the pin's wrong volume, now clean on the truth. The
        // new volume is the pin's to 1e-4, which says nothing of either
        let (wrong, right) = (135_669.260_552, 135_669.334_937);
        let warned = |volume| Answer {
            rank: 3,
            outcome: "warned".to_string(),
            ..clean(volume)
        };
        assert_eq!(adopted(clean(wrong), warned(wrong), &clean(right)), None);
        // the rank alone, and the area alone
        assert_eq!(adopted(clean(wrong), warned(wrong), &clean(wrong)), None);
        let mut area = clean(wrong);
        area.area = Some(101.0);
        assert_eq!(adopted(clean(wrong), area, &clean(wrong)), None);
        // the pin refuses: another valid body is not ahead of it by being another
        let pin = refused(3, "NoRoom");
        assert_eq!(adopted(pin.clone(), clean(10.0), &clean(11.0)), None);
        // nor is one whose volume or area is no longer measured, a repaired body's included
        for lose in [
            |a: &mut Answer| a.volume = None,
            |a: &mut Answer| a.area = None,
        ] {
            let mut lost = clean(10.0);
            lose(&mut lost);
            let invalid = Answer {
                rank: 1,
                outcome: "invalid".to_string(),
                ..clean(10.0)
            };
            assert_eq!(adopted(pin.clone(), clean(10.0), &lost), None);
            assert_eq!(adopted(pin.clone(), invalid, &lost), None);
        }
    }

    #[test]
    fn a_known_refusal_built_or_invalid_body_repaired_is_adopted() {
        let pin = refused(3, "NoRoom");
        let was = refused(3, "blend_trim");
        assert_eq!(
            adopted(clean(10.0), was.clone(), &clean(10.0)),
            Some(Expect::Match)
        );
        assert_eq!(adopted(pin, was, &clean(10.0)), Some(Expect::Ahead));
        let invalid = Answer {
            rank: 1,
            outcome: "invalid".to_string(),
            ..clean(11.0)
        };
        assert_eq!(
            adopted(clean(10.0), invalid.clone(), &clean(10.0)),
            Some(Expect::Match)
        );
        // repaired, but not to the pin's body: judged by hand
        assert_eq!(adopted(clean(10.0), invalid, &clean(11.0)), None);
    }

    #[test]
    fn a_free_corner_holds_on_a_valid_body_near_the_pins_and_no_other() {
        let free = Free { tol: 2.0 };
        let smooth = |volume| Answer {
            smooth: true,
            ..clean(volume)
        };
        let p = point(clean(3827.5), Expect::Free(free));
        let file = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![p.clone()],
        };
        let text = file.to_text();
        assert_eq!(PointFile::parse(&text).as_ref(), Ok(&file), "{text}");
        for bad in [
            "expect free tol 0",
            "expect free tol 2 bug a-slug",
            "expect free tol inf",
            "expect free",
        ] {
            let t = text.replace("expect free tol 2", bad);
            assert!(t != text && PointFile::parse(&t).is_err(), "{bad}");
        }
        assert_eq!(judge(&p, &smooth(3827.0)), Status::Holds);
        assert_eq!(
            Answer::from_json(&smooth(3827.0).json()),
            Ok(smooth(3827.0))
        );
        assert!(remark(&p, &smooth(3827.0)).is_some_and(|w| w.contains("-0.500000")));
        // the corner creased: the script's own expectation unmet
        let creased = Answer {
            rank: 2,
            outcome: "differs".to_string(),
            ..clean(3827.0)
        };
        let mut unmeasured = smooth(3827.0);
        unmeasured.volume = None;
        // the last: the script's gate deleted, everything else as it was
        for bad in [
            creased,
            unmeasured,
            smooth(3820.0),
            refused(3, "x"),
            clean(3827.0),
        ] {
            assert!(matches!(judge(&p, &bad), Status::Regressed(_)), "{bad:?}");
        }
    }

    #[test]
    fn adopting_never_rewrites_a_truth() {
        let p = TestPoint {
            name: "t".to_string(),
            ..point(clean(21705.53677), truth(21698.958085, 1e-3))
        };
        let k = TestPoint {
            name: "k".to_string(),
            ..point(clean(10.0), Expect::Known(refused(3, "blend_trim")))
        };
        let file = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![p.clone(), k],
        };
        // scx inside the allowance but not on the figure: the figure stays the derivation's
        let a = clean(21698.958397);
        let checked = vec![
            Checked {
                name: "t".to_string(),
                status: judge(&p, &a),
                answer: Some(a.clone()),
                remark: remark(&p, &a),
            },
            Checked {
                name: "k".to_string(),
                status: Status::Fixed(Agreement::Match),
                answer: Some(clean(10.0)),
                remark: None,
            },
        ];
        let after = adopt(&file, &checked);
        assert_eq!(after.points[0], p);
        assert_eq!(after.points[1].expect, Expect::Match);
        // the report line of a holding truth point carries the comparison
        let line = report_line(&checked[0]);
        assert!(
            line.starts_with("holds t (truth 21698.958085 tol 0.001"),
            "{line}"
        );
    }
}
