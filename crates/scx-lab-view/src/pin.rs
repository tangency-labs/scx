// Written for solidcorex. Apache-2.0.
//! The solidcore side (PF5719, Brett: the pin's result beside scx's): the case at the same
//! point and mode built on the pinned solidcore by scx-lab-pin (PF5730), read from its JSON
//! line.
//!
//! With the `pin` feature (on by default; PF5889, Brett 12-19) the viewer links scx-lab-pin's
//! library and computes the comparison itself: in the browser in a Web Worker of its own (the
//! `lab-worker` program, [`crate::wire::pin_text`]), natively on a thread ([`local`]). scx's
//! side is the viewer's own build, made once and handed over ([`ScxSide`]; lab-one-build-1,
//! Brett 12-20): the comparison runs only the pin, then compares the two bodies. No server
//! builds or compares (the lab server only serves cases); built without the feature the viewer
//! has no solidcore side. The line is the comparison's JSON with both bodies' records
//! (`--bodies`), as `scx-lab-pin run` prints it; the pin's body is drawn from its record, and
//! the two sides' numbers are set out in [`rows`], a row marked where they differ.

use std::collections::BTreeMap;

use scx_lab::json::Json;
use scx_lab::{Mode, Point};

use crate::apart::Marks;
use crate::scene::Scene;

/// One side's numbers as the comparison gives them.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Numbers {
    /// The outcome's name and rank (scx: clean .. not made; pin: valid, invalid, its error).
    pub outcome: (String, u8),
    /// Why the shown shape was not made: node, kind and error name.
    pub not_made: Option<String>,
    /// Whether the shown body passed its own kernel's check (`None` where not made).
    pub valid: Option<bool>,
    /// The check's failures (scx: findings; pin: failed tests), as text.
    pub failures: Vec<String>,
    /// Volume, where measured.
    pub volume: Option<f64>,
    /// Boundary area, where measured.
    pub area: Option<f64>,
    /// An error the measures or the check gave instead of a number.
    pub errors: Vec<String>,
    /// Faces, edges and vertices.
    pub counts: Option<[usize; 3]>,
    /// Faces by surface kind.
    pub surfaces: BTreeMap<String, usize>,
    /// What the NURBS switch converted (PF5895), in words ([`nurbs_text`]); `None` with the
    /// switch off.
    pub nurbs: Option<String>,
}

/// A side's NURBS conversion (`nurbs` in its JSON, [`scx_lab::nurbs`]) in words: `exact`, or
/// how many faces were not converted exactly and why, the curves left, any error.
#[must_use]
pub fn nurbs_text(j: Option<&Json>) -> Option<String> {
    let j = j.filter(|j| !matches!(j, Json::Null))?;
    if let Some(e) = text(j.get("error")) {
        return Some(format!("not converted: {e}"));
    }
    let inputs = j.get("inputs").map_or(&[][..], Json::items);
    let mut inexact: Vec<String> = Vec::new();
    let mut curves = 0;
    for i in inputs {
        curves += i.get("curves_left").and_then(Json::count).unwrap_or(0);
        for f in i.get("inexact").map_or(&[][..], Json::items) {
            inexact.push(format!(
                "node {} face {}: {}",
                i.get("node").and_then(Json::count).unwrap_or(0),
                text(f.get("face")).unwrap_or_default(),
                text(f.get("why")).unwrap_or_default()
            ));
        }
    }
    let faces = if inexact.is_empty() {
        "every face exact".to_string()
    } else {
        format!("{} faces not exact ({})", inexact.len(), inexact.join("; "))
    };
    // scx runs the twin with geometry promotion disabled (PF6194); the pin has no switch
    let promotion = match text(j.get("promotion")).as_deref() {
        Some("disabled") => "; geometry promotion disabled (requested)",
        Some("on") => "; geometry promotion on",
        _ => "",
    };
    Some(format!("{faces}; {curves} curves not NURBS{promotion}"))
}

/// The comparison at one point: both sides' numbers, how they stand, the edges that differ,
/// and the pin's body ready to draw.
#[derive(Debug, Clone)]
pub struct Side {
    /// scx's numbers (scx-lab's report at the scope the comparison checked it at, [`Side::check`]).
    pub scx: Numbers,
    /// The scope the comparison checked scx's side at (its `valid.check`: `full` or
    /// `feature`), `None` for a reply that names none (a program from before scopes were
    /// named: unknown, never taken for either).
    pub check: Option<String>,
    /// The pin's numbers (its native body's).
    pub pin: Numbers,
    /// The pin's body as read into scx, where its counts differ from the native ones (a
    /// closed curve the pin keeps whole is split when opened): faces, edges, vertices.
    pub pin_opened: Option<[usize; 3]>,
    /// How the two stand (scx-lab-pin's `Standing` name: `agree`, `kinds_differ`, ...).
    pub standing: String,
    /// The bodies' comparison verdict (holds, fails, inconclusive), or why there is none.
    pub verdict: Option<String>,
    /// How the edges pair: proved, unpaired, unresolved.
    pub edges: Option<String>,
    /// |scx volume - pin volume|.
    pub volume_gap: Option<f64>,
    /// scx's edges the comparison could not pair, and why ([`Marks`]).
    pub scx_edges: Marks,
    /// The pin's edges with no scx partner, and why.
    pub pin_edges: Marks,
    /// The allowance edges are paired within (mm).
    pub reach: Option<f64>,
    /// The pin's body read into scx, drawn by scx's mesher (the solidcore view's
    /// [`PinSource::ScxMesher`](crate::source::PinSource::ScxMesher); its differing edges
    /// marked), or why there is none.
    pub scene: Result<Scene, String>,
    /// The comparison's own timings, for one computed here: scx-lab-pin's `timing` object
    /// (row PF5877, the program's `--timing` line), timed by this viewer's clock: seconds per
    /// stage, by key, in key order.
    pub timing: Vec<(String, f64)>,
    /// The seconds the whole comparison took where it ran, measured here ([`crate::clock`]):
    /// set by the runner for one computed in-process, `None` for a server's or a program's.
    pub took: Option<f64>,
    /// The rest of the solidcore view (PF5920, PF5921): the pin's own mesh, each source's
    /// provenance, the pin's faces and scx's check of its body beside the pin's.
    pub view: crate::source::PinView,
    /// The pin's body and mesh came apart, before this comparison (`pin_body: "apart"`, a
    /// [`PinBody`] line first): [`Pairing::take`] draws [`Side::scene`] and the view's mesh
    /// from that body, until then they say it is awaited.
    pub body_apart: bool,
}

/// The pin's side alone, read from the line that comes before the comparison
/// (scx-lab-pin's `pin_body_json`, `--body-first`; lab-pin-early-1, Brett 12-20): enough to
/// draw the solidcore view and say the pin's outcome while scx's side and the comparison are
/// still running.
#[derive(Debug, Clone)]
pub struct PinBody {
    /// The pin's numbers (its native body's).
    pub pin: Numbers,
    /// The pin's body read into scx, drawn by scx's mesher, nothing marked, or why there is
    /// none.
    pub scene: Result<Scene, String>,
    /// The pin's own mesh and faces (no check of scx's beside, no marks yet).
    pub view: crate::source::PinView,
}

/// What came from the solidcore side for an ask: the pin's body first, where the route sends it
/// apart, then the comparison or why there is none.
#[derive(Debug, Clone)]
pub enum Got {
    /// The pin's side alone, ahead of the comparison.
    Body(Box<PinBody>),
    /// The comparison, or why there is none: the ask's last word.
    Compared(Result<Box<Side>, String>),
}

/// Why a comparison whose pin body came apart has none to draw: the body line never came.
const BODY_MISSING: &str = "the pin's body did not come before its comparison";

/// The scene of the pin's body in a comparison's JSON (`bodies.pin`), `differ`'s edges
/// marked, or why there is none.
fn pin_scene_of(j: &Json, differ: &Marks) -> Result<Scene, String> {
    let pin = j.get("pin");
    match j.get("bodies").and_then(|b| b.get("pin")) {
        Some(Json::Str(record)) => scene_of(record, differ),
        _ => Err(text(pin.and_then(|p| p.get("read")))
            .filter(|r| r != "opened")
            .map_or_else(
                || "the pin made no body".to_string(),
                |r| format!("the pin's body did not read into scx: {r}"),
            )),
    }
}

/// The pin's side from its own line (`{"stage": "pin_body", ..}`).
///
/// # Errors
///
/// Where the line is not JSON or not a pin body line.
pub fn body_of(line: &str) -> Result<PinBody, String> {
    let j = Json::parse(line.trim()).map_err(|at| format!("not JSON at byte {at}"))?;
    body_from(&j)
}

fn body_from(j: &Json) -> Result<PinBody, String> {
    if text(j.get("stage")).as_deref() != Some("pin_body") {
        return Err("not the pin's body line".to_string());
    }
    let pin = j.get("pin").ok_or("no pin side")?;
    let valid = pin.get("valid").and_then(Json::boolean);
    Ok(PinBody {
        pin: pin_numbers(pin, valid),
        scene: pin_scene_of(j, &Marks::default()),
        view: crate::source::PinView::of(j, &Marks::default()),
    })
}

/// A line from the solidcore side: the pin's body line ([`body_of`]) or the comparison's
/// ([`side_of`]), read once.
///
/// # Errors
///
/// Where the line is neither.
pub fn got_of(line: &str) -> Result<Got, String> {
    let j = Json::parse(line.trim()).map_err(|at| format!("not JSON at byte {at}"))?;
    if j.get("stage").is_some() {
        body_from(&j).map(|b| Got::Body(Box::new(b)))
    } else {
        Ok(Got::Compared(side_from(&j).map(Box::new)))
    }
}

fn text(j: Option<&Json>) -> Option<String> {
    j.and_then(Json::text).map(str::to_string)
}

fn num(j: Option<&Json>) -> Option<f64> {
    j.and_then(Json::num)
}

fn counts(j: &Json) -> Option<[usize; 3]> {
    Some([
        j.get("faces")?.count()?,
        j.get("edges")?.count()?,
        j.get("vertices")?.count()?,
    ])
}

fn surfaces(j: Option<&Json>) -> BTreeMap<String, usize> {
    match j {
        Some(Json::Obj(m)) => m
            .iter()
            .filter_map(|(k, v)| Some((k.clone(), v.count()?)))
            .collect(),
        _ => BTreeMap::new(),
    }
}

fn not_made(j: Option<&Json>) -> Option<String> {
    let n = j.filter(|n| **n != Json::Null)?;
    Some(format!(
        "node {} {} ({})",
        n.get("node").and_then(Json::count).unwrap_or(0),
        text(n.get("name")).unwrap_or_default(),
        text(n.get("kind")).unwrap_or_default()
    ))
}

fn rank(j: &Json) -> u8 {
    j.get("rank")
        .and_then(Json::count)
        .and_then(|r| u8::try_from(r).ok())
        .unwrap_or(0)
}

fn scx_numbers(j: &Json, valid: Option<bool>) -> Numbers {
    Numbers {
        outcome: (text(j.get("outcome")).unwrap_or_default(), rank(j)),
        not_made: not_made(j.get("not_made")),
        valid,
        failures: j
            .get("findings")
            .map_or(&[][..], Json::items)
            .iter()
            .filter_map(Json::text)
            .map(str::to_string)
            .collect(),
        volume: num(j.get("volume")),
        area: num(j.get("area")),
        errors: Vec::new(),
        counts: counts(j),
        surfaces: surfaces(j.get("surfaces")),
        nurbs: nurbs_text(j.get("nurbs")),
    }
}

fn pin_numbers(j: &Json, valid: Option<bool>) -> Numbers {
    let mut errors = Vec::new();
    for (k, what) in [
        ("check_error", "check"),
        ("volume_error", "volume"),
        ("area_error", "area"),
    ] {
        if let Some(e) = text(j.get(k)) {
            errors.push(format!("{what}: {e}"));
        }
    }
    errors.extend(
        j.get("unmet")
            .map_or(&[][..], Json::items)
            .iter()
            .filter_map(|e| text(Some(e))),
    );
    Numbers {
        outcome: (text(j.get("outcome")).unwrap_or_default(), rank(j)),
        not_made: not_made(j.get("not_made")),
        valid,
        failures: j
            .get("failed_tests")
            .map_or(&[][..], Json::items)
            .iter()
            .filter_map(Json::count)
            .map(|t| format!("test #{t}"))
            .collect(),
        volume: num(j.get("volume")),
        area: num(j.get("area")),
        errors,
        counts: counts(j),
        surfaces: surfaces(j.get("surfaces")),
        nurbs: nurbs_text(j.get("nurbs")),
    }
}

/// Reads the comparison's JSON line: both sides' numbers, how they stand and the pin's body
/// (from `bodies.pin`, scx-record's text record of the pin's body read into scx).
///
/// # Errors
///
/// Where the line is not the comparison's JSON.
pub fn side_of(line: &str) -> Result<Side, String> {
    let j = Json::parse(line.trim()).map_err(|at| format!("not JSON at byte {at}"))?;
    side_from(&j)
}

fn side_from(j: &Json) -> Result<Side, String> {
    let scx = j.get("scx").ok_or("no scx side")?;
    let pin = j.get("pin").ok_or("no pin side")?;
    let valid = j.get("valid");
    let valid_of = |k: &str| valid.and_then(|v| v.get(k)).and_then(Json::boolean);
    let diff = j.get("diff").filter(|d| **d != Json::Null);
    let verdict = diff.map(|d| {
        text(d.get("verdict"))
            .or_else(|| text(d.get("error")).map(|e| format!("error: {e}")))
            .unwrap_or_default()
    });
    let scx_edges = Marks::of_scx(diff);
    let pin_edges = Marks::of_pin(diff);
    let pin_n = pin_numbers(pin, valid_of("pin"));
    let pin_opened = pin
        .get("opened")
        .and_then(counts)
        .filter(|o| Some(*o) != pin_n.counts);
    let body_apart = text(j.get("pin_body")).as_deref() == Some("apart");
    let scene = if body_apart {
        Err(BODY_MISSING.to_string())
    } else {
        pin_scene_of(j, &pin_edges)
    };
    Ok(Side {
        scx: scx_numbers(scx, valid_of("scx")),
        check: text(valid.and_then(|v| v.get("check"))),
        pin: pin_n,
        pin_opened,
        standing: text(j.get("pin_vs_scx")).unwrap_or_default(),
        verdict,
        edges: text(j.get("edges")),
        volume_gap: num(j.get("volume_gap")),
        scx_edges,
        reach: crate::apart::reach(diff),
        view: crate::source::PinView::of(j, &pin_edges),
        pin_edges,
        scene,
        timing: Vec::new(),
        took: None,
        body_apart,
    })
}

/// The seconds per stage of a comparison's timing line (`{"timing": {..}}`, row PF5877), its
/// numbers in key order; nothing where the line is not one.
#[must_use]
pub fn timing_of(line: &str) -> Vec<(String, f64)> {
    let j = Json::parse(line.trim()).ok();
    match j.as_ref().and_then(|j| j.get("timing")) {
        Some(Json::Obj(m)) => m
            .iter()
            .filter_map(|(k, v)| v.num().map(|x| (k.clone(), x)))
            .collect(),
        _ => Vec::new(),
    }
}

/// scx's side of a request as the viewer built it, once (lab-one-build-1, Brett 12-20): the
/// lab's report of the shown body at [`ScxSide::check`] and the body it returned. The
/// comparison is handed it and runs only the pin.
#[derive(Debug, Clone)]
pub struct ScxSide {
    /// The input it was built from: the comparison runs on it only for that input.
    pub key: ScxKey,
    /// The report (its mode is the comparison's).
    pub report: scx_lab::run::ModeReport,
    /// The scope the report's check ran at (the viewer's per-edit Feature check).
    pub check: scx_lab::run::Scope,
    /// The shown body, where the report is made.
    pub body: ScxBody,
}

/// What scx's side was built from (t2, zzLA §9): the case (its script's hash), the
/// parameters, the mode and the viewer's build revision ([`crate::app::RELEASE`]). The viewer
/// keeps one local result per input generation, for its own display and the comparison alike;
/// the comparison refuses a side whose key is not its input's.
#[derive(Debug, Clone, PartialEq)]
pub struct ScxKey {
    /// The case script's hash ([`ScxKey::script`]).
    pub source: u64,
    /// The parameters' values.
    pub point: Point,
    /// The proof mode.
    pub mode: Mode,
    /// The viewer's build revision.
    pub rev: std::sync::Arc<str>,
}

impl ScxKey {
    /// The key of the case `source` at `point` under `mode`, built by this viewer.
    #[must_use]
    pub fn new(source: &str, point: &Point, mode: Mode) -> Self {
        Self {
            source: Self::script(source),
            point: point.clone(),
            mode,
            rev: crate::app::RELEASE.into(),
        }
    }

    /// A script's hash (FNV-1a over its bytes: the same in every process and in wasm).
    #[must_use]
    pub fn script(source: &str) -> u64 {
        source.bytes().fold(0xcbf2_9ce4_8422_2325, |h, b| {
            (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
        })
    }
}

/// Whether scx's side `scx` is the build of the case `source` at `point` under `mode` as
/// asked (t2 1220zzLI): its key, captured where it was built and carried unchanged, is the
/// asked input's under this viewer's revision, its report is that mode's Feature report, and
/// a made report carries its body (t2 1221zzMJ). Checked before any kernel runs: in the page
/// before posting, and again where the comparison runs.
///
/// # Errors
///
/// Which part differs, or the made body missing.
pub fn side_fits(source: &str, point: &Point, mode: Mode, scx: &ScxSide) -> Result<(), String> {
    let want = ScxKey::new(source, point, mode);
    let k = &scx.key;
    let why = if k.source != want.source {
        "case script"
    } else if k.point != want.point {
        "parameters"
    } else if k.mode != want.mode {
        "mode"
    } else if k.rev != want.rev {
        "viewer revision"
    } else if scx.report.mode != mode {
        "report's mode"
    } else if scx.check != scx_lab::run::Scope::Feature {
        "report's scope"
    } else {
        // a report made carries its body: a body lost on the way is never compared as none
        // (a kernel refusal, reported without one, still is; t2 1221zzMJ)
        return match (&scx.body, &scx.report.not_made) {
            (ScxBody::Lost(why), _) => Err(format!("scx's body did not come: {why}")),
            (ScxBody::Not, None) => {
                Err("scx's body did not come (its report is made, its body missing)".to_string())
            }
            _ => Ok(()),
        };
    };
    Err(format!(
        "scx's side is of another build ({why} differs from the ask)"
    ))
}

/// scx's side of one input generation (request number) for the comparison: pending until its
/// Feature result comes, then ready (a report, the body made or not: a kernel refusal is still
/// compared) or failed (the script refused, the worker or check failed: nothing to compare).
#[derive(Debug, Clone)]
pub enum ScxState<T = ScxSide> {
    /// Not in yet.
    Pending,
    /// The side to compare.
    Ready(Box<T>),
    /// Why there is none.
    Failed(String),
}

/// What [`PinGate`] has the viewer do with the comparison awaited.
#[derive(Debug, Clone)]
pub enum PinStep<T = ScxSide> {
    /// Run comparison ask `.0` with scx's side `.1`.
    Compare(u64, Box<T>),
    /// Answer comparison ask `.0` with why it cannot run (`.1`).
    Refuse(u64, String),
}

/// The comparison's wait on scx's side, per input generation (t2 1220zzLI): one result per
/// generation, pending, ready or failed; a comparison asked (at once or opened later) is
/// answered from it as soon as it is settled, never left waiting; an edit or a hide drops
/// what was awaited, and a result for another generation is ignored.
#[derive(Debug, Clone)]
pub struct PinGate<T = ScxSide> {
    seq: u64,
    scx: ScxState<T>,
    waits: Option<u64>,
}

impl<T> Default for PinGate<T> {
    fn default() -> Self {
        Self {
            seq: 0,
            scx: ScxState::Pending,
            waits: None,
        }
    }
}

impl<T: Clone> PinGate<T> {
    /// A new input generation `seq`: its side pending, nothing awaited.
    pub fn input(&mut self, seq: u64) {
        self.seq = seq;
        self.scx = ScxState::Pending;
        self.waits = None;
    }

    /// The comparison is hidden: the ask awaited is dropped (the side is kept for a later
    /// opening).
    pub fn hide(&mut self) {
        self.waits = None;
    }

    /// Comparison ask `ask` for the current generation: what to do at once, if its side is
    /// settled.
    pub fn ask(&mut self, ask: u64) -> Option<PinStep<T>> {
        self.waits = Some(ask);
        self.step()
    }

    /// scx's side of generation `seq` settled: what to do for the ask awaited, if any. Another
    /// generation's is ignored; a settled side is not replaced.
    pub fn settle(&mut self, seq: u64, side: Result<T, String>) -> Option<PinStep<T>> {
        if seq != self.seq || !matches!(self.scx, ScxState::Pending) {
            return None;
        }
        self.scx = match side {
            Ok(s) => ScxState::Ready(Box::new(s)),
            Err(why) => ScxState::Failed(why),
        };
        self.step()
    }

    /// Whether a comparison ask is awaiting scx's side.
    #[must_use]
    pub const fn waiting(&self) -> bool {
        self.waits.is_some()
    }

    /// The current generation's side as it stands.
    #[must_use]
    pub const fn state(&self) -> &ScxState<T> {
        &self.scx
    }

    fn step(&mut self) -> Option<PinStep<T>> {
        let step = match &self.scx {
            ScxState::Pending => return None,
            ScxState::Ready(s) => PinStep::Compare(self.waits?, s.clone()),
            ScxState::Failed(why) => PinStep::Refuse(self.waits?, format!("no scx side: {why}")),
        };
        self.waits = None;
        Some(step)
    }
}

/// scx's shown body as it reaches the comparison.
#[derive(Debug, Clone)]
pub enum ScxBody {
    /// Not made (the report says why).
    Not,
    /// Built in this process (the native viewer).
    Here(std::sync::Arc<scx_brep::Brep>),
    /// Its scx-record text, as a worker hands a body on (the browser: the body was built in
    /// another worker); the record reads back bit for bit.
    Record(std::sync::Arc<str>),
    /// Made, but its record did not write, so it did not come (why): never compared as no
    /// body (t2 1221zzMJ).
    Lost(std::sync::Arc<str>),
}

impl ScxBody {
    /// The body as a check's message carries it ([`crate::wire::Checked::body`]): its record,
    /// why a body made has none, or none made.
    #[must_use]
    pub fn carried(body: Option<Result<String, String>>) -> Self {
        match body {
            None => Self::Not,
            Some(Ok(r)) => Self::Record(r.into()),
            Some(Err(why)) => Self::Lost(why.into()),
        }
    }

    /// The body itself.
    ///
    /// # Errors
    ///
    /// A record that does not read.
    pub fn brep(&self) -> Result<Option<scx_brep::Brep>, String> {
        match self {
            Self::Not => Ok(None),
            Self::Lost(why) => Err(why.to_string()),
            Self::Here(b) => Ok(Some(scx_brep::Brep::clone(b))),
            Self::Record(r) => {
                let doc = scx_brep::Document::default();
                scx_record::read_text(r, &doc, scx_record::Limits::default())
                    .map(Some)
                    .map_err(|e| format!("scx's body did not read: {e:?}"))
            }
        }
    }

    /// The body's record, to hand to another worker; `None` where not made.
    ///
    /// # Errors
    ///
    /// A body the record cannot write.
    pub fn record(&self) -> Result<Option<std::sync::Arc<str>>, String> {
        match self {
            Self::Not => Ok(None),
            Self::Lost(why) => Err(why.to_string()),
            Self::Record(r) => Ok(Some(r.clone())),
            Self::Here(b) => scx_record::write_text(b)
                .map(|t| Some(t.into()))
                .map_err(|e| format!("scx's body did not write: {e:?}")),
        }
    }
}

/// scx's side of the case `source` at `point` under `mode` built here, once, and reported at
/// Feature, as the viewer's build and per-edit check give it: for a caller that has no build
/// of its own (tests, a worker asked for a case it did not build).
///
/// # Errors
///
/// The script's refusal at that point.
pub fn scx_side(source: &str, point: &Point, mode: Mode) -> Result<ScxSide, String> {
    let case = scx_lab::load(source, point).map_err(|e| e.to_string())?;
    let stop = scx_num::budget::Stop::new();
    let check = scx_lab::run::Scope::Feature;
    let mut build = scx_lab::run::Build::new(&case, mode, &stop, &crate::clock::now);
    let (report, body, _) = build.report(&case, check, &stop, &crate::clock::now);
    Ok(ScxSide {
        key: ScxKey::new(source, point, mode),
        report,
        check,
        body: body.map_or(ScxBody::Not, |b| ScxBody::Here(b.into())),
    })
}

/// The comparison of the case `source` at `point` with scx's side `scx` as the viewer built it,
/// computed here (the `pin` feature: scx-lab-pin's [`compare_built`](scx_lab_pin::compare_built),
/// which runs only the pin): the JSON line `scx-lab-pin run CASE k=v.. --mode M --check feature
/// --bodies` prints, and its timing line (the pin's stages and the comparison's own work, each
/// timed by [`crate::clock`]; scx's stages are the viewer's). The pin's own mesh is always
/// computed (the solidcore view's Full source, PF5920); `scx_check` also asks scx's check of
/// the pin's body (a worker over the wire does not carry it: `false`). Built without the
/// feature it says so.
///
/// # Errors
///
/// The script's refusal at that point, a body record that does not read, or no `pin` feature.
pub fn local(
    source: &str,
    point: &Point,
    mode: Mode,
    scx: &ScxSide,
    scx_check: bool,
) -> Result<(String, String), String> {
    local_with(source, point, mode, scx, scx_check, None)
}

/// [`local`], the pin's side handed to `body` first as its own line (scx-lab-pin's
/// `pin_body_json`, as `run --body-first` prints it) as soon as the pin has built, before the
/// comparison (lab-pin-early-1); the comparison's line then leaves the pin's record and mesh
/// out (`pin_body: "apart"`). Nothing is handed on where the script refuses.
///
/// # Errors
///
/// As [`local`].
pub fn local_streamed(
    source: &str,
    point: &Point,
    mode: Mode,
    scx: &ScxSide,
    scx_check: bool,
    body: &mut dyn FnMut(String),
) -> Result<(String, String), String> {
    local_with(source, point, mode, scx, scx_check, Some(body))
}

fn local_with(
    source: &str,
    point: &Point,
    mode: Mode,
    scx: &ScxSide,
    scx_check: bool,
    body: Option<&mut dyn FnMut(String)>,
) -> Result<(String, String), String> {
    let half = pin_half(source, point, mode, scx, scx_check)?;
    let apart = body.is_some();
    if let Some(b) = body {
        b(half.body_line());
    }
    Ok(half.compare(apart))
}

/// The pin's half of a comparison ([`pin_half`]): the pin has run and its body can be handed on
/// ([`PinHalf::body_line`]); [`PinHalf::compare`] finishes the comparison. Apart so that the
/// native runner draws the pin's body and takes the next pin run while the comparison runs on
/// its own thread (lab-pin-early-2).
pub struct PinHalf {
    #[cfg(feature = "pin")]
    case: scx_lab::Case,
    #[cfg(feature = "pin")]
    built: scx_lab_pin::Built,
    #[cfg(feature = "pin")]
    pin: scx_lab_pin::side::PinRun,
    #[cfg(feature = "pin")]
    asks: scx_lab_pin::view::Asks,
    #[cfg(not(feature = "pin"))]
    never: std::convert::Infallible,
}

/// Runs the pin on the case `source` at `point` under `mode`, scx's side `scx` as the viewer
/// built it (checked against the input first, [`side_fits`]), as [`local`] does before it
/// compares.
///
/// # Errors
///
/// As [`local`].
pub fn pin_half(
    source: &str,
    point: &Point,
    mode: Mode,
    scx: &ScxSide,
    scx_check: bool,
) -> Result<PinHalf, String> {
    side_fits(source, point, mode, scx)?;
    #[cfg(feature = "pin")]
    {
        let clock = crate::clock::now;
        let case = scx_lab::load(source, point).map_err(|e| e.to_string())?;
        let built = scx_lab_pin::Built {
            report: scx.report.clone(),
            body: scx.body.brep()?,
            check: scx.check,
        };
        let asks = scx_lab_pin::view::Asks {
            pin_mesh: true,
            scx_check,
        };
        // as scx-lab-pin's compare_built runs it
        let certify = built.report.mode == Mode::Prove;
        let pin = scx_lab_pin::side::run_asked(&case, asks, certify, &clock);
        Ok(PinHalf {
            case,
            built,
            pin,
            asks,
        })
    }
    #[cfg(not(feature = "pin"))]
    {
        let _ = scx_check;
        Err(NO_PIN.to_string())
    }
}

impl PinHalf {
    /// The pin's side alone (scx-lab-pin's `pin_body_json`, as `run --body-first` prints it).
    #[must_use]
    pub fn body_line(&self) -> String {
        #[cfg(feature = "pin")]
        {
            scx_lab_pin::pin_body_json(&self.pin, self.asks).line()
        }
        #[cfg(not(feature = "pin"))]
        match self.never {}
    }

    /// The comparison's line and its timing line; with `apart` the line leaves the pin's record
    /// and mesh out (`pin_body: "apart"`), its body having gone ahead ([`PinHalf::body_line`]).
    #[must_use]
    pub fn compare(self, apart: bool) -> (String, String) {
        #[cfg(feature = "pin")]
        {
            let clock = crate::clock::now;
            let s =
                scx_lab_pin::compare_with_pin(&self.case, self.built, self.pin, self.asks, &clock);
            let timing = Json::obj().with("timing", s.timing_json()).line();
            let line = if apart {
                s.json_after_pin_body()
            } else {
                s.json(true)
            };
            (line.line(), timing)
        }
        #[cfg(not(feature = "pin"))]
        {
            let _ = apart;
            match self.never {}
        }
    }
}

/// Why a viewer built without the `pin` feature has no solidcore side: no server compares.
pub const NO_PIN: &str = "this viewer was built without the pin feature: no solidcore side";

/// [`local`]'s comparison line alone, scx's side built here ([`scx_side`]): the line
/// `scx-lab-pin run CASE <args> --mode M --check feature --bodies` prints.
///
/// # Errors
///
/// As [`local`].
pub fn local_line(
    source: &str,
    point: &Point,
    mode: Mode,
    scx_check: bool,
) -> Result<String, String> {
    local(
        source,
        point,
        mode,
        &scx_side(source, point, mode)?,
        scx_check,
    )
    .map(|(line, _)| line)
}

impl Side {
    /// Takes the pin's body and mesh from `body`, the line that came before this comparison
    /// ([`Side::body_apart`]), marking the edges the comparison found apart as a comparison
    /// carrying them marks them.
    fn adopt(&mut self, body: Option<&PinBody>) {
        let Some(b) = body else {
            self.scene = Err(BODY_MISSING.to_string());
            return;
        };
        let marked = |s: &Result<Scene, String>| {
            s.clone().map(|mut s| {
                mark(&mut s, &self.pin_edges);
                s
            })
        };
        self.scene = marked(&b.scene);
        self.view.full = marked(&b.view.full);
        self.view.edge_faces.clone_from(&b.view.edge_faces);
    }

    /// The scope scx's side was checked at, as the labels name it (row PF5778).
    #[must_use]
    pub fn scope(&self) -> &'static str {
        match self.check.as_deref() {
            Some("full") => "Full check",
            Some("feature") => "Feature check",
            _ => "check scope unknown",
        }
    }
}

/// The pin's body from its record, the edges named in `differ` marked. Its mesh is the sampled
/// one whatever mode scx's side ran under: a drawing only, as the pin's own display mesh is.
fn scene_of(record: &str, differ: &Marks) -> Result<Scene, String> {
    let doc = scx_brep::Document::default();
    let body = scx_record::read_text(record, &doc, scx_record::Limits::default())
        .map_err(|e| format!("the pin's record did not read: {e:?}"))?;
    let mut s = Scene::of(&body, scx_num::cert::Proofs::Sample)?;
    mark(&mut s, differ);
    Ok(s)
}

/// Marks the scene's edges as `marks` has them: those proved to have no partner on the other
/// side's body, those neither paired nor proved apart, and what the details say of each;
/// every other mark is cleared (no marks: none).
pub fn mark(s: &mut Scene, marks: &Marks) {
    for e in &mut s.edges {
        e.differs = marks.apart.contains(&e.id);
        e.unresolved = !e.differs && marks.unresolved.contains(&e.id);
        e.why = marks.why.get(&e.id).cloned().unwrap_or_default();
    }
}

/// The solidcore side's state in the viewer: which ask is awaited and the answer, kept apart
/// from the drawing so that the comparison is only ever shown with the body it was asked for
/// (t2 1218zzFP): the table and the marks on both views appear together, once both scx's body
/// and the comparison of the newest request are in. The pin's own body, where its route sends
/// it first ([`Got::Body`]), is drawn as soon as it is in (lab-pin-early-1), unmarked until the
/// comparison comes: only ever the newest request's.
#[derive(Debug, Default)]
pub struct Pairing {
    /// The last ask's number (each ask, and each hiding, takes a new one).
    asks: u64,
    /// The ask awaited and the request it was asked for.
    waiting: Option<(u64, u64)>,
    /// The pin's body of the newest ask, with its request's number, where it came first.
    body: Option<(u64, Box<PinBody>)>,
    /// The newest answer, with its request's number.
    answer: Option<(u64, Result<Box<Side>, String>)>,
}

/// Whether `pairing`'s answer in hand (a body or why there is none) is request `seq`'s.
#[must_use]
pub fn answered(pairing: &Pairing, seq: u64) -> bool {
    pairing.error(seq).is_some() || pairing.side(seq, Some(seq)).is_some()
}

impl Pairing {
    /// Asks for the comparison of request `seq`: the ask's number, for the runner. An answer
    /// for another request is dropped.
    pub fn ask(&mut self, seq: u64) -> u64 {
        self.asks += 1;
        self.waiting = Some((self.asks, seq));
        self.body = None;
        self.answer = None;
        self.asks
    }

    /// The side is hidden: nothing awaited or kept, and any reply still coming is ignored
    /// (showing it again asks anew).
    pub fn hide(&mut self) {
        self.asks += 1;
        self.waiting = None;
        self.body = None;
        self.answer = None;
    }

    /// Whether an answer is awaited.
    pub fn waiting(&self) -> bool {
        self.waiting.is_some()
    }

    /// Takes the runner's answer to ask `ask`: kept if it is the ask awaited (an earlier
    /// ask's, a superseded one's or one from before hiding are dropped). Whether it was kept.
    /// A comparison whose pin body came apart takes its body and mesh from the one in hand.
    pub fn take(&mut self, ask: u64, side: Result<Box<Side>, String>) -> bool {
        match self.waiting {
            Some((a, seq)) if a == ask => {
                self.waiting = None;
                let side = side.map(|mut s| {
                    if s.body_apart {
                        s.adopt(self.body(seq));
                    }
                    s
                });
                self.answer = Some((seq, side));
                true
            }
            _ => false,
        }
    }

    /// Takes the pin's body for ask `ask`, ahead of its comparison: kept if it is the ask
    /// awaited, as [`Pairing::take`] keeps an answer (the comparison is still awaited).
    /// Whether it was kept.
    pub fn take_body(&mut self, ask: u64, body: Box<PinBody>) -> bool {
        match self.waiting {
            Some((a, seq)) if a == ask => {
                self.body = Some((seq, body));
                true
            }
            _ => false,
        }
    }

    /// Takes whatever came for ask `ask` ([`Pairing::take_body`], [`Pairing::take`]).
    pub fn take_got(&mut self, ask: u64, got: Got) -> bool {
        match got {
            Got::Body(b) => self.take_body(ask, b),
            Got::Compared(side) => self.take(ask, side),
        }
    }

    /// The pin's body of request `seq`, once in (drawn before its comparison comes).
    pub fn body(&self, seq: u64) -> Option<&PinBody> {
        match &self.body {
            Some((s, b)) if *s == seq => Some(b),
            _ => None,
        }
    }

    /// What the solidcore view draws for request `seq` (scx's body on screen `shown`'s): the
    /// comparison's body, its edges marked, once [`Pairing::side`] shows it; else the pin's body
    /// alone as soon as it is in; else nothing. The scene read into scx, and the view (the pin's
    /// own mesh).
    pub fn drawn(
        &self,
        seq: u64,
        shown: Option<u64>,
    ) -> Option<(&Result<Scene, String>, &crate::source::PinView)> {
        self.side(seq, shown)
            .map(|s| (&s.scene, &s.view))
            .or_else(|| self.body(seq).map(|b| (&b.scene, &b.view)))
    }

    /// The comparison to show with request `seq`, whose body on screen is `shown`'s (none
    /// until both are `seq`'s).
    pub fn side(&self, seq: u64, shown: Option<u64>) -> Option<&Side> {
        match &self.answer {
            Some((s, Ok(side))) if *s == seq && shown == Some(seq) => Some(side),
            _ => None,
        }
    }

    /// Why request `seq` has no comparison, once its answer is in.
    pub fn error(&self, seq: u64) -> Option<&str> {
        match &self.answer {
            Some((s, Err(e))) if *s == seq => Some(e),
            _ => None,
        }
    }
}

/// One row of the side-by-side table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    /// What the row shows.
    pub what: &'static str,
    /// scx's value.
    pub scx: String,
    /// The pin's value.
    pub pin: String,
    /// Whether the two differ (volumes and areas beyond [`CLOSE`] of the larger).
    pub differs: bool,
}

/// How far apart, relative to the larger, two volumes or areas may be and still show as the
/// same in the table: a display threshold (the integration's own accuracy is 1e-10), not a
/// verdict; the comparison's verdict and standing are shown beside it.
pub const CLOSE: f64 = 1e-7;

fn measure(x: Option<f64>, digits: usize) -> String {
    x.map_or_else(|| "-".to_string(), |v| format!("{v:.digits$}"))
}

/// Two measures as text: six decimals, more where they differ but would read the same, and
/// in scientific notation where even 17 decimals read the same (tiny values).
fn measures(x: Option<f64>, y: Option<f64>, differs: bool) -> (String, String) {
    for digits in 6..=17 {
        let (a, b) = (measure(x, digits), measure(y, digits));
        if !differs || a != b {
            return (a, b);
        }
    }
    let sci = |v: Option<f64>, d: usize| v.map_or_else(|| "-".to_string(), |v| format!("{v:.d$e}"));
    let mut out = (sci(x, 6), sci(y, 6));
    for digits in 6..=17 {
        out = (sci(x, digits), sci(y, digits));
        if out.0 != out.1 {
            break;
        }
    }
    out
}

fn kinds(m: &BTreeMap<String, usize>) -> String {
    if m.is_empty() {
        return "-".to_string();
    }
    m.iter()
        .map(|(k, n)| format!("{k} {n}"))
        .collect::<Vec<_>>()
        .join(", ")
}

/// The side-by-side table: outcome, validity, volume, area, counts, surface kinds and the
/// errors, each row marked where the sides differ.
#[must_use]
pub fn rows(s: &Side) -> Vec<Row> {
    let (a, b) = (&s.scx, &s.pin);
    let made = |n: &Numbers| n.not_made.clone().unwrap_or_else(|| "made".to_string());
    let valid = |n: &Numbers| match n.valid {
        Some(true) => "valid".to_string(),
        Some(false) if n.failures.is_empty() => "invalid".to_string(),
        Some(false) => format!("invalid: {}", n.failures.join(", ")),
        None => "-".to_string(),
    };
    let apart = |x: Option<f64>, y: Option<f64>| match (x, y) {
        (Some(x), Some(y)) => (x - y).abs() > CLOSE * x.abs().max(y.abs()),
        (None, None) => false,
        _ => true,
    };
    let at = |c: Option<[usize; 3]>, i: usize| c.and_then(|c| c.get(i).copied());
    let count =
        |n: &Numbers, i: usize| at(n.counts, i).map_or_else(|| "-".to_string(), |c| c.to_string());
    let mut out = vec![
        Row {
            what: "made",
            scx: made(a),
            pin: made(b),
            differs: a.not_made.is_some() != b.not_made.is_some(),
        },
        Row {
            what: "check",
            scx: valid(a),
            pin: valid(b),
            differs: a.valid != b.valid,
        },
    ];
    for (what, x, y) in [("volume", a.volume, b.volume), ("area", a.area, b.area)] {
        let differs = apart(x, y);
        let (scx, pin) = measures(x, y, differs);
        out.push(Row {
            what,
            scx,
            pin,
            differs,
        });
    }
    for (i, what) in ["faces", "edges", "vertices"].into_iter().enumerate() {
        let pin = match (at(b.counts, i), at(s.pin_opened, i)) {
            (Some(n), Some(o)) if n != o => format!("{n} (opened {o})"),
            _ => count(b, i),
        };
        out.push(Row {
            what,
            scx: count(a, i),
            pin,
            differs: at(a.counts, i) != at(b.counts, i),
        });
    }
    out.push(Row {
        what: "surfaces",
        scx: kinds(&a.surfaces),
        pin: kinds(&b.surfaces),
        differs: a.surfaces != b.surfaces,
    });
    if a.nurbs.is_some() || b.nurbs.is_some() {
        let words = |n: &Numbers| n.nurbs.clone().unwrap_or_else(|| "-".to_string());
        out.push(Row {
            what: "NURBS inputs",
            scx: words(a),
            pin: words(b),
            differs: a.nurbs != b.nurbs,
        });
        // the switch converts the inputs only: the non-NURBS result faces (PF5997), the
        // operation's own only where every input was converted
        let made = |n: &Numbers| {
            n.nurbs.as_ref().map_or_else(
                || "-".to_string(),
                |_| scx_lab::nurbs::non_nurbs_faces(&n.surfaces).to_string(),
            )
        };
        out.push(Row {
            what: "non-NURBS result faces",
            scx: made(a),
            pin: made(b),
            differs: made(a) != made(b),
        });
    }
    if !a.errors.is_empty() || !b.errors.is_empty() {
        out.push(Row {
            what: "errors",
            scx: a.errors.join("; "),
            pin: b.errors.join("; "),
            differs: true,
        });
    }
    out
}

/// The seconds each of scx's own stages took for the request shown, where they ran (the
/// build thread and the check thread natively, the workers in the browser): scx's column of
/// the details panel's timings. scx's body is built once (lab-one-build-1, Brett 12-20): the
/// build and its display mesh are the build's, the measures and checks run on that build, and
/// the comparison is handed the body rather than building it again.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct ScxTimes {
    /// The nodes built.
    pub build: Option<f64>,
    /// The shown body's volume, area and counts (the Feature check's report).
    pub measure: Option<f64>,
    /// The shown body's display mesh.
    pub mesh: Option<f64>,
    /// The Feature check (each edit's).
    pub feature_check: Option<f64>,
    /// The Full check (the button's).
    pub full_check: Option<f64>,
    /// The build the Full check made again, where it could not report on the first one (the
    /// browser's check worker, t2 1220zzLI Q2): shown apart, under "other".
    pub full_rebuild: Option<f64>,
}

/// Seconds as the panel shows them: milliseconds below a second.
#[must_use]
pub fn seconds(t: f64) -> String {
    if t < 1.0 {
        format!("{:.1} ms", t * 1000.0)
    } else {
        format!("{t:.3} s")
    }
}

/// Which kernel a timing column holds: scx (built once, in this viewer) or the pin (inside
/// the comparison, which runs in this viewer too: a thread natively, a worker in the browser).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kernel {
    /// scx: the shown body's build, measures, mesh and checks, and its check of the pin's body.
    Scx,
    /// The pin (solidcore), inside the comparison (scx-lab-pin).
    Pin,
}

impl Kernel {
    /// Its name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Scx => "scx",
            Self::Pin => "solidcore",
        }
    }
}

/// The timings table (Brett 12-20): a row per stage, a column per kernel, so the kernels'
/// times for one stage read across; what is not one kernel's stage (the comparison's round
/// trip, its own work) in `other`, below it.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct TimingTable {
    /// The columns with at least one time, in order, each with its heading.
    pub columns: Vec<(Kernel, String)>,
    /// Each stage some kernel timed: its name and one cell per column, `None` where that
    /// kernel has no time for it (drawn as a dash).
    pub rows: Vec<(String, Vec<Option<f64>>)>,
    /// Times that belong to no kernel's stage: the comparison's whole round trip, the pin's
    /// record read into scx, the bodies' comparison, and any stage this viewer does not know.
    pub other: Vec<(String, f64)>,
}

impl TimingTable {
    /// Each step's own duration in seconds, under a name that says whose and what: `scx build
    /// took`, `solidcore build took` (a report's timings, PF7194). Not the moment it ended:
    /// the solidcore side starts after scx's, so moments do not compare the kernels.
    #[must_use]
    pub fn took(&self) -> Vec<(String, f64)> {
        let steps = self.rows.iter().flat_map(|(stage, cells)| {
            self.columns
                .iter()
                .zip(cells)
                .filter_map(move |((k, _), t)| Some((format!("{} {stage} took", k.name()), (*t)?)))
        });
        let other = self.other.iter().map(|(w, t)| (format!("{w} took"), *t));
        steps.chain(other).collect()
    }

    /// A line per stage with each kernel's own duration: `build took: scx 4.380 s, solidcore
    /// 300.0 ms`.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        self.rows
            .iter()
            .map(|(stage, cells)| {
                let each: Vec<String> = self
                    .columns
                    .iter()
                    .zip(cells)
                    .filter_map(|((k, _), t)| Some(format!("{} {}", k.name(), seconds((*t)?))))
                    .collect();
                format!("{stage} took: {}", each.join(", "))
            })
            .collect()
    }
}

/// The heading of `k`'s column, saying where it ran, so that times from the browser's wasm and
/// from a native program are not read as like for like (`wasm`: this viewer runs in the
/// browser). Both kernels run where the viewer runs: no server builds or compares.
#[must_use]
pub fn column_heading(k: Kernel, wasm: bool) -> String {
    let at = if wasm { "browser, wasm" } else { "native" };
    match k {
        Kernel::Scx => format!("scx ({at})"),
        Kernel::Pin => format!("pin ({at})"),
    }
}

/// The details panel's timings (PF5889; laid out per kernel and stage, Brett 12-20): scx's
/// stages as this viewer timed them ([`ScxTimes`]) and the pin's as the comparison's JSON gives
/// them ([`Side::timing`], row PF5877's keys), each stage timed once. The pin's check (its
/// `CheckLevel::All`) is its Full check of its own body; scx's Full check of the pin's body
/// (asked: `scx_check_of_pin_s`) is scx's of the other's. The comparison's own work goes below.
/// A comparison that built scx's side itself (no viewer does since lab-one-build-1) has its
/// scx times below too, never in scx's column.
#[must_use]
pub fn timing_table(scx: &ScxTimes, side: Option<&Side>, wasm: bool) -> TimingTable {
    const BUILD: &str = "build";
    const MEASURE: &str = "measure (volume, area, counts)";
    const MESH: &str = "display mesh";
    const FEATURE: &str = "Feature check";
    const FULL: &str = "Full check, own body";
    const FULL_OTHER: &str = "Full check, other's body";
    const ORDER: [&str; 6] = [BUILD, MEASURE, MESH, FEATURE, FULL, FULL_OTHER];
    const KERNELS: [Kernel; 2] = [Kernel::Scx, Kernel::Pin];
    let mut cells: Vec<(&str, Kernel, f64)> = Vec::new();
    let mut other = Vec::new();
    for (stage, t) in [
        (BUILD, scx.build),
        (MEASURE, scx.measure),
        (MESH, scx.mesh),
        (FEATURE, scx.feature_check),
        (FULL, scx.full_check),
    ] {
        if let Some(t) = t {
            cells.push((stage, Kernel::Scx, t));
        }
    }
    if let Some(t) = scx.full_rebuild {
        other.push(("scx built again for the Full check".to_string(), t));
    }
    if let Some(s) = side {
        if let Some(t) = s.took {
            other.push(("comparison, whole".to_string(), t));
        }
        for (k, t) in &s.timing {
            let t = *t;
            // the stages run only when asked (scx's check of the pin's body, the pin's mesh)
            // read 0 when not: no time, not a zero one
            if t == 0.0 && matches!(k.as_str(), "scx_check_of_pin_s" | "pin_mesh_s") {
                continue;
            }
            match k.as_str() {
                "scx_check_of_pin_s" => cells.push((FULL_OTHER, Kernel::Scx, t)),
                "pin_build_s" => cells.push((BUILD, Kernel::Pin, t)),
                "pin_measure_s" => cells.push((MEASURE, Kernel::Pin, t)),
                "pin_mesh_s" => cells.push((MESH, Kernel::Pin, t)),
                "pin_check_s" => cells.push((FULL, Kernel::Pin, t)),
                "pin_record_s" => other.push(("pin's record read into scx".to_string(), t)),
                "compare_s" => other.push(("bodies compared".to_string(), t)),
                _ => {
                    let what = k.strip_suffix("_s").unwrap_or(k).replace('_', " ");
                    other.push((format!("comparison: {what}"), t));
                }
            }
        }
    }
    let kernels: Vec<Kernel> = KERNELS
        .into_iter()
        .filter(|k| cells.iter().any(|c| c.1 == *k))
        .collect();
    let rows = ORDER
        .into_iter()
        .filter(|stage| cells.iter().any(|c| c.0 == *stage))
        .map(|stage| {
            let row = kernels
                .iter()
                .map(|k| {
                    cells
                        .iter()
                        .find(|c| c.0 == stage && c.1 == *k)
                        .map(|c| c.2)
                })
                .collect();
            (stage.to_string(), row)
        })
        .collect();
    TimingTable {
        columns: kernels
            .into_iter()
            .map(|k| (k, column_heading(k, wasm)))
            .collect(),
        rows,
        other,
    }
}

/// The mark of a case script the server checks its own copy against: FNV-1a 64 of its bytes,
/// carriage returns left out (a script saved on Windows is the same script), as 16 hex digits.
#[must_use]
pub fn script_mark(source: &str) -> String {
    let mut h: u64 = 0xCBF2_9CE4_8422_2325;
    for b in source.bytes().filter(|b| *b != b'\r') {
        h = (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01B3);
    }
    format!("{h:016x}")
}

/// What the solidcore side gave for a request: the pin's body ahead of the comparison, or the
/// comparison (or why there is none), the ask's last word.
#[derive(Debug, Clone)]
pub struct PinDone {
    /// The ask's number ([`Pairing::ask`]'s).
    pub seq: u64,
    /// What came.
    pub got: Got,
}

impl PinDone {
    /// The comparison of ask `seq`, or why there is none.
    #[must_use]
    pub fn compared(seq: u64, side: Result<Box<Side>, String>) -> Self {
        Self {
            seq,
            got: Got::Compared(side),
        }
    }
}

/// Runs the comparison for the newest request off the drawing path, in this viewer (the `pin`
/// feature; no server compares, Brett 12-20): natively on a thread (a newer request waits for
/// the running one, then only the newest runs), in the browser in a Web Worker of its own (a
/// newer request ends a running comparison's worker). Each ask carries scx's side as the
/// viewer built it ([`ScxSide`]): only the pin runs.
pub struct PinRunner {
    #[cfg(not(target_arch = "wasm32"))]
    asks: std::sync::mpsc::Sender<(u64, Ask)>,
    /// The newest ask sent to the pinning thread: the comparing thread runs only its rest.
    #[cfg(not(target_arch = "wasm32"))]
    newest: std::sync::Arc<std::sync::atomic::AtomicU64>,
    receive: std::sync::Arc<std::sync::Mutex<Vec<PinDone>>>,
    #[cfg(target_arch = "wasm32")]
    wake: std::sync::Arc<dyn Fn() + Send + Sync>,
    /// The comparing worker and the ask it is running (posted or held while it loads).
    #[cfg(all(target_arch = "wasm32", feature = "pin"))]
    worker: std::sync::Mutex<(crate::job::web::Worker, Option<u64>)>,
}

/// A comparison asked natively (sent with the ask's number): the case's script, the point, the mode,
/// whether scx's check of the pin's body is asked (PF5920) and scx's side.
#[cfg(not(target_arch = "wasm32"))]
type Ask = (std::sync::Arc<str>, Point, Mode, bool, Box<ScxSide>);

/// Whether this viewer has a solidcore side: the comparison runs where the viewer runs (the
/// `pin` feature), on any script, edited or not (rows PF5766, PF5962, PF5972).
#[must_use]
pub const fn local_only() -> bool {
    cfg!(feature = "pin")
}

/// The comparison computed here ([`local`]) as the side to show, `took` the seconds it took.
#[cfg_attr(all(target_arch = "wasm32", not(feature = "pin")), allow(dead_code))]
fn computed(
    answer: Result<(String, String), String>,
    took: Option<f64>,
) -> Result<Box<Side>, String> {
    answer.and_then(|(line, timing)| {
        let mut s = side_of(&line)?;
        s.timing = timing_of(&timing);
        s.took = took;
        Ok(Box::new(s))
    })
}

/// The rest of an ask's work once its first stage has handed on what it had: run on the
/// comparing thread ([`two_stages`]).
#[cfg(not(target_arch = "wasm32"))]
type Rest<T> = Box<dyn FnOnce() -> T + Send>;

/// The first stage of ask `req` (numbered `seq`), on the pinning thread: the pin runs, its body
/// goes to `give` at once, and the comparison is returned to run on the comparing thread; or
/// the ask's last word where the pin cannot run (no comparison follows).
#[cfg(not(target_arch = "wasm32"))]
fn pin_first(seq: u64, req: Ask, give: &dyn Fn(u64, Got)) -> Result<Rest<Got>, Got> {
    let (source, point, mode, scx_check, scx) = req;
    let started = crate::clock::now();
    let half =
        pin_half(&source, &point, mode, &scx, scx_check).map_err(|why| Got::Compared(Err(why)))?;
    // the pin's body read and meshed here, on this thread, and drawn at once
    if let Ok(b) = body_of(&half.body_line()) {
        give(seq, Got::Body(Box::new(b)));
    }
    Ok(Box::new(move || {
        let answer = Ok(half.compare(true));
        // the whole comparison's time, the pin's run included, as one call timed it before
        Got::Compared(computed(answer, Some(crate::clock::now() - started)))
    }))
}

/// The native runner's two threads (lab-pin-early-2, Brett 12-21: the pin's body waited for
/// the comparison of an earlier edit, the one thread running each ask whole). The pinning
/// thread takes the newest ask, runs its `first` stage (what it gives goes to `give` at once)
/// and hands the rest to the comparing thread, then takes the next ask: a pin's body never
/// waits for a comparison. The comparing thread runs the newest rest only while its ask is the
/// newest asked (older ones are dropped unanswered: the viewer awaits only the newest ask);
/// one that is running finishes (in-process work cannot be stopped) and the next waits for it.
/// The sender of asks and the newest ask's number, which the sender sets before sending.
#[cfg(not(target_arch = "wasm32"))]
fn two_stages<A, T>(
    first: impl Fn(u64, A, &dyn Fn(u64, T)) -> Result<Rest<T>, T> + Send + 'static,
    give: impl Fn(u64, T) + Send + Sync + 'static,
) -> (
    std::sync::mpsc::Sender<(u64, A)>,
    std::sync::Arc<std::sync::atomic::AtomicU64>,
)
where
    A: Send + 'static,
    T: Send + 'static,
{
    use std::sync::atomic::{AtomicU64, Ordering};
    use std::sync::{Arc, mpsc};
    let (asks, rx) = mpsc::channel::<(u64, A)>();
    let (rests, rest_rx) = mpsc::channel::<(u64, Rest<T>)>();
    let newest = Arc::new(AtomicU64::new(0));
    let give = Arc::new(give);
    let comparing = give.clone();
    let current = newest.clone();
    // large stacks, as the build and check threads': the pin builds the case on the first,
    // and scx checks the pin's body on the second
    let spawned = std::thread::Builder::new()
        .name("lab-compare".into())
        .stack_size(256 << 20)
        .spawn(move || {
            while let Ok(mut job) = rest_rx.recv() {
                while let Ok(newer) = rest_rx.try_recv() {
                    job = newer;
                }
                let (seq, rest) = job;
                if current.load(Ordering::SeqCst) == seq {
                    comparing(seq, rest());
                }
            }
        });
    debug_assert!(spawned.is_ok(), "the comparing thread did not start");
    let spawned = std::thread::Builder::new()
        .name("lab-pin".into())
        .stack_size(256 << 20)
        .spawn(move || {
            while let Ok(mut req) = rx.recv() {
                while let Ok(newer) = rx.try_recv() {
                    req = newer;
                }
                let (seq, a) = req;
                match first(seq, a, &|s, t| give(s, t)) {
                    Ok(rest) => {
                        // the comparing thread gone: the ask answered, never left waiting
                        if let Err(mpsc::SendError((s, rest))) = rests.send((seq, rest)) {
                            give(s, rest());
                        }
                    }
                    Err(last) => give(seq, last),
                }
            }
        });
    debug_assert!(spawned.is_ok(), "the pin thread did not start");
    (asks, newest)
}

impl PinRunner {
    /// A runner; `wake` asks the window to redraw when a comparison is done.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        use std::sync::{Arc, Mutex};
        let receive = Arc::new(Mutex::new(Vec::new()));
        let inbox = receive.clone();
        let (asks, newest) = two_stages(pin_first, move |seq, got| {
            if let Ok(mut i) = inbox.lock() {
                i.push(PinDone { seq, got });
            }
            wake();
        });
        Self {
            asks,
            newest,
            receive,
        }
    }

    /// A runner; the comparison is computed in its own Web Worker (the `pin` feature).
    #[cfg(target_arch = "wasm32")]
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        let wake: std::sync::Arc<dyn Fn() + Send + Sync> = std::sync::Arc::new(wake);
        Self {
            receive: std::sync::Arc::new(std::sync::Mutex::new(Vec::new())),
            #[cfg(feature = "pin")]
            worker: std::sync::Mutex::new((crate::job::web::Worker::new(&wake), None)),
            wake,
        }
    }

    /// Asks for the comparison of the case `name` (script `source`) at `point`, scx's side
    /// `scx` as the viewer built it, numbered `seq` (the ask's number from [`Pairing::ask`]);
    /// with `scx_check`, scx's check of the pin's body beside the pin's too (natively; the
    /// page's worker over the wire does not carry it). Built without the `pin` feature the
    /// answer says there is no solidcore side.
    pub fn ask(
        &self,
        seq: u64,
        name: &str,
        source: &std::sync::Arc<str>,
        point: &Point,
        mode: Mode,
        scx: ScxSide,
        scx_check: bool,
    ) {
        // checked here too, before posting: two workers of another release could agree with
        // each other and not with this page (t2 1221zzMJ)
        if let Err(why) = side_fits(source, point, mode, &scx) {
            self.give(seq, Got::Compared(Err(why)));
            #[cfg(target_arch = "wasm32")]
            (self.wake)();
            return;
        }
        if local_only() {
            #[cfg(not(target_arch = "wasm32"))]
            {
                let _ = name;
                self.newest.store(seq, std::sync::atomic::Ordering::SeqCst);
                let sent = self.asks.send((
                    seq,
                    (
                        source.clone(),
                        point.clone(),
                        mode,
                        scx_check,
                        Box::new(scx),
                    ),
                ));
                // the comparing thread gone: the ask answered, never left waiting
                if sent.is_err() {
                    self.give(
                        seq,
                        Got::Compared(Err("the comparing thread has ended".to_string())),
                    );
                }
            }
            #[cfg(all(target_arch = "wasm32", feature = "pin"))]
            {
                let _ = scx_check;
                self.ask_worker(seq, name, source, point, mode, &scx);
            }
        } else {
            let _ = (name, source, point, mode, scx, scx_check);
            self.give(seq, Got::Compared(Err(NO_PIN.to_string())));
            #[cfg(target_arch = "wasm32")]
            (self.wake)();
        }
    }

    /// The comparisons finished since the last poll.
    pub fn poll(&self) -> Vec<PinDone> {
        #[cfg(all(target_arch = "wasm32", feature = "pin"))]
        self.poll_worker();
        self.receive
            .lock()
            .map_or_else(|_| Vec::new(), |mut i| i.drain(..).collect())
    }

    fn give(&self, seq: u64, got: Got) {
        if let Ok(mut i) = self.receive.lock() {
            i.push(PinDone { seq, got });
        }
    }

    /// Posts the comparison of the script `source` to the comparing worker, with scx's side
    /// (its report and body record): the worker runs the script sent, edited or not (row
    /// PF5972; the case's index kept for a bundled name, unused while a script is sent); a
    /// comparison still running is ended with its worker.
    #[cfg(all(target_arch = "wasm32", feature = "pin"))]
    fn ask_worker(
        &self,
        seq: u64,
        name: &str,
        source: &std::sync::Arc<str>,
        point: &Point,
        mode: Mode,
        scx: &ScxSide,
    ) {
        let case = crate::CASES
            .iter()
            .position(|(n, _)| *n == name)
            .unwrap_or(usize::MAX);
        // the ask is the viewer's own input, the side as it was built: the worker checks one
        // against the other (t2 1220zzLI)
        let ask = crate::wire::Ask {
            seq,
            scope: scx_lab::run::Scope::Feature,
            case,
            mode,
            point: point.clone(),
            source: Some(source.to_string()),
        };
        let message = match crate::wire::pin_text(&ask, scx) {
            Ok(m) => m,
            Err(why) => {
                self.give(seq, Got::Compared(Err(why)));
                (self.wake)();
                return;
            }
        };
        let Ok(mut w) = self.worker.lock() else {
            return;
        };
        let (worker, busy) = &mut *w;
        // a held ask is simply replaced; a posted one cannot be stopped, so its worker ends
        if busy.take().is_some() && worker.outbox.take().is_none() {
            worker.end();
        }
        match worker.send(message, &self.wake) {
            Ok(()) => *busy = Some(seq),
            Err(why) => {
                worker.end();
                drop(w);
                self.give(seq, Got::Compared(Err(format!("comparison {why}"))));
                (self.wake)();
            }
        }
    }

    /// Takes the comparing worker's answers: a comparison, or why there is none (a worker that
    /// failed itself is ended, and the next ask starts a new one).
    #[cfg(all(target_arch = "wasm32", feature = "pin"))]
    fn poll_worker(&self) {
        let Ok(mut w) = self.worker.lock() else {
            return;
        };
        let (worker, busy) = &mut *w;
        let (got, posted) = worker.take();
        let mut done = Vec::new();
        if let Err(why) = posted {
            worker.end();
            if let Some(seq) = busy.take() {
                done.push((seq, Got::Compared(Err(format!("comparison {why}")))));
            }
        }
        for t in got {
            let (took, t) = crate::wire::untimed(&t);
            if let Some((seq, line)) = crate::wire::pin_body_of(t) {
                // the comparison is still running: the worker stays busy with this ask
                if let Ok(b) = body_of(line) {
                    done.push((seq, Got::Body(Box::new(b))));
                }
            } else if let Some((seq, line, timing)) = crate::wire::compared_of(t) {
                if *busy == Some(seq) {
                    *busy = None;
                }
                let answer = Ok((line.to_string(), timing.to_string()));
                done.push((seq, Got::Compared(computed(answer, took))));
            } else if let Some((seq, why)) = crate::wire::failed_of(t) {
                if seq.is_none() {
                    worker.end();
                }
                if let Some(s) = seq.or(*busy) {
                    if *busy == Some(s) {
                        *busy = None;
                    }
                    done.push((s, Got::Compared(Err(why))));
                }
            }
        }
        drop(w);
        for (seq, got) in done {
            self.give(seq, got);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_comparison_line_reads_into_both_sides_and_the_rows_mark_what_differs() {
        let line = r#"{"case":"c","diff":{"verdict":"fails","moved":[{"edge":3,"nearest":5}],"extra":[{"edge":9,"nearest":2}],"unresolved":[]},"edges":"unpaired","mode":"sample","params":{},"pin":{"area":10.0,"edges":12,"faces":6,"failed_tests":[],"failures":0,"not_made":null,"opened":{"edges":13,"faces":6,"surfaces":{"plane":6},"vertices":8},"outcome":"valid","rank":4,"read":"opened","surfaces":{"plane":6},"valid":true,"vertices":8,"volume":1.0,"volume_error":null},"pin_vs_scx":"bodies_differ","scx":{"area":10.0000001,"edges":12,"faces":6,"findings":[],"outcome":"clean","rank":4,"surfaces":{"plane":6},"vertices":8,"volume":1.0},"valid":{"pin":true,"scope":"shown","scx":true},"volume_gap":0.0}"#;
        let s = side_of(line).expect("reads");
        assert_eq!(s.standing, "bodies_differ");
        assert_eq!(s.verdict.as_deref(), Some("fails"));
        assert_eq!(s.scx_edges.apart, ["e3"]);
        assert_eq!(s.pin_edges.apart, ["e9"]);
        assert_eq!(s.pin_opened, Some([6, 13, 8]));
        // no bodies asked: the pin's side says why it has no body to draw
        assert!(s.scene.is_err());
        let r = rows(&s);
        let differs: Vec<&str> = r.iter().filter(|r| r.differs).map(|r| r.what).collect();
        // area 1e-8 apart relative: the same at CLOSE; the counts and kinds equal
        assert_eq!(differs, Vec::<&str>::new());
        let edges = r.iter().find(|r| r.what == "edges").expect("an edges row");
        assert_eq!(edges.pin, "12 (opened 13)");
        let faces = r.iter().find(|r| r.what == "faces").expect("a faces row");
        assert_eq!(faces.pin, "6");
    }

    /// Row PF5778: the scope the comparison checked scx's side at is read from the reply and
    /// named on its labels; a reply naming none (an older program's) is unknown, not either.
    #[test]
    fn a_reply_names_the_scope_scx_was_checked_at_and_an_older_one_is_unknown() {
        let line = |valid: &str| {
            format!(
                r#"{{"pin":{{"outcome":"valid","rank":4}},"scx":{{"outcome":"clean","rank":4}},"valid":{valid},"pin_vs_scx":"agree","diff":null}}"#
            )
        };
        let scope = |valid: &str| {
            let s = side_of(&line(valid)).expect("reads");
            (s.check.clone(), s.scope())
        };
        assert_eq!(
            scope(r#"{"check":"feature","pin":true,"scx":true}"#),
            (Some("feature".to_string()), "Feature check")
        );
        assert_eq!(
            scope(r#"{"check":"full","pin":true,"scx":true}"#),
            (Some("full".to_string()), "Full check")
        );
        assert_eq!(
            scope(r#"{"pin":true,"scx":true}"#),
            (None, "check scope unknown")
        );
        assert_eq!(
            scope(r#"{"check":null,"pin":true,"scx":true}"#),
            (None, "check scope unknown")
        );
    }

    #[test]
    fn a_side_not_made_and_a_volume_apart_are_marked() {
        let line = r#"{"pin":{"outcome":"BlendFailed","rank":0,"not_made":{"node":2,"kind":"pin","name":"BlendFailed"}},"scx":{"outcome":"clean","rank":4,"volume":2.0,"faces":3,"edges":2,"vertices":0,"surfaces":{"sphere":1}},"valid":{"scx":true,"pin":null},"pin_vs_scx":"scx_only","diff":null}"#;
        let s = side_of(line).expect("reads");
        let differs: Vec<&str> = rows(&s)
            .iter()
            .filter(|r| r.differs)
            .map(|r| r.what)
            .collect();
        assert_eq!(
            differs,
            [
                "made", "check", "volume", "faces", "edges", "vertices", "surfaces"
            ]
        );
        assert_eq!(s.pin.not_made.as_deref(), Some("node 2 BlendFailed (pin)"));
        assert_eq!(
            s.scene.as_ref().err().map(String::as_str),
            Some("the pin made no body")
        );
        assert!(side_of("{").is_err());
    }

    #[test]
    fn a_scripts_mark_is_fnv1a_without_carriage_returns() {
        // FNV-1a 64 of nothing and of "a" (the server's script_mark gives the same)
        assert_eq!(script_mark(""), "cbf29ce484222325");
        assert_eq!(script_mark("a"), "af63dc4c8601ec8c");
        assert_eq!(script_mark("x\r\n"), script_mark("x\n"));
    }

    /// The comparison's side with `check` its scope and `timing` its stages; `took` set where
    /// it ran in this viewer.
    fn a_timed_side(check: &str, timing: &[(&str, f64)], took: Option<f64>) -> Side {
        let line = format!(
            r#"{{"pin":{{"outcome":"valid","rank":4}},"scx":{{"outcome":"clean","rank":4}},"valid":{{"check":{check},"pin":true,"scx":true}},"pin_vs_scx":"agree","diff":null}}"#
        );
        let mut s = side_of(&line).expect("reads");
        s.timing = timing.iter().map(|(k, t)| ((*k).to_string(), *t)).collect();
        s.took = took;
        s
    }

    fn headings(t: &TimingTable) -> Vec<&str> {
        t.columns.iter().map(|(_, h)| h.as_str()).collect()
    }

    fn row<'a>(t: &'a TimingTable, stage: &str) -> &'a [Option<f64>] {
        &t.rows
            .iter()
            .find(|(s, _)| s == stage)
            .unwrap_or_else(|| panic!("a row {stage}"))
            .1
    }

    /// The comparison's wait on scx's side (t2 1220zzLI), in each order the events come: it
    /// is answered as soon as the side settles, from the kept result when opened later, never
    /// left waiting; a failure answers it with why; an edit or a hide drops it; another
    /// generation's result is ignored.
    #[test]
    fn the_comparison_waits_on_its_generations_side_and_is_always_answered() {
        fn compares(s: Option<PinStep<u32>>) -> Option<(u64, u32)> {
            match s {
                Some(PinStep::Compare(a, v)) => Some((a, *v)),
                _ => None,
            }
        }
        fn refuses(s: Option<PinStep<u32>>) -> Option<u64> {
            match s {
                Some(PinStep::Refuse(a, why)) => (!why.is_empty()).then_some(a),
                _ => None,
            }
        }
        // asked first, the side after
        let mut g = PinGate::<u32>::default();
        g.input(1);
        assert!(g.ask(10).is_none() && g.waiting());
        assert_eq!(compares(g.settle(1, Ok(7))), Some((10, 7)));
        assert!(!g.waiting());
        // opened later: answered at once from the kept side, again on a re-ask
        assert_eq!(compares(g.ask(11)), Some((11, 7)));
        assert_eq!(compares(g.ask(12)), Some((12, 7)));
        // a settled side is not replaced
        assert!(g.settle(1, Ok(8)).is_none());
        assert_eq!(compares(g.ask(13)), Some((13, 7)));
        // a failure (the script refused, a check failed) answers the wait, and later asks
        g.input(2);
        assert!(g.ask(20).is_none());
        assert_eq!(refuses(g.settle(2, Err("case refused".into()))), Some(20));
        assert_eq!(refuses(g.ask(21)), Some(21));
        // the failure first, the ask after
        g.input(3);
        assert!(g.settle(3, Err("worker failed".into())).is_none());
        assert_eq!(refuses(g.ask(30)), Some(30));
        // an older generation's result is ignored; the edit dropped its wait
        g.input(4);
        assert!(g.ask(40).is_none());
        g.input(5);
        assert!(!g.waiting());
        assert!(g.settle(4, Ok(1)).is_none());
        assert!(matches!(g.state(), ScxState::Pending));
        // hidden: the wait is dropped, the side is kept for the next opening
        assert!(g.ask(50).is_none());
        g.hide();
        assert!(g.settle(5, Ok(9)).is_none());
        assert_eq!(compares(g.ask(51)), Some((51, 9)));
    }

    /// Brett 12-20 (lab-one-build-1): a column per kernel, a row per stage, each stage timed
    /// once: scx's from this viewer's one build, the pin's from the comparison; the pin's check
    /// is its Full check of its own body, scx's check of the pin's body scx's of the other's;
    /// the comparison's own work below.
    #[test]
    fn the_timings_table_has_a_column_per_kernel_and_a_row_per_stage() {
        let scx = ScxTimes {
            build: Some(0.5),
            measure: Some(0.01),
            mesh: Some(0.04),
            feature_check: Some(0.25),
            full_check: Some(2.0),
            full_rebuild: None,
        };
        let side = a_timed_side(
            r#""feature""#,
            &[
                ("pin_build_s", 0.2),
                ("pin_check_s", 0.3),
                ("pin_measure_s", 0.03),
                ("pin_record_s", 0.04),
                ("compare_s", 0.05),
                ("pin_mesh_s", 0.06),
                ("scx_check_of_pin_s", 0.7),
            ],
            Some(1.5),
        );
        let t = timing_table(&scx, Some(&side), true);
        assert_eq!(headings(&t), ["scx (browser, wasm)", "pin (browser, wasm)"]);
        let stages: Vec<&str> = t.rows.iter().map(|(s, _)| s.as_str()).collect();
        assert_eq!(
            stages,
            [
                "build",
                "measure (volume, area, counts)",
                "display mesh",
                "Feature check",
                "Full check, own body",
                "Full check, other's body"
            ]
        );
        assert_eq!(row(&t, "build"), [Some(0.5), Some(0.2)]);
        assert_eq!(
            row(&t, "measure (volume, area, counts)"),
            [Some(0.01), Some(0.03)]
        );
        assert_eq!(row(&t, "display mesh"), [Some(0.04), Some(0.06)]);
        assert_eq!(row(&t, "Feature check"), [Some(0.25), None]);
        assert_eq!(row(&t, "Full check, own body"), [Some(2.0), Some(0.3)]);
        assert_eq!(row(&t, "Full check, other's body"), [Some(0.7), None]);
        assert_eq!(
            t.other,
            [
                ("comparison, whole".to_string(), 1.5),
                ("pin's record read into scx".to_string(), 0.04),
                ("bodies compared".to_string(), 0.05),
            ]
        );
    }

    /// One side alone: the comparison off shows only scx's column, natively said so; a
    /// comparison with none of scx's times yet shows only the pin's.
    /// PF7194: solidcore starts after scx, so the moments they end (4.9 s and 5.2 s here) read
    /// as equal where the builds took 4.9 s and 0.3 s.
    #[test]
    fn each_steps_own_duration_is_named_for_its_kernel() {
        let table = TimingTable {
            columns: vec![
                (Kernel::Scx, column_heading(Kernel::Scx, false)),
                (Kernel::Pin, column_heading(Kernel::Pin, false)),
            ],
            rows: vec![
                ("build".to_string(), vec![Some(4.9), Some(0.3)]),
                ("Feature check".to_string(), vec![Some(0.5), None]),
            ],
            other: vec![("bodies compared".to_string(), 0.2)],
        };
        let took = |k: &str, t: f64| (k.to_string(), t);
        assert_eq!(
            table.took(),
            [
                took("scx build took", 4.9),
                took("solidcore build took", 0.3),
                took("scx Feature check took", 0.5),
                took("bodies compared took", 0.2),
            ]
        );
        assert_eq!(
            table.lines(),
            [
                "build took: scx 4.900 s, solidcore 300.0 ms",
                "Feature check took: scx 500.0 ms",
            ]
        );
    }

    #[test]
    fn the_timings_table_shows_only_the_kernels_that_ran() {
        let scx = ScxTimes {
            build: Some(0.5),
            ..ScxTimes::default()
        };
        let t = timing_table(&scx, None, false);
        assert_eq!(headings(&t), ["scx (native)"]);
        assert_eq!(t.rows, [("build".to_string(), vec![Some(0.5)])]);
        assert!(t.other.is_empty());

        let side = a_timed_side(r#""full""#, &[("pin_build_s", 0.2)], None);
        let t = timing_table(&ScxTimes::default(), Some(&side), true);
        assert_eq!(headings(&t), ["pin (browser, wasm)"]);
        assert_eq!(row(&t, "build"), [Some(0.2)]);
        assert!(t.other.is_empty());

        assert_eq!(
            timing_table(&ScxTimes::default(), None, true),
            TimingTable::default()
        );

        // the browser's Full check built again: its cost shown below, not as a stage
        let scx = ScxTimes {
            full_check: Some(2.0),
            full_rebuild: Some(1.5),
            ..ScxTimes::default()
        };
        let t = timing_table(&scx, None, true);
        assert_eq!(
            t.other,
            [("scx built again for the Full check".to_string(), 1.5)]
        );
    }

    /// Missing stages are dashes (`None`), never a shifted cell; a stage run only when asked
    /// and not asked (its 0) is missing, not a zero time; scx's times from a comparison that
    /// built scx itself and a stage this viewer does not know go below the table, never into
    /// a kernel's column (each stage is timed once, by the viewer).
    #[test]
    fn the_timings_table_leaves_missing_stages_empty_and_unknown_ones_below() {
        let scx = ScxTimes {
            full_check: Some(2.0),
            ..ScxTimes::default()
        };
        let side = a_timed_side(
            "null",
            &[
                ("scx_build_s", 0.02),
                ("pin_check_s", 0.3),
                ("pin_mesh_s", 0.0),
                ("scx_check_of_pin_s", 0.0),
                ("worker_start_s", 0.9),
            ],
            Some(1.0),
        );
        let t = timing_table(&scx, Some(&side), false);
        assert_eq!(headings(&t), ["scx (native)", "pin (native)"]);
        assert_eq!(row(&t, "Full check, own body"), [Some(2.0), Some(0.3)]);
        // no display mesh row: the pin's mesh was not asked
        assert_eq!(t.rows.len(), 1);
        assert_eq!(
            t.other,
            [
                ("comparison, whole".to_string(), 1.0),
                ("comparison: scx build".to_string(), 0.02),
                ("comparison: worker start".to_string(), 0.9),
            ]
        );
    }

    fn a_side() -> Box<Side> {
        let line = r#"{"pin":{"outcome":"valid","rank":4},"scx":{"outcome":"clean","rank":4},"pin_vs_scx":"agree","diff":null}"#;
        Box::new(side_of(line).expect("reads"))
    }

    #[test]
    fn the_comparison_shows_only_with_the_body_of_its_request_whichever_comes_first() {
        // the comparison first: kept, shown once the body of 8 is on screen
        let mut p = Pairing::default();
        let a = p.ask(8);
        assert!(p.take(a, Ok(a_side())));
        assert!(
            p.side(8, Some(7)).is_none(),
            "scene 7 never shows 8's comparison"
        );
        assert!(p.side(8, Some(8)).is_some());
        // the body first: nothing until the comparison comes
        let mut p = Pairing::default();
        let a = p.ask(8);
        assert!(p.side(8, Some(8)).is_none());
        assert!(p.waiting());
        assert!(p.take(a, Ok(a_side())));
        assert!(p.side(8, Some(8)).is_some());
        // a newer edit: the old comparison is dropped, its late reply too
        let b = p.ask(9);
        assert!(p.side(9, Some(8)).is_none());
        assert!(!p.take(a, Ok(a_side())));
        assert!(p.take(b, Err("no pin".into())));
        assert_eq!(p.error(9), Some("no pin"));
        assert!(p.side(9, Some(9)).is_none());
    }

    /// The native runner's stages ([`two_stages`]) with the pin and the comparison played by
    /// stand-ins: each ask's first stage gives "body N" at once; its comparison says it started
    /// (`started`), then gives "compared N" once the test opens it (`open`).
    #[cfg(not(target_arch = "wasm32"))]
    struct Stages {
        asks: std::sync::mpsc::Sender<(u64, ())>,
        newest: std::sync::Arc<std::sync::atomic::AtomicU64>,
        got: std::sync::mpsc::Receiver<String>,
        started: std::sync::mpsc::Receiver<u64>,
        open: std::sync::mpsc::Sender<u64>,
    }

    #[cfg(not(target_arch = "wasm32"))]
    impl Stages {
        fn new() -> Self {
            use std::sync::{Arc, Mutex, mpsc};
            let (out, got) = mpsc::channel::<String>();
            let (open, opened) = mpsc::channel::<u64>();
            let (start, started) = mpsc::channel::<u64>();
            let opened = Arc::new(Mutex::new(opened));
            let start = Mutex::new(start);
            let out = Mutex::new(out);
            let (asks, newest) = two_stages(
                move |seq, (), give: &dyn Fn(u64, String)| {
                    give(seq, format!("body {seq}"));
                    let opened = opened.clone();
                    let start = start.lock().expect("start").clone();
                    let rest: Rest<String> = Box::new(move || {
                        let _ = start.send(seq);
                        let gate = opened.lock().expect("gate");
                        while gate.recv().is_ok_and(|n| n != seq) {}
                        format!("compared {seq}")
                    });
                    Ok(rest)
                },
                move |_, t| {
                    let _ = out.lock().map(|o| o.send(t));
                },
            );
            Self {
                asks,
                newest,
                got,
                started,
                open,
            }
        }

        /// Asks as [`PinRunner::ask`] does: the newest number set, then sent.
        fn ask(&self, seq: u64) {
            self.newest.store(seq, std::sync::atomic::Ordering::SeqCst);
            self.asks.send((seq, ())).expect("the pinning thread runs");
        }

        fn next(&self) -> String {
            self.got
                .recv_timeout(std::time::Duration::from_secs(20))
                .unwrap_or_else(|e| panic!("nothing came: {e}"))
        }

        fn started(&self) -> u64 {
            self.started
                .recv_timeout(std::time::Duration::from_secs(20))
                .unwrap_or_else(|e| panic!("no comparison started: {e}"))
        }

        fn quiet(&self) -> bool {
            self.got
                .recv_timeout(std::time::Duration::from_millis(200))
                .is_err()
        }
    }

    /// Brett 12-21 (lab-pin-early-2): the pin's body of a newer edit waited for the comparison
    /// of the older one, one thread running each ask whole. The next ask's body comes while the
    /// earlier comparison still runs; the comparisons fill in after.
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn a_pin_body_never_waits_for_a_comparison() {
        let s = Stages::new();
        s.ask(1);
        assert_eq!(s.next(), "body 1");
        assert_eq!(s.started(), 1);
        // ask 1's comparison runs, held: the next edit's body still comes, before any comparison
        s.ask(2);
        assert_eq!(s.next(), "body 2");
        assert!(s.quiet(), "no comparison is open yet");
        // ask 1's comparison was running: it finishes (the viewer's Pairing drops its answer)
        s.open.send(1).expect("gate");
        assert_eq!(s.next(), "compared 1");
        assert_eq!(s.started(), 2);
        s.open.send(2).expect("gate");
        assert_eq!(s.next(), "compared 2");
    }

    /// A comparison not started whose ask is no longer the newest is dropped: after the one
    /// running, only the newest ask's comparison runs.
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn only_the_newest_asks_comparison_runs_next() {
        let s = Stages::new();
        s.ask(1);
        assert_eq!(s.next(), "body 1");
        assert_eq!(s.started(), 1);
        s.ask(2);
        assert_eq!(s.next(), "body 2");
        s.ask(3);
        assert_eq!(s.next(), "body 3");
        s.open.send(1).expect("gate");
        assert_eq!(s.next(), "compared 1");
        // ask 2's comparison never starts
        assert_eq!(s.started(), 3);
        s.open.send(3).expect("gate");
        assert_eq!(s.next(), "compared 3");
        assert!(s.quiet(), "ask 2 was never compared");
    }

    #[test]
    fn hiding_the_side_drops_what_is_awaited_and_a_reply_from_before_is_ignored() {
        let mut p = Pairing::default();
        let a = p.ask(5);
        p.hide();
        assert!(!p.waiting());
        // the reply of the ask from before hiding, while hidden: ignored
        assert!(!p.take(a, Ok(a_side())));
        assert!(p.side(5, Some(5)).is_none());
        // shown again for the same edit: a new ask; the old one's superseded error is ignored
        let b = p.ask(5);
        assert!(!p.take(a, Err("superseded".into())));
        assert_eq!(p.error(5), None);
        assert!(p.waiting());
        assert!(p.take(b, Ok(a_side())));
        assert!(p.side(5, Some(5)).is_some());
        // hidden after the answer: nothing shown
        p.hide();
        assert!(p.side(5, Some(5)).is_none());
    }

    /// A unit cube built by scx, as scx-record's text record: the pin's body as its line
    /// carries it (the pin's record read into scx and written again).
    fn cube_record() -> String {
        let script = "describe(\"cube\", \"a cube\");\n\
            show(box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0));";
        let case = scx_lab::load(script, &Point::new()).expect("loads");
        let (_, body, _) = scx_lab::run::run_mode_timed(
            &case,
            Mode::Sample,
            scx_lab::run::Scope::Feature,
            &scx_num::budget::Stop::new(),
            &|| 0.0,
        );
        scx_record::write_text(&body.expect("a cube")).expect("writes")
    }

    /// The pin's mesh of a two-face patch, its one edge opened as `E3` (source.rs's fixture).
    fn pin_mesh() -> Json {
        Json::parse(
            r#"{"positions": [[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1]],
              "normals": [[0,0,1],[0,0,1],[0,0,1],[0,0,1],[0,0,1]],
              "triangles": [[0,1,2],[0,2,3],[0,1,4]], "face_of": [0, 0, 1],
              "edges": [[[0,0,0],[1,0,0]]], "edge_faces": [[0, 1]], "refused": []}"#,
        )
        .expect("a mesh")
    }

    /// The pin's side alone (scx-lab-pin's `pin_body_json`): made, with the cube's record and
    /// the mesh, or refused by the pin with no body.
    fn body_line(record: Option<&str>) -> String {
        let pin = if record.is_some() {
            r#"{"outcome":"valid","rank":4,"valid":true,"volume":1.0,"read":"opened","opened_ids":{"faces":[null,"F7"],"edges":["E3"],"vertices":[]},"face_list":[{"kind":"plane","area":2.0},{"kind":"cylinder","area":0.5}]}"#
        } else {
            r#"{"outcome":"pin_error_unsupported","rank":0,"valid":null,"read":null,"not_made":{"node":2,"kind":"pin","name":"pin_error_unsupported"}}"#
        };
        let bodies = Json::obj().with("pin", record).with(
            "pin_mesh",
            if record.is_some() {
                pin_mesh()
            } else {
                Json::Null
            },
        );
        Json::obj()
            .with("stage", "pin_body")
            .with("pin", Json::parse(pin).expect("pin"))
            .with("bodies", bodies)
            .line()
    }

    /// The comparison after a pin body line (`pin_body: "apart"`), the pin's edge `extra`
    /// (no scx partner) and `E3` marked.
    fn apart_line(extra: &str) -> String {
        let n = extra.trim_start_matches('e');
        format!(
            r#"{{"pin":{{"outcome":"valid","rank":4,"opened_ids":{{"faces":[null,"F7"],"edges":["E3"],"vertices":[]}}}},"scx":{{"outcome":"clean","rank":4}},"pin_vs_scx":"bodies_differ","diff":{{"verdict":"fails","moved":[],"unresolved":[],"extra":[{{"edge":{n}}}]}},"pin_body":"apart","bodies":{{"scx":null}}}}"#
        )
    }

    /// lab-pin-early-1 (Brett 12-20): the pin's body line reads into a body to draw at once,
    /// nothing marked; its comparison, coming after without the pin's record and mesh, takes
    /// them from it and marks the edges it found apart, as a comparison carrying them does.
    #[test]
    fn the_pins_body_draws_before_its_comparison_which_then_marks_it() {
        let record = cube_record();
        let line = body_line(Some(&record));
        let body = body_of(&line).expect("reads");
        let scene = body.scene.as_ref().expect("the cube read into scx");
        assert_eq!(scene.faces.len(), 6);
        assert!(scene.edges.iter().all(|e| !e.differs && !e.unresolved));
        let full = body.view.full.as_ref().expect("the pin's mesh");
        assert_eq!(full.triangles.len(), 3);
        assert!(!full.edges[0].differs);
        assert_eq!(body.pin.outcome, ("valid".to_string(), 4));
        // a line from the solidcore side is told apart by its stage, read once
        assert!(matches!(got_of(&line), Ok(Got::Body(_))));
        let extra = scene.edges[2].id.clone();
        let apart = apart_line(&extra);
        assert!(matches!(got_of(&apart), Ok(Got::Compared(Ok(_)))));
        assert!(got_of("{").is_err() && body_of(&apart).is_err());

        let mut p = Pairing::default();
        let a = p.ask(8);
        assert!(p.take_body(a, Box::new(body)));
        // drawn at once, before the comparison, whichever scx body is on screen; the comparison
        // is still awaited and nothing of it shows
        assert!(p.waiting());
        assert!(p.drawn(8, Some(7)).is_some_and(|(s, _)| s.is_ok()));
        assert!(p.side(8, Some(8)).is_none() && p.error(8).is_none());
        assert!(!answered(&p, 8));
        // the comparison comes: it takes the body and marks it
        assert!(p.take(a, Ok(Box::new(side_of(&apart).expect("reads")))));
        assert!(!p.waiting());
        let s = p.side(8, Some(8)).expect("shown with scx's body of 8");
        let marked: Vec<&str> = s
            .scene
            .as_ref()
            .expect("the body taken")
            .edges
            .iter()
            .filter(|e| e.differs)
            .map(|e| e.id.as_str())
            .collect();
        assert_eq!(marked, [extra.as_str()]);
        assert!(
            s.view
                .full
                .as_ref()
                .is_ok_and(|f| f.edges[0].differs == (extra == "E3"))
        );
        assert_eq!(s.view.edge_faces, [[0, 1]]);
        // the drawn body is the comparison's (marked) once it shows, the body alone before
        let (drawn, _) = p.drawn(8, Some(8)).expect("drawn");
        assert!(
            drawn
                .as_ref()
                .is_ok_and(|d| d.edges.iter().any(|e| e.differs))
        );
        let (drawn, _) = p.drawn(8, Some(7)).expect("drawn");
        assert!(
            drawn
                .as_ref()
                .is_ok_and(|d| d.edges.iter().all(|e| !e.differs))
        );
        // a comparison whose body never came says so rather than drawing nothing silently
        let mut p = Pairing::default();
        let a = p.ask(9);
        assert!(p.take(a, Ok(Box::new(side_of(&apart).expect("reads")))));
        let s = p.side(9, Some(9)).expect("shown");
        assert_eq!(
            s.scene.as_ref().err().map(String::as_str),
            Some(BODY_MISSING)
        );
    }

    /// A newer request overtakes the older one at each stage: before its body, between its
    /// body and its comparison, and after both; the older one's body or comparison never shows
    /// over the newer one's.
    #[test]
    fn a_newer_request_overtakes_the_pins_body_and_comparison_at_each_stage() {
        let record = cube_record();
        let body = || Box::new(body_of(&body_line(Some(&record))).expect("reads"));
        let apart = || Ok(Box::new(side_of(&apart_line("e0")).expect("reads")));
        let mut p = Pairing::default();
        // before 7's body: 8 asked; 7's body and comparison arrive late and are dropped
        let a7 = p.ask(7);
        let a8 = p.ask(8);
        assert!(!p.take_body(a7, body()));
        assert!(p.drawn(8, Some(8)).is_none() && p.body(7).is_none());
        assert!(!p.take(a7, apart()));
        assert!(p.waiting() && p.side(8, Some(8)).is_none());
        // between 8's body and its comparison: 9 asked; 8's body goes at once, its
        // comparison is dropped when it comes
        assert!(p.take_body(a8, body()));
        assert!(p.drawn(8, Some(8)).is_some());
        let a9 = p.ask(9);
        assert!(p.drawn(8, Some(8)).is_none() && p.drawn(9, Some(8)).is_none());
        assert!(!p.take(a8, apart()));
        assert!(p.drawn(9, Some(9)).is_none() && p.side(9, Some(9)).is_none());
        // after 9's body and comparison: 10 asked; nothing of 9 shows with 10
        assert!(p.take_body(a9, body()));
        assert!(p.take(a9, apart()));
        assert!(p.side(9, Some(9)).is_some());
        let a10 = p.ask(10);
        assert!(p.drawn(10, Some(9)).is_none() && p.side(10, Some(10)).is_none());
        assert!(
            p.drawn(9, Some(9)).is_none(),
            "scene 9's answer was dropped"
        );
        // hidden between 10's body and its comparison: neither shows, and the late ones drop
        assert!(p.take_body(a10, body()));
        p.hide();
        assert!(p.drawn(10, Some(10)).is_none());
        assert!(!p.take_body(a10, body()));
        assert!(!p.take(a10, apart()));
    }

    /// The pin refuses: its body line says so (no record, the pin's error), at once, before
    /// the comparison; a script that refuses the point gives no body, its refusal the ask's
    /// answer at once.
    #[test]
    fn a_refusal_shows_at_once() {
        let line = body_line(None);
        let body = body_of(&line).expect("reads");
        assert_eq!(body.pin.outcome, ("pin_error_unsupported".to_string(), 0));
        assert!(body.pin.not_made.is_some());
        assert_eq!(
            body.scene.as_ref().err().map(String::as_str),
            Some("the pin made no body")
        );
        assert!(body.view.full.is_err());
        let mut p = Pairing::default();
        let a = p.ask(4);
        assert!(p.take_body(a, Box::new(body)));
        let (scene, view) = p
            .drawn(4, None)
            .expect("the refusal, before the comparison");
        assert!(scene.is_err() && view.full.is_err());
        assert!(p.body(4).is_some_and(|b| b.pin.not_made.is_some()));
        // the script refuses the point: the answer, no body
        let a = p.ask(5);
        assert!(p.take(a, Err("case refused: no such parameter".into())));
        assert_eq!(p.error(5), Some("case refused: no such parameter"));
        assert!(p.drawn(5, Some(5)).is_none() && answered(&p, 5));
    }

    #[test]
    fn a_starred_pair_shows_enough_digits_to_differ_and_unresolved_edges_stay_apart() {
        let line = r#"{"pin":{"outcome":"valid","rank":4,"volume":1000.0000001,"area":5.0},"scx":{"outcome":"clean","rank":4,"volume":1000.0000002,"area":5.0},"pin_vs_scx":"bodies_differ","diff":{"verdict":"inconclusive","moved":[{"edge":3,"nearest":5}],"unresolved":[{"edge":4}],"extra":[]}}"#;
        let s = side_of(line).expect("reads");
        let r = rows(&s);
        let v = r.iter().find(|r| r.what == "volume").expect("a volume row");
        // 1e-10 relative: the same at CLOSE, so six decimals, equal text
        assert!(!v.differs);
        assert_eq!(v.scx, v.pin);
        // 2e-7 relative: starred, though both read 1.000000 at six decimals
        let line = line
            .replace("1000.0000001", "1.0000002")
            .replace("1000.0000002", "1.0000004");
        let s = side_of(&line).expect("reads");
        let r = rows(&s);
        let v = r.iter().find(|r| r.what == "volume").expect("a volume row");
        assert!(v.differs);
        assert_eq!((v.scx.as_str(), v.pin.as_str()), ("1.0000004", "1.0000002"));
        // apart, but the same even at 17 decimals: scientific notation
        let line = line
            .replace("1.0000002", "1e-20")
            .replace("1.0000004", "2e-20");
        let s = side_of(&line).expect("reads");
        let v = rows(&s)
            .into_iter()
            .find(|r| r.what == "volume")
            .expect("a volume row");
        assert!(v.differs);
        assert_eq!(
            (v.scx.as_str(), v.pin.as_str()),
            ("2.000000e-20", "1.000000e-20")
        );
        assert_eq!(s.scx_edges.apart, ["e3"]);
        assert_eq!(s.scx_edges.unresolved, ["e4"]);
    }
}
