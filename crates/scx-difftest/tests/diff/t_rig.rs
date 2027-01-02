// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel rig through scx: every traced case of the pin's `kernel_cases` (the
//! rig's export from SolidCraft, copied by `cargo xtask sync-pin-cases`), each of its calls
//! run through `scx_rig`, the one mapping of SolidCraft's call vocabulary to scx. This is the
//! swap's measure: every case SolidCraft's rig answers must come out at least as well on scx.
//!
//! **Lines** (`rig_count.txt`):
//! - one **whole-case** line per case, `<area>/<case> <landing> rig=<status>`: the case's
//!   calls run in order on scx's own chain (the case's recorded bodies opened, then each
//!   call's output fed to the calls after it, as SolidCraft runs them). A pick reads the
//!   recorded body by record index and an scx-built body by place (`scx_rig::pick`).
//!   `rig=` is SolidCraft's own result at solidcore 8ddce901 (the case's `rig.status`:
//!   `pass`, `fail`, `unsupported`, or `none` where the export has no rig run), the pin side
//!   of the swap (marked `rig@8ddce901` in the parity table). The landing:
//!   - `built truth`: every result built (or left as recorded), and their total volume meets
//!     the case's `expected.volume_mm3` within its tolerance; `built bounded`: the same, where
//!     that tolerance is wider than 1e-4 in all (a coarse volume condition passed, never counted
//!     as right: [`crate::wide_truths`]); `built rig`: no closed form, and
//!     the total equals the rig's measured volume at 1e-6; `built unchecked`: nothing to judge
//!     by (neither a closed form nor a rig volume, or `bodies untraced`: the design holds more
//!     bodies than the case's results, copies a pattern placed without a traced call);
//!   - `built allowed <PF row>`: no closed form, off the rig's volume on purpose (ruled, a
//!     docs/12 entry), and equal to the volume scx is held to instead (`ALLOWED`);
//!   - `differs truth <rel>` / `differs rig <rel>`: built, and off the closed form (or the
//!     rig's volume) by the relative error shown (its power of ten);
//!   - `<category> [truth] #<i> <op> <why>`: the first call that did not build, scx's
//!     landing (`refused`, `unsupported`, `failed` or `input`, as `scx_rig::Land`), `truth`
//!     where the case expects a refusal and scx refuses. `unsupported op <name>` and
//!     `unsupported <op> <what>` are the swap's API gaps;
//!   - `check-fails #<i> <op> <kinds> [<row>][ operand-fails]`: every call built, but a
//!     result body call `i` made fails SolidCraft's check (below), with the kinds of its
//!     findings and the row filed for them (`CHECK_ROWS`); `operand-fails` where one of that
//!     call's operands fails a check of a same kind too.
//! - one **per-call** line for each call whose operands are all recorded bodies (the pin's
//!   own inputs), `<area>/<case>#<i> <op> <category> [why] pin=<built|refused>`: the call
//!   alone through scx; `pin=` is the pin's recorded answer where the fillets or booleans
//!   record holds the call and says it built or refused ([`pin_recorded`]), else the traced
//!   call itself (`refused` where the trace holds the kernel's error, else `built`).
//!
//! **The check** (PF2058): SolidCraft refuses a feature whose result fails
//! `scx_check::check` at `Scope::Full`, read by the swap's rule (`scx_rig::check::verdict`: a
//! definite finding fails; undecided, out of budget, or a non-manifold vertex alone passes
//! with a warning). Each result body of the case that a call made is checked so, at the one
//! site [`checked`] (`checks.rs`, shared with the suites), under its budget; a body that
//! fails lands the case `check-fails` (before its volume is judged). Bodies left as recorded
//! and intermediate bodies are not
//! checked. stderr's `rig: checks` line is the census: bodies checked, how they read, the
//! failing kinds by op, and the slowest checks; a check taking 10 s or more is named. A case
//! on the check's slow list (`rig_check_slow.txt`, each line naming its cost row: its result's
//! check takes 10 s or more) is not checked unless `SCX_RIG_SLOW=1` or `SCX_RIG_ONLY` names
//! it; its line stays as blessed without the check.
//!
//! **The gate.** A line landing worse than `rig_count.txt` records fails the test (ranks:
//! built truth or rig, then built unchecked, then differs, then check-fails, then refused,
//! unsupported, failed, input); `SCX_BLESS_RIG=1` rewrites the file. `SCX_RIG_ONLY=<text>` runs only the cases
//! whose key holds the text, without the gate. A case taking 20 s or more, and a call taking
//! 10 s or more, is named on stderr (`--no-capture` shows it).
//!
//! **Saving** (SolidCraft saves every result): each body a call builds is written with
//! `scx_record::encode`, read back and written again; where that fails or the second record
//! differs from the first, the call's line ends ` record=<why>` (and the whole-case line
//! ` record=#<i> <why>` for the chain's first such call). A line that newly ends so fails the
//! gate; each one blessed is a PF row. Each body is also written twice (the same bytes both
//! times). The bodies the case opens from its records are saved the same way; they make no
//! line. stderr's `rig: saves` line is the census of all of it (SC-CACHE): bodies saved,
//! their records' total size, and each reason a body did not save.
//!
//! **Stability** (`rig_saves_are_stable`, SC-CACHE): a model cache keys stored face names by
//! the record's face order, so the same inputs must save as the same bytes. The first case (by
//! key) bringing in each op not yet seen is run twice in this process and once in a fresh
//! process (this test binary run again), and every made body's record must be the same bytes
//! each time.
//!
//! **The slow list** (`rig_slow.txt`, the 12-06 RIG SLOW CASES ruling): cases that take minutes
//! for a known slow-down (each line names its SD row) are skipped unless `SCX_RIG_SLOW=1`, so
//! branch runs and gates stay fast; their rows stay in `rig_count.txt` as blessed, and a bless
//! without `SCX_RIG_SLOW` keeps them. `SCX_RIG_ONLY` runs a listed case it names. A case
//! leaves the list when its SD row is fixed.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use serde_json::Value as Json;

use super::pin_record::tree;
use super::proofs::{Counts, counts};
use super::t_booleans::{bucket, records, rel, same, scx_volume};
use super::t_fillets::{increase_bound, increase_met};
use super::wide_truths::{self, Tolerance, within};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_import_sc::Opened;
use scx_num::budget::Stop;
use scx_rig::Operand;
use scx_rig::check::Verdict;

use super::checks::checked;

const BLESS: &str = "SCX_BLESS_RIG";
const ONLY: &str = "SCX_RIG_ONLY";
const SLOW: &str = "SCX_RIG_SLOW";
/// The slow list: `<case> <SD row: why>` per line.
const SLOW_LIST: &str = include_str!("rig_slow.txt");
const COUNTS: Counts = counts!("rig");
/// Each call's budget, as `t_fillets` gives a blend.
const BUDGET: u64 = 1_000_000_000;
/// The check's slow list: `<case> <row>: <why>` per line, cases whose result check takes
/// 10 s or more (the budget does not bound it), not checked unless `SCX_RIG_SLOW=1` or
/// `SCX_RIG_ONLY` names the case.
const CHECK_SLOW_LIST: &str = include_str!("rig_check_slow.txt");

fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(dir).unwrap() {
        let p = e.unwrap().path();
        let name = p.file_name().unwrap().to_string_lossy().into_owned();
        if p.is_dir() {
            walk(&p, out);
        } else if name.ends_with(".json") && !name.ends_with(".bodies.json") {
            out.push(p);
        }
    }
}

/// Every traced case file, by key order.
pub(super) fn case_files() -> Vec<(String, PathBuf)> {
    let root = crate::pin_cases::kernel_cases();
    let mut paths = Vec::new();
    walk(&root, &mut paths);
    let mut out: Vec<(String, PathBuf)> = paths
        .into_iter()
        .map(|p| {
            let rel = p.strip_prefix(&root).unwrap().with_extension("");
            (rel.to_string_lossy().replace('\\', "/"), p)
        })
        .collect();
    out.sort();
    out
}

/// A body slot of the chain.
enum Slot {
    /// A recorded body, by its key in the records.
    Rec(String),
    /// A body scx built.
    Built(Brep),
    /// The call that made it did not build.
    Missing,
}

fn strs(v: &Json) -> Vec<String> {
    v.as_array()
        .into_iter()
        .flatten()
        .filter_map(|x| x.as_str().map(str::to_owned))
        .collect()
}

fn guarded<T>(f: impl FnOnce() -> Result<T, scx_rig::Land>) -> Result<T, scx_rig::Land> {
    catch_unwind(AssertUnwindSafe(f)).unwrap_or_else(|p| {
        Err(scx_rig::Land::Failed(format!(
            "panicked: {}",
            p.downcast_ref::<String>()
                .cloned()
                .or_else(|| p.downcast_ref::<&str>().map(|s| (*s).to_owned()))
                .unwrap_or_default()
        )))
    })
}

/// One call through `scx_rig` under its own budget: every body it made, in the trace's output
/// order.
fn call(
    op: &str,
    params: &Json,
    ins: &[Operand<'_>],
    doc: &Document,
) -> Result<Vec<Brep>, scx_rig::Land> {
    let params = tree(params).map_err(scx_rig::Land::Input)?;
    let settings = crate::proofs::settings(BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
    guarded(|| scx_rig::ops::run_all(op, &params, ins, &mut cx).map(|r| r.bodies))
}

/// What checking the cases' results came to (the `rig: checks` census).
#[derive(Default)]
struct Checks {
    /// Bodies checked.
    bodies: usize,
    /// Clean.
    clean: usize,
    /// Passed with a warning: undecided items, out of budget, or non-manifold vertices alone.
    warned: usize,
    /// Of those, out of budget.
    exhausted: usize,
    /// Failing, by `<op> <kinds>`.
    fails: BTreeMap<String, usize>,
    /// The checks' wall time, summed over the threads (the census line's cost figure only).
    secs: f64,
    /// The slowest checks: (seconds, `<case>#<call> <op>`), the ten slowest kept.
    slowest: Vec<(f64, String)>,
}

impl Checks {
    fn tally(&mut self, op: &str, v: &Verdict) {
        self.bodies += 1;
        match v {
            Verdict::Clean => self.clean += 1,
            Verdict::Warned { exhausted, .. } => {
                self.warned += 1;
                self.exhausted += usize::from(*exhausted);
            }
            Verdict::Fails(k) => {
                *self
                    .fails
                    .entry(format!("{op} {}", k.join(",")))
                    .or_default() += 1
            }
        }
    }

    fn keep_slowest(&mut self, more: Vec<(f64, String)>) {
        self.slowest.extend(more);
        self.slowest
            .sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
        self.slowest.truncate(10);
    }

    fn absorb(&mut self, o: Self) {
        self.bodies += o.bodies;
        self.clean += o.clean;
        self.warned += o.warned;
        self.exhausted += o.exhausted;
        self.secs += o.secs;
        self.keep_slowest(o.slowest);
        for (k, n) in o.fails {
            *self.fails.entry(k).or_default() += n;
        }
    }
}

/// What saving a case's bodies came to (the SC-CACHE census).
#[derive(Default)]
struct Saves {
    /// Bodies calls made that save.
    made: usize,
    /// Their records' total size, in bytes.
    bytes: usize,
    /// Recorded bodies the case opened that save.
    opened: usize,
    /// Bodies that do not save: `made <why>` or `opened <why>`, with how many.
    unsaved: BTreeMap<String, usize>,
    /// Each saved made body's record hashed, in call order: the stability test's print.
    prints: Vec<u64>,
    /// The largest records: (bytes, `<case>#<call>`), the five largest kept.
    largest: Vec<(usize, String)>,
}

impl Saves {
    /// Save a body a call made: `Err(why)` where it does not save.
    fn made(&mut self, b: &Brep, doc: &Document, at: &str) -> Result<(), String> {
        use std::hash::BuildHasher as _;
        match saved(b, doc) {
            Ok(bytes) => {
                self.made += 1;
                self.bytes += bytes.len();
                self.keep_largest(vec![(bytes.len(), at.to_owned())]);
                self.prints
                    .push(scx_base::hash::FixedState.hash_one(bytes.as_slice()));
                Ok(())
            }
            Err(w) => {
                *self.unsaved.entry(format!("made {w}")).or_default() += 1;
                Err(w)
            }
        }
    }

    /// Save a body the case opened from its records.
    fn opened(&mut self, b: &Brep, doc: &Document) {
        match saved(b, doc) {
            Ok(_) => self.opened += 1,
            Err(w) => *self.unsaved.entry(format!("opened {w}")).or_default() += 1,
        }
    }

    fn keep_largest(&mut self, more: Vec<(usize, String)>) {
        self.largest.extend(more);
        self.largest.sort_by(|a, b| b.cmp(a));
        self.largest.truncate(5);
    }

    fn absorb(&mut self, o: Self) {
        self.keep_largest(o.largest);
        self.made += o.made;
        self.bytes += o.bytes;
        self.opened += o.opened;
        for (k, n) in o.unsaved {
            *self.unsaved.entry(k).or_default() += n;
        }
    }
}

/// `b`'s record, or why it does not save: it does not write, writes differently a second
/// time, does not read back, or reads back as a body whose record differs.
fn saved(b: &Brep, doc: &Document) -> Result<Vec<u8>, String> {
    use scx_record::{ReadCause, WriteCause};
    let bytes = scx_record::encode(b).map_err(|e| match e.cause {
        WriteCause::NoRecord { record } | WriteCause::MixedRational { record } => {
            format!("encode_{}_{record}", e.name())
        }
        _ => format!("encode_{}", e.name()),
    })?;
    if scx_record::encode(b).ok().as_ref() != Some(&bytes) {
        return Err("unstable".to_owned());
    }
    let back =
        scx_record::decode(&bytes, doc, scx_record::Limits::DEFAULT).map_err(|e| {
            match &e.cause {
                ReadCause::Invalid(f) => format!("decode_invalid_{}", f.name()),
                _ => format!("decode_{}", e.name()),
            }
        })?;
    match scx_record::encode(&back) {
        Ok(again) if again == bytes => Ok(bytes),
        Ok(_) => Err("changed".to_owned()),
        Err(e) => Err(format!("reencode_{}", e.name())),
    }
}

fn land_text(l: &scx_rig::Land) -> String {
    l.to_string()
}

/// A case's lines: key and text.
type Lines = Vec<(String, String)>;

/// The pin's recorded answers to a fillets and a booleans call.
const PIN_ANSWERS: [&str; 2] = [
    include_str!("fillets_pin.txt"),
    include_str!("booleans_pin.txt"),
];

/// Whether the pin builds the call `<area>/<case>#<i>`, as its recording says: a case the pin
/// itself fails holds no traced error (`fillets/3750`, known-failing there). `None` where no
/// record holds the call, or holds neither a build nor a refusal of it.
fn pin_recorded(call: &str) -> Option<&'static str> {
    static ROWS: std::sync::LazyLock<BTreeMap<&'static str, &'static str>> =
        std::sync::LazyLock::new(|| {
            // a row is `<key> <inputs' hash> <answer> ...`
            PIN_ANSWERS
                .iter()
                .flat_map(|t| t.lines().skip(1))
                .filter_map(|l| {
                    let mut w = l.split(' ');
                    let key = w.next()?;
                    w.nth(1).map(|answer| (key, answer))
                })
                .collect()
        });
    // the fillets record names its calls without their area
    let key = super::pin_cache::esc(call.strip_prefix("fillets/").unwrap_or(call));
    match *ROWS.get(key.as_str())? {
        "built" => Some("built"),
        "refused" => Some("refused"),
        _ => None,
    }
}

#[test]
fn the_pin_word_of_a_call_is_its_recorded_answer() {
    let known_failing = "fillets/3750-fillet-top-face-slot-rims-into-rounded-wall-foot-r0-5#1";
    assert_eq!(pin_recorded(known_failing), Some("refused"));
    let joined = "booleans/1107-join-hollow-hub-with-nine-blades#30";
    assert_eq!(pin_recorded(joined), Some("built"));
    assert_eq!(pin_recorded("fillets/no-such-case#0"), None);
}

/// The lines of one case: its whole-case line, then its per-call lines; what saving its
/// bodies came to; and, with `check`, what checking its results came to ([`checked`];
/// without it nothing is checked and no line says `check-fails`). A call, or a result's
/// check, taking 10 s or more is named on stderr.
#[allow(clippy::disallowed_types)] // the slow-call lines read the wall clock; no landing depends on them
#[expect(
    clippy::panic,
    reason = "a test helper: a case with a malformed increase truth fails the test"
)]
fn run_case(key: &str, path: &Path, check: bool) -> (Lines, Saves, Checks) {
    let case: Json = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let recs = records(path.parent().unwrap(), &case);
    let rig = case["rig"]["status"].as_str().unwrap_or("none").to_owned();
    let doc = Document::default();
    let mut lines = Vec::new();
    let mut opened: BTreeMap<String, Result<Opened, String>> = BTreeMap::new();
    for (k, r) in &recs {
        let o = tree(r).and_then(|t| crate::proofs::open_record(&t, &doc));
        opened.insert(k.clone(), o);
    }
    let mut saves = Saves::default();
    for o in opened.values().flatten() {
        saves.opened(&o.body, &doc);
    }
    let mut slots: BTreeMap<String, Slot> = recs
        .keys()
        .map(|k| (k.clone(), Slot::Rec(k.clone())))
        .collect();
    let mut first_fail: Option<String> = None;
    let mut first_unsaved: Option<String> = None;
    // each body a call made: the call's index, op and operand slots (for the check)
    let mut made_by: BTreeMap<String, (usize, String, Vec<String>)> = BTreeMap::new();
    let retruth = RETRUTHED.iter().find(|t| t.case == key);
    let final_truth = RESULT_TRUTHS.iter().find(|t| t.case == key);
    // the bodies the retruthed call built
    let mut kept: Option<Vec<Brep>> = None;
    let steps = case["calls"].as_array().cloned().unwrap_or_default();
    for (i, s) in steps.iter().enumerate() {
        let op = s["op"].as_str().unwrap_or("").to_owned();
        let ins = strs(&s["inputs"]);
        let outs = strs(&s["outputs"]);
        if op == "copy" || op == "tagged" {
            let src = ins.first().and_then(|k| slots.get(k));
            let copied = match src {
                Some(Slot::Rec(k)) => Slot::Rec(k.clone()),
                Some(Slot::Built(b)) => Slot::Built(b.clone()),
                _ => Slot::Missing,
            };
            if let Some(o) = outs.first() {
                match ins.first().and_then(|k| made_by.get(k)).cloned() {
                    Some(m) => made_by.insert(o.clone(), m),
                    None => made_by.remove(o),
                };
                slots.insert(o.clone(), copied);
            }
            continue;
        }
        // the operands as the chain has them
        let (got, all_recorded) = {
            let mut operands = Vec::new();
            let mut why_not = None;
            let mut all_recorded = true;
            for k in &ins {
                match slots.get(k) {
                    Some(Slot::Rec(r)) => match opened.get(r) {
                        Some(Ok(o)) => operands.push(Operand::opened(&o.body, &o.index)),
                        Some(Err(w)) => why_not = Some(scx_rig::Land::Input(format!("open {w}"))),
                        None => why_not = Some(scx_rig::Land::Input(format!("no record {r}"))),
                    },
                    Some(Slot::Built(b)) => {
                        all_recorded = false;
                        operands.push(Operand::built(b));
                    }
                    Some(Slot::Missing) | None => {
                        all_recorded = false;
                        if why_not.is_none() {
                            why_not = Some(scx_rig::Land::Input("earlier".into()));
                        }
                    }
                }
            }
            let got = match why_not {
                Some(l) => Err(l),
                None => {
                    let t = std::time::Instant::now();
                    let got = call(&op, &s["params"], &operands, &doc);
                    if t.elapsed().as_secs() >= 10 {
                        eprintln!("rig: slow call {key}#{i} {op}: {:.0?}", t.elapsed());
                    }
                    got
                }
            };
            (got, all_recorded)
        };
        let mut saved = None;
        for b in got.iter().flatten() {
            if let Err(w) = saves.made(b, &doc, &format!("{key}#{i}")) {
                saved.get_or_insert(w);
            }
        }
        if first_unsaved.is_none() {
            first_unsaved = saved.as_ref().map(|w| format!("#{i} {w}"));
        }
        if all_recorded {
            let traced = if s.get("error").is_some() {
                "refused"
            } else {
                "built"
            };
            let pin = pin_recorded(&format!("{key}#{i}")).unwrap_or(traced);
            let scx = match &got {
                Ok(_) => "built".to_owned(),
                Err(l) => land_text(l),
            };
            let record = saved.map(|w| format!(" record={w}")).unwrap_or_default();
            lines.push((
                format!("{key}#{i}"),
                format!("{op} {scx} pin={pin}{record}"),
            ));
        }
        if let (Some(t), Ok(made)) = (retruth, &got)
            && t.call == i
        {
            kept = Some(made.clone());
        }
        match got {
            Ok(made) => {
                // a call making fewer bodies than the trace names (a split that left the
                // body whole) leaves the rest missing
                let mut made = made.into_iter();
                for o in &outs {
                    made_by.insert(o.clone(), (i, op.clone(), ins.clone()));
                    let slot = made.next().map_or(Slot::Missing, Slot::Built);
                    slots.insert(o.clone(), slot);
                }
            }
            Err(l) => {
                for o in &outs {
                    slots.insert(o.clone(), Slot::Missing);
                }
                if first_fail.is_none() && !matches!(&l, scx_rig::Land::Input(w) if w == "earlier")
                {
                    first_fail = Some(format!("{} #{i} {op} {}", l.category(), l.why()));
                }
            }
        }
    }
    // SolidCraft's check of each result a call made, before the volume is judged
    let mut checks = Checks::default();
    let check_fail = if check && first_fail.is_none() {
        check_results(key, &case, &slots, &opened, &made_by, &doc, &mut checks)
    } else {
        None
    };
    let e = &case["expected"];
    // the case's bodies at its end: made by a call, or an operand left as recorded
    let results: Vec<Option<&Brep>> = case["result"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|r| {
            let rec = |k: &str| match opened.get(k) {
                Some(Ok(o)) => Some(&o.body),
                _ => None,
            };
            match (r["made"].as_str(), r["operand"].as_str()) {
                (Some(m), _) => match slots.get(m) {
                    Some(Slot::Built(b)) => Some(b),
                    Some(Slot::Rec(k)) => rec(k),
                    _ => None,
                },
                (None, Some(k)) => rec(k),
                (None, None) => None,
            }
        })
        .collect();
    // the design's body count where the case or the rig's run states it: a result list short
    // of it (copies a pattern placed, not traced as calls) leaves the volume unjudged
    let bodies = e["body_count"]
        .as_u64()
        .or_else(|| case["rig"]["measured"]["body_count"].as_u64());
    let expects_refusal = retruth.is_none()
        && final_truth.is_none()
        && matches!(e["outcome"].as_str(), Some("refused" | "solid_or_refused"));
    let whole = if let Some(f) = first_fail {
        let truth = expects_refusal && f.starts_with("refused ");
        if truth {
            f.replacen("refused ", "refused truth ", 1)
        } else {
            f
        }
    } else if let Some(t) = retruth {
        let v: Result<f64, String> = kept.iter().flatten().map(scx_volume).sum();
        match v {
            Err(w) => format!("built unchecked volume {w}"),
            Ok(v) if within(v, t.volume, &serde_json::json!({ "rel": 1e-8 })) => {
                format!("built truth {}", t.row)
            }
            Ok(v) => format!("differs truth {}", bucket(rel(v, t.volume))),
        }
    } else {
        graded(&results, check_fail, bodies, |found| {
            let vols: Result<Vec<f64>, String> = found.iter().map(|b| scx_volume(b)).collect();
            // a truth relative to an unchanged operand (#31486): the operand's volume and the
            // most the case may add to it
            let grown = increase_bound(e)
                .unwrap_or_else(|w| panic!("{key}: {w}"))
                .map(|(over, upper)| {
                    let base = match opened.get(over) {
                        Some(Ok(o)) => scx_volume(&o.body),
                        Some(Err(w)) => Err(w.clone()),
                        None => Err(format!("no volume baseline body {over}")),
                    };
                    base.map(|b| (b, upper))
                });
            // the case's truth, or the ruling's in its place
            let (want, tol, row) = match final_truth {
                Some(t) => (
                    Some(t.volume),
                    serde_json::json!({ "rel": tighter(&e["tolerance"], t.rel) }),
                    Some(t.row),
                ),
                None => (e["volume_mm3"].as_f64(), e["tolerance"].clone(), None),
            };
            match vols {
                Err(w) => format!("built unchecked volume {w}"),
                Ok(_) if let Some(Err(w)) = &grown => format!("built unchecked volume {w}"),
                Ok(vs) => {
                    let v: f64 = vs.iter().sum();
                    match (want, case["rig"]["measured"]["volume_mm3"].as_f64()) {
                        (Some(want), _) => {
                            let name = key.rsplit('/').next().unwrap_or(key);
                            let coarse = wide_truths::only_bounds(name, &want.into(), &tol);
                            truth_line(v, want, &tol, row, coarse)
                        }
                        (None, _) if let Some(Ok((base, upper))) = grown => {
                            if increase_met(base, upper, v) {
                                "built truth".to_owned()
                            } else {
                                format!("differs truth {}", bucket(rel(v - base, upper)))
                            }
                        }
                        (None, Some(pin)) if same(v, pin) => "built rig".to_owned(),
                        (None, Some(_)) if let Some(row) = allowed(key, v) => {
                            format!("built allowed {row}")
                        }
                        (None, Some(pin)) => format!("differs rig {}", bucket(rel(v, pin))),
                        (None, None) => "built unchecked".to_owned(),
                    }
                }
            }
        })
    };
    let record = first_unsaved
        .map(|w| format!(" record={w}"))
        .unwrap_or_default();
    lines.insert(0, (key.to_owned(), format!("{whole} rig={rig}{record}")));
    (lines, saves, checks)
}

/// The rows filed for results failing the check, by op and kinds (each kind once, sorted, as
/// `check-fails` lines give them): a failing line names its row. A failure of an op and kinds
/// not here is new: file it and add its row.
const CHECK_ROWS: &[(&str, &str, &str)] = &[
    ("boolean", "EdgesWithinCoincidence", "PF2119"),
    // The pins' walls a lens 1e-5 deep, crossing at the zone on the recorded body and on its
    // offset (#24992; t2 1221zzQS).
    ("offset_faces", "FacesCross", "PF6232"),
];

/// The case's result bodies that a call made, each checked as SolidCraft checks it
/// ([`checked`]), tallied in `checks`: the first failing one's `check-fails #<i> <op>
/// <kinds>[ operand-fails]`, where `operand-fails` says an operand of the call that made it
/// fails a check of a same kind too.
#[allow(clippy::disallowed_types)] // the slow-check line and census read the wall clock; no landing depends on them
fn check_results(
    key: &str,
    case: &Json,
    slots: &BTreeMap<String, Slot>,
    opened: &BTreeMap<String, Result<Opened, String>>,
    made_by: &BTreeMap<String, (usize, String, Vec<String>)>,
    doc: &Document,
    checks: &mut Checks,
) -> Option<String> {
    let body_of = |k: &str| match slots.get(k) {
        Some(Slot::Rec(r)) => opened.get(r).and_then(|o| o.as_ref().ok()).map(|o| &o.body),
        Some(Slot::Built(b)) => Some(b),
        Some(Slot::Missing) | None => None,
    };
    let mut first = None;
    for r in case["result"].as_array().into_iter().flatten() {
        let Some(m) = r["made"].as_str() else {
            continue;
        };
        let (Some(Slot::Built(b)), Some((i, op, ins))) = (slots.get(m), made_by.get(m)) else {
            continue;
        };
        let t = std::time::Instant::now();
        let v = checked(b, doc);
        let secs = t.elapsed().as_secs_f64();
        if secs >= 10.0 {
            eprintln!("rig: slow check {key}#{i} {op}: {secs:.0} s");
        }
        checks.secs += secs;
        checks.keep_slowest(vec![(secs, format!("{key}#{i} {op}"))]);
        checks.tally(op, &v);
        if first.is_some() {
            continue;
        }
        if let Verdict::Fails(kinds) = v {
            let inherited = ins.iter().filter_map(|k| body_of(k)).any(|o| {
                matches!(checked(o, doc), Verdict::Fails(had) if kinds.iter().any(|x| had.contains(x)))
            });
            let kinds = kinds.join(",");
            let row = CHECK_ROWS
                .iter()
                .find(|(o, k, _)| *o == op.as_str() && *k == kinds)
                .map(|(_, _, r)| format!(" {r}"))
                .unwrap_or_default();
            let note = if inherited { " operand-fails" } else { "" };
            first = Some(format!("check-fails #{i} {op} {kinds}{row}{note}"));
        }
    }
    first
}

/// A rig line whose volume differs from SolidCraft's on purpose (ruled): scx is held to its
/// own `volume`, checked apart from scx and the pin, and the line lands `built allowed <row>`
/// (ranked with built truth). Each is described in `docs/12-solidcore-bugs.md` under the slug
/// its comment names; `row` is its PF row.
struct Allowed {
    case: &'static str,
    volume: f64,
    row: &'static str,
}

/// The rig's allowed differences. The peg's front edge and concave arc chamfered by 2 in one
/// call: SolidCraft's pin fills the corner with one patch (9383.37), scx chamfers the front
/// edge first and the arc on what it leaves, which is the pin's own answer for the two edges
/// chamfered in turn and the closed form of that solid, 9374.142833 (plane bevel and cone
/// bevel cut by the front bevel's plane, integrated apart from both kernels; scx-blend
/// `rails_cross`). Ruled 12-06 (PF1480): "together" has no unique truth.
/// `bug:chamfer-corner-together-fill`.
const ALLOWED: &[Allowed] = &[Allowed {
    case: "fillets/report-peg-front-and-concave-chamfers-together-d2",
    volume: 9374.142833,
    row: "PF1480",
}];

/// A case whose expected refusal or volume a ruling replaced with the volume of the body one
/// call builds.
struct Retruth {
    case: &'static str,
    call: usize,
    volume: f64,
    row: &'static str,
}

/// Rule B (row `PF3326`, ruled by the owner 12-13): where no one-after-the-other body exists,
/// equal sizes included, the asked rounds build `A ∩ B`. The 80 x 15 x 20 box's two end
/// verticals at 7.51 expected a refusal naming 7.5 (past the full round); they build the box
/// less the union of the two rounds' corner sections, 23515.857399105 (t_fillets `TRUTHS`).
///
/// One reading per split run (row `PF5162`, the owner's one-behaviour rule 12-17): the bore's
/// two chamfered edges are one run read at its middle, 741088.050905254 (t_fillets `TRUTHS`),
/// where the case's 740832.7227191 reads each piece at its own middle.
///
/// One wall-foot setting, stop by default (row `PF5612`, Brett D69 12-18): the pocket's rim
/// chamfered 5.5 all round stops on its floor carried on under the sides, 19278.333333333
/// (t_fillets `TRUTHS`), where the case's 19265.666666667 is the cut under (ruling d7).
const RETRUTHED: &[Retruth] = &[
    Retruth {
        case: "fillets/4782-fillet-two-end-verticals-past-a-full-round",
        call: 3,
        volume: 23_515.857_399_105,
        row: "PF3326",
    },
    Retruth {
        case: "fillets/14283-chamfer-tangent-bore-edges",
        call: 3,
        volume: 741_058.092_27,
        row: "PF8076",
    },
    Retruth {
        case: "fillets/every-chamfer-pocket-rim-5-5-past-the-floor",
        call: 3,
        volume: 19_278.333_333_333,
        row: "PF5612",
    },
];

/// A case's final result whose volume a ruling replaced: judged as any case's result is, after
/// its results are found and pass the check and its body count holds, against `volume` within
/// the tighter of the case's own relative tolerance and `rel`. (A [`Retruth`] instead judges one
/// call's bodies, for a case whose truth is not its final result's.)
struct ResultTruth {
    case: &'static str,
    volume: f64,
    rel: f64,
    row: &'static str,
}

/// A chamfer's distance along a curved face (row `PF5783`, Brett D59): its foot lies the arc
/// `d` round the face's section, where the cases' figures take the chord `d` (docs/12
/// `chamfer-section-chord-setback`). Each case's own method with the arc's turn `d / R`
/// (t_fillets `TRUTHS`, with each derivation). Each case has one result, made by its last
/// call (the chamfer).
///
/// The slot's back wall across a rounded groove (row `PF1992`): the case's figure takes the
/// contacts of a ball rolled between the wall and the top, whose feet on the round and the
/// groove are off the distance asked. Held along each face's section instead, by the case's own
/// closed-form top `z = y + 20 + sqrt2 f(x)`: at each point of the edge the section is taken in
/// the plane square to it, the wall's foot `d` straight below, the top's foot at arc length `d`
/// along the section (Newton on Gauss-Legendre pieces split where it crosses the joints), and
/// the area between wall, chord and section is swept along the edge with the factor
/// `1 - k a` of its bend, cut at the slot's side `x = 1.3`. Removed 0.109083067 at 0.4 and
/// 0.027214626 at 0.2 (the case's: 0.119385080, 0.029516173), the same to 1e-9 from 100 to 200
/// chords a section and 20 to 80 panels a stretch. The traced net has under 0.8 mm^2, so at
/// 1e-5 it owes at most 8e-6 mm^3, 1e-9 of the volume.
///
/// The `18823` rows with one (row `PF1992`): the same integral over the case's own groove
/// (t_fillets' `TRUTHS`); the cases' figures stand the chamfer at the pin's distance across the
/// groove. The two windows named `bands-overlap-refused` that build now have no result recorded
/// to judge here, so they land `input no result built`, and t_fillets judges their volume. So does
/// the round 2.8 of the window of `27668` (row `PF9585`), whose volume scx-blend's `past_first_blend` holds.
///
/// One wall-foot setting, stop by default (row `PF5612`, Brett D69 12-18): a window's top edge
/// chamfered past its filled inner corners (row `PF4948`) stops on the walls across those corners
/// carried on up, where the cases' figures cut under them, and keeps the material over each
/// corner. On the flat wall the case's 7932.936533333 plus
/// `2 int_2.6^2.8 (2.8 - x) 1.25 (x - 2.6) dx = 1.25 * 0.2^3 / 3` = 0.003333333. On the tube
/// its 135405.583488400 plus
/// `int_42.6^sqrt(1825) (rho - 42.6) 2 rho (asin(15 / rho) - acos(40 / rho)) drho` =
/// 0.001760628 (midpoints, 2e5 steps).
///
/// A round past a tighter corner is the ball rolled there (row `PF7558`): the cases' figures are
/// the pin's volumes, whose patch in the corner was no ball's until its #42251
/// (t_fillets `TRUTHS`, with the integral).
///
/// The two spline flares (row `PF7411`) state their volume as a range; the truth is the closed
/// form in its middle, worked out again from the control points. With `t` the second zero of the
/// meridian's height `y(v)`: the square one is `1200 - int_t^1 -4 (4 - 3 v)^2 y'(v) dv`, the
/// synthetic one `160000 - int_t^1 -k r(v)^2 y'(v) dv - k (10 / 3) (32^2 + 32 b + b^2)`,
/// `k = 6277 / 2000`, `b = 214 / 7`. The strip left on the plate's top, 3.0e-6 and 4.5e-6 high,
/// holds 3.8e-7 and 2.7e-5.
///
/// The letter S drafted 10 degrees (row `PF8846`): the recorded 27.26748168 is the pin's, whose
/// walls lose their lean at the outline's four corners with a line (docs/12
/// `drafted-curve-loses-its-lean-at-a-corner`). The truth is the integral over the height of the
/// outline's exact offset sections, each closing corner cut where the two moved curves cross and
/// the one gap run on to its tangents' meet: 27.26850342. The same sum over walls ruled to their
/// cut top curves gives 27.26748170.
///
/// The basin's 1 mm rim rounded 4 (row `PF9311`, Brett D134) keeps the rim, where the case's figure rolls past
/// it (docs/12 `keep-edges-narrowing-plate-rolls-past`): the ball of 4 is tangent
/// to the front wall and passes through the rim's front edge `y = 0`, `z = 30`, its centre at `(-0.792591582, 26.079311466)`,
/// and what lies over its section between the end walls, `30 + z` long at `z`, is 16.939741210 of the
/// 144533.333333333.
///
/// The five pockets and holes filled by a boss (row `PF11372`): the cases state a closed form and
/// no tolerance. Worked out again, the block with the pocket full and the boss over it; what the
/// lean of a wall adds or takes is under 2e-8 of the whole.
///
/// A turned wall with a groove beside its flat end, moved in by 0.2 and 0.5 (row `PF5834`, Brett
/// D84): the wall no longer reaches the end, and goes on as its own curve, where the cases' figures
/// run it straight on along its tangent (docs/12
/// `offset-face-continued-ruled-past-unmoved-neighbour`). By cones between 800000 points of the
/// moved cubic, carried on to both flat ends.
const RESULT_TRUTHS: &[ResultTruth] = &[
    // t_fillets `TRUTHS`, with its derivation
    ResultTruth {
        case: "fillets/38749-chamfer-round-a-slanted-hole-rim",
        volume: 19_549.155_706_6,
        rel: 1e-8,
        row: "PF12090",
    },
    // t_fillets `TRUTHS`, with its derivation
    ResultTruth {
        case: "fillets/12342-round-wall-and-ledge-edges-r5-refused",
        volume: 9_259.397581,
        rel: 1e-8,
        row: "PF7336",
    },
    ResultTruth {
        case: "booleans/831-tapered-extrude-text-glyph",
        volume: 27.268_503_42,
        rel: 1e-8,
        row: "PF8846",
    },
    ResultTruth {
        case: "fillets/1080-fillet-sloped-basin-1-mm-rim-r4",
        volume: 144_516.393_592_123,
        rel: 1e-10,
        row: "PF9311",
    },
    ResultTruth {
        case: "fillets/36165-chamfer-an-upright-edge-beside-a-cylinder-seam",
        volume: 8_882.951_895_107,
        rel: 1e-8,
        row: "PF5783",
    },
    ResultTruth {
        case: "fillets/11991-chamfer-cylinder-edge-ending-on-a-round-tangent-line",
        volume: 11_931.109_252_931,
        rel: 1e-8,
        row: "PF5783",
    },
    ResultTruth {
        case: "fillets/cov-fillet-section-chamfer-pipe-on-plate-2",
        volume: 40_264.329_916_673,
        rel: 1e-8,
        row: "PF5783",
    },
    ResultTruth {
        case: "fillets/851-chamfer-knife-edge-tip-5",
        volume: 9_581.529_590_18,
        rel: 1e-8,
        row: "PF5783",
    },
    ResultTruth {
        case: "fillets/851-chamfer-knife-edge-tip-2-box-less-cylinder",
        volume: 9_590.759_754_487_54,
        rel: 1e-8,
        row: "PF5783",
    },
    ResultTruth {
        case: "fillets/851-chamfer-knife-edge-tip-2-sketched",
        volume: 9_590.759_754_487_54,
        rel: 1e-8,
        row: "PF5783",
    },
    ResultTruth {
        case: "fillets/32020-chamfer-ball-pocket-ends-meet-at-side-x-plus",
        volume: 10_388.132_431_497,
        rel: 1e-8,
        row: "PF5783",
    },
    ResultTruth {
        case: "fillets/32020-chamfer-ball-pocket-ends-meet-beside-seam",
        volume: 10_388.132_431_497,
        rel: 1e-8,
        row: "PF5783",
    },
    ResultTruth {
        case: "fillets/32020-chamfer-ball-pocket-ends-meet-at-side-y-plus",
        volume: 10_422.752_332_572,
        rel: 1e-8,
        row: "PF5783",
    },
    ResultTruth {
        case: "fillets/32020-chamfer-ball-pocket-ends-meet-at-side-y-minus",
        volume: 68_733.535_027_141,
        rel: 1e-8,
        row: "PF5783",
    },
    ResultTruth {
        case: "fillets/chamfer-slot-back-wall-across-a-rounded-groove-0-4",
        volume: 7_931.837_121_417,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/chamfer-slot-back-wall-across-a-rounded-groove-0-2-fits",
        volume: 7_931.918_989_859,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/18823-chain-and-wall-window-s1p65-top5p1-d0p4-bands-apart",
        volume: 4_961.623_517_436,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/18823-chain-and-wall-window-s1p65-top5p15-d0p4-bands-apart",
        volume: 4_961.623_517_436,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/18823-chain-and-wall-window-s1p65-top5p2-d0p3881-bands-apart",
        volume: 4_961.640_372_235,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/18823-chain-and-wall-window-s1p75-top5p05-d0p4-bands-apart",
        volume: 4_961.623_517_436,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/18823-chain-and-wall-window-s1p75-top5p15-d0p376-bands-apart",
        volume: 4_961.656_998_741,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/18823-chain-and-wall-window-s1p75-top5p2-d0p3557-bands-apart",
        volume: 4_961.683_732_398,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/18823-chain-and-wall-window-s1p8-top5-d0p4-bands-apart",
        volume: 4_961.623_517_436,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/18823-chain-and-wall-window-s1p85-top4p95-d0p4-bands-apart",
        volume: 4_961.623_517_436,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/18823-chain-and-wall-window-s1p85-top5p1-d0p3616-bands-apart",
        volume: 4_961.676_112_546,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/18823-chain-and-wall-window-s1p9-top4p95-d0p4-bands-apart",
        volume: 4_961.623_517_436,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/18823-chamfer-slot-wall-edge-running-on-into-a-round",
        volume: 4_961.739_517_436,
        rel: 1e-9,
        row: "PF1992",
    },
    ResultTruth {
        case: "fillets/27668-chamfer-window-past-filled-corners-2-8",
        volume: 7_932.939_866_667,
        rel: 1e-9,
        row: "PF5612",
    },
    ResultTruth {
        case: "fillets/27668-chamfer-tube-window-past-slivers-2-9",
        volume: 135_405.585_249_028,
        rel: 1e-9,
        row: "PF5612",
    },
    ResultTruth {
        case: "fillets/17346-convex-box-top-round-r5-over-r2-corners",
        volume: 15_341.557_264_847,
        rel: 1e-9,
        row: "PF7558",
    },
    ResultTruth {
        case: "fillets/17346-pocket-floor-round-r4-over-r2-corners",
        volume: 14_139.827_006_997,
        rel: 1e-9,
        row: "PF7558",
    },
    ResultTruth {
        case: "fillets/17346-pocket-floor-round-r5-over-r2-corners",
        volume: 14_204.752_302_347,
        rel: 1e-9,
        row: "PF7558",
    },
    ResultTruth {
        case: "booleans/25632-square-spline-flare",
        volume: 1_159.633_599_618_958,
        rel: 1e-9,
        row: "PF7411",
    },
    ResultTruth {
        case: "booleans/25632-synthetic-spline-flare",
        volume: 106_969.547_419_167,
        rel: 1e-9,
        row: "PF7411",
    },
    ResultTruth {
        case: "booleans/36787-fill-a-pocket-15e-6-wider",
        volume: 18_417.542_061_191,
        rel: 1e-7,
        row: "PF11372",
    },
    ResultTruth {
        case: "booleans/36787-fill-a-tapered-pocket",
        volume: 17_498.738_804_988,
        rel: 1e-7,
        row: "PF11372",
    },
    ResultTruth {
        case: "booleans/36787-raise-floor-of-a-leaning-hole",
        volume: 12_265.486_677_646,
        rel: 1e-7,
        row: "PF11372",
    },
    ResultTruth {
        case: "booleans/36787-raise-floor-of-two-holes-leaning-apart",
        volume: 8_281.973_361_909,
        rel: 1e-7,
        row: "PF11372",
    },
    ResultTruth {
        case: "booleans/36787-raise-pocket-floor-between-leaning-walls",
        volume: 8_285.097_335_529,
        rel: 1e-7,
        row: "PF11372",
    },
    ResultTruth {
        case: "shell/45851-offset-grooved-turned-wall-in-0.2mm",
        volume: 8_515.722_417_744,
        rel: 1e-8,
        row: "PF5834",
    },
    ResultTruth {
        case: "shell/45851-offset-grooved-turned-wall-in-0.5mm",
        volume: 8_060.799_812_805,
        rel: 1e-8,
        row: "PF5834",
    },
];

/// The ranges a [`ResultTruth`]'s volume lies outside of, as the cases state them: the ruling
/// replaces the figure in the middle, the range about it is that figure's own error, and the truth is
/// judged in its place (row `PF1992`: the `18823` rows stand their chamfer at the pin's distance across
/// the groove). A range no entry names here must hold its truth.
const REPLACED_RANGES: &[(&str, [f64; 2])] = &[
    (
        "fillets/18823-chain-and-wall-window-s1p65-top5p1-d0p4-bands-apart",
        [4_961.449_9, 4_961.455_9],
    ),
    (
        "fillets/18823-chain-and-wall-window-s1p65-top5p15-d0p4-bands-apart",
        [4_961.449_9, 4_961.455_9],
    ),
    (
        "fillets/18823-chain-and-wall-window-s1p65-top5p2-d0p3881-bands-apart",
        [4_961.478, 4_961.484],
    ),
    (
        "fillets/18823-chain-and-wall-window-s1p75-top5p05-d0p4-bands-apart",
        [4_961.449_9, 4_961.455_9],
    ),
    (
        "fillets/18823-chain-and-wall-window-s1p75-top5p15-d0p376-bands-apart",
        [4_961.505_7, 4_961.511_7],
    ),
    (
        "fillets/18823-chain-and-wall-window-s1p75-top5p2-d0p3557-bands-apart",
        [4_961.549_9, 4_961.555_9],
    ),
    (
        "fillets/18823-chain-and-wall-window-s1p8-top5-d0p4-bands-apart",
        [4_961.449_9, 4_961.455_9],
    ),
    (
        "fillets/18823-chain-and-wall-window-s1p85-top4p95-d0p4-bands-apart",
        [4_961.449_9, 4_961.455_9],
    ),
    (
        "fillets/18823-chain-and-wall-window-s1p85-top5p1-d0p3616-bands-apart",
        [4_961.537_3, 4_961.543_3],
    ),
    (
        "fillets/18823-chain-and-wall-window-s1p9-top4p95-d0p4-bands-apart",
        [4_961.449_9, 4_961.455_9],
    ),
    (
        "fillets/18823-chamfer-slot-wall-edge-running-on-into-a-round",
        [4_961.565_9, 4_961.571_9],
    ),
];

/// The relative tolerance a [`ResultTruth`] is judged to: the tighter of the case's own
/// (`tolerance.rel`) and the ruling's.
fn tighter(tol: &Json, rel: f64) -> f64 {
    match Tolerance::read(tol) {
        Tolerance::Rel(r) => r.min(rel),
        Tolerance::Abs(_) => rel,
    }
}

/// A result's line against a volume truth: `built truth` (with the ruling's row, if any)
/// within `tol` (`built bounded` where the truth is `coarse`), else `differs truth` and the bucket.
fn truth_line(v: f64, want: f64, tol: &Json, row: Option<&str>, coarse: bool) -> String {
    if within(v, want, tol) {
        let word = if coarse { "bounded" } else { "truth" };
        row.map_or_else(|| format!("built {word}"), |r| format!("built {word} {r}"))
    } else {
        format!("differs truth {}", bucket(rel(v, want)))
    }
}

/// A case's line once no call failed: a result missing, a result failing the check, or a body
/// count the results fall short of decides it before any volume is read; otherwise `judge`
/// reads the results' volumes.
fn graded<T: Copy>(
    results: &[Option<T>],
    check_fail: Option<String>,
    bodies: Option<u64>,
    judge: impl FnOnce(&[T]) -> String,
) -> String {
    if results.is_empty() || results.iter().any(Option::is_none) {
        return "input no result built".to_owned();
    }
    if let Some(c) = check_fail {
        return c;
    }
    if bodies.is_some_and(|n| n != results.len() as u64) {
        return "built unchecked bodies untraced".to_owned();
    }
    let found: Vec<T> = results.iter().flatten().copied().collect();
    judge(&found)
}

/// The PF row allowing case `key` to build volume `v`, where one does.
fn allowed(key: &str, v: f64) -> Option<&'static str> {
    ALLOWED
        .iter()
        .find(|a| a.case == key && same(v, a.volume))
        .map(|a| a.row)
}

/// The rank of a line's landing (higher is further on).
fn rank(text: &str) -> u8 {
    let mut w = text.split(' ');
    let (a, b) = (w.next().unwrap_or(""), w.next().unwrap_or(""));
    // a per-call line starts with its op
    let (a, b) = if matches!(
        a,
        "built" | "differs" | "check-fails" | "refused" | "unsupported" | "failed" | "input"
    ) {
        (a, b)
    } else {
        (b, w.next().unwrap_or(""))
    };
    match (a, b) {
        ("built", "unchecked") => 6,
        ("built", _) => 7,
        ("differs", _) => 5,
        ("check-fails", _) => 4,
        ("refused", "truth") => 7,
        ("refused", _) => 3,
        ("unsupported", _) => 2,
        ("failed", _) => 1,
        _ => 0,
    }
}

/// G-25 P3 (ruled 12-06): rig 1525's rounded box (record `b17`, the shell's operand) has 16
/// pairs of a NURBS corner patch and a plane that share one vertex and no edge, tangent
/// there. The general intersector asked about their whole boxes refused each at the vertex
/// (`SsiRefused` Unresolved); the corner ball is now proved first and its holes taken out of
/// the asks, so every one is decided clean.
#[test]
fn rig_1525_corner_pairs_are_decided_at_their_vertex() {
    let path = crate::pin_cases::kernel_cases()
        .join("shell/1525-shell-box-with-rounds-chamfer-and-fillet.json");
    let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let recs = records(path.parent().unwrap(), &case);
    let doc = Document::default();
    let opened = scx_rig::record::open(&tree(&recs["b17"]).unwrap(), &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|l| panic!("b17 opens: {}", l.why()));
    let body = &opened.body;
    let ends = |f: scx_brep::Face<'_>| -> std::collections::BTreeSet<scx_brep::VertexId> {
        f.uses().flat_map(|u| u.edge().ends()).collect()
    };
    let edges = |f: scx_brep::Face<'_>| -> std::collections::BTreeSet<scx_brep::EdgeId> {
        f.uses().map(|u| u.edge().id()).collect()
    };
    let faces: Vec<_> = body.faces().collect();
    let mut pairs = Vec::new();
    for (i, &a) in faces.iter().enumerate() {
        for &b in faces.iter().skip(i + 1) {
            let corner_only = edges(a).is_disjoint(&edges(b)) && !ends(a).is_disjoint(&ends(b));
            let patch = matches!(a.surface(), scx_surface::Surface::Nurbs(_))
                ^ matches!(b.surface(), scx_surface::Surface::Nurbs(_));
            if corner_only && patch {
                pairs.push((a.id(), b.id()));
            }
        }
    }
    assert_eq!(pairs.len(), 16, "the corner pairs");
    let mut budget = scx_num::budget::Budget::new(1 << 26);
    let (list, undecided) =
        scx_check::faces_cross_pairs(body, &pairs, &mut budget, &Stop::new()).unwrap();
    assert!(list.is_empty(), "{list:?}");
    assert!(undecided.is_empty(), "{undecided:?}");
}

/// PF1483 (G-25 P2): rig 1525's rounded box (record `b17`) has 16 smooth joints between a
/// NURBS round and a cylinder or cone, recorded at the allowance itself (6.4e-4, the
/// record's stated tolerance), so their bands had no margin and four pairs asked whole ran
/// to the budget. The pcurve images are measured against the edges (within 1e-5), the
/// smooth joints' bands cut to the widest share, and every pair is decided.
#[test]
fn rig_1525_smooth_joints_are_banded_on_measured_edges() {
    let path = crate::pin_cases::kernel_cases()
        .join("shell/1525-shell-box-with-rounds-chamfer-and-fillet.json");
    let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let recs = records(path.parent().unwrap(), &case);
    let doc = Document::default();
    let opened = scx_rig::record::open(&tree(&recs["b17"]).unwrap(), &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|l| panic!("b17 opens: {}", l.why()));
    let found =
        scx_check::faces_cross(&opened.body, &mut PlainCx::with_budget(1 << 26).cx(&doc)).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}

/// The call `step` of the case at `case_path` (under the kernel cases), on its recorded
/// operand `rec`, then `faces_cross` on the one body it makes (budget 2^24): its findings, and
/// the causes of its `SsiRefused` undecided pairs.
#[expect(
    clippy::panic,
    reason = "a test helper: a case that does not open or build fails the test"
)]
fn call_then_cross(
    case_path: &str,
    rec: &str,
    step: usize,
) -> (scx_check::Findings, Vec<scx_ssi::SsiError>) {
    let path = crate::pin_cases::kernel_cases().join(case_path);
    let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let recs = records(path.parent().unwrap(), &case);
    let doc = Document::default();
    let opened = scx_rig::record::open(&tree(&recs[rec]).unwrap(), &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|l| panic!("{rec} opens: {}", l.why()));
    let call_ = &case["calls"][step];
    let op = call_["op"].as_str().unwrap();
    let made = call(
        op,
        &call_["params"],
        &[Operand::opened(&opened.body, &opened.index)],
        &doc,
    )
    .unwrap_or_else(|l| panic!("the {op} builds: {}", land_text(&l)));
    let [body] = made.as_slice() else {
        panic!("one body, got {}", made.len());
    };
    let settings = Settings::new().with_budget(1 << 24);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::faces_cross(body, &mut cx).unwrap();
    let refused = found
        .undecided
        .iter()
        .filter_map(|u| match u {
            scx_check::Undecided::SsiRefused { cause, .. } => Some(*cause),
            _ => None,
        })
        .collect();
    (found, refused)
}

/// PF2119: booleans/307's plate (recorded `b77`, seven holes, three pairs touching along a
/// line) as the pin saves it: each touch line twice, between the same two vertices, each copy
/// joining one hole's half to the other's. Opened, each pair is one edge of four fins (the
/// holes' walls tangent along it, ordered by their bends), no vertex moved, and the full check
/// finds no edge held twice; the subtraction of the eighth hole (call 6) is clean too.
#[test]
fn rig_307_touch_line_copies_open_as_edges_of_four_fins() {
    let path = crate::pin_cases::kernel_cases()
        .join("booleans/307-tangent-hole-contacts-ring-against-grid.json");
    let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let recs = records(path.parent().unwrap(), &case);
    let doc = Document::default();
    let open = |rec: &str| {
        scx_rig::record::open(&tree(&recs[rec]).unwrap(), &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|l| panic!("{rec} opens: {}", l.why()))
    };
    let plate = open("b77");
    let fours = plate.body.edges().filter(|e| e.fins().len() == 4).count();
    assert_eq!(fours, 3, "one edge of four fins at each touch");
    assert_eq!(
        (plate.body.edges().count(), plate.body.vertices().count()),
        (48, 28),
        "the record's 51 edges less the three copies, its 28 vertices"
    );
    let joined = plate
        .report
        .warnings
        .iter()
        .filter(|w| w.kind == scx_brep::op::WarningKind::Coincident)
        .count();
    assert_eq!(joined, 3, "a warning on each kept edge");
    assert!(matches!(
        checked(&plate.body, &doc),
        Verdict::Clean | Verdict::Warned { .. }
    ));
    let hole = open("b76");
    let made = call(
        "boolean",
        &case["calls"][6]["params"],
        &[
            Operand::opened(&plate.body, &plate.index),
            Operand::opened(&hole.body, &hole.index),
        ],
        &doc,
    )
    .unwrap_or_else(|l| panic!("the subtraction builds: {}", land_text(&l)));
    let [body] = made.as_slice() else {
        panic!("one body, got {}", made.len());
    };
    assert_eq!(body.edges().filter(|e| e.fins().len() == 4).count(), 4);
    let v = checked(body, &doc);
    assert!(
        matches!(v, Verdict::Clean | Verdict::Warned { .. }),
        "{v:?}"
    );
}

/// PF3419: rig 3437 joins a whole ring (major radius 200, the 30 profile circle revolved
/// about y) to a 300 extrusion of the same circle, whose start rim is the ring's seam
/// meridian. The sections run along the seam within the coincidence before they leave it, and
/// stage 2 reads each run as one touch, leaving a piece open beside the seam. A seam bounds
/// no material (the pin's `runs_along_seam`), so the piece ends where it leaves the seam, a
/// point of its own there (`edge_end`); it was refused as thinner than the resolution. The
/// closed form is 4127166.2170418; the pin refuses the join (`Status(1001)`, its own
/// known-failing case, docs/12 `ring-joined-on-its-seam-refused`).
#[test]
fn rig_3437_ring_joined_on_its_seam_builds_the_closed_form() {
    let path = crate::pin_cases::kernel_cases()
        .join("booleans/3437-revolved-ring-and-extruded-profile.json");
    let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let doc = Document::default();
    let made = |i: usize, ins: &[Operand<'_>]| {
        let mut got = call(
            case["calls"][i]["op"].as_str().unwrap(),
            &case["calls"][i]["params"],
            ins,
            &doc,
        )
        .unwrap_or_else(|l| panic!("call {i} builds: {}", land_text(&l)));
        assert_eq!(got.len(), 1, "call {i}: one body");
        got.remove(0)
    };
    let (ring, bar) = (made(0, &[]), made(1, &[]));
    let joined = made(2, &[Operand::built(&bar), Operand::built(&ring)]);
    assert_eq!(
        joined.faces().count(),
        3,
        "the ring, the bar's wall and its far cap"
    );
    assert_eq!(joined.regions().filter(|r| r.is_solid()).count(), 1);
    let v = scx_volume(&joined).unwrap();
    assert!((v - 4_127_166.217_041_8).abs() <= 1e-7 * v, "{v}");
    let verdict = checked(&joined, &doc);
    assert!(matches!(verdict, Verdict::Clean), "{verdict:?}");
}

/// A ruled strip off a cylinder's top rim continuing the top face (the flat ring r 10..15 at
/// z = 10), cut open along one line, stitched back to itself: one plane face bounded by its
/// two circles, area pi (225 - 100), clean under the full check (the pin keeps the cut as a
/// slit its one face uses twice, docs/12 `stitch-own-cut-left-as-slit`).
#[test]
fn rig_flat_ring_sewn_along_its_cut_is_one_face_with_no_slit() {
    let path = crate::pin_cases::kernel_cases()
        .join("surfaces/cov-ruled-cylinder-rim-tangent-to-the-top-is-a-flat-ring.json");
    let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let doc = Document::default();
    let recs = records(path.parent().unwrap(), &case);
    let strip = tree(&recs["b2"])
        .and_then(|t| crate::proofs::open_record(&t, &doc))
        .unwrap();
    let step = &case["calls"][1];
    assert_eq!(step["op"], "stitch");
    let mut got = call(
        "stitch",
        &step["params"],
        &[Operand::opened(&strip.body, &strip.index)],
        &doc,
    )
    .unwrap_or_else(|l| panic!("the stitch builds: {}", land_text(&l)));
    assert_eq!(got.len(), 1);
    let ring = got.remove(0);
    let faces: Vec<_> = ring.faces().collect();
    assert_eq!(faces.len(), 1);
    assert_eq!(faces[0].loops().count(), 2, "the outer circle and the hole");
    assert_eq!(ring.edges().count(), 2, "two circles, no cut");
    let area = super::t_booleans::scx_area(&ring).unwrap();
    let want = core::f64::consts::PI * (225.0 - 100.0);
    assert!((area - want).abs() <= 1e-9 * want, "{area} vs {want}");
    let verdict = checked(&ring, &doc);
    assert!(matches!(verdict, Verdict::Clean), "{verdict:?}");
}

/// PF1501: the rounded corner of 07-fillets/021 (r5, r3, r2 in turn on recorded `b12`) is
/// checked whole. Its blend faces are procedural; the general intersector, which refused
/// every one, is now asked about a blend face as its exact net, except on pairs that share
/// an edge they part from slowly with no proved bands along it (PF1579: the strips and bands
/// read the net too; decided up front from the pair). Five pairs were refused, three after
/// PF1501; the two left are blend pairs beside such a joint, refused as procedural.
/// PF1541 (check20): a crease whose pcurve runs through a face's box is banded by a tube
/// now, so one of the two has its bands proved and is asked as nets: still refused, by the
/// intersector (`Unresolved`), the other still as procedural.
/// PF2404: a smooth joint whose pcurve slants across a box side past the allowance is tubed
/// where a face is procedural, so the other pair is banded and asked as nets too: refused by
/// the intersector (`Unresolved`) as well, at the same corner (57, 35, 20).
/// PF2643: both pairs (faces 6 and 7 against face 10) are decided at that corner by the
/// corner pole read (`scx-check` `cross::corner`, a pole face read past its band on its own
/// chart; with main's `corner.rs` both are refused again), so neither is refused. The body
/// is Solid with no findings. As a sanity check, not a proof: a mesh scan of all 55 face
/// pairs at chords 0.02 and 0.005 mm finds no crossing.
#[test]
fn rig_021_blend_faces_are_asked_as_their_nets() {
    let (found, refused) = call_then_cross(
        "ladder/07-fillets/021-corner-three-sequential-r5-r3-r2-partial-chain.json",
        "b12",
        3,
    );
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert_eq!(
        refused.len(),
        found.undecided.len(),
        "{:?}",
        found.undecided
    );
    assert_eq!(refused.len(), 0, "{refused:?}");
}

/// PF1579: 1207's r0.5 round of the bar's top edge after the boss arc round (recorded `b17`,
/// copied to the call's `b20`).
/// Two pairs beside a smooth joint of a blend face, the two rounds' faces against each other
/// and the second round against the boss wall, are banded on the blend's exact net and asked
/// as nets: decided, no crossing. Six pairs were refused before PF1579. The four it left
/// share a smooth joint whose pcurve on the other face (the bar top plane, the NURBS bar
/// face) is not a side of its box; PF1603 bands them along the pcurve (a tube of boxes), so
/// they are asked as nets too: three are decided, and the NURBS bar face against the first
/// round is refused `Unresolved` by the intersector near the edge's end.
/// PF1212: the round's two links meet through the join (one net face, F9, where the roll-on
/// piece was a face of its own), so F9 meets the straight round's cylinder (F10) on an exact
/// quarter circle given as a rational arc. Its pcurve on the cylinder is the chart of that
/// arc, whose enclosure over the whole quarter turn is unbounded, so the cylinder's uv box
/// runs past the edge's ends; the band there is cut to the pieces' reach (PF1629) and the
/// pair is decided, not refused as procedural.
/// The two refused pairs left were the bar top plane (F1) and the NURBS bar face (F2) against
/// F9, `Unresolved` near the corner where the straight bar edge comes in: the tube's end run
/// there drops and was asked whole (the corner class). PF1653: the corner ball at a vertex
/// the pair shares an edge through, read on the blend's net and reaching past the dropped
/// run, takes the run out of the asks: both are decided, and nothing is left undecided.
#[test]
fn rig_1207_r0_5_blend_pairs_banded_on_their_nets() {
    let (found, refused) = call_then_cross(
        "fillets/1207-fillet-bar-top-edge-after-boss-arc-round-r0-5.json",
        "b17",
        3,
    );
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(refused.is_empty(), "{:?}", found.undecided);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}

/// PF2438: 1207's bar top edge and boss arc rounded together (recorded `b12`, call 3). A
/// vertex blend (F10) ends at a corner where its rim on the boss wall (F5) meets its rim on
/// the boss's fillet (F8), the fillet tangent to the wall there: the blend's slope across its
/// wall rim falls to nothing at the corner. The rim contact's test now counts only the first
/// rows' coefficients against the rest's sign (a slope of that sign only lifts the field), so
/// it decides the corner squares on both rims: F5/F10 and F8/F10 are answered on the blend's
/// rims. Three pairs were refused `Unresolved`; the one left was F7/F10 (row PF2457).
/// PF2503/PF2515: F7/F10 share a smooth joint (edge 21) from F10's pole corner (VertexId 10)
/// to VertexId 12. Its band, failing at its ends, is taken with the ends dropped, and the
/// corner balls decide the dropped runs: F10 is read at its pole by its factor, and the
/// shared edge's band is bounded with the lesser of the two faces' slopes. Clean by truth
/// (both kernels join within the G1 target) and by the pin's check: nothing is refused.
#[test]
fn rig_1207_together_corner_rims_are_decided() {
    let (found, refused) = call_then_cross(
        "fillets/1207-fillet-bar-top-edge-and-boss-arc-together.json",
        "b12",
        3,
    );
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(refused.is_empty(), "{:?}", found.undecided);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}

/// PF2541: 26766's shell of a disc with a slanted flat wall (call 2 on record `b22`; calls 0
/// and 1 copy and tag it unchanged). The cavity's R5 round (F5) and its flat (F3) share edge
/// E10, recorded at the allowance itself and not banded, so the corner ball at the round's end
/// V2 read the band as the recorded tolerance and failed (f3 x f5 `FacesCross` `AtAllowance`).
/// Its trims are now measured whether the band is proved or not (1.29e-5 and 3.77e-5), and the
/// ball reads each face's own trim and slope: V2's band bound is 4.05e-5 against the allowance
/// 6.53e-5, and the pair is decided. The ball at E10's other end (97.49, 22.26, 46.53) is
/// still not proved (both slopes about 1.35 there: 6.97e-5) and is not needed.
#[test]
fn rig_26766_shell_corner_ball_reads_measured_trims() {
    let (found, refused) = call_then_cross(
        "shell/26766-shell-disc-with-slanted-flat-half-mm-wall.json",
        "b22",
        2,
    );
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(refused.is_empty(), "{:?}", found.undecided);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}

/// Row PF3905 (the `NodeRunSampled` site's twin), then PF4452: the cabin block shelled 5 mm
/// (call 2), whose two rear rounds' offsets meet the R217 cylinder's at a weak saddle. Opened
/// as recorded, the rounds keep their canal and offset to the moved canal (the pin's exact
/// offset, PF4452): the section passes through the junction's node, Prove builds the shell
/// and neither mode leaves a vertex on a sampled node run. Opened without their leaders, the
/// rounds are plain nets offset by a fit, as before PF4452: the vertices at the junction end
/// node runs that certify only far past the ratio limit (reach about 3.2e-2 against 1e-2).
/// Under Prove the shell is refused; under Defer each such vertex is built and takes the
/// measured gap of its edges' ends as its accuracy, the bound stated as `NodeRunSampled`,
/// well within the limit.
#[test]
fn rig_26766_cabin_node_run_vertices_take_their_end_gap_under_defer_only() {
    use scx_brep::op::Proofs;
    use scx_num::Owed;
    /// The record with every exact round's leader taken away: its net opens plain.
    fn leaderless(j: &mut Json) {
        match j {
            Json::Object(m) => {
                if m.contains_key("leader") && m.contains_key("leader_map") {
                    m.insert("leader".to_string(), Json::Null);
                }
                m.values_mut().for_each(leaderless);
            }
            Json::Array(v) => v.iter_mut().for_each(leaderless),
            _ => {}
        }
    }
    let path = crate::pin_cases::kernel_cases()
        .join("shell/26766-shell-cabin-block-with-two-rear-rounds-5-mm-wall.json");
    let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let recs = records(path.parent().unwrap(), &case);
    let doc = Document::default();
    // calls 0 and 1 copy and tag the recorded block; the shell takes it as is
    let block = case["calls"][0]["inputs"][0].as_str().unwrap();
    let shell = &case["calls"][2];
    let params = tree(&shell["params"]).unwrap();
    for canal in [true, false] {
        let mut rec = recs[block].clone();
        if !canal {
            leaderless(&mut rec);
        }
        let opened = scx_rig::record::open(&tree(&rec).unwrap(), &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|l| panic!("{block} opens: {}", l.why()));
        let run = |proofs| {
            let settings = Settings::new().with_budget(BUDGET).with_proofs(proofs);
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let ins = [Operand::opened(&opened.body, &opened.index)];
            guarded(|| scx_rig::ops::run_all("shell", &params, &ins, &mut cx).map(|r| r.bodies))
        };
        let stated = |proofs| -> Vec<f64> {
            let made = run(proofs)
                .unwrap_or_else(|l| panic!("canal {canal} {proofs:?} builds: {}", land_text(&l)));
            let [body] = made.as_slice() else {
                panic!("one body, got {}", made.len());
            };
            body.vertices()
                .filter_map(|v| v.accuracy())
                .filter(|r| r.basis.deferred() == Some(Owed::NodeRunSampled))
                .map(|r| r.acc.length().mm())
                .collect()
        };
        if canal {
            for proofs in [Proofs::Prove, Proofs::Defer] {
                let at = stated(proofs);
                assert!(at.is_empty(), "{proofs:?}: {at:?}");
            }
        } else {
            assert!(run(Proofs::Prove).is_err(), "Prove refuses the node runs");
            let at = stated(Proofs::Defer);
            assert_eq!(at.len(), 2, "{at:?}");
            assert!(at.iter().all(|&a| 0.0 < a && a < 1e-3), "{at:?}");
        }
    }
}

/// PF4452: the cabin block's rear rounds open with their canal (the pin record's exact round
/// with its leader, proved on the net), so the shell offsets them to the moved canal, exactly,
/// as the pin's `create_offset_surface` does, rather than a fitted net 4.75e-6 off the exact
/// offset. That fit moved the section where it grazes the R217 cylinder by about 5e-3 off the
/// junction node (PF3905 slice 4); on the moved canal the section passes through it, and every
/// wall builds under Sample at the pin's volume (the pin's own, measured on its probe: 3 mm
/// 14,816,635.976 mm^3, 5 mm 24,621,617.541, 8 mm 39,220,340.776).
#[test]
fn rig_26766_cabin_rounds_offset_to_their_moved_canal_and_build_under_sample() {
    use scx_brep::op::Proofs;
    let pin = [
        (3, 14_816_635.976_298_459),
        (5, 24_621_617.540_703_505),
        (8, 39_220_340.776_296_064),
    ];
    for (wall, want) in pin {
        let path = crate::pin_cases::kernel_cases().join(format!(
            "shell/26766-shell-cabin-block-with-two-rear-rounds-{wall}-mm-wall.json"
        ));
        let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        let recs = records(path.parent().unwrap(), &case);
        let doc = Document::default();
        let block = case["calls"][0]["inputs"][0].as_str().unwrap();
        let opened =
            scx_rig::record::open(&tree(&recs[block]).unwrap(), &mut PlainCx::new().cx(&doc))
                .unwrap_or_else(|l| panic!("{block} opens: {}", l.why()));
        // the two rounds carry their proved canal
        let canals = opened
            .body
            .faces()
            .filter(
                |f| matches!(f.surface(), scx_surface::Surface::Nurbs(n) if n.canal().is_some()),
            )
            .count();
        assert_eq!(canals, 2, "{wall} mm");
        let params = tree(&case["calls"][2]["params"]).unwrap();
        let settings = Settings::new()
            .with_budget(BUDGET)
            .with_proofs(Proofs::Sample);
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ins = [Operand::opened(&opened.body, &opened.index)];
        let made =
            guarded(|| scx_rig::ops::run_all("shell", &params, &ins, &mut cx).map(|r| r.bodies))
                .unwrap_or_else(|l| panic!("{wall} mm builds under Sample: {}", land_text(&l)));
        let [body] = made.as_slice() else {
            panic!("{wall} mm: one body, got {}", made.len());
        };
        let got = scx_volume(body).unwrap();
        assert!(
            rel(got, want) < 1e-6,
            "{wall} mm: {got} against the pin's {want}"
        );
    }
}

/// SD47: 1207's round of the bar's top edge after the boss arc round (recorded `b17`). Its
/// band and corner cuts leave 2,348 asks of the boss cylinder (F0) against the round (F9),
/// most over parts of the faces far apart; each ask paid the intersector's setup, and the
/// setup extracted the hulls of the round's whole net (12.5 s for the pair). The asks whose
/// boxes lie apart past the reach are no longer made (422 are), and the intersector reads
/// the net's hulls over each ask's boxes alone: the pair is decided as before, for less
/// work. Left: F2 (the NURBS bar face) against F9, refused `Unresolved` by the intersector.
/// F9 against the straight round's cylinder (F10), a slow joint with no bands, was refused as
/// procedural; since PF2208 their plain Join shares the cylinder's exact section (a circle)
/// rather than the round's fit, and the pair is decided.
#[test]
fn rig_1207_after_boss_round_asks_apart_are_not_made() {
    let (found, refused) = call_then_cross(
        "fillets/1207-fillet-bar-top-edge-after-boss-arc-round.json",
        "b17",
        3,
    );
    assert!(found.list.is_empty(), "{:?}", found.list);
    // Main (33d70a174) spent 191,728 units with every ask made; each ask not made saves one.
    // Re-based 12-08 (coordinator ruling "12-08 CU4-1 rig_1207 asks cap", row PF2307): the
    // corner holes that reach the dropped tube runs decide pair 2/9, which main refused at
    // its first ask (Unresolved); its remaining asks now run, 208,268 units in all, the cap
    // at the same margin over the measured run as before (none).
    assert!(found.spent.work <= 208_268, "{}", found.spent.work);
    assert_eq!(
        refused.len(),
        found.undecided.len(),
        "{:?}",
        found.undecided
    );
    let procedural = refused
        .iter()
        .filter(|c| matches!(c, scx_ssi::SsiError::Procedural { .. }))
        .count();
    let unresolved = refused
        .iter()
        .filter(|c| matches!(c, scx_ssi::SsiError::Unresolved { .. }))
        .count();
    assert_eq!(
        (procedural, unresolved, refused.len()),
        (0, 0, 0),
        "{refused:?}"
    );
}

/// A case's lines, saves and checks ([`run_case`]).
type Ran = (Lines, Saves, Checks);

/// Run `cases` on every core (big stacks, as deep chains need), in case order, checking their
/// results of the cases `check` names. A case taking 20 s or more is named on stderr.
#[allow(clippy::disallowed_types)] // the slow-case line reads the wall clock; no landing depends on it
fn run_all(cases: &[(String, PathBuf)], check: &(dyn Fn(&str) -> bool + Sync)) -> Vec<Ran> {
    let next = AtomicUsize::new(0);
    let done: Mutex<Vec<Option<Ran>>> = Mutex::new((0..cases.len()).map(|_| None).collect());
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get());
    std::thread::scope(|s| {
        for _ in 0..workers {
            std::thread::Builder::new()
                .stack_size(256 << 20)
                .spawn_scoped(s, || {
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some((k, p)) = cases.get(i) else { break };
                        let t = std::time::Instant::now();
                        let got = run_case(k, p, check(k));
                        if t.elapsed().as_secs() >= 20 {
                            eprintln!("rig: slow case {k}: {:.0?}", t.elapsed());
                        }
                        done.lock().unwrap()[i] = Some(got);
                    }
                })
                .unwrap();
        }
    });
    done.into_inner()
        .unwrap()
        .into_iter()
        .map(Option::unwrap)
        .collect()
}

#[test]
fn rig_corpus_progress() {
    let only = std::env::var(ONLY).ok();
    let slow: Vec<&str> = SLOW_LIST
        .lines()
        .filter_map(|l| l.split_whitespace().next())
        .collect();
    let skip_slow = only.is_none() && std::env::var_os(SLOW).is_none();
    let all = case_files();
    let skipped = |k: &str| skip_slow && slow.contains(&k);
    let cases: Vec<(String, PathBuf)> = all
        .iter()
        .filter(|(k, _)| only.as_ref().is_none_or(|o| k.contains(o.as_str())) && !skipped(k))
        .cloned()
        .collect();
    let mut saves = Saves::default();
    let mut checks = Checks::default();
    let mut rows: Vec<(String, String)> = Vec::new();
    let check_slow: Vec<&str> = CHECK_SLOW_LIST
        .lines()
        .filter_map(|l| l.split_whitespace().next())
        .collect();
    let check_all = only.is_some() || std::env::var_os(SLOW).is_some();
    let check = |k: &str| check_all || !check_slow.contains(&k);
    for (lines, s, c) in run_all(&cases, &check) {
        rows.extend(lines);
        saves.absorb(s);
        checks.absorb(c);
    }
    eprintln!(
        "rig: saves {} made bodies ({} bytes; largest {:?}) and {} opened; unsaved {:?}",
        saves.made, saves.bytes, saves.largest, saves.opened, saves.unsaved
    );
    eprintln!(
        "rig: checks {} results ({:.0} s; slowest {:?}): {} clean, {} warned ({} out of budget), {} fail; failing by op {:?}",
        checks.bodies,
        checks.secs,
        checks.slowest,
        checks.clean,
        checks.warned,
        checks.exhausted,
        checks.fails.values().sum::<usize>(),
        checks.fails
    );
    // the case a row belongs to: its key up to the call index
    let case_of = |k: &str| k.split('#').next().unwrap_or(k).to_owned();
    let mut count = String::new();
    let mut by: BTreeMap<String, usize> = BTreeMap::new();
    for (k, t) in &rows {
        let _ = writeln!(count, "{k} {t}");
        if !k.contains('#') {
            let w: Vec<&str> = t.split(' ').take(2).collect();
            *by.entry(w.join(" ")).or_default() += 1;
        }
    }
    eprintln!("rig: {} cases; scx {by:?}", cases.len());
    if only.is_some() {
        eprintln!("{count}");
        return;
    }
    if std::env::var_os(BLESS).is_some() {
        // a skipped slow case keeps its blessed rows, in case order
        let mut ran: BTreeMap<String, Vec<&(String, String)>> = BTreeMap::new();
        for r in &rows {
            ran.entry(case_of(&r.0)).or_default().push(r);
        }
        let mut out = String::new();
        for (k, _) in &all {
            if skipped(k) {
                for l in COUNTS
                    .expected()
                    .lines()
                    .filter(|l| case_of(l.split(' ').next().unwrap_or("")) == *k)
                {
                    let _ = writeln!(out, "{l}");
                }
            } else {
                for (rk, t) in ran.get(k).into_iter().flatten() {
                    let _ = writeln!(out, "{rk} {t}");
                }
            }
        }
        COUNTS.bless(&out, "");
        return;
    }
    let (at, expected) = (COUNTS.at(), COUNTS.expected());
    let blessed: BTreeMap<&str, &str> =
        expected.lines().filter_map(|l| l.split_once(' ')).collect();
    let mut fails = COUNTS.moved_gaps(&count);
    for (k, t) in &rows {
        let Some(was) = blessed.get(k.as_str()) else {
            fails.push(format!("{k}: not in {at:?}, lands `{t}`: bless the file"));
            continue;
        };
        if rank(t) < rank(was) {
            fails.push(format!("{k}: lands worse than {at:?} records: {t}"));
        } else if t.contains(" record=") && !was.contains(" record=") {
            fails.push(format!("{k}: a result no longer saves: {t}"));
        }
    }
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

/// Set in the fresh process `rig_saves_are_stable` starts: print the prints and stop.
const STABLE_CHILD: &str = "SCX_RIG_STABLE_CHILD";

/// The stability test's cases: the first case (by key) that brings in an op no earlier one
/// has, slow-listed cases left out.
fn stable_cases() -> Vec<(String, PathBuf)> {
    let slow: Vec<&str> = SLOW_LIST
        .lines()
        .filter_map(|l| l.split_whitespace().next())
        .collect();
    let mut seen = std::collections::BTreeSet::new();
    let mut out = Vec::new();
    for (k, p) in case_files() {
        if slow.contains(&k.as_str()) {
            continue;
        }
        let case: Json = serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap();
        let ops: Vec<String> = case["calls"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|c| c["op"].as_str().map(str::to_owned))
            .collect();
        let mut new = false;
        for op in ops {
            new |= seen.insert(op);
        }
        if new {
            out.push((k, p));
        }
    }
    out
}

/// One line per stability case: its key, then each made body's record print.
fn stable_prints(cases: &[(String, PathBuf)]) -> Vec<String> {
    cases
        .iter()
        .zip(run_all(cases, &|_| false))
        .map(|((k, _), (_, s, _))| {
            let prints: Vec<String> = s.prints.iter().map(|p| format!("{p:016x}")).collect();
            format!("{k} {}", prints.join(","))
        })
        .collect()
}

#[test]
fn rig_saves_are_stable() {
    let cases = stable_cases();
    if std::env::var_os(STABLE_CHILD).is_some() {
        for l in stable_prints(&cases) {
            println!("stable {l}");
        }
        return;
    }
    let here = stable_prints(&cases);
    assert_eq!(here, stable_prints(&cases), "saved twice in one process");
    let out = std::process::Command::new(std::env::current_exe().unwrap())
        .args(["--exact", "t_rig::rig_saves_are_stable", "--nocapture"])
        .env(STABLE_CHILD, "1")
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let there: Vec<String> = String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .filter_map(|l| l.strip_prefix("stable ").map(str::to_owned))
        .collect();
    assert_eq!(here, there, "saved in a fresh process");
    let bodies: usize = here
        .iter()
        .filter_map(|l| l.split_once(' '))
        .map(|(_, p)| p.split(',').filter(|x| !x.is_empty()).count())
        .sum();
    eprintln!(
        "rig: {} cases, {bodies} bodies saved the same three times",
        cases.len()
    );
}

/// A 31237 tilted-thread offset case (row PF3907, the pin's #31238 tests): its one call built,
/// written as a record and read back, the body read again Full clean, with its volume.
#[expect(
    clippy::panic,
    reason = "a test helper: a case that does not open or build fails the test"
)]
fn thread_offset_reopened(case_path: &str) -> (Brep, f64) {
    let path = crate::pin_cases::kernel_cases().join(case_path);
    let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let recs = records(path.parent().unwrap(), &case);
    let doc = Document::default();
    let opened = scx_rig::record::open(&tree(&recs["b1"]).unwrap(), &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|l| panic!("b1 opens: {}", l.why()));
    let call_ = &case["calls"][0];
    let made = call(
        "offset_faces",
        &call_["params"],
        &[Operand::opened(&opened.body, &opened.index)],
        &doc,
    )
    .unwrap_or_else(|l| panic!("the offset builds: {}", land_text(&l)));
    let [body] = made.as_slice() else {
        panic!("one body, got {}", made.len());
    };
    let bytes = saved(body, &doc).unwrap_or_else(|w| panic!("the result saves: {w}"));
    let back = scx_record::decode(&bytes, &doc, scx_record::Limits::DEFAULT).unwrap();
    assert_eq!(checked(&back, &doc), Verdict::Clean);
    let v = scx_volume(&back).unwrap();
    (back, v)
}

/// The pin's `assert_thread_offset_lands_and_planes`: the crest (10) and root (8.6468) lands
/// moved by `offset`, as cylinders about the thread's axis, and the shoulder (z = 155) and the
/// cap (`cap`) planes square to it, each within 1e-5.
fn assert_lands_and_planes(body: &Brep, offset: f64, cap: f64) {
    use scx_surface::Surface;
    for radius in [10.0, 8.646_835_306_586_814] {
        let want = radius + offset;
        assert!(
            body.faces().any(|f| matches!(f.surface(),
                Surface::Cylinder(c) if (c.radius().mm() - want).abs() < 1e-5)),
            "no land of radius {want} at offset {offset}"
        );
    }
    for height in [155.0, cap] {
        assert!(
            body.faces()
                .any(|f| matches!(f.surface(), Surface::Plane(p) if {
                    let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
                    (o.z - height).abs() < 1e-5 && n.x.abs() < 1e-5 && n.y.abs() < 1e-5
                })),
            "no plane at z = {height}"
        );
    }
}

/// The pin's volumes for the cases (solidcore at the pin, `Body::volume(1e-10)`), each read
/// from the pin's own run of the case.
const THREAD_PIN_VOLUMES: [(&str, f64); 5] = [
    ("rounded-thread-fixed-cap-inward", 109_774.562_994_505_95),
    ("rounded-thread-fixed-cap-outward", 110_115.234_398_326_46),
    ("rounded-thread-moved-cap", 109_724.500_763_450_53),
    ("thread-fixed-cap", 109_783.419_388_000_68),
    ("thread-unrounded-moved-cap", 109_733.357_157_475_11),
];

fn thread_offset(name: &str) -> Brep {
    let (body, v) = thread_offset_reopened(&format!("shell/31237-offset-tilted-{name}.json"));
    let pin = THREAD_PIN_VOLUMES
        .iter()
        .find(|(n, _)| *n == name)
        .map(|(_, v)| *v)
        .unwrap();
    eprintln!(
        "31237 {name}: scx volume {v}, pin {pin}, rel {:e}",
        (v - pin) / pin
    );
    assert!(
        ((v - pin) / pin).abs() < 1e-6,
        "{name}: {v} against the pin's {pin}"
    );
    body
}

/// Moving the cap and flanks keeps the round at the cap, on its torus (centre z = 168 on the
/// axis, major 8, minor 1.8) to 1e-5 at every point read, through the record.
#[test]
fn tilted_thread_offset_keeps_the_round_with_a_moved_cap() {
    let body = thread_offset("rounded-thread-moved-cap");
    assert_lands_and_planes(&body, -0.2, 169.8);
    let on_torus = |f: scx_brep::Face<'_>| {
        let Some(b) = f.uv_box() else { return false };
        (0..=8).all(|i| {
            (0..=8).all(|j| {
                let uv = scx_num::vector2d::Point2::new(
                    b.min().x + (b.max().x - b.min().x) * f64::from(i) / 8.0,
                    b.min().y + (b.max().y - b.min().y) * f64::from(j) / 8.0,
                );
                let p = f.surface().point(uv);
                let r = scx_num::fmath::hypot(p.x, p.y);
                (scx_num::fmath::hypot(r - 8.0, p.z - 168.0) - 1.8).abs() < 1e-5
            })
        })
    };
    assert!(
        body.faces().any(on_torus),
        "the round at the moved cap is gone"
    );
}

#[test]
fn tilted_thread_offset_keeps_the_unrounded_cap_stationary_when_unselected() {
    assert_lands_and_planes(&thread_offset("thread-fixed-cap"), -0.2, 170.0);
}

#[test]
fn tilted_thread_offset_moves_the_selected_unrounded_cap() {
    assert_lands_and_planes(&thread_offset("thread-unrounded-moved-cap"), -0.2, 169.8);
}

/// Row PF3906 (the pin's #29718, SolidCraft #29686; its
/// `a_blind_bore_breaking_out_of_a_periodic_spline_shells_in_either_chart`): the two
/// pre-shell operands, a 25 mm extrusion of a cyclic spline with a blind bore of radius 1.9
/// at `(28.1, 0)` down to `z = 12.5`, its seam at `(30, 0)` on the bore (`b7`) or at `(0, 18)`
/// away from it (`b17`), shelled closed 0.4 and 1.6 mm inward. The volumes are the cases'
/// sections (Green's integral along the cubic spans and circle arcs, the cases' `method`);
/// the budget is one input tolerance (2e-5) times the area of the two nominal bore walls.
/// Volume alone does not prove the bore's wall or floor survived, so the samples read both,
/// and the opening at the old chart cut above the floor only.
#[test]
fn a_blind_bore_breaking_out_of_a_periodic_spline_shells_in_either_chart() {
    use scx_bodyq::PointClass;
    use scx_num::vector3d::Point3;
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    enum Class {
        Inside,
        On,
        Outside,
    }
    let class = |c: PointClass, b: &Brep| match c {
        PointClass::On(_) => Class::On,
        PointClass::In(r) if b.region(r).is_some_and(|r| r.is_solid()) => Class::Inside,
        PointClass::In(_) => Class::Outside,
        _ => panic!("{c:?}"),
    };
    for (place, id) in [("at", "b7"), ("off", "b17")] {
        let path = crate::pin_cases::kernel_cases()
            .join(format!("shell/29686-shell-bore-{place}-spline-seam.json"));
        let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        let recs = records(path.parent().unwrap(), &case);
        for (t, want) in [(0.4, 3072.997354), (1.6, 11501.435214)] {
            let doc = Document::default();
            let opened =
                scx_rig::record::open(&tree(&recs[id]).unwrap(), &mut PlainCx::new().cx(&doc))
                    .unwrap_or_else(|l| panic!("{id} opens: {}", l.why()));
            let before = &opened.body;
            let outer: Vec<_> = before
                .faces()
                .filter(|f| scx_brep::seam::closed_spline(f.surface()).is_some())
                .map(|f| f.surface().clone())
                .collect();
            assert_eq!(outer.len(), 1, "{place}: one spline wall");
            let made = scx_offset::shell(
                before,
                &[],
                scx_num::units::Length::from_mm(-t),
                scx_offset::Join::Extend,
                &mut PlainCx::with_budget(BUDGET).cx(&doc),
            )
            .unwrap_or_else(|e| panic!("{place}, t={t}: {e}"))
            .body;
            let mut cx = PlainCx::new();
            let verdict = scx_rig::check::verdict(&made, &mut cx.cx(&doc)).unwrap();
            assert!(
                matches!(verdict, Verdict::Clean),
                "{place}, t={t}: {verdict:?}"
            );
            let solid_shells = made.shells().filter(|s| s.region().is_solid()).count();
            assert_eq!(solid_shells, 2, "{place}, t={t}: the skin and the cavity");
            assert!(
                made.faces().any(|f| *f.surface() == outer[0]),
                "{place}, t={t}: the outer chart changed"
            );
            let vol = scx_volume(&made).unwrap();
            let budget = 2e-5 * 12.5 * core::f64::consts::TAU * (1.9 + 1.9 + t);
            assert!(
                (vol - want).abs() <= budget,
                "{place}, t={t}: {vol} vs {want}"
            );
            let samples = [
                ([28.1, 0., 12.6], Class::Outside),
                ([28.1, 0., 12.5], Class::On),
                ([28.1, 0., 12.5 - t / 2.], Class::Inside),
                ([28.1, 0., 12.5 - t], Class::On),
                ([28.1, 0., 12.5 - t - 0.2], Class::Outside),
                ([28.1 - 1.9, 0., 18.], Class::On),
                ([28.1 - 1.9 - t / 2., 0., 18.], Class::Inside),
                ([28.1 - 1.9 - t, 0., 18.], Class::On),
                ([28.1 - 1.9 - t - 0.2, 0., 18.], Class::Outside),
                // At the old chart cut the opening is above the floor only.
                ([30., 0., 18.], Class::On),
                ([30. - t / 2., 0., 18.], Class::Outside),
                ([30. - t / 2., 0., 6.], Class::Inside),
            ];
            for (p, want) in samples {
                let got = scx_bodyq::classify_point(
                    &made,
                    Point3::new(p[0], p[1], p[2]),
                    &mut scx_num::budget::Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert_eq!(class(got, &made), want, "{place}, t={t}: {p:?}");
            }
        }
    }
}

#[test]
fn tilted_thread_offset_keeps_the_rounded_cap_stationary_when_unselected() {
    assert_lands_and_planes(
        &thread_offset("rounded-thread-fixed-cap-inward"),
        -0.2,
        170.0,
    );
}

#[test]
fn tilted_thread_offset_expands_both_lands_with_a_fixed_cap() {
    assert_lands_and_planes(
        &thread_offset("rounded-thread-fixed-cap-outward"),
        0.05,
        170.0,
    );
}

/// Row PF6438: a sheet lofted between two splines, its two faces meeting in a seam bent by up
/// to 0.048 degrees, thickened 250. Sample (as Defer) refused the layer, where Prove and the
/// pin build it: the faces' offsets are fitted on bases run on ruled past each side, and the
/// fit did not see their second partials step at the old ends. It builds under each mode
/// with the case's faces, edges and vertices, no check fails on it, and its volume is the
/// case's analytic one (Steiner's formula with the wedge at the seam).
#[test]
fn a_bent_seam_sheet_thickens_under_every_mode() {
    use scx_brep::op::Proofs;
    let path = crate::pin_cases::kernel_cases()
        .join("shell/15513-thicken-two-span-loft-sheet-bent-seam-250.json");
    let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let recs = records(path.parent().unwrap(), &case);
    let doc = Document::default();
    let opened = scx_rig::record::open(&tree(&recs["b1"]).unwrap(), &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|l| panic!("b1 opens: {}", l.why()));
    let params = tree(&case["calls"][3]["params"]).unwrap();
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = scx_rig::ops::run_all(
            "thicken",
            &params,
            &[Operand::opened(&opened.body, &opened.index)],
            &mut cx,
        )
        .unwrap_or_else(|l| panic!("{proofs:?}: {}", land_text(&l)));
        assert_eq!(made.bodies.len(), 1, "{proofs:?}");
        let b = &made.bodies[0];
        let count = [b.faces().count(), b.edges().count(), b.vertices().count()];
        assert_eq!(count, [10, 20, 12], "{proofs:?}");
        let verdict = scx_rig::check::verdict(b, &mut PlainCx::new().cx(&doc)).unwrap();
        assert!(verdict.passes(), "{proofs:?}: {verdict:?}");
        let (v, want) = (scx_volume(b).unwrap(), 281_958_824_449.069_9);
        assert!((v - want).abs() <= 1e-7 * want, "{proofs:?}: {v} vs {want}");
    }
}

/// A [`ResultTruth`] is read only past the result gates (review 1218zzGO): a result with the
/// ruling's volume that fails the check lands `check-fails`, a missing result `input no result
/// built`, and a result short of the stated body count `built unchecked bodies untraced`; only
/// a found, checked, counted result meets the truth.
#[test]
fn a_result_truth_is_judged_after_the_result_and_check_gates() {
    let t = &RESULT_TRUTHS[0];
    let tol = serde_json::json!({ "rel": t.rel });
    let judge = |found: &[f64]| truth_line(found.iter().sum(), t.volume, &tol, Some(t.row), false);
    let fails = "check-fails #0 blend_dropping FacesCross".to_owned();
    assert_eq!(
        graded(&[Some(t.volume)], Some(fails.clone()), None, judge),
        fails
    );
    assert_eq!(
        graded(&[None::<f64>], None, None, judge),
        "input no result built"
    );
    assert_eq!(
        graded::<f64>(&[], None, None, judge),
        "input no result built"
    );
    assert_eq!(
        graded(&[Some(t.volume)], None, Some(2), judge),
        "built unchecked bodies untraced"
    );
    assert_eq!(
        graded(&[Some(t.volume)], None, Some(1), judge),
        format!("built truth {}", t.row)
    );
    assert_eq!(
        graded(&[Some(t.volume * (1.0 + 5e-7))], None, None, judge),
        "differs truth 1e-6"
    );
}

/// The tolerance a [`ResultTruth`] holds to is the tighter of the case's and the ruling's
/// (11991's own 1e-9 stays 1e-9).
#[test]
fn a_result_truth_keeps_the_tighter_tolerance() {
    assert!((tighter(&serde_json::json!({ "rel": 1e-9 }), 1e-8) - 1e-9).abs() < 1e-24);
    assert!((tighter(&serde_json::json!({ "rel": 1e-7 }), 1e-8) - 1e-8).abs() < 1e-24);
    assert!((tighter(&Json::Null, 1e-8) - 1e-8).abs() < 1e-24);
}

/// Each [`ResultTruth`] names a case whose one result is made by its last call, is not also a
/// [`Retruth`], and whose truth is a volume (not a refusal), or a range that holds this one or is
/// named in [`REPLACED_RANGES`] as it stands.
#[test]
fn each_result_truth_is_its_case_s_one_final_result() {
    let root = crate::pin_cases::kernel_cases();
    for t in RESULT_TRUTHS {
        assert!(!RETRUTHED.iter().any(|r| r.case == t.case), "{}", t.case);
        let path = root.join(format!("{}.json", t.case));
        let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        let result = case["result"].as_array().unwrap();
        assert_eq!(result.len(), 1, "{}", t.case);
        let last = case["calls"].as_array().unwrap().last().unwrap();
        assert_eq!(
            result[0]["made"].as_str(),
            last["outputs"][0].as_str(),
            "{}",
            t.case
        );
        let stated = &case["expected"]["volume_mm3"];
        let holds = matches!(
            (stated[0].as_f64(), stated[1].as_f64()),
            (Some(lo), Some(hi)) if lo <= t.volume && t.volume <= hi
        );
        let replaced = REPLACED_RANGES.iter().find(|(case, _)| *case == t.case);
        if let Some((_, range)) = replaced {
            let [lo, hi] = [0, 1].map(|i| stated[i].as_f64());
            assert_eq!([lo, hi], range.map(Some), "{}", t.case);
            assert!(!holds, "{}: its range holds the truth", t.case);
        } else {
            assert!(stated.as_f64().is_some() || holds, "{}", t.case);
        }
    }
    for (case, _) in REPLACED_RANGES {
        assert!(RESULT_TRUTHS.iter().any(|t| t.case == *case), "{case}");
    }
}

/// PF7411: both spline flares of the pin's #25632 cut the plate under both modes with either
/// operand, or both, as its NURBS twin: the clean solid of the closed form ([`RESULT_TRUTHS`]),
/// with the recorded bodies' face count.
#[test]
fn the_spline_flares_cut_their_plate_as_nets_too() {
    use scx_brep::op::Proofs;
    let doc = Document::default();
    let mut failed = Vec::new();
    for t in RESULT_TRUTHS.iter().filter(|t| t.row == "PF7411") {
        let path = crate::pin_cases::kernel_cases().join(format!("{}.json", t.case));
        let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        let recs = records(path.parent().unwrap(), &case);
        let open = |rec: &str| {
            scx_rig::record::open(&tree(&recs[rec]).unwrap(), &mut PlainCx::new().cx(&doc))
                .unwrap_or_else(|l| panic!("{rec} opens: {}", l.why()))
                .body
        };
        let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        let (plate, tool) = (open("b2"), open("b5"));
        let (plate_net, tool_net) = (twin(&plate), twin(&tool));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let mut faces = None;
            for (name, a, b) in [
                ("as recorded", &plate, &tool),
                ("plate a net", &plate_net, &tool),
                ("tool a net", &plate, &tool_net),
                ("both nets", &plate_net, &tool_net),
            ] {
                let what = format!("{} {proofs:?} {name}", t.case);
                let settings = Settings::new().with_budget(BUDGET).with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let op = scx_boolean::BooleanOp::Subtract;
                let body = match scx_boolean::boolean(a, b, op, &mut cx) {
                    Ok(done) => done.body,
                    Err(e) => {
                        failed.push(format!("{what}: {e:?}"));
                        continue;
                    }
                };
                // the harness's own mode is Prove by default: a Sample build's marks are no
                // failure of its body
                match checked(&body, &doc) {
                    Verdict::Clean => {}
                    Verdict::Fails(kinds)
                        if proofs == Proofs::Sample
                            && kinds.iter().all(|k| k.starts_with("prove_made_")) => {}
                    v => failed.push(format!("{what}: {v:?}")),
                }
                match scx_volume(&body) {
                    Ok(v) if rel(v, t.volume) <= t.rel => {}
                    other => failed.push(format!("{what}: {other:?}, want {}", t.volume)),
                }
                let n = body.faces().count();
                if *faces.get_or_insert(n) != n {
                    failed.push(format!("{what}: {n} faces, {faces:?} as recorded"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
