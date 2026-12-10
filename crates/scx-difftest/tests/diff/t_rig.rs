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
//!     the case's `expected.volume_mm3` within its tolerance; `built rig`: no closed form, and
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
//!   alone through scx; `pin=` is the traced call itself (`refused` where the trace holds the
//!   kernel's error, else `built`).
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
use super::t_booleans::{bucket, records, rel, same, scx_volume, within};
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
const COUNT: &str = include_str!("rig_count.txt");
const COUNT_FILE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/diff/rig_count.txt");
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
                    .push(scx_num::hash::FixedState.hash_one(bytes.as_slice()));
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

/// The lines of one case: its whole-case line, then its per-call lines; what saving its
/// bodies came to; and, with `check`, what checking its results came to ([`checked`];
/// without it nothing is checked and no line says `check-fails`). A call, or a result's
/// check, taking 10 s or more is named on stderr.
#[allow(clippy::disallowed_types)] // the slow-call lines read the wall clock; no landing depends on them
fn run_case(key: &str, path: &Path, check: bool) -> (Lines, Saves, Checks) {
    let case: Json = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let recs = records(path.parent().unwrap(), &case);
    let rig = case["rig"]["status"].as_str().unwrap_or("none").to_owned();
    let doc = Document::default();
    let mut lines = Vec::new();
    let mut opened: BTreeMap<String, Result<Opened, String>> = BTreeMap::new();
    for (k, r) in &recs {
        let o = tree(r).and_then(|t| {
            scx_rig::record::open(&t, &mut PlainCx::new().cx(&doc)).map_err(|l| l.why().to_owned())
        });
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
            let pin = if s.get("error").is_some() {
                "refused"
            } else {
                "built"
            };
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
    let expects_refusal = matches!(e["outcome"].as_str(), Some("refused" | "solid_or_refused"));
    let whole = if let Some(f) = first_fail {
        let truth = expects_refusal && f.starts_with("refused ");
        if truth {
            f.replacen("refused ", "refused truth ", 1)
        } else {
            f
        }
    } else if results.is_empty() || results.iter().any(Option::is_none) {
        "input no result built".to_owned()
    } else if let Some(c) = check_fail {
        c
    } else if bodies.is_some_and(|n| n != results.len() as u64) {
        "built unchecked bodies untraced".to_owned()
    } else {
        let vols: Result<Vec<f64>, String> =
            results.iter().flatten().map(|b| scx_volume(b)).collect();
        match vols {
            Err(w) => format!("built unchecked volume {w}"),
            Ok(vs) => {
                let v: f64 = vs.iter().sum();
                match (
                    e["volume_mm3"].as_f64(),
                    case["rig"]["measured"]["volume_mm3"].as_f64(),
                ) {
                    (Some(want), _) if within(v, want, &e["tolerance"]) => "built truth".to_owned(),
                    (Some(want), _) => format!("differs truth {}", bucket(rel(v, want))),
                    (None, Some(pin)) if same(v, pin) => "built rig".to_owned(),
                    (None, Some(_)) if let Some(row) = allowed(key, v) => {
                        format!("built allowed {row}")
                    }
                    (None, Some(pin)) => format!("differs rig {}", bucket(rel(v, pin))),
                    (None, None) => "built unchecked".to_owned(),
                }
            }
        }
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
    ("loft", "FacesCross,RadialOrder", "PF2124"),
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
                for l in COUNT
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
        super::bless::write(COUNT_FILE, &out);
        return;
    }
    let blessed: BTreeMap<&str, &str> = COUNT.lines().filter_map(|l| l.split_once(' ')).collect();
    let mut fails = Vec::new();
    for (k, t) in &rows {
        let Some(was) = blessed.get(k.as_str()) else {
            fails.push(format!("{k}: not in {COUNT_FILE:?}: bless the file"));
            continue;
        };
        if rank(t) < rank(was) {
            fails.push(format!("{k}: lands worse than {COUNT_FILE:?} records: {t}"));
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
