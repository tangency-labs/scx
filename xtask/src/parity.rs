// Written for solidcorex. Apache-2.0.
//! The parity table (`cargo xtask parity-table`): every recorded pin case, one group each.
//!
//! The bar is behaviour, not identical answers: scx must be correct wherever the pin is
//! correct; where the pin is wrong (`docs/12-solidcore-bugs.md`) scx may differ. This command
//! reads what the difftest suites already judged, it judges nothing again: each suite's count
//! file (`crates/scx-difftest/tests/diff/*_count.txt`, written fresh by the suites with their
//! bless variables set) and, where given, the outcome tables `t_booleans` and `t_fillets` write
//! beside them (the pin's volume against the truth). No tolerance is set here.
//!
//! `t_rig` (`rig_count.txt`, SolidCraft's rig cases) gives two kinds of row: a whole case,
//! judged by scx's chain against the case's truth and SolidCraft's own rig run (the pin side,
//! `rig@8ddce901`); and each call alone on the pin's recorded operands, kept only where no
//! other suite already holds the call.
//!
//! **Groups.**
//! - `SAME`: both build, and the suite found them agreeing (or both meeting the truth).
//! - `SCX-BETTER`: the pin refuses, misses the truth, or the case names a docs/12 slug, and scx
//!   builds a truth-checked (or slug-explained) result.
//! - `GAP-REFUSE`: the pin builds, scx refuses, names it unsupported, or fails.
//! - `GAP-WRONG`: scx builds off the truth where the pin is right (or not known wrong).
//! - `GAP-INVALID`: scx builds a body that breaks the contract where the pin's is right.
//! - `UNDECIDED`: both build (or the pin refuses and scx builds) and there is no truth.
//! - `BOTH-REFUSE`: neither builds a right answer (refusals, a wrong build beside a refusal, or
//!   the same wrong body on both sides).
//! - `PIN-WRONG-SCX-REFUSES`: the truth (or a ruling) is a refusal and the pin builds.
//! - `PIN-UNKNOWN`: scx refuses or names it unsupported in a replay of the pin's own test whose
//!   count line does not say what the pin does (no ` pin=built|refused|app` at its end).
//! - `NOT-COMPARED`: the pin's side is not run (an operand an earlier step made, a harness that
//!   cannot express the input), or the call is not replayed at all.
//!
//! **Output.** `table-<sha>.tsv` (case, source, area, group, pin, scx, truth, cause, slug, pf)
//! and `summary-<sha>.md` in `--out`. `--pf-map FILE` names the PF row of a cause: one
//! `cause-prefix<TAB>PF` per line. `--diff OLD NEW` lists the cases that moved between groups.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use crate::{bugs, json, read};

const DIFF_DIR: &str = "crates/scx-difftest/tests/diff";
const CASES: &str = "crates/scx-difftest/tests/data/pin-cases/kernel_cases";
const CATALOGUE: &str = "docs/12-solidcore-bugs.md";
/// The kernel-case ops the corpora replay (`t_booleans`, `t_fillets`); `copy` and `tagged`
/// only name bodies.
const PLUMBING: &[&str] = &["copy", "tagged"];

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub enum Group {
    Same,
    ScxBetter,
    GapRefuse,
    GapWrong,
    GapInvalid,
    Undecided,
    BothRefuse,
    PinWrongScxRefuses,
    PinUnknown,
    NotCompared,
}

impl Group {
    const ALL: [Group; 10] = [
        Group::GapRefuse,
        Group::GapWrong,
        Group::GapInvalid,
        Group::Undecided,
        Group::PinUnknown,
        Group::ScxBetter,
        Group::Same,
        Group::BothRefuse,
        Group::PinWrongScxRefuses,
        Group::NotCompared,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Group::Same => "SAME",
            Group::ScxBetter => "SCX-BETTER",
            Group::GapRefuse => "GAP-REFUSE",
            Group::GapWrong => "GAP-WRONG",
            Group::GapInvalid => "GAP-INVALID",
            Group::Undecided => "UNDECIDED",
            Group::BothRefuse => "BOTH-REFUSE",
            Group::PinWrongScxRefuses => "PIN-WRONG-SCX-REFUSES",
            Group::PinUnknown => "PIN-UNKNOWN",
            Group::NotCompared => "NOT-COMPARED",
        }
    }

    fn gap(self) -> bool {
        matches!(self, Group::GapRefuse | Group::GapWrong | Group::GapInvalid)
    }
}

/// One case's row.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub case: String,
    pub source: String,
    pub area: String,
    pub group: Group,
    pub pin: String,
    pub scx: String,
    pub truth: String,
    pub cause: String,
    pub slug: String,
    pub pf: String,
}

/// What a classifier decides of one line.
struct Judged {
    group: Group,
    pin: String,
    truth: &'static str,
    cause: String,
}

fn judged(group: Group, pin: &str, truth: &'static str, cause: &str) -> Judged {
    Judged {
        group,
        pin: pin.to_owned(),
        truth,
        cause: cause.to_owned(),
    }
}

/// Runs `parity-table`.
pub fn run(root: &Path, args: &[String]) -> Result<String, String> {
    let mut sha = None;
    let mut out = None;
    let mut counts = root.join(DIFF_DIR);
    let mut outcomes = None;
    let mut pf_map = None;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut val = || {
            it.next()
                .cloned()
                .ok_or_else(|| format!("{a} wants a value"))
        };
        match a.as_str() {
            "--sha" => sha = Some(val()?),
            "--out" => out = Some(PathBuf::from(val()?)),
            "--counts" => counts = PathBuf::from(val()?),
            "--outcomes" => outcomes = Some(PathBuf::from(val()?)),
            "--pf-map" => pf_map = Some(PathBuf::from(val()?)),
            "--diff" => {
                let old = val()?;
                let new = val()?;
                return Ok(diff(&read(Path::new(&old))?, &read(Path::new(&new))?));
            }
            _ => return Err(format!("parity-table: unknown argument {a}")),
        }
    }
    let usage = "usage: parity-table --sha SHA --out DIR [--counts DIR] [--outcomes DIR] [--pf-map FILE] | --diff OLD.tsv NEW.tsv";
    let (sha, out) = (sha.ok_or(usage)?, out.ok_or(usage)?);
    let pin_verdicts = match &outcomes {
        Some(d) => pin_verdicts(d)?,
        None => BTreeMap::new(),
    };
    let areas = case_areas(&root.join(CASES))?;
    let mut rows = Vec::new();
    for (suite, file) in SUITES {
        let path = counts.join(file);
        let text = read(&path)?;
        let held: BTreeSet<String> = rows.iter().map(|r: &Row| r.case.clone()).collect();
        for line in text
            .lines()
            .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        {
            if suite == "rig" {
                let key = line.split(' ').next().unwrap_or("");
                let short = key.split_once('/').map_or(key, |(_, s)| s);
                if key.contains('#') && (held.contains(key) || held.contains(short)) {
                    continue;
                }
            }
            rows.push(row(suite, line, &pin_verdicts, &areas));
        }
    }
    let seen: BTreeSet<String> = rows.iter().map(|r| r.case.clone()).collect();
    rows.extend(unreplayed(&root.join(CASES), &seen)?);
    let slugs = slug_text(root)?;
    let pfs = match &pf_map {
        Some(p) => read(p)?
            .lines()
            .filter_map(|l| l.split_once('\t'))
            .map(|(a, b)| (a.to_owned(), b.trim().to_owned()))
            .collect(),
        None => Vec::new(),
    };
    for r in &mut rows {
        r.slug = slug_of(&r.case, &slugs);
        if !r.slug.is_empty() {
            r.group = match r.group {
                Group::Undecided | Group::GapWrong if r.pin.starts_with("built") => {
                    Group::ScxBetter
                }
                Group::GapRefuse => Group::PinWrongScxRefuses,
                g => g,
            };
        }
        r.pf = pfs
            .iter()
            .filter(|(c, _)| r.cause.starts_with(c.as_str()) || r.case == *c)
            .max_by_key(|(c, _)| c.len())
            .map_or_else(String::new, |(_, p)| p.clone());
    }
    fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
    let table = out.join(format!("table-{sha}.tsv"));
    let summary = out.join(format!("summary-{sha}.md"));
    fs::write(&table, write_table(&rows)).map_err(|e| format!("{}: {e}", table.display()))?;
    fs::write(&summary, write_summary(&sha, &rows))
        .map_err(|e| format!("{}: {e}", summary.display()))?;
    let mut by: BTreeMap<&str, usize> = BTreeMap::new();
    for r in &rows {
        *by.entry(r.group.name()).or_default() += 1;
    }
    Ok(format!(
        "parity-table: {} cases {by:?}\n{}\n{}",
        rows.len(),
        table.display(),
        summary.display()
    ))
}

/// Each suite whose count file the table reads.
const SUITES: [(&str, &str); 10] = [
    ("booleans", "booleans_count.txt"),
    ("fillets", "fillets_count.txt"),
    // blend-track's issue stand-ins (`pin-cases/blend_track`), judged as `t_fillets`' corpus
    ("fillets_bt", "fillets_bt_count.txt"),
    ("offset_replay", "offset_replay_count.txt"),
    ("blend_replay", "blend_replay_count.txt"),
    ("defeature_replay", "defeature_replay_count.txt"),
    ("sketch_replay", "sketch_replay_count.txt"),
    ("step_replay", "step_replay_count.txt"),
    ("cadir_replay", "cadir_replay_count.txt"),
    // last: its per-call lines another suite already holds are left out
    ("rig", "rig_count.txt"),
];

/// The pin's verdict against the truth, by case, from the outcome tables (`truth`, `MISSED`).
fn pin_verdicts(dir: &Path) -> Result<BTreeMap<String, String>, String> {
    let mut out = BTreeMap::new();
    for name in [
        "booleans_outcomes.txt",
        "fillets_outcomes.txt",
        "fillets_bt_outcomes.txt",
    ] {
        let path = dir.join(name);
        if !path.exists() {
            continue;
        }
        for line in read(&path)?.lines() {
            let cols: Vec<&str> = line.split('\t').collect();
            let (Some(key), Some(pin)) = (cols.first(), cols.last()) else {
                continue;
            };
            // t_booleans ends the pin's column ` truth` or ` MISSED`; t_fillets writes `[truth]`.
            let v = if pin.ends_with(" MISSED") || pin.contains("[MISSED]") {
                "MISSED"
            } else if pin.ends_with(" truth") || pin.contains("[truth]") {
                "truth"
            } else {
                continue;
            };
            out.insert((*key).to_owned(), v.to_owned());
        }
    }
    Ok(out)
}

/// The area of each kernel case, by case name.
fn case_areas(dir: &Path) -> Result<BTreeMap<String, String>, String> {
    let mut out = BTreeMap::new();
    for (area, path) in case_files(dir)? {
        if let Some(stem) = path.file_stem().and_then(|s| s.to_str()) {
            out.insert(stem.to_owned(), area);
        }
    }
    Ok(out)
}

/// Every kernel case file (`<area>/<case>.json`), with its area.
fn case_files(dir: &Path) -> Result<Vec<(String, PathBuf)>, String> {
    let mut out = Vec::new();
    for area in fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))? {
        let area = area.map_err(|e| e.to_string())?.path();
        if !area.is_dir() {
            continue;
        }
        let name = area
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("")
            .to_owned();
        for f in fs::read_dir(&area).map_err(|e| format!("{}: {e}", area.display()))? {
            let f = f.map_err(|e| e.to_string())?.path();
            // `<case>.json`; the bodies are `<case>.bodies.json.gz`.
            if f.extension()
                .is_some_and(|x| x.eq_ignore_ascii_case("json"))
            {
                out.push((name.clone(), f));
            }
        }
    }
    out.sort();
    Ok(out)
}

/// The kernel cases' calls no suite replays (every call but [`PLUMBING`] whose key is not in
/// `seen`): `NOT-COMPARED`, the op as the cause.
fn unreplayed(dir: &Path, seen: &BTreeSet<String>) -> Result<Vec<Row>, String> {
    let mut out = Vec::new();
    for (area, path) in case_files(dir)? {
        let case = json::parse(&read(&path)?)?;
        let name = path.file_stem().and_then(|s| s.to_str()).unwrap_or("");
        let Some(json::Value::Arr(calls)) = case.get("calls") else {
            continue;
        };
        for (i, call) in calls.iter().enumerate() {
            let op = match call.get("op") {
                Some(json::Value::Str(s)) => s.as_str(),
                _ => "?",
            };
            if PLUMBING.contains(&op) {
                continue;
            }
            let short = format!("{name}#{i}");
            let long = format!("{area}/{short}");
            if seen.contains(&short) || seen.contains(&long) {
                continue;
            }
            out.push(Row {
                case: long,
                source: "pin-cases".into(),
                area: area.clone(),
                group: Group::NotCompared,
                pin: "recorded".into(),
                scx: "-".into(),
                truth: "-".into(),
                cause: format!("op {op} not replayed"),
                slug: String::new(),
                pf: String::new(),
            });
        }
    }
    Ok(out)
}

/// One count line's row.
fn row(
    suite: &str,
    line: &str,
    verdicts: &BTreeMap<String, String>,
    areas: &BTreeMap<String, String>,
) -> Row {
    let (key, rest) = line.split_once(' ').unwrap_or((line, ""));
    let j = match suite {
        "booleans" => booleans(rest, verdicts.get(key).map(String::as_str)),
        "fillets" | "fillets_bt" => fillets(rest, verdicts.get(key).map(String::as_str)),
        "offset_replay" => offset(rest),
        "rig" if key.contains('#') => rig_call(rest),
        "rig" => rig_case(rest),
        _ => replay(suite, rest),
    };
    let base = key.split('#').next().unwrap_or(key);
    let area = match base.split_once('/') {
        Some((a, _)) if areas.values().any(|v| v == a) => a.to_owned(),
        // the stand-ins are all blend cases, in no kernel-case area
        _ if suite == "fillets_bt" => "fillets".to_owned(),
        _ => areas.get(base).cloned().unwrap_or_else(|| suite.to_owned()),
    };
    let scx = if suite == "offset_replay" {
        field(rest, "scx=").unwrap_or(rest)
    } else if suite == "rig" && !key.contains('#') {
        rest.split(" rig=").next().unwrap_or(rest)
    } else {
        rest.split(" pin=").next().unwrap_or(rest)
    };
    Row {
        case: key.to_owned(),
        source: suite.to_owned(),
        area,
        group: j.group,
        pin: j.pin,
        scx: scx.to_owned(),
        truth: j.truth.to_owned(),
        cause: j.cause,
        slug: String::new(),
        pf: String::new(),
    }
}

/// The cause of a `t_rig` landing that did not build: its words without the call's index.
fn rig_cause(scx: &str) -> String {
    cause_of(
        &scx.split(' ')
            .filter(|w| !w.starts_with('#') && *w != "truth")
            .collect::<Vec<_>>()
            .join(" "),
    )
}

/// `t_rig`'s whole-case line: `<landing> rig=<status>`, the pin side SolidCraft's own rig run
/// (`rig@8ddce901`): `pass` where the rig's answer met the case, `fail` or `unsupported`
/// where it did not, `none` where the export holds no run.
fn rig_case(rest: &str) -> Judged {
    let status = field(rest, "rig=").unwrap_or("none");
    let scx = rest.split(" rig=").next().unwrap_or(rest);
    let pin = format!("rig@8ddce901 {status}");
    let mut w = scx.split(' ');
    let (cat, verdict) = (w.next().unwrap_or(""), w.next().unwrap_or(""));
    let truth = match (cat, verdict) {
        (_, "truth") => "closed-form",
        _ => "none",
    };
    let right = status == "pass";
    let built = cat == "built";
    match (status, cat, verdict) {
        ("none", _, _) if built => judged(Group::NotCompared, &pin, truth, "no rig run"),
        ("none", _, _) => judged(Group::NotCompared, &pin, truth, &rig_cause(scx)),
        (_, "built", "unchecked") => {
            judged(Group::Undecided, &pin, truth, "no truth, no rig volume")
        }
        // off the rig's volume on purpose (ruled, docs/12): scx holds the volume it is allowed
        (_, "built", "allowed") => {
            let row = w.next().unwrap_or("");
            judged(
                Group::Same,
                &pin,
                "ruled",
                &format!("differs by choice, {row}"),
            )
        }
        (_, "built", _) if right => judged(Group::Same, &pin, truth, ""),
        (_, "built", "truth") => judged(Group::ScxBetter, &pin, truth, "rig misses the case"),
        (_, "built", _) => judged(
            Group::Undecided,
            &pin,
            truth,
            "rig misses the case, no truth",
        ),
        (_, "refused", "truth") if right => judged(Group::Same, &pin, "refusal", ""),
        (_, "refused", "truth") => judged(Group::ScxBetter, &pin, "refusal", "rig misses the case"),
        (_, "differs", "truth") if right => judged(Group::GapWrong, &pin, truth, scx),
        (_, "differs", _) if right => judged(Group::Undecided, &pin, truth, scx),
        (_, "differs", _) => judged(
            Group::BothRefuse,
            &pin,
            truth,
            "scx off, rig misses the case",
        ),
        _ if right => judged(Group::GapRefuse, &pin, truth, &rig_cause(scx)),
        _ => judged(Group::BothRefuse, &pin, truth, &rig_cause(scx)),
    }
}

/// `t_rig`'s per-call line: `<op> <landing> pin=<built|refused>`, the call alone on the pin's
/// recorded operands; the pin side is the traced call (refused where it holds the kernel's
/// error). No volume is compared here (the whole-case line judges the result).
fn rig_call(rest: &str) -> Judged {
    let pin = field(rest, "pin=").unwrap_or("?");
    let scx = rest.split(" pin=").next().unwrap_or(rest);
    let (op, landing) = scx.split_once(' ').unwrap_or((scx, ""));
    let built = landing.starts_with("built");
    match (pin, built) {
        ("built", true) => judged(
            Group::NotCompared,
            pin,
            "none",
            "both build the call (judged by its case)",
        ),
        ("built", false) => judged(
            Group::GapRefuse,
            pin,
            "none",
            &rig_cause(&format!(
                "{} {op} {}",
                landing.split(' ').next().unwrap_or(""),
                landing.split_once(' ').map_or("", |x| x.1)
            )),
        ),
        (_, true) => judged(
            Group::Undecided,
            pin,
            "none",
            "pin refuses the call, no truth",
        ),
        _ => judged(Group::BothRefuse, pin, "none", &rig_cause(landing)),
    }
}

/// The value of `name` (`pin=`) among the words of `text`.
fn field<'a>(text: &'a str, name: &str) -> Option<&'a str> {
    text.split(' ').find_map(|w| w.strip_prefix(name))
}

/// A refusal's cause, short enough to group by: up to its first parenthesis, without the
/// words that are numbers.
pub fn cause_of(text: &str) -> String {
    let head = text.split(" (").next().unwrap_or(text);
    head.split(' ')
        .filter(|w| !w.is_empty() && !w.starts_with(|c: char| c.is_ascii_digit() || c == '-'))
        .take(4)
        .collect::<Vec<_>>()
        .join(" ")
}

/// `t_booleans`: `<scx outcome> pin=<category>`.
fn booleans(rest: &str, pin_verdict: Option<&str>) -> Judged {
    let pin = field(rest, "pin=").unwrap_or("?");
    let scx = rest.split(" pin=").next().unwrap_or(rest);
    let mut w = scx.split(' ');
    let (cat, verdict) = (w.next().unwrap_or(""), w.next().unwrap_or(""));
    let truth = if verdict.starts_with("truth") {
        "closed-form"
    } else {
        "none"
    };
    let pin_done = matches!(pin, "built" | "refused" | "failed");
    match (cat, pin) {
        ("input", _) => judged(
            Group::NotCompared,
            pin,
            truth,
            &format!("input {}", cause_of(scx)),
        ),
        (_, _) if !pin_done => judged(Group::NotCompared, pin, truth, "pin not run"),
        ("built", "built") => match verdict {
            "truth" if pin_verdict == Some("MISSED") => judged(
                Group::ScxBetter,
                "built MISSED",
                truth,
                "pin misses the truth",
            ),
            "unchecked" => judged(Group::Undecided, pin, truth, "no truth, pin not measurable"),
            _ => judged(Group::Same, pin, truth, ""),
        },
        ("built", _) => match verdict {
            "truth" | "truth+pin" => judged(Group::ScxBetter, pin, truth, "pin refuses"),
            _ => judged(Group::Undecided, pin, truth, "pin refuses, no truth"),
        },
        ("differs", "built") if verdict == "truth" => {
            judged(Group::GapWrong, pin, truth, &cause_of(scx))
        }
        ("differs", "built") => judged(Group::Undecided, pin, truth, scx),
        ("differs", _) => judged(Group::BothRefuse, pin, truth, "scx wrong, pin refuses"),
        (_, "built") if verdict == "truth" => judged(Group::PinWrongScxRefuses, pin, "refusal", ""),
        (_, "built") => judged(Group::GapRefuse, pin, truth, &cause_of(scx)),
        _ => judged(Group::BothRefuse, pin, truth, &cause_of(scx)),
    }
}

/// `t_fillets`: `<category> <verdict> pin=<category> <cause> [owed=..] [differs=..]`.
fn fillets(rest: &str, pin_verdict: Option<&str>) -> Judged {
    let mut w = rest.split(' ');
    let (cat, verdict) = (w.next().unwrap_or(""), w.next().unwrap_or(""));
    let pin = field(rest, "pin=").unwrap_or("?");
    let after = rest.split_once(" pin=").map_or("", |(_, a)| a);
    let why = after.split_once(' ').map_or("", |(_, a)| a);
    let differs = field(rest, "differs=").is_some();
    let truth = match verdict {
        "truth" | "MISSED" => "closed-form",
        "sampled" => "closed-form-or-pin",
        _ => "none",
    };
    let pin_done = matches!(pin, "built" | "refused" | "failed");
    match (cat, pin) {
        ("input", _) => judged(
            Group::NotCompared,
            pin,
            truth,
            &format!("input {}", cause_of(why)),
        ),
        ("built", "built") => match verdict {
            // the same body as the pin's, and the pin misses the truth too: no gap to scx
            "MISSED" if !differs && pin_verdict == Some("MISSED") => judged(
                Group::BothRefuse,
                "built MISSED",
                truth,
                "both miss the truth",
            ),
            "MISSED" => judged(Group::GapWrong, pin, truth, "misses the truth"),
            "-" if differs => judged(Group::Undecided, pin, truth, "volumes differ, no truth"),
            _ if differs && pin_verdict == Some("MISSED") => judged(
                Group::ScxBetter,
                "built MISSED",
                truth,
                "pin misses the truth",
            ),
            _ => judged(Group::Same, pin, truth, ""),
        },
        (_, _) if !pin_done => judged(Group::NotCompared, pin, truth, "pin not run"),
        ("built", _) => match verdict {
            // a Sampled build with the pin refusing passed on a met truth alone: `sampled::passes`
            // with no pin volume is true only for `Some(true)`; one with no truth or a missed one
            // lands `MISSED`, not here
            "truth" | "sampled" => judged(Group::ScxBetter, pin, truth, "pin refuses"),
            _ => judged(Group::Undecided, pin, truth, "pin refuses, no truth"),
        },
        ("refused", "built") if verdict == "truth" => {
            judged(Group::PinWrongScxRefuses, pin, "refusal", "")
        }
        (_, "built") => judged(Group::GapRefuse, pin, truth, &cause_of(why)),
        _ => judged(Group::BothRefuse, pin, truth, &cause_of(why)),
    }
}

/// `t_offset_replay`: `truth=<vol|exact|refuse> scx=<o> pin=<o>`.
fn offset(rest: &str) -> Judged {
    let truth = field(rest, "truth=").unwrap_or("?");
    let scx = field(rest, "scx=").unwrap_or("?");
    let pin = field(rest, "pin=").unwrap_or("?");
    let kind = |o: &str| o.split(':').next().unwrap_or("").to_owned();
    let (s, p) = (kind(scx), kind(pin));
    let tr = if truth == "refuse" {
        "refusal"
    } else {
        "closed-form"
    };
    if p == "input" {
        return judged(Group::NotCompared, pin, tr, "pin not run");
    }
    let pin_right = if truth == "refuse" {
        p == "refused"
    } else {
        p == "truth"
    };
    let scx_refuses = matches!(s.as_str(), "refused" | "unsupported" | "failed" | "input");
    let cause = scx.split_once(':').map_or(scx, |(_, c)| c);
    match (truth, s.as_str()) {
        ("refuse", _) if scx_refuses && pin_right => judged(Group::BothRefuse, pin, tr, ""),
        ("refuse", _) if scx_refuses => judged(Group::PinWrongScxRefuses, pin, tr, ""),
        ("refuse", _) if pin_right => {
            judged(Group::GapWrong, pin, tr, "builds where the truth refuses")
        }
        ("refuse", _) => judged(
            Group::BothRefuse,
            pin,
            tr,
            "both build where the truth refuses",
        ),
        (_, "truth") if pin_right => judged(Group::Same, pin, tr, ""),
        (_, "truth") => judged(Group::ScxBetter, pin, tr, &format!("pin {p}")),
        (_, "truth!contract") if pin_right => judged(Group::GapInvalid, pin, tr, "contract"),
        (_, "truth!contract" | "differs") if !pin_right => {
            judged(Group::BothRefuse, pin, tr, "neither builds right")
        }
        (_, "differs") => judged(Group::GapWrong, pin, tr, "misses the truth"),
        _ if pin_right => judged(Group::GapRefuse, pin, tr, cause),
        _ if p == "differs" => judged(Group::PinWrongScxRefuses, pin, tr, cause),
        _ => judged(Group::BothRefuse, pin, tr, cause),
    }
}

/// The replays of the pin's own tests (truth only; the pin is not run): the pin is taken to
/// pass its own test, so a build at the test's closed form is `SAME`. A refusal or an
/// unsupported case whose line ends ` pin=<what the test asserts>` is `GAP-REFUSE` where the
/// test builds (`built`), `BOTH-REFUSE` where it asserts the refusal (`refused`), and
/// `NOT-COMPARED` where it tests the application's record, not the kernel (`app`); one whose
/// line does not say is `PIN-UNKNOWN`.
fn replay(suite: &str, rest: &str) -> Judged {
    let (rest, says) = match rest.rsplit_once(" pin=") {
        Some((r, s)) if !s.contains(' ') => (r, Some(s)),
        _ => (rest, None),
    };
    let (cat, why) = rest.split_once(' ').unwrap_or((rest, ""));
    let pin = "pin-test";
    let not_replayed =
        why.starts_with("not-replayed") || why.contains("no constraint solve in the test");
    match cat {
        "built" | "match-truth" | "match-pin" => judged(Group::Same, pin, "closed-form", ""),
        "refused-by-name" => judged(Group::BothRefuse, pin, "refusal", &cause_of(why)),
        "refused-on-purpose" => judged(Group::PinWrongScxRefuses, pin, "ruling", &cause_of(why)),
        "skipped-D" | "covered" => judged(Group::NotCompared, pin, "-", cat),
        "unsupported" if not_replayed => judged(Group::NotCompared, pin, "-", &cause_of(why)),
        "differs" if why.contains("contract") => {
            judged(Group::GapInvalid, pin, "closed-form", &cause_of(why))
        }
        // `t_defeature_replay` writes a refusal where the pin's test builds as `differs refused_..`.
        "differs" if why.starts_with("refused") => {
            judged(Group::GapRefuse, pin, "closed-form", &cause_of(why))
        }
        "differs" => judged(Group::GapWrong, pin, "closed-form", &cause_of(why)),
        "refused" | "unsupported" | "failed" if says == Some("built") => judged(
            Group::GapRefuse,
            "pin-test built",
            "-",
            &format!("{cat} {}", cause_of(why)),
        ),
        "refused" | "unsupported" | "failed" if says == Some("refused") => judged(
            Group::BothRefuse,
            "pin-test refused",
            "refusal",
            &format!("{cat} {}", cause_of(why)),
        ),
        "unsupported" if says == Some("app") => judged(
            Group::NotCompared,
            pin,
            "-",
            &format!("app {}", cause_of(why)),
        ),
        "refused" | "unsupported" | "failed" => judged(
            Group::PinUnknown,
            pin,
            "-",
            &format!("{cat} {}", cause_of(why)),
        ),
        _ => judged(
            Group::PinUnknown,
            pin,
            "-",
            &format!("{suite}: unread line `{cat}`"),
        ),
    }
}

/// Each docs/12 slug with the text that names cases for it: its catalogue entry, and the
/// lines around each `bug:` mention in the difftest's sources.
fn slug_text(root: &Path) -> Result<Vec<(String, String)>, String> {
    let catalogue = read(&root.join(CATALOGUE))?;
    let mut text: BTreeMap<String, String> = BTreeMap::new();
    let mut current = None;
    for line in catalogue.lines() {
        if let Some(s) = line.strip_prefix("### `").and_then(|l| l.strip_suffix('`')) {
            current = Some(s.to_owned());
        } else if line.starts_with("## ") {
            current = None;
        } else if let Some(s) = &current {
            let t = text.entry(s.clone()).or_default();
            t.push_str(line);
            t.push('\n');
        }
    }
    let dir = root.join(DIFF_DIR);
    let mut files: Vec<PathBuf> = fs::read_dir(&dir)
        .map_err(|e| format!("{}: {e}", dir.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "rs"))
        .collect();
    files.sort();
    for f in files {
        let src = read(&f)?;
        let lines: Vec<&str> = src.lines().collect();
        for (i, l) in lines.iter().enumerate() {
            for slug in bugs::slugs(l) {
                let lo = i.saturating_sub(2);
                let hi = (i + 2).min(lines.len());
                let t = text.entry(slug.to_owned()).or_default();
                for w in lines.get(lo..hi).unwrap_or_default() {
                    t.push_str(w);
                    t.push('\n');
                }
            }
        }
    }
    let known: BTreeSet<String> = bugs::entries(&catalogue).into_iter().collect();
    Ok(text
        .into_iter()
        .filter(|(s, _)| known.contains(s))
        .collect())
}

/// The slugs whose text names this case: its name without the step (and, for a replay, the
/// test's name), as a whole word of at least 12 characters.
fn slug_of(case: &str, slugs: &[(String, String)]) -> String {
    let base = case.split('#').next().unwrap_or(case);
    let base = base.rsplit('/').next().unwrap_or(base);
    let name = base.rsplit("::").next().unwrap_or(base);
    if name.len() < 12 {
        return String::new();
    }
    slugs
        .iter()
        .filter(|(_, t)| has_word(t, name))
        .map(|(s, _)| s.as_str())
        .collect::<Vec<_>>()
        .join(",")
}

/// `name` in `text` with no name character on either side.
fn has_word(text: &str, name: &str) -> bool {
    let part = |c: char| c.is_ascii_alphanumeric() || c == '_' || c == '-';
    text.match_indices(name).any(|(i, _)| {
        !text[..i].chars().next_back().is_some_and(part)
            && !text[i + name.len()..].chars().next().is_some_and(part)
    })
}

const HEAD: &str = "case\tsource\tarea\tgroup\tpin\tscx\ttruth\tcause\tslug\tpf";

fn write_table(rows: &[Row]) -> String {
    let mut out = format!("{HEAD}\n");
    for r in rows {
        let clean = |s: &str| s.replace('\t', " ");
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.case,
            r.source,
            r.area,
            r.group.name(),
            clean(&r.pin),
            clean(&r.scx),
            r.truth,
            clean(&r.cause),
            r.slug,
            r.pf
        );
    }
    out
}

fn write_summary(sha: &str, rows: &[Row]) -> String {
    let mut out = format!(
        "# Parity table at {sha}\n\n{} cases.\n\n## Groups\n\n",
        rows.len()
    );
    let mut by_group: BTreeMap<Group, usize> = BTreeMap::new();
    let mut by_area: BTreeMap<&str, BTreeMap<Group, usize>> = BTreeMap::new();
    for r in rows {
        *by_group.entry(r.group).or_default() += 1;
        *by_area
            .entry(&r.area)
            .or_default()
            .entry(r.group)
            .or_default() += 1;
    }
    for g in Group::ALL {
        let _ = writeln!(
            out,
            "- {}: {}",
            g.name(),
            by_group.get(&g).copied().unwrap_or(0)
        );
    }
    out.push_str("\n## By area\n\n| area |");
    for g in Group::ALL {
        let _ = write!(out, " {} |", g.name());
    }
    out.push_str("\n|---|");
    out.push_str(&"---|".repeat(Group::ALL.len()));
    out.push('\n');
    for (a, m) in &by_area {
        let _ = write!(out, "| {a} |");
        for g in Group::ALL {
            let _ = write!(out, " {} |", m.get(&g).copied().unwrap_or(0));
        }
        out.push('\n');
    }
    for g in Group::ALL
        .into_iter()
        .filter(|g| g.gap() || matches!(g, Group::Undecided | Group::PinUnknown | Group::ScxBetter))
    {
        let _ = writeln!(out, "\n## {} by cause\n", g.name());
        let mut causes: BTreeMap<&str, Vec<&Row>> = BTreeMap::new();
        for r in rows.iter().filter(|r| r.group == g) {
            causes.entry(&r.cause).or_default().push(r);
        }
        let mut causes: Vec<_> = causes.into_iter().collect();
        causes.sort_by(|a, b| b.1.len().cmp(&a.1.len()).then(a.0.cmp(b.0)));
        for (c, rs) in causes {
            let pf: BTreeSet<&str> = rs
                .iter()
                .map(|r| r.pf.as_str())
                .filter(|p| !p.is_empty())
                .collect();
            let pf = if pf.is_empty() {
                "no PF row".to_owned()
            } else {
                pf.into_iter().collect::<Vec<_>>().join(", ")
            };
            let _ = writeln!(
                out,
                "- **{}** ({}; {pf})",
                if c.is_empty() { "-" } else { c },
                rs.len()
            );
            for r in rs {
                let slug = if r.slug.is_empty() {
                    String::new()
                } else {
                    format!(" bug:{}", r.slug)
                };
                let _ = writeln!(out, "  - {} [{}] pin {}{slug}", r.case, r.source, r.pin);
            }
        }
    }
    out
}

/// The cases that moved between two tables, and those only one has.
pub fn diff(old: &str, new: &str) -> String {
    let parse = |t: &str| -> BTreeMap<String, String> {
        t.lines()
            .skip(1)
            .filter_map(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                Some(((*c.first()?).to_owned(), (*c.get(3)?).to_owned()))
            })
            .collect()
    };
    let (a, b) = (parse(old), parse(new));
    let mut moves: BTreeMap<(String, String), Vec<&str>> = BTreeMap::new();
    for (k, g) in &a {
        let to = b.get(k).cloned().unwrap_or_else(|| "(gone)".into());
        if &to != g {
            moves.entry((g.clone(), to)).or_default().push(k);
        }
    }
    for (k, g) in &b {
        if !a.contains_key(k) {
            moves
                .entry(("(new)".into(), g.clone()))
                .or_default()
                .push(k);
        }
    }
    let mut out = String::new();
    if moves.is_empty() {
        out.push_str("no case moved\n");
    }
    for ((from, to), ks) in moves {
        let _ = writeln!(out, "{from} -> {to}: {}", ks.len());
        for k in ks {
            let _ = writeln!(out, "  {k}");
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::{
        Group, booleans, cause_of, diff, fillets, has_word, offset, replay, rig_call, rig_case,
    };

    #[test]
    fn a_boolean_the_pin_builds_and_scx_refuses_is_a_refusal_gap() {
        let j = booleans("refused BooleanError::Unsupported pin=built", None);
        assert_eq!(j.group, Group::GapRefuse);
        assert_eq!(
            booleans("built truth+pin pin=built", None).group,
            Group::Same
        );
        assert_eq!(
            booleans("built truth pin=built", Some("MISSED")).group,
            Group::ScxBetter
        );
        assert_eq!(
            booleans("built unchecked pin=unsupported", None).group,
            Group::NotCompared
        );
        assert_eq!(
            booleans("differs pin 1e-3 pin=built", None).group,
            Group::Undecided
        );
        assert_eq!(
            booleans("refused truth X pin=built", None).group,
            Group::PinWrongScxRefuses
        );
    }

    #[test]
    fn a_rig_case_lands_by_the_rig_run_and_the_truth() {
        assert_eq!(rig_case("built truth rig=pass").group, Group::Same);
        assert_eq!(rig_case("built truth rig=fail").group, Group::ScxBetter);
        assert_eq!(
            rig_case("refused truth #3 shell X rig=pass").group,
            Group::Same
        );
        let gap = rig_case("unsupported #2 thicken op thicken rig=pass");
        assert_eq!(gap.group, Group::GapRefuse);
        assert_eq!(gap.cause, "unsupported thicken op thicken");
        assert_eq!(gap.pin, "rig@8ddce901 pass");
        assert_eq!(
            rig_case("differs truth 1e-2 rig=pass").group,
            Group::GapWrong
        );
        assert_eq!(
            rig_case("refused #1 boolean X rig=fail").group,
            Group::BothRefuse
        );
        assert_eq!(rig_case("built truth rig=none").group, Group::NotCompared);
        let call = rig_call("shell refused OffsetError::NoSolid pin=built");
        assert_eq!(call.group, Group::GapRefuse);
        assert_eq!(call.cause, "refused shell OffsetError::NoSolid");
        assert_eq!(rig_call("shell built pin=built").group, Group::NotCompared);
    }

    #[test]
    fn a_fillet_lands_by_both_sides_and_the_truth() {
        assert_eq!(fillets("built truth pin=built -", None).group, Group::Same);
        // the pin refuses and a Sampled build meets its truth (a sampled verdict with no pin
        // volume can only be that)
        assert_eq!(
            fillets("built sampled pin=refused owed=X", None).group,
            Group::ScxBetter
        );
        // a Sampled build with nothing to judge it by (no truth, the pin refuses) is `MISSED` too
        assert_eq!(
            fillets("built MISSED pin=refused owed=X", None).group,
            Group::Undecided
        );
        assert_eq!(
            fillets("built MISSED pin=built owed=X", Some("MISSED")).group,
            Group::BothRefuse
        );
        assert_eq!(
            fillets("built MISSED pin=built - differs=1e-4", Some("MISSED")).group,
            Group::GapWrong
        );
        assert_eq!(
            fillets("built - pin=built - differs=1e-4", None).group,
            Group::Undecided
        );
        assert_eq!(
            fillets("refused blend_too_large pin=built", None).group,
            Group::GapRefuse
        );
        assert_eq!(
            fillets("unsupported - pin=refused blend_bands_cross", None).group,
            Group::BothRefuse
        );
        assert_eq!(
            fillets("setback - pin=unsupported X", None).group,
            Group::NotCompared
        );
    }

    #[test]
    fn an_offset_refusal_is_judged_against_the_truth() {
        assert_eq!(
            offset("truth=refuse scx=refused:WallTooThin pin=refused:NoRoom").group,
            Group::BothRefuse
        );
        assert_eq!(
            offset("truth=vol scx=unsupported:Unsupported.TopologyChanges pin=truth").group,
            Group::GapRefuse
        );
        assert_eq!(
            offset("truth=vol scx=truth pin=refused:OffsetRefused").group,
            Group::ScxBetter
        );
    }

    #[test]
    fn a_replay_refusal_the_line_does_not_pair_is_unknown() {
        assert_eq!(
            replay("blend_replay", "refused blend_too_large").group,
            Group::PinUnknown
        );
        assert_eq!(
            replay("step_replay", "unsupported not-replayed-x").group,
            Group::NotCompared
        );
        assert_eq!(
            replay("blend_replay", "refused blend_too_large pin=refused").group,
            Group::BothRefuse
        );
        let gap = replay(
            "defeature_replay",
            "unsupported Delete:NeighbourCount pin=built",
        );
        assert_eq!(gap.group, Group::GapRefuse);
        assert_eq!(gap.cause, "unsupported Delete:NeighbourCount");
        assert_eq!(
            replay(
                "sketch_replay",
                "unsupported the record (ids, saving) pin=app"
            )
            .group,
            Group::NotCompared
        );
        assert_eq!(
            replay("defeature_replay", "unsupported not-replayed-x pin=built").group,
            Group::NotCompared
        );
        assert_eq!(
            replay("sketch_replay", "match-pin dof 0").group,
            Group::Same
        );
    }

    #[test]
    fn causes_drop_numbers_and_explanations() {
        assert_eq!(
            cause_of("plan_trace trace_size (at the edge: 1.5)"),
            "plan_trace trace_size"
        );
        assert_eq!(
            cause_of("plan_into_the_part fits 0.2076210"),
            "plan_into_the_part fits"
        );
    }

    #[test]
    fn a_name_matches_only_as_a_whole_word() {
        assert!(has_word(
            "see every-pocket-rim-edges-r2#3.",
            "every-pocket-rim-edges-r2"
        ));
        assert!(!has_word(
            "every-pocket-rim-edges-r2-x",
            "every-pocket-rim-edges-r2"
        ));
    }

    #[test]
    fn the_diff_lists_each_move() {
        let head = "case\tsource\tarea\tgroup\n";
        let old = format!("{head}a\ts\tx\tSAME\nb\ts\tx\tGAP-REFUSE\n");
        let new = format!("{head}a\ts\tx\tSAME\nb\ts\tx\tSAME\nc\ts\tx\tSAME\n");
        let d = diff(&old, &new);
        assert!(d.contains("GAP-REFUSE -> SAME: 1\n  b"), "{d}");
        assert!(d.contains("(new) -> SAME: 1\n  c"), "{d}");
    }
}
