// Written for solidcorex. Apache-2.0.
//! Release notes (Brett 12-20): what changes in the case lab from one publish to the next,
//! written at publish time from the publish's own diff, so the page cannot fall behind.
//!
//! Each publish keeps one [`Snapshot`]: per published case its parameters, choices, sweeps,
//! gate points and test points (read from the case files at the published commit), and, where
//! the publish ran them, each test point's result on scx and on the pin (built or refused,
//! volume, faces), as the published `scx-lab-pin` gives them. The rows the lab tracks (named
//! by a test point, or by a commit of the publish) keep their status at the publish. The next
//! publish compares its snapshot with the last one ([`entry`]) and adds one [`Entry`] to the
//! page ([`page`]), newest first:
//!
//! - cases added, removed or changed (new parameters, ranges, choices, sweeps, gate points,
//!   test points, a test point's expectation);
//! - results that moved, on scx and on the pin separately: a point that now builds, now
//!   refuses, or changed volume or faces;
//! - rows opened or closed;
//! - the publish's commits to the viewer, the pin comparison, the lab and the case files.
//!
//! A snapshot without results (a release published before the notes, or a run that failed)
//! says so: "results not recorded", never a guess.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;

use crate::case::Range;
use crate::json::Json;
use crate::points::PointFile;
use crate::script::load;
use crate::{Point, sweep};

/// The snapshot format's version.
pub const VERSION: u64 = 1;

/// The relative change of volume the notes report: smaller ones are the measure's own noise
/// (the kernels integrate to 1e-10) and no user would see them.
pub const VOLUME_MOVE: f64 = 1e-7;

/// One kernel's result at a test point.
#[derive(Debug, Clone, PartialEq)]
pub struct Outcome {
    /// A valid body was made (scx: warned or clean; the pin: valid).
    pub built: bool,
    /// The outcome's name ("clean", "warned", "valid", "invalid", or the refusal's name).
    pub outcome: String,
    /// Where it was not made, in words: the refusal's kind and name.
    pub why: Option<String>,
    /// The shown body's volume.
    pub volume: Option<f64>,
    /// The shown body's faces.
    pub faces: Option<usize>,
    /// The shown body's edges.
    pub edges: Option<usize>,
}

impl Outcome {
    /// One side (`scx` or `pin`) of a `scx-lab-pin run` line.
    #[must_use]
    pub fn of_side(j: &Json) -> Option<Self> {
        let outcome = j.get("outcome")?.text()?.to_string();
        let rank = j.get("rank").and_then(Json::count).unwrap_or(0);
        let why = j.get("not_made").and_then(|n| {
            let name = n.get("name").and_then(Json::text)?;
            Some(match n.get("kind").and_then(Json::text) {
                Some(k) if !k.is_empty() && k != name => format!("{k}: {name}"),
                _ => name.to_string(),
            })
        });
        Some(Self {
            built: rank >= 3,
            outcome,
            why,
            volume: j.get("volume").and_then(Json::num),
            faces: j.get("faces").and_then(Json::count),
            edges: j.get("edges").and_then(Json::count),
        })
    }

    fn json(&self) -> Json {
        Json::obj()
            .with("built", self.built)
            .with("outcome", self.outcome.as_str())
            .with("why", self.why.clone())
            .with("volume", self.volume)
            .with("faces", self.faces)
            .with("edges", self.edges)
    }

    fn from_json(j: &Json) -> Option<Self> {
        Some(Self {
            built: j.get("built")?.boolean()?,
            outcome: j.get("outcome")?.text()?.to_string(),
            why: j.get("why").and_then(Json::text).map(str::to_string),
            volume: j.get("volume").and_then(Json::num),
            faces: j.get("faces").and_then(Json::count),
            edges: j.get("edges").and_then(Json::count),
        })
    }

    /// In words: `builds (volume 20.4497, 6 faces)` or `refuses (blend: TooLarge)`.
    #[must_use]
    pub fn words(&self) -> String {
        if self.built {
            let mut parts = Vec::new();
            if let Some(v) = self.volume {
                parts.push(format!("volume {}", num(v)));
            }
            if let Some(f) = self.faces {
                parts.push(format!("{f} faces"));
            }
            if parts.is_empty() {
                "builds".to_string()
            } else {
                format!("builds ({})", parts.join(", "))
            }
        } else {
            format!(
                "refuses ({})",
                self.why.as_deref().unwrap_or(self.outcome.as_str())
            )
        }
    }
}

/// One test point of a case at a publish.
#[derive(Debug, Clone, PartialEq)]
pub struct PointSnap {
    /// Its name.
    pub name: String,
    /// What it stands for.
    pub note: String,
    /// Its proof mode's name.
    pub mode: String,
    /// Every parameter's value, as text.
    pub values: BTreeMap<String, String>,
    /// The row it stands for.
    pub row: Option<String>,
    /// What is expected of scx: "match", "ahead", "known" or "truth" (PF6093).
    pub expect: String,
    /// scx's result, where it was run.
    pub scx: Option<Outcome>,
    /// The pin's result, where it was run.
    pub pin: Option<Outcome>,
    /// Why the point was not run (the program failed, or gave no line).
    pub error: Option<String>,
}

impl PointSnap {
    /// The point's arguments for `scx-lab-pin run`: `k=v` each.
    #[must_use]
    pub fn args(&self) -> String {
        self.values
            .iter()
            .map(|(k, v)| format!("{k}={v}"))
            .collect::<Vec<_>>()
            .join(" ")
    }

    fn json(&self) -> Json {
        let values: BTreeMap<String, Json> = self
            .values
            .iter()
            .map(|(k, v)| (k.clone(), Json::from(v.as_str())))
            .collect();
        Json::obj()
            .with("name", self.name.as_str())
            .with("note", self.note.as_str())
            .with("mode", self.mode.as_str())
            .with("values", values)
            .with("row", self.row.clone())
            .with("expect", self.expect.as_str())
            .with("scx", self.scx.as_ref().map(Outcome::json))
            .with("pin", self.pin.as_ref().map(Outcome::json))
            .with("error", self.error.clone())
    }

    fn from_json(j: &Json) -> Option<Self> {
        let values = match j.get("values")? {
            Json::Obj(m) => m
                .iter()
                .map(|(k, v)| Some((k.clone(), v.text()?.to_string())))
                .collect::<Option<BTreeMap<_, _>>>()?,
            _ => return None,
        };
        Some(Self {
            name: j.get("name")?.text()?.to_string(),
            note: text_or_empty(j, "note"),
            mode: text_or_empty(j, "mode"),
            values,
            row: j.get("row").and_then(Json::text).map(str::to_string),
            expect: text_or_empty(j, "expect"),
            scx: j.get("scx").and_then(Outcome::from_json),
            pin: j.get("pin").and_then(Outcome::from_json),
            error: j.get("error").and_then(Json::text).map(str::to_string),
        })
    }
}

/// A parameter of a case at a publish.
#[derive(Debug, Clone, PartialEq)]
pub struct ParamSnap {
    /// Its name.
    pub name: String,
    /// Its default, as text.
    pub default: String,
    /// Its range in words ("0.1 to 1 mm"), empty for a choice.
    pub range: String,
    /// A choice's options, empty for a number.
    pub options: Vec<String>,
}

impl ParamSnap {
    fn words(&self) -> String {
        if self.options.is_empty() {
            format!("{} ({}, default {})", self.name, self.range, self.default)
        } else {
            format!(
                "{} (one of {}; default {})",
                self.name,
                self.options.join(", "),
                self.default
            )
        }
    }

    fn json(&self) -> Json {
        Json::obj()
            .with("name", self.name.as_str())
            .with("default", self.default.as_str())
            .with("range", self.range.as_str())
            .with("options", self.options.clone())
    }

    fn from_json(j: &Json) -> Option<Self> {
        Some(Self {
            name: j.get("name")?.text()?.to_string(),
            default: text_or_empty(j, "default"),
            range: text_or_empty(j, "range"),
            options: texts(j.get("options")),
        })
    }
}

/// A published case at a publish.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct CaseSnap {
    /// Its name.
    pub name: String,
    /// What it builds.
    pub about: String,
    /// Its script's content hash (FNV-1a, 64 bits): a change the parameters do not show.
    pub script: String,
    /// Its parameters, in the order declared.
    pub params: Vec<ParamSnap>,
    /// Its sweeps: name and number of points.
    pub sweeps: Vec<(String, usize)>,
    /// Its gate points, each as `k=v,...`.
    pub gates: Vec<String>,
    /// Its test points.
    pub points: Vec<PointSnap>,
    /// Why the script or its points file could not be read.
    pub error: Option<String>,
}

impl CaseSnap {
    /// The case `name` from its script `source` and its points file's text (if any).
    #[must_use]
    pub fn read(name: &str, source: &str, points: Option<&str>) -> Self {
        let mut snap = Self {
            name: name.to_string(),
            script: fnv(source),
            ..Self::default()
        };
        match load(source, &Point::new()) {
            Ok(case) => {
                snap.about.clone_from(&case.about);
                snap.params = case
                    .params
                    .iter()
                    .map(|p| {
                        let (range, options) = match &p.range {
                            Range::Number { min, max, unit } => {
                                (format!("{} to {} {unit}", num(*min), num(*max)), Vec::new())
                            }
                            Range::Choice(o) => (String::new(), o.clone()),
                        };
                        ParamSnap {
                            name: p.name.clone(),
                            default: p.default.text(),
                            range: range.trim_end().to_string(),
                            options,
                        }
                    })
                    .collect();
                snap.sweeps = case
                    .sweeps
                    .iter()
                    .map(|s| (s.name.clone(), s.size().unwrap_or(usize::MAX)))
                    .collect();
                snap.gates = case.gates.iter().map(sweep::key).collect();
            }
            Err(e) => snap.error = Some(format!("the script does not load: {e}")),
        }
        if let Some(text) = points {
            match PointFile::parse(text) {
                Ok(file) => {
                    snap.points = file
                        .points
                        .iter()
                        .map(|p| PointSnap {
                            name: p.name.clone(),
                            note: p.note.clone(),
                            mode: p.mode.name().to_string(),
                            values: p
                                .values
                                .iter()
                                .map(|(k, v)| (k.clone(), v.text()))
                                .collect(),
                            row: p.row.clone(),
                            expect: p.expect.word().to_string(),
                            scx: None,
                            pin: None,
                            error: None,
                        })
                        .collect();
                }
                Err(e) => {
                    let e = format!("the points file does not read: {e}");
                    snap.error = Some(
                        snap.error
                            .map_or_else(|| e.clone(), |s| format!("{s}; {e}")),
                    );
                }
            }
        }
        snap
    }

    fn json(&self) -> Json {
        let sweeps: Vec<Json> = self
            .sweeps
            .iter()
            .map(|(n, k)| Json::obj().with("name", n.as_str()).with("points", *k))
            .collect();
        Json::obj()
            .with("name", self.name.as_str())
            .with("about", self.about.as_str())
            .with("script", self.script.as_str())
            .with(
                "params",
                self.params.iter().map(ParamSnap::json).collect::<Vec<_>>(),
            )
            .with("sweeps", sweeps)
            .with("gates", self.gates.clone())
            .with(
                "points",
                self.points.iter().map(PointSnap::json).collect::<Vec<_>>(),
            )
            .with("error", self.error.clone())
    }

    fn from_json(j: &Json) -> Option<Self> {
        Some(Self {
            name: j.get("name")?.text()?.to_string(),
            about: text_or_empty(j, "about"),
            script: text_or_empty(j, "script"),
            params: j
                .get("params")?
                .items()
                .iter()
                .map(ParamSnap::from_json)
                .collect::<Option<_>>()?,
            sweeps: j
                .get("sweeps")?
                .items()
                .iter()
                .map(|s| {
                    Some((
                        s.get("name")?.text()?.to_string(),
                        s.get("points")?.count()?,
                    ))
                })
                .collect::<Option<_>>()?,
            gates: texts(j.get("gates")),
            points: j
                .get("points")?
                .items()
                .iter()
                .map(PointSnap::from_json)
                .collect::<Option<_>>()?,
            error: j.get("error").and_then(Json::text).map(str::to_string),
        })
    }
}

/// A row the lab tracks, at a publish.
#[derive(Debug, Clone, PartialEq)]
pub struct RowSnap {
    /// Its status in the task store ("open", "staffed", "done", ...).
    pub status: String,
    /// Its title, shortened.
    pub title: String,
}

/// One publish of the case lab.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Snapshot {
    /// The release number.
    pub release: u64,
    /// The commit published.
    pub sha: String,
    /// The day published (YYYY-MM-DD).
    pub date: String,
    /// Whether the test points' results were recorded.
    pub results: bool,
    /// The published cases, in `published.txt`'s order.
    pub cases: Vec<CaseSnap>,
    /// The rows the lab tracks, by id.
    pub rows: BTreeMap<String, RowSnap>,
    /// The day the rows' status was read, where not the publish's (a backfilled release).
    pub rows_checked: Option<String>,
}

impl Snapshot {
    /// The cases `dir` publishes: `published.txt`'s names, each `NAME.rhai` and (if there)
    /// `NAME.points`.
    ///
    /// # Errors
    ///
    /// `published.txt` or a named script not readable.
    pub fn read_cases(dir: &Path) -> Result<Vec<CaseSnap>, String> {
        let list = std::fs::read_to_string(dir.join("published.txt"))
            .map_err(|e| format!("published.txt: {e}"))?;
        let mut cases = Vec::new();
        for name in published_names(&list) {
            let source = std::fs::read_to_string(dir.join(format!("{name}.rhai")))
                .map_err(|e| format!("{name}.rhai: {e}"))?;
            let points = std::fs::read_to_string(dir.join(format!("{name}.points"))).ok();
            cases.push(CaseSnap::read(name, &source, points.as_deref()));
        }
        Ok(cases)
    }

    /// Fills each test point's results from `dir/CASE/POINT.json`, one `scx-lab-pin run`
    /// line each (a missing or unreadable file records why on the point).
    pub fn attach_results(&mut self, dir: &Path) {
        self.results = true;
        for c in &mut self.cases {
            for p in &mut c.points {
                let file = dir.join(&c.name).join(format!("{}.json", p.name));
                let Ok(text) = std::fs::read_to_string(&file) else {
                    p.error = Some("not run".to_string());
                    continue;
                };
                let line = text.lines().find(|l| l.trim_start().starts_with('{'));
                match line.map(Json::parse) {
                    Some(Ok(j)) => {
                        p.scx = j.get("scx").and_then(Outcome::of_side);
                        p.pin = j.get("pin").and_then(Outcome::of_side);
                        if p.scx.is_none() && p.pin.is_none() {
                            p.error = Some(
                                j.get("error")
                                    .and_then(Json::text)
                                    .unwrap_or("no result")
                                    .to_string(),
                            );
                        }
                    }
                    Some(Err(at)) => p.error = Some(format!("its line does not read (at {at})")),
                    None => {
                        let last = text.lines().last().unwrap_or("no output").trim();
                        p.error = Some(clip(last, 160));
                    }
                }
            }
        }
    }

    /// Reads the rows' status from a tab-separated file: `PFnnnn<TAB>status<TAB>title`.
    pub fn read_rows(&mut self, text: &str) {
        for line in text.lines() {
            let mut f = line.splitn(3, '\t');
            let (Some(id), Some(status)) = (f.next(), f.next()) else {
                continue;
            };
            if row_id(id) {
                self.rows.insert(
                    id.to_string(),
                    RowSnap {
                        status: status.trim().to_string(),
                        title: clip(f.next().unwrap_or("").trim(), 120),
                    },
                );
            }
        }
    }

    /// The test points to run, one line each: `CASE<TAB>POINT<TAB>MODE<TAB>k=v ...`.
    #[must_use]
    pub fn point_lines(&self) -> Vec<String> {
        self.cases
            .iter()
            .flat_map(|c| {
                c.points
                    .iter()
                    .map(|p| format!("{}\t{}\t{}\t{}", c.name, p.name, p.mode, p.args()))
            })
            .collect()
    }

    /// The rows the test points name.
    #[must_use]
    pub fn point_rows(&self) -> BTreeSet<String> {
        self.cases
            .iter()
            .flat_map(|c| c.points.iter().filter_map(|p| p.row.clone()))
            .collect()
    }

    /// The snapshot as one JSON line.
    #[must_use]
    pub fn json(&self) -> Json {
        let rows: BTreeMap<String, Json> = self
            .rows
            .iter()
            .map(|(k, r)| {
                (
                    k.clone(),
                    Json::obj()
                        .with("status", r.status.as_str())
                        .with("title", r.title.as_str()),
                )
            })
            .collect();
        Json::obj()
            .with("version", VERSION)
            .with("release", self.release)
            .with("sha", self.sha.as_str())
            .with("date", self.date.as_str())
            .with("results", self.results)
            .with(
                "cases",
                self.cases.iter().map(CaseSnap::json).collect::<Vec<_>>(),
            )
            .with("rows", rows)
            .with("rows_checked", self.rows_checked.clone())
    }

    /// A snapshot from its JSON.
    ///
    /// # Errors
    ///
    /// Not JSON, another version, or a part missing.
    pub fn parse(text: &str) -> Result<Self, String> {
        let j = Json::parse(text.trim()).map_err(|at| format!("not JSON (at byte {at})"))?;
        let version = j.get("version").and_then(Json::count);
        if version != Some(VERSION as usize) {
            return Err(format!("snapshot version {version:?}, not {VERSION}"));
        }
        let missing = |what: &str| format!("the snapshot lacks {what}");
        let rows = match j.get("rows") {
            Some(Json::Obj(m)) => m
                .iter()
                .filter_map(|(k, r)| {
                    Some((
                        k.clone(),
                        RowSnap {
                            status: r.get("status")?.text()?.to_string(),
                            title: text_or_empty(r, "title"),
                        },
                    ))
                })
                .collect(),
            _ => BTreeMap::new(),
        };
        Ok(Self {
            release: j
                .get("release")
                .and_then(Json::count)
                .ok_or_else(|| missing("release"))? as u64,
            sha: j
                .get("sha")
                .and_then(Json::text)
                .ok_or_else(|| missing("sha"))?
                .to_string(),
            date: text_or_empty(&j, "date"),
            results: j.get("results").and_then(Json::boolean).unwrap_or(false),
            cases: j
                .get("cases")
                .ok_or_else(|| missing("cases"))?
                .items()
                .iter()
                .map(CaseSnap::from_json)
                .collect::<Option<_>>()
                .ok_or_else(|| missing("a readable case"))?,
            rows,
            rows_checked: j
                .get("rows_checked")
                .and_then(Json::text)
                .map(str::to_string),
        })
    }
}

/// One commit of a publish, with the files it touched.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Commit {
    /// Its short hash.
    pub sha: String,
    /// Its subject line.
    pub subject: String,
    /// The files it touched (those under the lab's paths).
    pub files: Vec<String>,
}

/// The commits of `git log --no-merges --name-only --format='commit %h%x09%s' A..B -- PATHS`.
#[must_use]
pub fn parse_log(text: &str) -> Vec<Commit> {
    let mut out: Vec<Commit> = Vec::new();
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("commit ") {
            let (sha, subject) = rest.split_once('\t').unwrap_or((rest, ""));
            out.push(Commit {
                sha: sha.trim().to_string(),
                subject: subject.trim().to_string(),
                files: Vec::new(),
            });
        } else if let Some(c) = out.last_mut()
            && !line.trim().is_empty()
        {
            c.files.push(line.trim().to_string());
        }
    }
    out
}

/// The groups the commits are listed under, in order: a commit goes under the first group
/// whose path it touched.
const GROUPS: [(&str, &str); 4] = [
    (
        "crates/scx-lab-view/",
        "The viewer (the page and the Windows program)",
    ),
    (
        "crates/scx-lab-pin/",
        "The solidcore side (the pin comparison)",
    ),
    ("crates/scx-lab/cases/", "Case files"),
    ("crates/scx-lab/", "The lab (scripts, runs and checks)"),
];

/// One release's notes.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Entry {
    /// The release number.
    pub release: u64,
    /// The commit published.
    pub sha: String,
    /// The day published.
    pub date: String,
    /// The release compared against, where there is one.
    pub since: Option<(u64, String)>,
    /// Cases added, removed or changed.
    pub cases: Vec<String>,
    /// How the results were compared (or why not).
    pub results: String,
    /// scx's results that moved.
    pub scx: Vec<String>,
    /// The pin's results that moved.
    pub pin: Vec<String>,
    /// Rows opened or closed.
    pub rows: Vec<String>,
    /// The publish's commits, by group.
    pub changes: Vec<(String, Vec<String>)>,
}

/// The notes of `new` against the release before it (`old`), with the publish's commits.
#[must_use]
pub fn entry(old: Option<&Snapshot>, new: &Snapshot, log: &[Commit]) -> Entry {
    let mut e = Entry {
        release: new.release,
        sha: new.sha.clone(),
        date: new.date.clone(),
        since: old.map(|o| (o.release, o.sha.clone())),
        ..Entry::default()
    };
    case_changes(old, new, &mut e.cases);
    results(old, new, &mut e);
    rows(old, new, log, &mut e.rows);
    for (prefix, title) in GROUPS {
        let lines: Vec<String> = log
            .iter()
            .filter(|c| group_of(c) == Some(prefix))
            .map(|c| format!("{} ({})", c.subject, c.sha))
            .collect();
        if !lines.is_empty() {
            e.changes.push((title.to_string(), lines));
        }
    }
    e
}

/// A commit's group: the one most of its files are under (the first such on a tie).
fn group_of(c: &Commit) -> Option<&'static str> {
    let mut best: Option<(&'static str, usize)> = None;
    for (prefix, _) in GROUPS {
        // a file counts under the first group it falls in (cases before the lab)
        let n = c
            .files
            .iter()
            .filter(|f| GROUPS.iter().find(|(p, _)| f.starts_with(p)).map(|g| g.0) == Some(prefix))
            .count();
        if n > 0 && best.is_none_or(|(_, m)| n > m) {
            best = Some((prefix, n));
        }
    }
    best.map(|(p, _)| p)
}

fn case_changes(old: Option<&Snapshot>, new: &Snapshot, out: &mut Vec<String>) {
    let before: BTreeMap<&str, &CaseSnap> = old.map_or_else(BTreeMap::new, |o| {
        o.cases.iter().map(|c| (c.name.as_str(), c)).collect()
    });
    for c in &new.cases {
        let Some(b) = before.get(c.name.as_str()) else {
            let params: Vec<String> = c.params.iter().map(ParamSnap::words).collect();
            let mut s = format!("New case {}", c.name);
            if !c.about.is_empty() {
                let _ = write!(s, ": {}", c.about);
            }
            if !params.is_empty() {
                let _ = write!(s, ". Parameters: {}", params.join("; "));
            }
            let _ = write!(s, ". {} test points.", c.points.len());
            out.push(s);
            continue;
        };
        let mut what = Vec::new();
        case_diff(
            b,
            c,
            new.results && old.is_some_and(|o| o.results),
            &mut what,
        );
        if what.is_empty() && b.script != c.script {
            what.push("its script changed (the parameters, sweeps and points did not)".into());
        }
        for w in what {
            out.push(format!("{}: {w}", c.name));
        }
    }
    let now: BTreeSet<&str> = new.cases.iter().map(|c| c.name.as_str()).collect();
    for name in before.keys() {
        if !now.contains(name) {
            out.push(format!("Case {name} is no longer published."));
        }
    }
}

fn case_diff(b: &CaseSnap, c: &CaseSnap, results: bool, what: &mut Vec<String>) {
    if let Some(err) = &c.error
        && b.error.as_ref() != Some(err)
    {
        what.push(format!("cannot be read: {err}"));
    }
    if b.about != c.about && !c.about.is_empty() {
        what.push(format!("now described as \"{}\"", c.about));
    }
    let bp: BTreeMap<&str, &ParamSnap> = b.params.iter().map(|p| (p.name.as_str(), p)).collect();
    let cp: BTreeMap<&str, &ParamSnap> = c.params.iter().map(|p| (p.name.as_str(), p)).collect();
    for p in &c.params {
        match bp.get(p.name.as_str()) {
            None => what.push(format!(
                "new {} {}",
                if p.options.is_empty() {
                    "parameter"
                } else {
                    "choice"
                },
                p.words()
            )),
            Some(q) => {
                if q.range != p.range && p.options.is_empty() {
                    what.push(format!(
                        "parameter {}: range {} -> {}",
                        p.name, q.range, p.range
                    ));
                }
                let added: Vec<&str> = p
                    .options
                    .iter()
                    .filter(|o| !q.options.contains(o))
                    .map(String::as_str)
                    .collect();
                let gone: Vec<&str> = q
                    .options
                    .iter()
                    .filter(|o| !p.options.contains(o))
                    .map(String::as_str)
                    .collect();
                if !added.is_empty() {
                    what.push(format!(
                        "choice {}: new option{} {}",
                        p.name,
                        plural(added.len()),
                        added.join(", ")
                    ));
                }
                if !gone.is_empty() {
                    what.push(format!(
                        "choice {}: option{} {} removed",
                        p.name,
                        plural(gone.len()),
                        gone.join(", ")
                    ));
                }
                if q.default != p.default {
                    what.push(format!(
                        "{} now defaults to {} (was {})",
                        p.name, p.default, q.default
                    ));
                }
            }
        }
    }
    for p in &b.params {
        if !cp.contains_key(p.name.as_str()) {
            what.push(format!("parameter {} removed", p.name));
        }
    }
    let bs: BTreeMap<&str, usize> = b.sweeps.iter().map(|(n, k)| (n.as_str(), *k)).collect();
    let cs: BTreeMap<&str, usize> = c.sweeps.iter().map(|(n, k)| (n.as_str(), *k)).collect();
    for (n, k) in &cs {
        match bs.get(n) {
            None => what.push(format!("new sweep {n} ({k} points)")),
            Some(j) if j != k => what.push(format!("sweep {n}: {j} -> {k} points")),
            Some(_) => {}
        }
    }
    for n in bs.keys() {
        if !cs.contains_key(n) {
            what.push(format!("sweep {n} removed"));
        }
    }
    for g in &c.gates {
        if !b.gates.contains(g) {
            what.push(format!("new gate point {g}"));
        }
    }
    for g in &b.gates {
        if !c.gates.contains(g) {
            what.push(format!("gate point {g} removed"));
        }
    }
    let bt: BTreeMap<&str, &PointSnap> = b.points.iter().map(|p| (p.name.as_str(), p)).collect();
    for p in &c.points {
        let row = p
            .row
            .as_ref()
            .map_or_else(String::new, |r| format!(" [{r}]"));
        match bt.get(p.name.as_str()) {
            None => {
                let mut s = format!("new test point {}", p.name);
                if !p.note.is_empty() {
                    let _ = write!(s, " ({})", p.note.trim_end_matches('.'));
                }
                let _ = write!(s, ", expected to {}{row}", expect_words(&p.expect));
                if results && let (Some(x), Some(y)) = (&p.scx, &p.pin) {
                    let _ = write!(s, "; scx {}, the pin {}", x.words(), y.words());
                }
                what.push(s);
            }
            Some(q) => {
                // a parameter added or removed is the case's change, said once above; a
                // value moved is the point's
                let moved = value_moves(q, p);
                if !moved.is_empty() {
                    what.push(format!("test point {} moved: {}", p.name, moved.join(", ")));
                }
                if q.expect != p.expect {
                    let why = match (q.expect.as_str(), p.expect.as_str()) {
                        ("known", "match") => " (fixed: scx now matches the pin)",
                        ("known", "ahead") => " (fixed: scx now builds where the pin does not)",
                        // a fix only where the run before missed it: scx's body unchanged
                        // (as keep_edges', PF6093) is a derived expectation recorded
                        ("known", "truth") if same_body(q.scx.as_ref(), p.scx.as_ref()) => {
                            " (a derived expectation recorded: scx built it already)"
                        }
                        ("known", "truth") => {
                            " (fixed: scx now builds the derived truth the pin misses)"
                        }
                        (_, "known") => " (a known failure)",
                        _ => "",
                    };
                    what.push(format!(
                        "test point {}: expected to {} -> {}{why}{row}",
                        p.name,
                        expect_words(&q.expect),
                        expect_words(&p.expect)
                    ));
                }
            }
        }
    }
    let ct: BTreeSet<&str> = c.points.iter().map(|p| p.name.as_str()).collect();
    for p in &b.points {
        if !ct.contains(p.name.as_str()) {
            what.push(format!("test point {} removed", p.name));
        }
    }
}

/// The values a test point moved, `k old -> new` each, over the parameters both releases have.
fn value_moves(old: &PointSnap, new: &PointSnap) -> Vec<String> {
    new.values
        .iter()
        .filter_map(|(k, v)| {
            let w = old.values.get(k)?;
            (w != v).then(|| format!("{k} {w} -> {v}"))
        })
        .collect()
}

fn results(old: Option<&Snapshot>, new: &Snapshot, e: &mut Entry) {
    let points = new.cases.iter().map(|c| c.points.len()).sum::<usize>();
    if !new.results {
        e.results = "Results not recorded for this release.".to_string();
        return;
    }
    let built = |side: fn(&PointSnap) -> Option<&Outcome>| {
        new.cases
            .iter()
            .flat_map(|c| &c.points)
            .filter(|p| side(p).is_some_and(|o| o.built))
            .count()
    };
    let not_run = new
        .cases
        .iter()
        .flat_map(|c| &c.points)
        .filter(|p| p.error.is_some())
        .count();
    let mut summary = format!(
        "{points} test points run: scx builds {}, the pin builds {}.",
        built(|p| p.scx.as_ref()),
        built(|p| p.pin.as_ref())
    );
    if not_run > 0 {
        let _ = write!(summary, " {not_run} could not be run.");
    }
    match old {
        Some(o) if o.results => {
            let before: BTreeMap<(&str, &str), &PointSnap> = o
                .cases
                .iter()
                .flat_map(|c| {
                    c.points
                        .iter()
                        .map(|p| ((c.name.as_str(), p.name.as_str()), p))
                })
                .collect();
            for c in &new.cases {
                for p in &c.points {
                    let Some(q) = before.get(&(c.name.as_str(), p.name.as_str())) else {
                        continue;
                    };
                    let at = format!("{} / {}", c.name, p.name);
                    let moved = if value_moves(q, p).is_empty() {
                        ""
                    } else {
                        " (the point itself moved)"
                    };
                    if let Some(s) = moved_words(q.scx.as_ref(), p.scx.as_ref()) {
                        e.scx.push(format!("{at}: {s}{moved}"));
                    }
                    if let Some(s) = moved_words(q.pin.as_ref(), p.pin.as_ref()) {
                        e.pin.push(format!("{at}: {s}{moved}"));
                    }
                }
            }
            if e.scx.is_empty() && e.pin.is_empty() {
                let _ = write!(summary, " No result moved since r{}.", o.release);
            }
        }
        Some(o) => {
            let _ = write!(
                summary,
                " r{} has no recorded results, so nothing is compared.",
                o.release
            );
        }
        None => {}
    }
    e.results = summary;
}

/// How one side's result moved between two publishes, in words; `None` when it did not.
/// Both runs built, the same faces and edges and the same volume to 1e-9 of it.
fn same_body(old: Option<&Outcome>, new: Option<&Outcome>) -> bool {
    match (old, new) {
        (Some(o), Some(n)) => {
            o.built
                && n.built
                && o.faces == n.faces
                && o.edges == n.edges
                && o.volume
                    .zip(n.volume)
                    .is_some_and(|(a, b)| (a - b).abs() <= 1e-9 * a.abs().max(b.abs()))
        }
        _ => false,
    }
}

fn moved_words(old: Option<&Outcome>, new: Option<&Outcome>) -> Option<String> {
    let (o, n) = (old?, new?);
    match (o.built, n.built) {
        (false, true) | (true, false) => Some(format!("now {} (was: {})", n.words(), o.words())),
        (false, false) => (o.why != n.why || o.outcome != n.outcome)
            .then(|| format!("refuses differently: {} -> {}", o.words(), n.words())),
        (true, true) => {
            let mut parts = Vec::new();
            if let (Some(a), Some(b)) = (o.volume, n.volume)
                && (a - b).abs() > VOLUME_MOVE * a.abs().max(b.abs()).max(1e-12)
            {
                let (x, y) = if num(a) == num(b) {
                    (format!("{a:.10}"), format!("{b:.10}"))
                } else {
                    (num(a), num(b))
                };
                parts.push(format!("volume {x} -> {y}"));
            }
            if let (Some(a), Some(b)) = (o.faces, n.faces)
                && a != b
            {
                parts.push(format!("faces {a} -> {b}"));
            }
            if let (Some(a), Some(b)) = (o.edges, n.edges)
                && a != b
            {
                parts.push(format!("edges {a} -> {b}"));
            }
            (!parts.is_empty()).then(|| format!("still builds; {}", parts.join(", ")))
        }
    }
}

fn rows(old: Option<&Snapshot>, new: &Snapshot, log: &[Commit], out: &mut Vec<String>) {
    let in_log: BTreeSet<String> = log.iter().flat_map(|c| row_ids(&c.subject)).collect();
    let before = old.map(|o| &o.rows);
    let as_of = new
        .rows_checked
        .as_ref()
        .filter(|d| **d != new.date)
        .map_or_else(String::new, |d| format!(" (status as of {d})"));
    for (id, r) in &new.rows {
        let title = if r.title.is_empty() {
            String::new()
        } else {
            format!(": {}", r.title)
        };
        let was = before.and_then(|b| b.get(id));
        let line = match was {
            Some(w) if w.status != r.status => {
                let verb = if closed(&r.status) && !closed(&w.status) {
                    "closed"
                } else if !closed(&r.status) && closed(&w.status) {
                    "reopened"
                } else {
                    "moved"
                };
                Some(format!(
                    "{verb} [{id}] ({} -> {}){title}",
                    w.status, r.status
                ))
            }
            None if old.is_some_and(|o| !o.rows.is_empty()) || in_log.contains(id) => {
                // a backfilled release knows only today's status: it names the row
                let verb = if !as_of.is_empty() {
                    "named"
                } else if closed(&r.status) {
                    "closed"
                } else if in_log.contains(id) {
                    "worked on"
                } else {
                    "opened"
                };
                Some(format!("{verb} [{id}] ({}){title}{as_of}", r.status))
            }
            // a row the publish's commits name, its status unchanged: what it worked on
            Some(_) if in_log.contains(id) => {
                let verb = if as_of.is_empty() {
                    "worked on"
                } else {
                    "named"
                };
                Some(format!("{verb} [{id}] ({}){title}{as_of}", r.status))
            }
            Some(_) | None => None,
        };
        out.extend(line);
    }
}

fn closed(status: &str) -> bool {
    matches!(
        status.split_whitespace().next(),
        Some("done" | "closed" | "merged" | "dropped" | "DONE")
    )
}

/// The rows (`PFnnnn`) a text names.
#[must_use]
pub fn row_ids(text: &str) -> BTreeSet<String> {
    let b = text.as_bytes();
    let mut out = BTreeSet::new();
    let mut i = 0;
    while let Some(at) = text.get(i..).and_then(|t| t.find("PF")) {
        let start = i + at;
        let digits = b
            .get(start + 2..)
            .unwrap_or(&[])
            .iter()
            .take_while(|c| c.is_ascii_digit())
            .count();
        let before_ok = start == 0 || b.get(start - 1).is_some_and(|c| !c.is_ascii_alphanumeric());
        if digits > 0 && digits <= 9 && before_ok {
            out.extend(text.get(start..start + 2 + digits).map(str::to_string));
        }
        i = start + 2;
    }
    out
}

impl Entry {
    /// The entry as an HTML section.
    #[must_use]
    pub fn html(&self) -> String {
        let mut h = String::new();
        let _ = write!(
            h,
            "<section id=\"r{r}\">\n<h2>Release r{r} <span class=\"meta\">{} · scx {}",
            esc(&self.date),
            esc(short(&self.sha)),
            r = self.release
        );
        if let Some((r, sha)) = &self.since {
            let _ = write!(h, " · since r{r} ({})", esc(short(sha)));
        }
        h.push_str("</span></h2>\n");
        list(&mut h, "Cases", &self.cases, "No case added or changed.");
        let _ = writeln!(h, "<h3>Results</h3>\n<p>{}</p>", rich(&self.results));
        if !self.scx.is_empty() {
            list(&mut h, "On scx", &self.scx, "");
        }
        if !self.pin.is_empty() {
            list(&mut h, "On the pin (solidcore)", &self.pin, "");
        }
        list(
            &mut h,
            "Rows",
            &self.rows,
            "No row the lab tracks opened or closed.",
        );
        h.push_str("<h3>Changes</h3>\n");
        if self.changes.is_empty() {
            h.push_str("<p class=\"none\">No change to the lab's code or cases.</p>\n");
        }
        for (title, lines) in &self.changes {
            let _ = writeln!(h, "<h4>{}</h4>", esc(title));
            ul(&mut h, lines);
        }
        h.push_str("</section>\n");
        h
    }
}

fn list(h: &mut String, title: &str, items: &[String], none: &str) {
    let _ = writeln!(h, "<h3>{}</h3>", esc(title));
    if items.is_empty() {
        let _ = writeln!(h, "<p class=\"none\">{}</p>", esc(none));
    } else {
        ul(h, items);
    }
}

fn ul(h: &mut String, items: &[String]) {
    h.push_str("<ul>\n");
    for i in items {
        let _ = writeln!(h, "<li>{}</li>", rich(i));
    }
    h.push_str("</ul>\n");
}

/// The page: every entry (`(release, section)`), newest first.
#[must_use]
pub fn page(entries: &[(u64, String)]) -> String {
    let mut sorted: Vec<&(u64, String)> = entries.iter().collect();
    sorted.sort_by_key(|a| std::cmp::Reverse(a.0));
    let mut h = String::from(
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n\
         <meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n\
         <title>scx case lab: release notes</title>\n<style>\n\
         body { font: 15px/1.5 system-ui, sans-serif; max-width: 60em; margin: 2em auto; padding: 0 1em; color: #1d2329; background: #f7f8fa; }\n\
         h1 { font-size: 1.6em; } h2 { margin-top: 2em; border-bottom: 1px solid #ccd; padding-bottom: .2em; }\n\
         h3 { font-size: 1.05em; margin-bottom: .2em; } h4 { font-size: .95em; margin: .6em 0 .1em; color: #445; }\n\
         .meta { font-weight: normal; font-size: .7em; color: #667; } .none { color: #889; }\n\
         .row { font-family: ui-monospace, monospace; background: #e6ebf2; padding: 0 .2em; border-radius: 3px; }\n\
         ul { margin-top: .2em; } li { margin: .15em 0; }\n\
         </style>\n</head>\n<body>\n<p><a href=\"./\">&larr; the case lab</a></p>\n\
         <h1>scx case lab: release notes</h1>\n\
         <p>What changed from one publish of the lab to the next, newest first: the cases, \
         the results of every test point on scx and on the pin (solidcore), the rows the lab \
         tracks, and the changes to the viewer and the lab. Written by each publish from its \
         own diff. Row numbers are in brackets.</p>\n",
    );
    if !sorted.is_empty() {
        h.push_str("<p>");
        let links: Vec<String> = sorted
            .iter()
            .map(|(r, _)| format!("<a href=\"#r{r}\">r{r}</a>"))
            .collect();
        h.push_str(&links.join(" · "));
        h.push_str("</p>\n");
    }
    for (_, s) in sorted {
        h.push_str(s);
    }
    h.push_str("</body>\n</html>\n");
    h
}

/// HTML-escaped text with each row (`[PFnnnn]`) marked.
fn rich(s: &str) -> String {
    let e = esc(s);
    let mut out = String::with_capacity(e.len());
    let mut rest = e.as_str();
    while let Some(at) = rest.find("[PF") {
        let (head, tail) = rest.split_at(at);
        out.push_str(head);
        match tail.find(']') {
            Some(end) if row_id(tail.get(1..end).unwrap_or("")) => {
                let _ = write!(
                    out,
                    "<span class=\"row\">{}</span>",
                    tail.get(..=end).unwrap_or("")
                );
                rest = tail.get(end + 1..).unwrap_or("");
            }
            _ => {
                out.push('[');
                rest = tail.get(1..).unwrap_or("");
            }
        }
    }
    out.push_str(rest);
    out
}

/// `s` with `& < > "` escaped.
#[must_use]
pub fn esc(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            c => out.push(c),
        }
    }
    out
}

/// The names a `published.txt` lists.
#[must_use]
pub fn published_names(list: &str) -> Vec<&str> {
    list.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .collect()
}

fn row_id(s: &str) -> bool {
    s.strip_prefix("PF")
        .is_some_and(|d| !d.is_empty() && d.len() <= 9 && d.bytes().all(|b| b.is_ascii_digit()))
}

fn expect_words(e: &str) -> &str {
    match e {
        "match" => "match the pin",
        "ahead" => "build where the pin does not",
        "known" => "fail (a known failure)",
        "truth" => "build the derived truth (the pin misses it, docs/12)",
        e => e,
    }
}

fn plural(n: usize) -> &'static str {
    if n == 1 { "" } else { "s" }
}

fn short(sha: &str) -> &str {
    sha.get(..10).unwrap_or(sha)
}

fn clip(s: &str, most: usize) -> String {
    if s.chars().count() <= most {
        s.to_string()
    } else {
        let mut t: String = s.chars().take(most).collect();
        t.push_str("...");
        t
    }
}

fn text_or_empty(j: &Json, key: &str) -> String {
    j.get(key).and_then(Json::text).unwrap_or("").to_string()
}

fn texts(j: Option<&Json>) -> Vec<String> {
    j.map_or_else(Vec::new, |a| {
        a.items()
            .iter()
            .filter_map(|x| x.text().map(str::to_string))
            .collect()
    })
}

/// `x` in at most 6 decimals, trailing zeros dropped; a value under 1e-3 in 4 significant
/// digits.
#[must_use]
pub fn num(x: f64) -> String {
    if !x.is_finite() {
        return format!("{x}");
    }
    if x != 0.0 && x.abs() < 1e-3 {
        return format!("{x:.3e}");
    }
    let s = format!("{x:.6}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" {
        "0".to_string()
    } else {
        s.to_string()
    }
}

/// FNV-1a, 64 bits, as 16 hex digits: a script's content, the same on every machine.
fn fnv(s: &str) -> String {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in s.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    format!("{h:016x}")
}
