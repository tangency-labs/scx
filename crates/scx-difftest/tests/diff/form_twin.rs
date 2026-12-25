// Written for solidcorex. Apache-2.0.
//! The form-twin pass (row PF4726): a corpus call rerun on the NURBS twins of its input
//! bodies ([`scx_bodyq::nurbs_twin`]: every analytic and procedural face rewritten as its
//! exact NURBS image, in the same uv), judged against the call on the bodies as recorded.
//!
//! A twin is the same point set, so the operation should give the same result. Each call
//! the base run builds lands one line in its corpus's count file, `key outcome detail`:
//!
//! - `held`: the twin's result builds, checks as the base's does (Full check, and the
//!   contract for a solid), and its volume and area agree with the base's within the bands
//!   of the two bodies' recorded accuracy ([`relations::agree`], no slack);
//! - `held faces <a>-><b>` (or `edges`): the same, with another face or edge count; a count
//!   change is recorded, never failed;
//! - `differs <what>`: built and valid, but the volume or area is off the base's;
//! - `invalid <finding>`: the twin's result fails the Full check or the contract where the
//!   base's passes; `invalid and differs <what>; <finding>` where its size, measured all the
//!   same, is off the base's too; `invalid unmeasured <why>` where one of the two sizes cannot be
//!   read, so nothing is known of the twin's;
//! - `refuses <cause>`: the twin's call refuses (or fails, or panics) where the base builds;
//! - `unmade <cause>`: no twin of an input could be made.
//!
//! Calls the base run does not build are not lines: nothing to compare. The test fails when
//! a call lands at a lower rank than its count line records (`held` 4, `differs` 2,
//! `invalid` 1, `refuses` and `unmade` 0); a call with no line yet is taken as `held`, so a new
//! failure fails. A twin measured at the wrong size is a silent wrong body, so it fails whatever its
//! line records, a wrong size too, unless a `# differs PFnnnn: key...` line of the count file names
//! its row ([`wrong_sizes`]); the names and the recorded wrong sizes are the same calls. It fails too when a recorded call gives no line at
//! all, because its input is gone, its body does not open or its base run no longer builds, unless
//! `form_twin_retired.txt` names it with a reason ([`gate`]).
//! `SCX_BLESS_FORM_TWIN=1` rewrites the files (a whole pass only, never on a merge gate), and is
//! refused the same wrong sizes ([`rewritten`]). Each pass
//! reruns every built call twice over (base and twin), so CI runs them in an opt-in job of
//! their own (`form-twin`, on branches with `form-twin` in the name), each in parts
//! (`SCX_FORM_TWIN_SHARD=i/n`). A call past [`CALL_LIMIT`] of wall time is stopped and lands
//! `stopped` (rank 0), so one call that will not end cannot hold a pass; a twin found at the wrong
//! size before it was stopped keeps that outcome, with the limit said after it ([`settled`]).

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch};
use scx_num::budget::Stop;
use scx_testkit::relations;

/// The bless switch of every form-twin count file.
pub const BLESS: &str = "SCX_BLESS_FORM_TWIN";

/// The NURBS twins of `bodies`, in order, and the face counts rewritten and kept, or why
/// one could not be made.
///
/// # Errors
///
/// The first twin's refusal, as text.
pub fn twins(bodies: &[Brep]) -> Result<(Vec<Brep>, usize, usize), String> {
    let mut out = Vec::with_capacity(bodies.len());
    let (mut rewritten, mut kept) = (0, 0);
    for b in bodies {
        let t = scx_bodyq::nurbs_twin(b, &[]).map_err(|e| e.to_string())?;
        rewritten += t.rewritten.len();
        kept += t
            .kept
            .iter()
            .filter(|(_, k)| *k != scx_bodyq::Kept::Nurbs)
            .count();
        out.push(t.body);
    }
    Ok((out, rewritten, kept))
}

/// Whether `body` passes the Full check under Prove with no finding and nothing undecided,
/// and, with a solid region, the contract.
///
/// # Errors
///
/// The first finding, as text.
pub fn full(body: &Brep, stop: &Stop) -> Result<(), String> {
    if body.faces().next().is_none() {
        return Ok(());
    }
    let doc = scx_brep::Document::with_resolution(body.resolution());
    let settings = crate::proofs::settings(u64::MAX).with_proofs(Proofs::Prove);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    let f = scx_check::check(body, &mut cx, scx_check::Scope::Full)
        .map_err(|e| format!("check {e:?}"))?;
    if let Some(x) = f.list.first() {
        return Err(format!("{} findings, first {x:?}", f.list.len()));
    }
    if let Some(x) = f.undecided.first() {
        return Err(format!("{} undecided, first {x:?}", f.undecided.len()));
    }
    if body.regions().any(scx_brep::Region::is_solid) {
        scx_check::contract(body, &mut cx, scx_check::Contacts::Radial)
            .map_err(|e| format!("contract {e:?}"))?;
    }
    Ok(())
}

/// One call's line: its outcome and detail, and its rank.
#[derive(Debug, Clone)]
pub struct Line {
    /// `outcome detail`.
    pub text: String,
    /// Higher is better (module docs).
    pub rank: u8,
}

fn line(rank: u8, text: String) -> Line {
    Line {
        text: one_line(&text),
        rank,
    }
}

/// `s` on one line, cut to a readable length.
fn one_line(s: &str) -> String {
    let s: String = s.split_whitespace().collect::<Vec<_>>().join(" ");
    if s.chars().count() > 200 {
        s.chars().take(200).collect::<String>() + "..."
    } else {
        s
    }
}

/// `f`, or its panic as an `Err`.
pub fn guarded<T>(f: impl FnOnce() -> Result<T, String>) -> Result<T, String> {
    catch_unwind(AssertUnwindSafe(f)).unwrap_or_else(|p| {
        Err(format!(
            "panicked: {}",
            p.downcast_ref::<String>()
                .cloned()
                .or_else(|| p.downcast_ref::<&str>().map(|s| (*s).to_owned()))
                .unwrap_or_default()
        ))
    })
}

/// The line of the call `key` on `inputs`, with `run` the call on any inputs under a stop
/// flag (module docs): the base run on `inputs`, then the run on their twins. Both runs and their checks share one flag, which `watch` sets
/// when the call outlives its limit; such a call lands `stopped`, or keeps its wrong size
/// ([`settled`]).
///
/// # Errors
///
/// Why there is no line: the base does not build.
#[allow(clippy::disallowed_types)] // the wall clock only stops a call that will not end (`stopped`, never a result) and times the log line
pub fn judge(
    key: &str,
    inputs: &[Brep],
    run: impl Fn(&[Brep], &Stop) -> Result<Brep, String>,
    watch: &Watch,
) -> Result<Line, String> {
    let stop = watch.start(key);
    let started = Instant::now();
    let l = judge_under(inputs, &run, &stop);
    watch.end(&stop);
    let l = settled(l, &stop, watch.limit);
    if let Ok(l) = &l {
        eprintln!(
            "form twin {key} {} [{} ms]",
            l.text,
            started.elapsed().as_millis()
        );
    }
    l
}

/// The line of a call that ended as `l`: `stopped` when its flag is set, whatever it came to, but
/// for a twin already measured at the wrong size. The flag may be set during the measurement or
/// after it, which takes nothing from what was measured: that line keeps its outcome and its rank,
/// and says the limit after them, so [`wrong_sizes`] sees it.
fn settled(l: Result<Line, String>, stop: &Stop, limit: Duration) -> Result<Line, String> {
    if !stop.is_set() {
        return l;
    }
    let late = format!("stopped after {} s (wall limit)", limit.as_secs());
    Ok(match l {
        Ok(l) if is_off(&l.text) => Line {
            text: format!("{}; {late}", l.text),
            rank: l.rank,
        },
        _ => line(0, late),
    })
}

/// How the line of an invalid twin of the wrong size begins.
const INVALID_AND_OFF: &str = "invalid and differs";

/// Whether an outcome says that the twin's size was measured and is off the base's.
fn is_off(text: &str) -> bool {
    text.starts_with("differs ") || text.starts_with(INVALID_AND_OFF)
}

fn judge_under(
    inputs: &[Brep],
    run: &impl Fn(&[Brep], &Stop) -> Result<Brep, String>,
    stop: &Stop,
) -> Result<Line, String> {
    let base =
        guarded(|| run(inputs, stop)).map_err(|e| format!("the base run does not build: {e}"))?;
    let (twin_inputs, rewritten, kept) = match guarded(|| twins(inputs)) {
        Ok(t) => t,
        Err(e) => return Ok(line(0, format!("unmade {e}"))),
    };
    if rewritten == 0 {
        return Ok(line(
            4,
            format!("held nothing to rewrite (kept {kept} faces)"),
        ));
    }
    let twin = match guarded(|| run(&twin_inputs, stop)) {
        Ok(b) => b,
        Err(e) => return Ok(line(0, format!("refuses {e}"))),
    };
    let base_full = guarded(|| full(&base, stop));
    let twin_full = guarded(|| full(&twin, stop));
    if let (Ok(()), Err(e)) = (&base_full, &twin_full) {
        // a wrong size beside the finding is said: an undecided pair alone would hide it
        let sizes = guarded(|| Ok((relations::measure(&base)?, relations::measure(&twin)?)));
        let off = sizes
            .ok()
            .and_then(|(a, b)| relations::agree(&a, &b, 0.0, false).err());
        return Ok(line(
            1,
            off.map_or_else(
                || format!("invalid {e}"),
                |off| format!("{INVALID_AND_OFF} {off}; {e}"),
            ),
        ));
    }
    let counts = |b: &Brep| (b.faces().len(), b.edges().len());
    let ((fa, ea), (fb, eb)) = (counts(&base), counts(&twin));
    let mut note = String::new();
    if fa != fb {
        write!(note, " faces {fa}->{fb}").ok();
    }
    if ea != eb {
        write!(note, " edges {ea}->{eb}").ok();
    }
    if kept > 0 {
        write!(note, " (kept {kept} faces)").ok();
    }
    if base_full.is_err() {
        note.push_str(" (base not Full-clean)");
    }
    let measured = guarded(|| Ok((relations::measure(&base)?, relations::measure(&twin)?)));
    match measured {
        Ok((ma, mb)) => match relations::agree(&ma, &mb, 0.0, false) {
            Ok(()) => Ok(line(4, format!("held{note}"))),
            Err(e) => Ok(line(2, format!("differs {e}{note}"))),
        },
        // base not Full-clean, so its measure refused too: the counts are all there is
        Err(e) if base_full.is_err() => Ok(line(4, format!("held unmeasured {e}{note}"))),
        Err(e) => Ok(line(1, format!("invalid unmeasured {e}{note}"))),
    }
}

/// The calls in flight and their stop flags: [`Watch::run`] sets the flag of a call that
/// outlives the limit, so one call that will not end cannot hold a whole pass (it lands
/// `stopped`, a wall-clock outcome to be fixed or listed, never a result).
#[allow(clippy::disallowed_types)] // the wall clock only stops a call that will not end (`stopped`, never a result) and times the log line
pub struct Watch {
    limit: Duration,
    live: Mutex<Vec<(String, Instant, Arc<Stop>)>>,
    done: AtomicBool,
}

#[allow(clippy::disallowed_types)] // the wall clock only stops a call that will not end (`stopped`, never a result) and times the log line
impl Watch {
    /// A watch over calls of at most `limit` each.
    #[must_use]
    pub fn new(limit: Duration) -> Self {
        Self {
            limit,
            live: Mutex::new(Vec::new()),
            done: AtomicBool::new(false),
        }
    }

    /// The flag of a call starting now.
    pub fn start(&self, key: &str) -> Arc<Stop> {
        let stop = Arc::new(Stop::new());
        self.live
            .lock()
            .unwrap()
            .push((key.to_owned(), Instant::now(), Arc::clone(&stop)));
        stop
    }

    /// The call of `stop` has ended.
    pub fn end(&self, stop: &Arc<Stop>) {
        self.live
            .lock()
            .unwrap()
            .retain(|(_, _, s)| !Arc::ptr_eq(s, stop));
    }

    /// Sets the flag of every call past the limit, once a second, until [`Watch::finish`].
    pub fn run(&self) {
        while !self.done.load(Ordering::Relaxed) {
            std::thread::sleep(Duration::from_secs(1));
            for (k, t, s) in self.live.lock().unwrap().iter() {
                if !s.is_set() && t.elapsed() > self.limit {
                    eprintln!(
                        "form twin {k}: past {} s, stopping it",
                        self.limit.as_secs()
                    );
                    s.set();
                }
            }
        }
    }

    /// Ends [`Watch::run`].
    pub fn finish(&self) {
        self.done.store(true, Ordering::Relaxed);
    }
}

/// This run's shard `(i, n)` of a pass, from `SCX_FORM_TWIN_SHARD=i/n` (CI runs each pass in
/// parts); `(0, 1)`, the whole pass, when unset.
///
/// # Panics
///
/// On a value that is not `i/n` with `i < n`.
#[must_use]
pub fn shard() -> (usize, usize) {
    let Ok(v) = std::env::var("SCX_FORM_TWIN_SHARD") else {
        return (0, 1);
    };
    let parsed: Option<(usize, usize)> = v
        .split_once('/')
        .and_then(|(i, n)| Some((i.parse().ok()?, n.parse().ok()?)));
    assert!(
        matches!(parsed, Some((i, n)) if i < n),
        "SCX_FORM_TWIN_SHARD {v}: not i/n with i < n"
    );
    let (i, n) = parsed.unwrap_or((0, 1));
    (i, n)
}

/// The keys `SCX_FORM_TWIN_KEYS` lists (comma-separated), to read a few calls' lines alone.
const KEYS: &str = "SCX_FORM_TWIN_KEYS";

/// One run's share of a pass: the inputs it judges, and every key of the pass, so that
/// [`gate`] knows which recorded calls this run answers for before any is skipped.
pub struct Share<T> {
    /// The inputs of this run, in key order.
    pub items: Vec<(String, T)>,
    /// Every key of the pass; an input's place among them settles its shard.
    all: BTreeSet<String>,
}

impl<T> Share<T> {
    /// The inputs of shard `(i, n)`: every n-th of `keyed`, from the i-th, in key order; of
    /// them only the keys in `only`, where it is given.
    ///
    /// # Errors
    ///
    /// Two inputs with one key, or a key of `only` that no input has.
    fn of(
        mut keyed: Vec<(String, T)>,
        (i, n): (usize, usize),
        only: Option<&BTreeSet<&str>>,
    ) -> Result<Self, String> {
        keyed.sort_by(|a, b| a.0.cmp(&b.0));
        if let Some(w) = keyed.windows(2).find(|w| w[0].0 == w[1].0) {
            return Err(format!("two inputs have the key {}", w[0].0));
        }
        let all: BTreeSet<String> = keyed.iter().map(|(k, _)| k.clone()).collect();
        if let Some(k) = only.and_then(|o| o.iter().find(|k| !all.contains(**k))) {
            return Err(format!("{KEYS}: no input has the key {k:?}"));
        }
        let items = keyed
            .into_iter()
            .enumerate()
            .filter(|(j, _)| j % n == i)
            .map(|(_, x)| x)
            .filter(|(k, _)| only.is_none_or(|o| o.contains(k.as_str())))
            .collect();
        Ok(Self { items, all })
    }
}

/// This run's [`Share`] of the pass over `keyed`: its [`shard`], and the keys
/// `SCX_FORM_TWIN_KEYS` lists where it is set.
///
/// # Panics
///
/// Where [`Share::of`] refuses, or a merge gate chooses keys or blesses ([`gate_ref_allows`]).
pub fn in_shard<T>(keyed: Vec<(String, T)>) -> Share<T> {
    let only = std::env::var(KEYS).ok();
    let git_ref = std::env::var("GITHUB_REF").unwrap_or_default();
    gate_ref_allows(&git_ref, only.is_some(), std::env::var_os(BLESS).is_some()).unwrap();
    let only: Option<BTreeSet<&str>> = only.as_deref().map(|v| v.split(',').collect());
    Share::of(keyed, shard(), only.as_ref()).unwrap()
}

/// A merge gate judges every call of its shard and changes no count file: on its ref, keys may
/// not be chosen, nor the files blessed.
fn gate_ref_allows(git_ref: &str, keys: bool, bless: bool) -> Result<(), String> {
    if git_ref.starts_with("refs/heads/ci/gate-") && (keys || bless) {
        return Err(format!("{KEYS} and {BLESS} are not for a merge gate"));
    }
    Ok(())
}

/// The twins every run of `difftest` judges (row PF8248): bodies that merges lost unseen, the pass
/// being opt-in.
const KEPT: &str = include_str!("form_twin_kept.txt");

/// The inputs of `keyed` that [`KEPT`] lists for the pass `name`.
///
/// # Panics
///
/// Where a listed key is no input's.
pub fn kept_share<T>(name: &str, keyed: Vec<(String, T)>) -> Share<T> {
    let only: BTreeSet<&str> = kept_lines(KEPT, name).unwrap().into_keys().collect();
    Share::of(keyed, (0, 1), Some(&only)).unwrap()
}

/// The lines `pass key outcome` of `text` for the pass `name`, by key.
///
/// # Errors
///
/// A line of another shape, a key listed twice, or one that is not `held` and names no row.
fn kept_lines<'a>(text: &'a str, name: &str) -> Result<BTreeMap<&'a str, &'a str>, String> {
    let mut out = BTreeMap::new();
    for l in text
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
    {
        let mut words = l.splitn(3, ' ');
        let (Some(pass), Some(key), Some(outcome)) = (words.next(), words.next(), words.next())
        else {
            return Err(format!("not `pass key outcome`: {l}"));
        };
        if !["booleans", "fillets"].contains(&pass) {
            return Err(format!("no such pass: {l}"));
        }
        let row = outcome.rsplit_once(' ').map(|(_, row)| row);
        if outcome != "held" && !row.is_some_and(|r| r.starts_with("PF")) {
            return Err(format!("neither held nor under a row: {l}"));
        }
        if pass == name && out.insert(key, outcome).is_some() {
            return Err(format!("listed twice: {l}"));
        }
    }
    Ok(out)
}

/// Judges the twins [`KEPT`] lists for the pass `name`: each lands as its line says. One whose line
/// names a row fails when it is held too, so that its cure flips the line.
///
/// # Panics
///
/// Where one lands otherwise.
pub fn kept(name: &str, rows: &Rows) {
    let wrong = kept_wrong(&kept_lines(KEPT, name).unwrap(), rows);
    assert!(
        wrong.is_empty(),
        "form_twin_kept.txt:\n{}",
        wrong.join("\n")
    );
}

/// The calls of `rows` that do not land as `lines` say.
fn kept_wrong(lines: &BTreeMap<&str, &str>, rows: &Rows) -> Vec<String> {
    let mut wrong = Vec::new();
    for (key, want) in lines {
        let lost = want.rsplit_once(' ').map(|(outcome, _)| outcome);
        match rows.get(*key) {
            Some(Ok(l)) if l.text.starts_with(lost.unwrap_or("held")) => {}
            Some(Ok(l)) if lost.is_some() && l.rank == 4 => {
                wrong.push(format!("{key}: held now, make its line `held` ({want})"));
            }
            Some(Ok(l)) => wrong.push(format!("{key}: {want} -> {}", l.text)),
            Some(Err(why)) => wrong.push(format!("{key}: no line, {why}")),
            None => wrong.push(format!("{key}: not run")),
        }
    }
    wrong
}

#[test]
fn a_kept_twin_lands_as_its_line_says() {
    let text = "# note\nbooleans a held\nbooleans b refuses nurbs PF1\nfillets c held\n";
    let lines = kept_lines(text, "booleans").unwrap();
    assert_eq!(lines.len(), 2);
    let wrong = |rows: &[(&str, &str)]| kept_wrong(&lines, &rows_of(rows)).len();
    assert_eq!(
        wrong(&[("a", "held faces 1->2"), ("b", "refuses nurbs")]),
        0
    );
    assert_eq!(wrong(&[("a", "refuses nurbs"), ("b", "held")]), 2);
    assert_eq!(wrong(&[("a", "held"), ("b", "refuses exhausted")]), 1);
    assert_eq!(wrong(&[("b", "refuses nurbs")]), 1);
    assert!(kept_lines("booleans b refuses nurbs", "booleans").is_err());
    assert!(kept_lines("booleans a held\nbooleans a held", "booleans").is_err());
}

/// A run's calls by key: each one's line, or why it has none.
pub type Rows = BTreeMap<String, Result<Line, String>>;

/// The wall limit of one call (base and twin, with their checks) in a pass.
pub const CALL_LIMIT: Duration = Duration::from_secs(300);

/// Runs `one` on every item of `items` on all cores, with a [`Watch`] of [`CALL_LIMIT`];
/// by key, each call's line or why it has none.
pub fn pass<T: Sync>(
    items: &[(String, T)],
    one: impl Fn(&str, &T, &Watch) -> Result<Line, String> + Sync,
) -> Rows {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let rows: Mutex<Rows> = Mutex::new(BTreeMap::new());
    let watch = Watch::new(CALL_LIMIT);
    let workers = std::thread::available_parallelism().map_or(4, std::num::NonZero::get);
    std::thread::scope(|s| {
        let w = s.spawn(|| watch.run());
        let mut ws = Vec::new();
        for _ in 0..workers {
            ws.push(
                std::thread::Builder::new()
                    .stack_size(256 << 20)
                    .spawn_scoped(s, || {
                        while let Some((key, item)) =
                            items.get(next.fetch_add(1, Ordering::Relaxed))
                        {
                            let l = one(key, item, &watch);
                            rows.lock().unwrap().insert(key.clone(), l);
                        }
                    })
                    .unwrap(),
            );
        }
        for h in ws {
            h.join().unwrap();
        }
        watch.finish();
        w.join().unwrap();
    });
    rows.into_inner().unwrap()
}

/// The rank a count file's outcome text gives, `None` where it is no outcome.
fn rank_of(text: &str) -> Option<u8> {
    match text.split_whitespace().next()? {
        "held" => Some(4),
        "differs" => Some(2),
        "invalid" => Some(1),
        "refuses" | "unmade" | "stopped" => Some(0),
        _ => None,
    }
}

/// The lines of a count file by key, `#` lines left out.
///
/// # Errors
///
/// A line that is not `key outcome detail`, or a key with two lines.
fn recorded_lines(text: &str) -> Result<BTreeMap<&str, &str>, String> {
    let mut out = BTreeMap::new();
    for l in text.lines().filter(|l| !l.starts_with('#')) {
        let Some((k, o)) = l.split_once(' ').filter(|(_, o)| rank_of(o).is_some()) else {
            return Err(format!("not a count line: {l:?}"));
        };
        if out.insert(k, o).is_some() {
            return Err(format!("two count lines for {k}"));
        }
    }
    Ok(out)
}

/// The keys whose wrong size a count file names a row for: its `# differs PFnnnn: key...` lines.
///
/// # Errors
///
/// Such a line without its row or without a key.
fn named_wrong_sizes(text: &str) -> Result<BTreeSet<&str>, String> {
    let mut out = BTreeSet::new();
    for l in text.lines().filter_map(|l| l.strip_prefix("# differs ")) {
        let Some((_, keys)) = l.split_once(": ").filter(|(row, keys)| {
            row.strip_prefix("PF")
                .is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
                && !keys.trim().is_empty()
        }) else {
            return Err(format!("not `# differs PFnnnn: key...`: {l:?}"));
        };
        out.extend(keys.split_whitespace());
    }
    Ok(out)
}

/// The recorded calls that may give no line, of every pass (the file's own head says how).
const RETIRED: &str = include_str!("form_twin_retired.txt");

/// The keys of pass `name` in `text`, [`RETIRED`]'s form: `pass key row reason`.
///
/// # Errors
///
/// A line without its row or its reason.
fn retired_keys<'a>(text: &'a str, name: &str) -> Result<BTreeSet<&'a str>, String> {
    let mut out = BTreeSet::new();
    for l in text.lines().filter(|l| !l.starts_with('#')) {
        let w: Vec<&str> = l.splitn(4, ' ').collect();
        let [pass, key, row, reason] = w[..] else {
            return Err(format!("not `pass key row reason`: {l:?}"));
        };
        if !matches!(pass, "fillets" | "booleans")
            || !row.starts_with("PF")
            || reason.trim().is_empty()
        {
            return Err(format!("not `pass key row reason`: {l:?}"));
        }
        if pass == name && !out.insert(key) {
            return Err(format!("{key} is retired twice"));
        }
    }
    Ok(out)
}

/// What is missing from a run: every recorded key must be an input of the pass, and each that
/// this run was given must have a line, or be retired. A retired key is recorded, and gives no
/// line: one that gives a line again is held to its record, so it leaves the list.
fn missing<T>(
    share: &Share<T>,
    rows: &Rows,
    old: &BTreeMap<&str, &str>,
    retired: &BTreeSet<&str>,
) -> Vec<String> {
    let mut out = Vec::new();
    for (k, o) in old.iter().filter(|(k, _)| !retired.contains(**k)) {
        if !share.all.contains(*k) {
            out.push(format!("{k}: {o} -> no input of the pass has this key"));
        }
    }
    for (k, _) in &share.items {
        let why = match rows.get(k) {
            Some(Ok(l)) => {
                if retired.contains(k.as_str()) {
                    out.push(format!(
                        "{k}: retired, but gives a line again ({}); take it out of form_twin_retired.txt",
                        l.text
                    ));
                }
                continue;
            }
            Some(Err(e)) => e.as_str(),
            None => "it was not run",
        };
        if let Some(o) = old
            .get(k.as_str())
            .filter(|_| !retired.contains(k.as_str()))
        {
            out.push(format!("{k}: {o} -> no line: {}", one_line(why)));
        }
    }
    for k in retired.iter().filter(|k| !old.contains_key(**k)) {
        out.push(format!("{k}: retired, but has no count line"));
    }
    out
}

/// The calls that land lower than their recorded line; one with no line yet is taken as held,
/// so a new failure fails.
fn worse(rows: &Rows, old: &BTreeMap<&str, &str>) -> Vec<String> {
    let mut out = Vec::new();
    for (k, l) in rows {
        let o = old.get(k.as_str()).copied().unwrap_or("held");
        if let Ok(l) = l
            && Some(l.rank) < rank_of(o)
        {
            out.push(format!("{k}: {o} -> {}", l.text));
        }
    }
    out
}

/// The twins measured at the wrong size ([`is_off`]) that no row in `named` is for. The recorded
/// line, given in the message, excuses none of them: not a lower rank, which `differs` passes as an
/// improvement, nor an earlier wrong size, nor its absence. Only a name does.
fn wrong_sizes(rows: &Rows, old: &BTreeMap<&str, &str>, named: &BTreeSet<&str>) -> Vec<String> {
    rows.iter()
        .filter_map(|(k, l)| Some((k.as_str(), l.as_ref().ok()?)))
        .filter(|(k, l)| is_off(&l.text) && !named.contains(k))
        .map(|(k, l)| {
            let o = old.get(k).copied().unwrap_or("no line");
            format!("{k}: {o} -> {} (a wrong size with no row)", l.text)
        })
        .collect()
}

/// The count file `recorded` rewritten from `rows`, a whole pass: its `#` lines, then every call's
/// line, a retired call's as it was.
///
/// # Errors
///
/// What stands against it: the calls `missing` from the run, or its [`wrong_sizes`]. A line written
/// for one of those would be the next run's record of it.
fn rewritten(
    rows: &Rows,
    recorded: &str,
    missing: &[String],
    retired: &BTreeSet<&str>,
) -> Result<String, String> {
    if !missing.is_empty() {
        return Err(format!(
            "recorded calls would be dropped; retire them first:\n{}",
            missing.join("\n")
        ));
    }
    let old = recorded_lines(recorded)?;
    let wrong = wrong_sizes(rows, &old, &named_wrong_sizes(recorded)?);
    if !wrong.is_empty() {
        return Err(format!(
            "twins of the wrong size; name their rows first:\n{}",
            wrong.join("\n")
        ));
    }
    let kept = retired
        .iter()
        .filter_map(|k| Some((*k, old.get(k).copied()?)));
    let all: BTreeMap<&str, &str> = rows
        .iter()
        .filter_map(|(k, l)| Some((k.as_str(), l.as_ref().ok()?.text.as_str())))
        .chain(kept)
        .collect();
    let notes = recorded.lines().filter(|l| l.starts_with('#'));
    Ok(notes
        .map(|l| format!("{l}\n"))
        .chain(all.iter().map(|(k, t)| format!("{k} {t}\n")))
        .collect())
}

/// The gate (module docs): `rows`, the run of `share`, against the count file `recorded` (its
/// text) at `file`, rewritten under [`BLESS`]; the summary of the run, by outcome, then every
/// line that is not `held`.
///
/// # Panics
///
/// When a call lands lower than its recorded line, is one of [`wrong_sizes`], or a recorded call
/// is [`missing`].
pub fn gate<T>(name: &str, share: &Share<T>, rows: &Rows, recorded: &str, file: &str) -> String {
    let lines: BTreeMap<&str, &Line> = rows
        .iter()
        .filter_map(|(k, l)| Some((k.as_str(), l.as_ref().ok()?)))
        .collect();
    let mut by: BTreeMap<&str, usize> = BTreeMap::new();
    let mut counts_moved = 0;
    for l in lines.values() {
        *by.entry(l.text.split_whitespace().next().unwrap_or(""))
            .or_default() += 1;
        if l.text.contains(" faces ") || l.text.contains(" edges ") {
            counts_moved += 1;
        }
    }
    let mut report = format!(
        "form twin {name}: {} of {} calls built on the recorded bodies; {by:?}; {counts_moved} with a face or edge count changed",
        lines.len(),
        share.items.len()
    );
    for (k, l) in &lines {
        if l.rank < 4 || l.text.contains(" faces ") {
            write!(report, "\n  {k} {}", l.text).ok();
        }
    }
    let old = recorded_lines(recorded).unwrap();
    let retired = retired_keys(RETIRED, name).unwrap();
    let missing = missing(share, rows, &old, &retired);
    if std::env::var_os(BLESS).is_some() {
        assert!(
            shard().1 == 1 && std::env::var_os(KEYS).is_none(),
            "bless a whole pass, not a shard or chosen keys"
        );
        let text = rewritten(rows, recorded, &missing, &retired).unwrap();
        std::fs::write(file, text).unwrap();
        return report;
    }
    let mut worse = worse(rows, &old);
    worse.extend(wrong_sizes(
        rows,
        &old,
        &named_wrong_sizes(recorded).unwrap(),
    ));
    assert!(
        worse.is_empty() && missing.is_empty(),
        "{report}\nworse than {file}:\n{}\nmissing from this run of it:\n{}",
        worse.join("\n"),
        missing.join("\n")
    );
    report
}

/// A share of the inputs `keys`, shard `(i, n)`, no key chosen.
#[cfg(test)]
fn share_of(keys: &[&str], shard: (usize, usize)) -> Share<()> {
    let keyed = keys.iter().map(|k| ((*k).to_owned(), ())).collect();
    Share::of(keyed, shard, None).unwrap()
}

/// `text`'s lines as rows; `-` for a call that gave none.
#[cfg(test)]
fn rows_of(text: &[(&str, &str)]) -> Rows {
    let row = |t: &str| match rank_of(t) {
        Some(rank) => Ok(line(rank, t.to_owned())),
        None => Err("the base run does not build: too large".to_owned()),
    };
    text.iter()
        .map(|(k, t)| ((*k).to_owned(), row(t)))
        .collect()
}

/// A recorded call whose input is gone fails every shard, whichever would have run it.
#[test]
fn a_recorded_call_without_an_input_fails() {
    let old = recorded_lines("a held\nb invalid 1 undecided\nc held\n").unwrap();
    for i in 0..2 {
        let share = share_of(&["a", "c"], (i, 2));
        let rows: Rows = share
            .items
            .iter()
            .map(|(k, ())| (k.clone(), Ok(line(4, "held".into()))))
            .collect();
        assert_eq!(
            missing(&share, &rows, &old, &BTreeSet::new()),
            ["b: invalid 1 undecided -> no input of the pass has this key"]
        );
    }
}

/// A recorded call whose replay is skipped, or not run at all, fails in the shard that was
/// given it, and only there; a call that was never recorded may give no line.
#[test]
fn a_recorded_call_that_gives_no_line_fails_in_its_shard() {
    let old = recorded_lines("# a note\na held\nc refuses x\n").unwrap();
    let keys = ["a", "b", "c"];
    // b's place counts though it has no line: c is the third input, so shard 0's
    let first = share_of(&keys, (0, 2));
    let rows = rows_of(&[("a", "held"), ("c", "-")]);
    assert_eq!(
        missing(&first, &rows, &old, &BTreeSet::new()),
        ["c: refuses x -> no line: the base run does not build: too large"]
    );
    assert_eq!(
        missing(&first, &rows_of(&[("a", "held")]), &old, &BTreeSet::new()),
        ["c: refuses x -> no line: it was not run"]
    );
    let second = share_of(&keys, (1, 2));
    let none = missing(&second, &rows_of(&[("b", "-")]), &old, &BTreeSet::new());
    assert_eq!(none, [""; 0]);
}

/// A retired call may give no line, and may have lost its input; it may not come back unseen.
#[test]
fn a_retired_call_may_give_no_line_and_does_not_come_back_unseen() {
    let old = recorded_lines("a held\nb held\nc held\n").unwrap();
    let share = share_of(&["a", "b"], (0, 1));
    let retired = BTreeSet::from(["b", "c"]);
    let gone = rows_of(&[("a", "held"), ("b", "-")]);
    assert_eq!(missing(&share, &gone, &old, &retired), [""; 0]);
    let back = missing(
        &share,
        &rows_of(&[("a", "held"), ("b", "held")]),
        &old,
        &retired,
    );
    assert!(
        matches!(&back[..], [m] if m.starts_with("b: retired, but gives a line")),
        "{back:?}"
    );
    let unknown = missing(&share, &gone, &old, &BTreeSet::from(["b", "c", "d"]));
    assert_eq!(unknown, ["d: retired, but has no count line"]);
}

/// A lower line fails, a new call counts as held, and a better line passes.
#[test]
fn a_lower_line_or_a_new_failure_is_worse() {
    let old = recorded_lines("a held\nb invalid x\nc refuses x\n").unwrap();
    let rows = rows_of(&[
        ("a", "differs x"),
        ("b", "held"),
        ("c", "stopped"),
        ("d", "invalid y"),
    ]);
    assert_eq!(
        worse(&rows, &old),
        ["a: held -> differs x", "d: held -> invalid y"]
    );
}

/// The outcomes a count file may hold for a call, `None` for no line yet: each rank, measured or not.
#[cfg(test)]
const RECORDS: [Option<&str>; 9] = [
    None,
    Some("held"),
    Some("held unmeasured x"),
    Some("differs x"),
    Some("invalid x"),
    Some("invalid unmeasured x"),
    Some("invalid and differs x; y"),
    Some("refuses x"),
    Some("stopped x"),
];

/// A twin measured at the wrong size fails the pass and is never written into the count file,
/// whatever was recorded of it, unless its row is named; one that was not measured is no wrong
/// size, and leaves no leave for one.
#[test]
fn a_wrong_size_needs_its_row_whatever_was_recorded() {
    let none = BTreeSet::new();
    for was in RECORDS {
        let line = was.map_or_else(String::new, |o| format!("a {o}\n"));
        let named = format!("# differs PF22: a\n{line}");
        let old = recorded_lines(&line).unwrap();
        for now in ["differs z", "invalid and differs z; y"] {
            let rows = rows_of(&[("a", now)]);
            let said = format!(
                "a: {} -> {now} (a wrong size with no row)",
                was.unwrap_or("no line")
            );
            assert_eq!(wrong_sizes(&rows, &old, &none), [said.as_str()]);
            let refused = rewritten(&rows, &line, &[], &none).unwrap_err();
            assert!(refused.ends_with(&said), "{was:?} -> {now}: {refused}");
            let leave = named_wrong_sizes(&named).unwrap();
            assert_eq!(wrong_sizes(&rows, &old, &leave), [""; 0]);
            assert_eq!(
                rewritten(&rows, &named, &[], &none).unwrap(),
                format!("# differs PF22: a\na {now}\n")
            );
        }
        for now in ["held", "invalid y", "invalid unmeasured y", "refuses y"] {
            let rows = rows_of(&[("a", now)]);
            assert_eq!(wrong_sizes(&rows, &old, &none), [""; 0]);
            assert_eq!(
                rewritten(&rows, &line, &[], &none).unwrap(),
                format!("a {now}\n")
            );
        }
    }
}

/// A stop that comes after the size was found wrong hides neither wrong outcome: on a call recorded
/// as refused and not named, the run fails and the rewrite is refused. Any other end is `stopped`.
#[test]
fn a_late_stop_keeps_a_measured_wrong_size() {
    let limit = Duration::from_secs(300);
    let (clear, set) = (Stop::new(), Stop::new());
    set.set();
    let text = "a refuses x\n";
    let old = recorded_lines(text).unwrap();
    let none = BTreeSet::new();
    let ended = |t: &str| Ok(line(rank_of(t).unwrap(), t.to_owned()));
    for off in ["differs z", "invalid and differs z; y"] {
        assert_eq!(settled(ended(off), &clear, limit).unwrap().text, off);
        let l = settled(ended(off), &set, limit).unwrap();
        assert_eq!(l.text, format!("{off}; stopped after 300 s (wall limit)"));
        assert_eq!(Some(l.rank), rank_of(&l.text));
        let said = format!("a: refuses x -> {} (a wrong size with no row)", l.text);
        let rows: Rows = [("a".to_owned(), Ok(l))].into_iter().collect();
        assert_eq!(wrong_sizes(&rows, &old, &none), [said.as_str()]);
        let refused = rewritten(&rows, text, &[], &none).unwrap_err();
        assert!(refused.ends_with(&said), "{refused}");
    }
    let unbuilt = Err("the base run does not build: x".to_owned());
    for l in ["held", "invalid y", "invalid unmeasured y", "refuses y"]
        .map(ended)
        .into_iter()
        .chain([unbuilt])
    {
        let l = settled(l, &set, limit).unwrap();
        assert_eq!(
            (l.rank, l.text.as_str()),
            (0, "stopped after 300 s (wall limit)")
        );
    }
}

/// The same through [`judge`], on cylinders: the twin's run sets the flag, as the watch would, and
/// comes back 1 mm taller, or not at all.
#[test]
fn a_judged_call_stopped_late_keeps_its_wrong_size() {
    let doc = scx_brep::Document::default();
    let cylinder = |height: f64| {
        let mm = scx_num::units::Length::from_mm;
        scx_testkit::bodies::made::cylinder(
            &scx_num::frame::Frame::WORLD,
            mm(5.0),
            mm(height),
            &doc,
        )
        .unwrap()
        .body
    };
    let base = cylinder(12.0);
    let judged = |twin: Result<f64, String>| {
        let on_base = AtomicBool::new(true);
        let run = |_: &[Brep], stop: &Stop| {
            if on_base.swap(false, Ordering::Relaxed) {
                return Ok(base.clone());
            }
            stop.set();
            twin.clone().map(cylinder)
        };
        let watch = Watch::new(Duration::from_secs(300));
        judge("a", std::slice::from_ref(&base), run, &watch).unwrap()
    };
    let off = judged(Ok(13.0));
    assert!(off.text.starts_with("differs volume"), "{}", off.text);
    assert!(
        off.text.ends_with("; stopped after 300 s (wall limit)"),
        "{}",
        off.text
    );
    for end in [Ok(12.0), Err("x".to_owned())] {
        assert_eq!(judged(end).text, "stopped after 300 s (wall limit)");
    }
}

/// A name is for its own call alone, and lifts no recorded line: a held call that comes back at a
/// wrong size is lower with a name too. A malformed name is refused.
#[test]
fn a_named_row_is_for_its_own_call() {
    let text = "# PF1: a\n# differs PF22: c d\na refuses x\nc held\n";
    let old = recorded_lines(text).unwrap();
    let named = named_wrong_sizes(text).unwrap();
    assert_eq!(named, BTreeSet::from(["c", "d"]));
    let rows = rows_of(&[("a", "differs y"), ("c", "differs y")]);
    assert_eq!(
        wrong_sizes(&rows, &old, &named),
        ["a: refuses x -> differs y (a wrong size with no row)"]
    );
    assert_eq!(worse(&rows, &old), ["c: held -> differs y"]);
    for bad in ["# differs PF: a\n", "# differs PF2:\n", "# differs a: b\n"] {
        assert!(named_wrong_sizes(bad).is_err(), "{bad:?}");
        assert!(rewritten(&rows, bad, &[], &BTreeSet::new()).is_err());
    }
}

/// A rewrite drops no recorded call, and keeps a retired one's line.
#[test]
fn a_rewrite_keeps_every_recorded_call() {
    let text = "# a note\na held\nb refuses x\n";
    let rows = rows_of(&[("a", "held"), ("b", "-")]);
    let gone = ["b: gone".to_owned()];
    assert!(rewritten(&rows, text, &gone, &BTreeSet::new()).is_err());
    assert_eq!(
        rewritten(&rows, text, &[], &BTreeSet::from(["b"])).unwrap(),
        text
    );
}

/// Every input is in exactly one shard, and two inputs may not share a key.
#[test]
fn the_shards_cover_every_input_once() {
    let keys: Vec<String> = (0..23).map(|k| format!("k{k}")).collect();
    let keys: Vec<&str> = keys.iter().map(String::as_str).collect();
    for n in 1..=7 {
        let mut got: Vec<String> = (0..n)
            .flat_map(|i| share_of(&keys, (i, n)).items)
            .map(|(k, ())| k)
            .collect();
        got.sort();
        assert_eq!(got.len(), keys.len());
        got.dedup();
        assert_eq!(got.len(), keys.len());
    }
    let twice = vec![("a".to_owned(), ()), ("a".to_owned(), ())];
    assert!(Share::of(twice, (0, 1), None).is_err());
    let asked = BTreeSet::from(["b"]);
    assert!(Share::of(vec![("a".to_owned(), ())], (0, 1), Some(&asked)).is_err());
}

/// A merge gate neither chooses keys nor blesses; other branches may.
#[test]
fn a_merge_gate_neither_chooses_keys_nor_blesses() {
    let gate = "refs/heads/ci/gate-1200";
    assert!(gate_ref_allows(gate, false, false).is_ok());
    assert!(gate_ref_allows(gate, true, false).is_err());
    assert!(gate_ref_allows(gate, false, true).is_err());
    assert!(gate_ref_allows("refs/heads/ci/probe-x", true, false).is_ok());
}

/// The files in the tree read, each wrong size they record has its row and no other call has one
/// (a name left on a call that is right again would excuse its next wrong size), and a malformed line stops the pass instead of guarding nothing.
#[test]
fn the_count_and_retired_files_read() {
    for (name, text) in [
        ("fillets", include_str!("form_twin_fillets_count.txt")),
        ("booleans", include_str!("form_twin_booleans_count.txt")),
    ] {
        let old = recorded_lines(text).unwrap();
        let off: BTreeSet<&str> = old
            .iter()
            .filter(|(_, o)| is_off(o))
            .map(|(k, _)| *k)
            .collect();
        assert_eq!(
            named_wrong_sizes(text).unwrap(),
            off,
            "{name}: the calls named for a wrong size are those recorded at one"
        );
        for k in retired_keys(RETIRED, name).unwrap() {
            assert!(old.contains_key(k), "{k}: retired, but has no count line");
        }
    }
    assert!(recorded_lines("a hold\n").is_err());
    assert!(recorded_lines("a held\na held\n").is_err());
    assert!(retired_keys("fillets a PF1\n", "fillets").is_err());
    assert!(retired_keys("fillets a because it is so\n", "fillets").is_err());
    assert!(retired_keys("fillet a PF1 reason\n", "fillets").is_err());
}
