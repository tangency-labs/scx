// Written for solidcorex. Apache-2.0.
//! Every result the corpora build, checked as SolidCraft checks it (PF2058): SolidCraft
//! refuses a feature whose result fails `scx_check::check` at `Scope::Full`, read by the
//! swap's rule ([`scx_rig::check::verdict`]: a definite finding fails; undecided, out of
//! budget, or a non-manifold vertex alone passes with a warning). [`checked`] is the one site
//! where a difftest result is checked: the rig's replay (`t_rig`) calls it for each case's
//! results, and the suites reach it through [`boundaries::look`](super::boundaries::look),
//! which hands each body a suite builds to [`look`] under the case the thread runs.
//!
//! A failing body whose suite, case and kinds are not in [`KNOWN`] fails its suite (at
//! [`settle`], through `boundaries::settle`), and so does a listed case that ran and no
//! longer fails so: its fix takes the line off. A case on the slow list (`checks_slow.txt`,
//! `<suite>:<case> <row>: <why>`, a check of 10 s or more: the budget does not bound its
//! time, PF2125) is not checked unless `SCX_CHECKS_SLOW=1` (SD217: unchecked by default); a check of 10 s or more is named
//! on stderr. `SCX_CHECKS=1` prints every failing body's findings' kinds as they come.
//! Each suite's census line, `<suite> checks: ...`, gives the bodies checked, how they read,
//! the checks' summed time and the slowest.
//!
//! A suite that hands over the operation's operand and changes ([`look_from`], through
//! `boundaries::look_from`) has its result read less what it inherits from the operand
//! ([`scx_rig::check::verdict_from`], the pin's exemption, PF2140/PF2144): the census line
//! names each case's inherited counts (untouched, by pcurve, by trim), and a carried finding worse than the operand's is
//! printed with both values and still fails.

use std::collections::{BTreeMap, BTreeSet};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Mutex;

use scx_brep::op::{self, Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Changes, Document};
use scx_num::budget::Stop;
use scx_rig::check::Verdict;

/// Each result check's budget: a check that runs out reads as undecided, passing with a
/// warning (the swap's rule), so this bounds the time spent, not what fails.
pub const CHECK_BUDGET: u64 = 1 << 24;

/// A body known to fail the check, kept out of the gate by name: the failure is expected
/// exactly as written (the same kinds) until its row mends it.
struct Known {
    /// `<suite>:<case>`.
    case: &'static str,
    /// The failing kinds, sorted, each once, comma-joined as [`Verdict::Fails`] gives them.
    kinds: &'static str,
    /// The row filed for it.
    row: &'static str,
    /// The proofs it fails under ([`super::proofs::proofs`]), `None` for every mode: a listed
    /// case is read only where the drivers run under them.
    under: Option<Proofs>,
}

/// The bodies known to fail the check.
const KNOWN: &[Known] = &[
    // The sliver a ball and a coil share, 1.85e-5 deep: two walls at 0.3 degrees that end in
    // points. Its volume meets the integral (t_booleans `SLIVERS`); the pin refuses it.
    Known {
        case: "booleans:booleans/38456-ball-in-a-coil-that-touches-it-shared#0",
        kinds: "CurveShape:Radius,TrimShape:Sharp",
        row: "PF13050",
        under: None,
    },
    Known {
        case: "booleans:booleans/38456-ball-in-a-coil-that-touches-it-shared#1",
        kinds: "CurveShape:Radius,TrimShape:Sharp",
        row: "PF13050",
        under: None,
    },
    // Inherited from the operand (the pin test's input): b0 holds the same findings (two
    // cubes written with two vertices at the corner they touch); the union leaves it as the
    // pin does, 12/24/16 (ruled 12-09, PF2249 closed this way; look_from for Booleans is PF2505).
    Known {
        case: "booleans_pin_tests:pin_tests/pt-83948e54b6854dd8#0",
        kinds: "ShellsTouch,VerticesWithinCoincidence",
        row: "PF2249",
        under: None,
    },
    // Input defect (ruled 12-09): #15700's folded cavity; both operands already fail
    // FacesCross (and the cavity RadialOrder) at the fold the result's findings sit on. The
    // pin refuses it (naming the crossing faces since #33403); ops do not check their operands.
    Known {
        case: "booleans_pin_tests:pin_tests/pt-f2061158ed5e4ea8#0",
        kinds: "FacesCross,LoopsCross,RadialOrder",
        row: "PF2248",
        under: None,
    },
    // Input defect: the operand's face 4 (the tab's end riser) already fails LoopsCross, its
    // wall arc crossing the earlier round's arc at the tab's far corner, the same witness and
    // edges; the round ends at the riser's other corner and leaves that crossing as it is.
    Known {
        case: "fillets:3662-round-mirror-set-r0-5#2",
        kinds: "LoopsCross",
        row: "PF4380",
        under: None,
    },
];

/// The check's slow list: `<suite>:<case> <row>: <why>` per line.
const SLOW_LIST: &str = include_str!("checks_slow.txt");
const SLOW: &str = "SCX_CHECKS_SLOW";
const FULL: &str = "SCX_CHECKS";

/// `body` checked as SolidCraft checks it, in `doc`, under [`CHECK_BUDGET`]: the one site
/// where a difftest result is checked. A check that panics or errs reads as failing, named
/// `check_panicked` or by its error.
/// Under Prove a result also fails by each of its [`unproved_marks`].
pub fn checked(body: &Brep, doc: &Document) -> Verdict {
    let settings = Settings::new().with_budget(CHECK_BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
    let v = match catch_unwind(AssertUnwindSafe(|| scx_rig::check::verdict(body, &mut cx))) {
        Ok(Ok(v)) => v,
        Ok(Err(e)) => Verdict::Fails(vec![format!("check_{}", e.name())]),
        Err(_) => Verdict::Fails(vec!["check_panicked".to_owned()]),
    };
    gated(v, body)
}

/// The marks a body built under `Proofs::Prove` may not carry (research 105 §2.3, the main
/// gate's test, row PF3301): a Deferred or Decided record, or a Sampled one of a kind that is not
/// `pending`. Prove is strict by design and softened only at the `pending` kinds, which have no
/// certified path yet. Each mark is a failing kind, `prove_made_<basis>:<word>`, once.
#[must_use]
pub fn unproved_marks(body: &Brep) -> Vec<String> {
    let mut out = BTreeSet::new();
    for (_, o) in op::deferred(body) {
        out.insert(format!("prove_made_deferred:{}", o.record_word()));
    }
    for (_, o) in op::decided(body) {
        out.insert(format!("prove_made_decided:{}", o.record_word()));
    }
    for w in op::sampled_warnings(body) {
        if let WarningKind::Sampled { owed } = w.kind
            && !owed.pending()
        {
            out.insert(format!("prove_made_sampled:{}", owed.record_word()));
        }
    }
    out.into_iter().collect()
}

/// `v` with [`unproved_marks`] of `body` as failing kinds where the drivers run under Prove
/// ([`super::proofs::proofs`]); under Defer and Sample the marks are made by design and `v`
/// stands.
fn gated(v: Verdict, body: &Brep) -> Verdict {
    if super::proofs::proofs().defers() {
        return v;
    }
    let marks = unproved_marks(body);
    if marks.is_empty() {
        return v;
    }
    let mut kinds = match v {
        Verdict::Fails(kinds) => kinds,
        Verdict::Clean | Verdict::Warned { .. } => Vec::new(),
    };
    kinds.extend(marks);
    kinds.sort();
    kinds.dedup();
    Verdict::Fails(kinds)
}

/// The findings a result inherits from its operand, by route ([`scx_rig::check::Inherited`]).
#[derive(Default, Clone, Copy, Debug)]
pub struct Waived {
    /// On entities the edit left untouched.
    pub untouched: usize,
    /// Trims whose pcurves are bit-identical to the operand's.
    pub by_pcurve: usize,
    /// Wide edges the edit only trimmed.
    pub by_trim: usize,
}

impl Waived {
    fn any(self) -> bool {
        self.untouched + self.by_pcurve + self.by_trim > 0
    }
}

/// [`checked`] of `body`, the result of an operation on `operand` that changed `changes`, less
/// what it inherits ([`scx_rig::check::verdict_from`]): the verdict, what it inherits, and the
/// carried findings that got worse, each `operand's -> result's`.
pub fn checked_from(
    body: &Brep,
    operand: &Brep,
    changes: &Changes,
    doc: &Document,
) -> (Verdict, Waived, Vec<String>) {
    let settings = Settings::new().with_budget(CHECK_BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
    let read = catch_unwind(AssertUnwindSafe(|| {
        scx_rig::check::verdict_from(body, operand, changes, &mut cx)
    }));
    match read {
        Ok(Ok(r)) => {
            let rises = r
                .rises
                .iter()
                .map(|(w, n)| format!("{w:?} -> {n:?}"))
                .collect();
            let waived = Waived {
                untouched: r.inherited,
                by_pcurve: r.by_pcurve,
                by_trim: r.by_trim,
            };
            (gated(r.verdict, body), waived, rises)
        }
        Ok(Err(e)) => (
            Verdict::Fails(vec![format!("check_{}", e.name())]),
            Waived::default(),
            Vec::new(),
        ),
        Err(_) => (
            Verdict::Fails(vec!["check_panicked".to_owned()]),
            Waived::default(),
            Vec::new(),
        ),
    }
}

/// What checking one suite's bodies came to.
#[derive(Default)]
struct Seen {
    /// The cases that handed over a body.
    entered: BTreeSet<String>,
    /// Bodies checked.
    bodies: usize,
    /// Bodies of slow-listed cases, not checked.
    skipped: usize,
    clean: usize,
    /// Passed with a warning: undecided items, out of budget, or non-manifold vertices alone.
    warned: usize,
    /// Failing: `(case, kinds)` and how many bodies.
    fails: BTreeMap<(String, String), usize>,
    /// The checks' wall time, summed over the threads (the census line's cost figure only).
    secs: f64,
    /// The slowest checks: (seconds, case), the five slowest kept.
    slowest: Vec<(f64, String)>,
    /// Findings taken off as inherited from the operand, untouched, by case (only cases with
    /// any).
    inherited: BTreeMap<String, usize>,
    /// Trims inherited by their bit-identical pcurves, by case.
    by_pcurve: BTreeMap<String, usize>,
    /// Wide edges inherited as trims of the operand's, by case.
    by_trim: BTreeMap<String, usize>,
}

static SEEN: Mutex<BTreeMap<&'static str, Seen>> = Mutex::new(BTreeMap::new());

fn slow_listed(suite: &str, case: &str) -> bool {
    SLOW_LIST
        .lines()
        .filter_map(|l| l.split_whitespace().next())
        .any(|k| k.split_once(':') == Some((suite, case)))
}

/// Checks a body suite `suite` built in case `case`, keeping how it reads for [`settle`].
pub fn look(suite: &'static str, case: &str, body: &Brep) {
    looked(suite, case, body, None);
}

/// [`look`] at a body an operation built from `operand`, changing `changes`: read less what
/// it inherits from the operand ([`checked_from`]).
pub fn look_from(suite: &'static str, case: &str, body: &Brep, operand: &Brep, changes: &Changes) {
    looked(suite, case, body, Some((operand, changes)));
}

#[allow(clippy::disallowed_types)] // the census and slow-check lines read the wall clock; no verdict depends on them
fn looked(suite: &'static str, case: &str, body: &Brep, from: Option<(&Brep, &Changes)>) {
    if slow_listed(suite, case) && std::env::var_os(SLOW).is_none() {
        let mut all = SEEN.lock().unwrap();
        let seen = all.entry(suite).or_default();
        seen.entered.insert(case.to_owned());
        seen.skipped += 1;
        return;
    }
    let doc = Document::with_resolution(body.resolution());
    let t = std::time::Instant::now();
    let (v, inherited, rises) = match from {
        Some((operand, changes)) => checked_from(body, operand, changes, &doc),
        None => (checked(body, &doc), Waived::default(), Vec::new()),
    };
    let secs = t.elapsed().as_secs_f64();
    for r in &rises {
        eprintln!("checks: {suite}:{case}: a carried finding got worse: {r}");
    }
    if secs >= 10.0 {
        eprintln!("checks: slow check {suite}:{case}: {secs:.0} s");
    }
    let mut all = SEEN.lock().unwrap();
    let seen = all.entry(suite).or_default();
    seen.entered.insert(case.to_owned());
    seen.bodies += 1;
    seen.secs += secs;
    seen.slowest.push((secs, case.to_owned()));
    seen.slowest
        .sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
    seen.slowest.truncate(5);
    if inherited.any() {
        for (n, map) in [
            (inherited.untouched, &mut seen.inherited),
            (inherited.by_pcurve, &mut seen.by_pcurve),
            (inherited.by_trim, &mut seen.by_trim),
        ] {
            if n > 0 {
                *map.entry(case.to_owned()).or_default() += n;
            }
        }
    }
    match v {
        Verdict::Clean => seen.clean += 1,
        Verdict::Warned { .. } => seen.warned += 1,
        Verdict::Fails(kinds) => {
            let kinds = kinds.join(",");
            if std::env::var_os(FULL).is_some() {
                eprintln!("CHECK {suite}:{case} fails {kinds}");
            }
            *seen.fails.entry((case.to_owned(), kinds)).or_default() += 1;
        }
    }
}

/// The suite's failures, after it prints what its checks came to.
pub fn settle(suite: &'static str) -> Vec<String> {
    let all = SEEN.lock().unwrap();
    let Some(seen) = all.get(suite) else {
        return Vec::new();
    };
    eprintln!(
        "{suite} checks: {} bodies ({} slow-listed, not checked; {:.0} s; slowest {:?}): {} clean, {} warned, {} fail; failing {:?}; inherited {:?}; inherited-by-pcurve {:?}; inherited-by-trim {:?}",
        seen.bodies,
        seen.skipped,
        seen.secs,
        seen.slowest,
        seen.clean,
        seen.warned,
        seen.fails.values().sum::<usize>(),
        seen.fails,
        seen.inherited,
        seen.by_pcurve,
        seen.by_trim
    );
    judged(suite, seen, KNOWN, super::proofs::proofs())
}

/// What `seen` fails against `known` under `mode`: each failure not listed, and each listed
/// case that ran (checked: not slow-listed, or `SCX_CHECKS_SLOW` set) and no longer fails so.
/// A case listed under other proofs is not read.
fn judged(suite: &str, seen: &Seen, known: &[Known], mode: Proofs) -> Vec<String> {
    let known: Vec<&Known> = known
        .iter()
        .filter(|k| k.under.is_none_or(|p| p == mode))
        .collect();
    let listed = |case: &str, kinds: &str| {
        known
            .iter()
            .any(|k| k.case.split_once(':') == Some((suite, case)) && k.kinds == kinds)
    };
    let new = seen
        .fails
        .keys()
        .filter(|(case, kinds)| !listed(case, kinds))
        .map(|(case, kinds)| {
            format!("{case}: a result fails SolidCraft's check ({kinds}): file a row and list it in checks::KNOWN")
        });
    let gone = known.iter().filter_map(|&k| {
        let (kinds, row) = (k.kinds, k.row);
        let (_, case) = k.case.split_once(':').filter(|(s, _)| *s == suite)?;
        let checked = !slow_listed(suite, case) || std::env::var_os(SLOW).is_some();
        let ran = seen.entered.contains(case) && checked;
        let fails = seen.fails.keys().any(|(c, w)| c == case && w == kinds);
        (ran && !fails).then(|| {
            format!("{case}: no longer fails the check ({kinds}, {row}): take it off checks::KNOWN")
        })
    });
    new.chain(gone).collect()
}

/// The suites that hand their bodies to [`look`] and settle them.
const SUITES: &[&str] = &[
    "blend",
    "booleans",
    "booleans_pin_tests",
    "defeature",
    "fillets",
    "fillets_bt",
    "fillets_pin_tests",
    "offset",
];

/// Each slow-list line and each known failure names a suite that settles, a case once, and a
/// row; the slow list cites only the check's cost rows.
#[test]
fn the_lists_name_settled_suites_and_their_rows() {
    let mut seen = BTreeSet::new();
    for l in SLOW_LIST.lines() {
        let mut w = l.split_whitespace();
        let (key, row) = (w.next().unwrap(), w.next().unwrap());
        let (suite, _) = key.split_once(':').unwrap();
        assert!(SUITES.contains(&suite), "{l}");
        assert!(matches!(row, "PF2125:" | "PF2126:"), "{l}");
        assert!(seen.insert(key), "{key} twice");
    }
    let mut known = BTreeSet::new();
    for k in KNOWN {
        let (suite, _) = k.case.split_once(':').unwrap();
        assert!(SUITES.contains(&suite), "{}", k.case);
        assert!(k.row.starts_with("PF") && !k.kinds.is_empty(), "{}", k.case);
        assert!(known.insert((k.case, k.kinds)), "{} twice", k.case);
    }
}

/// A failure not listed fails its suite, and a listed case that ran clean must leave the list.
#[test]
fn a_new_failure_or_a_mended_known_one_fails_the_suite() {
    let known = [Known {
        case: "selftest:b",
        kinds: "CurveShape:Kink",
        row: "PF0",
        under: None,
    }];
    let mut seen = Seen::default();
    seen.entered.insert("a".into());
    seen.entered.insert("b".into());
    seen.fails.insert(("a".into(), "CurveShape:Kink".into()), 1);
    let found = judged("selftest", &seen, &known, Proofs::Prove);
    assert_eq!(found.len(), 2, "{found:?}");
    assert!(found[0].starts_with("a: a result fails"), "{found:?}");
    assert!(found[1].starts_with("b: no longer fails"), "{found:?}");
    seen.fails.insert(("b".into(), "CurveShape:Kink".into()), 1);
    seen.fails
        .remove(&("a".to_owned(), "CurveShape:Kink".to_owned()));
    assert!(judged("selftest", &seen, &known, Proofs::Prove).is_empty());
    // the same case failing by other kinds is a new failure, and the listed one is gone
    seen.fails.clear();
    seen.fails.insert(("b".into(), "LoopsCross".into()), 1);
    assert_eq!(judged("selftest", &seen, &known, Proofs::Prove).len(), 2);
}

/// A case listed under one proofs mode is read under that mode only: its failure passes there,
/// fails as new under another mode, and a clean run under another mode is not a mend.
#[test]
fn a_case_listed_under_one_mode_is_read_under_it_only() {
    let known = [Known {
        case: "selftest:b",
        kinds: "TrimShape:Sharp",
        row: "PF0",
        under: Some(Proofs::Sample),
    }];
    let mut seen = Seen::default();
    seen.entered.insert("b".into());
    seen.fails.insert(("b".into(), "TrimShape:Sharp".into()), 1);
    assert!(judged("selftest", &seen, &known, Proofs::Sample).is_empty());
    let found = judged("selftest", &seen, &known, Proofs::Prove);
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(found[0].starts_with("b: a result fails"), "{found:?}");
    seen.fails.clear();
    assert!(judged("selftest", &seen, &known, Proofs::Prove).is_empty());
    assert!(judged("selftest", &seen, &known, Proofs::Defer).is_empty());
    let found = judged("selftest", &seen, &known, Proofs::Sample);
    assert!(found[0].starts_with("b: no longer fails"), "{found:?}");
}

/// The main gate's marks: none on a Prove body; a Deferred or Decided record, or a Sampled one
/// of a site kind, each named once; a Sampled record of a `pending` kind is Prove's softening
/// and passes.
#[test]
fn a_prove_result_fails_by_a_deferred_decided_or_site_sampled_record() {
    use scx_brep::op::PlainCx;
    use scx_num::cert::{Basis, Owed, Recorded};
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector3d::{Point3, Vec3};
    let doc = Document::default();
    let at = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mm = Length::from_mm;
    let block = scx_make::block(
        &at,
        [mm(2.0), mm(3.0), mm(4.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    assert!(unproved_marks(&block).is_empty());
    let marked = |basis: Basis| {
        let e = block.edges().next().unwrap().id();
        let mut d = block.edit();
        d.edge_mut(e).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
            acc: Accuracy::new(mm(2.0e-6)).unwrap(),
            basis,
        }));
        unproved_marks(&d.finish(&doc).unwrap().0)
    };
    assert_eq!(
        marked(Basis::Deferred {
            owed: Owed::BlendNet
        }),
        ["prove_made_deferred:blend_net"]
    );
    assert_eq!(
        marked(Basis::Decided {
            owed: Owed::MarchCert
        }),
        ["prove_made_decided:march_cert"]
    );
    assert_eq!(
        marked(Basis::Sampled {
            owed: Owed::FitWithin
        }),
        ["prove_made_sampled:fit_within"]
    );
    assert!(
        marked(Basis::Sampled {
            owed: Owed::RibTrace
        })
        .is_empty()
    );
}
