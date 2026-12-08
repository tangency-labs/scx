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

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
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
}

/// The bodies known to fail the check.
const KNOWN: &[Known] = &[
    Known {
        case: "blend:blend.rs::the_volume_is_continuous_where_the_side_edge_stops_reaching_the_rail#bulge48.1",
        kinds: "TrimShape:Sharp",
        row: "PF2137",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-0a77922038bcab23#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-1168360e2b48bbde#0",
        kinds: "CurveShape:EndPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-2532d34ab2df9fd3#0",
        kinds: "CurveShape:EndPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-2f6b76d2cde39039#0",
        kinds: "CurveShape:InnerPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-3120b7cfb391f75f#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-3a0081acf089aa75#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-3f4d5097ba5b681d#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-43244034a2a4937a#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-4d62d2a7227958ad#0",
        kinds: "CurveShape:EndPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-4dfb55ab30c09ed2#0",
        kinds: "CurveShape:InnerPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-502478d018f78597#0",
        kinds: "CurveShape:EndPoles,CurveShape:InnerPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-511d9b21a96d1f12#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-53d3b336e0faab60#0",
        kinds: "CurveShape:InnerPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-58115ce62314cd34#0",
        kinds: "CurveShape:EndPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-5ab051ab30e24d8b#0",
        kinds: "CurveShape:InnerPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-613001cb1c36a840#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-6259e9f4a382cb6d#0",
        kinds: "CurveShape:EndPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-63673edbe0274d3e#0",
        kinds: "LoopsCross",
        row: "PF2250",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-64f6470e8a8569c0#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-6ca2424b22cd8ad5#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-83948e54b6854dd8#0",
        kinds: "ShellsTouch,VerticesWithinCoincidence",
        row: "PF2249",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-8a6683ab1d1e8c46#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-8f99631baf9fdf77#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-9c19f36768014df7#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-a36e4810be3a74c2#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-a71c18a1c5ecb756#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-b3ba3cc356aa4326#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-c5192122ad6d3167#0",
        kinds: "CurveShape:EndPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-c883c8017492030a#0",
        kinds: "EdgesWithinCoincidence",
        row: "PF2119",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-cb7c30eaf8ab9745#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-dc102e433564da72#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-e3b8ba4b776e5d7e#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-e3ba1db280ceaf1d#0",
        kinds: "CurveShape:InnerPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-ecf33cd2271a5893#0",
        kinds: "CurveShape:Radius,TrimShape:Sharp",
        row: "PF2251",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-f2061158ed5e4ea8#0",
        kinds: "FacesCross,LoopsCross,RadialOrder",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-fb7205c3721bc004#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "fillets:22151-fillet-wing-cusps-tangent-chain-r2#5",
        kinds: "SurfaceFlaw:NearlySingular",
        row: "PF2122",
    },
    Known {
        case: "fillets_bt:20516-fillet-edge-and-crease-of-a-shallow-bend-r1-5#3",
        kinds: "SurfaceFlaw:Folds",
        row: "PF2366",
    },
    Known {
        case: "fillets_bt:20980-fillet-four-rim-edges-of-a-sphere-dimple-across-a-flat-and-cone-crease-r4#8",
        kinds: "CurveShape:Kink",
        row: "PF2367",
    },
    Known {
        case: "fillets_pin_tests:pt-5b3b0eddc1937785#0",
        kinds: "SurfaceFlaw:NearlySingular",
        row: "PF2122",
    },
    Known {
        case: "fillets_pin_tests:pt-5cba2cbe32c758ab#0",
        kinds: "CurveShape:InnerPoles",
        row: "PF2139",
    },
    Known {
        case: "fillets_pin_tests:pt-9972ef444af579b4#0",
        kinds: "SurfaceFlaw:NearlySingular",
        row: "PF2122",
    },
    Known {
        case: "fillets_pin_tests:pt-a0537c98ef42b37e#0",
        kinds: "WideEdge",
        row: "PF2140",
    },
    Known {
        case: "fillets_pin_tests:pt-e80367ff40f5f541#0",
        kinds: "SurfaceFlaw:InternalPole,TrimShape:Sharp",
        row: "PF2141",
    },
];

/// The check's slow list: `<suite>:<case> <row>: <why>` per line.
const SLOW_LIST: &str = include_str!("checks_slow.txt");
const SLOW: &str = "SCX_CHECKS_SLOW";
const FULL: &str = "SCX_CHECKS";

/// `body` checked as SolidCraft checks it, in `doc`, under [`CHECK_BUDGET`]: the one site
/// where a difftest result is checked. A check that panics or errs reads as failing, named
/// `check_panicked` or by its error.
pub fn checked(body: &Brep, doc: &Document) -> Verdict {
    let settings = Settings::new().with_budget(CHECK_BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
    match catch_unwind(AssertUnwindSafe(|| scx_rig::check::verdict(body, &mut cx))) {
        Ok(Ok(v)) => v,
        Ok(Err(e)) => Verdict::Fails(vec![format!("check_{}", e.name())]),
        Err(_) => Verdict::Fails(vec!["check_panicked".to_owned()]),
    }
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
            (r.verdict, waived, rises)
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
    judged(suite, seen, KNOWN)
}

/// What `seen` fails against `known`: each failure not listed, and each listed case that ran
/// (checked: not slow-listed, or `SCX_CHECKS_SLOW` set) and no longer fails so.
fn judged(suite: &str, seen: &Seen, known: &[Known]) -> Vec<String> {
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
    let gone = known.iter().filter_map(|k| {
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
    }];
    let mut seen = Seen::default();
    seen.entered.insert("a".into());
    seen.entered.insert("b".into());
    seen.fails.insert(("a".into(), "CurveShape:Kink".into()), 1);
    let found = judged("selftest", &seen, &known);
    assert_eq!(found.len(), 2, "{found:?}");
    assert!(found[0].starts_with("a: a result fails"), "{found:?}");
    assert!(found[1].starts_with("b: no longer fails"), "{found:?}");
    seen.fails.insert(("b".into(), "CurveShape:Kink".into()), 1);
    seen.fails
        .remove(&("a".to_owned(), "CurveShape:Kink".to_owned()));
    assert!(judged("selftest", &seen, &known).is_empty());
    // the same case failing by other kinds is a new failure, and the listed one is gone
    seen.fails.clear();
    seen.fails.insert(("b".into(), "LoopsCross".into()), 1);
    assert_eq!(judged("selftest", &seen, &known).len(), 2);
}
