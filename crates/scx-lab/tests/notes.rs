// Written for solidcorex. Apache-2.0.
//! Release notes: the snapshot of the published cases, its JSON, the results read from
//! `scx-lab-pin run` lines, and the entry's words for each kind of change.

use std::collections::BTreeMap;
use std::path::PathBuf;

use scx_lab::notes::{
    CaseSnap, Commit, Outcome, ParamSnap, PointSnap, RowSnap, Snapshot, entry, page, parse_log,
    row_ids,
};

fn cases_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("cases")
}

/// Every published case reads (script and points), and the snapshot survives its JSON.
#[test]
fn the_published_cases_snapshot_and_round_trip() {
    let cases = Snapshot::read_cases(&cases_dir()).unwrap();
    assert!(cases.len() >= 10, "{} cases", cases.len());
    for c in &cases {
        assert_eq!(c.error, None, "{}", c.name);
        assert!(!c.params.is_empty(), "{} has no parameters", c.name);
        assert!(!c.points.is_empty(), "{} has no test points", c.name);
        for p in &c.points {
            assert_eq!(p.values.len(), c.params.len(), "{}/{}", c.name, p.name);
        }
    }
    let s = Snapshot {
        release: 7,
        sha: "0123456789abcdef".into(),
        date: "2026-12-20".into(),
        cases,
        ..Snapshot::default()
    };
    let back = Snapshot::parse(&s.json().line()).unwrap();
    assert_eq!(back, s);
    let lines = s.point_lines();
    assert_eq!(
        lines.len(),
        s.cases.iter().map(|c| c.points.len()).sum::<usize>()
    );
    // two_cylinders' first point, as scx-lab-pin takes it
    assert!(
        lines.iter().any(|l| l.starts_with(
            "two_cylinders\tsquare_union\tsample\tblend=none joint=crossed lean=90.0 "
        )),
        "{lines:?}"
    );
    // the same snapshot twice: nothing to say but that nothing moved
    let e = entry(Some(&s), &s, &[]);
    assert!(e.cases.is_empty() && e.scx.is_empty() && e.pin.is_empty() && e.rows.is_empty());
    assert_eq!(e.results, "Results not recorded for this release.");
}

const SCRIPT: &str = r#"
describe("cube_cut", "A cube with a hole");
let w = param("w", 2.0, #{ min: 1.0, max: 4.0, unit: "mm" });
let blend = choice("blend", "round", ["none", "round"]);
let b = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), w, w, w);
show(b);
sweep("grid", #{ w: steps(1.0, 4.0, 4) });
"#;

fn outcome(built: bool, volume: f64, faces: usize, why: Option<&str>) -> Outcome {
    Outcome {
        built,
        outcome: if built { "clean" } else { "refused" }.into(),
        why: why.map(str::to_string),
        volume: built.then_some(volume),
        faces: built.then_some(faces),
        edges: built.then_some(12),
    }
}

fn point(name: &str, w: &str, expect: &str, scx: Outcome, pin: Outcome) -> PointSnap {
    PointSnap {
        name: name.into(),
        note: "A point.".into(),
        mode: "sample".into(),
        values: BTreeMap::from([("w".into(), w.into()), ("blend".into(), "round".into())]),
        row: (expect == "known").then(|| "PF100".into()),
        expect: expect.into(),
        pin_wrong: None,
        missed: None,
        scx: Some(scx),
        pin: Some(pin),
        error: None,
    }
}

fn case(points: Vec<PointSnap>) -> CaseSnap {
    CaseSnap {
        name: "cube_cut".into(),
        about: "A cube with a hole".into(),
        script: "00".into(),
        params: vec![ParamSnap {
            name: "w".into(),
            default: "2.0".into(),
            range: "1 to 4 mm".into(),
            options: vec![],
        }],
        sweeps: vec![("grid".into(), 4)],
        gates: vec![],
        points,
        error: None,
    }
}

fn snap(release: u64, cases: Vec<CaseSnap>, rows: &[(&str, &str)]) -> Snapshot {
    Snapshot {
        release,
        sha: format!("{release:0>10}"),
        date: "2026-12-20".into(),
        results: true,
        cases,
        rows: rows
            .iter()
            .map(|(id, st)| {
                (
                    (*id).to_string(),
                    RowSnap {
                        status: (*st).to_string(),
                        title: "a row".into(),
                    },
                )
            })
            .collect(),
        rows_checked: None,
    }
}

/// Each kind of change in words: a case's new choice, option and sweep size; a point's
/// expectation fixed; scx's and the pin's results moving separately; a row closed and one
/// opened; the commits under their groups.
#[test]
fn an_entry_names_each_change() {
    let old = snap(
        3,
        vec![case(vec![
            point(
                "a",
                "2.0",
                "known",
                outcome(false, 0.0, 0, Some("blend: TooLarge")),
                outcome(true, 8.0, 7, None),
            ),
            point(
                "b",
                "3.0",
                "match",
                outcome(true, 27.0, 7, None),
                outcome(false, 0.0, 0, Some("NoRoom")),
            ),
            point(
                "gone",
                "1.0",
                "match",
                outcome(true, 1.0, 6, None),
                outcome(true, 1.0, 6, None),
            ),
        ])],
        &[("PF100", "open"), ("PF101", "staffed")],
    );
    let mut c = case(vec![
        point(
            "a",
            "2.0",
            "match",
            outcome(true, 8.0, 7, None),
            outcome(true, 8.0, 7, None),
        ),
        point(
            "b",
            "3.0",
            "match",
            outcome(true, 26.5, 8, None),
            outcome(true, 26.5, 8, None),
        ),
        point(
            "fresh",
            "4.0",
            "ahead",
            outcome(true, 64.0, 6, None),
            outcome(false, 0.0, 0, Some("Status")),
        ),
    ]);
    c.params.push(ParamSnap {
        name: "blend".into(),
        default: "round".into(),
        range: String::new(),
        options: vec!["none".into(), "round".into()],
    });
    c.sweeps = vec![("grid".into(), 8)];
    let mut added = case(vec![]);
    added.name = "new_one".into();
    let new = snap(
        4,
        vec![c, added],
        &[("PF100", "done"), ("PF101", "staffed"), ("PF102", "open")],
    );
    let log = parse_log(
        "commit abc1234\tscx-lab: a new case (PF102)\ncrates/scx-lab/cases/new_one.rhai\n\n\
         commit def5678\tlab-view: faster drags (PF5960)\ncrates/scx-lab-view/src/app.rs\ncrates/scx-lab/src/run.rs\n",
    );
    assert_eq!(
        log,
        vec![
            Commit {
                sha: "abc1234".into(),
                subject: "scx-lab: a new case (PF102)".into(),
                files: vec!["crates/scx-lab/cases/new_one.rhai".into()],
            },
            Commit {
                sha: "def5678".into(),
                subject: "lab-view: faster drags (PF5960)".into(),
                files: vec![
                    "crates/scx-lab-view/src/app.rs".into(),
                    "crates/scx-lab/src/run.rs".into()
                ],
            },
        ]
    );
    let e = entry(Some(&old), &new, &log);
    assert_eq!(e.since, Some((3, "0000000003".into())));
    let has = |v: &[String], s: &str| v.iter().any(|l| l.contains(s));
    assert!(
        has(
            &e.cases,
            "cube_cut: new choice blend (one of none, round; default round)"
        ),
        "{:?}",
        e.cases
    );
    assert!(
        has(&e.cases, "cube_cut: sweep grid: 4 -> 8 points"),
        "{:?}",
        e.cases
    );
    assert!(
        has(
            &e.cases,
            "test point a: expected to fail (a known failure) -> match the pin (fixed: scx now matches the pin)"
        ),
        "{:?}",
        e.cases
    );
    assert!(
        has(
            &e.cases,
            "new test point fresh (A point), expected to build where the pin does not; scx builds (volume 64, 6 faces), the pin refuses (Status)"
        ),
        "{:?}",
        e.cases
    );
    assert!(has(&e.cases, "test point gone removed"), "{:?}", e.cases);
    assert!(
        has(&e.cases, "New case new_one: A cube with a hole"),
        "{:?}",
        e.cases
    );
    assert_eq!(
        e.scx,
        vec![
            "cube_cut / a: now builds (volume 8, 7 faces) (was: refuses (blend: TooLarge))"
                .to_string(),
            "cube_cut / b: still builds; volume 27 -> 26.5, faces 7 -> 8".to_string(),
        ]
    );
    assert_eq!(
        e.pin,
        vec!["cube_cut / b: now builds (volume 26.5, 8 faces) (was: refuses (NoRoom))".to_string(),]
    );
    assert_eq!(
        e.results,
        "3 test points run: scx builds 3, the pin builds 2."
    );
    assert!(
        has(&e.rows, "closed [PF100] (open -> done)"),
        "{:?}",
        e.rows
    );
    assert!(has(&e.rows, "worked on [PF102] (open)"), "{:?}", e.rows);
    assert!(!has(&e.rows, "PF101"), "{:?}", e.rows);
    assert_eq!(e.changes.len(), 2);
    assert_eq!(
        e.changes[0].0,
        "The viewer (the page and the Windows program)"
    );
    assert_eq!(
        e.changes[0].1,
        vec!["lab-view: faster drags (PF5960) (def5678)".to_string()]
    );
    assert_eq!(e.changes[1].0, "Case files");
    let html = e.html();
    assert!(html.contains("<section id=\"r4\">"));
    assert!(html.contains("<span class=\"row\">[PF100]</span>"));
    // a volume that moves less than the measure's noise is not reported
    let mut quiet = new.clone();
    quiet.release = 5;
    if let Some(v) = quiet.cases[0].points[1]
        .scx
        .as_mut()
        .and_then(|o| o.volume.as_mut())
    {
        *v *= 1.0 + 1e-9;
    }
    let e = entry(Some(&new), &quiet, &[]);
    assert!(
        e.scx.is_empty() && e.pin.is_empty(),
        "{:?} {:?}",
        e.scx,
        e.pin
    );
    assert!(
        e.results.ends_with("No result moved since r4."),
        "{}",
        e.results
    );
}

/// A release before the notes (no results) is never compared: the entry says so.
#[test]
fn results_not_recorded_are_not_compared() {
    let mut old = snap(
        1,
        vec![case(vec![point(
            "a",
            "2.0",
            "match",
            outcome(true, 8.0, 6, None),
            outcome(true, 8.0, 6, None),
        )])],
        &[],
    );
    old.results = false;
    let new = snap(
        2,
        vec![case(vec![point(
            "a",
            "2.0",
            "match",
            outcome(false, 0.0, 0, Some("x")),
            outcome(true, 8.0, 6, None),
        )])],
        &[],
    );
    let e = entry(Some(&old), &new, &[]);
    assert!(e.scx.is_empty());
    assert!(
        e.results
            .ends_with("r1 has no recorded results, so nothing is compared."),
        "{}",
        e.results
    );
    let e = entry(None, &old, &[]);
    assert_eq!(e.results, "Results not recorded for this release.");
}

/// A point's result from its `scx-lab-pin run` line; a missing file or a failed run is named.
#[test]
fn results_are_read_from_run_lines() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("notes-results");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("cube_cut")).unwrap();
    std::fs::write(
        dir.join("cube_cut/a.json"),
        r#"{"case":"cube_cut","pin":{"outcome":"invalid","rank":1,"not_made":null,"volume":null},"scx":{"outcome":"refused","rank":0,"not_made":{"node":3,"kind":"blend","name":"TooLarge"}}}"#,
    )
    .unwrap();
    std::fs::write(dir.join("cube_cut/b.json"), "scx-lab-pin: timed out\n").unwrap();
    let mut s = snap(
        1,
        vec![case(vec![
            point(
                "a",
                "2.0",
                "match",
                outcome(true, 1.0, 1, None),
                outcome(true, 1.0, 1, None),
            ),
            point(
                "b",
                "2.0",
                "match",
                outcome(true, 1.0, 1, None),
                outcome(true, 1.0, 1, None),
            ),
            point(
                "c",
                "2.0",
                "match",
                outcome(true, 1.0, 1, None),
                outcome(true, 1.0, 1, None),
            ),
        ])],
        &[],
    );
    for p in &mut s.cases[0].points {
        p.scx = None;
        p.pin = None;
    }
    s.attach_results(&dir);
    let p = &s.cases[0].points;
    assert_eq!(
        p[0].scx.as_ref().map(Outcome::words).as_deref(),
        Some("refuses (blend: TooLarge)")
    );
    assert_eq!(p[0].pin.as_ref().map(|o| o.built), Some(false));
    assert_eq!(p[1].error.as_deref(), Some("scx-lab-pin: timed out"));
    assert_eq!(p[2].error.as_deref(), Some("not run"));
}

/// The script's parameters, choices and sweeps as the snapshot reads them.
#[test]
fn a_case_reads_its_parameters() {
    let c = CaseSnap::read("cube_cut", SCRIPT, None);
    assert_eq!(c.error, None);
    assert_eq!(c.about, "A cube with a hole");
    assert_eq!(c.params[0].range, "1 to 4 mm");
    assert_eq!(
        c.params[1].options,
        vec!["none".to_string(), "round".to_string()]
    );
    assert_eq!(c.sweeps, vec![("grid".to_string(), 4)]);
    let bad = CaseSnap::read("broken", "this is not rhai (", None);
    assert!(bad.error.is_some());
}

/// A point gaining a parameter (the case's new one) has not moved; a value changed has. A
/// commit goes under the group most of its files are in. A backfilled release names its rows
/// with today's status, never "closed" or "opened" as if then.
#[test]
fn moves_groups_and_backfilled_rows() {
    let base = || {
        point(
            "a",
            "2.0",
            "match",
            outcome(true, 8.0, 6, None),
            outcome(true, 8.0, 6, None),
        )
    };
    let old = snap(1, vec![case(vec![base()])], &[("PF7", "open")]);
    let mut grown = base();
    grown.values.insert("extra".into(), "on".into());
    let mut shifted = base();
    shifted.name = "b".into();
    let mut old2 = old.clone();
    old2.cases[0].points.push({
        let mut b = base();
        b.name = "b".into();
        b
    });
    shifted.values.insert("w".into(), "3.0".into());
    let mut new = snap(
        2,
        vec![case(vec![grown, shifted])],
        &[("PF7", "open"), ("PF8", "done")],
    );
    new.rows_checked = Some("2026-12-21 at backfill".into());
    let log = parse_log(
        "commit 1111111\tscx-lab: names (PF8)\ncrates/scx-lab/src/case.rs\ncrates/scx-lab/src/script.rs\ncrates/scx-lab-view/src/app.rs\n",
    );
    let mut new_log = log.clone();
    new_log[0].subject.push_str(" and PF7");
    let e = entry(Some(&old2), &new, &new_log);
    assert!(
        e.rows.iter().any(|l| l.starts_with("named [PF7] (open)")),
        "{:?}",
        e.rows
    );
    let e = entry(Some(&old2), &new, &log);
    assert_eq!(
        e.cases,
        vec!["cube_cut: test point b moved: w 2.0 -> 3.0".to_string()]
    );
    assert_eq!(e.changes.len(), 1);
    assert_eq!(e.changes[0].0, "The lab (scripts, runs and checks)");
    assert_eq!(
        e.rows,
        vec!["named [PF8] (done): a row (status as of 2026-12-21 at backfill)".to_string()]
    );
}

#[test]
fn rows_and_the_page() {
    assert_eq!(
        row_ids("fix (PF5977, E1-E4) and PF12; not XPF9 or PF"),
        ["PF12", "PF5977"]
            .iter()
            .map(|s| (*s).to_string())
            .collect()
    );
    let p = page(&[
        (2, "<section id=\"r2\"></section>".into()),
        (5, "<section id=\"r5\"></section>".into()),
    ]);
    let (r5, r2) = (p.find("id=\"r5\"").unwrap(), p.find("id=\"r2\"").unwrap());
    assert!(r5 < r2, "newest first");
    assert!(p.contains("<a href=\"./\">"));
}

/// A known point turned to a derived truth (PF6093): a fix only where scx's body moved;
/// scx's body unchanged is a derived expectation recorded (review 1220zzLS).
#[test]
fn known_to_truth_is_a_fix_only_where_scx_moved() {
    let pin = outcome(true, 63.0, 6, None);
    let words = |before: Outcome, after: Outcome| {
        let old = snap(
            1,
            vec![case(vec![point("a", "2.0", "known", before, pin.clone())])],
            &[],
        );
        let new = snap(
            2,
            vec![case(vec![point("a", "2.0", "truth", after, pin.clone())])],
            &[],
        );
        entry(Some(&old), &new, &[]).cases.join("\n")
    };
    let same = words(outcome(true, 64.0, 6, None), outcome(true, 64.0, 6, None));
    assert!(
        same.contains("(a derived expectation recorded: scx built it already)")
            && !same.contains("fixed"),
        "{same}"
    );
    let moved = words(outcome(true, 64.5, 6, None), outcome(true, 64.0, 6, None));
    assert!(
        moved.contains("(fixed: scx now builds the derived truth the pin misses)"),
        "{moved}"
    );
    let refused = words(
        outcome(false, 0.0, 0, Some("Status")),
        outcome(true, 64.0, 6, None),
    );
    assert!(refused.contains("(fixed: scx now builds"), "{refused}");
}

/// PF7075: a mark on the pin's body moves a point scx has no body at from one figure to the
/// other and leaves the total; only where nothing is to be built does it leave both.
#[test]
fn a_mark_on_the_pins_body_does_not_lower_what_a_user_would_miss() {
    const FILE: &str = r#"points 1
pin 6fc7c8262c

point gap
  note scx refuses a body.
  row PF100
  mode sample
  param w 2.0
  param blend round
  pin {"area":24.0,"edges":12,"faces":7,"outcome":"valid","rank":4,"vertices":8,"volume":8.0}
  expect known
  scx {"area":null,"kind":"unsupported","name":"blend_end_faces","node":1,"outcome":"blend_end_faces","rank":0,"volume":null}
"#;
    let of = |mark: &str| {
        let text = format!("{FILE}{mark}");
        let mut c = CaseSnap::read("cube_cut", SCRIPT, Some(&text));
        assert_eq!(c.error, None);
        for p in &mut c.points {
            p.scx = Some(outcome(false, 0.0, 0, Some("blend: TooLarge")));
            p.pin = Some(outcome(true, 8.0, 7, None));
        }
        let s = snap(1, vec![c], &[("PF100", "open")]);
        assert_eq!(Snapshot::parse(&s.json().line()).as_ref(), Ok(&s));
        entry(None, &s, &[]).results
    };
    let run = "1 test points run: scx builds 0, the pin builds 1.";
    let missed = |pin: usize, doubt: usize| {
        format!(
            "{run} Points a user would miss: 1. At {pin} of them only the pin builds a right \
             body; at {doubt} its body is wrong or not judged and scx builds no right one."
        )
    };
    assert_eq!(of(""), missed(1, 0));
    assert_eq!(of("  pin_wrong a-slug truth 9.0\n"), missed(0, 1));
    assert_eq!(of("  undecided pin\n"), missed(0, 1));
    assert_eq!(of("  pin_wrong a-slug refuse\n"), run);
}
