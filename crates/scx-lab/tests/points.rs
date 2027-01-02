// Written for solidcorex. Apache-2.0.
//! Test points (PF5896): the check CI runs over every point of every published case, and the
//! runner's pass, regress and fixed cases on a cube.

use std::path::PathBuf;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicUsize, Ordering};

use scx_lab::Point;
use scx_lab::case::Value;
use scx_lab::points::Dim;
use scx_lab::points::{
    Agreement, Answer, Checked, Equivalence, Expect, Free, Judged, Kernel, Missed, Passing,
    PinWrong, PointFile, Refused, Right, Runs, Status, TestPoint, Truth, TwinKnown, adopt, check,
    judge, missed, passing, passing_text, report_line, set_pin, twin_base,
};
use scx_lab::run::Mode;

fn cases_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("cases")
}

/// The names `published.txt` lists.
fn published() -> Vec<String> {
    let list = std::fs::read_to_string(cases_dir().join("published.txt"))
        .unwrap_or_else(|e| unreachable!("published.txt: {e}"));
    list.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(str::to_string)
        .collect()
}

/// Every point of every published case, built on scx and judged against its recorded
/// expectation (module docs of `scx_lab::points`). A regression fails; so does a known
/// failure that now matches the pin, until the points file is updated.
/// The published cases whose points are owed their NURBS twins (PF5997): cases and points
/// published after the twins were first recorded. Every other case's points each have theirs;
/// remove a case from here once `scx-lab-pin points twins` has added them.
const TWINS_OWED: [&str; 15] = [
    "acid_10_grazing_union",
    "acid_11_orrery",
    "acid_1_half_torus",
    "acid_2_spline_tray",
    "acid_3_padded_block",
    "acid_4_bored_cube",
    "acid_5_far_box",
    "acid_6_needle_ball",
    "acid_8_drum",
    "acid_9_twisted_loft",
    "disc_rim_overflow",
    "flat_disc_corner",
    "tapered_stadium",
    "torus_box_corner",
    "torus_groove_rim",
];

/// The published cases written since docs/02 4.1 (rule 5): one NURBS twin for each route the case
/// takes, not one a point, so each has one at least.
const TWIN_A_ROUTE: [&str; 19] = [
    "ball_shell_window",
    "cone_foot_round",
    "eccentric_seal_groove",
    "edge_of_one_face",
    "foot_over_split_lines",
    "leaning_side_rounds",
    "pad_corner_rounds",
    "post_in_walls",
    "ramp_foot_edges",
    "ramped_groove_disc",
    "rounds_beside_chamfer",
    "spline_rail",
    "stacked_splines",
    "tilted_notch",
    "tube_on_leg",
    "tube_window_seam",
    "twisted_bar",
    "two_bosses_on_plate",
    "waisted_bore_side",
];

/// PF7275: a point whose solidcore body is marked wrong names a docs/12 entry that holds both
/// figures, the true volume and solidcore's (its area where nothing is to be built), so nobody
/// has to judge the body again. Every points file, published or not.
#[test]
fn every_wrong_pin_body_is_on_record_with_its_truth() {
    let bugs = std::fs::read_to_string(cases_dir().join("../../../docs/12-solidcore-bugs.md"))
        .unwrap_or_else(|e| unreachable!("docs/12: {e}"));
    let entries: std::collections::BTreeMap<&str, Vec<f64>> = bugs
        .split("\n### `")
        .skip(1)
        .filter_map(|e| e.split_once("`\n"))
        .map(|(slug, body)| {
            let digits = body.split(|c: char| !c.is_ascii_digit() && c != '.');
            let numbers = digits.filter_map(|w| w.trim_matches('.').parse().ok());
            (slug, numbers.collect())
        })
        .collect();
    let mut seen = 0;
    for file in std::fs::read_dir(cases_dir()).unwrap_or_else(|e| unreachable!("cases: {e}")) {
        let path = file.unwrap_or_else(|e| unreachable!("cases: {e}")).path();
        if path.extension().is_none_or(|x| x != "points") {
            continue;
        }
        let at = path.display();
        let text = std::fs::read_to_string(&path).unwrap_or_else(|e| unreachable!("{at}: {e}"));
        let points = PointFile::parse(&text).unwrap_or_else(|e| unreachable!("{at}: {e}"));
        for p in &points.points {
            let Some(w) = &p.pin_wrong else { continue };
            let Some(numbers) = entries.get(w.bug.as_str()) else {
                panic!("{at} {}: docs/12 has no entry {}", p.name, w.bug)
            };
            let made = match w.truth {
                Some(_) => p.pin.volume,
                None => p.pin.area,
            };
            // the entries write six decimals, some five
            for v in [w.truth, made].into_iter().flatten() {
                assert!(
                    numbers.iter().any(|n| (n - v).abs() <= 1.1e-5),
                    "{at} {}: docs/12 {} does not state {v}",
                    p.name,
                    w.bug
                );
            }
            seen += 1;
        }
    }
    assert!(seen > 0, "no wrong pin body is marked");
}

/// Says a line of a passing test, which the test harness would keep: straight to stderr.
fn say(line: &str) {
    use std::io::Write as _;
    let _ = writeln!(std::io::stderr(), "{line}");
}

/// The cases with a points file that `published.txt` leaves out, each with its reason. No test
/// here builds their points.
const UNPUBLISHED: [(&str, &str); 0] = [];

/// PF7661: every points file is of a published case, whose points the tests here build, or of one
/// of [`UNPUBLISHED`]. `spline_plate` was in neither, and its points were checked by no run.
#[test]
fn every_points_file_is_of_a_published_case() {
    let listed = published();
    let files = std::fs::read_dir(cases_dir()).unwrap_or_else(|e| unreachable!("cases: {e}"));
    let mut names: Vec<String> = files
        .map(|f| f.unwrap_or_else(|e| unreachable!("cases: {e}")).path())
        .filter(|p| p.extension().is_some_and(|x| x == "points"))
        .filter_map(|p| Some(p.file_stem()?.to_str()?.to_string()))
        .collect();
    names.sort();
    assert!(!names.is_empty());
    let left: Vec<&String> = names
        .iter()
        .filter(|n| !listed.contains(n) && !UNPUBLISHED.iter().any(|(u, _)| u == n))
        .collect();
    assert!(left.is_empty(), "not in published.txt: {left:?}");
    for (name, why) in UNPUBLISHED {
        assert!(
            !why.is_empty() && !listed.iter().any(|n| n == name),
            "{name}: published, or left out without a reason"
        );
    }
}

/// PF8070: a branch's CI run still builds something of every case, and a NURBS point of each
/// case that has one.
#[test]
fn every_case_keeps_a_nurbs_point_in_the_regular_set() {
    let nurbs = |f: &PointFile| {
        let on = Value::Text("on".to_string());
        f.points.iter().any(|p| p.values.get("nurbs") == Some(&on))
    };
    for name in published() {
        let text = std::fs::read_to_string(cases_dir().join(format!("{name}.points")))
            .unwrap_or_else(|e| unreachable!("{name}.points: {e}"));
        let file = PointFile::parse(&text).unwrap_or_else(|e| unreachable!("{name}.points: {e}"));
        let regular = file.regular();
        assert!(!regular.points.is_empty(), "{name}: every point is marked");
        assert!(
            nurbs(&regular) || !nurbs(&file),
            "{name}: every NURBS point is marked `runs full`; leave the cheapest one out"
        );
    }
}

/// Every point on main, on the merge gates and by hand; on a branch's CI run the regular set,
/// and every point of the cases the branch changed ([`Runs`], PF8070). It says what it skipped.
#[test]
fn every_point_of_every_published_case_holds() {
    let setting = std::env::var(Runs::SETTING).ok();
    let runs = Runs::of(setting.as_deref());
    let (mut skipped, mut twins, mut held) = (0, 0, std::collections::BTreeMap::new());
    let mut cases = Vec::new();
    let mut jobs: Vec<(usize, PointFile)> = Vec::new();
    for name in published() {
        let source = std::fs::read_to_string(cases_dir().join(format!("{name}.rhai")))
            .unwrap_or_else(|e| unreachable!("{name}.rhai: {e}"));
        let path = cases_dir().join(format!("{name}.points"));
        let text = std::fs::read_to_string(&path).unwrap_or_else(|e| {
            unreachable!("a published case has a points file: {name}.points: {e}")
        });
        let file = PointFile::parse(&text).unwrap_or_else(|e| unreachable!("{name}.points: {e}"));
        assert!(!file.points.is_empty(), "{name}.points holds no point");
        // the file is the writer's canonical text, so a diff of it is a diff of the points
        assert_eq!(
            file.to_text(),
            text,
            "{name}.points is not canonical: scx-lab points adopt rewrites it"
        );
        // every point has its NURBS twin (PF5997): `scx-lab-pin points add` adds it, `points
        // twins` adds those missing; the cases in TWINS_OWED are owed theirs, and those in
        // TWIN_A_ROUTE have one a route
        let by_route = TWIN_A_ROUTE.contains(&name.as_str());
        assert!(
            !by_route || file.points.iter().any(|p| twin_base(&file, p).is_some()),
            "{name}: no point has a NURBS twin: one for each route the case takes"
        );
        let owed = by_route || TWINS_OWED.contains(&name.as_str());
        for p in file.points.iter().filter(|_| !owed) {
            if let Some(v) = scx_lab::points::twin_values(&p.values) {
                assert!(
                    file.points
                        .iter()
                        .any(|t| t.mode == p.mode && t.values == v),
                    "{name}: point {} has no NURBS twin: scx-lab-pin points twins adds it",
                    p.name
                );
            }
        }
        let whole = file;
        let file = runs.take(&name, &whole);
        for p in whole.points.iter().filter(|p| file.get(&p.name).is_none()) {
            skipped += 1;
            twins += usize::from(twin_base(&whole, p).is_some());
            *held.entry(name.clone()).or_insert(0_usize) += 1;
        }
        // a job is a point with its NURBS twin (the twin gate compares the two)
        for p in file.points.iter().filter(|p| twin_base(&file, p).is_none()) {
            let mut g: Vec<TestPoint> = vec![p.clone()];
            g.extend(
                file.points
                    .iter()
                    .filter(|t| twin_base(&file, t).is_some_and(|b| b.name == p.name))
                    .cloned(),
            );
            jobs.push((
                cases.len(),
                PointFile {
                    pin_commit: file.pin_commit.clone(),
                    points: g,
                },
            ));
        }
        cases.push((name, source, file.points.len()));
    }
    // the jobs are independent builds, so every core takes the next one, whatever its case: a
    // case at a time left most of a CI runner's cores idle behind its slowest point
    let next = AtomicUsize::new(0);
    let done: Vec<OnceLock<_>> = jobs.iter().map(|_| OnceLock::new()).collect();
    let workers = std::thread::available_parallelism().map_or(4, std::num::NonZero::get);
    std::thread::scope(|scope| {
        let handles: Vec<_> = (0..workers.min(jobs.len()))
            .map(|_| {
                scope.spawn(|| {
                    loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        let Some((case, one)) = jobs.get(k) else {
                            break;
                        };
                        let _ = done[k].set(check(&cases[*case].1, one));
                    }
                })
            })
            .collect();
        for h in handles {
            // a point that panicked fails the test with its own message
            if let Err(why) = h.join() {
                std::panic::resume_unwind(why);
            }
        }
    });
    let mut bad = Vec::new();
    let mut total = 0;
    for (i, (name, _, points)) in cases.iter().enumerate() {
        let results: Vec<_> = jobs
            .iter()
            .zip(&done)
            .filter(|((case, _), _)| *case == i)
            .filter_map(|(_, d)| d.get())
            .flatten()
            .collect();
        assert_eq!(results.len(), *points, "{name}: a point's thread died");
        for c in results {
            total += 1;
            if !c.status.passes() {
                bad.push(format!("{name}: {}", report_line(c)));
            }
        }
    }
    let which = setting.as_deref().unwrap_or("not set");
    if skipped == 0 {
        say(&format!(
            "lab points: all {total} run ({}: {which})",
            Runs::SETTING
        ));
    } else {
        let of: Vec<String> = held.iter().map(|(c, n)| format!("{c} {n}")).collect();
        say(&format!(
            "lab points: NOT A FULL RUN ({}: {which}): {total} run, {skipped} skipped, {twins} of \
             them NURBS twins whose twin gate was not checked; main and the merge gates run them. \
             Skipped: {}",
            Runs::SETTING,
            of.join(", ")
        ));
    }
    assert!(total > 0);
    assert!(
        bad.is_empty(),
        "{} of {total} test points do not hold:\n{}",
        bad.len(),
        bad.join("\n")
    );
}

const CUBE: &str = "describe(\"cube\", \"a cube\");\n\
    let s = param(\"s\", 2.0, #{ min: 0.5, max: 4.0, unit: \"mm\" });\n\
    let k = choice(\"k\", \"a\", [\"a\", \"b\"]);\n\
    show(box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), s, s, s));";

fn cube_pin(s: f64) -> Answer {
    Answer {
        rank: 4,
        outcome: "clean".to_string(),
        not_made: None,
        volume: Some(s * s * s),
        area: Some(6.0 * s * s),
        counts: Some([6, 12, 8]),
        smooth: false,
    }
}

fn cube(name: &str, s: f64, pin: Answer, expect: Expect) -> TestPoint {
    let values: Point = [
        ("s".to_string(), Value::Num(s)),
        ("k".to_string(), Value::Text("a".to_string())),
        // the standard switch (PF5895) every case has
        ("nurbs".to_string(), Value::Text("off".to_string())),
    ]
    .into();
    TestPoint {
        name: name.to_string(),
        note: "a cube".to_string(),
        row: Some("PF5896".to_string()),
        signature: None,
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

fn file(points: Vec<TestPoint>) -> PointFile {
    PointFile {
        pin_commit: "6b3886e7c2".to_string(),
        points,
    }
}

fn statuses(f: &PointFile) -> Vec<(String, Status)> {
    check(CUBE, f)
        .into_iter()
        .map(|c| (c.name, c.status))
        .collect()
}

#[test]
fn the_runner_passes_a_point_that_matches_and_regresses_one_that_does_not() {
    // the cube at s = 2 has volume 8: the pin's answer 8 matches; a pin answer of 9 is one
    // scx has regressed from
    let f = file(vec![
        cube("same", 2.0, cube_pin(2.0), Expect::Match),
        cube(
            "off",
            2.0,
            Answer {
                volume: Some(9.0),
                ..cube_pin(2.0)
            },
            Expect::Match,
        ),
    ]);
    let s = statuses(&f);
    assert_eq!(s.first().map(|x| &x.1), Some(&Status::Holds), "{s:?}");
    assert!(
        matches!(s.get(1).map(|x| &x.1), Some(Status::Regressed(_))),
        "{s:?}"
    );
}

/// A point where nothing is to be built (PF6665) holds while scx stops at the node given by the
/// error given, whatever the pin built; a body, or an error of another name, of another kind or
/// at another node (PF6902), regresses it. Its line reads back, and a lab refusal is no kernel's.
#[test]
fn a_refused_point_holds_only_by_its_refusal() {
    let refused = |(node, kind, name): (usize, &str, &str)| {
        Expect::Refused(Refused {
            kind: kind.to_string(),
            name: name.to_string(),
            node,
            bug: "a-slug".to_string(),
        })
    };
    // the cube of side 0 is refused; the pin "built" one of 8
    let source = CUBE.replace("min: 0.5", "min: 0.0");
    let empty = |name: &str, r: (usize, &str, &str)| cube(name, 0.0, cube_pin(2.0), refused(r));
    let made = cube("made", 2.0, cube_pin(2.0), refused((0, "refused", "any")));
    let probe = check(&source, &file(vec![empty("probe", (0, "refused", "any"))]));
    let (node, kind, name) = probe
        .first()
        .and_then(|c| c.answer.as_ref())
        .and_then(|a| a.not_made.as_ref())
        .map_or_else(
            || unreachable!("a cube of side 0 is refused: {probe:?}"),
            Clone::clone,
        );
    let f = file(vec![
        empty("holds", (node, &kind, &name)),
        empty("other", (node, &kind, "any")),
        empty("other_kind", (node, "any", &name)),
        empty("other_node", (node + 1, &kind, &name)),
        made,
    ]);
    let s = check(&source, &f);
    assert_eq!(s.first().map(|c| &c.status), Some(&Status::Holds), "{s:?}");
    for x in s.iter().skip(1) {
        assert!(matches!(x.status, Status::Regressed(_)), "{s:?}");
    }
    let text = f.to_text();
    assert_eq!(PointFile::parse(&text).as_ref(), Ok(&f));
    let line = "expect refused refused any at 0 bug a-slug";
    for bad in [
        "expect refused refused lab_no_edges at 0 bug a-slug",
        "expect refused any bug a-slug",
        "expect refused refused any at 00 bug a-slug",
        "expect refused refused any at -1 bug a-slug",
    ] {
        let bad = text.replace(line, bad);
        assert!(bad != text && PointFile::parse(&bad).is_err());
    }
}

#[test]
fn a_known_failure_holds_until_it_matches_the_pin_and_then_fails_until_adopted() {
    // The pin builds the cube; the point records a failure scx no longer has (scx now builds
    // it and matches): fixed, which fails until the expectation is updated.
    let failure = Answer {
        rank: 0,
        outcome: "blend_trim".to_string(),
        not_made: Some((1, "refused".to_string(), "blend_trim".to_string())),
        volume: None,
        area: None,
        counts: None,
        smooth: false,
    };
    let f = file(vec![cube(
        "was_refused",
        2.0,
        cube_pin(2.0),
        Expect::Known(failure),
    )]);
    let checked = check(CUBE, &f);
    let Some(c) = checked.first() else {
        unreachable!()
    };
    assert_eq!(c.status, Status::Fixed(Agreement::Match));
    assert!(!c.status.passes());
    assert!(
        report_line(c).starts_with("fixed was_refused"),
        "{}",
        report_line(c)
    );
    // adopting it records the fix: the point now expects a match, keeps its row, and holds
    let after = adopt(&f, &checked);
    let Some(p) = after.points.first() else {
        unreachable!()
    };
    assert_eq!(
        (&p.expect, p.row.as_deref()),
        (&Expect::Match, Some("PF5896"))
    );
    assert!(statuses(&after).iter().all(|(_, s)| s.passes()));
    // and the adopted file reads back as written
    assert_eq!(PointFile::parse(&after.to_text()).as_ref(), Ok(&after));
}

#[test]
fn a_point_ahead_of_the_pin_holds_and_a_stale_point_is_named() {
    let pin_refuses = Answer {
        rank: 0,
        outcome: "NoRoom".to_string(),
        not_made: Some((1, "pin".to_string(), "NoRoom".to_string())),
        volume: None,
        area: None,
        counts: None,
        smooth: false,
    };
    // scx is ahead of a pin that refuses: an `ahead` point holds, a `match` point regresses
    let f = file(vec![
        cube("ahead", 2.0, pin_refuses.clone(), Expect::Ahead),
        cube("not_ahead", 2.0, pin_refuses, Expect::Match),
    ]);
    let s = statuses(&f);
    assert_eq!(s.first().map(|x| &x.1), Some(&Status::Holds), "{s:?}");
    assert!(
        matches!(s.get(1).map(|x| &x.1), Some(Status::Regressed(_))),
        "{s:?}"
    );
    // a parameter outside its range, one missing, one extra: stale, by name
    let mut out = cube("out", 2.0, cube_pin(2.0), Expect::Match);
    out.values.insert("s".to_string(), Value::Num(9.0));
    let mut missing = cube("missing", 2.0, cube_pin(2.0), Expect::Match);
    missing.values.remove("k");
    let mut extra = cube("extra", 2.0, cube_pin(2.0), Expect::Match);
    extra.values.insert("z".to_string(), Value::Num(1.0));
    let s = statuses(&file(vec![out, missing, extra]));
    for (i, what) in ["outside its range", "k is not given", "no parameter z"]
        .iter()
        .enumerate()
    {
        assert!(
            matches!(s.get(i).map(|x| &x.1), Some(Status::Stale(w)) if w.contains(what)),
            "{what}: {s:?}"
        );
    }
}

/// A NURBS twin (PF5997): the cube with the switch on is the same cube (a primitive shown has
/// no final operation to convert), so its twin gate holds; a recorded mismatch that no longer
/// happens fails until its line is dropped, and a point that is no twin is not gated.
#[test]
fn a_nurbs_twin_is_gated_against_its_point() {
    use scx_lab::points::{Kernel, TwinKnown, twin_values};
    let base = cube("c", 2.0, cube_pin(2.0), Expect::Match);
    let twin = |known: Vec<TwinKnown>| TestPoint {
        name: "c_nurbs".to_string(),
        values: twin_values(&base.values).unwrap_or_else(|| unreachable!("switch off")),
        equivalence: (!known.is_empty()).then(|| Equivalence {
            required: true,
            why: "a cube".to_string(),
        }),
        judged: std::collections::BTreeMap::new(),
        twin_known: known,
        ..base.clone()
    };
    let f = file(vec![base.clone(), twin(Vec::new())]);
    assert_eq!(
        twin_base(&f, &f.points[1]).map(|b| b.name.as_str()),
        Some("c")
    );
    assert_eq!(twin_base(&f, &f.points[0]), None);
    let s = statuses(&f);
    assert!(s.iter().all(|(_, st)| *st == Status::Holds), "{s:?}");
    let stale = file(vec![
        base.clone(),
        twin(vec![TwinKnown {
            kernel: Kernel::Scx,
            owner: "PF5997".to_string(),
            dims: [Dim::Verdict].into(),
            right: Right::Undecided,
        }]),
    ]);
    let s = statuses(&stale);
    assert!(
        matches!(&s[1].1, Status::Twin(w) if w.contains("now agrees")),
        "{s:?}"
    );
    // the pin's own recorded mismatch is not scx's gate
    let pin_known = file(vec![
        base.clone(),
        twin(vec![TwinKnown {
            kernel: Kernel::Pin,
            owner: "PF5997".to_string(),
            dims: [Dim::Verdict].into(),
            right: Right::Undecided,
        }]),
    ]);
    assert!(
        statuses(&pin_known)
            .iter()
            .all(|(_, st)| *st == Status::Holds)
    );
}

/// t2's substitution tests (1220zzKW): the shipped pin pairs of two twins with recorded
/// shape uncertainty, with evidence taken away. The pin's `post_cross_cut_seam/chamfer_1_nurbs`
/// pair (both valid) with both bodies lost, at combined reach 2e-5, must not stand against its
/// `volume,undecided-shape` line; `groove_tip_in_sphere/chamfer_both_nurbs` with bodies and
/// volumes lost must not stand against `undecided-shape`. Each lost piece is named as new.
#[test]
fn a_recorded_shape_uncertainty_does_not_waive_lost_bodies_or_measurements() {
    use scx_lab::points::{Kernel, twin_compare, twin_stands};
    let pair = |case: &str, name: &str| {
        let path = cases_dir().join(format!("{case}.points"));
        let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{case}: {e}"));
        let f = PointFile::parse(&text).unwrap_or_else(|e| panic!("{case}: {e}"));
        let twin = f
            .points
            .iter()
            .find(|p| p.name == name)
            .unwrap_or_else(|| panic!("{case}/{name}"))
            .clone();
        let base = twin_base(&f, &twin)
            .unwrap_or_else(|| panic!("{case}/{name}: no base"))
            .clone();
        assert!(base.pin.valid() && twin.pin.valid(), "{case}/{name}");
        (base, twin)
    };
    let (base, twin) = pair("post_cross_cut_seam", "chamfer_1_nurbs");
    let diffs = twin_compare((&base.pin, None), (&twin.pin, None), 2e-5);
    let stands = twin_stands(&twin, Kernel::Pin, &diffs);
    assert!(
        stands
            .as_ref()
            .is_err_and(|w| w.contains("new: readback,undecided-patches")),
        "{stands:?}"
    );
    let (mut base, mut twin) = pair("groove_tip_in_sphere", "chamfer_both_nurbs");
    base.pin.volume = None;
    twin.pin.volume = None;
    let diffs = twin_compare((&base.pin, None), (&twin.pin, None), 2e-5);
    let stands = twin_stands(&twin, Kernel::Pin, &diffs);
    assert!(
        stands
            .as_ref()
            .is_err_and(|w| w.contains("new: readback,undecided-patches,undecided-volume")),
        "{stands:?}"
    );
}

/// The published points only one kernel passes at, and those nobody can say of
/// ([`Passing::Undecided`]), by name (PF7075): the lists the case browser shows, and what it
/// leaves out of both, and, as `doubt`, the points where solidcore's body is wrong or unjudged and
/// scx builds no right one ([`missed`]; an undecided point can have both lines). One point a line
/// and no totals, so two changes to it merge.
const PASSING: &str = include_str!("data/passing.txt");

/// A point whose recorded answers, `wrong`, `undecided` or `pin_wrong` line changes may move:
/// judge it by its note first, then edit its line here.
#[test]
fn the_lists_of_points_one_kernel_passes_at_are_the_file() {
    let mut got = Vec::new();
    for case in published() {
        for p in &recorded(&case).points {
            assert_eq!(
                missed(p) == Some(Missed::Pin),
                passing(p) == Passing::Pin,
                "{case} {}",
                p.name
            );
            if missed(p) == Some(Missed::Doubt) {
                got.push(format!("doubt {case} {}", p.name));
            }
            let word = match passing(p) {
                Passing::Scx => "scx",
                Passing::Pin => "pin",
                Passing::Undecided => "undecided",
                Passing::Both | Passing::Neither | Passing::Refusal => continue,
            };
            got.push(format!("{word} {case} {}", p.name));
        }
    }
    got.sort();
    let want: Vec<&str> = PASSING.lines().collect();
    let add: Vec<&String> = (got.iter())
        .filter(|l| !want.contains(&l.as_str()))
        .collect();
    let gone: Vec<&&str> = (want.iter())
        .filter(|l| !got.iter().any(|g| g == *l))
        .collect();
    assert!(
        got == want,
        "points moved between the lists: judge each by its note (`wrong`, `pin_wrong` or \
         `undecided` where there is evidence against a body), then edit tests/data/passing.txt, \
         sorted.\nadd {add:#?}\ntake out {gone:#?}"
    );
}

fn recorded(case: &str) -> PointFile {
    let text = std::fs::read_to_string(cases_dir().join(format!("{case}.points")))
        .unwrap_or_else(|e| unreachable!("{case}.points: {e}"));
    PointFile::parse(&text).unwrap_or_else(|e| unreachable!("{case}.points: {e}"))
}

/// The published points whose recorded body has evidence against it, though its own check, and
/// at some its volume, calls it good: none is ever listed as one kernel's pass.
#[test]
fn a_body_with_evidence_against_it_is_in_neither_list() {
    for (case, names, want) in [
        // solidcore's corner rounds are folded at all nine, whatever the volume (row PF7108); scx
        // cuts them along the crease
        (
            "torus_box_corner",
            &[
                "fold_15_75_r_1_5",
                "fold_16_r_1_25",
                "fold_16_25_r_1",
                "fold_16_25_r_1_25",
                "fold_16_5_r_0_75",
                "fold_16_75_r_0_5",
                "fold_17_r_0_25",
                "fold_17_r_0_5",
                "fold_17_25_r_0_25",
            ][..],
            Passing::Scx,
        ),
        // the pin's body misses a truth derived from neither kernel, and scx's is at it (PF1992,
        // PF7393, PF6375)
        (
            "groove_tip_in_sphere",
            &[
                "narrow_chamfer_nurbs",
                "shallow_chamfer_nurbs",
                "torus_tilt_wrap_nurbs",
                "torus_tilt_wrap_two_nurbs",
                "torus_tilt_between_nurbs",
                "cyl_tilt_chamfer_nurbs",
            ],
            Passing::Scx,
        ),
        // the pin's seam rounds lie up to 3.7e-5 inside the rolling ball, past its body's
        // tolerance (docs/12 round-fit-inside-rolling-ball)
        (
            "concave_square_loft",
            &[
                "seams_unsplit",
                "seams_unsplit_nurbs",
                "seams_from_x",
                "seams_from_x_nurbs",
                "seams_from_x_cw",
                "seams_from_x_cw_nurbs",
                "seams_from_y_cw",
                "seams_from_y_cw_nurbs",
                "seams_from_mx",
                "seams_from_mx_nurbs",
                "leave_first",
                "leave_first_nurbs",
                "design",
                "design_nurbs",
            ],
            Passing::Neither,
        ),
        // the pin's sweep counts the part past the bend's axis negative; scx's body is at the
        // derived volume (PF7160)
        (
            "twisted_star_sweeps",
            &[
                "arc9_hole_vertex",
                "arc9_hole_vertex_nurbs",
                "arc9_along_nurbs",
                "arc9_tips_nurbs",
                "arc9_roots_nurbs",
                "arc9_holes_nurbs",
            ],
            Passing::Scx,
        ),
        // no truth is known
        (
            "ramp_pinched_round",
            &["r6", "r6_nurbs"],
            Passing::Undecided,
        ),
        // the pin rounds a loft off the asked angles; scx's body is on the rolling ball's integral
        (
            "concave_square_loft",
            &[
                "seams_base",
                "seams_base_nurbs",
                "design_base",
                "design_base_nurbs",
            ],
            Passing::Scx,
        ),
        (
            "six_edge_vertex",
            &["tower_in", "tower_in_nurbs", "all_in_nurbs", "mixed_nurbs"],
            Passing::Undecided,
        ),
        (
            "slanted_cut",
            &["chamfer_4", "chamfer_4_nurbs"],
            Passing::Scx,
        ),
        // the volumes agree to the lab's measure, one body is off the truth
        (
            "angled_corner_block",
            &["rim_chamfer_0_25", "rim_chamfer_0_25_nurbs"],
            Passing::Scx,
        ),
        // the same against a truth: solidcore misses it by 0.020
        (
            "variable_fillets",
            &["arc_whole_linear", "arc_whole_linear_nurbs"],
            Passing::Scx,
        ),
    ] {
        let file = recorded(case);
        for name in names {
            let p = file.points.iter().find(|p| p.name == *name);
            assert_eq!(p.map(passing), Some(want), "{case} {name}");
        }
    }
}

/// Acid test 11 pushed 0.0032 past the touch: scx leaves it undecided whether the two overlap (row
/// PF9890). That alone is what is recorded: said to be clear, the point fails, and with the overlap
/// proved it is there to adopt (review 1323T).
#[test]
fn an_undecided_overlap_does_not_hold_by_a_claim_of_clearance() {
    let f = recorded("acid_11_orrery");
    let p = f.points.iter().find(|p| p.name == "just_over_shallow");
    let p = p.unwrap();
    let Expect::Known(was) = &p.expect else {
        panic!("{:?}", p.expect);
    };
    assert_eq!((was.rank, was.outcome.as_str()), (2, "differs"));
    assert_eq!(judge(p, was), Status::Holds);
    let said = |rank: u8, outcome: &str| Answer {
        rank,
        outcome: outcome.to_string(),
        ..was.clone()
    };
    let clear = judge(p, &said(2, scx_lab::apart::CONTRARY));
    assert!(matches!(clear, Status::Regressed(_)), "{clear:?}");
    let overlap = judge(p, &said(4, "clean"));
    assert!(!overlap.passes(), "{overlap:?}");
}

/// A kernel's answer at a 2 mm cube: valid with volume `v`, invalid, or refused.
fn made(v: f64) -> Answer {
    answer(4, "valid", Some(v))
}

fn answer(rank: u8, outcome: &str, volume: Option<f64>) -> Answer {
    Answer {
        rank,
        outcome: outcome.to_string(),
        not_made: (rank == 0).then(|| (1, "refused".to_string(), outcome.to_string())),
        volume,
        area: volume.map(|_| 24.0),
        counts: None,
        smooth: false,
    }
}

#[test]
fn a_kernel_passes_where_it_builds_a_valid_body_not_known_to_be_wrong() {
    let refuses = || answer(0, "blend_trim", None);
    let invalid = || answer(1, "invalid", Some(8.0));
    let known = |pin, scx| cube("p", 2.0, pin, Expect::Known(scx));
    // a match is one answer: both or neither
    assert_eq!(
        passing(&cube("p", 2.0, made(8.0), Expect::Match)),
        Passing::Both
    );
    assert_eq!(
        passing(&cube("p", 2.0, refuses(), Expect::Match)),
        Passing::Neither
    );
    // a refusal and an invalid body are no pass, for either kernel
    for no in [refuses(), invalid()] {
        assert_eq!(
            passing(&cube("p", 2.0, no.clone(), Expect::Ahead)),
            Passing::Scx
        );
        assert_eq!(passing(&known(made(8.0), no.clone())), Passing::Pin);
        assert_eq!(passing(&known(no.clone(), made(8.0))), Passing::Scx);
        assert_eq!(passing(&known(no, refuses())), Passing::Neither);
    }
    // two valid bodies apart: undecided until one is known to be wrong
    let mut p = known(made(8.0), made(9.0));
    assert_eq!(passing(&p), Passing::Undecided);
    for (wrong, want) in [
        (vec![Kernel::Scx], Passing::Pin),
        (vec![Kernel::Pin], Passing::Scx),
        (vec![Kernel::Scx, Kernel::Pin], Passing::Neither),
    ] {
        p.judged = wrong.into_iter().map(|k| (k, Judged::Wrong)).collect();
        assert_eq!(passing(&p), want);
    }
    // a wrong body is no pass where the other kernel refuses either
    let mut p = known(made(8.0), refuses());
    p.judged = [(Kernel::Pin, Judged::Wrong)].into();
    assert_eq!(passing(&p), Passing::Neither);
    assert_eq!(passing_text(&p)[1], "wrong body");
    // the same said with its docs/12 entry, beside which no other line judges the pin's body
    p.judged.clear();
    p.pin_wrong = Some(PinWrong {
        bug: "a-slug".to_string(),
        truth: Some(8.5),
    });
    assert_eq!(passing(&reread(&p)), Passing::Neither);
    p.judged = [(Kernel::Pin, Judged::Undecided)].into();
    assert!(PointFile::parse(&file(vec![p]).to_text()).is_err());
    // one nobody can judge is no pass, and does not make the other kernel's one either
    for scx in [refuses(), made(8.0)] {
        let mut p = known(made(9.0), scx);
        p.judged = [(Kernel::Pin, Judged::Undecided)].into();
        assert_eq!(passing(&p), Passing::Undecided);
    }
    // a match with evidence against one body is nobody's pass; against both, neither's
    let mut p = cube("p", 2.0, made(8.0), Expect::Match);
    for k in [Kernel::Scx, Kernel::Pin] {
        p.judged = [(k, Judged::Wrong)].into();
        assert_eq!(passing(&p), Passing::Undecided);
    }
    p.judged.insert(Kernel::Scx, Judged::Wrong);
    assert_eq!(passing(&p), Passing::Neither);
    // the lab's own refusal is no kernel's answer
    assert_eq!(
        passing(&known(made(8.0), answer(0, "lab_no_edge", None))),
        Passing::Undecided
    );
}

/// A free corner's point (PF7097) claims nothing of the pin's corner: nobody passes alone there,
/// unless a line of the point's own judges a body.
#[test]
fn a_free_corner_is_no_pass_of_scx_alone() {
    let mut p = cube("p", 2.0, made(8.5), Expect::Free(Free { tol: 2.0 }));
    assert_eq!(passing(&p), Passing::Undecided);
    assert_eq!(missed(&p), None);
    p.judged = [(Kernel::Pin, Judged::Wrong)].into();
    assert_eq!(passing(&p), Passing::Scx);
    p.judged = [(Kernel::Scx, Judged::Undecided)].into();
    assert_eq!(passing(&p), Passing::Undecided);
}

#[test]
fn a_truth_and_a_right_refusal_decide_who_passes() {
    let truth_of = |volume| Truth {
        volume,
        tol: 0.001,
        bug: "a-slug".to_string(),
    };
    let truth = |pin| passing(&cube("p", 2.0, pin, Expect::Truth(truth_of(8.0))));
    assert_eq!(truth(made(8.0005)), Passing::Both);
    assert_eq!(truth(made(8.01)), Passing::Scx);
    assert_eq!(truth(answer(0, "TooLarge", None)), Passing::Scx);
    // a volume does not settle evidence against scx's shape, whether solidcore reaches it, misses
    // it or refuses: by the point's own line, and by a twin's
    let shape = |right| {
        vec![TwinKnown {
            kernel: Kernel::Scx,
            owner: "PF5896".to_string(),
            dims: [Dim::Shape].into(),
            right,
        }]
    };
    for (judged, twin, want) in [
        (Some(Judged::Undecided), vec![], Passing::Undecided),
        (None, shape(Right::Undecided), Passing::Undecided),
        (None, shape(Right::Analytic), Passing::Neither),
    ] {
        for pin in [made(8.01), answer(0, "TooLarge", None), made(8.0005)] {
            let reaches = pin == made(8.0005);
            let mut p = cube("p_nurbs", 2.0, pin, Expect::Truth(truth_of(8.0)));
            p.judged = judged.iter().map(|j| (Kernel::Scx, *j)).collect();
            p.twin_known = twin.clone();
            p.equivalence = (!twin.is_empty()).then(|| Equivalence {
                required: true,
                why: "the same cube".to_string(),
            });
            let want = match want {
                Passing::Neither if reaches => Passing::Pin,
                w => w,
            };
            assert_eq!(passing(&reread(&p)), want, "{p:?}");
        }
    }
    // solidcore's miss is a miss whatever is unknown of its shape
    let mut p = cube("p", 2.0, made(8.01), Expect::Truth(truth_of(8.0)));
    p.judged = [(Kernel::Pin, Judged::Undecided)].into();
    assert_eq!(passing(&reread(&p)), Passing::Scx);
    // nothing is to be built: in neither list
    let refused = Expect::Refused(Refused {
        kind: "refused".to_string(),
        name: "trim_only_touches".to_string(),
        node: 2,
        bug: "a-slug".to_string(),
    });
    assert_eq!(
        passing(&cube("p", 2.0, made(8.0), refused)),
        Passing::Refusal
    );
}

/// Two rows may each own some of one kernel's dimensions, a line each (t2 1222xO): the point
/// stands as its worst line says, whichever comes first in the file.
#[test]
fn every_twin_line_of_a_kernel_judges_its_body() {
    let line = |owner: &str, dim, right| TwinKnown {
        kernel: Kernel::Scx,
        owner: owner.to_string(),
        dims: [dim].into(),
        right,
    };
    let patches = line("PF7235", Dim::Patches, Right::Analytic);
    for (other, want) in [
        (
            line("PF6008", Dim::Volume, Right::Analytic),
            Passing::Neither,
        ),
        (
            line("PF6008", Dim::Shape, Right::Undecided),
            Passing::Undecided,
        ),
    ] {
        for lines in [
            vec![patches.clone(), other.clone()],
            vec![other.clone(), patches.clone()],
        ] {
            let refused = answer(0, "BlendFailed", None);
            let mut p = cube("p_nurbs", 2.0, refused, Expect::Ahead);
            p.twin_known = lines;
            p.equivalence = Some(Equivalence {
                required: true,
                why: "the same cube".to_string(),
            });
            assert_eq!(passing(&p), want);
            // the file holds them in one order, the first dimension's row first
            p.twin_known = vec![patches.clone(), other.clone()];
            assert_eq!(passing(&reread(&p)), want);
        }
    }
}

#[test]
fn a_nurbs_twin_is_judged_by_its_own_bodies() {
    let twin_of = |kernel, dims: &[Dim], right| {
        let mut p = cube(
            "p_nurbs",
            2.0,
            answer(0, "BlendFailed", None),
            Expect::Ahead,
        );
        p.twin_known = vec![TwinKnown {
            kernel,
            owner: "PF5896".to_string(),
            dims: dims.iter().copied().collect(),
            right,
        }];
        p.equivalence = Some(Equivalence {
            required: true,
            why: "the same cube".to_string(),
        });
        passing(&p)
    };
    let twin = |kernel, dim, right| twin_of(kernel, &[dim], right);
    // the same solid with a patch in two faces (row PF6495) is a right body, whoever is right
    // about the faces
    for right in [Right::Undecided, Right::Analytic] {
        assert_eq!(
            twin(Kernel::Scx, Dim::Faces([6, 7]), right),
            Passing::Scx,
            "{right:?}"
        );
    }
    // but not beside a shape nobody could compare (t2 1226Y): that one is still open, and a
    // shape apart with the analytic one right is a wrong body
    let faces = Dim::Faces([6, 7]);
    for (other, right, want) in [
        (Dim::UndecidedShape, Right::Undecided, Passing::Undecided),
        (Dim::Shape, Right::Undecided, Passing::Undecided),
        (Dim::Shape, Right::Analytic, Passing::Neither),
    ] {
        assert_eq!(twin_of(Kernel::Scx, &[faces, other], right), want);
    }
    // scx's twin has another volume and the analytic one is right: a wrong body
    assert_eq!(
        twin(Kernel::Scx, Dim::Volume, Right::Analytic),
        Passing::Neither
    );
    // nobody knows which is right: no pass
    for d in [Dim::Verdict, Dim::Volume, Dim::Shape, Dim::UndecidedShape] {
        assert_eq!(twin(Kernel::Scx, d, Right::Undecided), Passing::Undecided);
    }
    // not where the twin is right, only patches differ, or it is the pin's, which built nothing
    for (k, d, r) in [
        (Kernel::Scx, Dim::Volume, Right::Nurbs),
        (Kernel::Scx, Dim::Patches, Right::Undecided),
        (Kernel::Scx, Dim::Patches, Right::Analytic),
        (Kernel::Pin, Dim::Volume, Right::Analytic),
    ] {
        assert_eq!(twin(k, d, r), Passing::Scx);
    }
}

/// `p` written and read again, as a refresh leaves it for the next reader.
fn reread(p: &TestPoint) -> TestPoint {
    let want = file(vec![p.clone()]);
    let got = PointFile::parse(&want.to_text()).unwrap_or_else(|e| unreachable!("{e}"));
    assert_eq!(got, want);
    got.points
        .into_iter()
        .next()
        .unwrap_or_else(|| unreachable!())
}

#[test]
fn a_judgement_reads_back() {
    let mut p = cube("p", 2.0, made(8.0), Expect::Known(made(9.0)));
    for (judged, line) in [
        (
            vec![(Kernel::Scx, Judged::Wrong), (Kernel::Pin, Judged::Wrong)],
            "\n  wrong scx pin\n",
        ),
        (
            vec![
                (Kernel::Scx, Judged::Undecided),
                (Kernel::Pin, Judged::Wrong),
            ],
            "\n  wrong pin\n  undecided scx\n",
        ),
    ] {
        p.judged = judged.into_iter().collect();
        let text = file(vec![p.clone()]).to_text();
        assert!(text.contains(line), "{text}");
        assert_eq!(reread(&p), p);
    }
    // one kernel is not both, and a kernel with no valid body built no wrong one
    p.judged = [(Kernel::Pin, Judged::Wrong)].into();
    let twice = file(vec![p.clone()])
        .to_text()
        .replace("  wrong pin\n", "  wrong pin\n  undecided pin\n");
    assert!(PointFile::parse(&twice).is_err());
    p.pin = answer(0, "TooLarge", None);
    assert!(PointFile::parse(&file(vec![p]).to_text()).is_err());
}

#[test]
fn a_refresh_never_makes_a_pass_at_a_judged_point() {
    let refuses = || answer(0, "TooLarge", None);
    for judged in [Judged::Wrong, Judged::Undecided] {
        // scx refuses, solidcore's body is judged: the same body keeps the judgement
        let mut p = cube("p", 2.0, made(8.0), Expect::Known(refuses()));
        p.judged = [(Kernel::Pin, judged)].into();
        assert!(!set_pin(&mut p, made(8.0)));
        assert_eq!(p.judged, [(Kernel::Pin, judged)].into());
        // another body is not judged, and is no pass
        assert!(set_pin(&mut p, made(8.1)));
        let mut p = reread(&p);
        assert_eq!(p.judged, [(Kernel::Pin, Judged::Undecided)].into());
        assert_eq!(passing(&p), Passing::Undecided);
        // nor by way of a refusal
        assert!(!set_pin(&mut p, refuses()));
        let mut p = reread(&p);
        assert_eq!(passing(&p), Passing::Neither);
        assert!(set_pin(&mut p, made(8.2)));
        assert_eq!(passing(&reread(&p)), Passing::Undecided);
    }
    // solidcore refused where scx's body is wrong, and now builds
    let mut p = cube("p", 2.0, refuses(), Expect::Ahead);
    p.judged = [(Kernel::Scx, Judged::Wrong)].into();
    assert!(set_pin(&mut p, made(8.0)));
    assert_eq!(passing(&reread(&p)), Passing::Undecided);
    // a point nobody judged is sorted by its answers alone
    let mut p = cube("p", 2.0, refuses(), Expect::Known(refuses()));
    assert!(!set_pin(&mut p, made(8.0)));
    assert_eq!(passing(&p), Passing::Pin);
}

#[test]
fn adopting_a_judged_point_makes_no_pass() {
    let refuses = || answer(0, "TooLarge", None);
    let fixed = |p: &TestPoint, to, a: Answer| {
        let checked = [Checked {
            name: p.name.clone(),
            status: Status::Fixed(to),
            answer: Some(a),
            remark: None,
        }];
        reread(&adopt(&file(vec![p.clone()]), &checked).points[0])
    };
    // scx comes to agree with a body known to be wrong
    let mut p = cube("p", 2.0, made(8.0), Expect::Known(refuses()));
    p.judged = [(Kernel::Pin, Judged::Wrong)].into();
    let mut p = fixed(&p, Agreement::Match, made(8.0));
    assert_eq!(p.expect, Expect::Match);
    assert_eq!(p.judged.get(&Kernel::Pin), Some(&Judged::Wrong));
    assert_eq!(passing(&p), Passing::Undecided);
    // and solidcore then refuses: scx's body is still not judged
    set_pin(&mut p, refuses());
    let p = reread(&p);
    assert_eq!(passing(&p), Passing::Neither);
    assert_eq!(
        passing(&fixed(&p, Agreement::Ahead, made(8.0))),
        Passing::Undecided
    );
    // scx's wrong body replaced by another where solidcore refuses
    let mut p = cube("p", 2.0, refuses(), Expect::Known(made(9.0)));
    p.judged = [(Kernel::Scx, Judged::Wrong)].into();
    assert_eq!(
        passing(&fixed(&p, Agreement::Ahead, made(8.0))),
        Passing::Undecided
    );
    // with nothing against either, it passes
    let p = cube("p", 2.0, refuses(), Expect::Known(refuses()));
    assert_eq!(
        passing(&fixed(&p, Agreement::Ahead, made(8.0))),
        Passing::Scx
    );
}
