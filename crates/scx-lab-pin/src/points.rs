// Written for solidcorex. Apache-2.0.
//! The pin's side of test points (PF5896): the pin's recorded answer at each point of a case's
//! points file, taken and refreshed here (the lab itself never links the pin), and new points
//! made from what both kernels do.
//!
//! `scx-lab-pin points refresh CASE.rhai FILE.points --pin SHA` rebuilds each point on the
//! pinned solidcore and rewrites its pin answer and the file's pin commit (after a repin),
//! saying for each `truth` point (PF6093) how far the pin's new answer is from the truth, and
//! when it reaches it, that its docs/12 entry is due for review. Where the pin's answer changed
//! at a point whose body is marked wrong (`pin_wrong`), nothing is written: the mark is of the old
//! body, so the new answer is judged first ([`refresh`]);
//! `scx-lab-pin points add CASE.rhai FILE.points NAME [k=v ...] [--note T] [--row PFxxxx]
//! [--signature S] [--mode M] --pin SHA` appends a point at the values (the rest at their
//! defaults), its expectation what scx does against the pin's answer;
//! `scx-lab-pin points twins CASE.rhai FILE.points [--write] [--owners FILE]` builds the NURBS
//! twin (PF5997: the same values, `nurbs` on) of every point that has none on both kernels,
//! prints each kernel's twin gate ([`scx_lab::points::twin_compare`]) and, with `--write`, adds
//! the twins after their points, every mismatch owned by a row from the owners file. A twin
//! belongs to an input (mode and values), not a name: one per input, and none written for an input
//! a `truth` point holds, under whatever name: it waits for review ([`truth_twin_held`]).

use std::fmt::Write as _;

use scx_lab::Point;
use scx_lab::json::Json;
use scx_lab::points::{
    Agreement, Answer, Equivalence, Expect, Judged, Kernel, PointFile, Right, TWIN_SUFFIX,
    TestPoint, Truth, TwinDiff, TwinKnown, agreement, diff_dims, diff_text, new_point, scx_run,
    set_pin, twin_base, twin_compare, twin_stands, twin_values,
};
use scx_lab::run::Mode;

use crate::side::{self, PinRun};

/// The pin's answer from its run: valid is rank 4, two shapes that do not stand
/// as the script says 2, a check that failed or could not run 1,
/// not made 0; the volume and area are the pin's own, the counts those of its own record.
#[must_use]
pub fn answer_of_pin(p: &PinRun) -> Answer {
    Answer {
        rank: p.outcome.rank,
        outcome: p.outcome.name.clone(),
        not_made: p
            .not_made
            .as_ref()
            .map(|n| (n.node, n.kind.clone(), n.name.clone())),
        volume: p.volume.as_ref().and_then(|v| v.as_ref().ok().copied()),
        area: p.area.as_ref().and_then(|a| a.as_ref().ok().copied()),
        counts: p.counts,
        smooth: false,
    }
}

/// The pin's answer for the case `source` at `values` under `mode`: "Certify geometry" on for
/// Prove, off for Sample, as the lab's run compares them (PF5984, [`side::run_asked`]).
///
/// # Errors
///
/// The script's, at those values.
pub fn pin_answer(source: &str, values: &Point, mode: Mode) -> Result<Answer, String> {
    let case = scx_lab::load(source, values).map_err(|e| e.to_string())?;
    Ok(answer_of_pin(&pin_run(&case, mode)))
}

/// The pin's run of `case` under `mode` ([`pin_answer`]).
fn pin_run(case: &scx_lab::Case, mode: Mode) -> PinRun {
    side::run_asked(case, crate::view::Asks::NONE, mode == Mode::Prove, &|| 0.0)
}

/// `file` with every point's pin answer rebuilt on the pin, and the file's pin commit `sha`.
/// Returns the file, a line per point saying whether its answer changed and per NURBS twin
/// whether the pin's twin gate stands against its recorded `twin pin` line (or its absence),
/// and whether every twin's does.
///
/// # Errors
///
/// A point's values not fitting the case, and every point marked `pin_wrong` whose answer
/// changed, with its docs/12 slug: the mark was made for another body.
pub fn refresh(
    source: &str,
    file: &PointFile,
    sha: &str,
) -> Result<(PointFile, Vec<String>, bool), String> {
    let mut out = file.clone();
    out.pin_commit = sha.to_string();
    let mut lines = Vec::new();
    let mut runs = std::collections::BTreeMap::new();
    let mut unjudged = Vec::new();
    for p in &mut out.points {
        let (answer, reach, body) =
            pin_with_reach(source, &p.values, p.mode).map_err(|e| format!("{}: {e}", p.name))?;
        lines.push(format!(
            "{} {}",
            p.name,
            if answer == p.pin {
                "unchanged"
            } else {
                "changed"
            }
        ));
        lines.extend(truth_line(p, &answer));
        unjudged.extend(unjudged_line(p, &answer));
        if set_pin(p, answer.clone()) {
            lines.push(format!(
                "{} the pin's body changed: it is `undecided pin` now, judge it again",
                p.name
            ));
        }
        runs.insert(p.name.clone(), (answer, reach, body));
    }
    if !unjudged.is_empty() {
        return Err(format!(
            "not refreshed, the pin's answer changed where its body is marked wrong:\n{}\n\
             judge each new answer against its docs/12 entry; take the pin_wrong line out to \
             refresh, and put it back only where the new body is wrong too",
            unjudged.join("\n")
        ));
    }
    // each twin's pin gate against its recorded lines, as CI's check does scx's (t2 1220zzKC:
    // the pin's exceptions are rechecked here, not only when the twin is made)
    let mut stands = true;
    for p in &out.points {
        let Some(base) = twin_base(&out, p) else {
            continue;
        };
        let (Some((a0, r0, b0)), Some((a1, r1, b1))) = (runs.get(&base.name), runs.get(&p.name))
        else {
            continue;
        };
        let gate = twin_compare((a0, b0.as_ref()), (a1, b1.as_ref()), r0 + r1);
        match twin_stands(p, Kernel::Pin, &gate) {
            Ok(()) => lines.push(format!("{} twin pin stands", p.name)),
            Err(w) => {
                stands = false;
                lines.push(format!("{} twin pin: {w}", p.name));
            }
        }
    }
    Ok((out, lines, stands))
}

/// A point marked `pin_wrong` whose pin answer changed (any measure of a body, or a refusal in
/// its place): its name, docs/12 slug and both answers. `None` for any other.
fn unjudged_line(p: &TestPoint, pin: &Answer) -> Option<String> {
    let bug = &p.pin_wrong.as_ref().filter(|_| *pin != p.pin)?.bug;
    Some(format!(
        "{} (docs/12 {bug}): {} -> {}",
        p.name,
        p.pin.json().line(),
        pin.json().line()
    ))
}

/// A truth point's line at refresh (PF6093): the pin's new answer against the truth, and the
/// time to review its docs/12 entry once it reaches it (reported, never failed). `None` for a
/// point of another expectation.
#[must_use]
pub fn truth_line(p: &TestPoint, pin: &Answer) -> Option<String> {
    let Expect::Truth(t) = &p.expect else {
        return None;
    };
    Some(format!(
        "{} the pin {}{}",
        p.name,
        t.standing(pin),
        if t.reaches(pin) {
            format!(
                ": it reaches the truth now; review docs/12 {} (every case it names) before retiring it",
                t.bug
            )
        } else {
            format!(" (docs/12 {} stands)", t.bug)
        }
    ))
}

/// A new point at `values`, built on both kernels.
///
/// # Errors
///
/// As [`new_point`]; a name already in the file.
#[allow(clippy::too_many_arguments)]
pub fn add(
    source: &str,
    file: &mut PointFile,
    name: &str,
    note: &str,
    row: Option<&str>,
    signature: Option<&str>,
    mode: Mode,
    values: &Point,
    known: bool,
) -> Result<TestPoint, String> {
    if file.get(name).is_some() {
        return Err(format!("point {name} is already in the file"));
    }
    let case = scx_lab::load(source, values).map_err(|e| e.to_string())?;
    let pin = pin_answer(source, &case.point, mode)?;
    let p = new_point(
        source, name, note, row, signature, mode, values, &pin, known,
    )?;
    file.points.push(p.clone());
    Ok(p)
}

/// One point's NURBS twin as `twins` builds it (PF5997): both kernels at the point and at its
/// twin, and each kernel's twin gate ([`scx_lab::points::twin_compare`]).
#[derive(Debug, Clone)]
pub struct TwinRun {
    /// The twin's name: the point's and [`TWIN_SUFFIX`].
    pub name: String,
    /// The point it is the twin of.
    pub base: String,
    /// scx at the point and at the twin.
    pub scx: [Answer; 2],
    /// The pin at the point and at the twin.
    pub pin: [Answer; 2],
    /// scx's twin gate: its discrepancies.
    pub scx_gate: Vec<TwinDiff>,
    /// The pin's twin gate: its discrepancies.
    pub pin_gate: Vec<TwinDiff>,
    /// scx at the twin against the pin at the twin.
    pub agreement: Agreement,
}

impl TwinRun {
    /// The run as one JSON line's object.
    #[must_use]
    pub fn json(&self) -> Json {
        let gate = |g: &Vec<TwinDiff>| {
            if g.is_empty() {
                Json::from("same")
            } else {
                Json::from(diff_text(g).as_str())
            }
        };
        Json::obj()
            .with("twin", self.name.as_str())
            .with("base", self.base.as_str())
            .with("scx_off", self.scx[0].json())
            .with("scx_on", self.scx[1].json())
            .with("pin_off", self.pin[0].json())
            .with("pin_on", self.pin[1].json())
            .with("scx_gate", gate(&self.scx_gate))
            .with("pin_gate", gate(&self.pin_gate))
            .with(
                "scx_vs_pin_on",
                match &self.agreement {
                    Agreement::Match => "match".to_string(),
                    Agreement::Ahead => "ahead".to_string(),
                    Agreement::Differ(w) => w.clone(),
                },
            )
    }
}

/// The pin's answer, its body's tolerance (0 where none was made) and its body read into scx
/// (where it read).
fn pin_with_reach(
    source: &str,
    values: &Point,
    mode: Mode,
) -> Result<(Answer, f64, Option<scx_brep::Brep>), String> {
    let case = scx_lab::load(source, values).map_err(|e| e.to_string())?;
    let run = pin_run(&case, mode);
    let body = match &run.read {
        Some(side::Read::Opened(b)) => Some(b.clone()),
        _ => None,
    };
    Ok((answer_of_pin(&run), run.tolerance.unwrap_or(0.0), body))
}

/// The NURBS twin of `p` built on both kernels, with both twin gates.
///
/// # Errors
///
/// A point whose switch is not off; the script's, at either point.
pub fn twin_run(source: &str, p: &TestPoint) -> Result<TwinRun, String> {
    let values =
        twin_values(&p.values).ok_or_else(|| format!("{}: the NURBS switch is not off", p.name))?;
    let twin = TestPoint {
        values: values.clone(),
        ..p.clone()
    };
    let (s0, b0) = scx_run(source, p)?;
    let (s1, b1) = scx_run(source, &twin)?;
    let reach = b0.as_ref().map_or(0.0, scx_lab::pin::resolution)
        + b1.as_ref().map_or(0.0, scx_lab::pin::resolution);
    let scx_gate = twin_compare((&s0, b0.as_ref()), (&s1, b1.as_ref()), reach);
    let (p0, r0, q0) = pin_with_reach(source, &p.values, p.mode)?;
    let (p1, r1, q1) = pin_with_reach(source, &values, p.mode)?;
    // the pin's bodies as read into scx, compared by scx's sampling
    let pin_gate = twin_compare((&p0, q0.as_ref()), (&p1, q1.as_ref()), r0 + r1);
    let agreement = agreement(&s1, &p1);
    Ok(TwinRun {
        name: format!("{}{TWIN_SUFFIX}", p.name),
        base: p.name.clone(),
        scx: [s0, s1],
        pin: [p0, p1],
        scx_gate,
        pin_gate,
        agreement,
    })
}

/// What owns a twin's discrepancies, from `--owners`: per twin name and what, the owner of
/// a scx-against-pin difference (`expect`: its row), of each kernel's twin-gate discrepancy
/// (`scx`, `pin`: the owner and the side that is right, as `OWNER SIDE`), and the twin's
/// equivalence (`equivalence`: `required WHY` or `explained WHY`).
pub type Owners = std::collections::BTreeMap<(String, String), String>;

/// Reads an owners file: lines `TWIN expect OWNER`, `TWIN scx|pin OWNER SIDE` (SIDE
/// analytic, nurbs, both or undecided: the side that is right) and `TWIN equivalence
/// required|explained WHY`; `#` comments.
///
/// # Errors
///
/// A line not of that form.
pub fn parse_owners(text: &str) -> Result<Owners, String> {
    let mut out = Owners::new();
    for (i, l) in text.lines().enumerate() {
        let l = l.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let w: Vec<&str> = l.splitn(3, ' ').collect();
        let ok = match w.as_slice() {
            [_, "expect", o] => !o.contains(' '),
            [_, "scx" | "pin", o] => o
                .split_once(' ')
                .is_some_and(|(_, side)| Right::from_word(side).is_some()),
            [_, "equivalence", rest] => {
                rest.starts_with("required ") || rest.starts_with("explained ")
            }
            _ => false,
        };
        let ([name, what, owner], true) = (w.as_slice(), ok) else {
            return Err(format!(
                "owners line {}: `TWIN expect OWNER`, `TWIN scx|pin OWNER \
                 analytic|nurbs|both|undecided` or `TWIN equivalence required|explained WHY`",
                i + 1
            ));
        };
        out.insert(
            ((*name).to_string(), (*what).to_string()),
            (*owner).to_string(),
        );
    }
    Ok(out)
}

/// Why the twin `name` of a truth point is not written (PF6093 review 1220zzLS): whether the
/// truth applies at the twin is a question for its derivation, not for a run. A volume that
/// happens to agree cannot show the twin is the same solid, and a twin written as `known`
/// against the pin would lose the truth's figure, so that a later scx at the pin's volume
/// would be adopted as a fix. The twin is left to be written by hand (`expect truth ...` once
/// its truth is derived or shown to be the base's).
#[must_use]
pub fn truth_twin_held(name: &str, truth: &Truth, scx: &Answer) -> String {
    format!(
        "{name}: not written: the twin of a truth point waits for review (scx there {}; write \
         its expectation by hand, `expect truth V tol T bug SLUG` once its truth is derived)",
        truth.standing(scx)
    )
}

/// The twin point `t` records, its mismatches owned by `owners`: its expectation scx's
/// answer at the twin against the pin's (a difference a known failure of its `expect`
/// owner), and a `twin` line per kernel whose gate fails.
///
/// # Errors
///
/// A mismatch with no owner, or a truth point's twin ([`truth_twin_held`]).
pub fn twin_point(base: &TestPoint, t: &TwinRun, owners: &Owners) -> Result<TestPoint, String> {
    let owner = |what: &str| owners.get(&(t.name.clone(), what.to_string())).cloned();
    let no_owner = |what: &str, w: &str| {
        format!(
            "{}: {what} differs ({w}): give its owner (`{} {what} OWNER` in --owners)",
            t.name, t.name
        )
    };
    if let Expect::Truth(truth) = &base.expect {
        return Err(truth_twin_held(&t.name, truth, &t.scx[1]));
    }
    let row = owner("expect");
    let expect = match &t.agreement {
        // a free corner's twin is one too, or a failure with an owner: the pin's figures alone
        // never make it a match, its tangency not held (PF7097)
        _ if matches!(&base.expect, Expect::Free(f) if f.holds(&t.scx[1], &t.pin[1])) => {
            base.expect.clone()
        }
        a if matches!(&base.expect, Expect::Free(_)) => {
            if row.is_none() {
                let why = match a {
                    Agreement::Differ(w) => w.as_str(),
                    _ => "the free corner's tangency or volume does not hold",
                };
                return Err(no_owner("expect", why));
            }
            Expect::Known(t.scx[1].clone())
        }
        // the base's refusal is the twin's too: nothing is to be built at either
        _ if matches!(&base.expect, Expect::Refused(r) if r.holds(&t.scx[1])) => {
            base.expect.clone()
        }
        // a known failure's twin with an owner is one too, where the pin fails alike as well
        _ if row.is_some() && matches!(&base.expect, Expect::Known(_)) => {
            Expect::Known(t.scx[1].clone())
        }
        Agreement::Match => Expect::Match,
        Agreement::Ahead => Expect::Ahead,
        Agreement::Differ(w) => {
            if row.is_none() {
                return Err(no_owner("expect", w));
            }
            Expect::Known(t.scx[1].clone())
        }
    };
    let mut twin_known = Vec::new();
    for (kernel, gate) in [(Kernel::Scx, &t.scx_gate), (Kernel::Pin, &t.pin_gate)] {
        if !gate.is_empty() {
            let o =
                owner(kernel.word()).ok_or_else(|| no_owner(kernel.word(), &diff_text(gate)))?;
            let (o, side) = o
                .split_once(' ')
                .ok_or_else(|| format!("{}: {} owner without its side", t.name, kernel.word()))?;
            twin_known.push(TwinKnown {
                kernel,
                owner: o.to_string(),
                dims: diff_dims(gate),
                right: Right::from_word(side).unwrap_or(Right::Undecided),
            });
        }
    }
    let equivalence = if twin_known.is_empty() {
        None
    } else {
        let e = owner("equivalence").ok_or_else(|| {
            format!(
                "{}: give its equivalence (`{} equivalence required|explained WHY` in --owners)",
                t.name, t.name
            )
        })?;
        let (k, why) = e.split_once(' ').unwrap_or((&e, ""));
        Some(Equivalence {
            required: k == "required",
            why: why.to_string(),
        })
    };
    let mut note = format!("NURBS twin of {}: {}", base.name, base.note);
    if note.len() > 400 {
        let mut cut = 397;
        while !note.is_char_boundary(cut) {
            cut -= 1;
        }
        note.truncate(cut);
        note.push_str("...");
    }
    Ok(TestPoint {
        name: t.name.clone(),
        note,
        row,
        signature: None,
        mode: base.mode,
        // the twin costs what its point does, or more
        full_only: base.full_only,
        values: twin_values(&base.values).unwrap_or_else(|| base.values.clone()),
        pin: t.pin[1].clone(),
        // the twin's own body is not judged by the base's entry
        pin_wrong: None,
        expect,
        // evidence against the base's bodies is evidence to judge the twin's by
        judged: (base.judged.keys())
            .chain(base.pin_wrong.as_ref().map(|_| &Kernel::Pin))
            .map(|k| (*k, Judged::Undecided))
            .collect(),
        twin_known,
        equivalence,
    })
}

/// `file` with the NURBS twin of every input (mode and values) whose switch is off and whose
/// twin is not in the file yet, each placed after the first point at that input; with `write`
/// false nothing is added. Returns the file, each input's twin run (one per input, whatever
/// the number of names it has), and why each twin held for review was not written
/// ([`truth_twin_held`]).
///
/// # Errors
///
/// A run's, or (writing) a mismatch with no owner.
pub fn twins(
    source: &str,
    file: &PointFile,
    owners: &Owners,
    write: bool,
) -> Result<(PointFile, Vec<TwinRun>, Vec<String>), String> {
    twins_by(file, owners, write, |p| twin_run(source, p))
}

/// The truth point at the input `mode`, `values`, if any point there carries a truth.
fn truth_at<'a>(file: &'a PointFile, mode: Mode, values: &Point) -> Option<(&'a str, &'a Truth)> {
    file.points.iter().find_map(|q| match &q.expect {
        Expect::Truth(t) if q.mode == mode && &q.values == values => Some((q.name.as_str(), t)),
        _ => None,
    })
}

/// [`twins`] with each twin's run from `run`. A twin belongs to its input, not to a name
/// (review 1221zzMR): the points are grouped by canonical input (mode and every value), each
/// input's twin run and written once, and held for review where any point at that input is
/// a truth point, whichever name comes first.
fn twins_by(
    file: &PointFile,
    owners: &Owners,
    write: bool,
    mut run: impl FnMut(&TestPoint) -> Result<TwinRun, String>,
) -> Result<(PointFile, Vec<TwinRun>, Vec<String>), String> {
    let mut out = file.clone();
    let mut runs = Vec::new();
    let mut held = Vec::new();
    let mut done: Vec<(Mode, &Point)> = Vec::new();
    for p in &file.points {
        let Some(values) = twin_values(&p.values) else {
            continue;
        };
        if done.iter().any(|(m, v)| *m == p.mode && *v == &p.values) {
            continue;
        }
        done.push((p.mode, &p.values));
        let have = file
            .points
            .iter()
            .any(|q| q.mode == p.mode && q.values == values);
        if have {
            continue;
        }
        let t = run(p)?;
        if write && let Some((name, truth)) = truth_at(file, p.mode, &p.values) {
            let mut why = truth_twin_held(&t.name, truth, &t.scx[1]);
            if name != p.name {
                let _ = write!(why, " (its input is also truth point {name}'s)");
            }
            held.push(why);
            continue;
        }
        if write {
            let point = twin_point(p, &t, owners)?;
            if out.get(&point.name).is_some() {
                return Err(format!("{}: the name is taken", point.name));
            }
            let at = out
                .points
                .iter()
                .position(|q| q.name == p.name)
                .map_or(out.points.len(), |i| i + 1);
            out.points.insert(at, point);
        }
        runs.push(t);
    }
    Ok((out, runs, held))
}

#[cfg(test)]
mod tests {
    use super::{Owners, TwinRun, truth_line, twin_point, twins_by};
    use scx_lab::Point;
    use scx_lab::case::Value;
    use scx_lab::points::{Agreement, Answer, Expect, TestPoint, Truth};
    use scx_lab::points::{Checked, PointFile, Status, adopt, judge};
    use scx_lab::run::Mode;

    fn clean(volume: f64) -> Answer {
        Answer {
            rank: 4,
            outcome: "clean".to_string(),
            not_made: None,
            volume: Some(volume),
            area: Some(100.0),
            counts: Some([6, 12, 8]),
            smooth: false,
        }
    }

    fn truth_point() -> TestPoint {
        let values: Point = [
            ("d".to_string(), Value::Num(4.0)),
            ("nurbs".to_string(), Value::Text("off".to_string())),
        ]
        .into();
        TestPoint {
            name: "rim".to_string(),
            note: "a note".to_string(),
            row: None,
            signature: None,
            mode: Mode::Sample,
            full_only: false,
            values,
            pin: clean(22859.578987),
            expect: Expect::Truth(Truth {
                volume: 22845.320087,
                tol: 2e-4,
                bug: "chamfer-held-at-feet-short-on-a-round".to_string(),
            }),
            pin_wrong: None,
            judged: std::collections::BTreeMap::new(),
            twin_known: Vec::new(),
            equivalence: None,
        }
    }

    fn twin(scx_on: f64) -> TwinRun {
        TwinRun {
            name: "rim_nurbs".to_string(),
            base: "rim".to_string(),
            scx: [clean(22845.32018), clean(scx_on)],
            pin: [clean(22859.578987), clean(22859.578987)],
            scx_gate: Vec::new(),
            pin_gate: Vec::new(),
            agreement: Agreement::Differ("volume".to_string()),
        }
    }

    #[test]
    fn a_refresh_reports_the_pins_distance_from_a_truth_and_when_it_reaches_it() {
        let p = truth_point();
        let off = truth_line(&p, &clean(22859.578987)).unwrap_or_default();
        assert!(off.contains("rim the pin off by +14.258"), "{off}");
        assert!(
            off.contains("chamfer-held-at-feet-short-on-a-round stands"),
            "{off}"
        );
        let at = truth_line(&p, &clean(22845.32)).unwrap_or_default();
        assert!(
            at.contains("reaches the truth now; review docs/12 chamfer-held"),
            "{at}"
        );
        let other = TestPoint {
            expect: Expect::Match,
            ..truth_point()
        };
        assert_eq!(truth_line(&other, &clean(1.0)), None);
    }

    #[test]
    fn a_truth_points_twin_is_never_written_whatever_scx_builds_there() {
        let base = truth_point();
        let mut owners = Owners::new();
        owners.insert(
            ("rim_nurbs".to_string(), "expect".to_string()),
            "PF6093".to_string(),
        );
        // at the truth, at the pin, off both, refused: a run cannot say the truth applies
        // refused (rank 0, not made), and a body that failed its check (rank 1) as a control
        let refused = Answer {
            outcome: "refused".to_string(),
            rank: 0,
            volume: None,
            area: None,
            counts: None,
            ..clean(0.0)
        };
        let invalid = Answer {
            outcome: "invalid".to_string(),
            rank: 1,
            ..clean(22850.0)
        };
        let mut twins = vec![
            twin(22845.32005),
            twin(22859.578987),
            twin(22850.0),
            twin(0.0),
            twin(0.0),
        ];
        twins[3].scx[1] = refused;
        twins[4].scx[1] = invalid;
        for t in &twins {
            for o in [&Owners::new(), &owners] {
                let r = twin_point(&base, t, o);
                assert!(
                    r.as_ref()
                        .is_err_and(|e| e.contains("rim_nurbs: not written")
                            && e.contains("waits for review")),
                    "{r:?}"
                );
            }
        }
    }

    /// A free corner's twin (PF7097) is free where its own tangency held, and never a match for
    /// the pin's figures alone.
    #[test]
    fn a_free_corners_twin_is_free_only_with_its_tangency_held() {
        let base = TestPoint {
            expect: Expect::Free(scx_lab::points::Free { tol: 2.0 }),
            pin: clean(1000.0),
            ..truth_point()
        };
        let run = |smooth, volume, agreement| TwinRun {
            scx: [
                clean(1000.5),
                Answer {
                    smooth,
                    ..clean(volume)
                },
            ],
            pin: [clean(1000.0), clean(1000.0)],
            agreement,
            ..twin(0.0)
        };
        let owners = Owners::from([(
            ("rim_nurbs".to_string(), "expect".to_string()),
            "PF1".to_string(),
        )]);
        let differ = || Agreement::Differ("volume".to_string());
        let held = twin_point(&base, &run(true, 1000.5, differ()), &Owners::new());
        assert!(held.is_ok_and(|p| p.expect == base.expect));
        for t in [
            run(false, 1000.0, Agreement::Match),
            run(false, 1000.5, differ()),
            run(true, 1010.0, differ()),
        ] {
            assert!(twin_point(&base, &t, &Owners::new()).is_err(), "{t:?}");
            let p = twin_point(&base, &t, &owners);
            assert!(
                p.as_ref()
                    .is_ok_and(|p| matches!(p.expect, Expect::Known(_))),
                "{p:?}"
            );
        }
    }

    /// Review 1220zzLS's transitions, for a twin written by hand: truth V 1000, tol 0.001,
    /// the pin valid at 1020. scx reaching the pin's 1020 later is not a fix (a twin written
    /// `known` against the pin would have adopted it as `match`), and scx reaching 1000 holds.
    /// An explained difference (another extension at the twin) carries its own truth.
    #[test]
    fn a_hand_written_truth_twin_is_judged_by_its_truth_never_by_the_pin() {
        let mut t = truth_point();
        t.name = "rim_nurbs".to_string();
        t.pin = clean(1020.0);
        t.expect = Expect::Truth(Truth {
            volume: 1000.0,
            tol: 0.001,
            bug: "a-slug".to_string(),
        });
        let at_pin = clean(1020.0);
        assert!(
            matches!(judge(&t, &at_pin), Status::Regressed(ref w) if w.starts_with("scx left the truth")),
            "{:?}",
            judge(&t, &at_pin)
        );
        assert_eq!(judge(&t, &clean(1000.0004)), Status::Holds);
        let file = PointFile {
            pin_commit: "64e7045992".to_string(),
            points: vec![t.clone()],
        };
        for a in [at_pin, clean(1000.0004)] {
            let checked = vec![Checked {
                name: t.name.clone(),
                status: judge(&t, &a),
                answer: Some(a),
                remark: None,
            }];
            assert_eq!(adopt(&file, &checked).points[0].expect, t.expect);
        }
        // explained: the twin's own derived truth, 1005; the base's 1000 is a miss there
        let mut e = t.clone();
        e.expect = Expect::Truth(Truth {
            volume: 1005.0,
            tol: 0.001,
            bug: "a-slug".to_string(),
        });
        assert_eq!(judge(&e, &clean(1005.0)), Status::Holds);
        assert!(matches!(judge(&e, &clean(1000.0)), Status::Regressed(_)));
    }

    /// Review 1221zzMR: a second name for a truth point's input. `rim` (truth 1000 ± 0.001)
    /// and `other` (an owned known) share mode and values, scx 1000 and the pin 1020 on both
    /// representations; `plain` is an ordinary point elsewhere. In either order the input's
    /// twin is held (never written as `other_nurbs` known at scx's 1000, which a later scx at
    /// the pin's 1020 would turn into an adopted `match`), each input runs once, and `plain`'s
    /// twin is still written.
    #[test]
    fn a_truth_inputs_twin_is_held_under_every_name_in_either_order() {
        let mut rim = truth_point();
        rim.expect = Expect::Truth(Truth {
            volume: 1000.0,
            tol: 0.001,
            bug: "a-slug".to_string(),
        });
        rim.pin = clean(1020.0);
        let other = TestPoint {
            name: "other".to_string(),
            row: Some("PF6093".to_string()),
            expect: Expect::Known(clean(1000.0)),
            ..rim.clone()
        };
        let mut plain = TestPoint {
            name: "plain".to_string(),
            expect: Expect::Match,
            ..rim.clone()
        };
        plain.values.insert("d".to_string(), Value::Num(8.0));
        let mut owners = Owners::new();
        for n in ["rim_nurbs", "other_nurbs", "plain_nurbs"] {
            owners.insert((n.to_string(), "expect".to_string()), "PF6093".to_string());
        }
        let run = |p: &TestPoint| {
            let (s, q) = if p.name == "plain" {
                (clean(500.0), clean(500.0))
            } else {
                (clean(1000.0), clean(1020.0))
            };
            Ok(TwinRun {
                name: format!("{}_nurbs", p.name),
                base: p.name.clone(),
                scx: [s.clone(), s.clone()],
                pin: [q.clone(), q.clone()],
                scx_gate: Vec::new(),
                pin_gate: Vec::new(),
                agreement: if p.name == "plain" {
                    Agreement::Match
                } else {
                    Agreement::Differ("volume".to_string())
                },
            })
        };
        for order in [
            vec![rim.clone(), other.clone(), plain.clone()],
            vec![other.clone(), rim.clone(), plain.clone()],
            vec![plain.clone(), other.clone(), rim.clone()],
        ] {
            let names: Vec<String> = order.iter().map(|p| p.name.clone()).collect();
            let file = PointFile {
                pin_commit: "64e7045992".to_string(),
                points: order,
            };
            let mut calls = Vec::new();
            let (out, runs, held) = twins_by(&file, &owners, true, |p| {
                calls.push(p.name.clone());
                run(p)
            })
            .unwrap_or_else(|e| panic!("{names:?}: {e}"));
            assert_eq!(calls.len(), 2, "{names:?}: one run per input: {calls:?}");
            let added: Vec<&str> = out
                .points
                .iter()
                .map(|p| p.name.as_str())
                .filter(|n| n.ends_with("_nurbs"))
                .collect();
            assert_eq!(added, ["plain_nurbs"], "{names:?}");
            assert_eq!(held.len(), 1, "{names:?}: {held:?}");
            assert!(held[0].contains("waits for review"), "{held:?}");
            if names[0] == "other" {
                assert!(held[0].contains("also truth point rim's"), "{held:?}");
            }
            assert_eq!(runs.len(), 1, "{names:?}");
            // not writing: each input reported once, nothing added, nothing held
            let (dry, runs, held) =
                twins_by(&file, &owners, false, run).unwrap_or_else(|e| panic!("{names:?}: {e}"));
            assert_eq!(dry.points.len(), 3, "{names:?}");
            assert_eq!(runs.len(), 2, "{names:?}");
            assert!(held.is_empty(), "{names:?}");
        }
    }
}
