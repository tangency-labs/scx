// Written for solidcorex. Apache-2.0.
//! The viewer's test points (PF5896): a case's committed points listed with their status,
//! picked to set every parameter at once, and left by editing any value or the mode.
//!
//! The viewer holds no pick state of its own beyond which point was picked: whether the
//! parameters still *are* that point is read from the values (so a drag back onto the point's
//! values is that point again, and no edit path can forget to leave it).

use scx_lab::case::Param;
use scx_lab::points::{PointFile, Status, TestPoint, fits_params, judge};
use scx_lab::run::{Mode, ModeReport};
use scx_lab::{Point, points::Answer};

/// A case's points as the viewer holds them.
#[derive(Debug, Default)]
pub struct Points {
    file: Option<PointFile>,
    /// Why the file could not be read, where it could not.
    pub error: Option<String>,
    picked: Option<usize>,
}

impl Points {
    /// The points of the file text `text` (none for a case without a file).
    #[must_use]
    pub fn load(text: Option<&str>) -> Self {
        match text.map(PointFile::parse) {
            None => Self::default(),
            Some(Ok(file)) => Self {
                file: Some(file),
                ..Self::default()
            },
            Some(Err(e)) => Self {
                error: Some(format!("the case's test points: {e}")),
                ..Self::default()
            },
        }
    }

    /// The points, in file order.
    #[must_use]
    pub fn list(&self) -> &[TestPoint] {
        self.file.as_ref().map_or(&[], |f| f.points.as_slice())
    }

    /// The pin commit the points' pin answers were taken at.
    #[must_use]
    pub fn pin_commit(&self) -> Option<&str> {
        self.file.as_ref().map(|f| f.pin_commit.as_str())
    }

    /// Picks point `i`: every parameter and the mode are set to its. Refused (and nothing
    /// changed) for a point that does not fit the case's `params` (the file is out of date).
    ///
    /// # Errors
    ///
    /// What does not fit, or no such point.
    pub fn pick(
        &mut self,
        i: usize,
        params: &[Param],
        point: &mut Point,
        mode: &mut Mode,
    ) -> Result<(), String> {
        let p = self.list().get(i).ok_or("no such point")?;
        fits_params(params, &p.values).map_err(|e| format!("{}: {e}", p.name))?;
        *point = p.values.clone();
        *mode = p.mode;
        self.picked = Some(i);
        self.error = None;
        Ok(())
    }

    /// The point the parameters are at: the one picked, while every parameter and the mode
    /// are still its. `None` is "custom".
    #[must_use]
    pub fn current(&self, point: &Point, mode: Mode) -> Option<usize> {
        let i = self.picked?;
        let p = self.list().get(i)?;
        (p.values == *point && p.mode == mode).then_some(i)
    }

    /// The point forgotten (a new case).
    pub fn leave(&mut self) {
        self.picked = None;
    }
}

/// A point's expected standing in a few words, for the list.
#[must_use]
pub fn status_text(p: &TestPoint) -> String {
    use scx_lab::points::Expect;
    match &p.expect {
        Expect::Match => "matches the pin".to_string(),
        Expect::Ahead => "scx ahead of the pin".to_string(),
        Expect::Known(a) => format!(
            "known failure{}: {}",
            p.row.as_ref().map_or_else(String::new, |r| format!(" {r}")),
            a.not_made
                .as_ref()
                .map_or_else(|| a.outcome.clone(), |(_, _, name)| name.clone())
        ),
        Expect::Truth(t) => format!(
            "truth {}: the pin {} (docs/12)",
            t.volume,
            t.standing(&p.pin)
        ),
    }
}

/// A truth point's comparison (PF6093), a line each: the truth and its docs/12 entry, scx's
/// distance from it (`scx`: its answer as just built under a Full check, where there is one;
/// else "Full check"), the pin's (recorded), and who is right. `None` for a point of another
/// expectation.
#[must_use]
pub fn truth_lines(p: &TestPoint, scx: Option<&Answer>) -> Option<Vec<String>> {
    use scx_lab::points::{Expect, TruthRight};
    let Expect::Truth(t) = &p.expect else {
        return None;
    };
    let mut out = vec![
        format!(
            "truth {} mm3 (tol {}), the pin's miss docs/12 {}",
            t.volume, t.tol, t.bug
        ),
        format!(
            "scx: {}",
            scx.map_or_else(|| "Full check for it".to_string(), |a| t.standing(a))
        ),
        format!("pin: {} (recorded)", t.standing(&p.pin)),
    ];
    if let Some(a) = scx {
        let right = t.right(a, &p.pin);
        out.push(right.words().to_string());
        if matches!(right, TruthRight::Pin | TruthRight::Both) {
            out.push(format!(
                "the pin reaches the truth: review docs/12 {} (every case it names) before retiring it",
                t.bug
            ));
        }
    }
    Some(out)
}

/// How the picked point stands against what the viewer just built: its report judged as the
/// CI check judges it, in words (only a Full check is the CI's).
#[must_use]
pub fn live_text(p: &TestPoint, report: &ModeReport) -> String {
    match judge(p, &Answer::of_scx(report)) {
        Status::Holds => "holds".to_string(),
        Status::Regressed(why) => format!("regressed: {why}"),
        Status::Fixed(_) => "fixed: it now matches the pin; update the expectation".to_string(),
        Status::Stale(why) => format!("stale: {why}"),
        Status::Twin(why) => format!("twin: {why}"),
    }
}

#[cfg(test)]
mod tests {
    use super::{Points, status_text};
    use scx_lab::case::{Param, Range, Value};
    use scx_lab::run::Mode;
    use scx_lab::{Point, load};

    const CASE: &str = "describe(\"cube\", \"a cube\");\n\
        let s = param(\"s\", 2.0, #{ min: 0.5, max: 4.0, unit: \"mm\" });\n\
        let k = choice(\"k\", \"a\", [\"a\", \"b\"]);\n\
        show(box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), s, s, s));";

    const FILE: &str = "points 1\npin 6b3886e7c2\n\
        \npoint big\n  note a big one\n  mode prove\n  param k b\n  param nurbs off\n  param s 3.0\n\
        \x20 pin {\"outcome\":\"valid\",\"rank\":4,\"volume\":27.0,\"area\":54.0,\"faces\":6,\"edges\":12,\"vertices\":8}\n\
        \x20 expect match\n\
        \npoint small\n  note a small one\n  row PF5896\n  mode sample\n  param k a\n  param nurbs off\n  param s 1.0\n\
        \x20 pin {\"outcome\":\"valid\",\"rank\":4,\"volume\":1.0,\"area\":6.0,\"faces\":6,\"edges\":12,\"vertices\":8}\n\
        \x20 expect known\n\
        \x20 scx {\"outcome\":\"blend_trim\",\"rank\":0,\"node\":1,\"kind\":\"refused\",\"name\":\"blend_trim\"}\n";

    fn params() -> Vec<Param> {
        load(CASE, &Point::new()).map_or_else(|_| Vec::new(), |c| c.params)
    }

    fn defaults(p: &[Param]) -> Point {
        p.iter()
            .map(|q| (q.name.clone(), q.default.clone()))
            .collect()
    }

    #[test]
    fn picking_a_point_sets_every_parameter_and_editing_one_leaves_it() {
        let params = params();
        let mut points = Points::load(Some(FILE));
        assert_eq!(points.error, None);
        assert_eq!(points.list().len(), 2);
        let mut point = defaults(&params);
        let mut mode = Mode::Sample;
        // nothing picked: custom
        assert_eq!(points.current(&point, mode), None);
        // picking sets all parameters and the mode
        assert_eq!(points.pick(0, &params, &mut point, &mut mode), Ok(()));
        assert_eq!(point.get("s"), Some(&Value::Num(3.0)));
        assert_eq!(point.get("k"), Some(&Value::Text("b".to_string())));
        assert_eq!(mode, Mode::Prove);
        assert_eq!(points.current(&point, mode), Some(0));
        // editing any value leaves the point: custom
        point.insert("s".to_string(), Value::Num(3.5));
        assert_eq!(points.current(&point, mode), None);
        // back on its values it is the point again
        point.insert("s".to_string(), Value::Num(3.0));
        assert_eq!(points.current(&point, mode), Some(0));
        // a choice edit, and a mode edit, leave it as well
        point.insert("k".to_string(), Value::Text("a".to_string()));
        assert_eq!(points.current(&point, mode), None);
        point.insert("k".to_string(), Value::Text("b".to_string()));
        assert_eq!(points.current(&point, Mode::Sample), None);
        // picking the other one moves to it; a new case forgets
        assert_eq!(points.pick(1, &params, &mut point, &mut mode), Ok(()));
        assert_eq!(points.current(&point, mode), Some(1));
        points.leave();
        assert_eq!(points.current(&point, mode), None);
    }

    #[test]
    fn a_point_that_no_longer_fits_the_case_is_refused_and_nothing_changes() {
        let mut params = params();
        let mut points = Points::load(Some(FILE));
        // the case narrowed its range: the point's s = 3 is outside it
        for p in &mut params {
            if let Range::Number { max, .. } = &mut p.range {
                *max = 2.5;
            }
        }
        let (mut point, mut mode) = (defaults(&params), Mode::Sample);
        let before = point.clone();
        let r = points.pick(0, &params, &mut point, &mut mode);
        assert!(r.is_err_and(|e| e.contains("outside its range")));
        assert_eq!(
            (point, mode, points.current(&before, Mode::Sample)),
            (before, Mode::Sample, None)
        );
    }

    #[test]
    fn the_list_says_each_points_standing_and_a_bad_file_says_why() {
        let points = Points::load(Some(FILE));
        let words: Vec<String> = points.list().iter().map(status_text).collect();
        assert_eq!(
            words,
            ["matches the pin", "known failure PF5896: blend_trim"]
        );
        assert_eq!(points.pin_commit(), Some("6b3886e7c2"));
        let bad = Points::load(Some("points 9\n"));
        assert!(bad.list().is_empty());
        assert!(bad.error.is_some_and(|e| e.contains("version")));
        assert_eq!(Points::load(None).error, None);
    }

    #[test]
    fn a_truth_point_shows_the_truth_each_kernels_distance_and_who_is_right() {
        use super::truth_lines;
        use scx_lab::points::{Answer, Expect};
        let file = FILE.replace(
            "  expect match\n",
            "  expect truth 26.5 tol 0.001 bug chamfer-held-at-feet-short-on-a-round\n",
        );
        let points = Points::load(Some(&file));
        assert_eq!(points.error, None);
        let p = &points.list()[0];
        assert!(matches!(p.expect, Expect::Truth(_)));
        assert_eq!(
            status_text(p),
            "truth 26.5: the pin off by +0.500000 (docs/12)"
        );
        let built = |v: f64| Answer {
            volume: Some(v),
            ..p.pin.clone()
        };
        // before a Full check: the truth and the pin's recorded distance
        assert_eq!(
            truth_lines(p, None),
            Some(vec![
                "truth 26.5 mm3 (tol 0.001), the pin's miss docs/12 \
                 chamfer-held-at-feet-short-on-a-round"
                    .to_string(),
                "scx: Full check for it".to_string(),
                "pin: off by +0.500000 (recorded)".to_string(),
            ])
        );
        // scx at it: scx is right
        let at = truth_lines(p, Some(&built(26.5002))).unwrap_or_default();
        assert_eq!(at[1], "scx: at it (+2.000e-4)");
        assert_eq!(at[3], "scx is right");
        assert_eq!(at.len(), 4);
        // scx off it: neither
        let off = truth_lines(p, Some(&built(26.0))).unwrap_or_default();
        assert_eq!(
            (off[1].as_str(), off[3].as_str()),
            ("scx: off by -0.500000", "neither is right")
        );
        // another expectation has none
        assert_eq!(truth_lines(&points.list()[1], None), None);
    }
}
