// Written for solidcorex. Apache-2.0.
//! Reporting a case-lab problem from the viewer (PF5894). The Report action captures the
//! current case as it stands: its name and script mark, every parameter's value (the NURBS
//! switch and a case's own choices among them), the mode and check scope, every viewer
//! setting that changes what is built or seen ([`Settings`]: solidcore beside, its view and
//! scx's check of it, faces, edges, what the faces show, normals, the test point, an edited
//! script, the picks, the camera), both kernels' outcomes, the release and scx commit.
//! Brett adds a description (what he saw, and how the values bear on it, in his words) and
//! sends it to the lab server (`POST /api/v1/report`), which keeps one file per report for
//! the triage tool (coord/lab-reports.py) and answers its id. Every value is always sent:
//! nothing is chosen per report (Brett 12-20; the per-parameter "matters" ticks and range
//! notes are gone, and the server still reads the `matter` list of reports sent before).
//! `GET /api/v1/reports` gives each report's status (new, grouped under a row, fixed in a
//! commit, or answered), which the window lists.
//!
//! The capture is taken when the window opens and kept as it was: an edit made while the
//! description is written does not change what is reported.

use scx_lab::json::Json;
use scx_lab::run::{ModeReport, Scope, point_json};
use scx_lab::{Mode, Point, Value};

use crate::pin::{Numbers, Side};

/// The longest description taken (the server's bound too).
pub const DESCRIPTION_MOST: usize = 8000;
/// The largest report sent (the server refuses a larger body).
pub const REPORT_MOST: usize = 256 << 10;

/// The current case as the Report action found it.
#[derive(Debug, Clone)]
pub struct Capture {
    /// The case's name.
    pub case: String,
    /// The mark of its script ([`crate::pin::script_mark`]): the edited script's where one
    /// runs.
    pub mark: String,
    /// Every parameter's value (defaults written out).
    pub point: Point,
    /// The mode it was built under.
    pub mode: Mode,
    /// The scope scx's own report was checked at, where it was checked.
    pub scope: Option<Scope>,
    /// The viewer's settings.
    pub settings: Settings,
    /// scx's own report of this edit (`ModeReport` JSON), where there is one.
    pub scx: Option<Json>,
    /// Why scx's check did not run, or why the script refused the point.
    pub scx_failed: Option<String>,
    /// The comparison with solidcore: both kernels' numbers as it gave them, or why there is
    /// none.
    pub comparison: Json,
    /// How long each step itself took, seconds, named for its kernel
    /// ([`crate::pin::TimingTable::took`]).
    pub timings: Vec<(String, f64)>,
}

/// The viewer's settings that change what is built or seen, beside the parameters and the
/// mode: each sent under the label the viewer gives it ([`Settings::json`]).
#[derive(Debug, Clone, PartialEq)]
#[allow(clippy::struct_excessive_bools)] // independent switches of the view, as the viewer's
pub struct Settings {
    /// "test point": the test point picked, `None` for values set by hand ("custom").
    pub test_point: Option<String>,
    /// "edited script": the script run where it is an edited one, not the case's as offered.
    pub edited_script: Option<String>,
    /// "solidcore beside".
    pub beside: bool,
    /// "solidcore view": its source's label ([`crate::source::PinSource::label`]).
    pub pin_view: String,
    /// "scx check of the solidcore body".
    pub pin_check: bool,
    /// "faces" and "edges": whether each is drawn.
    pub faces: bool,
    /// See [`Settings::faces`].
    pub edges: bool,
    /// "faces show": the display mode's label ([`crate::display::DisplayMode::label`]).
    pub faces_show: String,
    /// "normals".
    pub normals: bool,
    /// "section": the plane the body is cut by, in words ([`crate::section::Setting::text`]).
    pub section: String,
    /// "picked": what the details say of the pick on scx's view, where there is one.
    pub picked: Option<Vec<String>>,
    /// "picked on solidcore": the same on the solidcore view.
    pub pin_picked: Option<Vec<String>>,
    /// "camera": the point looked at, the eye's distance, its turn about z and rise toward z
    /// (radians).
    pub camera: crate::camera::Camera,
    /// "drawing": whether the views are drawn by the GPU ("gpu") or not ("cpu").
    pub gpu: bool,
}

impl Default for Settings {
    /// The viewer as it opens: solidcore beside, its full view, faces and edges drawn by
    /// surface kind, nothing picked.
    fn default() -> Self {
        Self {
            test_point: None,
            edited_script: None,
            beside: true,
            pin_view: crate::source::PinSource::default().label().to_string(),
            pin_check: false,
            faces: true,
            edges: true,
            faces_show: crate::display::View::default().mode.label().to_string(),
            normals: false,
            section: crate::section::Setting::default().text(),
            picked: None,
            pin_picked: None,
            camera: crate::camera::Camera::framing([0.0; 3], 10.0),
            gpu: true,
        }
    }
}

/// `on` as the report writes a switch.
fn on_off(on: bool) -> &'static str {
    if on { "on" } else { "off" }
}

impl Settings {
    /// The settings as the report carries them: every one, under the viewer's label.
    #[must_use]
    pub fn json(&self) -> Json {
        let lines = |l: &Option<Vec<String>>| l.clone().map_or(Json::Null, Json::from);
        let c = &self.camera;
        Json::obj()
            .with("test point", self.test_point.as_deref().unwrap_or("custom"))
            .with(
                "edited script",
                self.edited_script.clone().map_or(Json::Null, Json::from),
            )
            .with("solidcore beside", on_off(self.beside))
            .with("solidcore view", self.pin_view.as_str())
            .with("scx check of the solidcore body", on_off(self.pin_check))
            .with("faces", on_off(self.faces))
            .with("edges", on_off(self.edges))
            .with("faces show", self.faces_show.as_str())
            .with("normals", on_off(self.normals))
            .with("section", self.section.as_str())
            .with("picked", lines(&self.picked))
            .with("picked on solidcore", lines(&self.pin_picked))
            .with(
                "camera",
                Json::obj()
                    .with("target", c.target.to_vec())
                    .with("distance", c.distance)
                    .with("yaw", c.yaw)
                    .with("pitch", c.pitch),
            )
            .with("drawing", if self.gpu { "gpu" } else { "cpu" })
    }

    /// The settings as the window lists them before Send, in the viewer's order: the same
    /// labels as [`Settings::json`], each value in words (an edited script by its length, a
    /// pick by its details, the camera rounded).
    #[must_use]
    pub fn lines(&self) -> Vec<(&'static str, String)> {
        let picked = |l: &Option<Vec<String>>| {
            l.as_ref()
                .map_or_else(|| "none".to_string(), |l| l.join("; "))
        };
        let c = &self.camera;
        vec![
            (
                "test point",
                self.test_point
                    .clone()
                    .unwrap_or_else(|| "custom".to_string()),
            ),
            (
                "edited script",
                self.edited_script.as_ref().map_or_else(
                    || "none".to_string(),
                    |s| format!("{} lines (sent whole)", s.lines().count()),
                ),
            ),
            ("faces", on_off(self.faces).to_string()),
            ("edges", on_off(self.edges).to_string()),
            ("solidcore beside", on_off(self.beside).to_string()),
            ("solidcore view", self.pin_view.clone()),
            (
                "scx check of the solidcore body",
                on_off(self.pin_check).to_string(),
            ),
            ("faces show", self.faces_show.clone()),
            ("normals", on_off(self.normals).to_string()),
            ("section", self.section.clone()),
            ("picked", picked(&self.picked)),
            ("picked on solidcore", picked(&self.pin_picked)),
            (
                "camera",
                format!(
                    "target ({:.3}, {:.3}, {:.3}), distance {:.3}, yaw {:.3}, pitch {:.3}",
                    c.target[0], c.target[1], c.target[2], c.distance, c.yaw, c.pitch
                ),
            ),
            ("drawing", if self.gpu { "gpu" } else { "cpu" }.to_string()),
        ]
    }
}

/// The scx commit a release was built from: the hex after its number (`r12-0123abcd`), or
/// `None` for a build not given one ("dev").
#[must_use]
pub fn release_sha(release: &str) -> Option<&str> {
    let (_, sha) = release.split_once('-')?;
    (!sha.is_empty() && sha.bytes().all(|b| b.is_ascii_hexdigit())).then_some(sha)
}

/// A parameter's value as the viewer shows it.
fn value_text(v: &Value) -> String {
    match v {
        Value::Num(x) => x.to_string(),
        Value::Text(t) => t.clone(),
    }
}

/// One side's numbers as JSON.
#[must_use]
pub fn numbers_json(n: &Numbers) -> Json {
    let mut j = Json::obj()
        .with("outcome", n.outcome.0.as_str())
        .with("rank", u64::from(n.outcome.1))
        .with(
            "not_made",
            n.not_made.clone().map_or(Json::Null, Json::from),
        )
        .with("valid", n.valid.map_or(Json::Null, Json::from))
        .with("failures", n.failures.clone())
        .with("volume", n.volume.map_or(Json::Null, Json::from))
        .with("area", n.area.map_or(Json::Null, Json::from))
        .with("errors", n.errors.clone())
        .with(
            "surfaces",
            Json::Obj(
                n.surfaces
                    .iter()
                    .map(|(k, v)| (k.clone(), Json::from(*v)))
                    .collect(),
            ),
        );
    if let Some([f, e, v]) = n.counts {
        j = j.with("faces", f).with("edges", e).with("vertices", v);
    }
    j
}

/// What the viewer says of each edge the comparison could not pair, by id.
fn why_json(m: &crate::apart::Marks) -> Json {
    Json::Obj(
        m.why
            .iter()
            .map(|(e, lines)| (e.clone(), Json::from(lines.clone())))
            .collect(),
    )
}

/// The comparison as the report carries it: both sides' numbers and how they stand (the
/// bodies themselves left out), or why there is none.
#[must_use]
pub fn comparison_json(side: Result<Option<&Side>, &str>) -> Json {
    match side {
        Ok(Some(s)) => Json::obj()
            .with("standing", s.standing.as_str())
            .with("verdict", s.verdict.clone().map_or(Json::Null, Json::from))
            .with("edges", s.edges.clone().map_or(Json::Null, Json::from))
            .with("scx_edges_why", why_json(&s.scx_edges))
            .with("pin_edges_why", why_json(&s.pin_edges))
            .with("check", s.check.clone().map_or(Json::Null, Json::from))
            .with("volume_gap", s.volume_gap.map_or(Json::Null, Json::from))
            .with("scx", numbers_json(&s.scx))
            .with("pin", numbers_json(&s.pin))
            .with(
                "pin_body",
                match &s.scene {
                    Ok(_) => Json::from("drawn"),
                    Err(e) => Json::from(e.as_str()),
                },
            ),
        Ok(None) => Json::obj().with("error", "no comparison yet (solidcore running or off)"),
        Err(e) => Json::obj().with("error", e),
    }
}

/// The capture of the case `name` (script `source`) at `point` under `mode` with the viewer's
/// `settings`, scx's own report (and its scope), why it is missing, the comparison and the
/// stage timings.
#[must_use]
pub fn capture(
    name: &str,
    source: &str,
    point: &Point,
    mode: Mode,
    settings: Settings,
    scx: Option<(Scope, &ModeReport)>,
    scx_failed: Option<String>,
    comparison: Json,
    timings: &[(String, f64)],
) -> Capture {
    Capture {
        case: name.to_string(),
        mark: crate::pin::script_mark(source),
        point: point.clone(),
        mode,
        scope: scx.map(|(s, _)| s),
        settings,
        scx: scx.map(|(_, r)| r.json()),
        scx_failed,
        comparison,
        timings: timings.to_vec(),
    }
}

fn scope_name(s: Scope) -> &'static str {
    match s {
        Scope::Full => "full",
        _ => "feature",
    }
}

/// The report's body: the capture (every parameter and setting), the description (trimmed,
/// cut to [`DESCRIPTION_MOST`]), the release, the scx commit and where it was sent from.
#[must_use]
pub fn body(c: &Capture, description: &str) -> Json {
    Json::obj()
        .with("api", crate::server::API)
        .with("kind", "lab-report")
        .with("source", "viewer")
        .with("release", crate::app::RELEASE)
        .with(
            "platform",
            if cfg!(target_arch = "wasm32") {
                "page"
            } else {
                "exe"
            },
        )
        .with("case", c.case.as_str())
        .with("mark", c.mark.as_str())
        .with("params", point_json(&c.point))
        .with("mode", c.mode.name())
        .with(
            "scope",
            c.scope.map_or(Json::Null, |s| scope_name(s).into()),
        )
        .with(
            "settings",
            c.settings.json().with(
                "scx sha",
                release_sha(crate::app::RELEASE).map_or(Json::Null, Json::from),
            ),
        )
        .with("scx", c.scx.clone().unwrap_or(Json::Null))
        .with(
            "scx_failed",
            c.scx_failed.clone().map_or(Json::Null, Json::from),
        )
        .with("comparison", c.comparison.clone())
        .with(
            "timings",
            Json::Obj(
                c.timings
                    .iter()
                    .map(|(k, v)| (k.clone(), Json::from(*v)))
                    .collect(),
            ),
        )
        .with("description", cut(description.trim(), DESCRIPTION_MOST))
}

/// What a report of `c` sends, as the window lists it before Send: one line per value
/// (each parameter as `name = value`, each setting under its label), then the outcomes.
#[must_use]
pub fn summary(c: &Capture) -> Vec<String> {
    let mut out = vec![
        format!("case {} (script {})", c.case, c.mark),
        format!(
            "release {}, scx {}",
            crate::app::RELEASE,
            release_sha(crate::app::RELEASE).unwrap_or("(a dev build: no commit)")
        ),
        format!("mode = {}", c.mode.name()),
        format!(
            "check = {}",
            c.scope.map_or("not checked", |s| match s {
                Scope::Full => "Full check",
                _ => "Feature check",
            })
        ),
    ];
    out.extend(
        c.point
            .iter()
            .map(|(k, v)| format!("{k} = {}", value_text(v))),
    );
    out.extend(
        c.settings
            .lines()
            .into_iter()
            .map(|(k, v)| format!("{k} = {v}")),
    );
    let side = |key: &str| match c.comparison.get(key) {
        Some(n) => {
            let t = |k: &str| n.get(k).and_then(Json::text).unwrap_or("");
            format!("{} {}", t("outcome"), t("not_made"))
                .trim()
                .to_string()
        }
        None => c
            .comparison
            .get("error")
            .and_then(Json::text)
            .unwrap_or("no comparison")
            .to_string(),
    };
    out.push(format!("scx: {}", side("scx")));
    out.push(format!("solidcore: {}", side("pin")));
    if let Some(s) = c.comparison.get("standing").and_then(Json::text) {
        out.push(format!("standing: {s}"));
    }
    out
}

/// `s` cut to at most `most` bytes, at a character's end.
fn cut(s: &str, most: usize) -> String {
    let mut end = s.len().min(most);
    while !s.is_char_boundary(end) {
        end -= 1;
    }
    s.get(..end).unwrap_or("").to_string()
}

/// A report's standing as the server gives it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Status {
    /// The report's id.
    pub id: String,
    /// Its case.
    pub case: String,
    /// When the server took it (UTC, as the server wrote it).
    pub received: String,
    /// `new`, `grouped`, `fixed` or `answered`.
    pub status: String,
    /// The row it is grouped under, where it is.
    pub row: Option<String>,
    /// The commit that fixed it, where one did.
    pub sha: Option<String>,
    /// The coordinator's answer (not a bug, and why), where there is one.
    pub answer: Option<String>,
    /// The start of its description.
    pub summary: String,
}

impl Status {
    /// The status as one line: `grouped under PF1234`, `fixed in 1a2b3c4d`, ...
    #[must_use]
    pub fn line(&self) -> String {
        match (self.status.as_str(), &self.row, &self.sha, &self.answer) {
            ("grouped", Some(r), _, _) => format!("grouped under {r}"),
            ("fixed", _, Some(s), _) => format!("fixed in {s}"),
            ("answered", _, _, Some(a)) => format!("answered: {a}"),
            (s, _, _, _) => s.to_string(),
        }
    }
}

/// The id the server gave a report (`{"api":1,"id":"..."}`).
///
/// # Errors
///
/// Where the answer is not the server's acknowledgement.
pub fn sent_of(answer: &str) -> Result<String, String> {
    let j = Json::parse(answer.trim()).map_err(|at| format!("not JSON at byte {at}"))?;
    j.get("id")
        .and_then(Json::text)
        .filter(|id| id_ok(id))
        .map(str::to_string)
        .ok_or_else(|| "the server's answer names no report id".to_string())
}

/// Whether `id` is a report id as the server makes them: `YYYYMMDDTHHMMSSZ-` and 8 hex digits.
#[must_use]
pub fn id_ok(id: &str) -> bool {
    id.len() == 25
        && id.bytes().enumerate().all(|(i, b)| match i {
            8 => b == b'T',
            15 => b == b'Z',
            16 => b == b'-',
            0..=14 => b.is_ascii_digit(),
            _ => b.is_ascii_hexdigit() && !b.is_ascii_uppercase(),
        })
}

/// The reports' statuses from `GET /api/v1/reports` (newest first, as the server lists them).
///
/// # Errors
///
/// Where the answer is not a report list of this API.
pub fn statuses_of(answer: &str) -> Result<Vec<Status>, String> {
    let j = Json::parse(answer.trim()).map_err(|at| format!("not JSON at byte {at}"))?;
    if j.get("api").and_then(Json::num) != Some(1.0) {
        return Err("not a case lab API 1 report list".to_string());
    }
    let text = |r: &Json, k: &str| r.get(k).and_then(Json::text).map(str::to_string);
    Ok(j.get("reports")
        .map_or(&[][..], Json::items)
        .iter()
        .filter_map(|r| {
            Some(Status {
                id: text(r, "id").filter(|i| id_ok(i))?,
                case: text(r, "case").unwrap_or_default(),
                received: text(r, "received").unwrap_or_default(),
                status: text(r, "status").unwrap_or_else(|| "new".to_string()),
                row: text(r, "row"),
                sha: text(r, "sha"),
                answer: text(r, "answer"),
                summary: text(r, "summary").unwrap_or_default(),
            })
        })
        .collect())
}

/// What a courier's errand brought back.
#[derive(Debug, Clone)]
pub enum Errand {
    /// A report sent: its id, or why it was not taken.
    Sent(Result<String, String>),
    /// The reports' statuses, or why there are none.
    Listed(Result<Vec<Status>, String>),
}

/// Sends reports and fetches their statuses off the drawing path: natively a thread running
/// curl against the lab server connected to, in the browser a fetch to the site's server.
pub struct Courier {
    done: std::sync::Arc<std::sync::Mutex<Vec<Errand>>>,
    wake: std::sync::Arc<dyn Fn() + Send + Sync>,
}

impl Courier {
    /// A courier; `wake` asks the window to redraw when an errand is done.
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        Self {
            done: std::sync::Arc::default(),
            wake: std::sync::Arc::new(wake),
        }
    }

    /// Hands `e` back and wakes the window.
    fn finisher(&self) -> impl Fn(Errand) + Send + 'static {
        let done = self.done.clone();
        let wake = self.wake.clone();
        move |e: Errand| {
            if let Ok(mut d) = done.lock() {
                d.push(e);
            }
            wake();
        }
    }

    /// Sends `report` (its JSON text).
    pub fn send(&self, report: String) {
        let finish = self.finisher();
        if report.len() > REPORT_MOST {
            finish(Errand::Sent(Err(format!(
                "the report is over {} KiB: describe less",
                REPORT_MOST >> 10
            ))));
            return;
        }
        #[cfg(not(target_arch = "wasm32"))]
        native(move || {
            finish(Errand::Sent(
                ask("report", Some(report)).and_then(|a| sent_of(&a)),
            ));
        });
        #[cfg(target_arch = "wasm32")]
        wasm_bindgen_futures::spawn_local(async move {
            finish(Errand::Sent(
                web("report", Some(report)).await.and_then(|a| sent_of(&a)),
            ));
        });
    }

    /// Fetches the reports' statuses.
    pub fn list(&self) {
        let finish = self.finisher();
        #[cfg(not(target_arch = "wasm32"))]
        native(move || {
            finish(Errand::Listed(
                ask("reports", None).and_then(|a| statuses_of(&a)),
            ));
        });
        #[cfg(target_arch = "wasm32")]
        wasm_bindgen_futures::spawn_local(async move {
            finish(Errand::Listed(
                web("reports", None).await.and_then(|a| statuses_of(&a)),
            ));
        });
    }

    /// The errands done since the last poll.
    pub fn poll(&self) -> Vec<Errand> {
        self.done
            .lock()
            .map_or_else(|_| Vec::new(), |mut d| d.drain(..).collect())
    }
}

/// Runs `f` on a thread of its own.
#[cfg(not(target_arch = "wasm32"))]
fn native(f: impl FnOnce() + Send + 'static) {
    let spawned = std::thread::Builder::new()
        .name("lab-report".into())
        .spawn(f);
    debug_assert!(spawned.is_ok(), "the report thread did not start");
}

/// `api/v1/path` on the lab server connected to (a POST of `body` where there is one): the
/// answer of a 200.
#[cfg(not(target_arch = "wasm32"))]
fn ask(path: &str, body: Option<String>) -> Result<String, String> {
    let root = crate::server::current().ok_or("no lab server: connect to one first")?;
    crate::server::send(&root, path, body)
}

#[cfg(target_arch = "wasm32")]
/// `api/v1/path` on the site's server (a POST of `body` where there is one): the answer of
/// a 200.
async fn web(path: &str, body: Option<String>) -> Result<String, String> {
    use wasm_bindgen::JsCast as _;
    let window = web_sys::window().ok_or("no window")?;
    let url = format!("{}/{path}", crate::server::ROOT);
    let p = match body {
        Some(b) => {
            let init = web_sys::RequestInit::new();
            init.set_method("POST");
            init.set_body(&wasm_bindgen::JsValue::from_str(&b));
            window.fetch_with_str_and_init(&url, &init)
        }
        None => window.fetch_with_str(&url),
    };
    let r = wasm_bindgen_futures::JsFuture::from(p)
        .await
        .map_err(|_| "the site's server did not answer".to_string())?;
    let r: web_sys::Response = r.dyn_into().map_err(|_| "not a response".to_string())?;
    let status = r.status();
    let t = wasm_bindgen_futures::JsFuture::from(r.text().map_err(|_| "no text".to_string())?)
        .await
        .map_err(|_| "the answer was not read".to_string())?
        .as_string()
        .unwrap_or_default();
    if status == 200 {
        Ok(t)
    } else {
        Err(format!("the site's server: {status} {t}"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn a_capture() -> Capture {
        let point: Point = [
            ("w".to_string(), Value::Num(6.0)),
            ("cross".to_string(), Value::Text("corner".to_string())),
            (
                scx_lab::case::NURBS.to_string(),
                Value::Text("on".to_string()),
            ),
        ]
        .into_iter()
        .collect();
        let settings = Settings {
            test_point: Some("w_high".to_string()),
            edited_script: Some("let w = 2;\n".to_string()),
            beside: false,
            pin_view: crate::source::PinSource::ScxMesher.label().to_string(),
            pin_check: true,
            faces: false,
            faces_show: crate::display::DisplayMode::Zebra.label().to_string(),
            normals: true,
            picked: Some(vec!["face f3".to_string(), "plane".to_string()]),
            gpu: false,
            ..Settings::default()
        };
        capture(
            "sphere_box",
            "let w = 1;\n",
            &point,
            Mode::Sample,
            settings,
            None,
            Some("Feature check did not run: x".to_string()),
            comparison_json(Err("solidcore beside is off")),
            &[("body".to_string(), 0.25)],
        )
    }

    #[test]
    fn a_report_carries_every_parameter_every_setting_and_the_outcomes() {
        let c = a_capture();
        let description = format!("  {}  ", "é".repeat(DESCRIPTION_MOST));
        let j = Json::parse(&body(&c, &description).line()).unwrap_or(Json::Null);
        let text = |k: &str| j.get(k).and_then(Json::text).map(str::to_string);
        assert_eq!(text("kind").as_deref(), Some("lab-report"));
        assert_eq!(text("case").as_deref(), Some("sphere_box"));
        assert_eq!(text("mark"), Some(crate::pin::script_mark("let w = 1;\n")));
        assert_eq!(text("mode").as_deref(), Some("sample"));
        assert_eq!(j.get("scope"), Some(&Json::Null));
        assert_eq!(text("release").as_deref(), Some(crate::app::RELEASE));
        // every parameter, the NURBS switch among them, whatever its value
        let params = j.get("params");
        let param = |k: &str| params.and_then(|p| p.get(k));
        assert_eq!(param("w").and_then(Json::num), Some(6.0));
        assert_eq!(param("cross").and_then(Json::text), Some("corner"));
        assert_eq!(param("nurbs").and_then(Json::text), Some("on"));
        assert!(matches!(params, Some(Json::Obj(m)) if m.len() == c.point.len()));
        // every setting under the viewer's label, set ones and defaults alike
        let set = |k: &str| j.get("settings").and_then(|s| s.get(k)).cloned();
        let word = |k: &str| set(k).and_then(|v| v.text().map(str::to_string));
        assert_eq!(word("test point").as_deref(), Some("w_high"));
        assert_eq!(word("edited script").as_deref(), Some("let w = 2;\n"));
        assert_eq!(word("solidcore beside").as_deref(), Some("off"));
        assert_eq!(
            word("solidcore view").as_deref(),
            Some("solidcore geometry, scx mesher")
        );
        assert_eq!(
            word("scx check of the solidcore body").as_deref(),
            Some("on")
        );
        assert_eq!(word("faces").as_deref(), Some("off"));
        assert_eq!(word("edges").as_deref(), Some("on"));
        assert_eq!(word("faces show").as_deref(), Some("zebra stripes"));
        assert_eq!(word("normals").as_deref(), Some("on"));
        assert_eq!(word("drawing").as_deref(), Some("cpu"));
        assert_eq!(
            set("picked"),
            Some(Json::from(vec!["face f3".to_string(), "plane".to_string()]))
        );
        assert_eq!(set("picked on solidcore"), Some(Json::Null));
        let camera = set("camera");
        assert_eq!(
            camera
                .as_ref()
                .and_then(|c| c.get("distance"))
                .and_then(Json::num),
            Some(c.settings.camera.distance)
        );
        assert_eq!(
            set("scx sha"),
            Some(release_sha(crate::app::RELEASE).map_or(Json::Null, Json::from))
        );
        let Some(Json::Obj(all)) = j.get("settings") else {
            unreachable!("the settings are an object")
        };
        let labels = [
            "test point",
            "edited script",
            "solidcore beside",
            "solidcore view",
            "scx check of the solidcore body",
            "faces",
            "edges",
            "faces show",
            "normals",
            "section",
            "picked",
            "picked on solidcore",
            "camera",
            "drawing",
            "scx sha",
        ];
        assert_eq!(all.len(), labels.len(), "{:?}", all.keys());
        assert!(
            labels.iter().all(|l| all.contains_key(*l)),
            "{:?}",
            all.keys()
        );
        assert_eq!(
            j.get("comparison")
                .and_then(|c| c.get("error"))
                .and_then(Json::text),
            Some("solidcore beside is off")
        );
        // the description is cut to the bound at a character's end, trimmed first
        let desc = text("description").unwrap_or_default();
        assert!(desc.len() <= DESCRIPTION_MOST && desc.len() >= DESCRIPTION_MOST - 1);
        assert!(desc.chars().all(|ch| ch == 'é'));
        // only the keys the server takes (lab-view-server.py REPORT_KEYS); no `matter`
        let Json::Obj(m) = &j else {
            unreachable!("a report is an object")
        };
        let known = [
            "api",
            "kind",
            "source",
            "release",
            "platform",
            "case",
            "mark",
            "params",
            "mode",
            "scope",
            "settings",
            "scx",
            "scx_failed",
            "comparison",
            "timings",
            "description",
        ];
        assert!(
            m.keys().all(|k| known.contains(&k.as_str())),
            "{:?}",
            m.keys()
        );
    }

    #[test]
    fn the_summary_lists_every_value_sent() {
        let c = a_capture();
        let lines = summary(&c);
        for want in [
            "mode = sample",
            "check = not checked",
            "w = 6",
            "cross = corner",
            "nurbs = on",
            "test point = w_high",
            "edited script = 1 lines (sent whole)",
            "solidcore beside = off",
            "solidcore view = solidcore geometry, scx mesher",
            "scx check of the solidcore body = on",
            "faces = off",
            "edges = on",
            "faces show = zebra stripes",
            "normals = on",
            "section = off",
            "picked = face f3; plane",
            "picked on solidcore = none",
            "drawing = cpu",
            "solidcore: solidcore beside is off",
        ] {
            assert!(lines.iter().any(|l| l == want), "{want} not in {lines:?}");
        }
        assert!(
            lines
                .iter()
                .any(|l| l.starts_with("camera = target (0.000, 0.000, 0.000), distance "))
        );
        // the window lists every setting the report sends, under the same label
        let Json::Obj(sent) = c.settings.json() else {
            unreachable!("the settings are an object")
        };
        let listed: Vec<&str> = c.settings.lines().iter().map(|(k, _)| *k).collect();
        assert_eq!(listed.len(), sent.len());
        assert!(listed.iter().all(|k| sent.contains_key(*k)), "{listed:?}");
    }

    #[test]
    fn a_release_names_its_commit() {
        assert_eq!(release_sha("r12-0123abcd"), Some("0123abcd"));
        assert_eq!(release_sha("dev"), None);
        assert_eq!(release_sha("r12-"), None);
        assert_eq!(release_sha("r12-xyz"), None);
    }

    #[test]
    fn the_servers_answers_read_into_an_id_and_statuses() {
        assert_eq!(
            sent_of(r#"{"api":1,"id":"20261219T215213Z-58b1078c"}"#).as_deref(),
            Ok("20261219T215213Z-58b1078c")
        );
        assert!(sent_of(r#"{"api":1,"id":"../x"}"#).is_err());
        assert!(sent_of("not json").is_err());
        assert!(!id_ok("20261219T215213Z-58B1078C"));
        let l = statuses_of(
            r#"{"api":1,"reports":[
            {"id":"20261219T215213Z-58b1078c","case":"c","received":"t","status":"grouped","row":"PF9999","summary":"s"},
            {"id":"20261219T215214Z-58b1078d","case":"c","status":"fixed","sha":"1a2b3c4d5e"},
            {"id":"20261219T215215Z-58b1078e","case":"c","status":"answered","answer":"not a bug"},
            {"id":"20261219T215216Z-58b1078f","case":"c"},
            {"id":"bad","case":"c"}]}"#,
        )
        .unwrap_or_default();
        let lines: Vec<String> = l.iter().map(Status::line).collect();
        assert_eq!(
            lines,
            [
                "grouped under PF9999",
                "fixed in 1a2b3c4d5e",
                "answered: not a bug",
                "new"
            ]
        );
        assert!(statuses_of(r#"{"api":2,"reports":[]}"#).is_err());
    }
}
