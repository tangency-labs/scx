// Written for solidcorex. Apache-2.0.
//! Building a case at a point, in two stages so the body shows before the slow part (D77):
//! [`show`] builds the shown shape and meshes it (milliseconds), and the body is drawn at
//! once; then [`check`] runs the lab's report of the mode off the drawing path, at
//! [`Scope::Feature`] after each edit (everything but the face pairs) or [`Scope::Full`] when
//! asked. A newer edit cancels a stale check.
//!
//! Which builds run while a parameter is dragged is [`crate::sched`]'s choice (row PF5901):
//! each build starts and is cancelled on its own. Natively each build runs on a thread of its
//! own, cancelled by its [`Stop`], and the check on another thread, a stale check stopped by
//! its [`Stop`]. In the browser each build runs in a Web Worker of its own and the check in
//! another (instances of the `lab-worker` program), the page's thread only loading the script
//! and drawing: the body comes back as a [`crate::wire::shown_text`] message, and a cancelled
//! build or a stale check is ended by terminating its worker.

use scx_lab::case::{BlendKind, Node, Op};
use scx_lab::run::{
    Build as CaseBuild, ModeReport, NotMade, Scope, Timing, blend_targets, run_mode_timed,
    shown_body,
};
use scx_lab::{Case, Mode, Point, load};
use scx_num::budget::Stop;

use crate::scene::Scene;

/// What to build.
#[derive(Debug, Clone, PartialEq)]
pub struct Request {
    /// Its number: a result is shown only for the newest request.
    pub seq: u64,
    /// The case's index in [`crate::CASES`].
    pub case: usize,
    /// The case's script.
    pub source: std::sync::Arc<str>,
    /// The parameters' values.
    pub point: Point,
    /// The proof mode.
    pub mode: Mode,
}

/// What the first stage gave: the case and its body ready to draw.
#[derive(Debug, Clone)]
pub struct Shown {
    /// The request's number.
    pub seq: u64,
    /// The case at the point, or why the script refused it.
    pub case: Result<Case, String>,
    /// The shown body ready to draw, or why there is none. Where the shown shape was not
    /// made, the inputs of the operation that failed, as they stood ([`failed_inputs`]).
    pub scene: Result<Scene, String>,
    /// Where the shown shape was not made: which operation, why, and what the scene shows
    /// instead.
    pub failed: Option<NoBody>,
    /// The seconds the build and the display mesh took where they ran (the build thread or
    /// the build worker, [`crate::clock`]); `None` where nothing was built. Shown only.
    pub times: Option<[f64; 2]>,
    /// The build itself, natively (lab-one-build-1): the checks report on it and the
    /// comparison takes its body, so scx builds the case once per request. `None` in the
    /// browser (the build stays in its worker) and where the script refused.
    pub build: Option<std::sync::Arc<std::sync::Mutex<CaseBuild>>>,
    /// The identity of [`Self::build`] (its script, point, mode and the viewer's revision),
    /// captured as it was built.
    pub key: Option<crate::pin::ScxKey>,
}

/// What the viewer says where the shown shape was not made and the scene is something else
/// (PF7138: a refused chamfer's input, drawn under "Feature check", was read as a built body
/// that failed a check).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NoBody {
    /// "Chamfer refused: no body made" ([`no_body`]).
    pub said: String,
    /// "Shown: the body before it", or a Boolean's two bodies.
    pub shown: String,
    /// The error: its name, kind and node.
    pub reason: String,
    /// Which nodes are drawn and what is marked on them.
    pub marks: String,
}

impl NoBody {
    /// The line that says no body was made and what is drawn instead.
    #[must_use]
    pub fn headline(&self) -> String {
        format!("{}. {}", self.said, self.shown)
    }
}

/// That the shape `n` names was not made, by its operation's name, and the error's reason.
#[must_use]
pub fn no_body(case: &Case, n: &NotMade) -> (String, String) {
    let what = match case.nodes.get(n.node) {
        Some(Node::Cylinder { .. }) => "Cylinder",
        Some(Node::Sphere { .. }) => "Sphere",
        Some(Node::Torus { .. }) => "Torus",
        Some(Node::Block { .. }) => "Box",
        Some(Node::Boolean { op, .. }) => match op {
            Op::Union => "Union",
            Op::Subtract => "Subtraction",
            Op::Intersect => "Intersection",
            Op::Imprint => "Imprint",
        },
        Some(Node::Blend { kind, .. }) => match kind {
            BlendKind::Round => "Round",
            BlendKind::Chamfer => "Chamfer",
            BlendKind::ChamferByRadius => "Chamfer by radius",
            BlendKind::Chord => "Chord round",
            BlendKind::Curvature => "Curvature round",
        },
        Some(Node::Tapered(_)) => "Tapered extrusion",
        Some(Node::Extruded(_) | Node::Raised(_)) => "Extrusion",
        Some(Node::Loft(_)) => "Loft",
        Some(Node::Railed(_)) => "Railed loft",
        Some(Node::Swept(_)) => "Sweep",
        Some(Node::Revolved(_)) => "Revolve",
        Some(Node::Turned(_)) => "Turned copy",
        Some(Node::Moved(_)) => "Placed copy",
        Some(Node::Threaded(_)) => "Thread",
        Some(Node::Bodies(_)) => "Bodies side by side",
        Some(Node::Pushed(p)) => match p.way {
            scx_lab::push::Way::Push => "Push",
            scx_lab::push::Way::Offset => "Face offset",
        },
        Some(Node::Sheet(_)) => "Sheet",
        Some(Node::Stitched(_)) => "Stitch",
        Some(Node::Thickened(_)) => "Thicken",
        Some(Node::Trim { .. }) => "Trim",
        Some(Node::Split { .. }) => "Split",
        Some(Node::Shell(_)) => "Shell",
        Some(Node::Draft(_)) => "Draft",
        None => "Operation",
    };
    (
        format!("{what} refused: no body made"),
        format!("reason: {} ({}), node {}", n.name, n.kind, n.node),
    )
}

/// What a stage finished.
#[derive(Debug, Clone)]
pub enum Done {
    /// The body, drawn at once.
    Shown(Box<Shown>),
    /// The lab's report of the mode, for the request numbered `seq`.
    Checked {
        /// The request's number.
        seq: u64,
        /// The check's scope.
        scope: Scope,
        /// The report.
        report: Box<ModeReport>,
        /// The shown body the report was made on, for the comparison (natively the body
        /// itself; from a worker its record, at Feature only); `None` where not carried.
        body: Option<crate::pin::ScxBody>,
        /// The seconds the measures and the check took where they ran (thread or worker;
        /// `build` unused); shown only.
        timing: Option<Timing>,
        /// The identity of the build the report was made on, captured where it was built
        /// and carried unchanged (t2 1220zzLI); `None` where not carried.
        key: Option<crate::pin::ScxKey>,
    },
    /// The check for the request numbered `seq` could not run (the worker did not start or
    /// load, the ask was not posted, or the case was refused): nothing more will come of it.
    Failed {
        /// The request's number.
        seq: u64,
        /// The check's scope.
        scope: Scope,
        /// Why.
        why: String,
    },
}

/// The first stage: the script, the shown shape and its mesh; no check.
///
/// The shown shape is built alone (the case's expectations set aside), so it shows even
/// where a shape only an expectation needs was not made. Where the shown shape itself was
/// not made, the inputs of the node that failed are shown ([`failed_inputs`]).
pub fn show(req: &Request) -> Shown {
    show_until(req, &Stop::new())
}

/// The second stage: the lab's report of `case` under `mode` (its check at `scope`, volume
/// and expectations), ended early once `stop` is set, on the first stage's build where it is
/// here (natively), else built again (the browser's check worker, which has not the build
/// worker's build). With the shown body (where made) and the parts' seconds: `build` is the
/// seconds this check spent building again, 0 where it reported on the first stage's build.
pub fn check(
    case: &Case,
    mode: Mode,
    scope: Scope,
    stop: &Stop,
    build: Option<&std::sync::Mutex<CaseBuild>>,
) -> (ModeReport, Option<scx_brep::Brep>, Timing) {
    let clock = crate::clock::now;
    match build.map(std::sync::Mutex::lock) {
        Some(Ok(mut b)) if b.mode() == mode => {
            let (r, body, t) = b.report(case, scope, stop, &clock);
            (r, body, Timing { build: 0.0, ..t })
        }
        _ => run_mode_timed(case, mode, scope, stop, &clock),
    }
}

/// The script an ask runs: the edited one it carries (row PF5766), else the bundled case's.
fn script(edited: Option<&str>, case: usize) -> Option<&str> {
    edited.or_else(|| crate::CASES.get(case).map(|(_, s)| *s))
}

/// A worker's answer to a message (the `lab-worker` program's whole work): for a build ask,
/// the shown body built and meshed ([`show`], as [`crate::wire::shown_text`]); for a check
/// ask, the report of the check; for a comparison ask (the `pin` feature), the comparison of
/// the script it carries (else the bundled case's, row PF5972) as its JSON line and timing
/// line ([`crate::pin::local`], as [`crate::wire::compared_text`]); or a failure message where
/// the ask cannot be read or its case is refused (the page never waits on work that will not
/// run).
pub fn serve(message: &str) -> String {
    serve_with(message, None)
}

/// [`serve`], where a comparison hands the pin's body on first: `early` gets it as its own
/// message ([`crate::wire::pin_body_text`]) as soon as the pin has built, and the comparison
/// that ends the answer leaves the pin's record and mesh out (lab-pin-early-1: the page
/// draws the solidcore view while the comparison runs). Other asks hand nothing on.
pub fn serve_streamed(message: &str, early: &mut dyn FnMut(String)) -> String {
    serve_with(message, Some(early))
}

fn serve_with(message: &str, early: Option<&mut dyn FnMut(String)>) -> String {
    if let Some((a, scx)) = crate::wire::pin_of(message) {
        let Some(source) = script(a.source.as_deref(), a.case) else {
            return crate::wire::failed_text(Some(a.seq), "no such case");
        };
        let compared = match early {
            Some(early) => {
                let mut body = |line: String| early(crate::wire::pin_body_text(a.seq, &line));
                crate::pin::local_streamed(source, &a.point, a.mode, &scx, false, &mut body)
            }
            None => crate::pin::local(source, &a.point, a.mode, &scx, false),
        };
        return match compared {
            Ok((line, timing)) => crate::wire::compared_text(a.seq, &line, &timing),
            Err(e) => crate::wire::failed_text(Some(a.seq), &e),
        };
    }
    if let Some(b) = crate::wire::build_of(message) {
        let Some(source) = script(b.source.as_deref(), b.case) else {
            return crate::wire::failed_text(Some(b.seq), "no such case");
        };
        // the build's identity, captured here and carried with its report unchanged
        let key = crate::pin::ScxKey::new(source, &b.point, b.mode);
        let shown = show(&Request {
            seq: b.seq,
            case: b.case,
            source: source.into(),
            point: b.point,
            mode: b.mode,
        });
        let text = crate::wire::staged_text(
            shown.times,
            &crate::wire::shown_text(shown.seq, &shown.scene, shown.failed.as_ref()),
        );
        // the browser's build worker (lab-one-build-1): the body goes at once, then the same
        // build is reported at Feature, its body's record with it for the comparison: scx
        // builds the case once
        let Some(early) = early else {
            return text;
        };
        early(text);
        return match &shown.case {
            Ok(case) => {
                let (r, body, timing) = check(
                    case,
                    b.mode,
                    Scope::Feature,
                    &Stop::new(),
                    shown.build.as_deref(),
                );
                let record = body.map(|x| record_of(&x));
                crate::wire::checked_text(
                    b.seq,
                    Scope::Feature,
                    &r,
                    Some(timing),
                    record
                        .as_ref()
                        .map(|r| r.as_deref().map_err(String::as_str)),
                    Some(&key),
                )
            }
            Err(e) => crate::wire::failed_text(Some(b.seq), &format!("case refused: {e}")),
        };
    }
    let Some(a) = crate::wire::ask_of(message) else {
        return crate::wire::failed_text(None, "the worker could not read the ask");
    };
    let Some(source) = script(a.source.as_deref(), a.case) else {
        return crate::wire::failed_text(Some(a.seq), "no such case");
    };
    match load(source, &a.point) {
        Ok(case) => {
            let (r, body, timing) = check(&case, a.mode, a.scope, &Stop::new(), None);
            // the body goes with the report, for the comparison
            let record = body.map(|b| record_of(&b));
            let key = crate::pin::ScxKey::new(source, &a.point, a.mode);
            crate::wire::checked_text(
                a.seq,
                a.scope,
                &r,
                Some(timing),
                record
                    .as_ref()
                    .map(|r| r.as_deref().map_err(String::as_str)),
                Some(&key),
            )
        }
        Err(e) => crate::wire::failed_text(Some(a.seq), &format!("case refused: {}", e.message)),
    }
}

/// [`serve`]'s answer with the seconds it took on the worker's clock
/// ([`crate::wire::timed_text`]).
pub fn serve_timed(message: &str) -> String {
    let (answer, took) = crate::clock::timed(|| serve(message));
    crate::wire::timed_text(took, &answer)
}

/// [`serve_streamed`], each message timed from the ask's start ([`crate::wire::timed_text`]):
/// what the `lab-worker` program posts back, the pin's body (posted through `early` at once)
/// and then the answer.
pub fn serve_timed_streamed(message: &str, early: &mut dyn FnMut(String)) -> String {
    let start = crate::clock::now();
    let mut timed_early =
        |m: String| early(crate::wire::timed_text(crate::clock::now() - start, &m));
    let (answer, took) = crate::clock::timed(|| serve_streamed(message, &mut timed_early));
    crate::wire::timed_text(took, &answer)
}

/// The next check worth running: checks are taken one at a time, in the order asked, and a
/// stopped one (a newer edit or button set its flag) is skipped. Never the newest of a batch:
/// a late automatic Feature check queued behind the Full one asked after it carries a set flag
/// and must not displace it (t2 1218zzFB). `None` once the queue is closed.
#[cfg(not(target_arch = "wasm32"))]
pub fn next_live<T>(
    checks: &std::sync::mpsc::Receiver<(T, Scope, std::sync::Arc<Stop>)>,
) -> Option<(T, Scope, std::sync::Arc<Stop>)> {
    loop {
        let c = checks.recv().ok()?;
        if !c.2.is_set() {
            return Some(c);
        }
    }
}

/// The colour a failed Boolean's tool is drawn in (sRGB).
pub const TOOL_TINT: [u8; 3] = [235, 90, 40];

/// The entities of `failed` in the body of its input node `input`.
fn named_in(failed: &NotMade, input: usize) -> Vec<scx_brep::Entity> {
    failed
        .entities
        .iter()
        .filter(|(n, _)| *n == input)
        .map(|(_, x)| *x)
        .collect()
}

/// What the error's named entities came to: none, or how many are marked and how many the
/// drawn bodies do not have (shells, regions, or ids of a body the operation made on the way).
fn named_said(named: usize, found: usize) -> String {
    match (named, found) {
        (0, _) => String::new(),
        (1, 1) => "; the entity the error names marked".to_string(),
        (n, f) if f == n => format!("; the {n} entities the error names marked"),
        (n, f) => format!("; {f} of the {n} entities the error names marked (the rest not drawn)"),
    }
}

/// What the NURBS switch did to the drawn inputs `s` of the operation that failed: nothing to
/// say with it off or where the operation is not the final one, else how many faces are left in
/// another form (PF8551: a face drawn in its own kind's colour is one the switch kept).
fn nurbs_said(switched: bool, s: &Scene) -> String {
    let left = s.faces.iter().filter(|f| f.kind != "nurbs").count();
    match (switched, left) {
        (false, _) => String::new(),
        (true, 0) => ", every face as NURBS".to_string(),
        (true, n) => format!(", as NURBS but {n} faces left in their own form"),
    }
}

/// The inputs of the node of `case` that was not made (`failed.node`), built under `mode`
/// and merged into one scene: a blend's body (its whole input), a Boolean's, a trim's or a split's body and
/// its tool (tinted [`TOOL_TINT`]); with what is shown ([`NoBody::shown`]) and which nodes and
/// marks ([`NoBody::marks`]). The entities the kernel's error
/// names ([`NotMade::entities`], row `PF5779`) are marked [`crate::scene::NAMED`]. With the
/// NURBS switch on and the final operation refused, they are its inputs as converted, the
/// bodies it was given (PF8551). `None` for a primitive, or where no input could be built.
pub fn failed_inputs(case: &Case, failed: &NotMade, mode: Mode) -> Option<(Scene, String, String)> {
    let node = failed.node;
    let named = failed.entities.len();
    let switched = case.nurbs() && case.final_operation().is_some_and(|(n, _)| n == node);
    let inputs: Vec<(usize, &str, Option<[u8; 3]>)> = match case.nodes.get(node)? {
        Node::Blend { body, .. } => {
            // the input with the edges the blend took, by the build's own selection
            let (input, edges) = blend_targets(case, node, mode).ok()?;
            let mut s = Scene::of(&input, mode.proofs()).ok()?;
            let ids: Vec<String> = edges.iter().map(ToString::to_string).collect();
            for e in &mut s.edges {
                e.target = ids.contains(&e.id);
            }
            let found = s.name(&input, &named_in(failed, *body));
            let n = ids.len();
            let marks = format!(
                "node {body}{}, the {n} edges it took marked{}",
                nurbs_said(switched, &s),
                named_said(named, found)
            );
            return Some((
                Scene::merge(vec![("input".to_string(), None, s)]),
                "Shown: the body before it".to_string(),
                marks,
            ));
        }
        Node::Boolean { a, b, .. } => vec![(*a, "body", None), (*b, "tool", Some(TOOL_TINT))],
        Node::Pushed(p) => vec![(p.body, "body", None)],
        Node::Trim { body, tool, .. } | Node::Split { body, tool, .. } => {
            vec![(*body, "body", None), (*tool, "tool", Some(TOOL_TINT))]
        }
        Node::Shell(s) => vec![(s.body, "body", None)],
        Node::Draft(d) => vec![(d.body, "body", None)],
        Node::Thickened(t) => vec![(t.body, "body", None)],
        _ => return None,
    };
    let mut parts = Vec::new();
    let mut said = Vec::new();
    let mut found = 0;
    // an input node in both slots (`subtract(a, a)`) is marked on both and counted once
    let mut counted = Vec::new();
    let converted = if switched {
        scx_lab::run::final_inputs(case, mode).ok()?
    } else {
        Vec::new()
    };
    for (n, label, tint) in inputs {
        let body = if switched {
            converted
                .iter()
                .find(|(m, ..)| *m == n)
                .map(|(_, b, _)| b.clone())
        } else {
            let mut c = case.clone();
            c.show = Some(n);
            c.expects.clear();
            // the switch is the final operation's: an input is drawn as it was built
            c.point.insert(
                scx_lab::case::NURBS.to_string(),
                scx_lab::case::Value::Text("off".to_string()),
            );
            shown_body(&c, mode).ok()
        };
        let Some(body) = body else {
            continue;
        };
        if let Ok(mut s) = Scene::of(&body, mode.proofs()) {
            let drawn = s.name(&body, &named_in(failed, n));
            if !counted.contains(&n) {
                counted.push(n);
                found += drawn;
            }
            said.push(format!("{label} = node {n}{}", nurbs_said(switched, &s)));
            parts.push((label.to_string(), tint, s));
        }
    }
    let drawn = match parts.as_slice() {
        [] => return None,
        [(label, ..)] => format!("Shown: only its {label}, before it"),
        _ => "Shown: its body and its tool (orange), before it".to_string(),
    };
    let marks = format!("{}{}", said.join(", "), named_said(named, found));
    Some((Scene::merge(parts), drawn, marks))
}

/// Runs the builds and the checks off the window's drawing path. Which builds run is the
/// window's [`crate::sched::Sched`]'s choice (row PF5901): each build is started and may be
/// cancelled on its own; a cancelled build's result never comes.
///
/// Cancelling is real: natively each build runs on a thread of its own with its own [`Stop`],
/// which the kernel's own checks poll (the build ends early, its result dropped); in the
/// browser each build runs in a Web Worker of its own, terminated when cancelled (a fresh one
/// started at once in its place, so a warm worker waits for the next build). The browser's
/// scheduler never cancels a running build ([`crate::sched::Policy::Queue`], row PF5960); a
/// worker is still ended where it fails.
pub struct Runner {
    #[cfg(not(target_arch = "wasm32"))]
    native: Native,
    #[cfg(target_arch = "wasm32")]
    web: web::Web,
}

/// A check asked natively: the request and its build, where it is still held.
#[cfg(not(target_arch = "wasm32"))]
type Checking = (Request, Option<KeptBuild>);

/// The builds the native runner keeps for their checks: the newest shown (its Feature check
/// and Full button) and one before it (a check asked as a newer body arrives).
#[cfg(not(target_arch = "wasm32"))]
const KEPT_BUILDS: usize = 2;

/// A shown build kept for its checks, with the identity captured as it was built.
#[cfg(not(target_arch = "wasm32"))]
type KeptBuild = (
    std::sync::Arc<std::sync::Mutex<CaseBuild>>,
    crate::pin::ScxKey,
);

/// The native runner: a thread per build, one check thread.
#[cfg(not(target_arch = "wasm32"))]
struct Native {
    wake: std::sync::Arc<dyn Fn() + Send + Sync>,
    /// The builds running, each with its flag.
    builds: Vec<(u64, std::sync::Arc<Stop>)>,
    checks: std::sync::mpsc::Sender<(Checking, Scope, std::sync::Arc<Stop>)>,
    /// The builds shown, by request number, for their checks (the newest few).
    shown: Vec<(u64, KeptBuild)>,
    done: std::sync::mpsc::Sender<Done>,
    receive: std::sync::mpsc::Receiver<Done>,
    /// The running check's flag: set when a newer edit makes it stale.
    stop: std::sync::Arc<Stop>,
}

/// [`show`], the build ended early once `stop` is set (its result then not worth showing).
pub fn show_until(req: &Request, stop: &Stop) -> Shown {
    let case = load(&req.source, &req.point).map_err(|e| match (e.line, e.column) {
        (Some(l), Some(c)) => format!("{} (line {l}, column {c})", e.message),
        _ => e.message,
    });
    let (mut times, mut build, mut key) = (None, None, None);
    let (scene, failed) = match &case {
        Ok(c) => {
            // every node the report needs, once: the checks report on this build and the
            // comparison takes its body (lab-one-build-1)
            let built = CaseBuild::new(c, req.mode, stop, &crate::clock::now);
            let at = crate::clock::now();
            let shown = match built.shown(c) {
                Ok((b, origins)) => {
                    let mut s = Scene::of(b, req.mode.proofs());
                    if let Ok(s) = &mut s {
                        s.origins(&crate::about::origin_lines(c, b, &origins));
                    }
                    (s, None)
                }
                Err(n) => {
                    let (said, reason) = no_body(c, &n);
                    // a stopped build's inputs are not built either
                    match (!stop.is_set())
                        .then(|| failed_inputs(c, &n, req.mode))
                        .flatten()
                    {
                        Some((s, shown, marks)) => (
                            Ok(s),
                            Some(NoBody {
                                said,
                                shown,
                                reason,
                                marks,
                            }),
                        ),
                        None => (Err(format!("{said}. {reason}")), None),
                    }
                }
            };
            times = Some([built.seconds(), crate::clock::now() - at]);
            build = Some(std::sync::Arc::new(std::sync::Mutex::new(built)));
            key = Some(crate::pin::ScxKey::new(&req.source, &req.point, req.mode));
            shown
        }
        Err(e) => (Err(e.clone()), None),
    };
    Shown {
        seq: req.seq,
        case,
        scene,
        failed,
        times,
        build,
        key,
    }
}

impl Runner {
    /// A runner; `wake` asks the window to redraw when a stage is done.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        use std::sync::Arc;
        use std::sync::mpsc::channel;
        let wake: Arc<dyn Fn() + Send + Sync> = Arc::new(wake);
        let (checks, check_rx) = channel::<(Checking, Scope, Arc<Stop>)>();
        let (done, receive) = channel();
        let check_done = done.clone();
        let w = wake.clone();
        // Large stacks, as the kernel's deep cases need (the window thread's is not used).
        let check = std::thread::Builder::new()
            .name("lab-check".into())
            .stack_size(256 << 20)
            .spawn(move || {
                while let Some(((req, build), scope, stop)) = next_live(&check_rx) {
                    let seq = req.seq;
                    // the kept build reports only for the input it was built from: else
                    // this check builds the request itself
                    let key = crate::pin::ScxKey::new(&req.source, &req.point, req.mode);
                    let build = build.filter(|(_, k)| *k == key).map(|(b, _)| b);
                    let done = match load(&req.source, &req.point) {
                        Ok(case) => {
                            let (report, body, timing) =
                                check(&case, req.mode, scope, &stop, build.as_deref());
                            // a stale check's report is dropped: a newer edit set its flag
                            if stop.is_set() {
                                continue;
                            }
                            Done::Checked {
                                seq,
                                scope,
                                report: Box::new(report),
                                body: Some(body.map_or(crate::pin::ScxBody::Not, |b| {
                                    crate::pin::ScxBody::Here(Arc::new(b))
                                })),
                                timing: Some(timing),
                                key: Some(key),
                            }
                        }
                        Err(e) => Done::Failed {
                            seq,
                            scope,
                            why: format!("case refused: {}", e.message),
                        },
                    };
                    if check_done.send(done).is_err() {
                        break;
                    }
                    w();
                }
            });
        debug_assert!(check.is_ok(), "the lab's check thread did not start");
        Self {
            native: Native {
                wake,
                builds: Vec::new(),
                checks,
                shown: Vec::new(),
                done,
                receive,
                stop: Arc::new(Stop::new()),
            },
        }
    }

    /// A runner; the builds and the check each in a Web Worker.
    #[cfg(target_arch = "wasm32")]
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        Self {
            web: web::Web::new(wake),
        }
    }

    /// Starts building `req`, beside any build already running.
    pub fn start(&mut self, req: Request) {
        #[cfg(not(target_arch = "wasm32"))]
        {
            use std::sync::Arc;
            let n = &mut self.native;
            let stop = Arc::new(Stop::new());
            let (seq, flag, done, wake) = (req.seq, stop.clone(), n.done.clone(), n.wake.clone());
            let spawned = std::thread::Builder::new()
                .name("lab-build".into())
                .stack_size(256 << 20)
                .spawn(move || {
                    let shown = show_until(&req, &flag);
                    // a cancelled build's result never comes
                    if !flag.is_set() && done.send(Done::Shown(Box::new(shown))).is_ok() {
                        wake();
                    }
                });
            match spawned {
                Ok(_) => n.builds.push((seq, stop)),
                Err(e) => {
                    let why = format!("the build thread did not start: {e}");
                    let _ = n.done.send(Done::Shown(Box::new(Shown {
                        seq,
                        case: Err(why.clone()),
                        scene: Err(why),
                        failed: None,
                        times: None,
                        build: None,
                        key: None,
                    })));
                    (n.wake)();
                }
            }
        }
        #[cfg(target_arch = "wasm32")]
        self.web.start(req);
    }

    /// Cancels the build of request `seq`, if it is running: its result never comes.
    pub fn cancel(&mut self, seq: u64) {
        #[cfg(not(target_arch = "wasm32"))]
        self.native.builds.retain(|(s, stop)| {
            if *s == seq {
                stop.set();
            }
            *s != seq
        });
        #[cfg(target_arch = "wasm32")]
        self.web.cancel(seq);
    }

    /// Asks for the check of `req` (built) at `scope`: [`Scope::Feature`] once its body is
    /// shown, [`Scope::Full`] from the button. A check still running is cancelled.
    pub fn check(&mut self, req: Request, scope: Scope) {
        #[cfg(not(target_arch = "wasm32"))]
        {
            let n = &mut self.native;
            n.stop.set();
            n.stop = std::sync::Arc::new(Stop::new());
            let build = n
                .shown
                .iter()
                .find(|(s, _)| *s == req.seq)
                .map(|(_, b)| b.clone());
            let seq = req.seq;
            // the checking thread gone: the check answered as failed, never left awaited
            if n.checks
                .send(((req, build), scope, n.stop.clone()))
                .is_err()
            {
                let _ = n.done.send(Done::Failed {
                    seq,
                    scope,
                    why: "the checking thread has ended".to_string(),
                });
            }
        }
        #[cfg(target_arch = "wasm32")]
        self.web.check(req, scope);
    }

    /// Cancels the check still running (the value changed).
    pub fn cancel_check(&mut self) {
        #[cfg(not(target_arch = "wasm32"))]
        self.native.stop.set();
        #[cfg(target_arch = "wasm32")]
        self.web.cancel_check();
    }

    /// The stages finished since the last poll.
    pub fn poll(&mut self) -> Vec<Done> {
        #[cfg(not(target_arch = "wasm32"))]
        {
            let n = &mut self.native;
            let mut out: Vec<Done> = n.receive.try_iter().collect();
            for d in &mut out {
                if let Done::Shown(b) = d {
                    n.builds.retain(|(s, _)| *s != b.seq);
                    // kept here for its checks, not handed on with the body
                    if let (Some(build), Some(key)) = (b.build.take(), b.key.clone()) {
                        n.shown.push((b.seq, (build, key)));
                        let over = n.shown.len().saturating_sub(KEPT_BUILDS);
                        n.shown.drain(..over);
                    }
                }
            }
            out
        }
        #[cfg(target_arch = "wasm32")]
        {
            self.web.poll()
        }
    }
}

/// Idle build workers started in a row that failed before they were ready, after which no
/// more idle ones are started (a build asked for still starts its own, its failure answered).
pub const START_TRIES: u32 = 3;

/// Idle build workers kept warm (loading a worker's program takes about a second): one for
/// the next build, one more while a drag's first and latest builds both run.
pub const WARM: usize = 2;

/// The count of build worker instances that failed to start in a row (t2 1220zzIZ,
/// 1220zzJH): a program that never loads must not start, fail and restart idle workers
/// forever. Only a new instance's first `ready` resets it, never a worker that stays ready.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct Starts {
    failed: u32,
}

impl Starts {
    /// An instance failed before it was ready, or could not be made at all.
    fn failed(&mut self) {
        self.failed = self.failed.saturating_add(1);
    }

    /// A new instance became ready: the program loads.
    fn loaded(&mut self) {
        self.failed = 0;
    }

    /// Whether an idle instance may be started to wait for the next build.
    fn may_warm(self) -> bool {
        self.failed < START_TRIES
    }
}

/// A build worker as [`Spares`] sees it: the browser's Web Worker (a scripted one in tests).
pub trait Spare {
    /// Whether an instance is running (a constructor that failed leaves none).
    fn running(&self) -> bool;
    /// Whether the running instance has said it is ready.
    fn ready(&self) -> bool;
    /// Whether the instance became ready since the last call: true once per instance.
    fn fresh(&mut self) -> bool;
    /// An idle instance's messages taken in: whether it failed itself.
    fn failed_itself(&mut self) -> bool;
    /// Ends the instance.
    fn end(&mut self);
    /// Starts a new instance in place of the running one.
    fn restart(&mut self);
}

/// The browser's idle build workers and their start failures. Idle (spare) instances, the
/// first one and each replacement, stop being started after [`START_TRIES`] failures in a
/// row: a failed bootstrap or a constructor that gives no worker counts once each, and only a
/// new instance's first `ready` starts the count afresh. A build asked for always gets a
/// worker of its own, past the limit too, and its failure is answered by the caller.
pub struct Spares<W> {
    idle: Vec<W>,
    starts: Starts,
    make: Box<dyn Fn() -> W>,
}

impl<W: Spare> Spares<W> {
    /// The pool, `make` starting a new instance, with its first spare started.
    pub fn new(make: impl Fn() -> W + 'static) -> Self {
        let mut s = Self {
            idle: Vec::new(),
            starts: Starts::default(),
            make: Box::new(make),
        };
        s.warm();
        s
    }

    /// Keeps a spare waiting for the next build, unless the limit is reached.
    pub fn warm(&mut self) {
        if self.idle.is_empty() && self.starts.may_warm() {
            let w = (self.make)();
            if w.running() {
                self.idle.push(w);
            } else {
                self.starts.failed();
            }
        }
    }

    /// A worker for a build asked for: a ready spare first, any spare next, a new one if
    /// none (past the limit too: the build's failure is answered, [`Self::failed`]).
    pub fn take(&mut self) -> W {
        let i = self.idle.iter().position(Spare::ready).unwrap_or(0);
        if i < self.idle.len() {
            self.idle.swap_remove(i)
        } else {
            (self.make)()
        }
    }

    /// Hands a worker back: a spare, or ended when enough are idle.
    pub fn rest(&mut self, mut w: W) {
        if self.idle.len() < WARM && w.running() {
            self.idle.push(w);
        } else {
            w.end();
        }
    }

    /// A cancelled build's worker, whose ask was posted and cannot be taken back: a new
    /// instance in its place as a spare (unless enough are idle or the limit is reached).
    pub fn replace(&mut self, mut w: W) {
        if self.idle.len() < WARM && self.starts.may_warm() {
            w.restart();
            if !w.running() {
                self.starts.failed();
            }
        } else {
            w.end();
        }
        self.rest(w);
    }

    /// A build's worker failed before it was ready.
    pub fn failed(&mut self) {
        self.starts.failed();
    }

    /// Once per poll, after the builds' messages are taken in: the spares' messages taken in
    /// (one that failed itself is ended), each new instance's first `ready`, spares' or
    /// `building`'s, counted, and a spare started if none is idle.
    pub fn poll<'a>(&mut self, building: impl IntoIterator<Item = &'a mut W>)
    where
        W: 'a,
    {
        for w in &mut self.idle {
            let failed = w.failed_itself();
            if w.fresh() {
                self.starts.loaded();
            }
            if failed {
                if !w.ready() {
                    self.starts.failed();
                }
                w.end();
            }
        }
        self.idle.retain(Spare::running);
        for w in building {
            if w.fresh() {
                self.starts.loaded();
            }
        }
        self.warm();
    }
}

/// The browser's half: the build between frames, the check in a Web Worker.
/// What a build worker's failure does (t2 1218zzFP), `building` the number of the build
/// awaited and `failure` the failure's number (none: the worker itself failed: it did not
/// start, a message could not be posted, its script did not load, or it reported an error of
/// its own).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BuildFailure {
    /// Whether the worker is ended, so the next build starts a new one: for its own failures,
    /// even while idle.
    pub retire: bool,
    /// The build that will not come and is answered as failed (its body saying why, its
    /// Feature check run in the check worker), if it is the one awaited. A numbered failure
    /// of an older build leaves the worker and the newer build alone.
    pub fail: Option<u64>,
}

/// See [`BuildFailure`].
#[must_use]
pub fn build_failure(building: Option<u64>, failure: Option<u64>) -> BuildFailure {
    match failure {
        None => BuildFailure {
            retire: true,
            fail: building,
        },
        Some(n) => BuildFailure {
            retire: false,
            fail: building.filter(|b| *b == n),
        },
    }
}

/// A body's record for another worker, or why it did not write: kept, so a made body that
/// cannot travel is never taken for no body (t2 1221zzMJ).
fn record_of(b: &scx_brep::Brep) -> Result<String, String> {
    scx_record::write_text(b).map_err(|e| format!("scx's body did not write: {e:?}"))
}

/// Which of the page's workers answers the check awaited (t2 1221zzMJ): the check worker
/// (asked for it) or the build worker reporting on its own build at Feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CheckOwner {
    /// The check worker, asked for it.
    Checker,
    /// The worker that built the request, reporting on its build.
    Build,
}

/// The page's one check awaited, with the worker that answers it: only that worker's answer
/// or failure settles it, so the idle check worker failing never fails a build's report.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CheckSlot(Option<(u64, Scope, CheckOwner)>);

impl CheckSlot {
    /// Awaits check `seq` at `scope` from `owner`, in place of any other.
    pub const fn ask(&mut self, seq: u64, scope: Scope, owner: CheckOwner) {
        self.0 = Some((seq, scope, owner));
    }

    /// The check awaited, no longer awaited (cancelled).
    pub const fn take(&mut self) -> Option<(u64, Scope, CheckOwner)> {
        self.0.take()
    }

    /// The check awaited.
    #[must_use]
    pub const fn pending(&self) -> Option<(u64, Scope, CheckOwner)> {
        self.0
    }

    /// `from` answered check `seq` at `scope` (a report or its failure): whether it was the
    /// one awaited, then no longer awaited.
    #[must_use]
    pub fn answered(&mut self, seq: u64, scope: Scope, from: CheckOwner) -> bool {
        let is = self.0 == Some((seq, scope, from));
        if is {
            self.0 = None;
        }
        is
    }

    /// A build can return its Feature report in the same poll as the body,
    /// before the page asks for it. Never rearm a cancelled or superseded check.
    #[cfg(any(target_arch = "wasm32", test))]
    fn shown(&mut self, seq: u64, newest: Option<u64>) -> bool {
        if newest != Some(seq) || self.pending().is_some() {
            return false;
        }
        self.ask(seq, Scope::Feature, CheckOwner::Build);
        true
    }

    /// Only the awaited report may reach the page, once, with its own body.
    #[cfg(any(target_arch = "wasm32", test))]
    fn report(&mut self, from: CheckOwner, c: crate::wire::Checked) -> Option<Done> {
        self.answered(c.seq, c.scope, from).then(|| Done::Checked {
            seq: c.seq,
            scope: c.scope,
            report: Box::new(c.report),
            body: Some(crate::pin::ScxBody::carried(c.body)),
            timing: c.timing,
            key: c.key,
        })
    }

    /// The check worker failed, numbered `failure` or its own failure (`None`): the check it
    /// was asked for that is answered as failed, if it owns the one awaited. An idle check
    /// worker's failure, or one of an older number, settles nothing.
    pub fn checker_failed(&mut self, failure: Option<u64>) -> Option<(u64, Scope)> {
        match self.0 {
            Some((seq, scope, CheckOwner::Checker)) if failure.is_none_or(|n| n == seq) => {
                self.0 = None;
                Some((seq, scope))
            }
            _ => None,
        }
    }
}

#[cfg(target_arch = "wasm32")]
pub(crate) mod web {
    use std::sync::{Arc, Mutex};

    use scx_lab::run::Scope;
    use scx_lab::{Case, load};
    use wasm_bindgen::JsCast as _;
    use wasm_bindgen::prelude::{Closure, JsValue};

    use super::{CheckOwner, Done, Request, Shown};
    use crate::wire::{
        Ask, READY, ask_text, build_text, checked_of, failed_of, failed_text, shown_of, unstaged,
        untimed,
    };

    /// The page's clock, in milliseconds (0 where it cannot be read).
    fn now_ms() -> f64 {
        web_sys::window()
            .and_then(|w| w.performance())
            .map_or(0.0, |p| p.now())
    }

    /// The workers' script (`lab-worker_loader.js`, the `lab-worker` program's loader): one
    /// instance builds, another checks, a third compares with the pin ([`crate::pin`], with
    /// the `pin` feature).
    const WORKER: &str = "./lab-worker_loader.js";
    /// The workers' program.
    const PROGRAM: &str = "./lab-worker_bg.wasm";

    /// The page's property holding the compiled program.
    const MODULE_KEY: &str = "scxLabWorkerModule";

    /// The workers' program, fetched and compiled once on the page and handed to every worker
    /// (row PF5960): a worker then starts in milliseconds rather than fetching and compiling
    /// the program (tens of MB) itself. Kept on the page (its window's property), the one
    /// place the page's workers all start from. None where the page cannot fetch (each worker
    /// then loads the program itself).
    fn module() -> Option<web_sys::js_sys::Promise> {
        use web_sys::js_sys::{Promise, Reflect, WebAssembly};
        let w = web_sys::window()?;
        let key = JsValue::from_str(MODULE_KEY);
        if let Ok(p) = Reflect::get(&w, &key).and_then(wasm_bindgen::JsCast::dyn_into::<Promise>) {
            return Some(p);
        }
        let t = now_ms();
        let p = WebAssembly::compile_streaming(&w.fetch_with_str(PROGRAM));
        Reflect::set(&w, &key, &p).ok()?;
        let timed = p.clone();
        wasm_bindgen_futures::spawn_local(async move {
            let ok = wasm_bindgen_futures::JsFuture::from(timed).await.is_ok();
            web_sys::console::log_1(&JsValue::from_str(&format!(
                "lab-timing worker_module={:.3} ok={ok}",
                (now_ms() - t) / 1e3
            )));
        });
        Some(p)
    }

    /// A running worker and its message and error handlers (kept alive as long as the
    /// worker).
    type Running = (
        web_sys::Worker,
        Closure<dyn Fn(web_sys::MessageEvent)>,
        Closure<dyn Fn(web_sys::Event)>,
    );

    /// One worker: started at once (loading its program takes about a second), its asks held
    /// until it says it is ready (a message posted while it loads is lost).
    pub(crate) struct Worker {
        running: Option<Running>,
        /// When the running worker was started (the page's clock, ms).
        born: f64,
        ready: bool,
        /// The instance became ready since [`super::Spare::fresh`] was last asked.
        fresh: bool,
        pub(crate) outbox: Option<String>,
        inbox: Arc<Mutex<Vec<String>>>,
        wake: Arc<dyn Fn() + Send + Sync>,
    }

    impl Worker {
        pub(crate) fn new(wake: &Arc<dyn Fn() + Send + Sync>) -> Self {
            let mut w = Self {
                running: None,
                born: 0.0,
                ready: false,
                fresh: false,
                outbox: None,
                inbox: Arc::new(Mutex::new(Vec::new())),
                wake: wake.clone(),
            };
            w.restart(wake);
            w
        }

        /// Starts a new instance (any running one ended first), its asks held until ready.
        fn restart(&mut self, wake: &Arc<dyn Fn() + Send + Sync>) {
            self.end();
            self.born = now_ms();
            // each instance its own inbox: an ended one's late message or failure never
            // reaches its replacement (t2 1220zzIZ)
            self.inbox = Arc::new(Mutex::new(Vec::new()));
            self.running = self.start(wake);
        }

        fn start(&self, wake: &Arc<dyn Fn() + Send + Sync>) -> Option<Running> {
            let worker = web_sys::Worker::new(WORKER).ok()?;
            // its first message is the compiled program (the loader instantiates it), or
            // nothing, where there is none, and it loads the program itself
            let (to, module) = (worker.clone(), module());
            let (inbox, w) = (self.inbox.clone(), wake.clone());
            wasm_bindgen_futures::spawn_local(async move {
                let m = match module {
                    Some(p) => wasm_bindgen_futures::JsFuture::from(p)
                        .await
                        .unwrap_or(JsValue::NULL),
                    None => JsValue::NULL,
                };
                // a module that cannot be posted: nothing, and the worker loads the program
                // itself; nothing posted at all: the worker never starts, which is its failure
                // (t2 1220zzIZ)
                if to.post_message(&m).is_err() && to.post_message(&JsValue::NULL).is_err() {
                    if let Ok(mut i) = inbox.lock() {
                        i.push(failed_text(
                            None,
                            "the worker's program could not be handed over",
                        ));
                    }
                    w();
                }
            });
            let (inbox, w) = (self.inbox.clone(), wake.clone());
            let on =
                Closure::<dyn Fn(web_sys::MessageEvent)>::new(move |e: web_sys::MessageEvent| {
                    if let Some(t) = e.data().as_string() {
                        if let Ok(mut i) = inbox.lock() {
                            i.push(t);
                        }
                        w();
                    }
                });
            worker.set_onmessage(Some(on.as_ref().unchecked_ref()));
            // a worker whose program fails to load or throws says so as an error event
            let (inbox, w) = (self.inbox.clone(), wake.clone());
            let on_error = Closure::<dyn Fn(web_sys::Event)>::new(move |_: web_sys::Event| {
                if let Ok(mut i) = inbox.lock() {
                    i.push(failed_text(None, "the worker failed to load or stopped"));
                }
                w();
            });
            worker.set_onerror(Some(on_error.as_ref().unchecked_ref()));
            Some((worker, on, on_error))
        }

        /// Ends the worker; the next ask starts a new one.
        pub(crate) fn end(&mut self) {
            if let Some((w, _, _)) = self.running.take() {
                w.terminate();
            }
            self.ready = false;
            self.outbox = None;
        }

        /// Holds `message` for the worker, started if need be, and posts it once it listens.
        /// `Err` where the worker cannot start or the message cannot be posted.
        pub(crate) fn send(
            &mut self,
            message: String,
            wake: &Arc<dyn Fn() + Send + Sync>,
        ) -> Result<(), &'static str> {
            if self.running.is_none() {
                self.restart(wake);
            }
            if self.running.is_none() {
                return Err("the worker did not start");
            }
            self.outbox = Some(message);
            self.flush()
        }

        fn flush(&mut self) -> Result<(), &'static str> {
            if let (true, Some((w, _, _))) = (self.ready, &self.running)
                && let Some(m) = self.outbox.take()
                && w.post_message(&JsValue::from_str(&m)).is_err()
            {
                return Err("the ask could not be posted to the worker");
            }
            Ok(())
        }

        /// The worker's messages since the last call, `ready` taken in (and a held ask posted).
        pub(crate) fn take(&mut self) -> (Vec<String>, Result<(), &'static str>) {
            let mut out = Vec::new();
            let mut posted = Ok(());
            let got: Vec<String> = self
                .inbox
                .lock()
                .map_or_else(|_| Vec::new(), |mut i| i.drain(..).collect());
            for t in got {
                if t == READY {
                    // the time a new worker takes to load (a cancelled build's replacement)
                    web_sys::console::log_1(&JsValue::from_str(&format!(
                        "lab-timing worker_ready={:.3}",
                        (now_ms() - self.born) / 1e3
                    )));
                    self.ready = true;
                    self.fresh = true;
                    posted = self.flush();
                } else {
                    out.push(t);
                }
            }
            (out, posted)
        }
    }

    impl super::Spare for Worker {
        fn running(&self) -> bool {
            self.running.is_some()
        }

        fn ready(&self) -> bool {
            self.ready
        }

        fn fresh(&mut self) -> bool {
            std::mem::take(&mut self.fresh)
        }

        fn failed_itself(&mut self) -> bool {
            let (got, posted) = self.take();
            posted.is_err()
                || got
                    .iter()
                    .any(|t| failed_of(t).is_some_and(|f| f.0.is_none()))
        }

        fn end(&mut self) {
            Self::end(self);
        }

        fn restart(&mut self) {
            let wake = self.wake.clone();
            Self::restart(self, &wake);
        }
    }

    /// A build in a worker of its own: the request, its case (loaded on the page:
    /// milliseconds) and the worker.
    struct Build {
        req: Request,
        case: Case,
        worker: Worker,
    }

    pub(super) struct Web {
        wake: Arc<dyn Fn() + Send + Sync>,
        /// The builds running (at most a drag's first and latest, [`crate::sched`]), each in
        /// its own worker: a cancelled one's worker is terminated (row PF5901).
        builds: Vec<Build>,
        /// Idle build workers, loading or ready, and their start failures.
        spares: super::Spares<Worker>,
        /// The build workers reporting on their build at Feature after its body came
        /// (lab-one-build-1): the request's number and the worker, rested once its report is
        /// in, ended where the check is cancelled.
        reporting: Vec<(u64, Worker, Vec<String>)>,
        /// The last request whose Feature report came from its build worker: its check is
        /// not asked again.
        reported: u64,
        /// The newest build still eligible to report. An edit cancels the
        /// report even while its replacement is queued behind this build.
        newest: Option<u64>,
        /// The check worker, for the Full button (it builds for itself) and a Feature check
        /// whose build worker is gone: a newer edit ends it while it checks.
        checker: Worker,
        /// The request and scope whose check is awaited, with the worker that answers it
        /// (the checker, posted or held, or a build worker reporting): only that worker
        /// settles it (t2 1221zzMJ).
        busy: super::CheckSlot,
        /// Results to hand over at the next poll.
        out: Vec<Done>,
    }

    impl Web {
        pub(super) fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
            let wake: Arc<dyn Fn() + Send + Sync> = Arc::new(wake);
            Self {
                builds: Vec::new(),
                spares: super::Spares::new({
                    let wake = wake.clone();
                    move || Worker::new(&wake)
                }),
                checker: Worker::new(&wake),
                reporting: Vec::new(),
                reported: 0,
                newest: None,
                busy: super::CheckSlot::default(),
                out: Vec::new(),
                wake,
            }
        }

        fn ask_of(req: Request, scope: Scope) -> Ask {
            Ask {
                seq: req.seq,
                scope,
                case: req.case,
                mode: req.mode,
                point: req.point,
                // the script goes with the ask only where it is not the bundled one (edited
                // or new, row PF5766)
                source: (crate::CASES.get(req.case).map(|c| c.1) != Some(&*req.source))
                    .then(|| req.source.to_string()),
            }
        }

        pub(super) fn start(&mut self, req: Request) {
            self.newest = self.newest.max(Some(req.seq));
            match load(&req.source, &req.point) {
                Err(e) => {
                    let why = match (e.line, e.column) {
                        (Some(l), Some(c)) => format!("{} (line {l}, column {c})", e.message),
                        _ => e.message,
                    };
                    self.out.push(Done::Shown(Box::new(Shown {
                        seq: req.seq,
                        case: Err(why.clone()),
                        scene: Err(why),
                        failed: None,
                        times: None,
                        build: None,
                        key: None,
                    })));
                }
                Ok(case) => {
                    let m = build_text(&Self::ask_of(req.clone(), Scope::Feature));
                    let mut worker = self.spares.take();
                    let sent = worker.send(m, &self.wake);
                    self.builds.push(Build { req, case, worker });
                    if let Err(why) = sent {
                        let i = self.builds.len() - 1;
                        self.build_fault(i, None, why);
                    }
                    self.spares.warm();
                }
            }
            (self.wake)();
        }

        /// Cancels build `seq`: an ask still held while its worker loads is dropped and the
        /// worker kept; a posted one cannot be interrupted, so its worker is terminated and a
        /// fresh one started in its place.
        pub(super) fn cancel(&mut self, seq: u64) {
            let Some(i) = self.builds.iter().position(|b| b.req.seq == seq) else {
                return;
            };
            let t = now_ms();
            let mut w = self.builds.swap_remove(i).worker;
            if w.outbox.take().is_none() {
                self.spares.replace(w);
            } else {
                self.spares.rest(w);
            }
            web_sys::console::log_1(&JsValue::from_str(&format!(
                "lab-timing build_cancel={:.3}",
                (now_ms() - t) / 1e3
            )));
        }

        /// A failure of build `i`'s worker, numbered or the worker's own
        /// ([`super::build_failure`]): the worker ended if it failed itself, and the build
        /// answered if it will not come: its body says why, and its case is loaded, so its
        /// Feature check still runs (in the check worker, which builds for itself) and Full
        /// stays available.
        fn build_fault(&mut self, i: usize, failure: Option<u64>, why: &str) {
            let Some(b) = self.builds.get_mut(i) else {
                return;
            };
            let what = super::build_failure(Some(b.req.seq), failure);
            if failure.is_none() && !b.worker.ready {
                self.spares.failed();
            }
            if what.retire {
                b.worker.end();
            }
            if what.fail.is_none() {
                return;
            }
            let b = self.builds.swap_remove(i);
            self.out.push(Done::Shown(Box::new(Shown {
                seq: b.req.seq,
                case: Ok(b.case),
                scene: Err(format!("build worker: {why}")),
                failed: None,
                times: None,
                build: None,
                key: None,
            })));
            self.spares.rest(b.worker);
        }

        /// Ends a running check: a worker cannot be interrupted, so it is terminated and the
        /// next check starts a new one. An ask still held for loading is simply dropped.
        pub(super) fn cancel_check(&mut self) {
            self.newest = None;
            self.drop_asked();
            // a build worker's report is a check too: ended, a fresh worker in its place
            for (_, w, _) in std::mem::take(&mut self.reporting) {
                self.spares.replace(w);
            }
        }

        /// No check awaited any more: the checker's, if it was asked, ended (an ask still
        /// held for its loading simply dropped).
        fn drop_asked(&mut self) {
            if let Some((_, _, CheckOwner::Checker)) = self.busy.take()
                && self.checker.outbox.take().is_none()
            {
                self.checker.end();
            }
        }

        /// The checker failed, numbered `failure` or its own failure (`None`, the worker then
        /// ended): the check it was asked for, if awaited, is answered as failed at the next
        /// poll. An idle checker's failure leaves a build's report awaited (t2 1221zzMJ).
        fn checker_fault(&mut self, failure: Option<u64>, why: &str) {
            if failure.is_none() {
                self.checker.end();
            }
            if let Some((seq, scope)) = self.busy.checker_failed(failure) {
                self.checker.outbox = None;
                self.out.push(Done::Failed {
                    seq,
                    scope,
                    why: why.to_string(),
                });
            }
        }

        pub(super) fn check(&mut self, req: Request, scope: Scope) {
            // The body already registered its Feature check, which may even
            // have finished in the poll that delivered the body.
            if scope == Scope::Feature {
                if self.reported == req.seq {
                    self.drop_asked();
                    return;
                }
                if self.busy.pending() == Some((req.seq, scope, CheckOwner::Build)) {
                    return;
                }
            }
            self.cancel_check();
            self.busy.ask(req.seq, scope, CheckOwner::Checker);
            if let Err(why) = self
                .checker
                .send(ask_text(&Self::ask_of(req, scope)), &self.wake)
            {
                self.checker_fault(None, &format!("check {why}"));
            }
        }

        /// One build's worker's messages: its body handed over (the worker back to idle), or
        /// its failure answered. Whether the build is still running.
        fn poll_build(&mut self, i: usize) -> bool {
            let Some(b) = self.builds.get_mut(i) else {
                return false;
            };
            let seq = b.req.seq;
            let (got, posted) = b.worker.take();
            if let Err(why) = posted {
                self.build_fault(i, None, why);
                return false;
            }
            let mut got = got.into_iter();
            while let Some(t) = got.next() {
                let (_, t) = untimed(&t);
                let (times, t) = unstaged(t);
                if let Some((n, why)) = failed_of(t) {
                    let before = self.builds.len();
                    self.build_fault(i, n, &why);
                    if self.builds.len() < before {
                        return false;
                    }
                    continue;
                }
                if let Some((n, scene, failed)) = shown_of(t).filter(|(n, _, _)| *n == seq) {
                    let b = self.builds.swap_remove(i);
                    self.out.push(Done::Shown(Box::new(Shown {
                        seq: n,
                        case: Ok(b.case),
                        scene,
                        failed,
                        times,
                        build: None,
                        key: None,
                    })));
                    // the worker goes on to report on its build (lab-one-build-1); an older
                    // value's report is not wanted: its worker is ended
                    if self.busy.shown(n, self.newest) {
                        self.reporting.push((n, b.worker, got.collect()));
                    } else {
                        self.spares.replace(b.worker);
                    }
                    return false;
                }
            }
            true
        }

        /// The reporting build workers' answers: a Feature report (the worker then rested),
        /// or why there is none.
        fn poll_reporting(&mut self) {
            let mut i = self.reporting.len();
            while i > 0 {
                i -= 1;
                let Some((seq, w, held)) = self.reporting.get_mut(i) else {
                    continue;
                };
                let seq = *seq;
                let (got, posted) = w.take();
                // a failure of the worker itself (not numbered) retires it (t2 1220zzLI)
                let mut retire = posted.is_err();
                let mut done = posted.err().map(|why| Err(format!("check {why}")));
                for t in std::mem::take(held).into_iter().chain(got) {
                    let (_, t) = untimed(&t);
                    if let Some(c) = checked_of(t) {
                        if c.seq != seq {
                            continue;
                        }
                        let Some(report) = self.busy.report(CheckOwner::Build, c) else {
                            continue;
                        };
                        self.out.push(report);
                        done = Some(Ok(()));
                    } else if let Some((n, why)) = failed_of(t)
                        && n.is_none_or(|s| s == seq)
                    {
                        retire |= n.is_none();
                        if done.is_none() {
                            done = Some(Err(why));
                        }
                    }
                }
                if let Some(d) = done {
                    let (_, w, _) = self.reporting.swap_remove(i);
                    // the build's Feature result is in, a report or a failure: a Feature
                    // check asked later (or already) takes it, never building again
                    match d {
                        Ok(()) => self.reported = seq,
                        Err(why) if self.busy.answered(seq, Scope::Feature, CheckOwner::Build) => {
                            self.reported = seq;
                            self.out.push(Done::Failed {
                                seq,
                                scope: Scope::Feature,
                                why,
                            });
                        }
                        Err(_) => {}
                    }
                    if retire {
                        self.spares.replace(w);
                    } else {
                        self.spares.rest(w);
                    }
                }
            }
        }

        pub(super) fn poll(&mut self) -> Vec<Done> {
            let mut i = self.builds.len();
            while i > 0 {
                i -= 1;
                self.poll_build(i);
            }
            // spares' messages taken in, new instances' first `ready` counted, a spare kept
            // (no restart loop past the limit, t2 1220zzJH)
            self.spares
                .poll(self.builds.iter_mut().map(|b| &mut b.worker));
            self.poll_reporting();
            let (checked, posted) = self.checker.take();
            if let Err(why) = posted {
                self.checker_fault(None, &format!("check {why}"));
            }
            for t in checked {
                let (_, t) = untimed(&t);
                if let Some((seq, why)) = failed_of(t) {
                    // the worker's own failure (no number) ends it: the next check starts
                    // anew; it fails only the check it was asked for (t2 1221zzMJ)
                    self.checker_fault(seq, &why);
                    continue;
                }
                if let Some(c) = checked_of(t)
                    && let Some(report) = self.busy.report(CheckOwner::Checker, c)
                {
                    self.out.push(report);
                }
            }
            std::mem::take(&mut self.out)
        }
    }
}

#[cfg(test)]
mod tests {
    //! The browser's spare build workers driven through [`Spares::poll`] with scripted
    //! workers (t2 1220zzJH): each new instance fails to load, cannot be made, or loads.
    use std::sync::{Arc, Mutex, MutexGuard};

    use super::{START_TRIES, Spare, Spares};

    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    enum Fate {
        /// The constructor gives no worker.
        NoWorker,
        /// The worker's unnumbered failure arrives before it is ready.
        FailsLoading,
        /// The worker says it is ready.
        Loads,
    }

    /// What the next instances do, and how many were made.
    struct Script {
        fate: Fate,
        made: u32,
    }

    struct Mock {
        running: bool,
        ready: bool,
        fresh: bool,
        pending: Option<Fate>,
        script: Arc<Mutex<Script>>,
    }

    impl Mock {
        fn new(script: &Arc<Mutex<Script>>) -> Self {
            let fate = {
                let mut s = lock(script);
                s.made += 1;
                s.fate
            };
            Self {
                running: fate != Fate::NoWorker,
                ready: false,
                fresh: false,
                pending: (fate != Fate::NoWorker).then_some(fate),
                script: script.clone(),
            }
        }
    }

    impl Spare for Mock {
        fn running(&self) -> bool {
            self.running
        }

        fn ready(&self) -> bool {
            self.ready
        }

        fn fresh(&mut self) -> bool {
            std::mem::take(&mut self.fresh)
        }

        fn failed_itself(&mut self) -> bool {
            match self.pending.take() {
                Some(Fate::FailsLoading) => true,
                Some(Fate::Loads) => {
                    self.ready = true;
                    self.fresh = true;
                    false
                }
                _ => false,
            }
        }

        fn end(&mut self) {
            self.running = false;
            self.ready = false;
            self.pending = None;
        }

        fn restart(&mut self) {
            *self = Self::new(&self.script);
        }
    }

    fn pool(fate: Fate) -> (Arc<Mutex<Script>>, Spares<Mock>) {
        let script = Arc::new(Mutex::new(Script { fate, made: 0 }));
        let make = {
            let script = script.clone();
            move || Mock::new(&script)
        };
        (script, Spares::new(make))
    }

    /// One `Web::poll`: the build's messages taken in (its `ready` among them), then the
    /// spares'.
    fn poll(spares: &mut Spares<Mock>, building: Option<&mut Mock>) {
        match building {
            Some(b) => {
                b.failed_itself();
                spares.poll(Some(b));
            }
            None => spares.poll(None),
        }
    }

    fn lock(script: &Arc<Mutex<Script>>) -> MutexGuard<'_, Script> {
        script.lock().expect("the script's lock")
    }

    fn made(script: &Arc<Mutex<Script>>) -> u32 {
        lock(script).made
    }

    #[test]
    fn spares_that_never_load_stop_at_the_limit() {
        for fate in [Fate::FailsLoading, Fate::NoWorker] {
            let (script, mut spares) = pool(fate);
            for _ in 0..12 {
                poll(&mut spares, None);
            }
            assert_eq!(made(&script), START_TRIES, "{fate:?}");
            assert_eq!(spares.starts.failed, START_TRIES, "{fate:?}");
            assert!(spares.idle.is_empty(), "{fate:?}");
        }
    }

    #[test]
    fn spares_that_fail_while_a_ready_build_runs_stop_at_the_limit() {
        // t2's reproduction: A is ready and builds a slow case for all 12 polls; each spare
        // fails before it is ready. A's `ready` counts once, when it first came, so it does
        // not reset the count at every poll
        for fate in [Fate::FailsLoading, Fate::NoWorker] {
            let (script, mut spares) = pool(Fate::Loads);
            poll(&mut spares, None);
            let mut a = spares.take();
            assert!(a.ready());
            lock(&script).fate = fate;
            spares.warm();
            for _ in 0..12 {
                poll(&mut spares, Some(&mut a));
            }
            assert_eq!(made(&script), 1 + START_TRIES, "{fate:?}");
            assert_eq!(spares.starts.failed, START_TRIES, "{fate:?}");
            assert!(spares.idle.is_empty() && a.ready(), "{fate:?}");
        }
    }

    #[test]
    fn a_build_asked_for_past_the_limit_starts_and_its_load_restarts_the_spares() {
        let (script, mut spares) = pool(Fate::NoWorker);
        for _ in 0..12 {
            poll(&mut spares, None);
        }
        assert_eq!(made(&script), START_TRIES);
        // a build asked for still gets a worker of its own; one that cannot start is answered
        // as failed by the page (Web::build_fault), and the spares stay stopped
        let w = spares.take();
        assert_eq!(made(&script), START_TRIES + 1);
        assert!(!w.running());
        spares.failed();
        poll(&mut spares, None);
        assert_eq!(made(&script), START_TRIES + 1);
        // a later build's worker loads: the count starts afresh and a spare is started again
        lock(&script).fate = Fate::Loads;
        let mut w = spares.take();
        assert_eq!(made(&script), START_TRIES + 2);
        poll(&mut spares, Some(&mut w));
        assert_eq!(spares.starts.failed, 0);
        assert_eq!(made(&script), START_TRIES + 3);
        assert_eq!(spares.idle.len(), 1);
        poll(&mut spares, Some(&mut w));
        assert!(spares.idle[0].ready() && w.ready());
        assert_eq!(made(&script), START_TRIES + 3);
    }

    #[test]
    fn a_cancelled_builds_replacement_spares_stop_at_the_limit() {
        let (script, mut spares) = pool(Fate::Loads);
        poll(&mut spares, None);
        let a = spares.take();
        // the cancelled build's posted ask cannot be taken back: a new instance in its place,
        // and each one that fails counts
        lock(&script).fate = Fate::FailsLoading;
        spares.replace(a);
        assert_eq!(made(&script), 2);
        for _ in 0..12 {
            poll(&mut spares, None);
        }
        assert_eq!(made(&script), 1 + START_TRIES);
        assert_eq!(spares.starts.failed, START_TRIES);
        // past the limit a cancelled build's worker is ended, not replaced
        let b = Mock::new(&script);
        let before = made(&script);
        spares.replace(b);
        assert_eq!(made(&script), before);
        assert!(spares.idle.is_empty());
        // a replacement whose constructor gives no worker counts too
        let (script, mut spares) = pool(Fate::Loads);
        poll(&mut spares, None);
        let a = spares.take();
        lock(&script).fate = Fate::NoWorker;
        spares.replace(a);
        assert_eq!(spares.starts.failed, 1);
        assert!(spares.idle.is_empty());
    }

    #[test]
    fn only_the_current_bodys_report_reaches_the_page_once() {
        use super::{CheckOwner, CheckSlot, Done, Scope};
        use crate::wire::checked_of;

        let report = |seq: u64, scope: &str| {
            checked_of(&format!(
                "report\t{seq}\t{scope}\tsample\nbody\tbody{seq}\n"
            ))
            .expect("worker report")
        };
        let mut slot = CheckSlot::default();
        // A drag queued a replacement, but the old body can still be displayed.
        assert!(!slot.shown(1, None));
        assert!(!slot.shown(1, Some(2)));
        assert!(
            slot.report(CheckOwner::Build, report(1, "feature"))
                .is_none()
        );
        // The current body and its report arrived together.
        assert!(slot.shown(2, Some(2)));
        assert!(
            slot.report(CheckOwner::Build, report(2, "feature"))
                .is_some()
        );
        for (owner, other) in [
            (CheckOwner::Build, CheckOwner::Checker),
            (CheckOwner::Checker, CheckOwner::Build),
        ] {
            slot.ask(1, Scope::Feature, owner);
            slot.ask(2, Scope::Feature, owner);
            assert!(!slot.shown(1, Some(1)));
            assert!(slot.report(owner, report(1, "feature")).is_none());
            assert!(slot.report(owner, report(2, "full")).is_none());
            assert!(slot.report(other, report(2, "feature")).is_none());
            assert_eq!(slot.pending(), Some((2, Scope::Feature, owner)));
            assert!(matches!(
                slot.report(owner, report(2, "feature")),
                Some(Done::Checked {
                    seq: 2,
                    body: Some(crate::pin::ScxBody::Record(body)),
                    ..
                }) if body.as_ref() == "body2"
            ));
            assert!(slot.report(owner, report(1, "feature")).is_none());
            assert!(slot.report(owner, report(2, "feature")).is_none());
        }
        slot.ask(2, Scope::Full, CheckOwner::Checker);
        assert!(
            slot.report(CheckOwner::Checker, report(2, "feature"))
                .is_none()
        );
        assert!(
            slot.report(CheckOwner::Checker, report(2, "full"))
                .is_some()
        );
    }

    /// The page's checks as its poll meets them (t2 1221zzMJ): the build worker reports on
    /// its build at Feature while the idle check worker fails before, alongside (the same
    /// poll, either way round) or after that report; the comparison awaiting Feature always
    /// gets the build's side. A check the checker was asked for fails with it.
    #[test]
    fn only_the_worker_asked_settles_a_check() {
        use scx_lab::run::Scope;

        use super::{CheckOwner, CheckSlot};
        use crate::pin::{PinGate, PinStep};

        /// One poll's events, in order: `true` the build's Feature report, `false` the idle
        /// checker's own failure. The comparison's step from them.
        fn poll(slot: &mut CheckSlot, gate: &mut PinGate<u32>, events: &[bool]) -> Option<u64> {
            let mut step = None;
            for &report in events {
                if report {
                    assert!(slot.answered(5, Scope::Feature, CheckOwner::Build));
                    step = gate.settle(5, Ok(42)).or(step);
                } else if let Some((seq, _)) = slot.checker_failed(None) {
                    step = gate.settle(seq, Err("check worker failed".into())).or(step);
                }
            }
            match step {
                Some(PinStep::Compare(a, side)) if *side == 42 => Some(a),
                _ => None,
            }
        }
        let orders: [&[&[bool]]; 5] = [
            &[&[false], &[true]],
            &[&[false, true]],
            &[&[true, false]],
            &[&[true], &[false]],
            &[&[false], &[false], &[true]],
        ];
        for order in orders {
            let mut slot = CheckSlot::default();
            let mut gate = PinGate::<u32>::default();
            gate.input(5);
            assert!(gate.ask(9).is_none());
            slot.ask(5, Scope::Feature, CheckOwner::Build);
            let compared = order
                .iter()
                .filter_map(|events| poll(&mut slot, &mut gate, events))
                .collect::<Vec<_>>();
            assert_eq!(compared, [9], "{order:?}");
            assert_eq!(slot.pending(), None, "{order:?}");
            // reopened: the build's side, never the checker's failure
            assert!(
                matches!(gate.ask(10), Some(PinStep::Compare(10, s)) if *s == 42),
                "{order:?}"
            );
        }
        // a check the checker was asked for: its answer is its own, its failure fails it
        let mut slot = CheckSlot::default();
        slot.ask(6, Scope::Full, CheckOwner::Checker);
        assert!(!slot.answered(6, Scope::Full, CheckOwner::Build));
        assert_eq!(slot.checker_failed(Some(5)), None);
        assert_eq!(slot.checker_failed(None), Some((6, Scope::Full)));
        assert_eq!(slot.pending(), None);
        slot.ask(7, Scope::Feature, CheckOwner::Checker);
        assert_eq!(slot.checker_failed(Some(7)), Some((7, Scope::Feature)));
        // a Feature check of the checker's, failed, reaches the comparison as no side
        let mut gate = PinGate::<u32>::default();
        gate.input(7);
        assert!(gate.ask(11).is_none());
        assert!(matches!(
            gate.settle(7, Err("check worker failed".into())),
            Some(PinStep::Refuse(11, _))
        ));
        // the checker's report of a check now the build's does not settle it
        slot.ask(8, Scope::Feature, CheckOwner::Build);
        assert!(!slot.answered(8, Scope::Feature, CheckOwner::Checker));
        assert_eq!(slot.checker_failed(Some(8)), None);
        assert!(slot.answered(8, Scope::Feature, CheckOwner::Build));
    }
}
