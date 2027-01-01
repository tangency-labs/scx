// Written for solidcorex. Apache-2.0.
//! The rig's Boolean corpus (the pin's `kernel_cases/booleans`) through `scx_boolean` beside
//! the pin's `solidcore_ops::boolean` (research 81 row `PR1`), shaped as `t_fillets`.
//!
//! **What runs.** Every `boolean` and `union_all` step of every case, on the recorded bodies
//! it starts from (through the case's `copy` and `tagged` steps). scx reads a record and runs
//! each call through `scx_rig`, the one mapping of SolidCraft's calls to scx; the pin reads it with
//! `Body::from_record`, under every upstream fix, as the rig does. A step whose operand an
//! earlier step made has no recorded body. An earlier Boolean's result is threaded through as
//! scx's own (never the pin's); an extrusion and a straight-path sweep are built through
//! `scx_rig` (as `scx_make` maps them); any other constructor lands `unsupported` and
//! names it. A call whose earlier step is not built lands `unsupported earlier <how> <name>`
//! (never `differs`). The pin side runs only on recorded operands.
//!
//! **How a call lands** (one line per call in `booleans_count.txt`: `key outcome detail`):
//! - `built truth+pin` / `built truth`: scx built a result whose volume is the case's
//!   closed-form `expected.volume_mm3` within its tolerance (the rig's rule); `+pin` where the
//!   pin's volume and area also agree with scx's at 1e-6;
//! - `built bounded+pin` / `built bounded`: the same, where the closed form accepts a width of
//!   more than 1e-4: a coarse volume condition passed ([`crate::wide_truths`]);
//! - `built pin`: no closed form for the call, and scx's volume and area equal the pin's at 1e-6;
//! - `built unchecked`: scx built, and nothing to judge it by (no closed form and the pin
//!   refused or was not measurable);
//! - `built sampled owed=<Kind>`: built by a ported method scx has not certified
//!   (`Basis::Sampled`, 04 §1 12-01) and meeting the closed form, or with none the pin's
//!   volume and area at 1e-6; otherwise `differs sampled owed=<Kind>`, which fails the run;
//! - `differs truth <rel>` / `differs pin <rel>`: scx built and the volume is off the closed
//!   form, or (no closed form) off the pin's volume or area, by a relative error at most the
//!   power of ten shown;
//! - `refused <name>` / `unsupported <name>` / `failed <name>`: scx's stable error name
//!   (`refused truth <name>` where the case expects a refusal);
//! - `input <why>`: the record does not open, or the step does not map.
//!
//! Every count line ends with `pin=<category>`: what the pin landed (`built`, `refused`,
//! `unsupported`, `failed` or `input`), so a call scx does not build reads as a gap (the pin
//! builds it) or parity (it also fails).
//!
//! The truth is `expected.volume_mm3` of a case whose one result body is the call's output
//! (the rig's rule; a case with several results or none gets none). Where the pin disagrees
//! with a met truth the line says `built truth` alone and the write-up (81 §59) lists it.
//! Where scx is the one to change, the row is named here: PF13701 for
//! `3012-filleted-boxes-1e-4-apart-cut` both ways round, whose two flat strips 1e-4 wide
//! scx drops and the pin keeps.
//!
//! **The gate.** This is a progress count, not the step-9 gate: the test fails when a call
//! lands worse than `booleans_count.txt` records, lands another way at the same rank (a
//! changed cause or category: judge it, then bless), or builds a volume that misses its closed
//! form and is not listed in `KNOWN`; a listed call that stops missing fails too, so the
//! list stays current. `SCX_BLESS_BOOLEANS=1` rewrites the file. The whole table, scx and
//! pin side by side, goes to `booleans_outcomes.txt` in the test's temporary directory.

use scx_brep::op::PlainCx;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::Read as _;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use serde_json::Value as Json;

use super::pin_record::tree;
use super::proofs::{Counts, counts};
use super::{boundaries, sampled};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};

#[cfg(scx_pin_recorder)]
use solidcore_ops as ops;

/// The pin's boolean as SolidCraft runs it, the lab's (its docs say why not the bare call).
#[cfg(scx_pin_recorder)]
#[path = "../../../scx-lab-pin/src/booleans.rs"]
mod application;

#[cfg(scx_pin_recorder)]
use crate::pin_cache::Enc;
use crate::pin_cache::{self, Dec, Pins};
use crate::wide_truths::within;

const BLESS: &str = "SCX_BLESS_BOOLEANS";
const COUNTS: Counts = counts!("booleans");
/// Case files whose recorded `volume_mm3` is off: case, recorded, true. The files are copies
/// of the pin's (`cargo xtask sync-pin-cases --check`), so they are corrected here.
///
/// `3850-hole-through-wall-after-cross-cut` is the cross-cut body less the hole, with no
/// volume code of either kernel (tanh-sinh at 50 digits, the same at two steps):
/// - the cross-cut body: `V0 = Int_{-25}^{25} w(y) (50 - h(y)) dy`, with
///   `w = 2 sqrt(625 - y^2) - 25 [|y| < 12.5]` and `h = 2 sqrt(400 - y^2)` for `|y| < 20`, else
///   0, split at 12.5 and 20: 32897.506004279837.
/// - the hole: `H = Int over x^2 + w^2 <= 25 of sqrt(625 - x^2) - sqrt(400 - w^2)`
///   = 395.201538294041. `sqrt(400 - w^2)` is at least 19.36 there, so the 12.5 of the file's
///   `max` is never taken.
/// - `V0 - H = 32502.304465985796`.
///
/// The file's 32502.3067 is its `method`'s `32897.506 - 395.1993`: the same integrals and the
/// right `V0`, but a hole of "395.199 (python quadrature)", 2.2e-3 too small. That figure could
/// not be reproduced: the rule used is not recorded, and midpoint grids of 200 to 2000 cells a
/// side over the same integral do not give it.
///
/// `018-external-m10-both-hands` is a d10 x 30 cylinder less a right-hand and a left-hand
/// groove. The file's 1804.920030661 is right for grooves on true helices. The file's tool is not
/// that body: its walls are rational quadratics of 16 arcs a turn, whose points at an angle `x`
/// from an arc's middle stand at `z = P a sin(x) / (2 pi sin(a))` from it, `a = pi / 16`, where
/// a helix has `P x / (2 pi)`: up to 1.16e-4 off along the axis. (All its walls, sampled, are
/// this to 1.5e-14, its roots cylinders of radius `r1 = 5 - 5 H / 8`.) At a fixed angle the
/// grooves repeat every `P` along the axis and the cylinder is 20 `P` long, so each groove alone
/// still takes the fraction `g(r)` of the ideal one, and only what the two share moves, with the
/// distance `D` between them along the axis:
/// - ideal: `2 pi L Int_0^5 r (1 - g)^2 dr = 1804.920030660687`, the file's figure.
/// - the shared part less the ideal one:
///   `L Int_{r1}^5 r Int_0^{2 pi} O(D(t), g) / P - g^2 dt dr = 0.004731880225`, `O` the overlap
///   per pitch of two grooves `g P` wide and `D` apart, linear between its kinks, which the
///   rule is split at. Gauss with 8 points on 50 to 1600 pieces in `r`: the same to 1e-14.
/// - together 1804.924762540911, good to about 1e-11 (the rounding of doubles at this size).
///
/// Four more files give their volume to a few decimals or for true helices; each is derived
/// again at full precision with plain Python doubles, no kernel (`tests/data/corrected-volumes`).
/// The pin's recorded volume (`booleans_pin.txt`) and scx's (`booleans_outcomes.txt` with the
/// truth's tolerance at 1e-13) are read beside each:
/// - `2243-step-export-flanged-enclosure` (the file: 49076.73, two decimals): its method at full
///   precision, `V = 2.5 (100 x 79 - (4 - pi) 9) + 30 (80 x 79 - (4 - pi) 9) - 74 x 73 x 30 +
///   8 x 8 x 30 + 2 pi 2.5^2 x 3 = 49076.72557568464` (`closed_forms.py`). The pin and scx both
///   give 49076.725573518 from the recorded bodies, 2.2e-6 below it: the bodies' coordinates carry
///   solver residues of 1e-10 (the flange's `x` from -10.00000000012 to 89.99999999914), over
///   3.5e4 mm2 of surface, which is that much volume, and neither kernel is at fault.
/// - `4877-pocket-on-tab-joined-to-chamfered-disc` (the file: 20403.0482, four decimals): the disc
///   less its chamfer ring, `pi (25^2 x 10 - (25 - 1/3))`, plus the tab 20 x 12 x 4 less the part
///   of it inside the disc, less the pocket 24. The tab (x 0..20, y -34..-22) inside the disc's
///   radius `R` is the segment `R^2 pi / 4 - 11 sqrt(R^2 - 484) - R^2 asin(22 / R) / 2`, `R = 24 + z`
///   below `z = 1` and 25 above: 90.41323158826293 over the four mm. 20403.0482345594; the pin
///   and scx give it to every digit.
/// - `4280-circular-pattern-of-sweep-cut-groove-on-hub` (the file: a numeric integral steady to
///   3e-6 relative): the file's method with the angle integral exact between the tube's crossings
///   of the hub's surface and adaptive Gauss-Legendre outside (`v4280.py`). The hub is
///   29625.699465562648 (the file's 29625.699466) and a groove inside it 162.45243660242912 (the
///   file's 162.452357, 4.9e-7 relative low), so `V = 28650.984845948075`; the pin's is
///   28650.984845948267, 1.9e-10 apart, and scx's 28650.984845948.
/// - `017-external-m10-chamfered-tip` (the file: true helices): the grooves are rational quadratics
///   of 16 arcs a turn, which stand `P a sin(x) / (2 pi sin(a))` along the axis at the angle `x`
///   from an arc's middle where a helix has `P x / (2 pi)` (the record's walls give it to 1e-16,
///   `record_check.py`). That moves nothing where the stock is a whole number of pitches long (001's
///   1954.24591725, the file's, is the same for both); the chamfers cut it short, and the length
///   the groove takes there depends on its phase, `thread_cov.py`: exact in the angle, adaptive in
///   the radius. With the record's chamfer radius 4.0798480084790345 (the file's method has
///   4.07984825) the helix gives 1945.3545176352 and the arcs 1945.3545145044236, the pin's
///   1945.354514504417 to 7e-12 and scx's 1945.354514504. 024-internal-rc-1-2-taper, a tapered
///   thread of the same kind, is not derived: the pin and scx both give 17217.30120415, 2.6e-7
///   under the file's.
const CORRECTED: [(&str, f64, f64); 6] = [
    (
        "3850-hole-through-wall-after-cross-cut",
        32_502.306_7,
        32_502.304_465_985_796,
    ),
    (
        "018-external-m10-both-hands",
        1_804.920_030_661,
        1_804.924_762_540_911,
    ),
    (
        "2243-step-export-flanged-enclosure",
        49_076.73,
        49_076.725_575_684_64,
    ),
    (
        "4877-pocket-on-tab-joined-to-chamfered-disc",
        20_403.048_2,
        20_403.048_234_559_4,
    ),
    (
        "4280-circular-pattern-of-sweep-cut-groove-on-hub",
        28_650.985_324_946_51,
        28_650.984_845_948_075,
    ),
    (
        "017-external-m10-chamfered-tip",
        1_945.354_522_563,
        1_945.354_514_504_423_6,
    ),
];

/// The true volume of case `name`, whose file records `recorded` ([`CORRECTED`]).
fn true_volume(name: &str, recorded: f64) -> f64 {
    let Some((_, was, v)) = CORRECTED.iter().find(|c| c.0 == name) else {
        return recorded;
    };
    assert_eq!(
        recorded, *was,
        "{name}: the file changed, check its correction"
    );
    *v
}

/// Cases that expect a refusal and say the sliver itself would be right too: its volume, and the
/// relative error the integral and scx's own section curve leave it.
///
/// `38456-ball-in-a-coil-that-touches-it-shared`: the depth of the coil's recorded wall inside
/// the ball (1.85e-5 at most, more than the resolution), integrated over the wall on grids of
/// 161 and 321 points a side: 4.00933e-9 and 4.00927e-9.
const SLIVERS: [(&str, f64, f64); 1] = [(
    "38456-ball-in-a-coil-that-touches-it-shared",
    4.0093e-9,
    0.02,
)];

/// The relative accuracy both sides' volumes and areas are asked for.
const ACCURACY: f64 = 1e-8;
/// The relative difference of scx's volume and area from the pin's that still counts as the
/// same result.
const SAME: f64 = 1e-6;
/// The work one scx Boolean may spend: deterministic, and a limit of these tests alone (a caller
/// who names none has none). The dearest built calls known are the form twins of
/// `pt-fcddb8b0e515c6c7` and `pt-f2061158ed5e4ea8`: 8.98e6 and 8.54e6 under Prove.
const BUDGET: u64 = 10_000_000;
/// The areas of the corpus replayed (every area holds `boolean` steps; the rig's `booleans`
/// area is the operation's own).
const AREAS: [&str; 19] = [
    "assemblies",
    "booleans",
    "construction",
    "continuity",
    "crashes",
    "fillets",
    "frames",
    "history",
    "import",
    "inspect",
    "ladder",
    "plastic",
    "sheet-metal",
    "shell",
    "solids",
    "surfaces",
    "sweeps",
    "tessellation",
    "threads",
];
/// Calls scx does not finish in reasonable time: the work they spend is not charged to the
/// budget, so the run lands them as `failed` with this reason instead of running them. Each is a
/// defect to fix, then to take off this list.
const HANGS: [(&str, &str); 0] = [];
/// Calls that build a volume missing the closed form today, each with its cause. They are
/// listed in the outcome table and do not fail the gate; a listed call that stops missing does.
const KNOWN: [(&str, &str); 0] = [];

fn corpus() -> PathBuf {
    crate::pin_cases::kernel_cases()
}

/// Where an operand comes from: a recorded body, or a step scx builds itself.
#[derive(Clone)]
enum Src {
    /// A recorded body and its trust.
    Rec(Json, bool),
    /// An `extrude` step's params.
    Extrude(Json),
    /// A `sweep` step's params.
    Sweep(Json),
    /// An earlier Boolean: the call's key (for the hang list), its op, kind and operands.
    Op(String, String, BooleanOp, Vec<Src>),
}

/// One Boolean step of a case.
struct Call {
    key: String,
    /// `boolean` or `union_all`.
    op: String,
    /// The Boolean's kind; `Union` for `union_all`.
    kind: BooleanOp,
    /// The operands' records and trust, or the constructor that made the first one that has none.
    operands: Result<Vec<Src>, String>,
    /// Why the call is bad replay data (`params.op` missing or unknown, or not two inputs to a
    /// `boolean`), as the pin's driver reads it: the call lands `input` on both sides.
    bad: Option<String>,
    /// The hand-derived volume and its tolerance, where the call makes the case's one result.
    truth: Option<(f64, Json)>,
    /// Meeting the truth only bounds the result ([`crate::wide_truths`]).
    bounds_only: bool,
    /// The case expects a refusal (or one or a solid).
    refusal_expected: bool,
}

/// What one side measured of a result.
#[derive(Clone, Debug, PartialEq)]
struct Shape {
    empty: bool,
    volume: Result<f64, String>,
    area: Result<f64, String>,
    /// scx's work units (none for the pin): the outcome table only, never the count.
    work: u64,
    /// The least proof scx's body owes, where it is Sampled (04 §1, 12-01); `None` for the pin.
    owed: Option<Owed>,
}

/// How one side lands.
#[derive(Clone, Debug, PartialEq)]
enum Land {
    Built(Shape),
    Unsupported(String),
    Refused(String),
    Failed(String),
    Input(String),
}

impl Land {
    fn category(&self) -> &'static str {
        match self {
            Self::Built(_) => "built",
            Self::Unsupported(_) => "unsupported",
            Self::Refused(_) => "refused",
            Self::Failed(_) => "failed",
            Self::Input(_) => "input",
        }
    }

    fn why(&self) -> String {
        match self {
            Self::Built(s) => {
                let one = |r: &Result<f64, String>| match r {
                    Ok(v) => format!("{v:.9}"),
                    Err(e) => format!("? {e}"),
                };
                if s.empty {
                    "empty".to_owned()
                } else {
                    format!("w={} V={} A={}", s.work, one(&s.volume), one(&s.area))
                }
            }
            Self::Unsupported(w) | Self::Refused(w) | Self::Failed(w) | Self::Input(w) => w.clone(),
        }
    }
}

/// `a` and `b` agree to [`SAME`], relative to the larger (equal when both are tiny).
pub(super) fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= SAME * a.abs().max(b.abs()).max(1e-12)
}

/// A relative difference as the power of ten above it: `1e-5` for anything from `1e-6` to
/// `1e-5`, up to `>1` (stable across last-bit changes), and `1e-6` for anything below.
pub(super) fn bucket(rel: f64) -> String {
    const STEPS: [(f64, &str); 6] = [
        (1e-6, "1e-6"),
        (1e-5, "1e-5"),
        (1e-4, "1e-4"),
        (1e-3, "1e-3"),
        (1e-2, "1e-2"),
        (1e-1, "1e-1"),
    ];
    if !rel.is_finite() || rel > 1.0 {
        return ">1".to_owned();
    }
    STEPS
        .iter()
        .find(|(t, _)| rel <= *t)
        .map_or("1e0", |(_, n)| n)
        .to_owned()
}

pub(super) fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / a.abs().max(b.abs()).max(1e-12)
}

/// The landing as a count line's outcome and detail, and its rank (higher is further on).
struct Line {
    text: String,
    rank: u8,
    /// Built and missing a closed form.
    missed: bool,
}

fn line(c: &Call, scx: &Land, pin: &Land) -> Line {
    let mk = |text: String, rank: u8, missed: bool| Line { text, rank, missed };
    match scx {
        Land::Built(s) => {
            let pin_same = match pin {
                Land::Built(p) => match (&s.volume, &s.area, &p.volume, &p.area) {
                    _ if s.empty || p.empty => Some(s.empty && p.empty),
                    (Ok(sv), Ok(sa), Ok(pv), Ok(pa)) => Some(same(*sv, *pv) && same(*sa, *pa)),
                    _ => None,
                },
                _ => None,
            };
            if c.refusal_expected && c.truth.is_none() {
                return mk("differs truth built-not-refused".into(), 2, true);
            }
            if let Some(o) = s.owed {
                // A Sampled build passes on its truth, or with none on the pin's mass.
                let met = c
                    .truth
                    .as_ref()
                    .map(|(want, tol)| s.volume.as_ref().is_ok_and(|v| within(*v, *want, tol)));
                let pin_ok = c.truth.is_none() && pin_same == Some(true);
                return if met == Some(true) || pin_ok {
                    mk(format!("built {}", sampled::words(o)), 4, false)
                } else {
                    mk(format!("differs sampled owed={o}"), 2, true)
                };
            }
            match (&c.truth, &s.volume) {
                (Some((want, tol)), Ok(v)) if within(*v, *want, tol) && c.bounds_only => {
                    if pin_same == Some(true) {
                        mk("built bounded+pin".into(), 6, false)
                    } else {
                        mk("built bounded".into(), 5, false)
                    }
                }
                (Some((want, tol)), Ok(v)) if within(*v, *want, tol) => {
                    if pin_same == Some(true) {
                        mk("built truth+pin".into(), 8, false)
                    } else {
                        mk("built truth".into(), 7, false)
                    }
                }
                (Some((want, _)), Ok(v)) => {
                    mk(format!("differs truth {}", bucket(rel(*v, *want))), 2, true)
                }
                (Some(_), Err(_)) => mk("differs truth unmeasured".into(), 2, true),
                (None, _) => match pin {
                    Land::Built(p) if pin_same == Some(true) => {
                        let _ = p;
                        mk("built pin".into(), 6, false)
                    }
                    Land::Built(p) if !s.empty && !p.empty => {
                        let (Ok(sv), Ok(pv)) = (&s.volume, &p.volume) else {
                            return mk("built unchecked".into(), 5, false);
                        };
                        let r = match (&s.area, &p.area) {
                            (Ok(sa), Ok(pa)) => rel(*sv, *pv).max(rel(*sa, *pa)),
                            _ => rel(*sv, *pv),
                        };
                        mk(format!("differs pin {}", bucket(r)), 2, false)
                    }
                    Land::Built(_) => mk("differs pin empty".into(), 2, false),
                    _ => mk("built unchecked".into(), 5, false),
                },
            }
        }
        Land::Refused(w) if c.refusal_expected => mk(format!("refused truth {w}"), 7, false),
        Land::Refused(w) => mk(format!("refused {w}"), 3, false),
        Land::Unsupported(w) => mk(format!("unsupported {w}"), 3, false),
        Land::Failed(w) => mk(format!("failed {w}"), 1, false),
        Land::Input(w) => mk(format!("input {w}"), 0, false),
    }
}

// ---------------------------------------------------------------------------------------
// The corpus

/// The case files under `dir`, descending into subfolders (the ladder's steps).
fn walk(dir: &Path, paths: &mut Vec<PathBuf>) {
    // An area with no Boolean call has no directory in the copy (`pin_cases`).
    if !dir.is_dir() {
        return;
    }
    for e in std::fs::read_dir(dir).unwrap() {
        let p = e.unwrap().path();
        let name = p.file_name().unwrap().to_string_lossy().into_owned();
        if p.is_dir() {
            walk(&p, paths);
        } else if name.ends_with(".json") && !name.ends_with(".bodies.json") {
            paths.push(p);
        }
    }
}

fn case_files() -> Vec<PathBuf> {
    let mut paths = Vec::new();
    for a in AREAS {
        walk(&corpus().join(a), &mut paths);
    }
    paths.sort();
    paths
}

pub(super) fn records(dir: &Path, case: &Json) -> serde_json::Map<String, Json> {
    let Some(name) = case["records"].as_str() else {
        return serde_json::Map::new();
    };
    let gz = std::fs::File::open(dir.join(name)).unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    serde_json::from_str(&text).unwrap()
}

/// The calls of the cases whose names hold `SCX_BOOLEANS_ONLY`, where it is set.
fn chosen(name: &str) -> bool {
    std::env::var("SCX_BOOLEANS_ONLY")
        .ok()
        .is_none_or(|f| name.contains(f.as_str()))
}

fn calls() -> Vec<Call> {
    calls_of(chosen)
}

/// The Boolean calls of the cases whose names pass `wanted`.
fn calls_of(wanted: impl Fn(&str) -> bool) -> Vec<Call> {
    calls_in(case_files(), wanted)
}

/// The pin's own Boolean tests' calls, captured as cases (`pin_tests/booleans`, parity table
/// source 2): run by [`pin_tests_booleans_progress`], never in the rig's corpus.
fn pt_calls() -> Vec<Call> {
    let mut paths = Vec::new();
    walk(&crate::pin_cases::pin_tests().join("booleans"), &mut paths);
    paths.sort();
    calls_in(paths, chosen)
}

/// The Boolean calls of the case files `paths` whose names pass `wanted`.
fn calls_in(paths: Vec<PathBuf>, wanted: impl Fn(&str) -> bool) -> Vec<Call> {
    let mut out = Vec::new();
    for p in paths {
        let case: Json = serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap();
        let name = case["case"].as_str().unwrap().to_owned();
        if !wanted(&name) {
            continue;
        }
        let area = case["area"].as_str().unwrap_or("").to_owned();
        let recs = records(p.parent().unwrap(), &case);
        // each body slot's record, and the op that made a slot that has none
        let mut source: BTreeMap<String, Src> = recs
            .iter()
            .map(|(k, r)| {
                let trusted = case["bodies"][k]["trusted"].as_bool().unwrap_or(true);
                (k.clone(), Src::Rec(r.clone(), trusted))
            })
            .collect();
        let mut made: BTreeMap<String, String> = BTreeMap::new();
        let steps = case["calls"].as_array().cloned().unwrap_or_default();
        let e = &case["expected"];
        let refusal_expected =
            matches!(e["outcome"].as_str(), Some("refused" | "solid_or_refused"));
        let results = case["result"].as_array().cloned().unwrap_or_default();
        let one_result = match results.as_slice() {
            [r] => r["made"].as_str().map(str::to_owned),
            _ => None,
        };
        // The refusal is the Boolean's only where nothing but bookkeeping follows it: a later
        // fillet or shell is what a case of another area expects refused.
        let last_boolean = (0..steps.len())
            .rev()
            .find(|&i| !matches!(steps[i]["op"].as_str(), Some("copy" | "tagged")))
            .filter(|&i| matches!(steps[i]["op"].as_str(), Some("boolean" | "union_all")));
        for (i, s) in steps.iter().enumerate() {
            let op = s["op"].as_str().unwrap_or("").to_owned();
            let ins: Vec<String> = s["inputs"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|x| x.as_str().map(str::to_owned))
                .collect();
            let outs: Vec<String> = s["outputs"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|x| x.as_str().map(str::to_owned))
                .collect();
            if op == "copy" || op == "tagged" {
                if let Some(r) = ins.first().and_then(|i| source.get(i)).cloned() {
                    for o in &outs {
                        source.insert(o.clone(), r.clone());
                    }
                } else if let Some(m) = ins.first().and_then(|i| made.get(i)).cloned() {
                    for o in &outs {
                        made.insert(o.clone(), m.clone());
                    }
                }
                continue;
            }
            if op != "boolean" && op != "union_all" {
                for o in &outs {
                    let src = match op.as_str() {
                        "extrude" => Some(Src::Extrude(s["params"].clone())),
                        "sweep" => Some(Src::Sweep(s["params"].clone())),
                        _ => None,
                    };
                    if let Some(src) = src {
                        source.insert(o.clone(), src);
                    } else {
                        made.insert(o.clone(), op.clone());
                    }
                }
                continue;
            }
            // The pin's driver (kernel_cases) takes a `boolean` only with its op named
            // (union, subtract or intersect) and exactly two inputs; anything else is bad replay
            // data, never a default op or the first two inputs (row PF1674).
            let bad = match (op.as_str(), s["params"]["op"].as_str()) {
                ("boolean", Some("union" | "subtract" | "intersect")) if ins.len() == 2 => None,
                ("boolean", Some("union" | "subtract" | "intersect")) => {
                    Some("two inputs".to_owned())
                }
                ("boolean", _) => Some("op".to_owned()),
                _ => None,
            };
            // a bad call's kind is never read: it lands `input` on both sides
            let kind = match (op.as_str(), s["params"]["op"].as_str()) {
                ("union_all", _) | (_, Some("union")) => BooleanOp::Union,
                (_, Some("subtract")) => BooleanOp::Subtract,
                _ => BooleanOp::Intersect,
            };
            let operands = ins
                .iter()
                .map(|i| match source.get(i) {
                    Some(src) => Ok(src.clone()),
                    None => Err(made.get(i).map_or_else(
                        || format!("operand {i} unknown"),
                        |m| format!("operand made by {m}"),
                    )),
                })
                .collect::<Result<Vec<_>, String>>();
            let key = format!("{area}/{name}#{i}");
            for o in &outs {
                match &operands {
                    Ok(ops) if bad.is_none() => {
                        let src = Src::Op(key.clone(), op.clone(), kind, ops.clone());
                        source.insert(o.clone(), src);
                    }
                    _ => {
                        made.insert(o.clone(), op.clone());
                    }
                }
            }
            let truth = match (one_result.as_deref(), e["volume_mm3"].as_f64()) {
                (Some(r), Some(v)) if outs.iter().any(|o| o == r) => {
                    Some((true_volume(&name, v), e["tolerance"].clone()))
                }
                _ => None,
            };
            let sliver = SLIVERS.iter().find(|c| refusal_expected && c.0 == name);
            let truth = truth.or_else(|| sliver.map(|c| (c.1, serde_json::json!({ "rel": c.2 }))));
            out.push(Call {
                key,
                op,
                kind,
                operands,
                bad,
                truth,
                bounds_only: crate::wide_truths::only_bounds(
                    &name,
                    &e["volume_mm3"],
                    &e["tolerance"],
                ),
                refusal_expected: refusal_expected && last_boolean == Some(i),
            });
        }
    }
    out
}

// ---------------------------------------------------------------------------------------
// scx

/// The pin-test records scx opens under [`Trust::Heal`](scx_import_sc::Trust::Heal), each its
/// bodies file (under `pin_tests/booleans/bodies`) and slot (PF2240): imported parts whose
/// stated tolerances their geometry breaks, which the pin opens trusted without measuring.
/// `a_join_past_an_imported_edge_that_lies_off_its_face_keeps_the_tool`: the #17595 cube whose
/// spline edge e1 lies 3.3e-3 off spline face 0, past its tolerance of 2.8e-3 plus the
/// face's 4.06e-4 (the pin's Edge test 13); the heal restates the edge's accuracy from its
/// certified gap. Every other record opens exactly, as `scx_rig` opens a traced record.
const HEALED: [(&str, &str); 2] = [
    ("71005b3bdf57b410.bodies.json.gz", "b1"),
    ("4c850cf83a983a80.bodies.json.gz", "b0"),
];

/// [`HEALED`]'s records, read once.
static HEALED_RECORDS: std::sync::LazyLock<Vec<Json>> = std::sync::LazyLock::new(|| {
    let dir = crate::pin_cases::pin_tests().join("booleans");
    HEALED
        .iter()
        .map(|(file, slot)| {
            let case = serde_json::json!({ "records": format!("bodies/{file}") });
            records(&dir, &case)[*slot].clone()
        })
        .collect()
});

/// The record opened as `scx_rig` opens a traced record (under the drivers' proofs), or under the heal where [`HEALED`]
/// lists it.
fn open(record: &Json, doc: &Document) -> Result<Brep, String> {
    let t = tree(record)?;
    if HEALED_RECORDS.iter().any(|h| h == record) {
        let r = scx_import_sc::record::Brep::from_value(&t).map_err(|e| format!("record: {e}"))?;
        return scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut PlainCx::new().cx(doc))
            .map(|o| o.body)
            .map_err(|e| format!("open: {e}"));
    }
    crate::proofs::open_record(&t, doc).map(|o| o.body)
}

pub(super) fn scx_volume(b: &Brep) -> Result<f64, String> {
    let acc = scx_mass::RelAccuracy::new(ACCURACY).map_err(|e| e.to_string())?;
    match scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    ) {
        Ok(e) => Ok(e.value),
        Err(_) => {
            let enc = scx_mass::enclose_net_volume(b, 1e-3, &mut Budget::unlimited(), &Stop::new())
                .map_err(|e| e.to_string())?;
            Ok(0.5 * (enc.lo + enc.hi))
        }
    }
}

pub(super) fn scx_area(b: &Brep) -> Result<f64, String> {
    let acc = scx_mass::RelAccuracy::new(ACCURACY).map_err(|e| e.to_string())?;
    scx_mass::area(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|e| e.value)
    .map_err(|e| e.to_string())
}

/// How `scx_rig` landed a call, as this table lands it.
fn landed(l: scx_rig::Land) -> Land {
    match l {
        scx_rig::Land::Refused(w) => Land::Refused(w),
        scx_rig::Land::Unsupported(w) => Land::Unsupported(w),
        scx_rig::Land::Failed(w) => Land::Failed(w),
        scx_rig::Land::Input(w) => Land::Input(w),
    }
}

/// The traced call `op` with `params` on `bodies` (built by scx), through `scx_rig`.
fn rig(
    op: &str,
    params: &Json,
    bodies: &[Brep],
    cx: &mut Cx<'_>,
) -> Result<scx_rig::ops::Ran, Land> {
    let ins: Vec<scx_rig::Operand<'_>> = bodies.iter().map(scx_rig::Operand::built).collect();
    let params = tree(params).map_err(Land::Input)?;
    scx_rig::ops::run(op, &params, &ins, cx).map_err(landed)
}

/// A Boolean's traced params.
fn kind_params(kind: BooleanOp) -> Json {
    let op = match kind {
        BooleanOp::Union => "union",
        BooleanOp::Subtract => "subtract",
        BooleanOp::Intersect => "intersect",
    };
    serde_json::json!({ "op": op })
}

/// One operand as a body. A step that did not build leaves `Err(why)` for the call to name.
fn scx_build(src: &Src, doc: &Document) -> Result<Brep, Land> {
    let earlier = |l: Land| match l {
        Land::Input(w) => Land::Input(w),
        Land::Unsupported(w) if w.starts_with("earlier ") => Land::Unsupported(w),
        l => Land::Unsupported(format!("earlier {} {}", l.category(), l.why())),
    };
    let settings = crate::proofs::settings(BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
    match src {
        Src::Rec(r, _) => open(r, doc).map_err(Land::Input),
        Src::Extrude(p) => rig("extrude", p, &[], &mut cx).map(|r| r.body),
        Src::Sweep(p) => rig("sweep", p, &[], &mut cx).map(|r| r.body),
        Src::Op(key, op, kind, ins) => {
            if let Some((_, why)) = HANGS.iter().find(|(k, _)| k == key) {
                return Err(Land::Unsupported(format!("earlier failed {why}")));
            }
            let bodies = ins
                .iter()
                .map(|i| scx_build(i, doc))
                .collect::<Result<Vec<_>, _>>()?;
            rig(op, &kind_params(*kind), &bodies, &mut cx)
                .map(|r| r.body)
                .map_err(earlier)
        }
    }
}

fn scx_run(c: &Call) -> Land {
    if let Some(w) = &c.bad {
        return Land::Input(w.clone());
    }
    let srcs = match &c.operands {
        Ok(r) => r,
        Err(w) => return Land::Unsupported(w.clone()),
    };
    let doc = Document::default();
    let mut bodies = Vec::new();
    for src in srcs {
        match scx_build(src, &doc) {
            Ok(b) => bodies.push(b),
            Err(l) => return l,
        }
    }
    let settings = crate::proofs::settings(BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match rig(&c.op, &kind_params(c.kind), &bodies, &mut cx) {
        Ok(d) => {
            // not under the cost tooling's op-only mode (`coord/pin-cost.sh`): the pin's
            // recorder runs the operation, its volume and area, without the harness's look
            if crate::proofs::op_only().is_none() {
                boundaries::look(&d.body);
            }
            let empty = d.body.faces().next().is_none();
            Land::Built(Shape {
                empty,
                volume: if empty { Ok(0.0) } else { scx_volume(&d.body) },
                area: if empty { Ok(0.0) } else { scx_area(&d.body) },
                work: d.work,
                owed: sampled::owed(&d.body),
            })
        }
        Err(l) => l,
    }
}

/// Row PF5119: pin_tests calls that built under Defer and were refused under
/// `Proofs::Sample` (SolidCraft's default call), each with the pin's volume. CI runs the
/// progress tests under Prove and Defer only, so these are run under Sample here.
const SAMPLE_BUILDS: &[(&str, f64, &str)] = &[
    // B: a pcurve span seen within the aim but twice that past it is proved, not raised
    // (fit_pcurve's sampled arm); the #17595 imported corner joined
    ("pt-2eec13b2d4d623ab", 799.132_093_158_151_3, "B"),
    ("pt-b41d25ac9a4930bc", 799.132_093_159_993_2, "B"),
    // A: a notch's wall 8.9e-6 beside a torus's seam meridian (pin #19261, d = 1e-6, both
    // sides): the branch along the seam keeps the march's spans (`runs_along_seam`); the
    // closed form is 12.7896771169
    ("pt-5edef9bf415905eb", 12.789_677_116_915_492, "A"),
    ("pt-e761295312c5a9d7", 12.789_677_116_915_492, "A"),
    // C: a decision marked on the imported edge off its face (#17595) left its record stated,
    // so the check does not read it as the construction's raise (`LooseEdge`)
    ("pt-cf76b5d74d9e0086", 6.569_300_844_484_124, "C"),
];

/// [`SAMPLE_BUILDS`]' calls under `Proofs::Sample`: each builds one body, clean or warned
/// by SolidCraft's check, its volume the pin's within `1e-8` of it.
#[test]
fn pin_tests_refused_under_sample_build() {
    let mut paths = Vec::new();
    walk(&crate::pin_cases::pin_tests().join("booleans"), &mut paths);
    paths.sort();
    let cs = calls_in(paths, |n| SAMPLE_BUILDS.iter().any(|(k, ..)| *k == n));
    assert_eq!(cs.len(), SAMPLE_BUILDS.len(), "a named case is missing");
    let fails: Vec<String> = std::thread::scope(|s| {
        std::thread::Builder::new()
            .stack_size(256 << 20)
            .spawn_scoped(s, || {
                crate::proofs::under(Proofs::Sample, || {
                    cs.iter().filter_map(sample_fails).collect()
                })
            })
            .unwrap()
            .join()
            .unwrap()
    });
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

/// Why `c` fails [`pin_tests_refused_under_sample_build`], or `None`.
fn sample_fails(c: &Call) -> Option<String> {
    let (_, want, cause) = SAMPLE_BUILDS.iter().find(|(k, ..)| c.key.contains(k))?;
    let Ok(srcs) = &c.operands else {
        return Some(format!("{}: no operands", c.key));
    };
    let doc = Document::default();
    let bodies = match srcs
        .iter()
        .map(|s| scx_build(s, &doc))
        .collect::<Result<Vec<_>, _>>()
    {
        Ok(b) => b,
        Err(l) => return Some(format!("{} ({cause}): operand {}", c.key, l.why())),
    };
    let settings = crate::proofs::settings(BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = match rig(&c.op, &kind_params(c.kind), &bodies, &mut cx) {
        Ok(d) => d.body,
        Err(l) => return Some(format!("{} ({cause}): {} {}", c.key, l.category(), l.why())),
    };
    if let scx_rig::check::Verdict::Fails(kinds) = super::checks::checked(&body, &doc) {
        return Some(format!("{} ({cause}): fails the check {kinds:?}", c.key));
    }
    match scx_volume(&body) {
        Ok(v) if rel(v, *want) <= 1e-8 => None,
        v => Some(format!(
            "{} ({cause}): volume {v:?}, the pin's {want}",
            c.key
        )),
    }
}

// ---------------------------------------------------------------------------------------
// The pin (87 QK5, 80 QK10): the pin's landings are recorded in `booleans_pin.txt` by the
// recorder package (`scx-pin-record`), which builds this file with `cfg(scx_pin_recorder)`;
// the test reads them back and never calls the pin.

// pin driver: begin

#[cfg(scx_pin_recorder)]
fn pin_run(c: &Call) -> Land {
    if let Some(w) = &c.bad {
        return Land::Input(w.clone());
    }
    let recs = match &c.operands {
        Ok(r) => r,
        Err(w) => return Land::Unsupported(w.clone()),
    };
    let mut bodies = Vec::new();
    for src in recs {
        let Src::Rec(r, trusted) = src else {
            return Land::Unsupported("operand is a built step".into());
        };
        let record: solidcore_record::brep::Brep = match serde_json::from_value(r.clone()) {
            Ok(r) => r,
            Err(e) => return Land::Input(format!("record: {e}")),
        };
        match ops::Body::from_record(&record, *trusted) {
            Ok((b, _)) => bodies.push(b),
            Err(e) => return Land::Input(format!("from_record: {e}")),
        }
    }
    let op = match c.kind {
        BooleanOp::Union => ops::BooleanOp::Union,
        BooleanOp::Subtract => ops::BooleanOp::Subtract,
        BooleanOp::Intersect => ops::BooleanOp::Intersect,
    };
    let r: Result<Option<ops::Body>, String> = match c.op.as_str() {
        "boolean" => {
            let mut it = bodies.into_iter();
            match (it.next(), it.next()) {
                (Some(a), Some(b)) => {
                    // the application's wrapper: the answer a SolidCraft user gets
                    application::boolean(&a, &b, op).map_err(|e| match e {
                        application::Refusal::Pin(e) => e.to_string(),
                        application::Refusal::Refuted => "refuted at a dip".to_owned(),
                        application::Refusal::LostMaterial => "union lost material".to_owned(),
                    })
                }
                _ => return Land::Input("operand count".into()),
            }
        }
        _ => ops::boolean::union_all(bodies)
            .map(Some)
            .map_err(|e| e.to_string()),
    };
    match r {
        Ok(Some(b)) => Land::Built(Shape {
            empty: false,
            volume: b.volume(ACCURACY).map_err(|e| e.to_string()),
            area: b.area(ACCURACY).map_err(|e| e.to_string()),
            work: 0,
            owed: None,
        }),
        Ok(None) => Land::Built(Shape {
            empty: true,
            volume: Ok(0.0),
            area: Ok(0.0),
            work: 0,
            owed: None,
        }),
        Err(t) => {
            if t.contains("nsupported") || t.contains("not ported") {
                Land::Unsupported(t)
            } else {
                Land::Refused(t)
            }
        }
    }
}

/// The record of the pin's landings, and the sources of its driver.
const PIN_RECORD: &str = "booleans_pin.txt";
const PIN_DRIVERS: [&str; 2] = ["t_booleans.rs", "../../../scx-lab-pin/src/booleans.rs"];

/// What the pin is given for a call: its op, kind and operands (records and trust, in full).
fn pin_inputs(c: &Call) -> u64 {
    fn src(s: &Src, out: &mut String) {
        match s {
            Src::Rec(j, t) => {
                let _ = write!(out, "rec {t} {j};");
            }
            Src::Extrude(j) => {
                let _ = write!(out, "extrude {j};");
            }
            Src::Sweep(j) => {
                let _ = write!(out, "sweep {j};");
            }
            Src::Op(k, op, kind, v) => {
                let _ = write!(out, "op {k} {op} {kind:?} [");
                for x in v {
                    src(x, out);
                }
                out.push_str("];");
            }
        }
    }
    let mut out = format!("{} {} {:?} ", c.key, c.op, c.kind);
    match &c.operands {
        Ok(v) => v.iter().for_each(|x| src(x, &mut out)),
        Err(w) => out.push_str(w),
    }
    if let Some(w) = &c.bad {
        let _ = write!(out, "bad {w};");
    }
    pin_cache::hash(&out)
}

#[cfg(scx_pin_recorder)]
fn enc_res(e: &mut Enc, r: &Result<f64, String>) {
    match r {
        Ok(v) => {
            e.w("ok");
            e.f(*v);
        }
        Err(w) => {
            e.w("err");
            e.s(w);
        }
    }
}

fn dec_res(d: &mut Dec<'_>) -> Result<Result<f64, String>, String> {
    Ok(match d.w()?.as_str() {
        "ok" => Ok(d.f()?),
        "err" => Err(d.s()?),
        w => return Err(format!("`{w}` is not a result")),
    })
}

#[cfg(scx_pin_recorder)]
/// The pin's landing as tokens (its work is always 0 and it owes nothing).
fn enc_land(l: &Land) -> String {
    let mut e = Enc::default();
    match l {
        Land::Built(s) => {
            e.w("built");
            e.u(u64::from(s.empty));
            enc_res(&mut e, &s.volume);
            enc_res(&mut e, &s.area);
        }
        Land::Unsupported(w) => {
            e.w("unsupported");
            e.s(w);
        }
        Land::Refused(w) => {
            e.w("refused");
            e.s(w);
        }
        Land::Failed(w) => {
            e.w("failed");
            e.s(w);
        }
        Land::Input(w) => {
            e.w("input");
            e.s(w);
        }
    }
    e.0
}

fn dec_land(d: &mut Dec<'_>) -> Result<Land, String> {
    Ok(match d.w()?.as_str() {
        "built" => Land::Built(Shape {
            empty: d.u()? != 0,
            volume: dec_res(d)?,
            area: dec_res(d)?,
            work: 0,
            owed: None,
        }),
        "unsupported" => Land::Unsupported(d.s()?),
        "refused" => Land::Refused(d.s()?),
        "failed" => Land::Failed(d.s()?),
        "input" => Land::Input(d.s()?),
        w => return Err(format!("`{w}` is not a landing")),
    })
}

/// Records the pin's landing on every call (the recorder's `booleans`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let cs = calls();
    let pins = Pins::open("booleans", PIN_RECORD, &PIN_DRIVERS);
    pin_cache::par(
        &cs,
        || {
            ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
                .unwrap();
        },
        |c| pins.record(&c.key, pin_inputs(c), || guarded(|| pin_run(c)), enc_land),
    );
    pins.finish();
}
// pin driver: end

/// The record of the pin's landings on the pin tests' captured calls ([`pt_calls`]).
const PT_PIN_RECORD: &str = "booleans_pin_tests_pin.txt";
const PT_COUNTS: Counts = counts!("booleans_pin_tests");

/// Records the pin's landing on every captured pin-test call (the recorder's
/// `booleans_pin_tests`), with the corpus's driver ([`record`]'s).
#[cfg(scx_pin_recorder)]
pub fn record_pin_tests() {
    let cs = pt_calls();
    if cs.is_empty() {
        return;
    }
    let pins = Pins::open("booleans_pin_tests", PT_PIN_RECORD, &PIN_DRIVERS);
    pin_cache::par(
        &cs,
        || {
            ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
                .unwrap();
        },
        |c| pins.record(&c.key, pin_inputs(c), || guarded(|| pin_run(c)), enc_land),
    );
    pins.finish();
}

/// The cause a pin-test count line carries, for the parity triage: scx's reason for a call it
/// does not build (one line); for a build, `owed=<kind>` where it is Sampled and
/// `differs=<bucket>` where both sides built and the volumes part by more than [`SAME`].
fn pt_cause(scx: &Land, pin: &Land) -> String {
    let Land::Built(s) = scx else {
        return scx.why().replace('\n', " ");
    };
    let mut out = s
        .owed
        .map_or_else(|| "-".to_owned(), |o| format!("owed={o}"));
    if let (Land::Built(p), Ok(a)) = (pin, &s.volume)
        && let Ok(pv) = &p.volume
        && !same(*a, *pv)
    {
        let _ = write!(out, " differs={}", bucket(rel(*a, *pv)));
    }
    out
}

/// A category's rank for [`pin_tests_booleans_progress`]'s gate.
fn pt_rank(cat: &str) -> u8 {
    match cat {
        "built" => 3,
        "refused" | "unsupported" => 2,
        "failed" => 1,
        _ => 0,
    }
}

/// A pin-test call's count line after its key: scx's category, the pin's, the cause.
fn pt_line(r: &Row) -> String {
    format!(
        "{} pin={} {}",
        r.scx.category(),
        r.pin.category(),
        pt_cause(&r.scx, &r.pin)
    )
}

/// The pin's own Boolean tests' calls (parity table source 2), scx beside the pin's recorded
/// landing. A count line is `key scx-category pin=<pin's category>`: the table parity work
/// reads, not a judgement (the cases carry no truth). It fails only when a call lands in a
/// worse category than `booleans_pin_tests_count.txt` records, or in the same rank with
/// another cause (TG81); `SCX_BLESS_BOOLEANS=1` rewrites the file.
#[test]
fn pin_tests_booleans_progress() {
    let cs = pt_calls();
    if cs.is_empty() {
        return;
    }
    let rows = run_all_in(&cs, "booleans_pin_tests", PT_PIN_RECORD);
    let mut count = String::new();
    for r in &rows {
        let _ = writeln!(count, "{} {}", r.key, pt_line(r));
    }
    eprintln!("booleans pin tests: {} calls", rows.len());
    let checks = super::checks::settle("booleans_pin_tests");
    if std::env::var_os(BLESS).is_some() {
        let mut table = String::new();
        for r in &rows {
            let (scx, pin) = (r.scx.why(), r.pin.why());
            let _ = writeln!(table, "{}\tscx {scx}\tpin {pin}", r.key);
        }
        PT_COUNTS.bless(&count, &table);
        return;
    }
    let (at, expected) = (PT_COUNTS.at(), PT_COUNTS.expected());
    let blessed: BTreeMap<&str, (&str, &str)> = expected
        .lines()
        .filter_map(|l| {
            let (key, rest) = l.split_once(' ')?;
            Some((key, (rest.split(' ').next()?, rest)))
        })
        .collect();
    let mut fails = PT_COUNTS.moved_gaps(&count);
    for r in &rows {
        let Some(was) = blessed.get(r.key.as_str()) else {
            continue;
        };
        if pt_rank(r.scx.category()) < pt_rank(was.0) {
            fails.push(format!(
                "{}: lands worse than {at:?} records: {}",
                r.key,
                r.scx.why()
            ));
        }
        let now = pt_line(r);
        if super::bless::moved_at_equal_rank(was.1, &now, pt_rank(was.0), pt_rank(r.scx.category()))
        {
            fails.push(format!(
                "{}: lands `{now}` where {at:?} records another at the same rank: \
                 judge the change, then bless",
                r.key
            ));
        }
    }
    let fails: Vec<String> = fails.into_iter().chain(checks).collect();
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

// ---------------------------------------------------------------------------------------
// The run

struct Row {
    key: String,
    scx: Land,
    pin: Land,
    line: Line,
    /// The pin's volume against the closed form: ` truth`, ` MISSED`, or nothing (the table only).
    pin_truth: &'static str,
}

fn guarded(f: impl FnOnce() -> Land) -> Land {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(l) => l,
        Err(p) => Land::Failed(format!(
            "panicked: {}",
            p.downcast_ref::<String>()
                .cloned()
                .or_else(|| p.downcast_ref::<&str>().map(|s| (*s).to_owned()))
                .unwrap_or_default()
        )),
    }
}

fn run_all(cs: &[Call]) -> Vec<Row> {
    run_all_in(cs, "booleans", PIN_RECORD)
}

/// [`run_all`] with the pin's answers from the record `file` of recorder `name`.
fn run_all_in(cs: &[Call], name: &'static str, file: &str) -> Vec<Row> {
    let pins = Pins::open(name, file, &PIN_DRIVERS);
    let next = AtomicUsize::new(0);
    let rows: Mutex<Vec<Option<Row>>> = Mutex::new((0..cs.len()).map(|_| None).collect());
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get());
    std::thread::scope(|s| {
        for _ in 0..workers {
            std::thread::Builder::new()
                .stack_size(256 << 20)
                .spawn_scoped(s, || {
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some(c) = cs.get(i) else { break };
                        boundaries::enter(name, &c.key);
                        let scx = match HANGS.iter().find(|(k, _)| *k == c.key) {
                            Some((_, why)) => Land::Failed((*why).to_owned()),
                            None => guarded(|| scx_run(c)),
                        };
                        let pin = pins.answer(&c.key, pin_inputs(c), dec_land);
                        let line = line(c, &scx, &pin);
                        let pin_truth = match (&c.truth, &pin) {
                            (Some((want, tol)), Land::Built(Shape { volume: Ok(v), .. })) => {
                                if within(*v, *want, tol) {
                                    " truth"
                                } else {
                                    " MISSED"
                                }
                            }
                            _ => "",
                        };
                        rows.lock().unwrap()[i] = Some(Row {
                            pin_truth,
                            key: c.key.clone(),
                            scx,
                            pin,
                            line,
                        });
                    }
                })
                .unwrap();
        }
    });
    rows.into_inner()
        .unwrap()
        .into_iter()
        .map(Option::unwrap)
        .collect()
}

/// The first two words of a line (`built truth+pin`, `differs truth`, `refused`), for the
/// totals.
fn outcome(text: &str) -> String {
    text.split(' ').take(2).collect::<Vec<_>>().join(" ")
}

#[test]
fn booleans_corpus_progress() {
    let cs = calls();
    let rows = run_all(&cs);
    let mut table = String::new();
    let mut count = String::new();
    let mut by: BTreeMap<String, usize> = BTreeMap::new();
    let mut fails = Vec::new();
    for r in &rows {
        let _ = writeln!(
            table,
            "{}\t{}\tscx {} {}\tpin {} {}{}",
            r.key,
            r.line.text,
            r.scx.category(),
            r.scx.why(),
            r.pin.category(),
            r.pin.why(),
            r.pin_truth
        );
        let _ = writeln!(count, "{} {} pin={}", r.key, r.line.text, r.pin.category());
        *by.entry(outcome(&r.line.text)).or_default() += 1;
        let known = KNOWN.iter().any(|(k, _)| *k == r.key);
        if r.line.missed && !known {
            fails.push(format!(
                "{}: built, misses its closed form: {}",
                r.key,
                r.scx.why()
            ));
        }
        if known && !r.line.missed {
            fails.push(format!(
                "{}: listed in KNOWN but lands `{}`: take it off the list",
                r.key, r.line.text
            ));
        }
    }
    let out = Path::new(env!("CARGO_TARGET_TMPDIR")).join("booleans_outcomes.txt");
    std::fs::write(&out, &table).unwrap();
    eprintln!("booleans: {} calls; scx {by:?}", rows.len());
    fails.extend(boundaries::settle("booleans"));
    if std::env::var_os(BLESS).is_some() {
        COUNTS.bless(&count, &table);
        assert!(fails.is_empty(), "{}", fails.join("\n"));
        return;
    }
    fails.extend(COUNTS.moved_gaps(&count));
    let (at, expected) = (COUNTS.at(), COUNTS.expected());
    let blessed: BTreeMap<&str, &str> =
        expected.lines().filter_map(|l| l.split_once(' ')).collect();
    for r in &rows {
        let Some(was) = blessed.get(r.key.as_str()) else {
            fails.push(format!("{}: not in {at:?}: bless the file", r.key));
            continue;
        };
        let now = format!("{} pin={}", r.line.text, r.pin.category());
        let moved = super::bless::moved_at_equal_rank(was, &now, rank_of(was), r.line.rank);
        let was = rank_of(was);
        if r.line.rank < was {
            fails.push(format!(
                "{}: lands worse than {at:?} records: {}",
                r.key, r.line.text
            ));
        }
        if moved {
            fails.push(format!(
                "{}: lands `{now}` where {at:?} records another at the same rank: \
                 judge the change, then bless",
                r.key
            ));
        }
    }
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

/// The rank a recorded line holds ([`line`]'s ranks, read back from its words).
fn rank_of(text: &str) -> u8 {
    let mut w = text.split(' ');
    match (w.next(), w.next()) {
        (Some("built"), Some("truth+pin")) => 8,
        (Some("built"), Some("truth")) | (Some("refused"), Some("truth")) => 7,
        (Some("built"), Some("pin")) => 6,
        (Some("built"), Some("sampled")) => 4,
        (Some("built"), _) => 5,
        (Some("refused" | "unsupported"), _) => 3,
        (Some("differs"), _) => 2,
        (Some("failed"), _) => 1,
        _ => 0,
    }
}

/// A flange flush on the end of a bent, tapered loft (research 88 `N1a`): a flange plane
/// touches the side of a flat loft wall beside it. The pin's volume, area and counts, two flat
/// loft walls being one face with the flange planes beside them (PF687), in both orders.
#[test]
fn a_flange_flush_on_a_loft_end_is_one_face_with_its_walls() {
    let case = "1391-flange-flush-on-the-end-of-a-bent-tapered-loft-20deg";
    let key = format!("sweeps/{case}#6");
    for swapped in [false, true] {
        let c = calls_of(|n| n == case)
            .into_iter()
            .find(|c| c.key == key)
            .unwrap();
        let mut operands = c.operands.unwrap();
        assert_eq!(operands.len(), 2);
        if swapped {
            operands.reverse();
        }
        let src = Src::Op(c.key, c.op, c.kind, operands);
        let Ok(b) = scx_build(&src, &Document::default()) else {
            panic!("{key}: refused, swapped {swapped}");
        };
        let (v, a) = (scx_volume(&b).unwrap(), scx_area(&b).unwrap());
        let same = |got: f64, want: f64| (got - want).abs() <= SAME * want;
        assert!(same(v, 203_903.448_103_765), "volume {v}");
        assert!(same(a, 70_547.933_870_633), "area {a}");
        let counts = [b.faces().count(), b.edges().count(), b.vertices().count()];
        assert_eq!(counts, [10, 24, 16], "swapped {swapped}");
    }
}

/// A pin record whose body is wrong (docs/12 `rod-sunk-just-under-the-zone-two-lumps`), held so that
/// nobody cures the net form towards it (row PF9175): a rod of radius 9, 30 long, lying on a box
/// 40 x 40 x 10, sunk `d = 9.999999999621423e-6` into its top, united. That is under the resolution by
/// 3.786e-16, less than the depth rule allows for rounding, so it is a crossing (PF6232), not a touch, as
/// 5e-6 would be: one solid, less the lens the two share. With `h = sqrt(d (2 r - d))` and `phi = 2 asin(h / r)` (50 digits), the segment is
/// `r^2 phi / 2 - (r - d) h = 1.788854e-7`, the volume `16000 + pi r^2 30` less 30 of them, and the
/// area both solids' less the top's strip `2 h 30`, the rod's `r phi 30` and a segment at each end.
/// The pin's body is two solids that cross, the lens counted twice: 1.61 too much area. scx's analytic form
/// gives the same two until PF6252; the net form is asked here.
#[test]
fn a_rod_sunk_just_under_the_zone_is_one_solid_on_nets() {
    const PIN: [f64; 2] = [23_634.070_148_223_196, 7_005.398_042_820_036];
    const TRUE: [f64; 2] = [23_634.070_142_856_635, 7_003.788_073_667_566];
    let mut paths = Vec::new();
    walk(&crate::pin_cases::pin_tests().join("booleans"), &mut paths);
    let cs = calls_in(paths, |n| n == "pt-3b8bf0258c7598a8");
    let [c] = &cs[..] else {
        panic!("the case is missing");
    };
    let doc = Document::default();
    let srcs = c.operands.as_ref().unwrap();
    let bodies: Vec<Brep> = srcs
        .iter()
        .map(|s| scx_build(s, &doc).unwrap_or_else(|l| panic!("{}", l.why())))
        .collect();
    let (nets, rewritten, _) = crate::form_twin::twins(&bodies).unwrap();
    assert!(rewritten > 0);
    let settings = crate::proofs::settings(BUDGET);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = match rig(&c.op, &kind_params(c.kind), &nets, &mut cx) {
        Ok(d) => d.body,
        Err(l) => panic!("{} {}", l.category(), l.why()),
    };
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1);
    crate::form_twin::full(&body, &stop).unwrap();
    let got = [scx_volume(&body).unwrap(), scx_area(&body).unwrap()];
    eprintln!("sunk rod on nets: volume {:?}, area {:?}", got[0], got[1]);
    // a tenth of the lens; the area, the two end segments, which are thinner than the resolution
    for (k, room) in [(0, 5.4e-7), (1, 4e-7)] {
        assert!((got[k] - TRUE[k]).abs() <= room, "{got:?}, true {TRUE:?}");
        assert!(
            (got[k] - PIN[k]).abs() > room,
            "{got:?} is the pin's {PIN:?}"
        );
    }
}

/// Unions of the corpus with a touch between two faces that the union makes one face (`PF7500`):
/// nothing touches there in the result. Read as a touch of the merged face, it put lone points into
/// that face, and the build broke off or refused. Each builds, by the pin's volume and past the
/// check, under both proof modes.
#[test]
fn unions_that_make_one_face_of_two_touching_ones_build() {
    let names = [
        "18828-slanted-foot-flush-with-joined-rounded-plate",
        "4092-loft-ribs-rounded-pad-union-panics",
        "012-loft-ribs-joined-to-a-rounded-pad",
        "pt-2acc3b65b8a9a9fc",
    ];
    let wanted = |n: &str| names.contains(&n);
    let (mut pt, mut corpus) = (Vec::new(), calls_of(wanted));
    walk(&crate::pin_cases::pin_tests().join("booleans"), &mut pt);
    let pt = calls_in(pt, wanted);
    corpus.retain(|c| c.key.ends_with("#6"));
    assert_eq!((corpus.len(), pt.len()), (3, 1), "a named case is missing");
    let pins = [
        ("booleans", PIN_RECORD, &corpus),
        ("booleans_pin_tests", PT_PIN_RECORD, &pt),
    ];
    let look = |proofs: Proofs| -> Vec<String> {
        let mut fails = Vec::new();
        for (name, file, calls) in pins {
            let pins = Pins::open(name, file, &PIN_DRIVERS);
            for c in calls {
                let Land::Built(Shape {
                    volume: Ok(want), ..
                }) = pins.answer(&c.key, pin_inputs(c), dec_land)
                else {
                    panic!("{}: no pin volume", c.key);
                };
                let src = Src::Op(
                    c.key.clone(),
                    c.op.clone(),
                    c.kind,
                    c.operands.clone().unwrap(),
                );
                let body = match scx_build(&src, &Document::default()) {
                    Ok(b) => b,
                    Err(l) => {
                        fails.push(format!(
                            "{} {proofs:?}: {} {}",
                            c.key,
                            l.category(),
                            l.why()
                        ));
                        continue;
                    }
                };
                let got = scx_volume(&body);
                if !got.as_ref().is_ok_and(|v| rel(*v, want) <= SAME) {
                    fails.push(format!(
                        "{} {proofs:?}: volume {got:?}, the pin's {want}",
                        c.key
                    ));
                }
                if let scx_rig::check::Verdict::Fails(kinds) =
                    super::checks::checked(&body, &Document::default())
                {
                    fails.push(format!("{} {proofs:?}: fails the check {kinds:?}", c.key));
                }
            }
        }
        fails
    };
    let fails: Vec<String> = std::thread::scope(|s| {
        std::thread::Builder::new()
            .stack_size(256 << 20)
            .spawn_scoped(s, || {
                let modes = [Proofs::Prove, Proofs::Sample];
                modes
                    .into_iter()
                    .flat_map(|p| crate::proofs::under(p, || look(p)))
                    .collect()
            })
            .unwrap()
            .join()
            .unwrap()
    });
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

/// A box cut by a swept G2 corner-removal tool along a projected edge chain (PF1516): the
/// tool face meets the wall plane x = 0 and the rear plane y = 20 only at the vertices where
/// its rim leaves them, a small corner patch of it touching each plane within the
/// coincidence there (a shared piece of no width). `scx_check` reads such a piece as a
/// touch, not one surface, so the pairs are clean: they gave a false `FacesCross` (the wall's
/// own edge scored 0.32 inside the tool face) and an undecided `Precision`. The volume is
/// inside the case's analytic bracket (7771.776 to 7778.990, widened by 1e-4).
#[test]
fn a_g2_swept_tool_touching_the_walls_at_its_rim_ends_crosses_neither() {
    let case = "3604-cut-with-g2-swept-tool-along-projected-edge";
    let key = format!("booleans/{case}#6");
    let c = calls_of(|n| n == case)
        .into_iter()
        .find(|c| c.key == key)
        .unwrap();
    let src = Src::Op(c.key, c.op, c.kind, c.operands.unwrap());
    let Ok(b) = scx_build(&src, &Document::default()) else {
        panic!("{key}: refused");
    };
    let v = scx_volume(&b).unwrap();
    assert!(
        (7771.776 * (1.0 - 1e-4)..=7778.990 * (1.0 + 1e-4)).contains(&v),
        "volume {v}"
    );
    // A face by its loop's vertices.
    let face_at = |plane: bool, at: &[[f64; 3]]| {
        b.faces()
            .find(|f| {
                matches!(f.surface(), scx_surface::Surface::Plane(_)) == plane
                    && at.iter().all(|q| {
                        f.loops().flat_map(|l| l.uses()).any(|u| {
                            let p = u.start().point();
                            (p - scx_num::vector3d::Point3::new(q[0], q[1], q[2])).length() < 1e-9
                        })
                    })
            })
            .map(|f| f.id())
            .unwrap()
    };
    let tool = face_at(
        false,
        &[[0.0, 15.0, 0.8], [0.8, 15.0, 0.0], [5.0, 20.0, 0.8]],
    );
    let wall = face_at(true, &[[0.0, 15.0, 0.8], [0.0, 5.0, 0.0]]);
    let rear = face_at(true, &[[5.0, 20.0, 0.8], [35.0, 20.0, 10.0]]);
    let mut budget = Budget::new(1 << 24);
    let (list, undecided) =
        scx_check::faces_cross_pairs(&b, &[(wall, tool), (rear, tool)], &mut budget, &Stop::new())
            .unwrap();
    assert!(list.is_empty(), "{list:?}");
    assert!(undecided.is_empty(), "{undecided:?}");
}

/// The traced operands of pin #22878 (`issue_17118`): a grooved target with rounds and ten
/// wedges cut over it, as the pin recorded them, opened with the heal (the target's recorded
/// pcurves sit up to 2.6e-5 off their edges, over the build's 1e-5).
fn wedge_operands() -> (Brep, Vec<Brep>) {
    let doc = Document::default();
    let gz = std::fs::File::open(
        super::pin_cases::ops_data()
            .join("issue_17118_wedge_cut_over_groove_rounds.bodies.json.gz"),
    )
    .unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let healed = |key: &str| -> Brep {
        let r = scx_import_sc::record::Brep::from_value(&tree(&all[key]).unwrap()).unwrap();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut cx)
            .unwrap()
            .body
    };
    let target = healed("target");
    let wedges = (0..10).map(|i| healed(&format!("wedge{i}"))).collect();
    (target, wedges)
}

fn boolean_of(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_boolean::boolean(a, b, op, &mut cx)
        .map(|r| r.body)
        .map_err(|e| format!("{op:?}: {e:?}"))
}

/// Wedge `w` less the grooved target, and both intersections: the cut has no finding of
/// `scx_check` (the import scope clean, the full scope with no finding) and keeps the
/// contract, its volume is the wedge's less the part the target shares with it,
/// `V(w) - V(t & w)`, within 1e-9 relative, and `w & t` and `t & w` are one volume.
///
/// The bar is `scx_check`, not `scx_testkit`'s fixed-zone check: the target's healed
/// pcurves sit up to 2.6e-5 off their edges (`PcurveOffEdge` on the target itself), and the
/// cut keeps those faces.
fn wedge_cut_keeps_its_volume(w: &Brep, target: &Brep) -> Result<(), String> {
    let cut = boolean_of(w, target, BooleanOp::Subtract)?;
    let shared = boolean_of(target, w, BooleanOp::Intersect)?;
    let other = boolean_of(w, target, BooleanOp::Intersect)?;
    let doc = Document::default();
    let found = |scope| scx_check::check(&cut, &mut PlainCx::new().cx(&doc), scope);
    let import = found(scx_check::Scope::Import).map_err(|e| format!("{e:?}"))?;
    let full = found(scx_check::Scope::Full).map_err(|e| format!("{e:?}"))?;
    if !import.list.is_empty() || !import.undecided.is_empty() || !full.list.is_empty() {
        return Err(format!("cut checked: {import:?} {full:?}"));
    }
    scx_check::contract(
        &cut,
        &mut PlainCx::new().cx(&doc),
        scx_check::Contacts::Refused,
    )
    .map_err(|e| format!("contract: {e:?}"))?;
    let (vw, vc) = (scx_volume(w)?, scx_volume(&cut)?);
    let (vs, vo) = (scx_volume(&shared)?, scx_volume(&other)?);
    if (vc - (vw - vs)).abs() > 1e-9 * vw {
        return Err(format!("cut {vc} against {vw} - {vs}"));
    }
    if (vs - vo).abs() > 1e-9 * vw {
        return Err(format!("t & w {vs} against w & t {vo}"));
    }
    Ok(())
}

/// Pin #22878 (`kept_patch_region`) and #21931: each wedge less the grooved target keeps its
/// volume ([`wedge_cut_keeps_its_volume`]), for the eight wedges scx builds: all but 4 and 5
/// ([`wedges_4_and_5_less_the_grooved_target_keep_their_volume`]). The pin's own bound is
/// 1e-10 absolute against a leftover of 6.7e-5; scx's leftover is 6.6757e-5 for each.
#[test]
fn a_wedge_less_a_grooved_target_keeps_its_volume() {
    let (target, wedges) = wedge_operands();
    let fails: Vec<String> = wedges
        .iter()
        .enumerate()
        .filter(|(i, _)| ![4, 5].contains(i))
        .filter_map(|(i, w)| {
            wedge_cut_keeps_its_volume(w, &target)
                .err()
                .map(|e| format!("wedge{i}: {e}"))
        })
        .collect();
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

/// The pin's wedges 4 and 5 of [`a_wedge_less_a_grooved_target_keeps_its_volume`]
/// ([`wedge_cut_keeps_its_volume`]): the wedge's round against a groove's round meets at the
/// internal tangency, a node on the groove's seam piece edge whose branches cross that edge
/// either side of a knot (PF1585, `scx_ssi`'s `link`).
#[test]
fn wedges_4_and_5_less_the_grooved_target_keep_their_volume() {
    let (target, wedges) = wedge_operands();
    let fails: Vec<String> = [4, 5]
        .iter()
        .filter_map(|&i| {
            wedge_cut_keeps_its_volume(&wedges[i], &target)
                .err()
                .map(|e| format!("wedge{i}: {e}"))
        })
        .collect();
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

/// Pin #21931 (`resolve_tangent_patch`, `kept_patch_region`), the pin's
/// `each_traced_wedge_less_the_grooved_target_leaves_the_part_of_the_wedge_outside_it` and
/// `..._intersected_with_the_grooved_target_is_the_intersect_either_way_round` for wedges 0-2,
/// whose thin edge holds a sliver of a groove round within the resolution of the wedge's
/// plane, with no copy of it drawn in that plane. The cut keeps the plane (it lies outside
/// the target) and the sliver, which closes the leftover beside it: two leftovers of five
/// faces each, the pin's counts [10, 18, 12]. The cut and the intersection `w & t` split
/// the wedge: their volumes add up to the wedge's within 1e-9 relative (`t & w` is
/// [`a_grooved_target_with_a_wedge_unions_and_intersects_either_way_round`]). The cut has no finding of
/// `scx_check` (the full scope) and keeps the contract.
#[test]
fn a_wedge_less_a_grooved_target_keeps_the_groove_sliver() {
    let (target, wedges) = wedge_operands();
    for w in &wedges[..3] {
        let cut = boolean_of(w, &target, BooleanOp::Subtract).unwrap();
        let inside = boolean_of(w, &target, BooleanOp::Intersect).unwrap();
        let (vw, vc, vi) = (
            scx_volume(w).unwrap(),
            scx_volume(&cut).unwrap(),
            scx_volume(&inside).unwrap(),
        );
        assert!(
            (vc + vi - vw).abs() <= 1e-9 * vw,
            "cut {vc} and w & t {vi} against {vw}"
        );
        let counts = [
            cut.faces().count(),
            cut.edges().count(),
            cut.vertices().count(),
        ];
        assert_eq!(counts, [10, 18, 12]);
        let solids = cut.regions().filter(|r| r.is_solid()).count();
        assert_eq!(solids, 2);
        let doc = Document::default();
        let found = |scope| scx_check::check(&cut, &mut PlainCx::new().cx(&doc), scope).unwrap();
        let import = found(scx_check::Scope::Import);
        let full = found(scx_check::Scope::Full);
        assert!(
            import.list.is_empty() && import.undecided.is_empty(),
            "{import:?}"
        );
        assert!(full.list.is_empty(), "{full:?}");
        scx_check::contract(
            &cut,
            &mut PlainCx::new().cx(&doc),
            scx_check::Contacts::Refused,
        )
        .unwrap();
    }
}

/// Pin #21931 (`resolve_tangent_patch` for `a`'s patch), the target first: the groove's
/// sliver is then a lone piece of `a` lying on the wedge's plane. A union keeps one copy of
/// faces facing alike; the wedge's plane beside the sliver is kept, so it is the copy and the
/// sliver goes (the coincident rule kept both, and the build refused `Unsupported(Nurbs)` at
/// the sliver's edge). For wedges 0-2, `t | w` is one solid of `V(t) + V(w) - V(t & w)`
/// within 1e-9 relative, the volume of `w | t`, with no finding of `scx_check` (the full
/// scope) and no more undecided than `w | t` (the radial order at the film's two edges,
/// within rounding). The intersection keeps the sliver as the copy of a plane that goes: `t & w` has
/// the counts and the volume of `w & t`, the pin's
/// `each_traced_wedge_intersected_with_the_grooved_target_is_the_intersect_either_way_round`.
#[test]
fn a_grooved_target_with_a_wedge_unions_and_intersects_either_way_round() {
    let (target, wedges) = wedge_operands();
    let vt = scx_volume(&target).unwrap();
    let doc = Document::default();
    for w in &wedges[..3] {
        let vw = scx_volume(w).unwrap();
        let shared = boolean_of(w, &target, BooleanOp::Intersect).unwrap();
        let other = boolean_of(&target, w, BooleanOp::Intersect).unwrap();
        let count = |b: &Brep| [b.faces().count(), b.edges().count(), b.vertices().count()];
        assert_eq!(count(&other), count(&shared));
        let vs = scx_volume(&shared).unwrap();
        let vo = scx_volume(&other).unwrap();
        assert!(
            (vo - vs).abs() <= 1e-9 * vw,
            "t & w {vo} against w & t {vs}"
        );
        let union = boolean_of(&target, w, BooleanOp::Union).unwrap();
        let mirror = boolean_of(w, &target, BooleanOp::Union).unwrap();
        let (vu, vm) = (scx_volume(&union).unwrap(), scx_volume(&mirror).unwrap());
        let want = vt + vw - vs;
        assert!(
            (vu - want).abs() <= 1e-9 * want,
            "t | w {vu} against {want}"
        );
        assert!(
            (vu - vm).abs() <= 1e-9 * want,
            "t | w {vu} against w | t {vm}"
        );
        assert_eq!(union.regions().filter(|r| r.is_solid()).count(), 1);
        let found =
            |b: &Brep, scope| scx_check::check(b, &mut PlainCx::new().cx(&doc), scope).unwrap();
        let import = found(&union, scx_check::Scope::Import);
        let twin = found(&mirror, scx_check::Scope::Import);
        assert!(import.list.is_empty(), "{import:?}");
        assert!(
            import.undecided.len() <= twin.undecided.len(),
            "{import:?} against {twin:?}"
        );
        assert!(found(&union, scx_check::Scope::Full).list.is_empty());
    }
}

/// A `boolean` whose `params.op` is missing or unknown, or that has other than two inputs, is
/// bad replay data on both sides, as the pin's driver reads it (row PF1674): never an
/// intersect, never the first two inputs.
#[test]
fn a_boolean_without_its_op_or_two_inputs_is_bad_data() {
    let dir = std::env::temp_dir().join(format!("pf1674-booleans-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let case = serde_json::json!({
        "case": "pf1674-bad-booleans",
        "area": "booleans",
        "calls": [
            {"op": "boolean", "inputs": ["a", "b"], "outputs": ["c"], "params": {}},
            {"op": "boolean", "inputs": ["a", "b"], "outputs": ["d"], "params": {"op": "xor"}},
            {"op": "boolean", "inputs": ["a", "b", "c"], "outputs": ["e"],
             "params": {"op": "union"}},
            {"op": "boolean", "inputs": ["a"], "outputs": ["f"], "params": {"op": "subtract"}},
            {"op": "union_all", "inputs": ["a", "b", "d"], "outputs": ["g"], "params": {}},
        ],
    });
    let path = dir.join("pf1674-bad-booleans.json");
    std::fs::write(&path, case.to_string()).unwrap();
    let cs = calls_in(vec![path], |_| true);
    std::fs::remove_dir_all(&dir).unwrap();
    let bad: Vec<Option<&str>> = cs.iter().map(|c| c.bad.as_deref()).collect();
    assert_eq!(
        bad,
        [
            Some("op"),
            Some("op"),
            Some("two inputs"),
            Some("two inputs"),
            None
        ]
    );
    for c in &cs[..4] {
        assert_eq!(scx_run(c), Land::Input(c.bad.clone().unwrap()), "{}", c.key);
    }
}

/// The traced operands of pin #23419 (`issue_23204_rounded_revolve_cut`): the part and the
/// tool a 360 degree revolve cut is handed, after the profile's corner arc ends were rounded
/// to 9 decimals (2.5e-10 off the arcs), opened with the heal as the pin's test does.
fn rounded_revolve_operands() -> (Brep, Brep) {
    let doc = Document::default();
    let gz = std::fs::File::open(
        super::pin_cases::ops_data().join("issue_23204_rounded_revolve_cut.bodies.json.gz"),
    )
    .unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let healed = |key: &str| -> Brep {
        let r = scx_import_sc::record::Brep::from_value(&tree(&all[key]).unwrap()).unwrap();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut cx)
            .unwrap()
            .body
    };
    (healed("part"), healed("tool"))
}

/// Pin #23419 (`a_revolve_cut_with_its_profiles_arc_ends_rounded_is_valid`, solidcraft#23204):
/// the cut builds one body, which the pin's check refused at Face->Vertex because a vertex's
/// drop on a closed face named the seam's far side. scx's check reads every face on its own
/// chart: the cut has no finding of `scx_check`'s import scope, keeps the contract, and has
/// the unrounded profile's volume, 15724.04351, within the pin's 1e-3.
///
/// The slot's side edges at x = +-6 touch the tool's r 6 cylinder at their top vertices
/// (+-6, 11.5, -12); the rounding leaves each crossing the cylinder 3e-5 below. The walls'
/// sections end at those vertices on both sides, as the pin's do (PF1731: the +x one used to
/// end at a vertex of its own with a 3e-5 stub edge beside it), each recording the spread.
/// The cut has 16 faces, 41 edges and 26 vertices where the pin has 18, 43 and 27: the pin
/// also splits the tool's cylinder and r 1 torus at their seam (a seam line, a seam circle
/// and one vertex), which scx's periodic faces do not need.
///
/// Full-clean (PF2422): each wall's section is a hyperbola centred on the side edge's top
/// vertex, its tip at the crossing the rounding made (radius 5.2e-6, under test 14's bar). The
/// section ends where the rest passes test 14 (`hook_cut`), the tail inside the touch the
/// vertex proves: no finding in the full scope, and each section's edge ends within 4.3e-5 of
/// its vertex, under the pin's edges (5.66e-5, 5.68e-5; vertices 1.13e-4), which fit loosely
/// through the tip.
#[test]
fn a_revolve_cut_with_its_profiles_arc_ends_rounded_is_valid() {
    let (part, tool) = rounded_revolve_operands();
    let cut = boolean_of(&part, &tool, BooleanOp::Subtract).unwrap();
    let doc = Document::default();
    let found = |scope| scx_check::check(&cut, &mut PlainCx::new().cx(&doc), scope).unwrap();
    let import = found(scx_check::Scope::Import);
    assert!(
        import.list.is_empty() && import.undecided.is_empty(),
        "{import:?}"
    );
    scx_check::contract(
        &cut,
        &mut PlainCx::new().cx(&doc),
        scx_check::Contacts::Refused,
    )
    .unwrap();
    let solids = cut.regions().filter(|r| r.is_solid()).count();
    assert_eq!(solids, 1);
    let v = scx_volume(&cut).unwrap();
    assert!((v - 15724.04351).abs() < 1e-3, "volume {v}");
    let full = found(scx_check::Scope::Full);
    assert!(full.list.is_empty(), "{full:?}");
    let counts = [cut.faces().len(), cut.edges().len(), cut.vertices().len()];
    assert_eq!(counts, [16, 41, 26]);
    // Each side's top vertex is the only vertex within 1e-4 of the touch: no stub beside it.
    for x in [-6.0, 6.0] {
        let top = scx_num::vector3d::Point3::new(x, 11.5, -12.0);
        let near: Vec<f64> = cut
            .vertices()
            .map(|v| v.point().distance(top))
            .filter(|&d| d < 1e-4)
            .collect();
        assert_eq!(near, [0.0], "x {x}");
        // the section's edge ends short of the tip: the tip's vertex holds the end, under the
        // pin's edge, and the edge keeps its section's record, within the zone (PF3406)
        let v = cut
            .vertices()
            .find(|v| v.point().distance(top) == 0.0)
            .unwrap();
        let held = v.accuracy().map_or(0.0, |r| r.acc.length().mm());
        assert!(held > 3.5e-5 && held < 5.66e-5, "x {x}: {held}");
        let ends: Vec<f64> = v
            .edges()
            .filter_map(|e| e.accuracy().map(|r| r.acc.length().mm()))
            .collect();
        assert_eq!(ends.len(), 1, "x {x}");
        assert!(ends[0] <= 1e-5, "x {x}: {ends:?}");
    }
}

// ---------------------------------------------------------------------------------------
// The form-twin pass (row PF4726, `form_twin`)

const TWIN_COUNT: &str = include_str!("form_twin_booleans_count.txt");
const TWIN_COUNT_FILE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/diff/form_twin_booleans_count.txt"
);

/// Every Boolean call of the rig's corpus and the pin's Boolean tests (`pt/`) rerun on the
/// NURBS twins of its operands, however each operand was made (module `form_twin`).
#[test]
fn form_twin_booleans() {
    let cs = crate::form_twin::in_shard(twin_calls());
    let rows = twin_rows(&cs.items);
    let report = crate::form_twin::gate("booleans", &cs, &rows, TWIN_COUNT, TWIN_COUNT_FILE);
    eprintln!("{report}");
}

/// The Boolean twins `form_twin_kept.txt` lists, in every run (row PF8248).
#[test]
fn kept_form_twins_of_booleans() {
    let cs = crate::form_twin::kept_share("booleans", twin_calls());
    crate::form_twin::kept("booleans", &twin_rows(&cs.items));
}

/// Every call of the form-twin pass, by key.
fn twin_calls() -> Vec<(String, Call)> {
    let mut cs: Vec<(String, Call)> = Vec::new();
    for (tag, set) in [("", calls()), ("pt/", pt_calls())] {
        cs.extend(set.into_iter().map(|c| (format!("{tag}{}", c.key), c)));
    }
    cs
}

/// The twin run of each of `calls`.
fn twin_rows(calls: &[(String, Call)]) -> crate::form_twin::Rows {
    crate::form_twin::pass(calls, |key, c, watch| {
        if c.bad.is_some() || HANGS.iter().any(|(k, _)| *k == c.key) {
            return Err("left out of the pass".to_owned());
        }
        let Ok(srcs) = &c.operands else {
            return Err("its operands do not read".to_owned());
        };
        let doc = Document::default();
        let bodies = crate::form_twin::guarded(|| {
            srcs.iter()
                .map(|s| scx_build(s, &doc).map_err(|l| l.why()))
                .collect::<Result<Vec<_>, _>>()
        })?;
        let run = |b: &[Brep], stop: &Stop| {
            let settings = crate::proofs::settings(BUDGET);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            rig(&c.op, &kind_params(c.kind), b, &mut cx)
                .map(|r| r.body)
                .map_err(|l| l.why())
        };
        crate::form_twin::judge(key, &bodies, run, watch)
    })
}

/// The pin's Boolean tests whose twins' round walls are read as one place by the proof of
/// `scx_ssi`'s `same_place` (rows PF4990, PF6896, PF7571), and the pin's volume of each result.
const WALL_TWINS: [(&str, f64); 7] = [
    ("08838a7e14f71445", 31_312.830_345_854_145),
    ("384cedd8ccd0cded", 3_952.060_726_362_889),
    ("cfb58fcc71e16979", 31_312.830_345_854_138),
    ("405955f24fc9845b", 913.156_265_397_415_5),
    ("66127c775c6afb84", 913.156_272_183_255_5),
    ("bbb0b2c8e29857dc", 913.156_264_869_627_9),
    ("fd771e2272d2e5af", 913.156_340_041_659_5),
];

/// PF7571: seven Booleans build, Full clean and with the pin's volume, on their operands and on the
/// NURBS twins of them, in place and `2000` off, in both modes, and in either order of the operands
/// where the kind takes one. The form-twin pass asks one mode and place, and passed a change that
/// refused eight of these: a lattice step that ends `1.6e-10` of a parameter past a knot shows in
/// some only.
#[test]
fn twins_that_share_a_round_wall_build_in_every_place_order_and_mode() {
    let (mut asked, mut bad) = (0, Vec::new());
    for c in pt_calls() {
        let Some((_, volume)) = WALL_TWINS.iter().find(|(k, _)| c.key.contains(k)) else {
            continue;
        };
        asked += 1;
        let doc = Document::default();
        let bodies: Vec<Brep> = c
            .operands
            .as_ref()
            .unwrap()
            .iter()
            .map(|s| scx_build(s, &doc).map_err(|l| l.why()).unwrap())
            .collect();
        let there = scx_testkit::relations::Map {
            name: "2000 off",
            affine: scx_num::math::Affine::translation(scx_num::vector3d::Vec3::new(
                2000.0, 0.0, 0.0,
            )),
            scale: 1.0,
        };
        let moved: Vec<Brep> = bodies
            .iter()
            .map(|b| scx_testkit::relations::moved(b, &there).unwrap())
            .collect();
        for (place, own) in [("in place", bodies), ("2000 off", moved)] {
            let twins = crate::form_twin::twins(&own).unwrap().0;
            for (form, given) in [("own", own), ("twin", twins)] {
                let mut orders = vec![given.clone()];
                if c.kind != BooleanOp::Subtract {
                    orders.push(given.into_iter().rev().collect());
                }
                for (order, b) in orders.iter().enumerate() {
                    for p in [Proofs::Prove, Proofs::Sample] {
                        let ran = crate::proofs::under(p, || {
                            let settings = crate::proofs::settings(BUDGET);
                            let mut scratch = Scratch::new();
                            let stop = Stop::new();
                            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                            rig(&c.op, &kind_params(c.kind), b, &mut cx)
                                .map(|r| r.body)
                                .map_err(|l| l.why())
                        });
                        let read = ran.and_then(|b| {
                            crate::form_twin::full(&b, &Stop::new())?;
                            let v = scx_testkit::relations::measure(&b)?.volume;
                            if (v - volume).abs() <= 1e-9 * volume {
                                Ok(())
                            } else {
                                Err(format!("volume {v}, not {volume}"))
                            }
                        });
                        if let Err(e) = read {
                            bad.push(format!("{} {form} {place} order {order} {p:?}: {e}", c.key));
                        }
                    }
                }
            }
        }
    }
    assert_eq!(asked, WALL_TWINS.len());
    assert!(bad.is_empty(), "{}:\n{}", bad.len(), bad.join("\n"));
}
