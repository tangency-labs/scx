// Written for solidcorex. Apache-2.0.
//! The rig's fillets corpus (326 cases, the pin's `kernel_cases/fillets`) through
//! `scx_blend::blend_with` beside the pin's `blend_ordered` (research 80 row `BL18`).
//!
//! **What runs.** Every blend call of every case (`blend_dropping`, `chamfer_sides`,
//! `blend_setback`, `blend_setback_open`, `fillet_variable`), each on the recorded body it
//! starts from (through the case's `copy` and `tagged` steps). scx reads the record with
//! `scx_import_sc` (the record, then `build` and `finish`) and the picks through the build's
//! index; the pin reads it with `Body::from_record` under every upstream fix, as the rig does.
//!
//! **How a call lands.** scx's outcome is one of: `built` (with the contract and the volume),
//! `opened` (a `blend_setback_open`'s sheet, its set-back corners left open: the sheet's area
//! and its hole count, compared with the pin's `Corners::Open` by area and exact hole count,
//! row PF1674), `setback` (routed through the Setback, row `BL14d`), `unsupported` (with its row or
//! name), `refused` (with its name), `failed` (a defect, the budget, or a panic), or `input`
//! (the record does not open, or the call does not map). The truth is the case's hand-derived
//! `expected.volume_mm3` (within its `tolerance`, the rig's rule, or inside the interval `[lo, hi]`
//! a case that brackets its truth gives), judged on the case's last step where that is its one blend
//! or makes its one result, or on the call [`TRUTH_CALLS`] names; a case whose expected outcome is a refusal takes a
//! refusal as correct, and one that takes a body or a refusal (`solid_or_refused`) a refusal
//! saying its `refusal` words. [`TRUTHS`] has the volumes worked out here where a case names none;
//! the calls of an [`AMBIGUOUS`] case, whose truth is of another operation, land `ambiguous`.
//!
//! **The gate.** This is the progress count, not the step-9 gate: the test fails when a call
//! lands worse than `fillets_count.txt` records (a built call no longer built, a truth met
//! no longer met), when a built body breaks the contract, or when a built body misses its
//! truth. A call that lands as another line at the same rank (a changed cause, pin category or
//! difference bucket) fails too, until the file is blessed (TG81): a cause moving inside one
//! class would otherwise leave the file stale unseen. A built body with a round closed at a tangent vertex (its accuracy a backward bound)
//! breaks the contract unless it passes [`forward::check`] (research 80 `BL52e`).
//! A count line is `key outcome verdict pin=<pin's category> <cause>`, the cause being
//! scx's name for a call it does not build (`-` for a build). A build by a ported method scx
//! has not certified (`Basis::Sampled`, 04 §1 12-01) lands `built sampled pin=<..> owed=<Kind>`
//! when it meets its truth or, with none, the pin's volume, and fails the gate otherwise;
//! it ranks below a certified build, so a certified call turning Sampled fails too. `SCX_BLESS_FILLETS=1` rewrites the file. The whole table, scx and pin side by side,
//! goes to `fillets_outcomes.txt` in the test's temporary directory.
//!
//! **Differences from the pin** (row `PF924`). Where both sides build and their volumes differ
//! by more than `1e-7` of the pin's and `1e-3` mm³, the line ends in `differs=<bucket>`,
//! whatever the verdict: a truth's own tolerance may be far wider. It changes no rank. A call
//! that differs where the count records no difference fails, and so does one, blessed or not,
//! with no reason in [`DIFFERS`] or [`KNOWN`]. A recorded difference that goes away does not.
//!
//! **Meshes** ([`deviation`]): nine of the bodies it builds, each meshed within its chord.
//!
//! **Transformed variants** (research 74 MR1, ignored: the slow tier). Every call scx builds,
//! again on its body moved, mirrored, scaled and taken far out, its lengths scaled with the
//! map and its picks read on the untransformed body (a transform keeps every id): the result
//! must be the moved result within the bodies' recorded accuracy
//! ([`scx_testkit::relations::equivariant`]). scx alone: the pin is not asked.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::Read as _;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use serde_json::Value as Json;

use super::pin_record::tree;
use super::t_booleans::{bucket, rel, scx_area};
use super::{boundaries, sampled};
use scx_blend::{BlendAsk, BlendOptions, InsertError, OpenError};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Changes, Document};
use scx_import_sc::Opened;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::consts::ZONE_DEFAULT;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_testkit::relations;

#[cfg(scx_pin_recorder)]
use solidcore_ops as ops;

#[cfg(scx_pin_recorder)]
use crate::pin_cache::Enc;
use crate::pin_cache::{self, Dec, Pins};

mod deviation;
mod forward;
mod notch_seam;
mod oracles;
mod read_back;
mod rollover;
mod wing;

const BLESS: &str = "SCX_BLESS_FILLETS";
const COUNT: &str = include_str!("fillets_count.txt");
const COUNT_FILE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/diff/fillets_count.txt");
/// The rig's relative volume tolerance where a case names none.
const DEFAULT_REL: f64 = 1e-3;
/// The relative accuracy both sides' volumes are asked for.
const ACCURACY: f64 = 1e-8;
/// The work one scx blend may spend: deterministic, and far above what the built calls
/// spend.
const BUDGET: u64 = 1_000_000_000;
/// Calls scx does not finish: they spin in work the budget does not reach, so the run
/// lands them as `failed` with this reason instead of running them (research 80, BL18
/// as built, bugs 5 and 6). Each is a defect to fix, then to take off this list; BL18b
/// took off the two it found (both now end as `trace_stalled`).
const HANGS: [(&str, &str); 0] = [];
/// Built calls that break the contract or miss their truth today, each a named defect
/// (research 80, BL18 as built, bugs 1 to 4). They are listed in the outcome table and
/// do not fail the gate; a listed call that stops failing does, so the list stays current.
///
/// PF911 took `cov-fillet-g2-oblique-three-edge-corner#3` off this list: its G2 corner is the
/// pin's order-2 fill, its runs' sections exact for their own angles (`oblique-g2-corner-weight`
/// in docs/12; the corner patch's truth is PF1011). Since PF2073 it is in [`DIFFERS`]: its
/// rounds run into the fill only as far as their rails' room, where the pin's hook.
///
/// PF2094 took the two chamfers that missed their truths at the re-pin to ba1011fe0d off this
/// list: scx measures a chamfer's distance along a face that curves in the section, as the
/// pin does since #25592.
const KNOWN: [(&str, &str); 0] = [];

/// Built calls whose volume is not the pin's today ([`differs`]), each with the row that
/// will settle it or the slug of the pin's defect (`docs/12-solidcore-bugs.md`). Run the pin
/// and judge its answer against the truth before adding one.
const DIFFERS: [(&str, &str); 7] = [
    ("1207-fillet-bar-top-edge-and-boss-arc-together#3", "PF1119"),
    ("cov-fillet-g2-mixed-corner#0", "bug:g2-setback-fill-hooks"),
    (
        "cov-fillet-g2-oblique-three-edge-corner#3",
        "bug:g2-setback-fill-hooks",
    ),
    (
        "every-pocket-floor-and-rim-edges-r2#3",
        "bug:mitred-round-turn",
    ),
    ("every-pocket-rim-edges-r2#3", "bug:mitred-round-turn"),
    (
        "every-pocket-rim-edges-r5-as-deep-as-pocket#3",
        "bug:mitred-round-turn",
    ),
    (
        "report-fillet-concave-arc-and-front-top-edge-together-r7-solver-residues#5",
        "bug:closing-round-to-tolerance",
    ),
];

/// Volumes worked out here, with their relative tolerance, for calls whose case names none
/// or a wrong one: they come before the case's.
///
/// `4143-fillet-notch-rim-on-bspline-ramp#3` (row `PF891`): the plate less its slot and notch,
/// 27603.900382286 by quadrature, less what the ball leaves uncovered at the rim, 86.843367787:
/// the column between the ramp and the ball's canal over each point of the canal, its centre on
/// the two offsets (9 from the notch's axis, 4 under the ramp), cut at the wall. 12 by 16, 20
/// by 30 and 30 by 50 Gauss points agree to 1e-9.
///
/// `22151-fillet-wing-cusps-tangent-chain-r2#5` (row `PF901`): the body with the convex rounds
/// alone by its level slices' areas, 121943.728741256, and what the concave ball leaves of the
/// groove it rolls in, 37.094246809, over its centre's path: on the circle over the top, then on
/// the curve both 2 off the cone and 4 from the line's round's axis, the rays from the centre cut
/// at the cone, the round and the top. The rule on one, two and four pieces agrees to 6e-6.
///
/// `report-fillet-concave-arc-and-front-top-edge-together-solver-residues#5` and its r 5 and r 7 (row
/// `PF901`): the bar and the cylinder in closed form, less the front round's strip, plus the
/// concave round along the back half of the arc and the ball's fill in front by its centre's
/// path. Two splits of the rule agree to 1e-6.
///
/// `every-pocket-rim-edges-r2#3`, `every-pocket-rim-edges-r5-as-deep-as-pocket#3` and
/// `every-pocket-floor-and-rim-edges-r2#3` (`bug:mitred-round-turn`): the cases mitre the two
/// rim rounds at each corner of the pocket,
/// which takes `r³ (5/3 - π/2)` there. The ball turning about the corner's edge takes the
/// spandrel turned a quarter about it, `(π/2) r³ (5/6 - π/4)`. With the spandrel
/// `A = (1 - π/4) r²` along 100 mm of edges, the rim alone leaves
/// `21000 - 100 A - 4 (π/2) r³ (5/6 - π/4)`, and the floor's rounds, mitred at the sharp
/// vertical corners, add `100 A - 4 r³ (5/3 - π/2)`. At r 5, the pocket's depth, the turn's
/// pole is on the floor (row `PF2594`: scx's default kept the mitre there only by a leave read
/// past both turns' reach; the pin's `Turn::Auto` sweeps it, 20425.847214063826, the closed form to 1e-15).
///
/// `4365-fillet-top-outline-chain-ending-at-boss#3` (row `PF901` group 14): the plate and boss,
/// `(2400 - (4 - π) 100) 10 + 1000 π`, less 140.676931234: the round's depth over its strip
/// outside the boss's circle, integrated by Gauss and Legendre (10, 20 and 40 nodes agree to
/// 1e-9). `scx-blend`'s `chain_end_at_boss.rs` says it in full.
///
/// `851-fillet-arc-top-edge-9-5#3` and `851-fillet-arc-top-edge-full-wall-height#3` (row
/// `PF895`): the cases' own formula, the plate's `9591.394099417253` less
/// `int_21^(21+s) ρ asin(21/ρ) (s - sqrt(s² - (ρ - 21 - s)²)) dρ` for the round of radius `s`
/// over the R21 arc, down to the back plane the arc runs into. The cases give
/// 9065.809611486 and 9011.120424705, which is 256 equal panels of 20 Gauss points in `ρ`: `asin`
/// has a square root's end at `ρ = 21`, and that rule leaves `1.76e-5` and `1.96e-5` on the
/// body. With `ρ = 21 + s (1 - cos t)` the integrand is smooth, and Simpson's rule at 2,000 and
/// 20,000 steps agrees to `2e-11`, as slices in `z` by tanh-sinh do to `1e-9`.
///
/// `851-fillet-top-front-then-upright#3` and `851-fillet-arc-then-top-front#3` (row `PF896`):
/// the plate with the corner's three edges rounded at `r = 2`, in closed form but for one
/// smooth integral. In plan the rounds leave flat what is `r` inside the front and the wall,
/// and at a distance `d` from that region they take `r - sqrt(r² - d²)` of the height. With the
/// wall's axis at `X = 62 1/6` and the ball's centre at `x = X - sqrt(23² - r²)`,
/// `a = asin(r/23)`, they take of the plate's `9591.394099417` (its 10 mm of height):
/// the front's strip `x r² (1 - π/4) = 33.695740158`; the wall's,
/// `int_21^23 (r - sqrt(r² - (23 - ρ)²)) ρ (asin(21/ρ) - a) dρ = 23.903652827`; the ball's
/// sector, turned `π/2 - a`, `(π/2 - a) r³/6 = 1.978306459`; and the whole height over the
/// `0.747259428 mm²` between that sector and the sharp corner, `7.472594283`.
///
/// `pt-66197eecf85b9978#0` (the pin's #19505 test at 0.93, row `PF1458`,
/// `bug:fin-top-round-refused-between-sizes-it-builds`): a tube of radius 10 with a fin
/// `y = -0.62..0` whose roots are rounded 1, the fin top's round 0.93. The input in closed form,
/// `7500 π` plus 55 times the fin's section outside the tube and the two root spandrels, is
/// 23751.739187507 (the pin's own volume to 1e-9); the round adds the pin test's
/// `fin_top_round_volume(-0.62, 0.93)`, the torus over the fin's top by Simpson's rule at 4000
/// steps between the angles where the rail passes each side's root, 0.259765683.
///
/// `pt-5f9ad03b90549727#0` and `pt-5dd9286d12aa2c90#0` (the pin's #15767 case 2 test at
/// r4 10, d 1.4 and 2, row `PF1495`, `bug:rim-round-on-foot-round-refused-on-recorded-body`):
/// no closed form of the volume; the pin's own build on its own model, 31658.749214567 and
/// 31638.816646247, whose rails its test checks against their closed forms at 1e-4. The pin
/// run on the recorded body refuses both.
///
/// `pt-86450fdcc46646df#0` and `pt-92f9afe6c037f4b1#0` (the pin's
/// `a_round_on_a_turned_spheres_rim_builds`, #21940, the socket of the sphere turned a quarter
/// about z and then 0.01 and 0.1 rad about x, row `PF1599`): the plate `5 r` square and `r`
/// thick (r = 0.975) less the half ball, `25 r^3 - 2/3 pi r^3`, less the ring a round of 0.3
/// takes off where the ball meets the plate's face through its centre (the pin's
/// `sphere_on_plane_round`): 21.230274639 - 0.084201229 = 21.146073410. The turn moves only
/// the seam and the poles, not the volume.
///
/// `pt-a02defbcc61e60d8#0` (the pin's
/// `a_seam_piece_joined_beside_an_overflowing_corner_drops_the_asked_edges`, row `PF2798`,
/// `bug:overflowed-round-drops-an-asked-edge`): the 20 mm cube's corner R21 on x with R5 on
/// the y and z uprights, beside a notched boss rounded 0.3. The pin drops both uprights; the
/// truth carries them, the intersection of the single rounds: the R21's 6107.529369550 less
/// twice `int xb(z) (sqrt(441 - (21 - z)^2) - 1) dz` (scx-blend's `consumed.rs` `carried`,
/// Simpson at 4e5 steps), 6053.122711734, plus what the boss adds with its rounds on the
/// plain cube by the pin's own build, 149.545854747 (the two blends are disjoint, as the pin
/// test says): 6202.668566481.
///
/// `core3433-fillet-four-box-edges-full-round-on-a-loft-top-r35` holds no truth here: its calls
/// are [`AMBIGUOUS`].
const TRUTHS: [(&str, usize, f64, f64); 19] = [
    (
        "4365-fillet-top-outline-chain-ending-at-boss",
        3,
        26142.508375946,
        ACCURACY,
    ),
    ("851-fillet-arc-top-edge-9-5", 3, 9065.809593920, ACCURACY),
    (
        "851-fillet-arc-top-edge-full-wall-height",
        3,
        9011.120405090,
        ACCURACY,
    ),
    (
        "4143-fillet-notch-rim-on-bspline-ramp",
        3,
        27517.057014499,
        ACCURACY,
    ),
    (
        "22151-fillet-wing-cusps-tangent-chain-r2",
        5,
        121980.822988,
        ACCURACY,
    ),
    ("every-pocket-rim-edges-r2", 3, 20911.749780915474, ACCURACY),
    (
        "every-pocket-rim-edges-r5-as-deep-as-pocket",
        3,
        20425.847214063833,
        ACCURACY,
    ),
    (
        "every-pocket-floor-and-rim-edges-r2",
        3,
        20994.522664680597,
        ACCURACY,
    ),
    (
        "report-fillet-concave-arc-and-front-top-edge-together-solver-residues",
        5,
        9584.0539953,
        ACCURACY,
    ),
    (
        "report-fillet-concave-arc-and-front-top-edge-together-r5-solver-residues",
        5,
        9484.8707744,
        ACCURACY,
    ),
    (
        "report-fillet-concave-arc-and-front-top-edge-together-r7-solver-residues",
        5,
        9368.9535799,
        ACCURACY,
    ),
    (
        "851-fillet-top-front-then-upright",
        3,
        9524.343805690,
        ACCURACY,
    ),
    ("851-fillet-arc-then-top-front", 3, 9524.343805690, ACCURACY),
    ("pt-66197eecf85b9978", 0, 23751.998953190, ACCURACY),
    ("pt-5f9ad03b90549727", 0, 31658.749214567, ACCURACY),
    ("pt-5dd9286d12aa2c90", 0, 31638.816646247, ACCURACY),
    ("pt-86450fdcc46646df", 0, 21.146073410325, ACCURACY),
    ("pt-92f9afe6c037f4b1", 0, 21.146073410325, ACCURACY),
    ("pt-a02defbcc61e60d8", 0, 6202.668566481, ACCURACY),
];
/// The call whose result a case's `expected.volume_mm3` is, where that is not the case's last
/// step and its one blend (blend-track's stand-ins; each entry read from the case's `what`,
/// `method` and `rig.known_failing`; `@dudedagger42`'s cases). Two kinds:
/// - a chain of blends where the truth is the last call's (an interval where no closed form
///   exists): the earlier calls are steps toward it and have no truth of their own;
/// - a probe: SolidCraft's run failed, and the case goes on with smaller sizes or fewer edges to
///   find what builds. The truth is of the call that asks what the case's name says (its size,
///   its edges); the calls after it are other questions and have none.
const TRUTH_CALLS: [(&str, usize); 15] = [
    (
        "14073-fillet-eight-edges-along-a-chamfer-of-a-drafted-rounded-block-r1",
        9,
    ),
    (
        "16936-fillet-groove-rounds-after-hip-rounds-on-a-tapered-decagon-r1",
        10,
    ),
    (
        "16936-fillet-hip-rounds-after-groove-rounds-on-a-tapered-decagon-r5",
        10,
    ),
    (
        "17991-fillet-neck-underside-round-then-head-bottom-round-r8",
        8,
    ),
    ("19949-fillet-stem-foot-over-narrow-corner-rounds-r8", 8),
    ("20176-fillet-stem-foot-over-narrow-corner-rounds-r1-998", 8),
    ("20516-fillet-edge-beside-a-boss-foot-round-r2", 8),
    ("20516-fillet-rib-end-edges-after-the-rib-sides-r0-5", 8),
    ("20515-chamfer-bar-top-end-edge-over-a-pocket-d5", 5),
    ("20515-chamfer-bore-edge-under-a-square-pocket-d2", 7),
    ("20515-chamfer-plate-end-four-edges-at-half-thickness-d5", 3),
    (
        "20515-chamfer-plate-end-top-and-bottom-d6-meeting-in-a-ridge",
        3,
    ),
    ("20515-chamfer-pocket-floor-edges-beside-a-slot-d1-5", 7),
    (
        "20515-chamfer-rounded-block-top-loop-past-the-corner-radius-d3",
        6,
    ),
    // the first call is the two edges both chamfered 1.2; the second is the one-edge fallback
    (
        "20516-chamfer-key-top-edges-ending-on-a-shoulder-chamfer-d1-2",
        10,
    ),
];
/// Cases whose own truth describes another operation than the one their calls make, so no
/// truth judges their calls: a call scx builds lands `built ambiguous`, ranked as a build with
/// no truth, never `MISSED`. Each with the ruling that parked it.
///
/// `core3433-fillet-four-box-edges-full-round-on-a-loft-top-r35` (blend-track's stand-in,
/// `@dudedagger42`; row `PF2383`, parked by ruling (d), 12-08): a 140 x 70 x 50 box joined
/// flush on a loft that narrows below it, its four upright edges rounded 35 (`#5`), then two
/// (`#8`) and one (`#11`). The case's truth, `641666.666667 + 490000 - k (1 - pi/4) r^2 50`
/// (1079089.216699, 1105377.941683 and 1118522.304175 for k = 4, 2, 1), is the box rounded
/// first and then joined. The blend of the joined body runs each round's cylinder on down
/// through the loft's corner until it leaves the material, 3855.719912 more per edge (the
/// corner integral, docs/research/88 "bt-wrong-2 slice 1"); scx builds that, Full-clean, and
/// the pin refuses all three by its own trim mechanics. Neither answer is shown wrong
/// against this call's truth, which is of the other operation. The ledge cap the issue asks
/// for is row `PF2384`.
const AMBIGUOUS: [(&str, &str); 1] = [(
    "core3433-fillet-four-box-edges-full-round-on-a-loft-top-r35",
    "PF2383 ruling (d): the case's truth is round-then-join, its calls blend the joined body",
)];
const OPS: [&str; 5] = [
    "blend_dropping",
    "chamfer_sides",
    "blend_setback",
    "blend_setback_open",
    "fillet_variable",
];

fn corpus() -> PathBuf {
    crate::pin_cases::kernel_cases().join("fillets")
}

/// The pin's own blend tests' calls, captured as cases (`pin_tests/fillets`, parity table
/// source 2): run by [`pin_tests_fillets_progress`] beside the rig's corpus, never in it.
fn pt_corpus() -> PathBuf {
    crate::pin_cases::pin_tests().join("fillets")
}

/// The calls of [`pt_corpus`] whose names pass [`chosen`]: none while it has no directory.
fn pt_calls() -> Vec<Call> {
    calls_if_dir(&pt_corpus())
}

/// blend-track's issue stand-ins (`pin_cases::blend_track`, its `NOTICE`): run by
/// [`bt_fillets_progress`] beside the rig's corpus, never in it. Their own `rig` blocks are
/// not read: the pin's answers are recorded here ([`BT`]).
fn bt_corpus() -> PathBuf {
    crate::pin_cases::blend_track().join("fillets")
}

/// The calls of [`bt_corpus`] whose names pass [`chosen`].
fn bt_calls() -> Vec<Call> {
    calls_if_dir(&bt_corpus())
}

/// The calls of the cases in `dir` whose names pass [`chosen`]: none while it has no directory.
fn calls_if_dir(dir: &Path) -> Vec<Call> {
    if dir.is_dir() {
        calls_in(dir, chosen)
    } else {
        Vec::new()
    }
}

/// One blend call of a case.
struct Call {
    case: String,
    index: usize,
    op: String,
    params: Json,
    /// The record the call's body starts from.
    record: Json,
    trusted: bool,
    /// The hand-derived volume (a value within its tolerance, or an interval), where the call
    /// is the case's last step and its one blend or makes its one result.
    truth: Option<Truth>,
    /// The case expects a refusal.
    refusal_expected: bool,
    /// The case takes a body or a refusal (`solid_or_refused`): the words a refusal it takes
    /// says (its `refusal`, empty for any).
    refusal_accepted: Option<String>,
}

/// A call's hand-derived volume: a value within the case's tolerance (the rig's rule), or an
/// interval `[lo, hi]` the volume lies in (a case that brackets its truth, as blend-track's
/// stand-ins do where no closed form exists).
#[derive(Clone, Debug, PartialEq)]
enum Truth {
    Point(f64, Json),
    Interval(f64, f64),
    /// No truth judges the call: an [`AMBIGUOUS`] case's, with the ruling's reason.
    Ambiguous(&'static str),
}

impl Truth {
    /// The truth a case's `expected.volume_mm3` and `tolerance` give: a number, or a pair
    /// `[lo, hi]` with `lo <= hi`; none for anything else.
    fn read(volume: &Json, tolerance: &Json) -> Option<Truth> {
        if let Some(v) = volume.as_f64() {
            return Some(Truth::Point(v, tolerance.clone()));
        }
        match volume.as_array()?.as_slice() {
            [lo, hi] => {
                let (lo, hi) = (lo.as_f64()?, hi.as_f64()?);
                (lo <= hi).then_some(Truth::Interval(lo, hi))
            }
            _ => None,
        }
    }

    fn met_by(&self, got: f64) -> bool {
        match self {
            Truth::Point(want, tol) => within(got, *want, tol),
            Truth::Interval(lo, hi) => (*lo..=*hi).contains(&got),
            Truth::Ambiguous(_) => false,
        }
    }
}

/// How one side lands.
#[derive(Clone, Debug, PartialEq)]
enum Land {
    Built {
        volume: Result<f64, String>,
        contract: Result<(), String>,
        /// scx's work units (none for the pin).
        work: u64,
        /// The least proof the body owes, where it is Sampled (04 §1, 12-01).
        owed: Option<Owed>,
    },
    /// A `blend_setback_open` call's sheet: the blend with its set-back corners left open
    /// (scx's `blend_open`, the pin's `Corners::Open`), measured by its area and its holes.
    Opened {
        area: Result<f64, String>,
        holes: usize,
        /// scx's work units (none for the pin).
        work: u64,
        /// The least proof the sheet owes, where it is Sampled.
        owed: Option<Owed>,
    },
    Setback(String),
    Unsupported(String),
    Refused(String),
    Failed(String),
    Input(String),
}

impl Land {
    fn category(&self) -> &'static str {
        match self {
            Self::Built { .. } => "built",
            Self::Opened { .. } => "opened",
            Self::Setback(_) => "setback",
            Self::Unsupported(_) => "unsupported",
            Self::Refused(_) => "refused",
            Self::Failed(_) => "failed",
            Self::Input(_) => "input",
        }
    }

    fn why(&self) -> String {
        match self {
            Self::Built {
                volume,
                contract,
                work,
                owed,
            } => format!(
                "w={work}{} {}{}",
                owed.map_or_else(String::new, |o| format!(" owed={o}")),
                match volume {
                    Ok(v) => format!("V={v:.6}"),
                    Err(e) => format!("V? {e}"),
                },
                match contract {
                    Ok(()) => String::new(),
                    Err(e) => format!(" contract: {e}"),
                }
            ),
            Self::Opened {
                area,
                holes,
                work,
                owed,
            } => format!(
                "w={work}{} {} holes={holes}",
                owed.map_or_else(String::new, |o| format!(" owed={o}")),
                match area {
                    Ok(a) => format!("A={a:.6}"),
                    Err(e) => format!("A? {e}"),
                },
            ),
            Self::Setback(w)
            | Self::Unsupported(w)
            | Self::Refused(w)
            | Self::Failed(w)
            | Self::Input(w) => w.clone(),
        }
    }
}

/// The truth's verdict on a landing.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Verdict {
    Missed,
    None,
    /// A build of an [`AMBIGUOUS`] case's call: no truth judges it (`built ambiguous`).
    Ambiguous,
    /// A Sampled build that meets its truth or the pin's mass (`built sampled`).
    Sampled,
    Met,
}

fn within(got: f64, want: f64, tol: &Json) -> bool {
    let d = (got - want).abs();
    if let Some(a) = tol["abs_mm"].as_f64() {
        return d <= a;
    }
    d <= tol["rel"].as_f64().unwrap_or(DEFAULT_REL) * want.abs()
}

fn verdict(c: &Call, l: &Land) -> Verdict {
    match l {
        Land::Built { volume, .. } => match (&c.truth, volume) {
            _ if c.refusal_expected => Verdict::Missed,
            (Some(Truth::Ambiguous(_)), _) => Verdict::Ambiguous,
            (Some(t), Ok(v)) if t.met_by(*v) => Verdict::Met,
            (Some(_), _) => Verdict::Missed,
            (None, _) => Verdict::None,
        },
        // an open sheet is never a case's measured result: no volume truth judges it
        Land::Opened { .. } if c.refusal_expected => Verdict::Missed,
        Land::Refused(_) if c.refusal_expected => Verdict::Met,
        Land::Refused(w) if c.refusal_accepted.as_deref().is_some_and(|t| w.contains(t)) => {
            Verdict::Met
        }
        _ => Verdict::None,
    }
}

/// The verdict on scx's landing beside the pin's: a Sampled build lands `sampled` where it
/// meets its truth or, with no truth, the pin's volume ([`sampled::passes`]), and `MISSED`
/// otherwise, so the gate fails it as a built body missing its truth.
fn judged(c: &Call, scx: &Land, pin: &Land) -> Verdict {
    let v = verdict(c, scx);
    // a Sampled open sheet: sampled where its area is the pin's and its holes as many
    if let Land::Opened {
        area,
        holes,
        owed: Some(_),
        ..
    } = scx
    {
        let pin_area = match pin {
            Land::Opened {
                area: Ok(p),
                holes: h,
                ..
            } if h == holes => Some(*p),
            _ => None,
        };
        return if !c.refusal_expected
            && sampled::passes(None, area.as_ref().ok().copied(), pin_area)
        {
            Verdict::Sampled
        } else {
            Verdict::Missed
        };
    }
    let Land::Built {
        volume,
        owed: Some(_),
        ..
    } = scx
    else {
        return v;
    };
    if c.refusal_expected {
        return Verdict::Missed;
    }
    if v == Verdict::Ambiguous {
        return v;
    }
    let pin_volume = match pin {
        Land::Built { volume: Ok(p), .. } => Some(*p),
        _ => None,
    };
    let met = c.truth.as_ref().map(|_| v == Verdict::Met);
    if sampled::passes(met, volume.as_ref().ok().copied(), pin_volume) {
        Verdict::Sampled
    } else {
        Verdict::Missed
    }
}

/// The volumes of a call both sides build, scx's first, where they differ by more than
/// `1e-7` of the pin's and `1e-3` mm³; for two open sheets, their areas (by `1e-7` of the
/// pin's and `1e-3` mm²).
fn differs(scx: &Land, pin: &Land) -> Option<[f64; 2]> {
    match (scx, pin) {
        (Land::Built { volume: Ok(s), .. }, Land::Built { volume: Ok(p), .. })
        | (Land::Opened { area: Ok(s), .. }, Land::Opened { area: Ok(p), .. })
            if (s - p).abs() > (1e-7 * p.abs()).max(1e-3) =>
        {
            Some([*s, *p])
        }
        _ => None,
    }
}

/// Two open sheets' hole counts, scx's first, where they differ: never accepted.
fn holes_differ(scx: &Land, pin: &Land) -> Option<[usize; 2]> {
    match (scx, pin) {
        (Land::Opened { holes: s, .. }, Land::Opened { holes: p, .. }) if s != p => Some([*s, *p]),
        _ => None,
    }
}

/// A call's count line after its key: scx's category and verdict, the pin's category, the cause
/// and the bucket of a volume that differs from the pin's.
fn count_line(r: &Row) -> String {
    format!(
        "{} {} pin={} {}{}",
        r.scx.category(),
        verdict_name(r.verdict),
        r.pin.category(),
        cause(&r.scx),
        differs(&r.scx, &r.pin).map_or_else(String::new, |[s, p]| format!(
            " differs={}",
            bucket(rel(s, p))
        ))
    )
}

/// The verdict a count file's word names.
fn verdict_of(word: &str) -> Verdict {
    match word {
        "truth" => Verdict::Met,
        "MISSED" => Verdict::Missed,
        "sampled" => Verdict::Sampled,
        "ambiguous" => Verdict::Ambiguous,
        _ => Verdict::None,
    }
}

/// The rank a landing holds in the count (higher is further on).
fn rank(cat: &str, v: Verdict) -> u8 {
    match (cat, v) {
        (_, Verdict::Met) => 6,
        ("built" | "opened", Verdict::None | Verdict::Ambiguous) => 5,
        ("built" | "opened", Verdict::Sampled) => 4,
        ("setback", _) => 4,
        ("unsupported", _) => 3,
        ("built" | "opened", Verdict::Missed) => 2,
        ("refused", _) => 2,
        ("failed", _) => 1,
        _ => 0,
    }
}

// ---------------------------------------------------------------------------------------
// The corpus

fn records(dir: &Path, case: &Json) -> serde_json::Map<String, Json> {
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

/// The calls of the cases whose names hold `SCX_FILLETS_ONLY`, where it is set.
fn chosen(name: &str) -> bool {
    std::env::var("SCX_FILLETS_ONLY")
        .ok()
        .is_none_or(|f| name.contains(f.as_str()))
}

fn calls() -> Vec<Call> {
    calls_of(chosen)
}

/// The calls of the cases whose names (their files' too) `want` takes.
fn calls_of(want: impl Fn(&str) -> bool) -> Vec<Call> {
    calls_in(&corpus(), want)
}

/// The calls of the cases in `dir` whose names `want` takes.
fn calls_in(dir: &Path, want: impl Fn(&str) -> bool) -> Vec<Call> {
    let mut paths: Vec<PathBuf> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "json"))
        .filter(|p| p.file_stem().is_some_and(|x| want(&x.to_string_lossy())))
        .collect();
    paths.sort();
    let mut out = Vec::new();
    for p in paths {
        let case: Json = serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap();
        let name = case["case"].as_str().unwrap().to_owned();
        let recs = records(dir, &case);
        let mut source: BTreeMap<String, String> =
            recs.keys().map(|k| (k.clone(), k.clone())).collect();
        let steps = case["calls"].as_array().cloned().unwrap_or_default();
        let blends: Vec<usize> = (0..steps.len())
            .filter(|&i| OPS.contains(&steps[i]["op"].as_str().unwrap_or("")))
            .collect();
        let e = &case["expected"];
        let refusal_expected = e["outcome"].as_str() == Some("refused");
        let refusal_accepted = (e["outcome"].as_str() == Some("solid_or_refused"))
            .then(|| e["refusal"].as_str().unwrap_or("").to_owned());
        for (i, s) in steps.iter().enumerate() {
            let op = s["op"].as_str().unwrap_or("").to_owned();
            let input = s["inputs"][0].as_str().unwrap_or("").to_owned();
            if op == "copy" || op == "tagged" {
                if let Some(r) = source.get(&input).cloned() {
                    for o in s["outputs"].as_array().into_iter().flatten() {
                        source.insert(o.as_str().unwrap().to_owned(), r.clone());
                    }
                }
                continue;
            }
            if !OPS.contains(&op.as_str()) {
                continue;
            }
            let Some(rec) = source.get(&input) else {
                continue;
            };
            let ambiguous = AMBIGUOUS.iter().find(|(c, _)| *c == name);
            let truth = TRUTHS
                .iter()
                .find(|(c, k, ..)| *c == name && *k == i)
                .map(|&(.., v, rel)| Truth::Point(v, serde_json::json!({ "rel": rel })))
                .or_else(|| {
                    let result = || match (case["result"].as_array()?.as_slice(), &s["outputs"]) {
                        ([r], Json::Array(o)) => Some(o.as_slice() == [r["made"].clone()]),
                        _ => None,
                    };
                    let own = match TRUTH_CALLS.iter().find(|(c, _)| *c == name) {
                        Some(&(_, k)) => k == i,
                        None => {
                            i + 1 == steps.len()
                                && (blends.as_slice() == [i] || result().unwrap_or(false))
                        }
                    };
                    own.then(|| Truth::read(&e["volume_mm3"], &e["tolerance"]))
                        .flatten()
                });
            let truth = match ambiguous {
                Some(&(_, why)) => Some(Truth::Ambiguous(why)),
                None => truth,
            };
            out.push(Call {
                case: name.clone(),
                index: i,
                op,
                params: s["params"].clone(),
                record: recs[rec].clone(),
                trusted: case["bodies"][rec]["trusted"].as_bool().unwrap_or(true),
                truth,
                refusal_expected,
                refusal_accepted: refusal_accepted.clone(),
            });
        }
    }
    out
}

/// The picks' record indices, or why not: a traced miss has none (the pin driver's reading).
#[cfg(scx_pin_recorder)]
fn picks(sel: &Json) -> Result<Vec<usize>, String> {
    sel["picked"]
        .as_array()
        .ok_or("no picks")?
        .iter()
        .map(|p| {
            p["index"]
                .as_u64()
                .map(|i| i as usize)
                .ok_or_else(|| "a traced miss".to_owned())
        })
        .collect()
}

#[cfg(scx_pin_recorder)]
fn numbers(v: &Json) -> Option<Vec<f64>> {
    v.as_array()?.iter().map(Json::as_f64).collect()
}

#[cfg(scx_pin_recorder)]
fn point(v: &Json) -> Option<[f64; 3]> {
    let n = numbers(v)?;
    match n.as_slice() {
        [x, y, z] => Some([*x, *y, *z]),
        _ => None,
    }
}

// ---------------------------------------------------------------------------------------
// scx

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A traced record opened as `scx_rig` opens it: the body and its record index.
fn open(record: &Json) -> Result<Opened, String> {
    let doc = Document::default();
    let tree = tree(record)?;
    crate::proofs::open_record(&tree, &doc)
}

/// The asks and options of `c` on `o` (`scx_rig::blend::asks`, the one mapping of SolidCraft's
/// blend calls), or how the call does not map.
fn asks(c: &Call, o: &Opened) -> Result<(Vec<BlendAsk>, BlendOptions), Land> {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = plain.cx(&doc);
    let params = tree(&c.params).map_err(Land::Input)?;
    scx_rig::blend::asks(
        &c.op,
        &params,
        scx_rig::Operand::opened(&o.body, &o.index),
        &cx,
    )
    .map_err(|l| match l {
        scx_rig::Land::Refused(w) => Land::Refused(w),
        scx_rig::Land::Unsupported(w) => Land::Unsupported(w),
        scx_rig::Land::Failed(w) => Land::Failed(w),
        scx_rig::Land::Input(w) => Land::Input(w),
    })
}

fn scx_volume(b: &Brep) -> Result<f64, String> {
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

fn landed(e: &InsertError) -> Land {
    use scx_blend::PlanError;
    // a two-end-face pass's refusal (row BL14h) lands as its own cause
    if let InsertError::EndFaces { cause, .. } = e {
        return landed(cause);
    }
    let detail = match e {
        InsertError::Plan(PlanError::Trace { cause, .. } | PlanError::Read { cause, .. }) => {
            format!(" {} ({cause})", cause.name())
        }
        InsertError::Plan(PlanError::IntoThePart { fits, .. }) => format!(" fits {fits:.7}"),
        InsertError::Geom {
            cause:
                scx_blend::GeomError::PastSideEdge { fits, .. }
                | scx_blend::GeomError::OverflowsSideEdge { fits, .. }
                | scx_blend::GeomError::PassesOverEndFace { fits, .. },
            ..
        } => format!(" fits {fits:.7}"),
        InsertError::Corner { kind, .. } => format!(" {kind:?}"),
        InsertError::Unrolled { why, .. } => {
            format!(
                " {}",
                format!("{why:?}")
                    .split([' ', '{', '('])
                    .next()
                    .unwrap_or("")
            )
        }
        _ => String::new(),
    };
    let named = |e: &InsertError| match e.row() {
        Some(r) => format!("{r}: {}{detail}", e.name()),
        None => format!("{}{detail}", e.name()),
    };
    match e {
        // a setback with no corner to set back: the caller's argument, refused (PF1372)
        InsertError::ViaSetback {
            why: scx_blend::SetbackWhy::AtEnd,
            ..
        } => Land::Refused(format!("{}: AtEnd", e.name())),
        InsertError::ViaSetback { why, .. } => Land::Setback(format!("{why:?}")),
        InsertError::Crowded { .. } => Land::Setback(named(e)),
        _ => match e.kind() {
            ErrorKind::Unsupported => Land::Unsupported(named(e)),
            ErrorKind::Refused => Land::Refused(named(e)),
            _ => Land::Failed(named(e)),
        },
    }
}

fn scx_run(c: &Call) -> Land {
    if c.op == "blend_setback_open" {
        return scx_opened(c);
    }
    let land = scx_built_from(c, |body, changes, work, asks, cx, input| {
        boundaries::look_from(&body, input, changes);
        let contract = keeps_contract(&body, input, cx)
            .and_then(|()| forward::check(&body, one_size(asks), ZONE_DEFAULT));
        Land::Built {
            volume: scx_volume(&body),
            contract,
            work,
            owed: sampled::owed(&body),
        }
    });
    land.unwrap_or_else(|l| l)
}

/// A `blend_setback_open` call as scx runs it: `scx_blend::blend_open` of the rig's asks, the
/// sheet's area and its holes (row PF1674).
fn scx_opened(c: &Call) -> Land {
    let o = match open(&c.record) {
        Ok(o) => o,
        Err(w) => return Land::Input(w),
    };
    let (asks, opts) = match asks(c, &o) {
        Ok(x) => x,
        Err(l) => return l,
    };
    let doc = Document::default();
    let settings = crate::proofs::settings(BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match scx_blend::blend_open(&o.body, &asks, &opts, &mut cx) {
        Ok(b) => {
            boundaries::look_from(&b.done.body, &o.body, &b.done.changes);
            Land::Opened {
                area: scx_area(&b.done.body),
                holes: b.holes.len(),
                work: b.done.report.work,
                owed: sampled::owed(&b.done.body),
            }
        }
        Err(OpenError::Blend(e)) => landed(&e),
        Err(e) => {
            let why = format!("blend_open {e:?}");
            match e.kind() {
                ErrorKind::Unsupported => Land::Unsupported(why),
                ErrorKind::Refused => Land::Refused(why),
                _ => Land::Failed(why),
            }
        }
    }
}

/// Whether `body` keeps the contract its input `input` held (PF1370): a solid's blend is a
/// solid ([`scx_check::contract`]); a sheet's (an input with no solid region, as the pin's
/// open tubes, core#3429) is a sheet that checks clean ([`scx_check::check`], the pin's
/// `check_brep` at level 2 in its tests), never refused for bounding no material.
fn keeps_contract(body: &Brep, input: &Brep, cx: &mut Cx) -> Result<(), String> {
    if input.regions().any(|r| r.is_solid()) {
        return scx_check::contract(body, cx, scx_check::Contacts::Refused)
            .map(|_| ())
            .map_err(|e| format!("{e:?}"));
    }
    // The sheet's Full check runs under Prove whatever the operation's proofs, so the dual-mode
    // gate proves every gap a Defer build recorded Deferred instead of taking it as stated
    // (row PF3242: a Defer check is clean only among what it checked).
    let settings = cx.settings.with_proofs(scx_brep::op::Proofs::Prove);
    let mut prove = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
    match scx_check::check(body, &mut prove, scx_check::Scope::Full) {
        Ok(f) if f.class == scx_check::Class::Sheet && f.is_clean() => Ok(()),
        Ok(f) if f.class == scx_check::Class::Sheet => Err(format!(
            "sheet findings {:?} undecided {:?}",
            f.list, f.undecided
        )),
        Ok(f) => Err(format!("a sheet's blend is {}", f.class.name())),
        Err(e) => Err(format!("check {e:?}")),
    }
}

/// What `read` makes of the body scx builds of `c`, the work it took, the call's asks and the
/// input body, or how the call lands without a body.
fn scx_built<T>(
    c: &Call,
    read: impl FnOnce(Brep, u64, &[BlendAsk], &mut Cx, &Brep) -> T,
) -> Result<T, Land> {
    scx_built_from(c, |body, _, work, asks, cx, input| {
        read(body, work, asks, cx, input)
    })
}

/// [`scx_built`], handing `read` the operation's changes too.
fn scx_built_from<T>(
    c: &Call,
    read: impl FnOnce(Brep, &Changes, u64, &[BlendAsk], &mut Cx, &Brep) -> T,
) -> Result<T, Land> {
    let o = open(&c.record).map_err(Land::Input)?;
    let (asks, opts) = asks(c, &o)?;
    let doc = Document::default();
    let settings = crate::proofs::settings(BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match scx_blend::blend_with(&o.body, &asks, &opts, &mut cx) {
        Ok(b) => Ok(read(
            b.done.body,
            &b.done.changes,
            b.done.report.work,
            &asks,
            &mut cx,
            &o.body,
        )),
        Err(e) => Err(landed(&e)),
    }
}

/// The one ball radius every ask shares, for [`forward::check`].
fn one_size(asks: &[BlendAsk]) -> Option<f64> {
    let r = asks.first()?.size.scale().mm();
    asks.iter().all(|a| a.size.scale().mm() == r).then_some(r)
}

// ---------------------------------------------------------------------------------------
// The pin (87 QK5, 80 QK10): the pin's landings are recorded in `fillets_pin.txt` by the
// recorder package (`scx-pin-record`), which builds this file with `cfg(scx_pin_recorder)`;
// the test reads them back and never calls the pin.

// pin driver: begin

#[cfg(scx_pin_recorder)]
fn pin_run(c: &Call) -> Land {
    use ops::blend::{
        Blend, BlendOptions as PinOptions, ChamferSecond, Corners, SetBack as PinSetBack, Turn,
    };
    let record: solidcore_record::brep::Brep = match serde_json::from_value(c.record.clone()) {
        Ok(r) => r,
        Err(e) => return Land::Input(format!("record: {e}")),
    };
    let (body, order) = match ops::Body::from_record(&record, c.trusted) {
        Ok(x) => x,
        Err(e) => return Land::Input(format!("from_record: {e}")),
    };
    let p = &c.params;
    let sel = if c.op == "fillet_variable" {
        &p["edge"]
    } else {
        &p["edges"]
    };
    let edges = match picks(sel) {
        Ok(e) => e,
        Err(w) => return Land::Input(w),
    };
    // As the pin's own driver (solidcore-ops tests/kernel_cases.rs) reads a call: a missing or
    // unknown parameter is bad replay data, never a refusal. Sizes that are neither one nor one
    // per pick, and a size or setback out of range, are the pin's Error::Argument, as its
    // `blend` gives them (its test `arguments_are_checked_before_the_kernel`), checked before a
    // repeated pick is dropped, as SolidCraft's picker does (row PF1666).
    let bad = |what: &str| Land::Input(format!("{}: {what}", c.op));
    let kind = || match p["kind"].as_str() {
        Some("round") => Ok(Blend::Round),
        Some("curvature") => Ok(Blend::Curvature),
        Some("chord") => Ok(Blend::Chord),
        Some("chamfer") => Ok(Blend::Chamfer),
        _ => Err(bad("kind")),
    };
    let out_of_range = |x: &f64| !x.is_finite() || *x <= 0.0 || *x > ops::blend::MAX_SIZE;
    // a captured size that was not finite is `null` (JSON has no NaN; serde_json writes it so)
    let lengths = |v: &Json| -> Option<Vec<f64>> {
        v.as_array()?
            .iter()
            .map(|x| {
                if x.is_null() {
                    Some(f64::NAN)
                } else {
                    x.as_f64()
                }
            })
            .collect()
    };
    let r: Result<(), String> = match c.op.as_str() {
        "blend_dropping" => {
            // a trace older than SolidCraft's turn names none: its rounds turned mitred
            let turn = match p.get("turn").map(Json::as_str) {
                None | Some(Some("mitre")) => Turn::Mitre,
                Some(Some("swept")) => Turn::Swept,
                Some(Some("auto")) => Turn::Auto,
                Some(_) => return bad("turn"),
            };
            let kind = match kind() {
                Ok(k) => k,
                Err(l) => return l,
            };
            let Some(sizes) = lengths(&p["sizes"]) else {
                return bad("sizes");
            };
            let one = sizes.len() == 1;
            if !(one || sizes.len() == edges.len()) || sizes.iter().any(out_of_range) {
                Err(ops::Error::Argument.to_string())
            } else {
                let (mut u, mut each) = (Vec::new(), Vec::new());
                for (i, e) in edges.iter().enumerate() {
                    if !u.contains(e) {
                        u.push(*e);
                        each.push(sizes[if one { 0 } else { i }]);
                    }
                }
                ops::blend::blend_ordered(
                    &body,
                    &order,
                    kind,
                    &u,
                    &each,
                    &[],
                    Corners::Filled,
                    PinOptions {
                        turn,
                        ..PinOptions::default()
                    },
                )
                .map(|_| ())
                .map_err(|e| e.to_string())
            }
        }
        // `blend_setback_open` is not one of the pin driver's ops (its PORTED list: it lands
        // unported there); the pin's API runs it as `blend_setback` with `Corners::Open`, the
        // app's call (row PF1674)
        "blend_setback" | "blend_setback_open" => {
            let open = c.op == "blend_setback_open";
            let kind = match kind() {
                Ok(k) => k,
                Err(l) => return l,
            };
            let corners = match picks(&p["corners"]) {
                Ok(v) => v,
                Err(w) => return Land::Input(w),
            };
            let Some(sizes) = lengths(&p["sizes"]) else {
                return bad("sizes");
            };
            let Some(distances) = lengths(&p["setbacks"]) else {
                return bad("setbacks");
            };
            if distances.len() != corners.len() {
                return bad("setbacks must match their picks");
            }
            let one = sizes.len() == 1;
            if !(one || sizes.len() == edges.len())
                || sizes.iter().chain(&distances).any(out_of_range)
            {
                Err(ops::Error::Argument.to_string())
            } else {
                let (mut u, mut each) = (Vec::new(), Vec::new());
                for (i, e) in edges.iter().enumerate() {
                    if !u.contains(e) {
                        u.push(*e);
                        each.push(sizes[if one { 0 } else { i }]);
                    }
                }
                let mut setbacks: Vec<PinSetBack> = Vec::new();
                for (vertex, distance) in corners.into_iter().zip(distances) {
                    if !setbacks.iter().any(|s| s.vertex == vertex) {
                        setbacks.push(PinSetBack { vertex, distance });
                    }
                }
                let r = ops::blend::blend_ordered(
                    &body,
                    &order,
                    kind,
                    &u,
                    &each,
                    &setbacks,
                    if open { Corners::Open } else { Corners::Filled },
                    PinOptions {
                        turn: Turn::Mitre,
                        ..PinOptions::default()
                    },
                );
                if open {
                    return match r {
                        Ok(b) => Land::Opened {
                            area: body.area(ACCURACY).map_err(|e| e.to_string()),
                            holes: b.holes.len(),
                            work: 0,
                            owed: None,
                        },
                        Err(e) => pin_refusal(e.to_string()),
                    };
                }
                r.map(|_| ()).map_err(|e| e.to_string())
            }
        }
        "chamfer_sides" => {
            let Some(d) = p["distance"].as_f64() else {
                return bad("distance");
            };
            let Some(dir) = point(&p["first"]) else {
                return bad("first");
            };
            let second = match (
                p["second"]["distance"].as_f64(),
                p["second"]["angle"].as_f64(),
            ) {
                (Some(s), None) => ChamferSecond::Distance(s),
                (None, Some(a)) => ChamferSecond::Angle(a),
                _ => return bad("second"),
            };
            let mut along = Vec::new();
            for &e in &edges {
                match ops::blend::edge_faces_along_ordered(&body, &order, e, dir) {
                    Ok([(a, da), (b, db)]) => along.push(if da >= db { a } else { b }),
                    // the pin's driver stops the case here: no answer of the kernel's
                    Err(x) => return Land::Failed(format!("chamfer face query: {x}")),
                }
            }
            ops::blend::chamfer_sides_ordered(&body, &order, &edges, &along, d, second)
                .map_err(|e| e.to_string())
        }
        "fillet_variable" => {
            let &[edge] = edges.as_slice() else {
                return bad("exactly one edge pick required");
            };
            if edge >= order.edges.len() {
                return bad("pick outside record order");
            }
            let Some(start) = point(&p["start"]) else {
                return bad("start");
            };
            let Some(degree) = p["degree"].as_u64().and_then(|d| usize::try_from(d).ok()) else {
                return bad("degree");
            };
            let Some(knots) = numbers(&p["knots"]) else {
                return bad("knots");
            };
            let Some(radii) = numbers(&p["radii"]) else {
                return bad("radii");
            };
            ops::blend::fillet_variable_ordered(&body, &order, edge, start, degree, &knots, &radii)
                .map_err(|e| e.to_string())
        }
        op => return Land::Input(format!("op {op}")),
    };
    match r {
        Ok(()) => Land::Built {
            volume: body.volume(ACCURACY).map_err(|e| e.to_string()),
            contract: Ok(()),
            work: 0,
            owed: None,
        },
        Err(e) => pin_refusal(e),
    }
}

/// The pin's error text as a landing.
#[cfg(scx_pin_recorder)]
fn pin_refusal(e: String) -> Land {
    if e.contains("nsupported") || e.contains("not ported") {
        Land::Unsupported(e)
    } else {
        Land::Refused(e)
    }
}

/// The record of the pin's landings, and the sources of its driver.
const PIN_RECORD: &str = "fillets_pin.txt";
const PIN_DRIVERS: [&str; 1] = ["t_fillets.rs"];

fn pin_key(c: &Call) -> String {
    format!("{}#{}", c.case, c.index)
}

/// What the pin is given for a call: its op, params and record, and the record's trust.
fn pin_inputs(c: &Call) -> u64 {
    pin_cache::hash(&format!("{} {} {} {}", c.op, c.params, c.trusted, c.record))
}

#[cfg(scx_pin_recorder)]
fn enc_land(l: &Land) -> String {
    fn word(e: &mut Enc, w: &str, t: &str) {
        e.w(w);
        e.s(t);
    }
    let mut e = Enc::default();
    match l {
        Land::Built {
            volume, contract, ..
        } => {
            e.w("built");
            match volume {
                Ok(v) => {
                    e.w("ok");
                    e.f(*v);
                }
                Err(w) => {
                    e.w("err");
                    e.s(w);
                }
            }
            match contract {
                Ok(()) => e.w("ok"),
                Err(w) => {
                    e.w("err");
                    e.s(w);
                }
            }
        }
        Land::Opened { area, holes, .. } => {
            e.w("opened");
            match area {
                Ok(a) => {
                    e.w("ok");
                    e.f(*a);
                }
                Err(w) => {
                    e.w("err");
                    e.s(w);
                }
            }
            e.w(&holes.to_string());
        }
        Land::Setback(w) => word(&mut e, "setback", w),
        Land::Unsupported(w) => word(&mut e, "unsupported", w),
        Land::Refused(w) => word(&mut e, "refused", w),
        Land::Failed(w) => word(&mut e, "failed", w),
        Land::Input(w) => word(&mut e, "input", w),
    }
    e.0
}

/// The pin's landing read back (its work is always 0 and it owes nothing).
fn dec_land(d: &mut Dec<'_>) -> Result<Land, String> {
    Ok(match d.w()?.as_str() {
        "built" => {
            let volume = match d.w()?.as_str() {
                "ok" => Ok(d.f()?),
                _ => Err(d.s()?),
            };
            let contract = match d.w()?.as_str() {
                "ok" => Ok(()),
                _ => Err(d.s()?),
            };
            Land::Built {
                volume,
                contract,
                work: 0,
                owed: None,
            }
        }
        "opened" => {
            let area = match d.w()?.as_str() {
                "ok" => Ok(d.f()?),
                _ => Err(d.s()?),
            };
            let holes = d.w()?.parse().map_err(|e| format!("holes: {e}"))?;
            Land::Opened {
                area,
                holes,
                work: 0,
                owed: None,
            }
        }
        "setback" => Land::Setback(d.s()?),
        "unsupported" => Land::Unsupported(d.s()?),
        "refused" => Land::Refused(d.s()?),
        "failed" => Land::Failed(d.s()?),
        "input" => Land::Input(d.s()?),
        w => return Err(format!("`{w}` is not a landing")),
    })
}

/// Records the pin's landing on every call (the recorder's `fillets`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let cs = calls();
    let pins = Pins::open("fillets", PIN_RECORD, &PIN_DRIVERS);
    pin_cache::par(
        &cs,
        || {
            ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
                .unwrap();
        },
        |c| {
            pins.record(
                &pin_key(c),
                pin_inputs(c),
                || guarded(|| pin_run(c)),
                enc_land,
            )
        },
    );
    pins.finish();
}
// pin driver: end

/// A corpus run beside the rig's ([`calls`]): its calls, the record of the pin's landings on
/// them and its count file. Each is gated by [`side_progress`] and recorded by [`record_side`],
/// with the corpus's driver ([`record`]'s).
struct Side {
    /// The recorder's name for it, and the record's.
    name: &'static str,
    pin_record: &'static str,
    /// The count file, its path (for the bless) and its blessed text.
    count_file: &'static str,
    count: &'static str,
    /// The outcome table's name, in the test's temporary directory.
    outcomes: &'static str,
    calls: fn() -> Vec<Call>,
}

/// The pin's own blend tests' captured calls ([`pt_corpus`]).
// PF2280: pt-070317a705827738#0 is recorded as refused blend_too_large though the pin builds it
// and scx built it before 184673b47 (LSS21-1, scx-ssi rim_touch): a regression, to be restored.
const PT: Side = Side {
    name: "fillets_pin_tests",
    pin_record: "fillets_pin_tests_pin.txt",
    count_file: concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/diff/fillets_pin_tests_count.txt"
    ),
    count: include_str!("fillets_pin_tests_count.txt"),
    outcomes: "fillets_pin_tests_outcomes.txt",
    calls: pt_calls,
};

/// blend-track's issue stand-ins ([`bt_corpus`]).
const BT: Side = Side {
    name: "fillets_bt",
    pin_record: "fillets_bt_pin.txt",
    count_file: concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/diff/fillets_bt_count.txt"
    ),
    count: include_str!("fillets_bt_count.txt"),
    outcomes: "fillets_bt_outcomes.txt",
    calls: bt_calls,
};

/// Records the pin's landing on every captured pin-test call (the recorder's
/// `fillets_pin_tests`).
#[cfg(scx_pin_recorder)]
pub fn record_pin_tests() {
    record_side(&PT);
}

/// Records the pin's landing on every blend-track stand-in call (the recorder's `fillets_bt`).
#[cfg(scx_pin_recorder)]
pub fn record_bt() {
    record_side(&BT);
}

/// Records the pin's landing on every call of `side`, as [`record`] does the corpus's.
#[cfg(scx_pin_recorder)]
fn record_side(side: &Side) {
    let cs = (side.calls)();
    if cs.is_empty() {
        return;
    }
    let pins = Pins::open(side.name, side.pin_record, &PIN_DRIVERS);
    pin_cache::par(
        &cs,
        || {
            ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
                .unwrap();
        },
        |c| {
            pins.record(
                &pin_key(c),
                pin_inputs(c),
                || guarded(|| pin_run(c)),
                enc_land,
            )
        },
    );
    pins.finish();
}

// ---------------------------------------------------------------------------------------
// The run

struct Row {
    key: String,
    scx: Land,
    pin: Land,
    verdict: Verdict,
    pin_verdict: Verdict,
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

/// A line of the run's progress, written as it happens, so a run stopped short still shows
/// how far it got.
fn live(line: &str) {
    use std::io::Write as _;
    static FILE: Mutex<Option<std::fs::File>> = Mutex::new(None);
    let mut f = FILE.lock().unwrap();
    if f.is_none() {
        *f = std::fs::File::create(
            Path::new(option_env!("CARGO_TARGET_TMPDIR").unwrap_or(env!("OUT_DIR")))
                .join("fillets_live.txt"),
        )
        .ok();
    }
    if let Some(f) = f.as_mut() {
        let _ = writeln!(f, "{line}");
    }
}

fn run_all(cs: &[Call]) -> Vec<Row> {
    run_all_in(cs, "fillets", PIN_RECORD)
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
                        let key = format!("{}#{}", c.case, c.index);
                        live(&format!("start {key}"));
                        boundaries::enter(name, &key);
                        let scx = match HANGS.iter().find(|(k, _)| *k == key) {
                            Some((_, why)) => Land::Failed((*why).to_owned()),
                            None => guarded(|| scx_run(c)),
                        };
                        live(&format!("scx {key} {}", scx.category()));
                        let pin = pins.answer(&pin_key(c), pin_inputs(c), dec_land);
                        let row = Row {
                            key,
                            verdict: judged(c, &scx, &pin),
                            pin_verdict: verdict(c, &pin),
                            scx,
                            pin,
                        };
                        live(&row_line(&row));
                        rows.lock().unwrap()[i] = Some(row);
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

fn row_line(r: &Row) -> String {
    format!(
        "{}\tscx {} [{}] {}\tpin {} [{}] {}",
        r.key,
        r.scx.category(),
        verdict_name(r.verdict),
        r.scx.why(),
        r.pin.category(),
        verdict_name(r.pin_verdict),
        r.pin.why()
    )
}

/// The cause a count line carries: scx's name for a call it does not build, `-` for a build.
fn cause(l: &Land) -> String {
    match l {
        Land::Built { owed: Some(o), .. } | Land::Opened { owed: Some(o), .. } => {
            format!("owed={o}")
        }
        Land::Built { .. } | Land::Opened { .. } => "-".into(),
        l => l.why(),
    }
}

fn verdict_name(v: Verdict) -> &'static str {
    match v {
        Verdict::Met => "truth",
        Verdict::Missed => "MISSED",
        Verdict::None => "-",
        Verdict::Ambiguous => "ambiguous",
        Verdict::Sampled => "sampled",
    }
}

/// The call with every length in its parameters times `s` (directions, angles, knots and
/// picks unchanged).
fn scaled(c: &Call, s: f64) -> Call {
    let mut params = c.params.clone();
    let times = |v: &mut Json| {
        if let Some(x) = v.as_f64() {
            *v = Json::from(x * s);
        } else if let Some(a) = v.as_array_mut() {
            for x in a {
                if let Some(y) = x.as_f64() {
                    *x = Json::from(y * s);
                }
            }
        }
    };
    for key in ["sizes", "setbacks", "distance", "radii"] {
        if let Some(v) = params.get_mut(key) {
            times(v);
        }
    }
    if let Some(v) = params.get_mut("second").and_then(|x| x.get_mut("distance")) {
        times(v);
    }
    Call {
        case: c.case.clone(),
        index: c.index,
        op: c.op.clone(),
        params,
        record: c.record.clone(),
        trusted: c.trusted,
        truth: None,
        refusal_expected: c.refusal_expected,
        refusal_accepted: c.refusal_accepted.clone(),
    }
}

/// Transformed variants that fail today, each with its cause and proposed row (research 74
/// MR1).
const VARIANTS_KNOWN: &[relations::Known] = &[
    relations::Known {
        case: "report-fillet-edge-tangent-at-one-end-into-cylinder#3 far",
        cause: "the rib from the tangent end is not found on the far copy (`blend_rib`) where the result in place builds: a case first built by PF840, whose first round ends in a fitted arc",
        row: "PF843",
    },
    relations::Known {
        case: "report-peg-front-round-r1-5-then-concave-round-r3#3 far",
        cause: "the rib from the tangent end is not found on the far copy (`blend_rib`) where the result in place builds: a case first built by PF840, whose first round ends in a fitted arc",
        row: "PF843",
    },
    relations::Known {
        case: "report-peg-front-round-then-concave-round-r2#3 far",
        cause: "the rib from the tangent end is not found on the far copy (`blend_rib`) where the result in place builds: a case first built by PF840, whose first round ends in a fitted arc",
        row: "PF843",
    },
    relations::Known {
        case: "cov-fillet-exact-oblique-plane-cone-rim-r1-5#3 far",
        cause: "the far result's volume estimate gives up (`StepControl`) on a cone face trimmed by an `OnChart` pcurve: its 3-D curve is evaluated in the world, so the pcurve's derivative rounds at the distance, which the integrator's rounding model does not count (74 MR1t as built)",
        row: "MR1t",
    },
    relations::Known {
        case: "cov-fillet-section-curvature-pipe-on-plate-r2#3 far",
        cause: "the far result's volume estimate gives up (`StepControl`) on a cylinder face trimmed by an `OnChart` pcurve: its 3-D curve is evaluated in the world, so the pcurve's derivative rounds at the distance, which the integrator's rounding model does not count (74 MR1t as built)",
        row: "MR1t",
    },
    relations::Known {
        case: "every-hole-top-rim-r1-curvature#3 far",
        cause: "the far result's volume estimate gives up (`StepControl`) on a cylinder face trimmed by an `OnChart` pcurve: its 3-D curve is evaluated in the world, so the pcurve's derivative rounds at the distance, which the integrator's rounding model does not count (74 MR1t as built)",
        row: "MR1t",
    },
    relations::Known {
        case: "cov-junction-tee-oblique-round#3 far",
        cause: "the far copy's trace is smooth since MR1s, but a rail of its blend net has no certified span bound (`blend_unbounded`) where the result in place builds and is proved valid",
        row: "MR1s",
    },
    relations::Known {
        case: "1667-fillet-rim-line-beside-quarter-turns#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "1667-fillet-rim-line-beside-quarter-turns#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "2719-chamfer-as-wide-as-corner-round#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "2893-chamfer-two-distances-across-the-whole-top-is-a-cone#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "5236-fillet-cylinder-end-with-its-own-radius#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "5236-fillet-cylinder-end-with-its-own-radius#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "851-fillet-top-front-then-front-left-upright#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "851-fillet-top-front-then-front-left-upright#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "every-fillet-after-fillet-front-then-vertical-r2#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "every-fillet-after-fillet-front-then-vertical-r2#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "every-fillet-after-fillet-vertical-then-front-r2#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "every-fillet-after-fillet-vertical-then-front-r2#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "report-fillet-corner-after-round-running-into-cylinder#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "report-fillet-corner-after-round-running-into-cylinder#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "report-fillet-corner-after-round-running-into-cylinder-solver-residues#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "report-fillet-corner-after-round-running-into-cylinder-solver-residues#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "cov-junction-tee-oblique-unequal-round#3 far",
        cause: "the far copy's trace is smooth since MR1s, but a rail of its blend net has no certified span bound (`blend_unbounded`) where the result in place builds and is proved valid",
        row: "MR1s",
    },
    relations::Known {
        case: "cov-junction-tee-equal-round#3 mirrored",
        cause: "the mirrored copy's cylinder face, trimmed by rational NURBS pcurves seen through its chart, exhausts the volume rule's pieces near u = pi (mass `StepControl`) where the result in place builds: the `OnChart` trim cause of MR1t, on main too",
        row: "MR2a",
    },
    relations::Known {
        case: "cov-junction-tee-equal-round#3 scaled x0.3",
        cause: "the scaled x0.3 copy's cylinder face, trimmed by rational NURBS pcurves seen through its chart, exhausts the volume rule's pieces near u = pi (mass `StepControl`) where the result in place builds: the `OnChart` trim cause of MR1t, on main too",
        row: "MR2a",
    },
    relations::Known {
        case: "cov-junction-tee-equal-round#3 scaled x3",
        cause: "the scaled x3 copy's cylinder face, trimmed by rational NURBS pcurves seen through its chart, exhausts the volume rule's pieces near u = pi (mass `StepControl`) where the result in place builds: the `OnChart` trim cause of MR1t, on main too",
        row: "MR2a",
    },
    relations::Known {
        case: "cov-junction-tee-equal-round#3 turned",
        cause: "the turned copy's cylinder face, trimmed by rational NURBS pcurves seen through its chart, exhausts the volume rule's pieces near u = pi (mass `StepControl`) where the result in place builds: the `OnChart` trim cause of MR1t, on main too",
        row: "MR2a",
    },
    relations::Known {
        case: "cov-junction-tee-equal-round#3 far",
        cause: "the far copy's trace plan stalls along an edge (`trace_stalled`, step at 1.8e-19) where the result in place builds, on main too",
        row: "MR2a",
    },
    relations::Known {
        case: "cov-junction-tee-offset-round#3 far",
        cause: "the far result's volume estimate gives up (`StepControl`) on a cylinder face trimmed by rational `OnChart` NURBS pcurves, the MR1t cause; on main the far copy refuses `blend_unbounded` before it (74 MR2a as built)",
        row: "MR2a",
    },
    relations::Known {
        case: "cov-junction-tee-unequal-round#3 far",
        cause: "the far copy's trace is smooth since MR1s, but a rail of its blend net has no certified span bound (`blend_unbounded`) where the result in place builds and is proved valid",
        row: "MR1s",
    },
];

/// One call on the transformed copies of its body.
fn variants(c: &Call, maps: &[relations::Map]) -> Vec<(String, relations::Outcome)> {
    let key = format!("{}#{}", c.case, c.index);
    let Ok(o) = open(&c.record) else {
        return Vec::new();
    };
    let blend = |body: &Brep, m: &relations::Map| -> Result<Brep, String> {
        let (asks, opts) = asks(&scaled(c, m.scale), &o).map_err(|l| l.why())?;
        let doc = Document::default();
        let settings = crate::proofs::settings(BUDGET);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_blend::blend_with(body, &asks, &opts, &mut cx)
            .map(|b| b.done.body)
            .map_err(|e| landed(&e).why())
    };
    maps.iter()
        .map(|m| {
            let out = catch_unwind(AssertUnwindSafe(|| {
                relations::equivariant(&o.body, m, blend)
            }))
            .unwrap_or_else(|_| relations::Outcome::Broken("panicked".into()));
            (format!("{key} {}", m.name), out)
        })
        .collect()
}

#[test]
#[ignore = "wide sweep (research 74 MR1): CI's slow tier"]
fn wide_fillets_corpus_transformed() {
    let base = calls();
    let maps = relations::wide_maps();
    let next = AtomicUsize::new(0);
    let built = AtomicUsize::new(0);
    let found: Mutex<Vec<(String, relations::Outcome)>> = Mutex::new(Vec::new());
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get());
    std::thread::scope(|s| {
        for _ in 0..workers {
            std::thread::Builder::new()
                .stack_size(256 << 20)
                .spawn_scoped(s, || {
                    while let Some(c) = base.get(next.fetch_add(1, Ordering::Relaxed)) {
                        let key = format!("{}#{}", c.case, c.index);
                        if HANGS.iter().any(|(k, _)| *k == key)
                            || guarded(|| scx_run(c)).category() != "built"
                        {
                            continue;
                        }
                        built.fetch_add(1, Ordering::Relaxed);
                        let v = variants(c, &maps);
                        found.lock().unwrap().extend(v);
                    }
                })
                .unwrap();
        }
    });
    let mut found = found.into_inner().unwrap();
    found.sort_by(|a, b| a.0.cmp(&b.0));
    let mut sweep = relations::Sweep::default();
    for (label, out) in found {
        sweep.case(VARIANTS_KNOWN, &label, || out);
    }
    let report = sweep.report(&format!(
        "fillets corpus, {} built calls transformed",
        built.into_inner()
    ));
    eprintln!("{report}");
    assert!(sweep.clean(), "{report}");
}

/// The peg's front top edge and its concave arc rounded one after the other, either first,
/// on the recorded bodies, whose first round ends in an arc fitted 2e-4 rad off at the joint
/// (row PF840). The volumes are an independent quadrature's: the peg with its first round,
/// and the second round's fill or cut integrated in columns, outside scx. Rounded concave
/// arc first, the front's net is the pin's sampled fit next to its vanishing end. Concave arc
/// first, the front round's rail crosses onto the first round before the turned joint at the
/// arc's end, and the two rounds meet in one section there, on the first round's edge's centre
/// curve run on past the joint (row PF3332, the pin's `join::rolled_sides`): one face fewer
/// than with a roll-on piece, the pin's 10 faces. Front first, the roll-on piece stays (row
/// `BL47b`, PF842).
#[test]
fn the_peg_s_rounds_in_turn_run_on_over_a_fitted_end_arc() {
    let cs = calls();
    let (rolled, joined) = ((11, 26, 16), (10, 23, 14));
    for (case, truth, want) in [
        (
            "report-peg-front-round-then-concave-round-r2",
            9_399.383_265_9,
            rolled,
        ),
        (
            "report-fillet-edge-tangent-at-one-end-into-cylinder",
            9_399.383_265_9,
            rolled,
        ),
        (
            "report-peg-front-round-r1-5-then-concave-round-r3",
            9_432.862_229_5,
            rolled,
        ),
        (
            "report-peg-concave-round-then-front-round-r2",
            9_404.789_811_5,
            joined,
        ),
        (
            "report-peg-concave-round-r3-then-front-round-r1-5",
            9_440.033_708_5,
            joined,
        ),
    ] {
        let c = cs.iter().find(|c| c.case == case && c.index == 3).unwrap();
        let o = open(&c.record).unwrap();
        let (asks, opts) = asks(c, &o).map_err(|l| l.why()).unwrap();
        let doc = Document::default();
        let settings = crate::proofs::settings(BUDGET);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
            .unwrap()
            .done
            .body;
        let v = scx_volume(&b).unwrap();
        assert!((v - truth).abs() < 1.0e-5, "{case}: {v}");
        assert_eq!(
            (b.faces().len(), b.edges().len(), b.vertices().count()),
            want,
            "{case}"
        );
    }
}

/// Row PF2333: in `23831-round-fold-and-cove-chain-meet-where-the-cove-is-split` the slope's
/// edge (a fitted spline, the step's plane on the cove) runs on into the line above it,
/// turned 5.7e-8 rad at their vertex, and its round's rail leaves the cove for the wall just
/// past that vertex. The pin joins the two edges' curves into one spine
/// (`create_smooth_edge_sequence`) and its Join is where that rail crosses (`RailXEdgeuse`):
/// the slope's round runs on to there, the line's starts there, one Blend face each, 20 faces,
/// 48 edges, 30 vertices (pin ba1011fe0d, 12-08). scx joins the two spines there too and gives
/// the pin's counts; the volume is within the case's truth span (33225.6523923, half the span
/// of where the three rounds meet without a corner blend, 0.038).
#[test]
fn the_slope_round_runs_on_along_the_line_to_where_its_rail_leaves_the_cove() {
    let cs = calls();
    let c = cs
        .iter()
        .find(|c| {
            c.case == "23831-round-fold-and-cove-chain-meet-where-the-cove-is-split" && c.index == 8
        })
        .unwrap();
    let o = open(&c.record).unwrap();
    let (asks, opts) = asks(c, &o).map_err(|l| l.why()).unwrap();
    let doc = Document::default();
    let settings = crate::proofs::settings(BUDGET);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
        .unwrap()
        .done
        .body;
    let v = scx_volume(&b).unwrap();
    assert!((v - 33_225.652_392_3).abs() <= 0.038, "{v}");
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().count()),
        (20, 48, 30)
    );
}

/// Row PF966: 4365's two continuation edges (the top's side wall carried down the boss's
/// cylinder at (18, 40), and the block's corner arc's cylinder on the boss's at (4, 38)) are
/// rulings of both their faces' surfaces. They are the exact straight segment, not a march
/// owing `RibTrace`.
#[test]
fn continuation_edges_on_rulings_are_exact_lines() {
    let cs = calls();
    let c = cs
        .iter()
        .find(|c| c.case == "4365-fillet-top-outline-chain-ending-at-boss" && c.index == 3)
        .unwrap();
    let o = open(&c.record).unwrap();
    let (asks, opts) = asks(c, &o).map_err(|l| l.why()).unwrap();
    let doc = Document::default();
    let settings = crate::proofs::settings(BUDGET);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
        .unwrap()
        .done
        .body;
    for (x, y) in [(18.0, 40.0), (4.0, 38.0)] {
        let (top, low) = (Point3::new(x, y, 10.0), Point3::new(x, y, 8.0));
        let at = |p: Point3, q: Point3| (p - q).length() <= 1e-6;
        let e = b
            .edges()
            .find(|e| {
                let [v, w] = e.ends().map(|v| b.vertex(v).unwrap().point());
                (at(v, top) && at(w, low)) || (at(v, low) && at(w, top))
            })
            .unwrap_or_else(|| panic!("the edge at ({x}, {y})"));
        let scx_brep::EdgeShape::Curve { curve, .. } = e.shape() else {
            panic!("({x}, {y}) collapsed");
        };
        assert!(
            matches!(curve, scx_curve::Curve::Line(_)),
            "({x}, {y}): {curve:?}"
        );
        assert!(
            !e.accuracy()
                .is_some_and(|r| matches!(r.basis, scx_num::cert::Basis::Sampled { .. })),
            "({x}, {y}) is sampled"
        );
    }
}

#[test]
fn fillets_corpus_progress() {
    let cs = calls();
    let rows = run_all(&cs);
    let mut table = String::new();
    let mut count = String::new();
    let mut by: BTreeMap<String, usize> = BTreeMap::new();
    let mut pin_by: BTreeMap<String, usize> = BTreeMap::new();
    let mut fails = Vec::new();
    for r in &rows {
        let _ = writeln!(table, "{}", row_line(r));
        let off = differs(&r.scx, &r.pin);
        let _ = writeln!(count, "{} {}", r.key, count_line(r));
        if let Some([s, p]) = off
            && !DIFFERS.iter().chain(&KNOWN).any(|(k, _)| *k == r.key)
        {
            fails.push(format!(
                "{}: scx's volume {s:.9} is not the pin's {p:.9}, and DIFFERS has no reason: \
                 judge both against the truth first",
                r.key
            ));
        }
        *by.entry(format!("{} {}", r.scx.category(), verdict_name(r.verdict)))
            .or_default() += 1;
        *pin_by
            .entry(format!(
                "{} {}",
                r.pin.category(),
                verdict_name(r.pin_verdict)
            ))
            .or_default() += 1;
        let broken = matches!(
            &r.scx,
            Land::Built {
                contract: Err(_),
                ..
            }
        ) || (r.verdict == Verdict::Missed && r.scx.category() == "built");
        let known = KNOWN.iter().any(|(k, _)| *k == r.key);
        if let Some([s, p]) = holes_differ(&r.scx, &r.pin) {
            fails.push(format!(
                "{}: scx's open sheet has {s} holes, the pin's {p}",
                r.key
            ));
        }
        if broken && !known {
            fails.push(format!(
                "{}: built, breaks the contract or misses its truth: {}",
                r.key,
                r.scx.why()
            ));
        }
        if known && !broken {
            fails.push(format!(
                "{}: listed in KNOWN but lands {} {}: take it off the list",
                r.key,
                r.scx.category(),
                verdict_name(r.verdict)
            ));
        }
    }
    let out = Path::new(option_env!("CARGO_TARGET_TMPDIR").unwrap_or(env!("OUT_DIR")))
        .join("fillets_outcomes.txt");
    std::fs::write(&out, &table).unwrap();
    eprintln!("fillets: {} calls; scx {by:?}; pin {pin_by:?}", rows.len());
    fails.extend(boundaries::settle("fillets"));
    if std::env::var_os(BLESS).is_some() {
        super::bless::write(COUNT_FILE, &count);
        assert!(fails.is_empty(), "{}", fails.join("\n"));
        return;
    }
    let blessed: BTreeMap<&str, (&str, &str, bool, &str)> = COUNT
        .lines()
        .filter_map(|l| {
            let (key, rest) = l.split_once(' ')?;
            let mut w = rest.split(' ');
            let (cat, verdict) = (w.next()?, w.next()?);
            let off = w.next_back().is_some_and(|w| w.starts_with("differs="));
            Some((key, (cat, verdict, off, rest)))
        })
        .collect();
    for r in &rows {
        let now = rank(r.scx.category(), r.verdict);
        let was = blessed
            .get(r.key.as_str())
            .map(|(c, v, ..)| rank(c, verdict_of(v)));
        if let Some(was) = was
            && now < was
        {
            fails.push(format!(
                "{}: lands worse than {COUNT_FILE:?} records: {} {}",
                r.key,
                r.scx.category(),
                r.scx.why()
            ));
        }
        if let Some(was) = was
            && let Some((.., line)) = blessed.get(r.key.as_str())
            && super::bless::moved_at_equal_rank(line, &count_line(r), was, now)
        {
            fails.push(format!(
                "{}: lands `{}` where {COUNT_FILE:?} records another at the same rank: judge \
                 the change, then bless",
                r.key,
                count_line(r)
            ));
        }
        if let Some([s, p]) = differs(&r.scx, &r.pin)
            && blessed
                .get(r.key.as_str())
                .is_some_and(|(_, _, off, _)| !off)
        {
            fails.push(format!(
                "{}: scx's volume {s:.9} is not the pin's {p:.9}, and {COUNT_FILE:?} records no \
                 difference: run the pin and judge it before blessing",
                r.key
            ));
        }
    }
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

/// The pin's own blend tests' calls (parity table source 2), scx beside the pin's recorded
/// landing ([`side_progress`]; the cases carry no truth).
#[test]
fn pin_tests_fillets_progress() {
    side_progress(&PT);
}

/// One answer every run (PF2408): `pt-2ed1184276428415`'s march, whose stall text moved
/// between two bless runs, lands to the bit the same run after run in one process, and the
/// same on one worker as on several running it at once. (The move was a code change between
/// the blessed line and the run, PF2346's settled creeping leg, not a varying march.)
#[test]
fn a_stalled_march_lands_the_same_every_run_and_on_any_worker_count() {
    let cs = calls_in(&pt_corpus(), |n| n == "pt-2ed1184276428415");
    if cs.is_empty() {
        return;
    }
    for c in &cs {
        let first = guarded(|| scx_run(c));
        assert!(
            matches!(first, Land::Unsupported(_)),
            "{}#{} lands {} {}",
            c.case,
            c.index,
            first.category(),
            first.why()
        );
        assert_eq!(
            guarded(|| scx_run(c)),
            first,
            "{}#{} run twice",
            c.case,
            c.index
        );
        let workers = std::thread::available_parallelism().map_or(4, |n| n.get().clamp(2, 4));
        let lands: Vec<Land> = std::thread::scope(|s| {
            let runs: Vec<_> = (0..workers)
                .map(|_| {
                    std::thread::Builder::new()
                        .stack_size(256 << 20)
                        .spawn_scoped(s, || guarded(|| scx_run(c)))
                        .unwrap()
                })
                .collect();
            runs.into_iter().map(|r| r.join().unwrap()).collect()
        });
        for l in lands {
            assert_eq!(
                l, first,
                "{}#{} on {workers} workers at once",
                c.case, c.index
            );
        }
    }
}

/// blend-track's issue stand-ins, scx beside the pin's recorded landing and against each
/// case's hand-derived truth ([`side_progress`]).
#[test]
fn bt_fillets_progress() {
    side_progress(&BT);
}

/// A truth is a value within the case's tolerance or an interval, both ends in.
#[test]
fn a_truth_is_a_value_within_its_tolerance_or_an_interval() {
    let rel = serde_json::json!({ "rel": 1e-6 });
    let point = Truth::read(&serde_json::json!(1000.0), &rel).unwrap();
    assert!(point.met_by(1000.0005) && !point.met_by(1000.002));
    let span = Truth::read(&serde_json::json!([5.0, 6.5]), &Json::Null).unwrap();
    assert!(span.met_by(5.0) && span.met_by(6.5) && span.met_by(5.75));
    assert!(!span.met_by(4.999) && !span.met_by(6.501));
    // a reversed pair, a triple and a string are no truth
    for bad in [
        serde_json::json!([6.5, 5.0]),
        serde_json::json!([1.0, 2.0, 3.0]),
        serde_json::json!("1.0"),
        Json::Null,
    ] {
        assert_eq!(Truth::read(&bad, &rel), None, "{bad}");
    }
}

/// Every [`TRUTH_CALLS`] entry names a blend call of a blend-track case that holds a truth, and
/// no other call of that case does but those [`TRUTHS`] works out (the table's own check; a
/// renamed case or a moved call fails).
#[test]
fn each_truth_call_names_the_one_call_holding_its_case_s_truth() {
    let dir = bt_corpus();
    if !dir.is_dir() {
        return;
    }
    for &(name, call) in &TRUTH_CALLS {
        let cs = calls_in(&dir, |n| n == name);
        let worked: Vec<usize> = TRUTHS
            .iter()
            .filter(|(c, ..)| *c == name)
            .map(|&(_, k, ..)| k)
            .collect();
        let held: Vec<usize> = cs
            .iter()
            .filter(|c| c.truth.is_some() && !worked.contains(&c.index))
            .map(|c| c.index)
            .collect();
        assert_eq!(held, [call], "{name}");
    }
}

/// Every [`AMBIGUOUS`] case is a blend-track case with blend calls, and no [`TRUTHS`] or
/// [`TRUTH_CALLS`] entry names it; each of its calls holds the ambiguous truth.
#[test]
fn each_ambiguous_case_is_judged_by_no_truth() {
    for &(name, _) in &AMBIGUOUS {
        assert!(!TRUTHS.iter().any(|(c, ..)| *c == name), "{name}");
        assert!(!TRUTH_CALLS.iter().any(|(c, _)| *c == name), "{name}");
    }
    let dir = bt_corpus();
    if !dir.is_dir() {
        return;
    }
    for &(name, why) in &AMBIGUOUS {
        let cs = calls_in(&dir, |n| n == name);
        assert!(!cs.is_empty(), "{name}");
        for c in &cs {
            assert_eq!(c.truth, Some(Truth::Ambiguous(why)), "{name}#{}", c.index);
            let built = Land::Built {
                volume: Ok(1.0),
                contract: Ok(()),
                work: 0,
                owed: None,
            };
            assert_eq!(verdict(c, &built), Verdict::Ambiguous, "{name}#{}", c.index);
        }
    }
}

/// A side corpus's calls through scx beside the pin's recorded landings. A count line is
/// `key scx-category verdict pin=<pin's category> <cause>`: the table parity work reads.
/// It fails only when a call lands in a worse category (or verdict) than the side's count
/// file records; `SCX_BLESS_FILLETS=1` rewrites the file.
fn side_progress(side: &Side) {
    let cs = (side.calls)();
    if cs.is_empty() {
        return;
    }
    let rows = run_all_in(&cs, side.name, side.pin_record);
    let mut table = String::new();
    let mut count = String::new();
    for r in &rows {
        let _ = writeln!(table, "{}", row_line(r));
        let _ = writeln!(count, "{} {}", r.key, count_line(r));
    }
    let out = Path::new(option_env!("CARGO_TARGET_TMPDIR").unwrap_or(env!("OUT_DIR")))
        .join(side.outcomes);
    std::fs::write(&out, &table).unwrap();
    eprintln!("{}: {} calls", side.name, rows.len());
    let checks = super::checks::settle(side.name);
    if std::env::var_os(BLESS).is_some() {
        super::bless::write(side.count_file, &count);
        return;
    }
    let blessed: BTreeMap<&str, (&str, &str, &str)> = side
        .count
        .lines()
        .filter_map(|l| {
            let (key, rest) = l.split_once(' ')?;
            let mut w = rest.split(' ');
            Some((key, (w.next()?, w.next()?, rest)))
        })
        .collect();
    let worse: Vec<&_> = rows
        .iter()
        .filter(|r| {
            blessed
                .get(r.key.as_str())
                .is_some_and(|(c, v, _)| rank(r.scx.category(), r.verdict) < rank(c, verdict_of(v)))
        })
        .collect();
    // Under Proofs::Defer, a case listed in `proofs::DEFER_KNOWN` may land worse (its row is
    // open), and one that no longer does must come off the list (PF2484).
    let fails = worse
        .iter()
        .filter(|r| super::proofs::known_worse(&r.key).is_none())
        .map(|r| {
            format!(
                "{}: lands worse than {:?} records: {}",
                r.key,
                side.count_file,
                r.scx.why()
            )
        });
    // The same rank, another line: a cause moved inside its class (TG81).
    let moved = rows.iter().filter_map(|r| {
        let (c, v, line) = blessed.get(r.key.as_str())?;
        let (now, was) = (rank(r.scx.category(), r.verdict), rank(c, verdict_of(v)));
        super::bless::moved_at_equal_rank(line, &count_line(r), was, now).then(|| {
            format!(
                "{}: lands `{}` where {:?} records another at the same rank: judge the \
                 change, then bless",
                r.key,
                count_line(r),
                side.count_file
            )
        })
    });
    let stale = rows
        .iter()
        .filter(|r| {
            super::proofs::known_worse(&r.key).is_some() && !worse.iter().any(|w| w.key == r.key)
        })
        .map(|r| {
            format!(
                "{}: listed in proofs::DEFER_KNOWN ({}) but no longer lands worse under Defer: \
                 take it off the list",
                r.key,
                super::proofs::known_worse(&r.key).unwrap_or_default()
            )
        });
    let fails: Vec<String> = fails.chain(moved).chain(stale).chain(checks).collect();
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

/// The pin's `issue_2953_drafted_peg` (#2953; #23441, row PF1014): the drafted peg's front top
/// edge and concave arc rounded 2 together. The top's cone is in two faces, split along the
/// generator through the cusp V; the Roll-over takes that split out (PF999), and the one-face
/// cone's seam then runs on from the arc's other end V3 = (40, 8 + R0, 10), R0 = 8 - 10 tan 5
/// degrees, where the second pass's round runs out over the cone. That end is the end face's
/// cut with the seam in it (the pin's seam side, #2843): the cone's rail ends on the seam,
/// which re-ends there.
///
/// The pin compares the volume removed with the same peg built with the top's cone in one
/// face (its rig's `measured.volume_mm3`, 8291.612193903850 - 8277.104337962608), a pin
/// figure, not an independent truth, so it is held to the corpus's bar against the pin
/// ([`differs`]): the two pin builds agree to 1.53e-5. On the straight peg, where research 88
/// "PF840 as built" has an independent quadrature, scx is on it and the pin 8.5e-5 low.
#[test]
fn the_drafted_peg_s_rounds_together_build_through_the_cusp() {
    const ONE_FACE_REMOVES: f64 = 14.507_855_941_242;
    let cs = calls();
    let c = cs
        .iter()
        .find(|c| {
            c.case == "report-drafted-peg-front-and-concave-rounds-together-r2" && c.index == 5
        })
        .unwrap();
    let o = open(&c.record).unwrap();
    let (asks, opts) = asks(c, &o).map_err(|l| l.why()).unwrap();
    let doc = Document::default();
    let settings = crate::proofs::settings(BUDGET);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
        .unwrap()
        .done
        .body;
    scx_check::contract(&b, &mut cx, scx_check::Contacts::Refused).unwrap();
    let before = scx_volume(&o.body).unwrap();
    let after = scx_volume(&b).unwrap();
    let want = before - ONE_FACE_REMOVES;
    assert!(
        (after - want).abs() <= (1e-7 * want).max(1e-3),
        "removed {}, the one-face cone's {ONE_FACE_REMOVES}",
        before - after
    );
    // the cone's seam ends on the second round's rail, over the top on the generator
    // through V3: no vertex is left at V3 with the seam
    let r0 = 8.0 - 10.0 * scx_num::fmath::tan(5.0_f64.to_radians());
    let res = b.resolution().approx().mm();
    let seam_ends: Vec<Point3> = b
        .edges()
        .filter(|e| {
            let mut fins = e.fins();
            matches!((fins.next(), fins.next()), (Some(p), Some(q)) if p.face == q.face)
        })
        .flat_map(|e| e.ends().map(|v| b.vertex(v).unwrap().point()))
        .collect();
    assert!(
        seam_ends
            .iter()
            .any(|p| (p.x - 40.0).abs() <= res && p.y < 8.0 + r0 && p.z > 10.0 && p.z < 20.0),
        "{seam_ends:?}"
    );
}

/// Row PF1602 (BPT5-2): `pt-72731fcb88060fbd` and `pt-7985d5007c939fb5`, whose round on
/// edge 13 runs on before its start across the domain's end of a NURBS support with a period.
/// The rail spans were enclosed on the first piece's polynomial continued past that end, a
/// sheet off the surface (0.37 mm from the net row at the run's start), so the rail was
/// refused as off its support (`geom_rail_off`). The support is now unrolled across its
/// period, the end a knot line the march crosses, and the rail lies on the surface. Both now
/// reach the mixed corner at v8 and build there (row PF1683: the ribs' plane is the pin's and
/// a marched rib is refitted on even spans), keeping scx's contract.
#[test]
fn a_rail_run_on_across_a_periodic_net_s_end_stays_on_it() {
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    for key in ["pt-72731fcb88060fbd", "pt-7985d5007c939fb5"] {
        let cs = calls_in(&dir, |n| n.contains(key));
        let c = cs.first().expect("the case is in the pin tests' corpus");
        let land = scx_run(c);
        assert_eq!(land.category(), "built", "{key}: {}", land.why());
        if let Land::Built { contract, .. } = &land {
            assert!(contract.is_ok(), "{key}: {contract:?}");
        }
    }
}

/// Row PF1631 (`pt-98ed21e074eb3200`, the pin's `a_round_meeting_a_short_rib_s_end_reads_back`):
/// a 12-degree revolved rib on a frustum, its root and both rib-end edges rounded 2 (mitre). At
/// each end the root's torus and the end round meet by the pin's side-face turn on the curved
/// frustum (`adjust_concave_corner_topology_with`): the torus's side rail runs on over the rib's
/// cone continued to x, where it meets the end round, and the end round is cut by the cone from
/// x to low, where its rail on the end plane crosses the cone. The pin puts the triangle between
/// the run-on, the cut and the cone's old edge in a face of its own on the extended cone; scx's
/// cone is its own continuation, so the cone's face takes it in. The pin's body is the truth
/// here (no closed form): 137619.8187003368, its points x and low below.
#[test]
fn a_cone_rib_s_end_round_meets_its_root_round_on_the_cone_continued() {
    const PIN: f64 = 137_619.818_700_336_8;
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    let cs = calls_in(&dir, |n| n.contains("pt-98ed21e074eb3200"));
    let c = cs.first().expect("the case is in the pin tests' corpus");
    let o = open(&c.record).unwrap();
    let (asks, opts) = asks(c, &o).map_err(|l| l.why()).unwrap();
    let doc = Document::default();
    let settings = crate::proofs::settings(BUDGET);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
        .unwrap()
        .done
        .body;
    scx_check::contract(&b, &mut cx, scx_check::Contacts::Refused).unwrap();
    let v = scx_volume(&b).unwrap();
    assert!((v - PIN).abs() <= 1e-7 * PIN, "{v}, the pin's {PIN}");
    // x and low at both ends (mirrored in z), the pin's points; no vertex is left where the
    // torus's side rail met the cone's edge before it ran on
    let points: Vec<Point3> = b.vertices().map(|w| w.point()).collect();
    let near = |p: Point3| points.iter().any(|q| (*q - p).length() <= 1e-3);
    for z in [1.0, -1.0] {
        assert!(
            near(Point3::new(18.2302, 28.2942, 4.3578 * z)),
            "x {z}: {points:?}"
        );
        assert!(
            near(Point3::new(24.5524, 31.9614, 3.3593 * z)),
            "low {z}: {points:?}"
        );
        assert!(
            !near(Point3::new(18.2302, 28.4710, 2.9924 * z)),
            "xb {z}: {points:?}"
        );
    }
    // the pin's 12 less its two pieces on the extended cone, which the cone takes in here
    assert_eq!(b.faces().count(), 10);
}

/// Row PF1726: [`a_cone_rib_s_end_round_meets_its_root_round_on_the_cone_continued`]'s body
/// with the rib's cone face `on` written as `side`, built and measured: a NURBS or a procedural
/// side surface for the side-face turn, which the turn continues as the pin continues it.
fn cone_rib_with_side(side: fn(&Brep, scx_brep::FaceId) -> Brep) -> Option<(Brep, f64)> {
    let dir = pt_corpus();
    if !dir.is_dir() {
        return None;
    }
    let cs = calls_in(&dir, |n| n.contains("pt-98ed21e074eb3200"));
    let c = cs.first().unwrap();
    let o = open(&c.record).unwrap();
    let (asks, opts) = asks(c, &o).map_err(|l| l.why()).unwrap();
    // the rib's cone: the face through its middle meridian's middle (the profile's first line,
    // turned to the seam)
    let q = Point3::new(22.371_564_5, 30.926_8, 0.0);
    let cone = o
        .body
        .faces()
        .min_by(|a, b| {
            let d = |f: &scx_brep::Face| {
                f.surface()
                    .invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
                    .map_or(f64::INFINITY, |i| i.into_foot().distance)
            };
            d(a).total_cmp(&d(b))
        })
        .map(|f| f.id())
        .unwrap();
    let body = side(&o.body, cone);
    let doc = Document::default();
    let settings = crate::proofs::settings(BUDGET);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = scx_blend::blend_with(&body, &asks, &opts, &mut cx)
        .unwrap()
        .done
        .body;
    scx_check::contract(&b, &mut cx, scx_check::Contacts::Refused).unwrap();
    let v = scx_volume(&b).unwrap();
    Some((b, v))
}

/// `body` with face `f`'s surface its NURBS image over the face's box.
fn nurbs_face(body: &Brep, f: scx_brep::FaceId) -> Brep {
    let face = body.face(f).unwrap();
    let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = scx_surface::Surface::Nurbs(std::sync::Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Row PF1726: the cone-rib case with the rib's cone a NURBS surface. The side-face turn's
/// cut runs past the cone's face on the net continued; the body is the pin's.
#[test]
fn a_cone_rib_s_end_round_meets_its_root_round_on_a_nurbs_cone_continued() {
    const PIN: f64 = 137_619.818_700_336_8;
    let Some((b, v)) = cone_rib_with_side(nurbs_face) else {
        return;
    };
    assert!((v - PIN).abs() <= 1e-7 * PIN, "{v}, the pin's {PIN}");
    // as the analytic cone's: the pin's 12 less its two pieces on the extended cone
    assert_eq!(b.faces().count(), 10);
}

/// `body` with face `f`'s cone written as the procedural revolution of its generator line
/// about its axis, in the cone's own uv (the same quarter arcs from `X`, `v` the height), so
/// the face's pcurves hold: `O + (r + k v) X + v Z` turned about the frame's z.
fn revolved_face(body: &Brep, f: scx_brep::FaceId) -> Brep {
    let face = body.face(f).unwrap();
    let c = match face.surface() {
        scx_surface::Surface::Cone(c) => Some(c),
        _ => None,
    }
    .unwrap();
    let frame = c.frame();
    let (o, x, z) = (frame.origin(), *frame.x(), *frame.z() * c.sense().sign());
    let line = scx_surface::Generator::Line {
        origin: o + x * c.radius().mm(),
        direction: x * c.slope() + z,
    };
    let v = face.uv_box().unwrap().y_interval();
    let range = scx_num::extent1d::Extent1d::new(v.min(), v.max()).unwrap();
    let r = scx_surface::Revolution::from_generator(&line, range, o, frame.z()).unwrap();
    let s = scx_surface::Procedural::new(r).unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = scx_surface::Surface::Procedural(std::sync::Arc::new(s));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Row PF1766: the cone-rib case with the rib's cone a procedural revolution of its line.
/// The revolution stands in for its cone (read from the definition), so the root round is a
/// torus and the side-face turn runs on over the revolution continued; the body is the pin's.
#[test]
fn a_cone_rib_s_end_round_meets_its_root_round_on_a_revolved_line_continued() {
    const PIN: f64 = 137_619.818_700_336_8;
    let Some((b, v)) = cone_rib_with_side(revolved_face) else {
        return;
    };
    assert!((v - PIN).abs() <= 1e-7 * PIN, "{v}, the pin's {PIN}");
    // as the analytic cone's: the pin's 12 less its two pieces on the extended cone
    assert_eq!(b.faces().count(), 10);
}

/// Rows PF1594, PF1613, PF1671 (#13911): `pt-63b3a26ffac56e55`, the radius-1 rounds of a
/// planar loop of B-spline, arc and line walls, whose walls meet at sharp side edges 3.4e-3
/// degrees apart at eight of its seventeen vertices. The pin joins the rounds across those
/// edges (`blend_corner::join_gap`, the over side) on the first round's section
/// (`FilletBrep::calc_join_section`); scx plans the same Join and cuts the second round by
/// that section's plane. The cut leaves the rail through the side edge tangent to the round
/// net's domain side; it is traced on the net continued past that side (row PF1671), so the
/// loop is one closed chain of seventeen links. It builds as a solid, its volume the pin's to
/// rounding (the pin's recorded volume, `fillets_pin_tests_pin.txt`).
#[test]
fn the_grazing_near_straight_corner_joins_across_its_sharp_side_edges() {
    // the pin's volume for this case (`fillets_pin_tests_pin.txt`, f64 bits 40dcaabf377703a9)
    const PIN: f64 = 29_354.987_760_308_813;
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    let cs = calls_in(&dir, |n| n.contains("pt-63b3a26ffac56e55"));
    let c = cs.first().expect("the case is in the pin tests' corpus");
    let land = scx_run(c);
    let Land::Built {
        volume, contract, ..
    } = &land
    else {
        panic!("{} {}", land.category(), land.why());
    };
    assert_eq!(contract, &Ok(()));
    let v = volume.clone().expect("the volume");
    assert!((v - PIN).abs() <= 1e-9 * PIN, "{v} against the pin's {PIN}");
}

/// Row PF2563 (`pt-127d6db721637f81`): the round's foot on a plane meets it at a smooth joint
/// (F20/F21 along E39, F23/F24 along E42) whose pcurve on the plane runs through the plane's
/// box, so the plane's band is a tube. Near the edge's end another edge of the plane meets the
/// pcurve 40 degrees off in uv: the tube's box at the full width runs into that edge over more
/// than an end run at every count, and the pairs were asked whole and refused (`Procedural`),
/// warning the result. The narrow tubes, searched once no count proves the full width, clear
/// it and tighten with the cut: the result checks clean, as the pin's does.
#[test]
fn a_round_foot_beside_a_shallow_edge_checks_clean_on_narrow_tubes() {
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    let cs = calls_in(&dir, |n| n.contains("pt-127d6db721637f81"));
    let c = cs.first().expect("the case is in the pin tests' corpus");
    let o = open(&c.record).unwrap();
    let (asks, opts) = asks(c, &o).unwrap_or_else(|l| panic!("{}", l.why()));
    let doc = Document::default();
    let settings = crate::proofs::settings(BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
        .unwrap_or_else(|e| panic!("{}", landed(&e).why()));
    let check_doc = Document::with_resolution(b.done.body.resolution());
    let (v, _, rises) =
        super::checks::checked_from(&b.done.body, &o.body, &b.done.changes, &check_doc);
    assert!(rises.is_empty(), "{rises:?}");
    assert!(matches!(v, scx_rig::check::Verdict::Clean), "{v:?}");
}

/// Row PF2075 (ruled 12-08), the pin's `a_round_split_by_rollover_ends_its_last_piece_at_a_
/// closed_edge_s_seam` (#17016's hull, `pt-59fe43873425ae85`): the R1 round at the foot of a
/// radius 6 boss on a loft whose top face's spline joints pass within the ball's reach. The
/// rail rolls on over the joints' slight creases (the ball's swing 6.3e-6 and 7.7e-6, within
/// the zone) onto the faces beside, and back, round the closed edge to its seam vertex; the
/// top face is cut in two. The pin's own assertions: one face more than the body and the
/// round's faces, the added volume in [5.3, 10.3] r^3 (Pappus on the section's area between
/// walls meeting at 88 to 100 degrees), each made face within 6 + 1.04 r of the axis and
/// between 33.55 - r - 0.5 and 39 in z; and its volume, the pin's to rounding.
#[test]
fn a_foot_round_rolled_over_slight_creases_cuts_the_top_face_in_two() {
    // the pin's volume (`fillets_pin_tests_pin.txt`, f64 bits 40f1c8e4f46389f9)
    const PIN: f64 = 72_846.309_665_240_25;
    let r = 1.0;
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    let cs = calls_in(&dir, |n| n.contains("pt-59fe43873425ae85"));
    let c = cs.first().expect("the case is in the pin tests' corpus");
    let o = open(&c.record).unwrap();
    let (asks, opts) = asks(c, &o).unwrap_or_else(|l| panic!("{}", l.why()));
    let doc = Document::default();
    let settings = crate::proofs::settings(BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
        .unwrap_or_else(|e| panic!("{}", landed(&e).why()));
    let body = &b.done.body;
    assert_eq!(keeps_contract(body, &o.body, &mut cx), Ok(()));
    assert!(!b.made.is_empty());
    assert_eq!(
        body.faces().count(),
        o.body.faces().count() + b.made.len() + 1
    );
    let before = scx_volume(&o.body).unwrap();
    let after = scx_volume(body).unwrap();
    let added = after - before;
    assert!(
        (5.3 * r * r * r..=10.3 * r * r * r).contains(&added),
        "{added}"
    );
    for m in &b.made {
        let bx = body.face(m.face()).and_then(|f| f.bounding_box()).unwrap();
        for p in [bx.min(), bx.max()] {
            assert!(
                p.x.abs() <= 6.0 + 1.04 * r && p.y.abs() <= 6.0 + 1.04 * r,
                "{bx:?}"
            );
            assert!(p.z >= 33.55 - r - 0.5 && p.z <= 39.0, "{bx:?}");
        }
    }
    assert!(
        (after - PIN).abs() <= 1e-8 * PIN,
        "{after} against the pin's {PIN}"
    );
}

/// Row PF1671: the window rims `pt-5a695c98decf372e` and `pt-a07a0ddc624c7b7e`, whose rounds
/// join on a plane cut that grazes the net's domain side as 63b3's does. Over a box widened
/// past the net's domain with the net read there as it is, their cut was unresolved
/// (`geom_rib_trace`); on the net continued over the box they build, as on main.
#[test]
fn the_window_rims_join_on_the_continued_net() {
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    for name in ["pt-5a695c98decf372e", "pt-a07a0ddc624c7b7e"] {
        let cs = calls_in(&dir, |n| n.contains(name));
        let c = cs.first().expect("the case is in the pin tests' corpus");
        let land = scx_run(c);
        let Land::Built { contract, .. } = &land else {
            panic!("{name}: {} {}", land.category(), land.why());
        };
        assert_eq!(contract, &Ok(()), "{name}");
    }
}

/// The pin's own test (`arguments_are_checked_before_the_kernel`) gives one edge two sizes and
/// expects Error::Argument: the recorded pin answer to that captured call is that refusal, not
/// a round at the edge's last size (row PF1666: the driver once clamped the size index).
#[test]
fn the_pin_refuses_two_sizes_for_one_edge() {
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    let cs = calls_in(&dir, |n| n.contains("pt-629f6e9d2876bc65"));
    let c = cs.first().expect("the case is in the pin tests' corpus");
    let pins = Pins::open(PT.name, PT.pin_record, &PIN_DRIVERS);
    let pin = pins.answer(&pin_key(c), pin_inputs(c), dec_land);
    assert_eq!(pin.category(), "refused", "{}", pin.why());
}

/// The oblique G2 corner opened (`blend_setback_open`, row PF1674): the pin runs the app's call
/// with its corner left open (`Corners::Open`), a sheet with one hole, not the filled corner.
#[test]
fn the_pin_opens_a_set_back_corner() {
    let cs = calls_of(|n| n == "cov-fillet-g2-oblique-three-edge-corner");
    let c = cs
        .iter()
        .find(|c| c.op == "blend_setback_open")
        .expect("the case's open setback call");
    let pins = Pins::open("fillets", PIN_RECORD, &PIN_DRIVERS);
    let pin = pins.answer(&pin_key(c), pin_inputs(c), dec_land);
    assert!(
        matches!(pin, Land::Opened { holes: 1, area: Ok(a), .. } if a > 0.0),
        "{}: {}",
        pin.category(),
        pin.why()
    );
}

/// Row PF1661: `pt-d09793dc91925ffa` and its mirror `pt-b64f1088c62516f3`, the pin's
/// `a_round_runs_out_through_the_wall_where_the_rim_turns_towards_it` at a bend of 1e-4
/// degrees (the disc's rim a hair off tangent to the arc at V, no deeper than the tolerance
/// under it). The round runs on past V and out through the disc's wall, as at no bend: its
/// rail on the top is traced on to the rim (the pin's `run_on_leaves_the_part` holds, so the
/// End is the run-out's, not the smooth vertex's cap), and the End is on the end face. Main
/// stopped the trace at its reach short of the rim and cut the round there, 7.5 mm^3 short of
/// what it takes; under PF1613's first-span cut d097 was refused (`geom_run_out`). Both now
/// build certified at the pin's volume, and the round takes more than its section along its
/// two edges, by the pin test's own closed-form bound.
#[test]
fn the_round_runs_out_through_the_wall_a_hair_off_tangent() {
    // the pin's volumes (`fillets_pin_tests_pin.txt`, f64 bits 410618419d7d99a8, ..b1)
    const PIN: [(&str, f64); 2] = [
        ("pt-d09793dc91925ffa", 181_000.201_899_719_66),
        ("pt-b64f1088c62516f3", 181_000.201_899_719_92),
    ];
    // the pin test's `along_its_edges`: the round's section, (1 - pi/4) r^2 at r 2, straight
    // along the handle (84) and by Pappus round the arc (radius 49, 48 degrees) at the
    // section's centroid outside it
    let r = 2.0_f64;
    let area = (1.0 - std::f64::consts::FRAC_PI_4) * r * r;
    let centroid = r * (10.0 - 3.0 * std::f64::consts::PI) / (3.0 * (4.0 - std::f64::consts::PI));
    let along = area * (84.0 + 48.0_f64.to_radians() * (49.0 + centroid));
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    for (name, pin) in PIN {
        let cs = calls_in(&dir, |n| n.contains(name));
        let c = cs.first().expect("the case is in the pin tests' corpus");
        let before = scx_volume(&open(&c.record).expect("the input").body).expect("its volume");
        let land = scx_run(c);
        let Land::Built {
            volume,
            contract,
            owed,
            ..
        } = &land
        else {
            panic!("{name}: {} {}", land.category(), land.why());
        };
        assert_eq!(contract, &Ok(()), "{name}");
        assert_eq!(owed, &None, "{name}: certified");
        let v = volume.clone().expect("the volume");
        assert!(
            (v - pin).abs() <= 1e-9 * pin,
            "{name}: {v} against the pin's {pin}"
        );
        let removed = before - v;
        assert!(
            removed > along + 1.0,
            "{name}: removed {removed}, along its edges {along}"
        );
    }
}

/// Row PF1715: a call lands the same whatever ran before it in the process. Each traced call
/// once reported different count lines in a full run than in a filtered one (15858#4 sampled
/// or certified, 16654#12 owing RibTrace or RailEnd); the rows had moved with a merge
/// (BPT6-1), not with the order. Each is run alone, then after the other and the corpus's
/// first calls, and must land bit for bit the same: volume, work and owed.
#[test]
fn a_call_lands_the_same_after_other_calls_as_alone() {
    let pick = |case: &str, index: usize| {
        calls_of(|n| n == case)
            .into_iter()
            .find(|c| c.index == index)
            .expect("the traced call")
    };
    let targets = [
        pick("15858-round-circle-loft-larger-end-rim", 4),
        pick(
            "16654-fillet-drum-rim-beside-a-boss-flush-with-its-top-r0-5",
            12,
        ),
    ];
    let alone: Vec<Land> = targets.iter().map(|c| guarded(|| scx_run(c))).collect();
    let first: Vec<Call> = calls_of(|_| true).into_iter().take(3).collect();
    let warming: Vec<&Call> = first.iter().chain(targets.iter().rev()).collect();
    for c in warming {
        let _ = guarded(|| scx_run(c));
    }
    let after: Vec<Land> = targets.iter().map(|c| guarded(|| scx_run(c))).collect();
    for ((c, a), b) in targets.iter().zip(&alone).zip(&after) {
        assert!(matches!(a, Land::Built { .. }), "{}: {}", c.case, a.why());
        assert_eq!(a, b, "{}#{}", c.case, c.index);
    }
}

/// Row PF2226: the pin's `a_pocket_floor_equal_chamfer_past_a_boss_s_seam_builds_like_the_seam_in_the_wall`
/// (#23833) on its own input bodies. #23833's plate, a pocket with a round boss on its end wall,
/// its floor loop chamfered 1 on both sides. With the boss's seam at 35.13 degrees
/// (`pt-b4a8530f0cc871e3`) the pin's body has the boss's side as two faces of one cylinder,
/// split along the seam's ruling, and the split cuts the floor's edge 0.70 mm from the
/// pocket's corner, shorter than the chamfer reaches. The two faces are joined across the
/// split first (`scx_brep::seam::join_across_seam`, the pin's `seam_split` and
/// `join_across_seam`), and the chamfer builds the body it builds with the seam in the wall
/// (`pt-ee6e572eb89b33c4`, 180 degrees): the same volume, which is the pin's for both. Before,
/// the corner at the short piece's end was refused (`Turn`).
#[test]
fn a_pocket_floor_equal_chamfer_past_a_boss_s_seam_builds_like_the_seam_in_the_wall() {
    // the pin's volume for both (`fillets_pin_tests_pin.txt`, f64 bits 40de5339e022fd63)
    const PIN: f64 = 31_052.904_305_217_216;
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    let mut got = Vec::new();
    for name in ["pt-b4a8530f0cc871e3", "pt-ee6e572eb89b33c4"] {
        let cs = calls_in(&dir, |n| n.contains(name));
        let c = cs.first().expect("the case is in the pin tests' corpus");
        let land = scx_run(c);
        let Land::Built {
            volume, contract, ..
        } = &land
        else {
            panic!("{name}: {} {}", land.category(), land.why());
        };
        assert_eq!(contract, &Ok(()), "{name}");
        let v = volume.clone().expect("the volume");
        assert!(
            (v - PIN).abs() <= 1e-9 * PIN,
            "{name}: {v} against the pin's {PIN}"
        );
        got.push(v);
    }
    assert!((got[0] - got[1]).abs() <= 1e-9 * PIN, "{got:?}");
}

/// The pin's `a_rim_round_ending_on_a_notch_of_a_large_ring_keeps_its_trims_on_its_edges`
/// (`pt-63e1ba78`, row `PF2227`): the rim of a large ring's flat face (centre circle 500,
/// tube 0.5) and a 0.12 notch's edge rounded at 0.05, mitred. At each of the two turns the
/// two rounds are near tangent beside the flat face, where the march stalls; they meet on the
/// general intersector's branch, as the pin's `srf_srf_intersection` takes it after its march
/// (RD85), sampled into the tangent end. Built, the contract held, at the pin's volume.
#[test]
fn a_rim_round_ending_on_a_notch_of_a_large_ring_meets_the_notch_round_as_the_pin_does() {
    // the pin's volume (`fillets_pin_tests_pin.txt`, f64 bits 40933ed0f2e33ac8)
    const PIN: f64 = 1_231.704_051_542_723_4;
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    let cs = calls_in(&dir, |n| n.contains("pt-63e1ba784c0bce65"));
    let c = cs.first().expect("the case is in the pin tests' corpus");
    let land = scx_run(c);
    let Land::Built {
        volume,
        contract,
        owed,
        ..
    } = &land
    else {
        panic!("{} {}", land.category(), land.why());
    };
    assert_eq!(contract, &Ok(()));
    let v = volume.clone().expect("the volume");
    assert!((v - PIN).abs() <= 1e-9 * PIN, "{v} against the pin's {PIN}");
    assert_eq!(
        *owed,
        Some(Owed::RibTangentEnd),
        "sampled into the tangent end"
    );
}

/// Row PF2222: the pin's T-4583 test (`a_chain_round_that_rolls_onto_a_round_its_end_face_misses_names_the_size_that_builds`,
/// #26637) on its own input bodies: the slanted prism with its top front edge rounded 90, the
/// slanted face's chain rounded 14 (`pt-11f84741e96e9833`) and at the size the pin names, 10
/// sqrt 2 less its fit margin (`pt-3b8a208cd6c2fad9`). On the top edge the ball's foot on the
/// 10-wide strip lies on the strip only near the edge's open back end, so the link's trace
/// starts from that end's section and its rail rolls across the strip's smooth edge onto the
/// 90 round. At that end the section's foot on the slanted face lies on the face's edge with
/// the back face, and the pin's body puts it 5.2e-13 outside: it is on the boundary within
/// the tolerance (`trace::on_boundary`). Before, the link was read off the strip from every
/// start (`blend_unrolled NotLine`). Each builds the pin's volume, a solid with no Full-check
/// finding and nothing undecided (row PF2331: the pair at the roll-across, decided by the corner
/// ball's cells).
#[test]
fn a_chain_round_rolling_from_the_strip_onto_the_90_round_builds_on_the_pin_s_bodies() {
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    // the pin's volumes (`fillets_pin_tests_pin.txt`, f64 bits 4131bc6f52f977ed, 4131ba9dfc63a12e)
    for (name, pin) in [
        ("pt-11f84741e96e9833", 1_162_351.324_119_086_6),
        ("pt-3b8a208cd6c2fad9", 1_161_885.985_895_227_2),
    ] {
        let cs = calls_in(&dir, |n| n.contains(name));
        let c = cs.first().expect("the case is in the pin tests' corpus");
        let read = scx_built(c, |body, _, _, cx, _| {
            let found = scx_check::check(&body, cx, scx_check::Scope::Full)
                .map_err(|e| format!("check {e:?}"))?;
            if found.class != scx_check::Class::Solid || !found.list.is_empty() {
                return Err(format!("{}: {:?}", found.class.name(), found.list));
            }
            // row PF2331: the strip against the new round, where the rail rolls across the
            // strip's smooth edge onto the 90 round (y = 90), was left undecided at 0.76 r
            // from the corner ball's vertex; the ball's cells beside the hole now spend that
            // part of the asks, and nothing is undecided
            if !found.undecided.is_empty() {
                return Err(format!("undecided {:?}", found.undecided));
            }
            scx_volume(&body)
        });
        let v = match read {
            Ok(Ok(v)) => v,
            Ok(Err(why)) => panic!("{name}: {why}"),
            Err(land) => panic!("{name}: {} {}", land.category(), land.why()),
        };
        assert!(
            (v - pin).abs() <= 1e-9 * pin,
            "{name}: {v} against the pin's {pin}"
        );
    }
}

/// Row PF2221: the pin's #26424 test (`sequential_fillet_over_acute_convex_mitre_seam`) on its
/// own input bodies: the right-kite prism's two top legs rounded `r = 2` with the mitre turn,
/// then the upright apex edge and the mitre seam rounded `R` in one call. The pin's bodies
/// keep the seam as a rational quadratic arc of its ellipse, not an ellipse, so the run's
/// spine was the seam itself, whose normal planes miss the small ellipse of the ball's centres
/// when `R` is near `r` (a wrong root, `blend_unrolled NotLine`). The seam scaled about the
/// legs' axes' meeting point is that centre ellipse on the seam's own parameter
/// (`trace::centre::mitre`), and the run on it is closed form (`closed::mitre`, slice 2):
/// each rail the spine's affine image, so `R` just below `r` (`pt-2b540f49`, `pt-c8f98506`)
/// no longer marches toward the seam's vanishing top. Each builds the pin's volume and counts,
/// a solid with no Full-check finding and no owed tag; the check leaves the two legs' cylinders against the
/// seam's net round undecided (the general intersector refuses a procedural operand), row
/// PF2335, except where the corner pole read decides them (PF2643, below).
#[test]
fn a_round_over_the_pin_s_spline_mitre_seam_runs_on_the_centre_ellipse() {
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    // the pin's volumes (`fillets_pin_tests_pin.txt`, f64 bits 40c1dfea39939c45,
    // 40b03c4a3c2fc44e, 40b974bfbb5b15e4, 40b02bd951e4afa1, 40c1dd99f715551c): 60 degrees
    // R 1.7, 30 degrees R 1.7, 45 degrees R 1.95, 30 degrees R 1.9, and 60 degrees R 1.9,
    // which built before only by the pin's retry (sampled, `Owed::PinRetry`)
    // The last column is how many pairs the Full check leaves undecided (below).
    for (name, pin, nets) in [
        ("pt-0de850a5863d4d42", 9_151.829_882_098_487, 2),
        // row PF2438: 30 degrees R 1.7's two pairs are decided by the rim contact (the band
        // counts only a slope row against the rest's sign), Solid with no findings
        ("pt-1706c53358de6b42", 4_156.289_980_874_468, 0),
        ("pt-79376c5043f77c86", 6_516.748_952_572_674, 2),
        ("pt-fb69463afbda2034", 4_139.848_905_842_665, 0),
        // row PF2643: 60 degrees R 1.9's two pairs (faces 0 and 1 against face 9) are
        // decided by the corner pole read (`scx-check` `cross::corner`, a pole face read past
        // its band on its own chart): Solid with no findings. As a sanity check, not a
        // proof: a mesh scan of all 45 face pairs at chords 0.01 and 0.0025 mm finds no
        // crossing.
        ("pt-03f7d800b1b08368", 9_147.202_852_884_824, 0),
        // row PF2221 slice 2: 45 degrees R 1.995 and 30 degrees R 1.99, whose march stalled
        // near the seam's vanishing tip; now the closed-form run on the NURBS spine (rails its
        // affine images, `closed::mitre`) (bits 40b972ae35d0cfc1, 40b023d4b48daee0)
        ("pt-2b540f49d49be709", 6_514.680_508_661_958, 2),
        ("pt-c8f98506ad72dd3d", 4_131.830_880_027_002, 0),
    ] {
        let cs = calls_in(&dir, |n| n.contains(name));
        let c = cs.first().expect("the case is in the pin tests' corpus");
        let land = scx_run(c);
        let Land::Built {
            volume,
            contract,
            owed,
            ..
        } = &land
        else {
            panic!("{name}: {} {}", land.category(), land.why());
        };
        assert_eq!(contract, &Ok(()), "{name}");
        assert_eq!(*owed, None, "{name}");
        let v = volume.clone().expect("the volume");
        assert!(
            (v - pin).abs() <= 1e-9 * pin,
            "{name}: {v} against the pin's {pin}"
        );
        let read = scx_built(c, |body, _, _, cx, _| {
            let found = scx_check::check(&body, cx, scx_check::Scope::Full)
                .map_err(|e| format!("check {e:?}"))?;
            if found.class != scx_check::Class::Solid || !found.list.is_empty() {
                return Err(format!("{}: {:?}", found.class.name(), found.list));
            }
            let counts = [
                body.faces().count(),
                body.edges().count(),
                body.vertices().count(),
            ];
            if counts != [10, 22, 13] {
                return Err(format!("counts {counts:?}"));
            }
            // row PF2335: the legs' cylinders (faces 0 and 1) against the seam's net round
            // (face 9). Every case now proves the band on edges 19 and 20 (row PF2404: each
            // cylinder's pcurve lies about a millimetre off its box's side, so it gets a tube);
            // at 30 degrees R 1.9 and R 1.99 the rest of both pairs is decided apart too,
            // Solid with no findings and the volume the pin's
            let net = |u: &scx_check::Undecided| {
                matches!(u, scx_check::Undecided::SsiRefused { a, b, .. }
                    if a.index() < 2 && b.index() == 9)
            };
            if found.undecided.len() != nets || !found.undecided.iter().all(net) {
                return Err(format!("undecided {:?}", found.undecided));
            }
            Ok(())
        });
        match read {
            Ok(Ok(())) => {}
            Ok(Err(why)) => panic!("{name}: {why}"),
            Err(land) => panic!("{name}: {} {}", land.category(), land.why()),
        }
    }
}

/// Row PF2564: pt-d9128fea's corner patches meet their neighbouring blend nets smoothly along
/// edges about 1.5 mm long with bands about 2 mm deep, so a piece's box near one end of the
/// edge meets the other side's piece's box most of the edge away, where neither band bound
/// settles the pair. Those pieces are now proved apart by their halved boxes (`band` module
/// doc, "Pieces apart"), the bands are taken, and F15/F32 and F31/F33 are no longer left
/// undecided (before: refused unbanded, a procedural operand). The other pairs the check
/// leaves are other rows' (PF2563's tubes, the corner balls).
#[test]
fn smooth_net_joints_whose_band_pieces_meet_far_along_are_banded() {
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    let cs = calls_in(&dir, |n| n.contains("pt-d9128fea1f75aa7b"));
    let c = cs.first().expect("the case is in the pin tests' corpus");
    let read = scx_built(c, |body, _, _, cx, _| {
        let found = scx_check::check(&body, cx, scx_check::Scope::Full)
            .map_err(|e| format!("check {e:?}"))?;
        if !found.list.is_empty() {
            return Err(format!("{}: {:?}", found.class.name(), found.list));
        }
        let joint = |u: &scx_check::Undecided| {
            matches!(u, scx_check::Undecided::SsiRefused { a, b, .. }
                if matches!((a.index(), b.index()), (15, 32) | (32, 15) | (31, 33) | (33, 31)))
        };
        if found.undecided.iter().any(joint) {
            return Err(format!("undecided {:?}", found.undecided));
        }
        Ok(())
    });
    match read {
        Ok(Ok(())) => {}
        Ok(Err(why)) => panic!("{why}"),
        Err(land) => panic!("{} {}", land.category(), land.why()),
    }
}

/// Row PF2564 slice 2: 11429's upright round at the 17 degree turn (call 6), whose edge E24
/// on the revolved face F8 runs 0.149 mm off F8's box side while the plane F10's side is
/// clean. Neither face is narrow or procedural, so the pair was asked whole and refused at
/// the joint. The slanted side now gets a tube as wide as its certified offset beside the
/// plane's side band (`band::laid_along`), and F8/F10 is decided.
#[test]
fn a_slanted_side_beside_a_provable_one_is_tubed() {
    if !bt_corpus().is_dir() {
        return;
    }
    let case = "11429-fillet-upright-at-17-degree-turn-after-top-rounds-r1";
    let cs: Vec<Call> = calls_in(&bt_corpus(), |n| n == case)
        .into_iter()
        .filter(|c| c.index == 6)
        .collect();
    let c = cs.first().expect("the call is in the blend-track corpus");
    let read = scx_built(c, |body, _, _, cx, _| {
        let found = scx_check::check(&body, cx, scx_check::Scope::Full)
            .map_err(|e| format!("check {e:?}"))?;
        if !found.list.is_empty() {
            return Err(format!("{}: {:?}", found.class.name(), found.list));
        }
        let joint = |u: &scx_check::Undecided| {
            matches!(u, scx_check::Undecided::SsiRefused { a, b, .. }
                if matches!((a.index(), b.index()), (8, 10) | (10, 8)))
        };
        if found.undecided.iter().any(joint) {
            return Err(format!("undecided {:?}", found.undecided));
        }
        Ok(())
    });
    match read {
        Ok(Ok(())) => {}
        Ok(Err(why)) => panic!("{why}"),
        Err(land) => panic!("{} {}", land.category(), land.why()),
    }
}

/// Blend-track stand-ins (credit @dudedagger42) where scx built a wrong body and the pin
/// refuses: each now refuses too. 20516 #3 (row `PF2366`): the 3x2 corner's crossing lies past
/// the side face's 7.5r extension (the pin's `IntersectionEndsOffFace`); 20980 r4 #8 (row
/// `PF2367`): the side turn's mitre closed on its tangent end by a kinked chord (the pin's
/// `SrfSrfNoCurveThroughEnds`).
#[test]
fn bt_wrong_bodies_the_pin_refuses_are_refused() {
    for (case, call, why) in [
        (
            "20516-fillet-edge-and-crease-of-a-shallow-bend-r1-5",
            3,
            "blend_corner_solve",
        ),
        (
            "20980-fillet-four-rim-edges-of-a-sphere-dimple-across-a-flat-and-cone-crease-r4",
            8,
            "",
        ),
    ] {
        let cs: Vec<Call> = calls_in(&bt_corpus(), |n| n == case)
            .into_iter()
            .filter(|c| c.index == call)
            .collect();
        assert_eq!(cs.len(), 1, "{case}#{call}");
        for c in &cs {
            match scx_built(c, |_, _, _, _, _| ()) {
                Ok(()) => panic!("{case}#{call}: built"),
                Err(l) => assert!(
                    matches!(l, Land::Refused(_) | Land::Unsupported(_)) && l.why().contains(why),
                    "{case}#{call}: {}",
                    l.why()
                ),
            }
        }
    }
}

/// The 0.4 chamfer on the slot wall's edge running on into the round and the groove (case
/// 18823, row PF2489): the three faces of the tangent chain, on the wall and the slope's
/// pieces, are one group on one net, the round's link read against its edge on the joined
/// spine. Insert turns the wall's rail uses that take that edge's place the other way, so the
/// three faces merge into one (21 faces, not the 23 of a face per link) and the volume is in
/// the hand-derived bracket.
#[test]
fn chamfer_group_with_a_member_read_against_its_edge_builds_one_face() {
    let cs = calls();
    let c = cs
        .iter()
        .find(|c| c.case == "18823-chamfer-slot-wall-edge-running-on-into-a-round" && c.index == 3)
        .unwrap();
    let (faces, volume) = scx_built(c, |b, _, _, _, _| {
        (b.faces().count(), scx_volume(&b).unwrap())
    })
    .map_err(|l| l.why())
    .unwrap();
    assert_eq!(faces, 21);
    assert!((4961.5659..=4961.5719).contains(&volume), "volume {volume}");
}
