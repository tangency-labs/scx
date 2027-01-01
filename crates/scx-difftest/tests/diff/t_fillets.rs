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
//! a case that brackets its truth gives, or a volume above the unchanged operand's that
//! `expected.volume_increase_over` names by at most `volume_increase_upper_mm3`, #31486),
//! judged on the case's last step where that is its one blend
//! or makes its one result, or on the call [`TRUTH_CALLS`] names; a case whose expected outcome is a refusal takes a
//! refusal as correct, and one that takes a body or a refusal (`solid_or_refused`) a refusal
//! saying its `refusal` words. [`TRUTHS`] has the volumes worked out here where a case names none;
//! the calls of an [`AMBIGUOUS`] case, whose truth is of another operation, land `ambiguous`.
//! A build inside a truth wider than 1e-4 lands `bounded`: it passed a coarse volume condition
//! ([`crate::wide_truths`]).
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
use super::proofs::{Counts, counts};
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
use crate::wide_truths::within;

mod deviation;
mod forward;
mod notch_seam;
mod oracles;
mod read_back;
mod rollover;
mod wing;

const BLESS: &str = "SCX_BLESS_FILLETS";
const COUNTS: Counts = counts!("fillets");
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
///
/// The re-pin to 1dd23931a8 (research 80, "repin4 as built") moved three truths (#30567 keeps
/// the edge past a short face, built since PF3892). It also brought #31466's six rounds, listed here while the
/// rig read the pin's `mitre_first` turn as no turn (the pin refused them, so scx's Sampled
/// builds had no volume to meet); read as the pin's `Turn::MitreFirst`, the pin builds them
/// and scx's volumes are the pin's. PF3893 also reads their own truth, a bound on the volume
/// each adds to its operand ([`increase_bound`]): scx builds all six within it.
///
/// The re-pin to bbb1e5b47b (research 80, "repin-c16 as built") moved the truths of the three
/// #851 knife-edge chamfers: since #33301 the pin measures a knife edge's distances along its
/// faces, as on any other edge. PF5657 ported it and took them off this list.
///
/// The pin's own known failure #33656 (a 3 mm chamfer along an open S-shaped edge whose wedge runs
/// from 58 to 140 degrees) was listed here while both kernels held the 3 mm at one station and
/// removed 442.6 mm³ where the truth is 492 to 556. A chamfer held at every station (row PF1992)
/// is refused there under Prove: its rail finds no end (row PF8076). Under Sample it is built and
/// within that truth (row PF10048).
const KNOWN: [(&str, &str); 0] = [];

/// Built calls whose volume is not the pin's today ([`differs`]), each with the row that
/// will settle it or the slug of the pin's defect (`docs/12-solidcore-bugs.md`). Run the pin
/// and judge its answer against the truth before adding one.
///
/// The chamfers on curved faces listed with `bug:chamfer-section-chord-setback` (row
/// `PF5783`, Brett D59) are scx's foot the arc `d` round the face's section, the pin's the
/// chord. The corpus cases meet the arc's truths in [`TRUTHS`]. The pin tests' calls
/// (`pt-*`) are judged by [`side_progress`], which compares ranks and same-rank lines, the
/// bucket included, and does not read this list: a bucket says how far scx is from the pin,
/// not which side is right. Those with a truth here (the half tori, the end disc, the half
/// capsule) meet the arc's figure; the rest (the split disc, the rims through a ball's
/// poles, the cylinder meeting a ball, the narrow ball slice) carry no truth in this suite
/// and are listed so the list names every call the law moves.
const DIFFERS: [(&str, &str); 62] = [
    // the chamfer 0.739 on both faces all round the rim (row PF12090): its truth is in [`TRUTHS`]
    (
        "38749-chamfer-round-a-slanted-hole-rim#6",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    // both rounds keep their far edges (Brett D123): its truth is in [`TRUTHS`]
    (
        "12342-round-wall-and-ledge-edges-r5-refused#0",
        "bug:far-edge-kept-only-when-picked-alone",
    ),
    // the rim is kept (Brett D134, a round wider than the side beside it): its truth is in [`TRUTHS`]
    (
        "1080-fillet-sloped-basin-1-mm-rim-r4#3",
        "bug:keep-edges-narrowing-plate-rolls-past",
    ),
    // 5e-6 past the rim, less than the resolution: scx keeps the rim, 7139.876979156 (closed form)
    (
        "5158-fillet-round-just-past-a-10mm-face#3",
        "bug:pin-keep-edges-hair-past-rolls-past",
    ),
    (
        "18823-chain-and-wall-window-s1p65-top5p1-d0p4-bands-apart#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "18823-chain-and-wall-window-s1p65-top5p15-d0p4-bands-apart#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "18823-chain-and-wall-window-s1p65-top5p2-d0p3881-bands-apart#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "18823-chain-and-wall-window-s1p75-top5p05-d0p4-bands-apart#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "18823-chain-and-wall-window-s1p75-top5p15-d0p376-bands-apart#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "18823-chain-and-wall-window-s1p75-top5p2-d0p3557-bands-apart#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "18823-chain-and-wall-window-s1p8-top5-d0p4-bands-apart#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "18823-chain-and-wall-window-s1p85-top4p95-d0p4-bands-apart#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "18823-chain-and-wall-window-s1p85-top5p1-d0p3616-bands-apart#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "18823-chain-and-wall-window-s1p9-top4p95-d0p4-bands-apart#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "18823-chamfer-slot-wall-edge-running-on-into-a-round#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "23831-chamfer-chain-folds-onto-a-step-over-a-cove#9",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "15858-chamfer-spline-loft-larger-end-rim#4",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "2893-chamfer-two-distances-elliptical-rim#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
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
    (
        "14283-chamfer-tangent-bore-edges#3",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "chamfer-slot-back-wall-across-a-rounded-groove-0-2-fits#25",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "chamfer-slot-back-wall-across-a-rounded-groove-0-4#25",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "pt-6a66dd49329cd077#0",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "pt-86bf41bb3c2578d7#0",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "pt-f83c36b60ad650e8#0",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "4055-chamfer-bar-edge-over-joined-pin#3",
        "bug:chamfer-cuts-under-a-wall-foot-by-default",
    ),
    (
        "every-chamfer-pocket-rim-5-5-past-the-floor#3",
        "bug:chamfer-cuts-under-a-wall-foot-by-default",
    ),
    (
        "11991-chamfer-cylinder-edge-ending-on-a-round-tangent-line#0",
        "bug:chamfer-section-chord-setback",
    ),
    (
        "36165-chamfer-an-upright-edge-beside-a-cylinder-seam#4",
        "bug:chamfer-section-chord-setback",
    ),
    (
        "cov-fillet-section-chamfer-pipe-on-plate-2#3",
        "bug:chamfer-section-chord-setback",
    ),
    (
        "851-chamfer-knife-edge-tip-5#3",
        "bug:chamfer-section-chord-setback",
    ),
    (
        "32020-chamfer-ball-pocket-ends-meet-at-side-x-plus#4",
        "bug:chamfer-section-chord-setback",
    ),
    (
        "32020-chamfer-ball-pocket-ends-meet-at-side-y-minus#4",
        "bug:chamfer-section-chord-setback",
    ),
    (
        "32020-chamfer-ball-pocket-ends-meet-at-side-y-plus#4",
        "bug:chamfer-section-chord-setback",
    ),
    (
        "32020-chamfer-ball-pocket-ends-meet-beside-seam#4",
        "bug:chamfer-section-chord-setback",
    ),
    ("pt-0802f3451a9ca2f2#0", "bug:chamfer-section-chord-setback"),
    ("pt-2a9feb56ac5daa17#0", "bug:chamfer-section-chord-setback"),
    ("pt-42ad5388d2c02f90#0", "bug:chamfer-section-chord-setback"),
    ("pt-4952074070b19a50#0", "bug:chamfer-section-chord-setback"),
    ("pt-4d1a0f10f49402bb#0", "bug:chamfer-section-chord-setback"),
    ("pt-5f64a1061ca82937#0", "bug:chamfer-section-chord-setback"),
    ("pt-7185e676043b4b4c#0", "bug:chamfer-section-chord-setback"),
    ("pt-8c2a5c742f6370f4#0", "bug:chamfer-section-chord-setback"),
    ("pt-a76e96254dcb5c2b#0", "bug:chamfer-section-chord-setback"),
    ("pt-ac68784778b51b6f#0", "bug:chamfer-section-chord-setback"),
    ("pt-b00793ac010e1828#0", "bug:chamfer-section-chord-setback"),
    ("pt-b5ef2f984f5c1137#0", "bug:chamfer-section-chord-setback"),
    ("pt-b7da6e164bf8172e#0", "bug:chamfer-section-chord-setback"),
    ("pt-c16b839f6def4a19#0", "bug:chamfer-section-chord-setback"),
    ("pt-da065d23e5b038c4#0", "bug:chamfer-section-chord-setback"),
    ("pt-e2e8f591029a1450#0", "bug:chamfer-section-chord-setback"),
    ("pt-f1c24ab49fa6a5dc#0", "bug:chamfer-section-chord-setback"),
    ("pt-fb315feef96198d4#0", "bug:chamfer-section-chord-setback"),
    (
        "13682-chamfer-one-arc-of-a-square-to-circle-loft-rim-d1#0",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    (
        "14073-fillet-eight-edges-along-a-chamfer-of-a-drafted-rounded-block-r1#6",
        "bug:equal-chamfer-distance-held-at-one-station",
    ),
    // built under Sample only (row PF10048): V 696016.752, in the case's own bound for a setback of 3
    // held all along, 695995.5 to 696059.5 (529.3 taken off by its 400 sections); the pin takes 442.6
    (
        "t7073-chamfer-holds-its-setback-along-a-cut-across-an-s-wall#1",
        "bug:equal-chamfer-distance-held-at-one-station",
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
/// the y and z uprights, beside a notched boss rounded 0.3. The pin dropped both uprights
/// until e5dbdcde30, which builds the truth. It carries them, the intersection of the single
/// rounds: the R21's 6107.529369550 less
/// twice `int xb(z) (sqrt(441 - (21 - z)^2) - 1) dz` (scx-blend's `consumed.rs` `carried`,
/// Simpson at 4e5 steps), 6053.122711734, plus what the boss adds with its rounds on the
/// plain cube by the pin's own build, 149.545854747 (the two blends are disjoint, as the pin
/// test says): 6202.668566481.
///
/// `4782-fillet-two-end-verticals-past-a-full-round#3`, `pt-390d2b9d8eb655cf#0` and
/// `pt-bd0da9f55677d1b6#0` (row `PF3326`, rule B, ruled by the owner 12-13: where no
/// one-after-the-other body exists, equal sizes included, the asked rounds build `A ∩ B`, each
/// edge rounded alone and the bodies intersected). Each is two equal rounds on the two parallel
/// edges of one plane face, their bands crossing on it. The case expected a refusal (4782:
/// "past the full round no round fits", naming 7.5; the two pin tests: the pin's
/// `a_round_larger_than_its_faces_is_refused_with_the_size_that_fits` at 1.8 and 1.5, `TooLarge`).
/// Now the body less the union of the two rounds' corner sections: `l (w h - 2 r² (1 - π/4) + o)`,
/// `o` the sliver both take (above both arcs between the strips' far ends, Simpson's rule
/// split at the face's middle, 2e5 steps; 1e5 agrees to 1e-12). 4782: the 80 x 15 x 20 box's end
/// verticals at 7.51, 23515.857399105; the 30 x 2 x 10 wall's top edges at 1.8 and 1.5,
/// 561.216717781 and 571.876557235. A volume listed here comes before the case's expected
/// refusal too.
///
/// `pt-f38950df50bcefe4#0` (row `PF3953`, rule B for chamfers, ruled by the owner 12-14): the
/// same wall's top edges chamfered 1.5 (the pin's
/// `a_chamfer_too_large_is_refused_with_the_distance_that_builds`, `TooLarge` naming 1) build
/// the two chamfers' `A ∩ B`, a ridge along the top's middle: `600 - 30 (1.5² - 1² / 4)` = 540.
///
/// `20515-chamfer-rounded-block-top-loop-past-the-corner-radius-d3#6` (row `PF3899`, the pin's
/// #12127, re-truthed by the owner's ruling 12-15): the 40 x 30 x 10 block with R2 uprights,
/// its top loop chamfered 3, past the rounds' radius. Two models of that chamfer:
/// - the case's (11379.6755): the points whose plan distance inside the outline plus depth
///   below the top is under 3, about each round a cone about its axis, meeting the runs'
///   planes in a crease from the sharp corner;
/// - the kernel's (the pin's): the chamfer is the chord of its round's section, so its rails
///   are the round's (offset 3 on the top and on each wall, the arc at depth 3 on each
///   round), and past `r` each corner is the cone from that arc straight to the sharp corner
///   `P` the two runs' planes meet in on the top, G1 to both. For a corner turning `theta`,
///   `P` is `s = (d - r) tan(theta / 2)` past each run's end section: each run end loses the
///   wedge `s d^2 / 6`, and the cone (apex `P`) takes `(2 d / 3)` times its plan area
///   `r s + r^2 theta / 2`. At right angles, over the four corners with `L` the runs' length
///   between the arcs' tangent lines: `L d^2 / 2 + (2/3) pi r^2 d - (4/3) d (d - r)(d - 2r)`.
///
/// The truth is the kernel's: `12000 - 160 (1 - pi/4)` less that at `L = 124`, `d = 3`,
/// `r = 2`: 11378.530964915, as the pin builds it (the case's model 1.1445 more,
/// `(4/3)(4 - pi)` to its rounding).
///
/// `14283-chamfer-tangent-bore-edges#3` and the crossing pipes `pt-6a66dd49329cd077`,
/// `pt-86bf41bb3c2578d7`, `pt-f83c36b60ad650e8` (row `PF1992`): held at the distance along each
/// face at every station. The bore's chamfer takes 47.42434 from the case's 741105.5166023. The
/// pipes (r 10, 40 long, crossing) are `8000 pi - 16000 / 3`, and the chamfer adds the integral of
/// its section along the half ellipses at 0.5, 1 and 2. The pin reads one wedge for each piece.
///
/// `3295-fillet-three-concave-edges-of-a-tripod-corner-r2#9` and `...-three-convex-...#9` (row
/// `PF5177`, Brett D61 12-17: where three rounds meet at a vertex with a sharp edge between
/// each two, the corner is a smooth setback corner, the sharp edges fading out to points). The
/// cases' own truths (256103.008882 and 255896.991118) are the rounds run square to the vertex,
/// a crease at each sharp edge's end, which D61 rules out. Here each round stops at its setback
/// 1.5 r = 3, so the three straight runs take or add `(1 - pi/4) r^2 (120 - 9)` = 95.283215,
/// and the corner adds `c r^3` with `c` = 0.741623174, the coefficient of the same vertex in
/// `scx-blend` `setback_saddle.rs` (three_square: one octant and its three face neighbours
/// full, as at the tripod's vertex; the corner scales as `r^3`, checked there at r = 1, 2, 3).
/// The convex case is the concave one's complement at the vertex: the same corner, taken off.
/// So `256000 +- (95.283215 + 5.932985)`.
///
/// `20980-fillet-four-rim-edges-of-a-sphere-dimple-across-a-flat-and-cone-crease-r4` #8 (row
/// `PF5486`): derived without a kernel, [`DIMPLE_R4_VOLUME`] within [`DIMPLE_R4_BOUND`] (the
/// case gives no volume; the pin builds the call since 0b976da3bc, at the same volume).
///
/// `20515-chamfer-bore-edge-under-a-square-pocket-d2` #7, #22, #25, #28, #31 (rows `PF5564`,
/// `PF5612`: by default a chamfer stops on the walls beside its edge carried on down through the
/// face, Brett D69 12-18). The 40 x 40 x 6 plate less the 8 x 8 x 2 pocket about (20, 20) and
/// the bore r 2.5 through its floor (z = 4), `9472 - 25 pi` = 9393.460183660; the bore's floor
/// edge chamfered `d` takes the whole ring of the cone, `R = 2.5 + d`:
/// `2 pi int_2.5^R rho (R - rho) drho = 2 pi (R^3 / 6 - 3.125 R + 2.5^3 / 3)`, less the ring past
/// the pocket's half width 4 under its sides, kept (`8 int_4^R (R - rho) rho acos(4 / rho)
/// drho`, Simpson over 2e6 spans: 1.099434423 at d = 2, 1.1e-5 .. 1.9e-7 for the four sizes
/// just past the floor's width 1.5). d = 2 (#7) 9354.766111138, the pin's own figure; 1.505,
/// 1.501, 1.503, 1.504 (#22, #25, #28, #31) 9372.100976986, 9372.223790344, 9372.162431513,
/// 9372.131716114. Cut under the sides ([`scx_blend::WallFoot::CutUnder`], the owner's ruling
/// d7, the case's own 9353.6667) the whole ring: 9353.666676715 at d = 2.
///
/// `20516-chamfer-key-top-edges-ending-on-a-shoulder-chamfer-d1-2` #10, #13 (row `PF5564`,
/// coordinator ruling 12-18 on review 1218zz35: d7 under D69 A holds for a chamfer ending on a
/// cone too). The key's two outer upright edges (#10) and the one at x = 1.5 (#13) chamfered 1.2
/// each take the whole triangular prism `1.2^2 / 2 * 30` = 21.6, the tips of the prisms in the
/// shoulder cone's ring near z = 0 with them. The case's figure for #10, 25490.949376675, keeps
/// those tips: each `int_0.3^1.5 dx int_(13.3 - x)^13 max(12 - rho, 0) dy` = 0.000223980534 (the
/// inner integral in closed form, midpoints in x, 2e5 steps). So #10 is 25490.949376675 - 2 x
/// 0.000223980534 = 25490.948928714 and #13 21.6 more, 25512.548928714 (the case's body before
/// the chamfers, 25534.148928714 by its own method, less one prism): the chamfer cut under
/// ([`scx_blend::WallFoot::CutUnder`]). By default (row `PF5612`, Brett D69; the coordinator's
/// ruling 12-19) each chamfer stops on the cone carried on as its own solid within the band's
/// box, the tips kept: t2's Stop truths, the case's 25490.949376675 and 25512.549152695. The
/// pin refuses both (status 1001); scx-blend `key_on_shoulder_chamfer`.
///
/// `4055-chamfer-bar-edge-over-joined-pin` #3 (row `PF5612`, Brett D69 12-18: by default a
/// chamfer stops on the walls beside its edge carried on through the face). The pin r 8 stands
/// under the bar's floor and the floor edge's chamfer 3 runs 1 past the pin's foot (y -8 ..
/// -7), so it stops on the pin's wall carried up into the bar and keeps
/// `int_-8^-7 (3 - (y + 10)) 2 sqrt(64 - y^2) dy` = 2.104508819 (midpoints, 2e6 spans): the
/// case's `pi 64 30 + 30000 - 450` = 35581.857894892 plus that, 35583.962403712. The case's
/// own figure is the cut under ([`scx_blend::WallFoot::CutUnder`]), which the pin builds here
/// (docs/12 `chamfer-cuts-under-a-wall-foot-by-default`).
///
/// `every-chamfer-pocket-rim-5-5-past-the-floor` #3 (row `PF5612`, Brett D69): the 60 x 40 x
/// 10 plate's pocket 30 x 20 x 5 has its rim chamfered 5.5 all round, 0.5 past the floor. By
/// default it stops on the floor carried on under the sides and keeps what lies below the
/// floor's plane: `21000 - int_0.5^5.5 (100 s + 4 s^2) ds` = 19278.333333333. The case's own
/// figure is the cut under (ruling d7, [`scx_blend::WallFoot::CutUnder`]), 19265.666666667,
/// the pin's (docs/12 `chamfer-cuts-under-a-wall-foot-by-default`).
///
/// Chamfers on curved faces (row `PF5783`, Brett D59): a chamfer's distance `d` is measured
/// along each face, so on a face whose section is a circle of radius `R` its foot lies the arc
/// `d` round it, a turn of `d / R`, where the cases' own figures take the chord `d`, a turn of
/// `2 asin(d / 2R)` (the pin's, docs/12 `chamfer-section-chord-setback`). Each truth is the
/// case's own method with the turn `d / R`; the same method with the chord's turn gives the
/// case's figure to 1e-12:
/// - `11991-chamfer-cylinder-edge-ending-on-a-round-tangent-line#0`: 11930.398193541801 + 6 A,
///   A = 0.5 d 2 sin t - 2 (t - sin t), t = 0.5 / 2 round the r 2 cylinder: 11931.109252931;
/// - `cov-fillet-section-chamfer-pipe-on-plate-2#3`: V0 = 24000 + 60 (100 pi - (100 acos 0.6 -
///   48)) plus 60 ((F2z - 10) - 50 (t - sin t)), F2z = 16 + 10 sin(atan2(-6, 8) + t), t = 2 /
///   10: 40264.329916673;
/// - `851-chamfer-knife-edge-tip-5#3`: V0 = 10 ((41 + 1/6 + 21) 21 - pi 21^2 / 4) less 10 times
///   the triangle tip, back foot, wall foot, `d R (1 - cos t) / 2`, less the wall's segment
///   `R^2 (t - sin t) / 2`, t = 5 / 21: 9581.529590180;
/// - the four `32020-chamfer-ball-pocket-ends-meet-*#4`: the block less the ball pocket R
///   (centre on the top face, s from the side the pocket breaks through) carried on by the
///   rim's cone to the foot at depth `R sin t`, `t = d / R`, each level's disc cut by the side
///   plane, by Gauss-Legendre on 200 panels split at the foot, the side's crossings and the
///   ball's: `x-plus` and `beside-seam` (10800, R 5, s 4, d 3.8) 10388.132431497, `y-plus`
///   (d 3.3) 10422.752332572, `y-minus` (72000, R 10, s 8, d 7.5) 68733.535027141;
/// - `pt-4952074070b19a50#0` (the pin test
///   `both_flat_face_rims_of_a_large_half_torus_blend_to_their_closed_forms`, the Ø1000 / Ø1
///   ring): `pi^2 a b^2` less both rims' chamfers 0.05 by Pappus (the pin test's own
///   `half_torus_rim_blend_takes` with the foot at the turn `d / b`), a 500, b 0.5:
///   1225.728817669; the two moments about the tube's centre cancel, so in closed form
///   `pi a b^2 (pi - 2 ((d / b) sin t + t - sin t))`, `t = d / b`. The test's two larger rings
///   by the same form: `pt-7185e676043b4b4c#0` (a 150, b 40, d 4) 2353399.329923568 and
///   `pt-fb315feef96198d4#0` (a 1500, b 400, d 40) 2353399329.923568;
/// - `pt-2a9feb56ac5daa17#0` and `pt-da065d23e5b038c4#0` (the pin test
///   `the_chamfer_ends_on_the_end_disc`): the 11991 section, 6 long, at both end positions:
///   11931.109252931;
/// - `pt-5f64a1061ca82937#0` (the pin test
///   `a_chamfer_or_round_of_a_half_capsule_s_outline_from_pole_to_pole_builds`, chamfer 1): the
///   half capsule r 5, straight 10, `pi 25 10 / 2 + 2 pi 125 / 3`, less 10 times the strip
///   between the circle `x = sqrt(25 - y^2)` and the line from (4, 0) to `(5 cos t, 5 sin t)`,
///   `t = 1 / 5`, and less `pi` times its first moment in x (the two quarter turns, by Pappus),
///   by the midpoint rule on 2e5 spans: 641.876437819;
/// - `851-chamfer-knife-edge-tip-2-box-less-cylinder#3` and `851-chamfer-knife-edge-tip-2-sketched#3`:
///   the tip 5's form at d 2, `t = 2 / 21`: 9590.75975448754 (the cases' 9590.75939500446 is
///   the chord's, within their default tolerance).
/// - the 23 calls whose round `R` runs past a corner rounded `r < R` (row `PF7558`; the last 23
///   rows): the solid's own prism, uprights and straight lengths, and at each such corner the
///   corner's ball rolled on along the crease of the larger rounds
///   (`scx_testkit::tight_corner::holds`), which slices of the space the ball leaves agree with to
///   2e-8. The pin's patch there was no ball's until its #42251 (repin c44). With that
///   patch's closed form `R ((R^2 - r^2) tan(t / 2) + r^2 t / 2) / 3` at a turn `t` in its place each
///   sum gives the volume the pin had before to 3e-11 mm3, so nothing else of the shape differs. They are
///   the wedges, the pocket and the notched prism of
///   `same_convexity_valence3_unequal_radii_exact_corners`, the #17346 block and pockets, #11429's
///   prism and #15487's plates (whose `expected` volumes are the pin patch's).
///
/// The rows of `15505`, `18823` and `23831` (row `PF1992`, rulings D59, D70 = B): a chamfer stands
/// its distance along each face at every station, in the plane square to the edge. The body before
/// it by its own form, less the chamfer by integrals apart from both kernels: sections square to a
/// closed edge, and over an open one the height between the chord and the faces, clipped at the end
/// faces. Two orders agree to 1e-7 or better. `18823`'s groove is read from the case's body (radius
/// 2.999971230, its axis 2.499976 over the slope); its two windows named for bands that overlap
/// under the pin's law have bands 0.0024 and 0.0071 apart under this one. `23831`'s own figure,
/// 33218.6226954, lays strips by distance, not along the faces.
/// `2893-chamfer-two-distances-elliptical-rim#3` the same way, its two orders 1e-6 apart: scx is 2.7e-5
/// under it, 4e-7 mm over the 67 mm^2 of the chamfer, whose net states 1e-5 mm (4e-7 of the volume).
///
/// The rows of the pin tests' chamfers (`pt-*`), `13682`, `14073#6`, `3779` and `4332` are the same
/// law's by the same integrals, each figure's bound 5e-5 or better (the lofts') and mostly 1e-8 of
/// it: a chain up to a cusp of two rounds (both hands, 0.714460 off the block's 7632.672167),
/// crossing cylinders, hole mouths, the open sloped boss (the half picked), a corner onto a
/// rim's round (closed form), crossing pipes, the square-to-circle loft's rims, spline rims. scx is
/// 4.2e-4 under `4332`'s, half a millionth of a mm over its band.
///
/// With the chord's turn each form gives the pin's recorded volume to 1e-9.
///
/// Three pin tests' calls whose Sampled builds the pin's volume cannot judge (row `PF7569`), as it
/// has another law or refuses them:
/// - `pt-68829d71fe5d5c98#0` and `pt-e2e8f591029a1450#0`, the pin's
///   `chamfer_ends_at_a_pole_of_a_narrow_sphere_slice` at d 0.5 and 1: the slice, by Pappus
///   `(pi / 6) (125 (1 - c) + 343 (1 + c)) / 3`, `c = cos 136.398 deg`, less scx-blend
///   `tests/pole_chamfer.rs`'s `chamfer_at_pole_volume` with the foot `d` round the ball (D59), 800
///   Simpson panels each way: 52.707112691 and 48.745648277. A net's cut meets them to 2.4e-6 mm3,
///   so they are held to 1e-7.
/// - `pt-6d530d9364573fab#0`: the narrowing wall's part, `32 (70 - (9 - 9 pi / 4) - 10 (2 + 3.6) / 2)` =
///   1282.194671058, less what the rolling ball takes off by `rollover.rs`'s integral, 1.100133998
///   (the pin refuses it, bug:roll-over-across-end-face-refused).
///
/// `1080-fillet-sloped-basin-1-mm-rim-r4` #3 (row `PF9311`, Brett D134: a round wider than the side beside
/// it keeps that side's far edge): the ball of 4 is tangent
/// to the front wall and passes through the rim's front edge `y = 0`, `z = 30`, its centre at `(-0.792591582, 26.079311466)`,
/// and what lies over its section between the end walls, `30 + z` long at `z`, is 16.939741210 of the
/// 144533.333333333. The case's own figure, 144511.514675570, is
/// the round rolled past the rim, the pin's (docs/12 `keep-edges-narrowing-plate-rolls-past`); scx-blend
/// `basin_walls::a_lone_round_wider_than_the_rim_keeps_it_unless_asked_to_roll_past` holds both.
///
/// `17991-fillet-neck-underside-round-then-head-bottom-round-r8` #8 (row `PF11284`): the case brackets its
/// truth in 2315 mm3, wide enough for a wrong body. After the neck's round only 2 of the head's front wall
/// are left under the neck, so the second ball of 8 rolls on that round, 16 from its centre curve, where the
/// neck is within 18.61 of the middle, and on the wall outside it. The part after the first round is
/// 265435.859058 (Pappus over the sole, the two quarter arcs and the sides); the second takes what lies under
/// its ball up to the line where the two touch. Midpoint sums over the edge's length and the depth give
/// 264415.2833, .2166, .1935 and .1855 from 500 x 200 steps, doubled each time, which run to 264415.181 with
/// about 0.005 open. The pin's 264415.181240 is inside; no more is claimed for it. scx refuses the
/// call; it had cut the plain round along the whole edge, `84 * 64 (1 - pi / 4)` = 1153.699474, and left
/// 264282.159584.
///
/// `21345-fillet-roof-slopes-with-a-0-016-strip-between-them-r2` #5: the case brackets its truth in
/// 264.5 mm3 and the pin refuses the call, so nothing else judged it. The pentagon under the slopes
/// `z = 70.01 - (57.01 / 45) |x|`, cut at 70, 10 thick, is 37354.499211. At a distance `s` in from the nearer
/// slope each of the four rounds takes `2 - sqrt(4 - (2 - s)^2)` of the thickness; over the line at that
/// distance from the middle (or from the strip, for `s` under 0.0062) to the side, that leaves 37105.114462.
///
/// `38749-chamfer-round-a-slanted-hole-rim` #6 (row `PF12090`): the hole of 2.011 about `(4.314, 20.029)`, its rim
/// on the plane `z = x + 9.07` chamfered 0.739 under the top `z = 15`. The part before it is 19552.585683053.
/// The chamfer stands 0.739 along the plane square to the rim, and 0.739 of arc along the wall's section
/// in the plane square to the rim (D59), at every station; what lies over its chords and under both faces is
/// 3.429976525 by midpoint sums of 3200 x 800 and 6400 x 1600 steps, 2e-7 apart. The case's own
/// figure pairs the feet by one ball that touches both faces, 0.739 only in the ball's own tangent planes: the
/// same sum over its feet gives the case's 3.685437, 7.4% more. scx is 2.3e-6 over the truth.
///
/// `core3433-fillet-four-box-edges-full-round-on-a-loft-top-r35` holds no truth here: its calls
/// are [`AMBIGUOUS`].
const TRUTHS: [(&str, usize, f64, f64); 142] = [
    // the hole's rim chamfered past the slanted face's edge, D59 at every station (row PF12090)
    (
        "38749-chamfer-round-a-slanted-hole-rim",
        6,
        19_549.155_706_6,
        1e-9,
    ),
    // the cases' own closed forms, exact: they name no tolerance and the pin refuses both calls,
    // so 1e-3 was all that judged them
    (
        "20515-chamfer-plate-end-top-and-bottom-d6-meeting-in-a-ridge",
        3,
        6_600.0,
        ACCURACY,
    ),
    (
        "20515-chamfer-pocket-floor-edges-beside-a-slot-d1-5",
        7,
        6_200.0,
        ACCURACY,
    ),
    (
        "21345-fillet-roof-slopes-with-a-0-016-strip-between-them-r2",
        5,
        37_105.114_462,
        ACCURACY,
    ),
    (
        "17991-fillet-neck-underside-round-then-head-bottom-round-r8",
        8,
        264_415.181,
        4e-8,
    ),
    // the wall's round of 5 keeps the far edge of its 4 mm face (row PF7336, Brett D123): the
    // case's 9242.426134805 and 42 * 4 (5 - sqrt(5^2 - 1^2)) not taken
    (
        "12342-round-wall-and-ledge-edges-r5-refused",
        0,
        9259.39758123,
        ACCURACY,
    ),
    (
        "1080-fillet-sloped-basin-1-mm-rim-r4",
        3,
        144_516.393_592_123,
        1e-10,
    ),
    ("pt-68829d71fe5d5c98", 0, 52.707112691, 1e-7),
    ("pt-e2e8f591029a1450", 0, 48.745648277, 1e-7),
    ("pt-6d530d9364573fab", 0, 1281.094537061, ACCURACY),
    ("pt-0c7bbf68a370706b", 0, 7_631.957_707, ACCURACY),
    ("pt-cf738cf7be887bc0", 0, 7_631.957_707, ACCURACY),
    (
        "2893-chamfer-two-distances-elliptical-rim",
        3,
        1_726.176_501_500,
        2e-8,
    ),
    (
        "chamfer-slot-back-wall-across-a-rounded-groove-0-2-fits",
        25,
        7_931.918_989_840,
        ACCURACY,
    ),
    (
        "chamfer-slot-back-wall-across-a-rounded-groove-0-4",
        25,
        7_931.837_122_072,
        ACCURACY,
    ),
    (
        "15505-chamfer-end-cap-between-two-faces-of-one-cylinder",
        3,
        4819.022041216,
        ACCURACY,
    ),
    (
        "15505-chamfer-end-cap-on-one-cylinder-face",
        3,
        4820.007726444,
        ACCURACY,
    ),
    (
        "18823-chain-and-wall-window-s1p65-top5p1-d0p4-bands-apart",
        3,
        4961.623517436,
        ACCURACY,
    ),
    (
        "18823-chain-and-wall-window-s1p65-top5p15-d0p4-bands-apart",
        3,
        4961.623517436,
        ACCURACY,
    ),
    (
        "18823-chain-and-wall-window-s1p65-top5p2-d0p3881-bands-apart",
        3,
        4961.640372235,
        ACCURACY,
    ),
    (
        "18823-chain-and-wall-window-s1p75-top5p05-d0p4-bands-apart",
        3,
        4961.623517436,
        ACCURACY,
    ),
    (
        "18823-chain-and-wall-window-s1p75-top5p1-d0p4-bands-overlap-refused",
        3,
        4961.623517436,
        ACCURACY,
    ),
    (
        "18823-chain-and-wall-window-s1p75-top5p15-d0p376-bands-apart",
        3,
        4961.656998741,
        ACCURACY,
    ),
    (
        "18823-chain-and-wall-window-s1p75-top5p2-d0p3557-bands-apart",
        3,
        4961.683732398,
        ACCURACY,
    ),
    (
        "18823-chain-and-wall-window-s1p8-top5-d0p4-bands-apart",
        3,
        4961.623517436,
        ACCURACY,
    ),
    (
        "18823-chain-and-wall-window-s1p8-top5p05-d0p4-bands-overlap-refused",
        3,
        4961.623517436,
        ACCURACY,
    ),
    (
        "18823-chain-and-wall-window-s1p85-top4p95-d0p4-bands-apart",
        3,
        4961.623517436,
        ACCURACY,
    ),
    (
        "18823-chain-and-wall-window-s1p85-top5p1-d0p3616-bands-apart",
        3,
        4961.676112546,
        ACCURACY,
    ),
    (
        "18823-chain-and-wall-window-s1p9-top4p95-d0p4-bands-apart",
        3,
        4961.623517436,
        ACCURACY,
    ),
    (
        "18823-chamfer-slot-wall-edge-running-on-into-a-round",
        3,
        4961.739517436,
        ACCURACY,
    ),
    (
        "23831-chamfer-chain-folds-onto-a-step-over-a-cove",
        9,
        33218.643167300,
        ACCURACY,
    ),
    (
        "20515-chamfer-rounded-block-top-loop-past-the-corner-radius-d3",
        6,
        11378.530964914873,
        ACCURACY,
    ),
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
    (
        "4782-fillet-two-end-verticals-past-a-full-round",
        3,
        23515.857399105,
        ACCURACY,
    ),
    ("pt-390d2b9d8eb655cf", 0, 561.216717781, ACCURACY),
    ("pt-bd0da9f55677d1b6", 0, 571.876557235, ACCURACY),
    ("pt-f38950df50bcefe4", 0, 540.0, ACCURACY),
    (
        "14283-chamfer-tangent-bore-edges",
        3,
        741_058.092_27,
        ACCURACY,
    ),
    ("pt-6a66dd49329cd077", 0, 19_802.721_206_994, ACCURACY),
    ("pt-86bf41bb3c2578d7", 0, 19_812.582_963_299, ACCURACY),
    ("pt-f83c36b60ad650e8", 0, 19_851.506_021_428, ACCURACY),
    (
        "3295-fillet-three-concave-edges-of-a-tripod-corner-r2",
        9,
        256101.2162008435,
        ACCURACY,
    ),
    (
        "3295-fillet-three-convex-edges-of-a-tripod-corner-r2",
        9,
        255898.7837991565,
        ACCURACY,
    ),
    (
        "20980-fillet-four-rim-edges-of-a-sphere-dimple-across-a-flat-and-cone-crease-r4",
        8,
        DIMPLE_R4_VOLUME,
        DIMPLE_R4_BOUND / DIMPLE_R4_VOLUME,
    ),
    (
        "20515-chamfer-bore-edge-under-a-square-pocket-d2",
        7,
        9354.766111138,
        ACCURACY,
    ),
    (
        "20515-chamfer-bore-edge-under-a-square-pocket-d2",
        22,
        9372.100976986,
        ACCURACY,
    ),
    (
        "20515-chamfer-bore-edge-under-a-square-pocket-d2",
        25,
        9372.223790344,
        ACCURACY,
    ),
    (
        "20515-chamfer-bore-edge-under-a-square-pocket-d2",
        28,
        9372.162431513,
        ACCURACY,
    ),
    (
        "20515-chamfer-bore-edge-under-a-square-pocket-d2",
        31,
        9372.131716114,
        ACCURACY,
    ),
    (
        "20516-chamfer-key-top-edges-ending-on-a-shoulder-chamfer-d1-2",
        10,
        25490.949376675,
        ACCURACY,
    ),
    (
        "20516-chamfer-key-top-edges-ending-on-a-shoulder-chamfer-d1-2",
        13,
        25512.549152695,
        ACCURACY,
    ),
    (
        "4055-chamfer-bar-edge-over-joined-pin",
        3,
        35583.962403712,
        ACCURACY,
    ),
    (
        "every-chamfer-pocket-rim-5-5-past-the-floor",
        3,
        19278.333333333,
        ACCURACY,
    ),
    (
        "11991-chamfer-cylinder-edge-ending-on-a-round-tangent-line",
        0,
        11931.109252931,
        1e-9,
    ),
    (
        "cov-fillet-section-chamfer-pipe-on-plate-2",
        3,
        40264.329916673,
        ACCURACY,
    ),
    ("851-chamfer-knife-edge-tip-5", 3, 9581.529590180, ACCURACY),
    (
        "32020-chamfer-ball-pocket-ends-meet-at-side-x-plus",
        4,
        10388.132431497,
        ACCURACY,
    ),
    (
        "32020-chamfer-ball-pocket-ends-meet-beside-seam",
        4,
        10388.132431497,
        ACCURACY,
    ),
    (
        "32020-chamfer-ball-pocket-ends-meet-at-side-y-plus",
        4,
        10422.752332572,
        ACCURACY,
    ),
    (
        "32020-chamfer-ball-pocket-ends-meet-at-side-y-minus",
        4,
        68733.535027141,
        ACCURACY,
    ),
    ("pt-4952074070b19a50", 0, 1225.728817669, ACCURACY),
    ("pt-7185e676043b4b4c", 0, 2353399.329923568, ACCURACY),
    ("pt-fb315feef96198d4", 0, 2353399329.923568, ACCURACY),
    ("pt-2a9feb56ac5daa17", 0, 11931.109252931, ACCURACY),
    ("pt-da065d23e5b038c4", 0, 11931.109252931, ACCURACY),
    ("pt-5f64a1061ca82937", 0, 641.876437819, ACCURACY),
    (
        "851-chamfer-knife-edge-tip-2-box-less-cylinder",
        3,
        9590.75975448754,
        ACCURACY,
    ),
    (
        "851-chamfer-knife-edge-tip-2-sketched",
        3,
        9590.75975448754,
        ACCURACY,
    ),
    ("pt-cb52cc8dd37b5b7d", 0, 59644.331499413, ACCURACY),
    ("pt-3f6b12ca506f4361", 0, 27644.458028064, ACCURACY),
    ("pt-63c9730d5caefe57", 0, 15931.596586425, ACCURACY),
    ("pt-0f9096fb11969558", 0, 12208.663466092, ACCURACY),
    ("pt-5d15dafa28871b8e", 0, 9168.680537595, ACCURACY),
    ("pt-5dc59f2019e81603", 0, 6557.756521098, ACCURACY),
    ("pt-a3c4a19f5471b367", 0, 4215.840250937, ACCURACY),
    ("pt-186afd8434ea1115", 0, 59644.288464991, ACCURACY),
    ("pt-9ecde5ae981c34e9", 0, 27644.082282098, ACCURACY),
    ("pt-a49c343304c7d40f", 0, 15930.099288631, ACCURACY),
    ("pt-aac9a175300f2db0", 0, 12205.967559710, ACCURACY),
    ("pt-44a9ac321149d726", 0, 9163.917216148, ACCURACY),
    ("pt-5dfe25dc6faa0d9b", 0, 6549.178324293, ACCURACY),
    ("pt-546daa1ef1720eaf", 0, 4199.074220985, ACCURACY),
    ("pt-bff6e1ecb2035e58", 0, 10844.661657511, ACCURACY),
    ("pt-b77293b139cc8232", 0, 10861.040033280, ACCURACY),
    ("pt-6431e16cd9777ac8", 0, 39253.161768114, ACCURACY),
    ("pt-fb8155277699ed74", 0, 14139.827006997, ACCURACY),
    ("pt-00927897da02a1ad", 0, 14204.752302347, ACCURACY),
    ("pt-258ae7be7cdb13bd", 0, 15341.557264847, ACCURACY),
    (
        "11429-fillet-upright-at-17-degree-turn-after-top-rounds-r1",
        6,
        32645.589255266,
        ACCURACY,
    ),
    (
        "15487-fillet-pocket-floor-edges-past-the-corner-round-r3",
        8,
        12522.582228105,
        ACCURACY,
    ),
    (
        "15487-fillet-pocket-floor-loop-past-the-corner-round-r8-in-a-plate",
        8,
        98705.576502697,
        ACCURACY,
    ),
    ("pt-0608568c3da11c37", 0, 6_235.540_144_164, 1e-8),
    ("pt-062092aada2c187e", 0, 17_488.560_030_000, 1e-8),
    ("pt-13d2f6e682a7698b", 0, 52_424.062_870_841, 1e-8),
    ("pt-1eb2438bd17c225e", 0, 52_424.062_870_841, 1e-8),
    ("pt-3b55f1bc13b899e2", 0, 17_402.433_840_000, 1e-8),
    ("pt-3fda36a3bf0ff26c", 0, 52_424.062_870_841, 1e-8),
    ("pt-416c6b8d70b96c11", 0, 52_424.062_870_841, 1e-8),
    ("pt-416c88890bc0b66b", 0, 2_392.932_493_975, 1e-8),
    ("pt-50744c125cca2ce4", 0, 6_235.540_144_164, 1e-8),
    ("pt-535c0ebe3b8b3b72", 0, 6_235.540_144_164, 1e-8),
    ("pt-3f7ae0dd18cfc3ea", 0, 211.670_091_700, 2e-8),
    ("pt-580e872f8f129860", 0, 213.278_644_573, 2e-8),
    ("pt-66300e06a28183d2", 0, 9_328.385_133_873, 1e-8),
    ("pt-66cbaf1639d3bf45", 0, 52_424.062_870_841, 1e-8),
    ("pt-76ea88e024c55d81", 0, 52_424.062_870_841, 1e-8),
    ("pt-8017e134989c69e0", 0, 52_424.062_870_841, 1e-8),
    ("pt-845c0b4b9f857c13", 0, 16_544.687_310_065, 1e-8),
    ("pt-8640f74a95368b7e", 0, 16_547.731_035_979, 1e-8),
    ("pt-8b48a432e594b060", 0, 1_652.264_189_327, 1e-8),
    ("pt-92e80737ea55f341", 0, 52_424.062_870_841, 1e-8),
    ("pt-93c8cb20ea20bcd1", 0, 211.450_260_259, 2e-8),
    ("pt-9c4050fffb0588f5", 0, 17_402.433_840_000, 1e-8),
    ("pt-a8149a29ed226a70", 0, 16_544.687_310_065, 1e-8),
    ("pt-b1fb511519270cf2", 0, 9_329.487_634_738, 1e-8),
    ("pt-b35beecd3c55ed55", 0, 16_547.731_035_979, 1e-8),
    ("pt-b6dbe384fadc2b72", 0, 1_659.368_773_699, 1e-8),
    ("pt-bac8e6ead49a6121", 0, 17_488.560_030_000, 1e-8),
    ("pt-cf4c586a424c6c69", 0, 52_424.062_870_841, 1e-8),
    (
        "13682-chamfer-one-arc-of-a-square-to-circle-loft-rim-d1",
        0,
        17_510.869_540_000,
        1e-8,
    ),
    (
        "14073-fillet-eight-edges-along-a-chamfer-of-a-drafted-rounded-block-r1",
        6,
        69_225.775_492_199,
        1e-8,
    ),
    ("3779-chamfer-all-spline-spans", 3, 5_499.580_238_893, 1e-8),
    (
        "4332-two-distance-chamfer-of-spline-rim",
        3,
        22_030.825_631_292,
        2e-8,
    ),
    // The case's own figure with the wall's foot the arc 1 round the shaft (D59): V0 less 12
    // times the triangle of the edge (8, 6), (7, 6) and the foot 0.1 rad on, and the segment
    // 50 (0.1 - sin 0.1).
    (
        "36165-chamfer-an-upright-edge-beside-a-cylinder-seam",
        4,
        8_882.951_895_107,
        1e-8,
    ),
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
    /// Meeting the truth only bounds the result ([`crate::wide_truths`]).
    bounds_only: bool,
    /// The case expects a refusal.
    refusal_expected: bool,
    /// The case takes a body or a refusal (`solid_or_refused`): the words a refusal it takes
    /// says (its `refusal`, empty for any).
    refusal_accepted: Option<String>,
}

/// The bound a case's `expected.volume_increase_over` and `volume_increase_upper_mm3`
/// give: the body named and the most the call may add, none where the case names
/// neither; refused, as the pin's runner refuses it (#31486), where only one is given or
/// the bound is not finite and positive.
pub fn increase_bound(e: &Json) -> Result<Option<(&str, f64)>, &'static str> {
    match (
        e.get("volume_increase_over"),
        e.get("volume_increase_upper_mm3"),
    ) {
        (None, None) => Ok(None),
        (Some(Json::String(over)), Some(upper)) => match upper.as_f64() {
            Some(u) if u.is_finite() && u > 0.0 => Ok(Some((over.as_str(), u))),
            _ => Err("volume_increase_upper_mm3 must be finite and positive"),
        },
        _ => Err("volume_increase_over and volume_increase_upper_mm3 must be provided together"),
    }
}

/// Whether `got` is strictly above `base` and at most `upper` above it ([`increase_bound`]).
pub fn increase_met(base: f64, upper: f64, got: f64) -> bool {
    let increase = got - base;
    increase > 0.0 && increase <= upper
}

/// A call's hand-derived volume: a value within the case's tolerance (the rig's rule), or an
/// interval `[lo, hi]` the volume lies in (a case that brackets its truth, as blend-track's
/// stand-ins do where no closed form exists).
#[derive(Clone, Debug, PartialEq)]
enum Truth {
    Point(f64, Json),
    Interval(f64, f64),
    /// A volume strictly above the unchanged operand's `base` by at most `upper` mm³: a case
    /// whose truth is a bound on what the call adds (`expected.volume_increase_over` names the
    /// operand, `volume_increase_upper_mm3` the bound; the pin's runner since #31486).
    Increase {
        base: f64,
        upper: f64,
    },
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

    /// The truth [`increase_bound`] gives, its base the named body's volume measured
    /// here from the case's records.
    #[expect(
        clippy::panic,
        reason = "a test helper: a case that does not open or measure fails the test"
    )]
    fn increase(e: &Json, recs: &serde_json::Map<String, Json>) -> Option<Truth> {
        let (over, upper) = increase_bound(e).unwrap_or_else(|why| panic!("{why}"))?;
        let record = recs
            .get(over)
            .unwrap_or_else(|| panic!("no volume baseline body {over}"));
        let opened = open(record).unwrap_or_else(|w| panic!("baseline {over} opens: {w}"));
        let base = scx_volume(&opened.body)
            .unwrap_or_else(|w| panic!("volume not measured for {over}: {w}"));
        Some(Truth::Increase { base, upper })
    }

    fn met_by(&self, got: f64) -> bool {
        match self {
            Truth::Point(want, tol) => within(got, *want, tol),
            Truth::Interval(lo, hi) => (*lo..=*hi).contains(&got),
            Truth::Increase { base, upper } => increase_met(*base, *upper, got),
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
    /// A build inside a truth too wide to call it right (`built bounded`, [`crate::wide_truths`]).
    Bounded,
    Met,
}

fn verdict(c: &Call, l: &Land) -> Verdict {
    match l {
        Land::Built { volume, .. } => match (&c.truth, volume) {
            _ if c.refusal_expected => Verdict::Missed,
            (Some(Truth::Ambiguous(_)), _) => Verdict::Ambiguous,
            (Some(t), Ok(v)) if t.met_by(*v) && c.bounds_only => Verdict::Bounded,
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

/// The calls with no truth that the pin refuses and scx builds proved: `(case, call, volume)`,
/// scx's volume under Prove with nothing Sampled, or the exact one where the entry says so. A Sampled
/// build of one is judged by it, in the
/// place of the pin's. That is a comparison with Prove only: no truth and no pin volume stands
/// behind it, so `sampled` on such a line says that the two modes agree, not that either is right.
const PROVED_VOLUMES: &[(&str, usize, f64)] = &[
    // the pin: too large, it builds at a radius of 3.7148749999989743. Compared with Prove only:
    // Sample's 29812.248313 is 0.000498 mm3 off, 1.67e-8 of it
    (
        "17224-fillet-three-rim-edges-of-a-sphere-cut-by-a-cylinder-r6",
        5,
        29_812.247_815,
    ),
    // the pin refuses it, as its edge runs on into one not asked. Not compared with Prove: an
    // integral without a kernel (docs/research/88, "PF8645 as built"), 49713.28247 and
    // 49713.28248 at its two step counts. Both modes owe the touch beside the net (PF8734)
    (
        "1207-fillet-bar-top-edge-after-boss-arc-round-partial-chain",
        3,
        49_713.282_476,
    ),
    // Exact, not Prove's: the pin test open_sloped_boss_end_refusals_name_the_interior_peak_that_fits,
    // a boss of radius 3 under a top sloped by 30 degrees, a slot beside it. The rail of these radii
    // stays short of the slot's wall, and the round ends on the ball's section at the crest. The pin
    // refuses them as too large. The volume is the solid's closed form less the ball's own sections,
    // integrated over the picked part of the rim: Prove's is within 5e-7 mm3 of it, Sample's 1.6e-5
    ("pt-30766d488d4148e4", 0, 206.062_638),
    ("pt-9f5de007e06e2541", 0, 200.802_625),
    ("pt-3af10bc29d5fecdf", 0, 206.351_087),
    ("pt-4637a29d1934c95a", 0, 200.964_015),
    // Exact, not Prove's: the pin test a_crease_round_too_large_for_a_narrow_strip_is_refused_with_few_polls,
    // a plate 20 x 40 x 2.4 with corners of 2 whose top crease is rounded 0.5 past a strip 0.4 high
    // (scx-blend's crease_strip_fit.rs has it on exact faces). The ball rolls on the top and the sides, so
    // at z over 1.9 the outline is the plate's, 0.5 - sqrt(0.25 - (z - 1.9)^2) further in: its area
    // integrated over z, and less fifteen holes of radius 1. The pin refuses both as too large
    ("pt-31897917449c8f18", 0, 1_905.543_098),
    ("pt-7250ec28dbb27d98", 0, 1_792.445_763),
];

/// Named open sheets whose area is compared with the one recorded under Prove, in the place of the
/// pin's, which differs by a listed bug: `(case, call, area)`. `sampled` on such a line says that
/// Sample agrees with that area and with the pin's holes, and nothing of whether the area is right.
const PROVED_AREAS: &[(&str, usize, f64)] = &[
    // the pin: 1841.318129, its shared corner weight (bug:g2-setback-fill-hooks, in [`DIFFERS`])
    ("cov-fillet-g2-oblique-three-edge-corner", 3, 1_839.490_138),
];

/// The verdict on scx's landing beside the pin's: a Sampled build lands `sampled` where it
/// meets its truth or, with no truth, the pin's volume ([`sampled::passes`]), and `MISSED`
/// otherwise, so the gate fails it as a built body missing its truth.
fn judged(c: &Call, scx: &Land, pin: &Land) -> Verdict {
    let v = verdict(c, scx);
    // a Sampled open sheet: sampled where its area is the pin's (or the recorded one, [`PROVED_AREAS`]) and
    // its holes as many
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
            } if h == holes => Some(
                PROVED_AREAS
                    .iter()
                    .find(|(case, call, _)| *case == c.case && *call == c.index)
                    .map_or(*p, |&(.., a)| a),
            ),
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
        _ => PROVED_VOLUMES
            .iter()
            .find(|(case, call, _)| *case == c.case && *call == c.index)
            .map(|&(.., v)| v),
    };
    let met = c
        .truth
        .as_ref()
        .map(|_| matches!(v, Verdict::Met | Verdict::Bounded));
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
        "bounded" => Verdict::Bounded,
        _ => Verdict::None,
    }
}

/// The rank a landing holds in the count (higher is further on).
fn rank(cat: &str, v: Verdict) -> u8 {
    match (cat, v) {
        (_, Verdict::Met) => 6,
        ("built" | "opened", Verdict::None | Verdict::Ambiguous | Verdict::Bounded) => 5,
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
            let listed = TRUTHS.iter().find(|(c, k, ..)| *c == name && *k == i);
            let truth = listed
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
                    own.then(|| {
                        Truth::read(&e["volume_mm3"], &e["tolerance"])
                            .or_else(|| Truth::increase(e, &recs))
                    })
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
                bounds_only: listed.is_none()
                    && crate::wide_truths::only_bounds(&name, &e["volume_mm3"], &e["tolerance"]),
                // a volume listed in TRUTHS replaces the case's expected refusal (row PF3326)
                refusal_expected: refusal_expected && listed.is_none(),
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
        // the plan's name is the trace cause's own (row PF3727)
        InsertError::Plan(PlanError::Trace { cause, .. } | PlanError::Read { cause, .. }) => {
            format!(" ({cause})")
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
    scx_run_read(c, |_, _| ()).0
}

/// [`scx_run`], and what `read` makes of the body it built (with the build's context, as
/// [`scx_built`] hands it), so a test that judges a call both ways builds it once. `None` where
/// the call builds no body (a `blend_setback_open` call, or one that lands without a body).
fn scx_run_read<T>(c: &Call, read: impl FnOnce(&Brep, &mut Cx) -> T) -> (Land, Option<T>) {
    if c.op == "blend_setback_open" {
        return (scx_opened(c), None);
    }
    let mut read = Some(read);
    let mut read_of = None;
    let land = scx_built_from(c, |body, changes, work, asks, cx, input| {
        let land = if crate::proofs::op_only().is_some() {
            // the cost tooling's like-for-like mode (`coord/pin-cost.sh`): the operation and its
            // volume, as the pin's recorder runs them, without the harness's checks
            Land::Built {
                volume: scx_volume(&body),
                contract: Ok(()),
                work,
                owed: sampled::owed(&body),
            }
        } else {
            boundaries::look_from(&body, input, changes);
            let contract = keeps_contract(&body, input, cx)
                .and_then(|()| forward::check(&body, one_size(asks), ZONE_DEFAULT));
            Land::Built {
                volume: scx_volume(&body),
                contract,
                work,
                owed: sampled::owed(&body),
            }
        };
        read_of = read.take().map(|f| f(&body, cx));
        land
    });
    (land.unwrap_or_else(|l| l), read_of)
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
    scx_built_under(c, crate::proofs::proofs(), read)
}

/// [`scx_built_from`] with the blend under `proofs`, whatever [`crate::proofs::VAR`] picks.
fn scx_built_under<T>(
    c: &Call,
    proofs: scx_brep::op::Proofs,
    read: impl FnOnce(Brep, &Changes, u64, &[BlendAsk], &mut Cx, &Brep) -> T,
) -> Result<T, Land> {
    let o = open(&c.record).map_err(Land::Input)?;
    let (asks, opts) = asks(c, &o)?;
    let doc = Document::default();
    let settings = crate::proofs::settings(BUDGET).with_proofs(proofs);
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
                // the pin's `Turn::MitreFirst` (#27140), as the rig reads it
                Some(Some("mitre_first" | "mitre-first")) => Turn::MitreFirst,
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
    /// The count file, and its Sample file.
    counts: Counts,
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
    counts: counts!("fillets_pin_tests"),
    outcomes: "fillets_pin_tests_outcomes.txt",
    calls: pt_calls,
};

/// blend-track's issue stand-ins ([`bt_corpus`]).
const BT: Side = Side {
    name: "fillets_bt",
    pin_record: "fillets_bt_pin.txt",
    counts: counts!("fillets_bt"),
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
        Verdict::Bounded => "bounded",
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
        bounds_only: c.bounds_only,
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
/// than with a roll-on piece, the pin's 10 faces. Front first, the concave round is traced
/// from its tangent end as the pin's `c3_trace_start` starts it (row PF5581), and its two
/// patches of the same canal surface join into one face (the summed areas of the former
/// roll-on piece and its neighbour match the joined face's): the same counts as concave
/// first, the pin's 10 faces and 14 vertices. The volumes stay the quadrature's, so the order
/// changes the shape, not the counts. scx's 23 edges to the pin's 22 (one collapsed edge at
/// the vanishing section) is row PF5691. Before PF5581 the front-first order kept the roll-on
/// piece (row `BL47b`, PF842): 11 faces, 26 edges, 16 vertices.
#[test]
fn the_peg_s_rounds_in_turn_run_on_over_a_fitted_end_arc() {
    let cs = calls();
    let joined = (10, 23, 14);
    for (case, truth, want) in [
        (
            "report-peg-front-round-then-concave-round-r2",
            9_399.383_265_9,
            joined,
        ),
        (
            "report-fillet-edge-tangent-at-one-end-into-cylinder",
            9_399.383_265_9,
            joined,
        ),
        (
            "report-peg-front-round-r1-5-then-concave-round-r3",
            9_432.862_229_5,
            joined,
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

/// Row PF4468: under Sample a link with one vanishing end (its faces meet tangentially there)
/// is traced sampled from that end, as the pin's trace starts at its tangent point
/// (`fillet_solver::p4::c3_trace_start`) and runs away from it, where main traced the whole
/// chain certified toward the end. The peg's front round after its concave round (edge 1,
/// vanishing at t 1) and the tube joint's two rounds whose ends meet tangentially (edges 16
/// and 19) build under Sample with the sampled trace's mark, Prove's volume and counts, the
/// peg's joint as the pin's (10 faces, row PF3332). Measured op-only (not asserted: the
/// budget's units do not follow the cost): peg 9.7G to 3.0G, tube 5.2G to 0.65G under Sample.
#[test]
fn a_round_with_one_tangent_end_is_sampled_from_that_end() {
    use scx_brep::op::{Proofs, decided};
    let cs = calls();
    for (case, index) in [
        ("report-peg-concave-round-then-front-round-r2", 3),
        (
            "16654-fillet-tube-joint-through-its-cylinders-own-splits-r4",
            20,
        ),
    ] {
        let c = cs
            .iter()
            .find(|c| c.case == case && c.index == index)
            .unwrap();
        let read = |b: Brep, _: &Changes, work: u64, _: &[BlendAsk], _: &mut Cx, _: &Brep| {
            let counts = (b.faces().len(), b.edges().len(), b.vertices().count());
            let traced = decided(&b).iter().any(|(_, o)| *o == Owed::SampledTrace);
            (scx_volume(&b).unwrap(), counts, traced, work)
        };
        let (pv, pc, pt, _) = scx_built_under(c, Proofs::Prove, read).unwrap();
        let (sv, sc, st, _) = scx_built_under(c, Proofs::Sample, read).unwrap();
        assert!(!pt && st, "{case}: marks {pt} {st}");
        assert!((sv - pv).abs() <= 1.0e-6 * pv, "{case}: {sv} != {pv}");
        assert_eq!(sc, pc, "{case}");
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
        COUNTS.bless(&count, &table);
        assert!(fails.is_empty(), "{}", fails.join("\n"));
        return;
    }
    fails.extend(COUNTS.moved_gaps(&count));
    let (at, expected) = (COUNTS.at(), COUNTS.expected());
    let blessed: BTreeMap<&str, (&str, &str, bool, &str)> = expected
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
                "{}: lands worse than {at:?} records: {} {}",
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
                "{}: lands `{}` where {at:?} records another at the same rank: judge \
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
                "{}: scx's volume {s:.9} is not the pin's {p:.9}, and {at:?} records no \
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

/// One answer every run (PF2408): a march that stalls, `pt-13a20d764d5c5b14`'s, lands to the
/// bit the same run after run in one process, and the same on one worker as on several running
/// it at once. (First asked of `pt-2ed1184276428415`, whose stall text moved between two bless
/// runs by a code change, PF2346's settled creeping leg, not a varying march; since row PF7410
/// that one is refused too large, at the pin's own fit. Since #4037 this one is too, as the pin
/// refuses it: its march still stalls, sooner, and the refusal names the size that fits.)
#[test]
fn a_stalled_march_lands_the_same_every_run_and_on_any_worker_count() {
    let cs = calls_in(&pt_corpus(), |n| n == "pt-13a20d764d5c5b14");
    if cs.is_empty() {
        return;
    }
    for c in &cs {
        let first = guarded(|| scx_run(c));
        assert!(
            matches!(first, Land::Refused(_)) && first.why().contains("blend_too_large"),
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

/// A march stalls where its ball has no place left (#2399): there the plane of the section touches
/// the curve of the ball's centres, and the feet move without bound toward that place. Steps read
/// over the knot's one span crept to a stall about 4e-5 before it, 1.1e-3 mm, where the ball has a
/// place on either side.
/// - `pt-13a20d764d5c5b14`: a ball of 2 rolls up a plane that falls by 3.8 over 32 and inside a
///   cylinder of 3 whose axis is at z = 4. Its centre stands 2 over the plane and 1 off the axis,
///   so it is highest 1 over the axis. The ball turns back there, at 0.2069 of the edge, and since
///   #4037 the look ahead says so before the march stalls: the round is refused as too large.
/// - `pt-2ed1184276428415`: a ball of 4 rolls inside a cylinder of 5 along an ellipse of half axes
///   `a = 35.92648267163861` and 5, on a plane whose normal's z is 0.1391731009600654. Its centres
///   are an ellipse of a fifth the size, 28.46 further along the long axis: with `s` its
///   parameter, `tan s tan t = -(5 / a)^2` and the centre at `s` lies in the section at `t`. The
///   parameter is that pair's, solved outside scx by bisection.
#[test]
fn a_stalled_march_gets_to_where_its_ball_has_no_place_left() {
    for c in &calls_in(&pt_corpus(), |n| n == "pt-13a20d764d5c5b14") {
        let land = guarded(|| scx_run(c));
        assert!(
            matches!(land, Land::Refused(_)) && land.why().contains("blend_too_large"),
            "{}: {} {}",
            c.case,
            land.category(),
            land.why()
        );
    }
    let (case, last, within) = ("pt-2ed1184276428415", -0.922_424_108_934_942, 1e-7);
    for c in &calls_in(&pt_corpus(), |n| n == case) {
        let land = guarded(|| scx_run(c));
        let why = land.why();
        let t = why
            .split_once("stalls at t = ")
            .and_then(|(_, rest)| rest.split_once(':'))
            .and_then(|(t, _)| t.parse::<f64>().ok());
        assert!(
            t.is_some_and(|t| (t - last).abs() < within),
            "{case}: the last place is at {last}: {why}"
        );
    }
}

/// Row PF3955: two pin tests the pin refuses as too large before any run is traced
/// (`fit_of_end_past_side_edges`, "builds at a Radius of 3.970440963887304" and "at a Distance
/// of 0.9774168909669765"). Under Sample their trace is the pin's sampled one, which stalls or
/// loses its rail where the certified pieces would have chosen the centre curve's route; the
/// refusal is named by the same fit the pin asks, so it lands as the pin's, too large at its
/// fit (the class the count lines record), not unsupported.
#[test]
fn a_sampled_trace_that_stalls_is_refused_by_the_pins_past_side_fit() {
    use scx_brep::op::Proofs;
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    for case in ["pt-2ed1184276428415", "pt-c968874193b59312"] {
        let cs = calls_in(&dir, |n| n == case);
        let c = cs.first().expect("the case is in the pin tests' corpus");
        let land = scx_built_under(c, Proofs::Sample, |_, _, _, _, _, _| ())
            .expect_err("the pin refuses it");
        assert!(
            matches!(land, Land::Refused(_)) && land.why().contains("blend_too_large"),
            "{case}: {} {}",
            land.category(),
            land.why()
        );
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

/// The pin's `relative_volume_expectation_requires_a_positive_bounded_increase` (#31486): a
/// truth relative to an unchanged operand takes a volume strictly above the operand's and at
/// most its bound above it, and a case names both the operand and a finite positive bound or
/// neither.
#[test]
fn an_increase_truth_needs_a_positive_bounded_increase() {
    let bound = |e: Json| increase_bound(&e).map(|b| b.map(|(o, u)| (o.to_owned(), u)));
    assert_eq!(bound(serde_json::json!({})), Ok(None));
    assert_eq!(
        bound(serde_json::json!({
            "volume_increase_over": "b7",
            "volume_increase_upper_mm3": 100.0
        })),
        Ok(Some(("b7".to_owned(), 100.0)))
    );
    for upper in [
        serde_json::json!(0.0),
        serde_json::json!(-1.0),
        serde_json::json!("1"),
    ] {
        let e = serde_json::json!({
            "volume_increase_over": "b7",
            "volume_increase_upper_mm3": upper
        });
        assert!(
            bound(e).is_err_and(|w| w.contains("finite and positive")),
            "{upper}"
        );
    }
    for e in [
        serde_json::json!({ "volume_increase_over": "b7" }),
        serde_json::json!({ "volume_increase_upper_mm3": 1.0 }),
    ] {
        assert!(bound(e).is_err_and(|w| w.contains("provided together")));
    }
    // a 10 mm cube grown to 11 x 10 x 10 adds 100 mm³
    let up_to = |upper| Truth::Increase {
        base: 1000.0,
        upper,
    };
    assert!(up_to(100.0).met_by(1100.0));
    assert!(!up_to(99.0).met_by(1100.0));
    // the unchanged body adds nothing, and less is not an increase
    assert!(!up_to(100.0).met_by(1000.0) && !up_to(100.0).met_by(999.0));
}

/// Every [`TRUTH_CALLS`] entry names a blend call of a blend-track case that holds a truth, and
/// no other call of that case does but those [`TRUTHS`] works out, the named call included
/// (the table's own check; a renamed case or a moved call fails).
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
        // a call [`TRUTHS`] re-truths holds its truth there (`PF3899`'s 20515 block)
        let want: &[usize] = if worked.contains(&call) { &[] } else { &[call] };
        assert_eq!(held, want, "{name}");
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
        side.counts.bless(&count, &table);
        return;
    }
    let gaps = side.counts.moved_gaps(&count);
    let (at, expected) = (side.counts.at(), side.counts.expected());
    let blessed: BTreeMap<&str, (&str, &str, &str)> = expected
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
    let fails = worse.iter().map(|r| {
        format!(
            "{}: lands worse than {at:?} records: {}",
            r.key,
            r.scx.why()
        )
    });
    // The same rank, another line: a cause moved inside its class (TG81).
    let moved = rows.iter().filter_map(|r| {
        let (c, v, line) = blessed.get(r.key.as_str())?;
        let (now, was) = (rank(r.scx.category(), r.verdict), rank(c, verdict_of(v)));
        super::bless::moved_at_equal_rank(line, &count_line(r), was, now).then(|| {
            format!(
                "{}: lands `{}` where {at:?} records another at the same rank: judge the \
                 change, then bless",
                r.key,
                count_line(r)
            )
        })
    });
    let fails: Vec<String> = fails.chain(moved).chain(gaps).chain(checks).collect();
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

/// For each three-sided corner patch of `b` (a NURBS face with one side collapsed to a point)
/// and each of its other sides, how many of 999 points of the side have the patch's outward
/// normal against the neighbour's. The patch is smooth across every side.
fn turned_sides(b: &Brep) -> Vec<Vec<usize>> {
    use scx_brep::{EdgeShape, UseGeom};
    use scx_num::vector3d::Vec3;
    // the surface's normal points out of the body where the shell behind the face is solid's
    let out = |f: scx_brep::Face<'_>| {
        let [front, _] = f.record().sides;
        let region = b.shell(front).and_then(|s| b.region(s.record().region));
        if region.is_some_and(scx_brep::Region::is_solid) {
            -1.0
        } else {
            1.0
        }
    };
    let normal = |u: scx_brep::Use<'_>, f: f64| {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            unreachable!("a side with no pcurve");
        };
        let at = curve.point(interval.min() + f * (interval.max() - interval.min()));
        let above = [scx_nurbs::Approach::Above; 2];
        Vec3::from(u.face().surface().normal(at, above).unwrap()) * out(u.face())
    };
    b.faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Nurbs(_)))
        .filter(|f| f.uses().count() == 4)
        .filter(|f| {
            f.uses()
                .any(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
        })
        .map(|f| {
            f.uses()
                .filter(|u| !matches!(u.edge().shape(), EdgeShape::Collapsed))
                .map(|u| {
                    let mut others = u.edge().uses().filter(|o| o.face().id() != f.id());
                    let other = others.next().unwrap();
                    let at = |i: u32| f64::from(i) / 1000.0;
                    (1..1000)
                        .filter(|&i| normal(u, at(i)).dot(normal(other, at(i))) <= 0.0)
                        .count()
                })
                .collect()
        })
        .collect()
}

/// Row PF1602 (BPT5-2): `pt-72731fcb88060fbd` and `pt-7985d5007c939fb5`, whose round on
/// edge 13 runs on before its start across the domain's end of a NURBS support with a period.
/// The rail spans were enclosed on the first piece's polynomial continued past that end, a
/// sheet off the surface (0.37 mm from the net row at the run's start), so the rail was
/// refused as off its support (`geom_rail_off`). The support is now unrolled across its
/// period, the end a knot line the march crosses, and the rail lies on the surface. Both now
/// reach the mixed corner at v8 and build there (row PF1683: the ribs' plane is the pin's and
/// a marched rib is refitted on even spans), keeping scx's contract. The extended round's rib is
/// the straight line in its parameters (row PF7352, as the pin's here: its ends differ by under
/// 1% of the domain), which puts the volumes on the pin's; a plane left them 0.02 and 0.008 off.
/// Volumes that near do not show a short strip turned over, so the patch's normal is read
/// against its neighbours' all along its sides ([`turned_sides`]).
#[test]
fn a_rail_run_on_across_a_periodic_net_s_end_stays_on_it() {
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    for (key, pin) in [
        ("pt-72731fcb88060fbd", 367_488.184_467),
        ("pt-7985d5007c939fb5", 367_485.567_712),
    ] {
        let cs = calls_in(&dir, |n| n.contains(key));
        let c = cs.first().expect("the case is in the pin tests' corpus");
        let (land, turned) = scx_run_read(c, |b, _| turned_sides(b));
        assert_eq!(land.category(), "built", "{key}: {}", land.why());
        // two patches of three sides, none turned over anywhere
        assert_eq!(turned, Some(vec![vec![0; 3]; 2]), "{key}");
        if let Land::Built {
            contract, volume, ..
        } = &land
        {
            assert!(contract.is_ok(), "{key}: {contract:?}");
            let v = volume.as_ref().unwrap();
            assert!((v - pin).abs() < 1e-3, "{key}: {v} against {pin}");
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

/// Row PF5487 (t2 1218zd): #851's arc round at the wall's full height (R10 on the top edge of
/// the concave R21 wall, call 3) with the back face, the plane y = 0 (`FaceId(1)`), written
/// as its own NURBS net over [-100, 100]^2: the same uv, trims and picks. The round's top foot
/// at the middle stands 0.92 past that face; the face is proved a plane over itself and the
/// foot's point on it, so the round is the overflow's, rolled over onto it as onto the plane
/// (row BL16), not traced from a quarter in (which refuses it as passing over the front
/// face). Under Prove and under Sample it builds the plane's body: 9011.12040509 mm^3, the
/// pin's. The genuine curved end face beside it is scx-blend's
/// `screw_blade_cap_arc::inner_cap_arcs_round_r_2_in_both_modes`.
#[test]
fn a_wall_round_past_a_back_plane_written_as_a_net_builds_as_on_the_plane() {
    use scx_brep::op::Proofs;
    const BUILT: f64 = 9_011.120_405_09;
    let cs = calls_of(|n| n == "851-fillet-arc-top-edge-full-wall-height");
    let c = cs.iter().find(|c| c.index == 3).expect("call 3");
    let o = open(&c.record).unwrap();
    let (asks, opts) = asks(c, &o).unwrap_or_else(|l| panic!("{} {}", l.category(), l.why()));
    let back = scx_brep::FaceId::from_raw(1);
    let face = o.body.face(back).unwrap();
    let scx_surface::Surface::Plane(p) = face.surface() else {
        panic!("the back face is a plane");
    };
    for (u, v) in [(0.0, 0.0), (50.0, 0.0), (0.0, 50.0)] {
        let q = face.surface().point(scx_num::vector2d::Point2::new(u, v));
        assert!(q.y.abs() <= 1e-9, "the back face is y = 0: {q:?}");
    }
    let square = scx_num::extent2d::Extent2d::from_bounds(-100.0, -100.0, 100.0, 100.0).unwrap();
    let net = p.to_nurbs(&square).unwrap();
    let mut draft = o.body.clone().into_draft();
    draft.face_mut(back).unwrap().surface = scx_surface::Surface::Nurbs(std::sync::Arc::new(net));
    let twin = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (name, body) in [("plane", &o.body), ("net", &twin)] {
            let settings = crate::proofs::settings(BUDGET).with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let b = scx_blend::blend_with(body, &asks, &opts, &mut cx)
                .unwrap_or_else(|e| panic!("{name} {proofs:?}: {}", landed(&e).why()))
                .done
                .body;
            let v = scx_volume(&b).unwrap();
            assert!(
                (v - BUILT).abs() <= 1e-6,
                "{name} {proofs:?}: {v} against {BUILT}"
            );
        }
    }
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
    // the pin has 12: two gap faces on the extended cone where the run-ons end past the zone
    // (row PF4342, its `bevel_gap_patch`). The cone runs on over them here, as the analytic
    // cone, its own continuation, does (row PF6495)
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
    // the pin has 12: two gap faces on the extended cone where the run-ons end past the zone
    // (row PF4342, its `bevel_gap_patch`). The cone runs on over them here, as the analytic
    // cone, its own continuation, does (row PF6495)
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

/// Row PF5642, the pin's `round_on_noisy_cylinders::rounds_as_the_exact_wedge_does`
/// (`pt-f3e98520707d64ab`, the raked wedge whose rounds are noisy NURBS cylinders): the r
/// 0.854 end rounds roll on off the r 1.2 round onto the faces beside, and the rolled-on rail
/// leaves its new face again and meets that support's extended domain (the pin's
/// `SetupOffsetExtension` box) part way to the join. The pin's trace ends there and its
/// rollover retraces past the exit; here the leg is handed over to the roll-on past the
/// exit, as the pin's, not run out (it refused `trace_roll_on` when it ran out). The pin's
/// own bound: its volume within 1e-7 of the exact wedge's, here of the pin's recorded volume.
#[test]
fn a_noisy_wedge_s_end_round_hands_its_rolled_on_legs_over_at_their_supports_boxes() {
    // the pin's volume (`fillets_pin_tests_pin.txt`, f64 bits 412215452da7a485)
    const PIN: f64 = 592_546.589_169_637;
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    let cs = calls_in(&dir, |n| n.contains("pt-f3e98520707d64ab"));
    let c = cs.first().expect("the case is in the pin tests' corpus");
    let land = scx_run(c);
    let Land::Built {
        volume, contract, ..
    } = &land
    else {
        panic!("{} {}", land.category(), land.why());
    };
    assert_eq!(contract, &Ok(()));
    let v = *volume.as_ref().unwrap();
    assert!((v - PIN).abs() <= 1e-7 * PIN, "{v} against the pin's {PIN}");
}

/// Row PF1671:the window rims `pt-5a695c98decf372e` and `pt-a07a0ddc624c7b7e`, whose rounds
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

/// Row PF3747 (the `TurnNet` site's twin): `pt-9c4050fffb0588f5`'s turn mitre solves on its
/// rounds' nets. Under Prove and Defer the nets are proved and nothing is marked decided; under
/// Sample they are the pin's sampled fit, the body says so, and it is the same body: built, its
/// volume the proved one's within the sampled fit's tolerance. Since row PF3825 the rounds into
/// the corner are traced by samples (the pin's trace), so their nets are the sampled trace's
/// (`Decided { SampledTrace }`) where before a certified trace's net was fitted by `TurnNet`.
/// Since row PF1955 (the loft's walls run on past their faces, ruled) the sampled side rails
/// end off the side edge within their bounds, in mirror directions; the corner is still the
/// pin's mitre (their crossings along the side edge are one) and both end on the pin's one
/// side vertex at that crossing (`RailXEdgeuse`): the Sample body has the Prove body's
/// vertices, edges and faces, and passes the Full check clean.
#[test]
fn a_turn_mitre_s_nets_are_sampled_decisions_under_sample_only() {
    use scx_brep::op::{Proofs, WarningKind, decided, sampled_warnings};
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    let cs = calls_in(&dir, |n| n.contains("pt-9c4050fffb0588f5"));
    let c = cs.first().expect("the case is in the pin tests' corpus");
    let run = |proofs| {
        scx_built_under(c, proofs, |body, _, _, _, cx, _| {
            let turned = decided(&body)
                .iter()
                .filter(|(_, o)| matches!(o, Owed::TurnNet | Owed::SampledTrace))
                .count();
            let found = scx_check::check(&body, cx, scx_check::Scope::Full)
                .unwrap_or_else(|e| panic!("{proofs:?}: check {e:?}"));
            assert!(
                found.class == scx_check::Class::Solid
                    && found.list.is_empty()
                    && found.undecided.is_empty(),
                "{proofs:?}: {} {:?} undecided {:?}",
                found.class.name(),
                found.list,
                found.undecided
            );
            // the four corners' ribs, met by the march, are proved on both nets (row `PF8080`)
            let ribs = sampled_warnings(&body)
                .iter()
                .filter(|w| {
                    matches!(
                        w.kind,
                        WarningKind::Sampled {
                            owed: Owed::RibTangentEnd
                        }
                    )
                })
                .count();
            assert_eq!(ribs, 0, "{proofs:?}");
            let shape = [
                body.vertices().count(),
                body.edges().count(),
                body.faces().count(),
            ];
            (scx_volume(&body), turned, shape)
        })
        .unwrap_or_else(|l| panic!("{proofs:?}: {} {}", l.category(), l.why()))
    };
    let (proved, none, shape) = run(Proofs::Prove);
    assert_eq!(none, 0, "Prove marks no decision");
    assert_eq!(run(Proofs::Defer).1, 0, "Defer marks no decision");
    let (sampled, turned, sampled_shape) = run(Proofs::Sample);
    assert!(turned > 0, "Sample marks the turned nets' edges decided");
    assert_eq!(
        sampled_shape, shape,
        "the pin's topology: one side vertex a corner"
    );
    let (p, s) = (proved.expect("a volume"), sampled.expect("a volume"));
    assert!((p - s).abs() <= 1e-6 * p.abs(), "volumes {p} and {s}");
}

/// Row PF3825: the pin's `blends_turn_round_a_corner_a_ten_thousandth_of_a_degree_off_straight`
/// chamfers (kinks 1e-5 to 3e-4 degrees), on the pin's own plates. Under Sample the two
/// chamfers into the mitred corner are traced by samples (the pin's trace, `SampledTrace`), and
/// the mitre still meets: a plane chamfer's rails are its planes' meeting line, not the sampled
/// foot's rigid copy, whose stand-off the mitre reads `1 / sin(kink)` larger (before, the
/// corner was refused apart). Each builds, under every mode, the Prove body's volume.
#[test]
fn near_straight_chamfers_traced_by_samples_mitre_under_every_mode() {
    use scx_brep::op::Proofs;
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    for case in [
        "pt-4f40478b61f3ce9a",
        "pt-bd34913b6505b311",
        "pt-c7f587c8da3a92a1",
        "pt-d3245f0460c846b5",
    ] {
        let cs = calls_in(&dir, |n| n.contains(case));
        let c = cs.first().expect("the case is in the pin tests' corpus");
        let run = |proofs| {
            scx_built_under(c, proofs, |body, _, _, _, _, _| scx_volume(&body))
                .unwrap_or_else(|l| panic!("{case} {proofs:?}: {} {}", l.category(), l.why()))
                .expect("a volume")
        };
        let proved = run(Proofs::Prove);
        for proofs in [Proofs::Defer, Proofs::Sample] {
            let v = run(proofs);
            assert!(
                (v - proved).abs() <= 1e-9 * proved,
                "{case} {proofs:?}: {v} against {proved}"
            );
        }
    }
}

/// Row PF3747 (the `MitreTrace` site's twin): solidcraft#20980's four rim rounds across a
/// crease (`fillets_bt`, call 8). Under Sample the turn mitre's nets are the pin's sampled fits,
/// and the intersector's branch on them is not certified to the tolerance: the rib is taken on
/// the pin's sampled check and marked decided (`Decided { MitreTrace }`), where before the
/// corner was refused. Under Prove and Defer nothing is marked so, and the body builds as
/// before.
#[test]
fn a_net_mitre_s_uncertified_branch_is_a_sampled_decision_under_sample_only() {
    use scx_brep::op::{Proofs, decided};
    let dir = bt_corpus();
    if !dir.is_dir() {
        return;
    }
    let name = "20980-fillet-four-rim-edges-of-a-sphere-dimple-across-a-flat-and-cone-crease-r2";
    let cs = calls_in(&dir, |n| n == name);
    let c = cs
        .iter()
        .find(|c| c.index == 8)
        .expect("the case is in blend-track's corpus");
    let run = |proofs| {
        scx_built_under(c, proofs, |body, _, _, _, _, _| {
            decided(&body)
                .iter()
                .filter(|(_, o)| *o == Owed::MitreTrace)
                .count()
        })
        .unwrap_or_else(|l| panic!("{proofs:?}: {} {}", l.category(), l.why()))
    };
    assert_eq!(run(Proofs::Prove), 0, "Prove marks no decision");
    assert_eq!(run(Proofs::Defer), 0, "Defer marks no decision");
    assert!(run(Proofs::Sample) > 0, "Sample marks the rib decided");
}

/// Row PF4442: blend-track's 18653 tilted crease (`r0-47`, call 6) under Sample, the
/// `MitreTrace` site's rib re-traced by the pin's sampled spans. The two rounds' nets meet
/// nearly tangent near their rails' crossing (normals some `1e-8` apart at the rib's end), the
/// certified march's chords there shrank to `1e-6` and wandered across the ill-conditioned
/// crossing, and its last span turned `0.44` rad: the body failed the check
/// (`CurveShape:Radius` `6.5e-7`, `TrimShape:Sharp` on both rounds). Traced between its two
/// ends by the pin's two-point intersection, as the pin's intersector traces with "Certify
/// geometry" off, the rib is smooth: the body checks clean, the rib is still marked decided,
/// and the volume is the pin's within the corpus's bar ([`differs`]).
#[test]
fn a_net_mitre_s_sampled_rib_is_retraced_by_the_pins_spans_and_checks_clean() {
    // the pin's volume (`fillets_bt_pin.txt`, f64 bits 40a3f3281fbca24e)
    retraced_rib_checks_clean(
        "18653-fillet-two-top-edges-meeting-at-a-concave-crease-sketched-tilt-62-r0-47",
        6,
        2_553.578_367_132_962,
    );
}

/// Row PF4442: blend-track's 20980 dimple (`r2`, call 8) under Sample, three mitre ribs
/// re-traced where the nets nearly touch and do not cross (a gap of `3e-7` to `8e-7`, normals
/// `4e-15` to `5e-4` from parallel): each rib is traced between its given ends by the pin's
/// two-point intersection, its spans judged by the pin's measure. The body
/// checks clean at the pin's volume.
#[test]
fn a_net_mitre_s_near_touching_ribs_are_retraced_on_the_guides_points_and_check_clean() {
    // the pin's volume (`fillets_bt_pin.txt`, f64 bits 412a72c712b71307)
    retraced_rib_checks_clean(
        "20980-fillet-four-rim-edges-of-a-sphere-dimple-across-a-flat-and-cone-crease-r2",
        8,
        866_659.536_552_996_3,
    );
}

/// A blend-track call under Sample whose `MitreTrace` rib is re-traced (row PF4442): the body
/// checks clean (the result's sampled marks aside, no failure of a Sample build), the rib is
/// marked decided, and the volume is `pin`'s within the corpus's bar.
fn retraced_rib_checks_clean(name: &str, index: usize, pin: f64) {
    use scx_brep::op::{Proofs, decided};
    let dir = bt_corpus();
    if !dir.is_dir() {
        return;
    }
    let cs = calls_in(&dir, |n| n == name);
    let c = cs.iter().find(|c| c.index == index);
    assert!(c.is_some(), "{name}#{index} is in blend-track's corpus");
    let Some(c) = c else { return };
    let built = scx_built_under(c, Proofs::Sample, |body, changes, _, _, _, operand| {
        let doc = Document::with_resolution(body.resolution());
        let (v, _, _) = super::checks::checked_from(&body, operand, changes, &doc);
        let marked = decided(&body)
            .iter()
            .filter(|(_, o)| *o == Owed::MitreTrace)
            .count();
        (v, marked, scx_volume(&body))
    });
    let why = built
        .as_ref()
        .err()
        .map(|l| format!("{} {}", l.category(), l.why()));
    assert!(why.is_none(), "{why:?}");
    let Ok((verdict, marked, volume)) = built else {
        return;
    };
    // the test's own mode is the harness's, Prove by default: the result's sampled marks are
    // no failure of the body here, only of a Prove build
    let failing: Vec<String> = match &verdict {
        scx_rig::check::Verdict::Fails(kinds) => kinds
            .iter()
            .filter(|k| !k.starts_with("prove_made_"))
            .cloned()
            .collect(),
        scx_rig::check::Verdict::Clean | scx_rig::check::Verdict::Warned { .. } => Vec::new(),
    };
    assert!(failing.is_empty(), "{verdict:?}");
    assert!(marked > 0, "the rib is decided by the MitreTrace site");
    assert!(volume.is_ok(), "the body has a volume: {volume:?}");
    let v = volume.unwrap_or(f64::NAN);
    assert!(
        (v - pin).abs() <= (1e-7 * pin).max(1e-3),
        "{v} vs the pin's {pin}"
    );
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

/// Row PF6951: a slot's five edges with the bore under it rounded 1, where a strip of the bore's
/// face 0.5 wide is all there is between the slot and the bore's end wall (#22150, its call 7):
/// too large in both modes, as the pin refuses it, and the size the refusal names under Sample
/// builds a solid with no Full-check finding.
#[test]
fn the_size_named_beside_the_bore_s_strip_builds() {
    let dir = bt_corpus();
    if !dir.is_dir() {
        return;
    }
    let name = "22150-fillet-slot-rim-in-bore-beside-a-0-5-strip-r1";
    let cs = calls_in(&dir, |n| n == name);
    let c = cs.iter().find(|c| c.index == 7).expect("the case's call 7");
    let Ok(o) = open(&c.record) else {
        panic!("{name}: its body does not open");
    };
    let Ok((mut asks, opts)) = asks(c, &o) else {
        panic!("{name}: its asks are not read");
    };
    let doc = Document::default();
    let settings = crate::proofs::settings(BUDGET).with_proofs(scx_brep::op::Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let fits = match scx_blend::blend_with(&o.body, &asks, &opts, &mut cx) {
        Err(InsertError::TooLarge { fits, .. }) => fits,
        Err(e) => panic!("{name}: {e:?}"),
        Ok(_) => panic!("{name}: builds"),
    };
    assert!(fits > 0.4 && fits < 0.5, "{name}: names {fits}");
    for a in &mut asks {
        a.size = scx_blend::Size::Radius(mm(fits));
    }
    let b = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
        .unwrap_or_else(|e| panic!("{name} at {fits}: {e:?}"));
    let found = scx_check::check(&b.done.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        found.class == scx_check::Class::Solid && found.list.is_empty(),
        "{name} at {fits}: {:?}",
        found.list
    );
    let took = scx_volume(&o.body).unwrap() - scx_volume(&b.done.body).unwrap();
    assert!(took > 0.0, "{name} at {fits}: takes {took}");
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
/// a solid with no Full-check finding, owing only its net's floor spans (row PF8087); the check leaves the two legs' cylinders against the
/// seam's net round undecided (the general intersector refuses a procedural operand), row
/// PF2335, except where the corner pole read decides them (PF2643, below).
#[expect(
    clippy::panic,
    clippy::expect_used,
    reason = "a test helper: a case that does not build, or lands wrong, fails the test"
)]
fn a_spline_mitre_round_runs_on_the_centre_ellipse(name: &str, pin: f64, nets: usize) {
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    let cs = calls_in(&dir, |n| n.contains(name));
    let c = cs.first().expect("the case is in the pin tests' corpus");
    // the call is built once: the landing's checks, then the Full check of the same body
    let (land, read) = scx_run_read(c, |body, cx| {
        let found = scx_check::check(body, cx, scx_check::Scope::Full)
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
    // row PF8087: the net's spans that stopped at the bisection floor, said on its rails
    assert_eq!(*owed, Some(Owed::NetSpanFloor), "{name}");
    let v = volume.clone().expect("the volume");
    assert!(
        (v - pin).abs() <= 1e-9 * pin,
        "{name}: {v} against the pin's {pin}"
    );
    match read {
        Some(Ok(())) => {}
        Some(Err(why)) => panic!("{name}: {why}"),
        None => panic!("{name}: no body to check"),
    }
}

// The pin's volumes (`fillets_pin_tests_pin.txt`, f64 bits 40c1dfea39939c45,
// 40b03c4a3c2fc44e, 40b974bfbb5b15e4, 40b02bd951e4afa1, 40c1dd99f715551c): 60 degrees
// R 1.7, 30 degrees R 1.7, 45 degrees R 1.95, 30 degrees R 1.9, and 60 degrees R 1.9,
// which built before only by the pin's retry (sampled, `Owed::PinRetry`). The last column is
// how many pairs the Full check leaves undecided (above); row PF5286: none now, the legs'
// cylinders against the seam's round decided where the round vanishes at the seam's tip (its
// run proved within the allowance of the cylinders is their touch, `scx-check` `cross::corner`
// `vanishing_run`). One test a case (they were one
// loop of seven, 327 s on CI, the difftest job's tail).
macro_rules! spline_mitre_case {
    ($test:ident, $name:literal, $pin:expr, $nets:expr) => {
        #[test]
        fn $test() {
            a_spline_mitre_round_runs_on_the_centre_ellipse($name, $pin, $nets);
        }
    };
}

spline_mitre_case!(
    a_round_over_the_pin_s_spline_mitre_seam_runs_on_the_centre_ellipse_60_degrees_r_1_7,
    "pt-0de850a5863d4d42",
    9_151.829_882_098_487,
    0
);
// row PF2438: 30 degrees R 1.7's two pairs are decided by the rim contact (the band counts
// only a slope row against the rest's sign), Solid with no findings
spline_mitre_case!(
    a_round_over_the_pin_s_spline_mitre_seam_runs_on_the_centre_ellipse_30_degrees_r_1_7,
    "pt-1706c53358de6b42",
    4_156.289_980_874_468,
    0
);
spline_mitre_case!(
    a_round_over_the_pin_s_spline_mitre_seam_runs_on_the_centre_ellipse_45_degrees_r_1_95,
    "pt-79376c5043f77c86",
    6_516.748_952_572_674,
    0
);
spline_mitre_case!(
    a_round_over_the_pin_s_spline_mitre_seam_runs_on_the_centre_ellipse_30_degrees_r_1_9,
    "pt-fb69463afbda2034",
    4_139.848_905_842_665,
    0
);
// row PF2643: 60 degrees R 1.9's two pairs (faces 0 and 1 against face 9) are decided by the
// corner pole read (`scx-check` `cross::corner`, a pole face read past its band on its own
// chart): Solid with no findings. As a sanity check, not a proof: a mesh scan of all 45 face
// pairs at chords 0.01 and 0.0025 mm finds no crossing.
spline_mitre_case!(
    a_round_over_the_pin_s_spline_mitre_seam_runs_on_the_centre_ellipse_60_degrees_r_1_9,
    "pt-03f7d800b1b08368",
    9_147.202_852_884_824,
    0
);
// row PF2221 slice 2: 45 degrees R 1.995 and 30 degrees R 1.99, whose march stalled near the
// seam's vanishing tip; now the closed-form run on the NURBS spine (rails its affine images,
// `closed::mitre`) (bits 40b972ae35d0cfc1, 40b023d4b48daee0)
spline_mitre_case!(
    a_round_over_the_pin_s_spline_mitre_seam_runs_on_the_centre_ellipse_45_degrees_r_1_995,
    "pt-2b540f49d49be709",
    6_514.680_508_661_958,
    0
);
spline_mitre_case!(
    a_round_over_the_pin_s_spline_mitre_seam_runs_on_the_centre_ellipse_30_degrees_r_1_99,
    "pt-c8f98506ad72dd3d",
    4_131.830_880_027_002,
    0
);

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
/// the side face's 7.5r extension (the pin's `IntersectionEndsOffFace`).
#[test]
fn bt_wrong_bodies_the_pin_refuses_are_refused() {
    for (case, call, why) in [(
        "20516-fillet-edge-and-crease-of-a-shallow-bend-r1-5",
        3,
        "blend_corner_solve",
    )] {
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

/// Blend-track stand-in 20980 r4 call #8 (credit @dudedagger42; rows PF2367, PF5486): the
/// sphere dimple's four rim edges across the flat bottom and the cone, rounded r 4. At each
/// crease point the plane/sphere round A and the cone/sphere round B meet at a side turn: their
/// mitre runs from X, where both are tangent to the flat, to x on A's rail on the flat, and B
/// is cut by the flat from x to the crease (the side cut). Derived independently (review
/// 1218n, +y; -y by reflection), with `rho = hypot(x, y)`, the cone `54 (rho - 33) = 59 z`,
/// the sphere of radius 20 about (38, 0, -6) and `L = hypot(54, 59)`: B's ball centre at
/// height h is `(u, v, h)`, `r = 33 + (59 h - 4 L) / 54`, `u = (r^2 + 38^2 + (h + 6)^2 -
/// 24^2) / 76`, `v = sqrt(r^2 - u^2)`; its section on `z = 0` from the cone's foot
/// (`h = 4 * 59 / L`) to A's rail (`hypot(x - 38, y) = sqrt(476)`) runs from the crease
/// point `low` to `x`, 0.55535426 long, and A and B meet from x up to X.
///
/// The pin refused this call up to d917cbe37f: it asked the side cut for a curve on the cone
/// from the -y corner's start to the +y corner's x, which lies 0.0341 off the cone. scx builds both corners in both modes. Each corner is
/// checked for the faces owning its edges (the side cut on the flat and B, not on A; the
/// mitre on A and B), its edges' ends at the derived points, and the two corners for
/// mirror symmetry; a check of the +y corner alone would pass a body joining the wrong pair.
#[test]
fn a_dimple_rim_round_across_a_crease_builds_both_side_turns() {
    let case = "20980-fillet-four-rim-edges-of-a-sphere-dimple-across-a-flat-and-cone-crease-r4";
    let cs: Vec<Call> = calls_in(&bt_corpus(), |n| n == case)
        .into_iter()
        .filter(|c| c.index == 8)
        .collect();
    assert_eq!(cs.len(), 1, "{case}#8");
    // the derived points on the +y side: the crease point, x and X
    let low = Point3::new(26.743_434_86, 19.333_615_60, 0.0);
    let x = Point3::new(27.021_952_67, 18.854_242_94, 0.0);
    let big_x = Point3::new(27.789_917_15, 15.043_595_44, 2.333_333_33);
    // the derived points are rounded to 1e-8; the vertices sit on them to the march's gap
    let near = 1e-5;
    let mirror = |p: Point3| Point3::new(p.x, -p.y, p.z);
    for proofs in [scx_brep::op::Proofs::Prove, scx_brep::op::Proofs::Sample] {
        let got = scx_built_under(&cs[0], proofs, |b, _, _, _, cx, _| {
            let full = scx_check::check(&b, cx, scx_check::Scope::Full)
                .map(|f| (f.class.name().to_owned(), f.list.len(), f.undecided.len()));
            // each edge's ends with the surfaces of the faces using it
            let mut edges: Vec<([Point3; 2], Vec<bool>)> = Vec::new();
            for e in b.edges() {
                let ends = [e.start().point(), e.end().point()];
                let planes = b
                    .faces()
                    .filter(|f| f.loops().any(|l| l.uses().any(|u| u.edge().id() == e.id())))
                    .map(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
                    .collect();
                edges.push((ends, planes));
            }
            // the dimple's vertices but a seam's: a periodic face's seam edge (one face on both
            // sides) splits the rim where it crosses, on one side only (the cone's at 35 degrees)
            let seams: Vec<Point3> = b
                .edges()
                .filter(|e| {
                    let mut owners: Vec<_> = b
                        .faces()
                        .filter(|f| f.loops().any(|l| l.uses().any(|u| u.edge().id() == e.id())))
                        .map(|f| f.id())
                        .collect();
                    owners.dedup();
                    owners.len() == 1
                })
                .flat_map(|e| [e.start().point(), e.end().point()])
                .collect();
            let points: Vec<Point3> = b
                .vertices()
                .map(|v| v.point())
                .filter(|p| p.distance(Point3::new(38.0, 0.0, 0.0)) <= 30.0)
                .filter(|p| seams.iter().all(|q| q.distance(*p) > near))
                .collect();
            (b.faces().count(), scx_volume(&b), full, edges, points)
        });
        let (faces, volume, full, edges, points) = match got {
            Ok(v) => v,
            Err(l) => panic!("{proofs:?}: {} {}", l.category(), l.why()),
        };
        // the sphere's seam ends at a corner of the rounds' chain (row PF6154), not inside
        // one round, which it parted before (9 faces); the cone's, inside one, parts none (row
        // PF7072)
        assert_eq!(faces, 7, "{proofs:?}: faces");
        let full = full.unwrap_or_else(|e| panic!("{proofs:?}: Full check: {e:?}"));
        assert_eq!(full, ("solid".to_owned(), 0, 0), "{proofs:?}: Full check");
        let volume = volume.unwrap();
        assert!(
            (volume - DIMPLE_R4_VOLUME).abs() <= DIMPLE_R4_BOUND,
            "{proofs:?}: volume {volume}, independent {DIMPLE_R4_VOLUME} +- {DIMPLE_R4_BOUND}"
        );
        let joins = |p: Point3, q: Point3| {
            edges.iter().filter(move |(ends, _)| {
                (ends[0].distance(p) <= near && ends[1].distance(q) <= near)
                    || (ends[0].distance(q) <= near && ends[1].distance(p) <= near)
            })
        };
        for side in [false, true] {
            let at = |p: Point3| if side { mirror(p) } else { p };
            let (low, x, big_x) = (at(low), at(x), at(big_x));
            // the side cut, x to the crease point: B's (a round) and the flat's, one edge
            let cut: Vec<_> = joins(x, low).collect();
            assert_eq!(cut.len(), 1, "{proofs:?} {side}: side cut x-low");
            let mut owners = cut[0].1.clone();
            owners.sort_unstable();
            assert_eq!(
                owners,
                [false, true],
                "{proofs:?} {side}: side cut on the flat and B"
            );
            // the mitre, X to x: both rounds', neither the flat's
            let mitre: Vec<_> = joins(big_x, x).collect();
            assert_eq!(mitre.len(), 1, "{proofs:?} {side}: mitre X-x");
            assert_eq!(
                mitre[0].1,
                [false, false],
                "{proofs:?} {side}: mitre on A and B"
            );
            // no edge joins this corner's x to the other corner's points
            let (ox, olow) = (mirror(x), mirror(low));
            assert_eq!(
                joins(x, olow).count() + joins(low, ox).count(),
                0,
                "{proofs:?}: across"
            );
        }
        // low, x and X on each side; the round over the cone's seam adds none (row PF7072)
        assert_eq!(
            points.len(),
            6,
            "{proofs:?}: the dimple's vertices {points:?}"
        );
        for p in &points {
            assert!(
                points.iter().any(|q| q.distance(mirror(*p)) <= near),
                "{proofs:?}: vertex {p:?} has no mirror image"
            );
        }
    }
}

/// [`a_dimple_rim_round_across_a_crease_builds_both_side_turns`]'s volume, derived without
/// the kernel (row PF5486): the body before rounding exactly, 866695.809350464 (the disc and
/// cone 871433.819808658 less the dimple 4738.010458194, the overlap of two circles
/// integrated over z), less what the two rounds take, each extended past the crease and the
/// pair's union taken (A 53.6517476 + B 83.7133931 - both 4.8544814 = 132.5106593, by
/// quadrature in each round's sweep coordinates, converged at three resolutions; a 6.4e7-point
/// Monte Carlo agrees within one sigma). The bound is the quadrature's 5e-5 plus the rounds'
/// fit: their faces' area (under 300 mm^2) times the resolution's approximation tolerance.
const DIMPLE_R4_VOLUME: f64 = 866_563.298_69;
const DIMPLE_R4_BOUND: f64 = 1.5e-3;

/// The 0.4 chamfer on the slot wall's edge running on into the round and the groove (case
/// 18823, row PF2489): the three faces of the tangent chain, on the wall and the slope's
/// pieces, are one group on one net, the round's link read against its edge on the joined
/// spine. Insert turns the wall's rail uses that take that edge's place the other way, so the
/// pin's three faces are one (21 faces, not the 23 of a face per link). The held chamfer (row
/// PF1992, rulings D59, D70 = B) turns at the chain's two joints, by 7.2e-5 and 1.52e-4 radians at
/// its feet on the groove and on the slope, too much for one face to bend over no tighter than its
/// edge does (row PF7141): two more faces. The turns are of the feet alone, each 0.4 along its face
/// in the plane square to the edge, by an integrator with no kernel. The volume is that
/// chamfer's: the sharp body's 4962.012995573 less 0.273478137, integrated with no kernel to 1e-7
/// on the body's own groove (radius 2.99997123, axis 2.499976 over the slope).
#[test]
fn chamfer_group_with_a_member_read_against_its_edge_turns_only_at_its_joints() {
    let cs = calls();
    let c = cs
        .iter()
        .find(|c| c.case == "18823-chamfer-slot-wall-edge-running-on-into-a-round" && c.index == 3)
        .unwrap();
    let joints = [
        (
            7.2e-5,
            Point3::new(1.124_506, -7.590_848, 7.011_370),
            Point3::new(1.368_035, -7.402_338, 6.893_362),
        ),
        (
            1.52e-4,
            Point3::new(1.564_865, -8.657_397, 6.241_321),
            Point3::new(1.822_969, -8.377_942, 6.082_222),
        ),
    ];
    let (faces, volume, built) = scx_built(c, |b, _, _, _, _| {
        // the model's groove is 2.9e-5 mm off the round figures the feet are for
        let built = joints.map(|(_, at, wall)| relations::turn_at(&b, at, wall, 2e-4));
        (b.faces().count(), scx_volume(&b).unwrap(), built)
    })
    .map_err(|l| l.why())
    .unwrap();
    for ((turn, at, _), built) in joints.into_iter().zip(built) {
        let built = built.unwrap_or_else(|| panic!("no edge at {at:?}"));
        assert!((built - turn).abs() <= 3e-6, "{at:?}: {built} for {turn}");
    }
    assert_eq!(faces, 21 + 2);
    assert!(
        (volume - 4_961.739_517_436).abs() <= 1e-5,
        "volume {volume}"
    );
}

/// Rows PF3808, PF3809: the pin's test case `pt-c74a6bf134757d2c` (and its twin
/// `pt-df526fda97704212`, the same input and call), whose rounds meet at a mitre. The pin
/// (22ba5d37ce) builds it valid: 18 faces, 40 edges, 24 vertices, volume 54445.418762915; scx
/// builds it too on certified nets. Eight smooth
/// joints between the blend's procedural faces (edges 40 to 47 of the body, a ring of faces 10
/// to 17) were left undecided by the Full check: no count proved their bands through the
/// edges, and a procedural pair without a band is refused before anything is asked. The two
/// faces' images along each edge, linked directly once no other search proves the band
/// (`scx-check` `band` module doc, "Linked where nothing else proves"), prove all eight: the
/// body is a solid with no finding and nothing undecided.
#[test]
fn a_mitre_net_s_smooth_joint_with_a_round_is_decided_through_the_images() {
    let dir = pt_corpus();
    if !dir.is_dir() {
        return;
    }
    for name in ["pt-c74a6bf134757d2c", "pt-df526fda97704212"] {
        let cs = calls_in(&dir, |n| n == name);
        let c = cs.first().expect("the case is in the pin tests' corpus");
        let read = scx_built(c, |body, _, _, cx, _| {
            let found = scx_check::check(&body, cx, scx_check::Scope::Full)
                .map_err(|e| format!("check {e:?}"))?;
            if found.class != scx_check::Class::Solid || !found.list.is_empty() {
                return Err(format!("{}: {:?}", found.class.name(), found.list));
            }
            if !found.undecided.is_empty() {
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

/// Row PF4301 (the `ExitSamples` site's census): the 31466 rounds traced from where a torus
/// and a cone touch, at r 0.1, 0.25, 0.5, 1, 2 and 3. Under Sample the march reads where each
/// rail leaves its face by samples of its feet (`Owed::ExitSamples`), where the certified
/// search halved every span of the small rounds to the floor. Each builds under Sample as
/// under Prove, with the Prove body's faces and volume, its exits marked decided; under Prove
/// none is. Row PF4468: each round's sampled trace now starts at its vanishing end (where the
/// torus and the cone touch) and runs away from it, so no exit is searched near that end and
/// none is read by samples; each carries the sampled trace's mark instead (the site's own twin
/// is scx-blend `trace::tests::sampled_exits_meet_the_certified_ones`).
#[test]
fn small_rounds_exits_read_by_samples_build_the_proved_body() {
    use scx_brep::op::{Proofs, decided};
    let cs = calls_of(|n| {
        n.starts_with("31466-fillet-") && n.ends_with("-traced-from-where-a-torus-and-a-cone-touch")
    });
    assert_eq!(cs.len(), 6, "the six radii");
    for c in &cs {
        let run = |proofs| {
            scx_built_under(c, proofs, |body, _, _, _, _, _| {
                let marks = decided(&body);
                let exits = marks
                    .iter()
                    .filter(|(_, o)| *o == Owed::ExitSamples)
                    .count();
                let traced = marks.iter().any(|(_, o)| *o == Owed::SampledTrace);
                (body.faces().count(), scx_volume(&body), exits, traced)
            })
            .unwrap_or_else(|l| panic!("{} {proofs:?}: {} {}", c.case, l.category(), l.why()))
        };
        let (faces, proved, none, untraced) = run(Proofs::Prove);
        assert_eq!(none, 0, "{}: Prove marks no decision", c.case);
        assert!(!untraced, "{}: Prove traces certified", c.case);
        let (sfaces, sampled, exits, traced) = run(Proofs::Sample);
        assert_eq!(sfaces, faces, "{}: faces", c.case);
        assert!(
            exits > 0 || traced,
            "{}: Sample marks its decisions",
            c.case
        );
        let (p, s) = (proved.expect("a volume"), sampled.expect("a volume"));
        assert!(
            (p - s).abs() <= 1e-6 * p.abs(),
            "{}: volumes {p} and {s}",
            c.case
        );
    }
}

// ---------------------------------------------------------------------------------------
// The form-twin pass (row PF4726, `form_twin`)

const TWIN_COUNT: &str = include_str!("form_twin_fillets_count.txt");
const TWIN_COUNT_FILE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/diff/form_twin_fillets_count.txt"
);

/// The blend of `c` on `body`, its picks read through the record's `index` (as
/// [`scx_built_under`] runs it on the recorded body), or how it lands, as text.
fn blend_on(
    c: &Call,
    body: &Brep,
    index: &scx_import_sc::RecordIndex,
    stop: &Stop,
) -> Result<Brep, String> {
    let doc = Document::default();
    let params = tree(&c.params)?;
    let (asks, opts) = {
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        scx_rig::blend::asks(&c.op, &params, scx_rig::Operand::opened(body, index), &cx)
            .map_err(|l| l.why().to_owned())?
    };
    let settings = crate::proofs::settings(BUDGET);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    scx_blend::blend_with(body, &asks, &opts, &mut cx)
        .map(|b| b.done.body)
        .map_err(|e| landed(&e).why())
}

/// Two pin-test chamfer pairs asked to mitre beside a far wall land as on their bodies on the NURBS twins (the mitre's clear gate read the far wall's surface kind and built the pair flush).
#[test]
fn saddle_mitres_beside_a_far_wall_hold_on_the_nurbs_twin() {
    hold_on_the_nurbs_twin(&["pt-0056cfff6f7efc83", "pt-3e02f0036037c067"]);
}

/// Row PF8248: a round and a chamfer of 1 along the curve two crossed cylinders meet in, which the other
/// cylinder's seam cuts in two, run on past the seam on the nets as on the cylinders. The foot of the
/// point on the seam is found at the net's other end from the edge's, which refused them.
#[test]
fn blends_over_the_other_cylinders_seam_hold_on_the_nurbs_twin() {
    hold_on_the_nurbs_twin(&["pt-088ce3ee5229fc10", "pt-1eb2438bd17c225e"]);
}

/// Asserts that the pin-test blends `keys` land on the NURBS twins as on their bodies.
fn hold_on_the_nurbs_twin(keys: &[&str]) {
    let watch = crate::form_twin::Watch::new(crate::form_twin::CALL_LIMIT);
    let cs: Vec<Call> = pt_calls()
        .into_iter()
        .filter(|c| keys.contains(&c.case.as_str()))
        .collect();
    assert_eq!(cs.len(), keys.len());
    for c in &cs {
        let o = open(&c.record).unwrap();
        let run = |b: &[Brep], stop: &Stop| blend_on(c, &b[0], &o.index, stop);
        let l =
            crate::form_twin::judge(&c.case, std::slice::from_ref(&o.body), run, &watch).unwrap();
        assert!(l.text.starts_with("held"), "{}: {}", c.case, l.text);
    }
}

/// Row PF7576: the chamfer of `18823`'s slot wall running on into a round, and of its chain beside a
/// window, on the NURBS twins. Until PF1992's held chamfer both were 0.13 mm3 over these volumes and
/// two edges short, and the bodies as recorded 0.17 mm3 under them. The volumes are integrated apart
/// from any kernel (the truths of the bodies as recorded, above); 1e-6 is their own standing.
#[test]
fn chamfers_running_on_into_a_round_hold_their_volumes_on_the_nurbs_twin() {
    let stop = Stop::new();
    for (case, volume) in [
        (
            "18823-chamfer-slot-wall-edge-running-on-into-a-round",
            4_961.739_517_436,
        ),
        (
            "18823-chain-and-wall-window-s1p8-top5-d0p4-bands-apart",
            4_961.623_517_436,
        ),
    ] {
        let c = calls_of(|n| n == case)
            .into_iter()
            .find(|c| c.index == 3)
            .unwrap();
        let o = open(&c.record).unwrap();
        let (twin, rewritten, _) = crate::form_twin::twins(std::slice::from_ref(&o.body)).unwrap();
        assert!(rewritten > 0, "{case}");
        let b = blend_on(&c, &twin[0], &o.index, &stop).unwrap();
        crate::form_twin::full(&b, &stop).unwrap_or_else(|e| panic!("{case}: {e}"));
        let v = relations::measure(&b).unwrap().volume;
        assert!((v - volume).abs() < 1e-6, "{case}: {v}");
    }
}

/// Two rounds that vanish at a touch, on the NURBS twins of their bodies (row PF8090): the shape's
/// volume, and a named debt. The Full check leaves one pair of nets undecided where they vanish into
/// each other, the peg's at (40, 0, 12) and the arm's at (-36, -90, 10), which it decides on the
/// exact bodies since PF7317 (until then neither body was clean). Nothing else is undecided and
/// nothing is found wrong.
///
/// The peg's volume is integrated apart from any kernel (`rails_cross`'s own, 9404.789 811 5, and
/// again over the sections square to the ball centre's path, 9404.789 810 2); the arm's is the pin's,
/// within the 1e-4 `arm_foot_corner` holds the exact arm to (both kernels trace its rails). Built under
/// Prove, whatever the run asks: Sample's arm holds its volume too, with a second pair undecided
/// 1.4 from the touch.
#[test]
fn rounds_that_vanish_at_a_touch_hold_their_volumes_on_the_nurbs_twin() {
    use scx_check::Undecided;
    use scx_ssi::SsiError;
    let stop = Stop::new();
    for (case, index, set, (volume, within), tip) in [
        (
            "report-peg-concave-round-then-front-round-r2",
            3,
            calls(),
            (9_404.789_810_2, 2e-5),
            Point3::new(40.0, 0.0, 12.0),
        ),
        (
            "pt-27e0da6e3b34640f",
            0,
            pt_calls(),
            (31_595.915_759_355, 1e-4),
            Point3::new(-36.0, -90.0, 10.0),
        ),
    ] {
        let c = set
            .into_iter()
            .find(|c| c.case == case && c.index == index)
            .unwrap();
        let o = open(&c.record).unwrap();
        let (twin, rewritten, _) = crate::form_twin::twins(std::slice::from_ref(&o.body)).unwrap();
        assert!(rewritten > 0, "{case}");
        let b = crate::proofs::under(scx_brep::op::Proofs::Prove, || {
            blend_on(&c, &twin[0], &o.index, &stop).unwrap()
        });
        let v = relations::measure(&b).unwrap().volume;
        assert!((v - volume).abs() < within, "{case}: {v}");
        let doc = Document::with_resolution(b.resolution());
        let settings = crate::proofs::settings(u64::MAX).with_proofs(scx_brep::op::Proofs::Prove);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let f = scx_check::check(&b, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(f.list.is_empty(), "{case}: {:?}", f.list);
        let there = |u: &Undecided| {
            matches!(u, Undecided::SsiRefused { cause: SsiError::Unresolved { at, .. }, .. }
                if (*at - tip).length() < 1e-4)
        };
        assert!(f.undecided.iter().all(there), "{case}: {:?}", f.undecided);
        assert!(f.undecided.len() <= 1, "{case}: {:?}", f.undecided);
    }
}

/// A ball `a` sunk to its middle in a block's face, turned 1e-5 about x, and its rim rounded `q`,
/// on the NURBS twin (row PF8584). The ball's face box runs 3e-12 past the net's seam; until PF8396
/// the image had a knot span that long, whose pole on the inner knot the check found on the input
/// already. Now the input is clean and the round holds its closed form: over the height
/// `h = q a / (a + q)` of the contact on the ball, the ring between the ball and the round's
/// circle, centred `R = sqrt((a + q)^2 - q^2)` from the axis. The bound is the round's area (2.68
/// mm2, taken as 3) moved by the body's accuracy. The check finds nothing wrong; it leaves only
/// the ball's net against one of the three round faces tangent to it open (row PF8610). The bands
/// of the other two are held with narrow tubes (#4426).
#[test]
fn a_turned_balls_rim_round_holds_its_closed_form_on_the_nurbs_twin() {
    use scx_check::Undecided;
    let stop = Stop::new();
    let c = pt_calls()
        .into_iter()
        .find(|c| c.case == "pt-e38c67c35421a03d")
        .unwrap();
    let o = open(&c.record).unwrap();
    let (twin, _, _) = crate::form_twin::twins(std::slice::from_ref(&o.body)).unwrap();
    crate::form_twin::full(&twin[0], &stop).unwrap();
    let b = crate::proofs::under(scx_brep::op::Proofs::Prove, || {
        blend_on(&c, &twin[0], &o.index, &stop).unwrap()
    });
    let (a, q) = (0.975_f64, 0.3_f64);
    let big = ((a + q) * (a + q) - q * q).sqrt();
    let h = q * a / (a + q);
    // the integrals over t = y - q, from -q to h - q, of sqrt(q^2 - t^2) and of its square
    let root =
        |t: f64| 0.5 * (t * (q * q - t * t).max(0.0).sqrt() + q * q * scx_num::fmath::asin(t / q));
    let square = |t: f64| q * q * t - t * t * t / 3.0;
    let circle = big * big * h - 2.0 * big * (root(h - q) - root(-q)) + square(h - q) - square(-q);
    let ball = a * a * h - h * h * h / 3.0;
    let pi = core::f64::consts::PI;
    let volume = 4.875 * 4.875 * a - 2.0 * pi * a * a * a / 3.0 - pi * (circle - ball);
    let m = relations::measure(&b).unwrap();
    assert!(
        (m.volume - volume).abs() <= 3.0 * m.accuracy,
        "{} against {volume}, accuracy {}",
        m.volume,
        m.accuracy
    );
    let doc = Document::with_resolution(b.resolution());
    let settings = crate::proofs::settings(u64::MAX).with_proofs(scx_brep::op::Proofs::Prove);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = scx_check::check(&b, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(f.list.is_empty(), "{:?}", f.list);
    let net = |f| matches!(b.face(f).unwrap().surface(), scx_surface::Surface::Nurbs(_));
    let round = |f| {
        matches!(
            b.face(f).unwrap().surface(),
            scx_surface::Surface::Procedural(_)
        )
    };
    let on_the_ball =
        |u: &Undecided| matches!(u, Undecided::SsiRefused { a, b, .. } if net(*a) && round(*b));
    assert!(f.undecided.iter().all(on_the_ball), "{:?}", f.undecided);
    assert!(f.undecided.len() <= 1, "{:?}", f.undecided);
}

/// Every blend call of the rig's corpus, the pin's blend tests (`pt/`) and blend-track's
/// stand-ins (`bt/`) rerun on the NURBS twin of its body (module `form_twin`). Open-corner
/// calls (`blend_setback_open`, a sheet) are left out.
#[test]
fn form_twin_fillets() {
    let cs = crate::form_twin::in_shard(twin_calls());
    let rows = twin_rows(&cs.items);
    let report = crate::form_twin::gate("fillets", &cs, &rows, TWIN_COUNT, TWIN_COUNT_FILE);
    eprintln!("{report}");
}

/// The blend twins `form_twin_kept.txt` lists, in every run (row PF8248).
#[test]
fn kept_form_twins_of_fillets() {
    let cs = crate::form_twin::kept_share("fillets", twin_calls());
    crate::form_twin::kept("fillets", &twin_rows(&cs.items));
}

/// Every call of the form-twin pass, by key.
fn twin_calls() -> Vec<(String, Call)> {
    let mut cs: Vec<(String, Call)> = Vec::new();
    for (tag, set) in [("", calls()), ("pt/", pt_calls()), ("bt/", bt_calls())] {
        cs.extend(
            set.into_iter()
                .map(|c| (format!("{tag}{}#{}", c.case, c.index), c)),
        );
    }
    cs
}

/// The twin run of each of `calls`.
fn twin_rows(calls: &[(String, Call)]) -> crate::form_twin::Rows {
    crate::form_twin::pass(calls, |key, c, watch| {
        let plain = format!("{}#{}", c.case, c.index);
        if HANGS.iter().any(|(k, _)| *k == plain) || c.op == "blend_setback_open" {
            return Err("left out of the pass".to_owned());
        }
        let o = open(&c.record)?;
        let run = |b: &[Brep], stop: &Stop| blend_on(c, &b[0], &o.index, stop);
        crate::form_twin::judge(key, std::slice::from_ref(&o.body), run, watch)
    })
}

/// Row PF5616: #33671's case 25836 under Sample. The round of edge 22 ends at a tangent end
/// on the cylinder its earlier round (face 17, a NURBS face ruled past its rim `V = 3`) runs
/// into. The run's net takes an exact station at the crossing, so the end rib is solved there
/// (before, `RibNeedsGeneral`); and the rail's trim on face 17 starts at the station's own
/// feet, its derivative read on the face's side of the rim knot line, so the trim runs on
/// smoothly (with the sampled trace's node there, `dv/dt` -0.336 against the rail's -0.222,
/// it turned in a knee of radius 3.9e-5: `TrimShape` `Sharp`). The body passes the Full
/// check with no finding at the pin's volume (6429759.814037276, `fillets_pin.txt`) within
/// the corpus's bar.
#[test]
fn case_25836_rounds_to_its_tangent_end_under_sample_and_checks_full_clean() {
    let name = "25836-round-tangent-chain-after-a-round-across-a-split-face";
    let cs = calls_of(|n| n == name);
    assert_eq!(cs.len(), 1, "{name} is in the corpus");
    let Some(c) = cs.first() else { return };
    let built = scx_built_under(c, scx_brep::op::Proofs::Sample, |body, _, _, _, cx, _| {
        let found = scx_check::check(&body, cx, scx_check::Scope::Full).unwrap();
        (scx_volume(&body), found.class, found.list)
    });
    let (v, class, list) = match built {
        Ok(b) => b,
        Err(l) => panic!("{name} under Sample lands {l:?}"),
    };
    assert_eq!(class, scx_check::Class::Solid);
    assert!(list.is_empty(), "{list:?}");
    let pin = 6_429_759.814_037_276;
    let v = v.unwrap();
    assert!((v - pin).abs() <= 1e-9 * pin, "{v} vs the pin's {pin}");
}

/// Row PF6439: one edge of a square-to-circle loft's rim chamfered under Sample ends its rails
/// on the cap's plane at each smooth vertex, as under Prove: the net holds each rail's station
/// there. Before, the corner stood 6e-6 to 2.4e-5 off the plane and Sample refused all three
/// (`blend_loop`, `geom_rib_needs_general`). Each builds under both modes, contract kept, with
/// 9 faces, at the pin's volume (its recorded answers) and the same one under both modes. The
/// last stands 5e-5 off the pin's under Prove too: the pin holds a lone open edge's setback at
/// every station (#34846, row PF5758), scx at the edge's middle.
#[test]
fn a_loft_rims_chamfer_ends_on_its_caps_under_sample() {
    use scx_brep::op::Proofs;
    let cases = [
        ("pt-9e4f424c58ab9c8a", 17_517.826_142_315_647, 1e-8),
        ("pt-da588ecde74236e9", 17_510.761_221_453_904, 1e-8),
        (
            "13682-chamfer-one-arc-of-a-square-to-circle-loft-rim-d1",
            17_510.873_269_766_504,
            1e-4,
        ),
    ];
    let hit = |n: &str| cases.iter().any(|(c, _, _)| *c == n);
    let mut calls = calls_of(hit);
    calls.extend(calls_in(&pt_corpus(), hit));
    calls.extend(calls_in(&bt_corpus(), hit));
    for (name, pin, off) in cases {
        let c = calls.iter().find(|c| c.case == name);
        let c = c.unwrap_or_else(|| panic!("{name} is recorded"));
        let [prove, sample] = [Proofs::Prove, Proofs::Sample].map(|proofs| {
            let (v, faces) = scx_built_under(c, proofs, |body, _, _, _, cx, input| {
                keeps_contract(&body, input, cx)
                    .unwrap_or_else(|e| panic!("{name} {proofs:?}: {e}"));
                (scx_volume(&body).expect("a volume"), body.faces().count())
            })
            .unwrap_or_else(|l| panic!("{name} {proofs:?}: {} {}", l.category(), l.why()));
            assert!((v - pin).abs() <= off * pin, "{name} {proofs:?}: {v}");
            assert_eq!(faces, 9, "{name} {proofs:?}");
            v
        });
        assert!(
            (sample - prove).abs() <= 1e-8 * prove,
            "{name}: Sample {sample}, Prove {prove}"
        );
    }
}

/// Row PF6437: two pipes touching at a point, their edge's links rounded 1 on one joined
/// spine. The spine at a knot of a joined link read the piece before it from both sides, and
/// Sample (as Defer) refused the round (`geom_net`, its net's estimate stalled) where Prove
/// and the pin build it. It builds under each mode, contract kept, with the case's analytic
/// volume within the case's tolerance.
#[test]
fn touching_pipes_links_round_under_every_mode() {
    use scx_brep::op::Proofs;
    let cs = calls_of(|n| n == "cov-fillet-exact-cylinders-touching-at-a-point-r1");
    let c = cs.iter().find(|c| c.index == 3).expect("the case's round");
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let v = scx_built_under(c, proofs, |body, _, _, _, cx, input| {
            keeps_contract(&body, input, cx).unwrap_or_else(|e| panic!("{proofs:?}: {e}"));
            scx_volume(&body).expect("a volume")
        })
        .unwrap_or_else(|l| panic!("{proofs:?}: {} {}", l.category(), l.why()));
        // the pipes' cut union by the integral and the round by the flux of the position (the
        // case's own derivation, `touching_pipes`' `ANALYTIC`)
        let want = 13_442.703_130_586_538;
        assert!((v - want).abs() <= 1e-6 * want, "{proofs:?}: {v}");
    }
}
