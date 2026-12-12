// Written for solidcorex. Apache-2.0.
//! PF1685: a rod running into a round thread's first part. The thread is a circle of radius
//! `0.4` about `(5.5, 0.5)` swept half a turn about the y axis at pitch 2; the rod's end
//! circle is the thread's start rim and the rod runs into the thread (`-z`). The rod's wall
//! and the screw wall hold the rim circle and touch at its two points on `y = 0.5`, where
//! the curve the rod's wall leaves the thread along meets the rim.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Removal, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document};
use scx_make::{Screw, ScrewAxis, cylinder, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value
}

/// The thread (a circle of radius `0.4` about `(5.5, 0.5)`, half a turn at pitch 2) and the
/// rod (radius `0.4`, length 1) whose end circle is the thread's start rim: the thread's
/// profile seamed at `seam`, the rod's wall at its frame's `rod_x`, the rod moved by `d`
/// (`[dx, dy]`) in `x` and `y`.
fn bodies(doc: Document, seam: [f64; 2], rod_x: [f64; 3], d: [f64; 2]) -> (Brep, Brep) {
    let plain = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let seg = Segment::circle_seamed_at(
        Point2::new(5.5, 0.5),
        0.4,
        Point2::new(seam[0], seam[1]),
        Sense::Forward,
    )
    .unwrap();
    let region = Region::new(vec![seg], vec![], doc.resolution()).unwrap();
    let motion = Screw {
        pitch: 2.0,
        turns: 0.5,
        law: vec![],
    };
    let wound = screw(
        &region,
        &plain,
        ScrewAxis::of(&plain),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let rod = cylinder(
        &frame([5.5 + d[0], 0.5 + d[1], 0.0], [0.0, 0.0, -1.0], rod_x),
        Length::from_mm(0.4),
        Length::from_mm(1.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    (wound, rod)
}

fn run(op: BooleanOp, a_is_thread: bool) -> Brep {
    run_seamed(op, a_is_thread, SEAMS[0])
}

/// The seams: the thread's at the rim's touch on `x = 5.9`, the rod's at `(5.5, 0.1)`; then
/// the rod's aslant, and the thread's at the rim's top or at its other touch.
const SEAMS: [([f64; 2], [f64; 3]); 4] = [
    ([5.9, 0.5], [0.0, -1.0, 0.0]),
    ([5.9, 0.5], [FRAC_1_SQRT_2, -FRAC_1_SQRT_2, 0.0]),
    ([5.5, 0.9], [0.0, -1.0, 0.0]),
    ([5.1, 0.5], [0.0, -1.0, 0.0]),
];

fn run_seamed(op: BooleanOp, a_is_thread: bool, seams: ([f64; 2], [f64; 3])) -> Brep {
    run_nudged(op, a_is_thread, seams, [0.0; 2])
}

/// [`run_seamed`] with the rod moved by `d` (`[dx, dy]`).
fn run_nudged(op: BooleanOp, a_is_thread: bool, seams: ([f64; 2], [f64; 3]), d: [f64; 2]) -> Brep {
    run_nudged_warned(op, a_is_thread, seams, d).0
}

/// [`run_nudged`]'s body with its report's warnings.
fn run_nudged_warned(
    op: BooleanOp,
    a_is_thread: bool,
    (seam, rod_x): ([f64; 2], [f64; 3]),
    d: [f64; 2],
) -> (Brep, Vec<Warning>) {
    let doc = Document::default();
    let (wound, rod) = bodies(doc, seam, rod_x, d);
    let (a, b) = if a_is_thread {
        (&wound, &rod)
    } else {
        (&rod, &wound)
    };
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{e:?}"));
    (done.body, done.report.warnings)
}

/// The joints a body may leave apart in uv: none, but where three faces meet at a vertex
/// recording a measured accuracy (the rod's end disc, its wall and the screw wall, `<= 7e-7`
/// mm here), on a face whose uses there cannot move an end (PF801: a procedural wall, or a
/// circle meeting a fitted curve trimmed inside its knots) and so stay as written, within
/// the vertex's ball. The plane's uv is in mm; on the screw wall a unit of `v` is the
/// profile's `2.51` mm and a unit of `u` (a radian of the turn) at most `5.9` mm, so the
/// largest such gap, `4.1e-7` in uv (`3.8e-7` mm on the screw wall), lifts to under the
/// vertex's accuracy.
const JOINT_UV: f64 = 7e-7;

fn clean(got: &Brep) {
    let bad = violations(
        &got.edit(),
        Tolerance {
            space: 1e-5,
            uv: JOINT_UV,
        },
    );
    assert!(bad.is_empty(), "{bad:?}");
}

/// The thread less the rod builds, contract-clean, at the pin's volume (`8.215501084680806`;
/// a Monte Carlo of the overlap, 4e6 samples, gives `0.46971 +- 6e-5` of the rod's `0.16 pi`,
/// so `8.21554 +- 6e-5`). The march's exit on the shared rim, which is all intersection
/// there, is placed where the walls touch (`March::stretch_touch`), not where the exit solve
/// happened to land 1.3e-3 along the rim (once `SsiPair { Cylinder, Procedural,
/// Uncertified }`). The node is the root of `(n_A x n_B) . C'` halved to the last bit:
/// halved only to the resolution it stood `4.3e-6` along the rim from the rod's and the
/// thread's shared vertex, and the uses there ended that far apart in uv (ssi49).
#[test]
fn the_thread_less_a_rod_run_into_its_first_part_builds() {
    let got = run(BooleanOp::Subtract, true);
    clean(&got);
    let (v, pin) = (volume(&got), 8.215_501_084_680_806);
    assert!((v - pin).abs() <= 1e-6 * pin, "{v} vs the pin's {pin}");
    // The thread's own volume, by Pappus, less the most the rod can take.
    assert!(v < 0.5 * 2.0 * PI * 5.5 * PI * 0.16);
}

/// The union builds, contract-clean, at the pin's volume (`8.718155909254792`): the thread's
/// less the overlap plus the rod's `0.16 pi`.
#[test]
fn a_rod_run_into_a_threads_first_part_unites() {
    let got = run(BooleanOp::Union, true);
    clean(&got);
    let (v, pin) = (volume(&got), 8.718_155_909_254_792);
    assert!((v - pin).abs() <= 1e-6 * pin, "{v} vs the pin's {pin}");
    // PF3006: the rims meet the walls where they cross but for rounding (`1.8e-15` apart, under
    // the rounding of that distance's computation): no sliver is left out.
    assert!(got.removed().is_empty(), "{:?}", got.removed());
}

/// The rod less the thread builds, contract-clean, at the overlap's quadrature
/// ([`overlap`]): `0.032904933779` of the rod's `0.16 pi`; scx's is within `1.2e-10` of it.
/// The pin's `0.03290403629614607` stands `9.0e-7` under it, as do its union's and thread
/// less rod's by the same `9.0e-7` (the thread's own volume agrees to `1e-9`): the pin's
/// overlap, read from its wall nets, is short by that much. The thread's start rim on the
/// screw wall is the wall's own rim, an exact pcurve (`sweep_rims`), where a fit refused it
/// (`Nurbs { Imprint }`: the fit's gap from the wall, read on its net, was undecided past
/// `1.8e-5`).
#[test]
fn the_rod_less_a_thread_run_into_it_builds() {
    let got = run(BooleanOp::Subtract, false);
    clean(&got);
    let v = volume(&got);
    let truth = PI * 0.16 - overlap();
    assert!((v - truth).abs() <= 1e-9, "{v} vs {truth}");
}

/// Wherever the seams lie (the rod's aslant, the thread's at its rim's top or at the other
/// touch, where the march's exit node lands on the thread's rim vertex), all three answers
/// build contract-clean at the quadrature's: the thread's Pappus volume `0.16 pi^2 5.5`,
/// with or less the overlap. Each once refused `Unresolved` in the survey (docs/88 ssi48
/// slice 1).
#[test]
fn the_seams_anywhere_give_the_same_answers() {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    let common = overlap();
    for (k, &seams) in SEAMS.iter().enumerate().skip(1) {
        for (op, a_is_thread, truth) in [
            (BooleanOp::Union, true, thread + rod - common),
            (BooleanOp::Subtract, false, rod - common),
            (BooleanOp::Subtract, true, thread - common),
        ] {
            let got = run_seamed(op, a_is_thread, seams);
            clean(&got);
            let v = volume(&got);
            assert!(
                (v - truth).abs() <= 1e-8,
                "seams {k} {op:?}: {v} vs {truth}"
            );
        }
    }
}

/// The rod moved along `y` by a few hundred ulps either way (`5e-14`, `-1e-13`), its seam
/// aslant as in [`SEAMS`]' second: the answers are the unmoved ones'. The march between the
/// rod's wall and the screw wall starts at their touch on the shared rim, `(5.1, 0.5, 0)`,
/// a node the root search places within the last bits either side of the rim: read inside
/// the screw wall it was made a point of that face alone, on no pair through the rim, whose
/// sections then ran past it; the trace was left with no fins and the union refused
/// `Nurbs { AfterFoot }` at the thread's rim (PF2981). A node on a rim is left to the open
/// end's point ([`scx_boolean`] stage 4's `edge_end`), made on both rims and seen by every
/// pair, whichever side it fell.
#[test]
fn a_rod_moved_by_ulps_meets_the_rim_alike() {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    let common = overlap();
    for dy in [5e-14, -1e-13] {
        for (op, a_is_thread, truth) in [
            (BooleanOp::Union, true, thread + rod - common),
            (BooleanOp::Subtract, false, rod - common),
            (BooleanOp::Subtract, true, thread - common),
        ] {
            let got = run_nudged(op, a_is_thread, SEAMS[1], [0.0, dy]);
            clean(&got);
            let v = volume(&got);
            assert!((v - truth).abs() <= 1e-8, "dy {dy} {op:?}: {v} vs {truth}");
        }
    }
}

/// PF2989: the rod moved `-1e-14` along `x`, the thread seamed at its rim's top or at the
/// rim's other touch ([`SEAMS`]' third and fourth): all three answers are the unmoved ones'.
#[test]
fn a_rod_moved_by_ulps_across_gives_the_same_answers() {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    let common = overlap();
    for k in [2, 3] {
        for (op, a_is_thread, truth) in [
            (BooleanOp::Union, true, thread + rod - common),
            (BooleanOp::Subtract, false, rod - common),
            (BooleanOp::Subtract, true, thread - common),
        ] {
            let got = run_nudged(op, a_is_thread, SEAMS[k], [-1e-14, 0.0]);
            clean(&got);
            let v = volume(&got);
            assert!(
                (v - truth).abs() <= 1e-8,
                "seams {k} {op:?}: {v} vs {truth}"
            );
        }
    }
}

/// PF3007: the rod moved across the rim (`x`) by `1e-13..1e-11`, so that its end circle and the
/// thread's start rim stand that far apart. The rod's wall and the screw wall cross along the
/// rims, at up to 16 degrees, but touch at the rims' two points on `y = 0.5`, and the move
/// opens each touch into a near-node the survey and march traced through as crossing curves
/// with bounds of millimetres (`ToIntersection` 5.2 mm at `1e-11`), which the stages after
/// built into uv gaps and wrong trims, or refused at the imprint. The rims' stretch, a side of
/// one wall within the coincidence of the other with the touch on it, is the curve there
/// (`scx_ssi` `rim_curves::rim_stretch`): each answer builds clean, at the moved rod's volume.
#[test]
fn a_rod_moved_across_the_rim_reads_the_rim() {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    for (k, dx) in [(0, 1e-11), (0, 1e-12), (0, -1e-13), (1, 1e-11), (3, -1e-13)] {
        let common = overlap_at([dx, 0.0]);
        for (op, a_is_thread, truth) in [
            (BooleanOp::Union, true, thread + rod - common),
            (BooleanOp::Union, false, thread + rod - common),
            (BooleanOp::Subtract, false, rod - common),
            (BooleanOp::Subtract, true, thread - common),
        ] {
            let got = run_nudged(op, a_is_thread, SEAMS[k], [dx, 0.0]);
            clean(&got);
            let v = volume(&got);
            assert!(
                (v - truth).abs() <= 1e-8,
                "seams {k} dx {dx} {op:?} thread first {a_is_thread}: {v} vs {truth}"
            );
        }
    }
}

/// PF3008: the rod seamed aslant ([`SEAMS`]' second) and moved across the rim by `1e-12` or
/// `1e-9`. The walls' sections run up into the rims' touches, where the rim is all
/// intersection: every exit the march solved on the rim there failed (its Newton system has
/// no one point to fix along a rim that lies on both walls) and the walk stalled short of
/// the touch, so the pair was refused `Unresolved`. A step whose predicted exit lies on the
/// rim's stretch ends at the stretch's touch (`March::along_exit`), arriving there along the
/// stretch (`March::along_end`): each answer builds clean with no Full finding, at the moved
/// rod's volume. Seamed as [`SEAMS`]' fourth and moved back by `1e-12`, the exit is taken
/// `2.95e-2` short of the touch; arriving with the tangent its last step started with, that
/// span failed certification and the pair was refused `Uncertified` (rodrim-review-1).
#[test]
fn a_rod_seamed_aslant_moved_across_the_rim_ends_its_sections_at_the_touches() {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    for (seam, dx) in [
        (SEAMS[1], 1e-12),
        (SEAMS[1], 1e-10),
        (SEAMS[1], 1e-9),
        (SEAMS[3], -1e-12),
    ] {
        let common = overlap_at([dx, 0.0]);
        for (op, a_is_thread, truth) in [
            (BooleanOp::Union, true, thread + rod - common),
            (BooleanOp::Union, false, thread + rod - common),
            (BooleanOp::Subtract, false, rod - common),
            (BooleanOp::Subtract, true, thread - common),
        ] {
            let got = run_nudged(op, a_is_thread, seam, [dx, 0.0]);
            clean(&got);
            let doc = Document::default();
            let mut cx = PlainCx::new();
            let full = scx_check::check(&got, &mut cx.cx(&doc), scx_check::Scope::Full)
                .unwrap_or_else(|e| panic!("{e:?}"));
            assert!(full.list.is_empty(), "dx {dx} {op:?}: {:?}", full.list);
            let v = volume(&got);
            assert!(
                (v - truth).abs() <= 1e-9,
                "dx {dx} {op:?} thread first {a_is_thread}: {v} vs {truth}"
            );
        }
    }
}

/// PF3006: the rod moved `1e-7` along `y` ([`SEAMS`]' first, second and fourth), so that its end
/// rim and the thread's start rim stand at most that far apart: they touch where the walls
/// touch, and part by `1e-7` at the far side. The rim is within the coincidence of the other
/// wall over its whole length, which its pcurves' gap proves, but its ends' distances differ by
/// far more than the pin's factor of 100 (`size_ratio`), so it was no stretch and the survey
/// refused the pair `Unresolved` at the touch. Read as the stretch it is (docs/12
/// `solidcore-ratio-drops-proven-stretch`), each answer builds clean with no Full finding, at
/// the moved rod's volume within `1e-9` (the kernel reads `1.15e-10` over the quadrature here
/// as it does with the rod not moved at all: that is no wedge).
///
/// PF3006: the wedge between the rim, taken as the section, and the walls' true section
/// (`|d| / 0.058 = 1.7e-6` deep, at most `|d|` thick: `d^2 L / (2 alpha)`, about `2e-13`) is
/// left out as thinner than the resolution, so each body records it removed (opened, or
/// closed by the union) with a bound of at least that, and the report names a face beside it.
#[test]
fn a_rod_moved_up_along_the_rim_reads_its_proven_stretch() {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    let dy = 1e-7;
    let common = overlap_at([0.0, dy]);
    for k in [0, 1, 3] {
        for (op, a_is_thread, truth) in [
            (BooleanOp::Union, true, thread + rod - common),
            (BooleanOp::Subtract, false, rod - common),
            (BooleanOp::Subtract, true, thread - common),
        ] {
            let (got, warnings) = run_nudged_warned(op, a_is_thread, SEAMS[k], [0.0, dy]);
            clean(&got);
            let doc = Document::default();
            let mut cx = PlainCx::new();
            let full = scx_check::check(&got, &mut cx.cx(&doc), scx_check::Scope::Full)
                .unwrap_or_else(|e| panic!("{e:?}"));
            assert!(full.list.is_empty(), "seams {k} {op:?}: {:?}", full.list);
            let v = volume(&got);
            assert!(
                (v - truth).abs() <= 1e-9,
                "seams {k} {op:?} thread first {a_is_thread}: {v} vs {truth}"
            );
            let how = if op == BooleanOp::Union {
                Removal::Closed
            } else {
                Removal::Opened
            };
            let removed = got.removed();
            assert!(!removed.is_empty(), "seams {k} {op:?}: no wedge recorded");
            for r in removed {
                assert_eq!(r.how, how, "seams {k} {op:?}");
                // At the touch the walls close at no rate, so the width there is the face's
                // span (a true bound, loose: area up to the side's length x the span).
                assert!(
                    r.bound >= 2e-13 && r.bound <= 1e-4,
                    "seams {k} {op:?}: {r:?}"
                );
            }
            assert!(
                warnings
                    .iter()
                    .any(|w| w.kind == WarningKind::FeatureRemoved { how }),
                "seams {k} {op:?}: {warnings:?}"
            );
        }
    }
}

/// The rod's and the thread's common volume by quadrature, apart from the kernel: for each
/// `(x, z)` the rod holds `y` within `sqrt(0.16 - (x - 5.5)^2)` of `0.5`, the thread (the
/// point turned back by its angle `t = atan2(-z, x)` about the y axis, risen `t / pi` at
/// pitch 2) within `sqrt(0.16 - (r - 5.5)^2)` of `0.5 + t / pi`, `r = hypot(x, z)`: the
/// overlap of the two intervals, integrated over `x = 5.5 + 0.4 sin p` (smooth at the
/// rod's sides) and `z` by adaptive Gauss-Kronrod. Converged to `1e-15` between a
/// `1e-11` and a `1e-12` inner tolerance.
fn overlap() -> f64 {
    overlap_at([0.0; 2])
}

/// Adaptive 7-15 Gauss-Kronrod over `[a, b]` to `tol`, halved at most 40 times.
fn adapt(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64, depth: u32) -> f64 {
    const XK: [f64; 8] = [
        0.991_455_371_120_812_6,
        0.949_107_912_342_758_5,
        0.864_864_423_359_769_1,
        0.741_531_185_599_394_4,
        0.586_087_235_467_691_1,
        0.405_845_151_377_397_2,
        0.207_784_955_007_898_5,
        0.0,
    ];
    const WK: [f64; 8] = [
        0.022_935_322_010_529_22,
        0.063_092_092_629_978_55,
        0.104_790_010_322_250_18,
        0.140_653_259_715_525_92,
        0.169_004_726_639_267_9,
        0.190_350_578_064_785_4,
        0.204_432_940_075_298_9,
        0.209_482_141_084_727_8,
    ];
    const WG: [f64; 4] = [
        0.129_484_966_168_869_7,
        0.279_705_391_489_276_7,
        0.381_830_050_505_118_9,
        0.417_959_183_673_469_4,
    ];
    let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
    let fm = f(m);
    let (mut k, mut g) = (fm * WK[7], fm * WG[3]);
    for i in 0..7 {
        let s = f(m - h * XK[i]) + f(m + h * XK[i]);
        k += WK[i] * s;
        if i % 2 == 1 {
            g += WG[i / 2] * s;
        }
    }
    if ((k - g) * h).abs() <= tol || depth >= 40 {
        return k * h;
    }
    adapt(f, a, m, tol / 2.0, depth + 1) + adapt(f, m, b, tol / 2.0, depth + 1)
}

/// The true screw wall's point at profile angle `a` and turn `t` (the test's own thread:
/// the profile circle turned by `t` about the y axis and risen `t / pi`), and its two
/// partial derivatives.
fn wall(a: f64, t: f64) -> [Vec3; 3] {
    let (sa, ca, st, ct) = (fmath::sin(a), fmath::cos(a), fmath::sin(t), fmath::cos(t));
    let r = 5.5 + 0.4 * ca;
    [
        Vec3::new(r * ct, 0.5 + 0.4 * sa + t / PI, -r * st),
        Vec3::new(-0.4 * sa * ct, 0.4 * ca, 0.4 * sa * st),
        Vec3::new(-r * st, 1.0 / PI, -r * ct),
    ]
}

/// The distance from `p` to the true screw wall: its foot by Gauss-Newton from the point's
/// own turn and profile angle (a foot point's residual is normal to both derivatives).
fn to_wall(p: Point3) -> f64 {
    let q = Vec3::new(p.x, p.y, p.z);
    let mut t = fmath::atan2(-p.z, p.x);
    let mut a = fmath::atan2(p.y - 0.5 - t / PI, fmath::hypot(p.x, p.z) - 5.5);
    for _ in 0..30 {
        let [s, sa, st] = wall(a, t);
        let w = s - q;
        let (g1, g2) = (w.dot(sa), w.dot(st));
        let (h11, h12, h22) = (sa.dot(sa), sa.dot(st), st.dot(st));
        let det = h11 * h22 - h12 * h12;
        a -= (h22 * g1 - h12 * g2) / det;
        t -= (h11 * g2 - h12 * g1) / det;
    }
    let [s, ..] = wall(a, t);
    (s - q).length()
}

/// The walls' sections that touch at the rim (0 deg there, crossing at up to 16 deg at the
/// rod's end) record a contact's claim, within their bound of each true surface (docs/09
/// PF1001), and the bound holds of the true walls, not only of the screw's net (PF2656):
/// sampled densely, the farthest point is `5.40e-6` from the true screw wall (net-record-4,
/// against `8.69e-6` recorded; main's `4.18e-6` fell short of it) and `2.2e-6` from the rod.
#[test]
fn the_touching_sections_hold_their_record_of_the_true_walls() {
    let got = run(BooleanOp::Subtract, true);
    let mut seen = 0;
    for e in got.edges() {
        let Some(r) = e.accuracy() else { continue };
        if r.basis
            != (scx_num::cert::Basis::Sampled {
                owed: scx_num::cert::Owed::TangentContact,
            })
        {
            continue;
        }
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        seen += 1;
        let (mut screw, mut rod) = (0.0_f64, 0.0_f64);
        for i in 0..=4000 {
            let p = curve.point(interval.min() + interval.length() * f64::from(i) / 4000.0);
            screw = screw.max(to_wall(p));
            rod = rod.max((fmath::hypot(p.x - 5.5, p.y - 0.5) - 0.4).abs());
        }
        let acc = r.acc.length().mm();
        assert!(screw <= acc && rod <= acc, "{screw:e} {rod:e} vs {acc:e}");
    }
    assert_eq!(seen, 2);
}

/// [`overlap`] with the rod moved by `d` (`[dx, dy]`): the rod's centre at
/// `(5.5 + dx, 0.5 + dy)`.
fn overlap_at(d: [f64; 2]) -> f64 {
    let (r0, c) = (0.4_f64, 5.5_f64);
    let (cr, yr) = (c + d[0], 0.5 + d[1]);
    let length = |x: f64, z: f64| -> f64 {
        let hr = r0 * r0 - (x - cr) * (x - cr);
        let r = fmath::hypot(x, z);
        let ht = r0 * r0 - (r - c) * (r - c);
        if hr <= 0.0 || ht <= 0.0 {
            return 0.0;
        }
        let (hr, ht) = (hr.sqrt(), ht.sqrt());
        let rise = 0.5 + fmath::atan2(-z, x) / PI;
        ((yr + hr).min(rise + ht) - (yr - hr).max(rise - ht)).max(0.0)
    };
    let inner = |z: f64| {
        adapt(
            &|p: f64| length(cr + r0 * fmath::sin(p), z) * r0 * fmath::cos(p),
            -PI / 2.0,
            PI / 2.0,
            1e-12,
            0,
        )
    };
    adapt(&inner, -1.0, 0.0, 1e-10, 0)
}
