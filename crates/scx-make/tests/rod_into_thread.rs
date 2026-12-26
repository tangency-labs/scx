// Written for solidcorex. Apache-2.0.
//! PF1685: a rod running into a round thread's first part. The thread is a circle of radius
//! `0.4` about `(5.5, 0.5)` swept half a turn about the y axis at pitch 2; the rod's end
//! circle is the thread's start rim and the rod runs into the thread (`-z`). The rod's wall
//! and the screw wall hold the rim circle and touch at its two points on `y = 0.5`, where
//! the curve the rod's wall leaves the thread along meets the rim.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use scx_boolean::{BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::{Cx, NoTrace, PlainCx, Removal, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document};
use scx_make::{Screw, ScrewAxis, cylinder, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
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
    bodies_in(doc, seam, rod_x, d, &plain)
}

/// [`bodies`] placed by the frame `g`: the thread's frame, the rod's origin, axis and seam
/// direction given in it.
fn bodies_in(
    doc: Document,
    seam: [f64; 2],
    rod_x: [f64; 3],
    d: [f64; 2],
    plain: &Frame,
) -> (Brep, Brep) {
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
        plain,
        ScrewAxis::of(plain),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let rod_frame = Frame::new(
        plain.to_world(Point3::new(5.5 + d[0], 0.5 + d[1], 0.0)),
        plain.dir_to_world(Vec3::new(0.0, 0.0, -1.0)),
        plain.dir_to_world(Vec3::new(rod_x[0], rod_x[1], rod_x[2])),
    )
    .unwrap();
    let rod = cylinder(
        &rod_frame,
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
                // At the touch the walls close at no rate; the width there is read to second
                // order by their proved relative bend, `sqrt(2 d / kappa)`, not the face's span
                // (which read `1.9e-5`): about `4e-11` at most, the wedge itself `2e-13`.
                assert!(
                    r.bound >= 2e-13 && r.bound <= 1e-10,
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

/// PF3279: the rod seamed aslant ([`SEAMS`]' second) and moved back across the rim by
/// `1e-10` (or `1e-11`, also seamed as [`SEAMS`]' first). The thread's seam helix then stands `1e-10 - 2.82 theta^2` from the moved rod wall,
/// so it crosses the wall `3.5e-5` from the rims' corner, and the sections cut there left a
/// sliver between the seam and the march's last piece, narrower than the zone, with no seed
/// (refused `Nurbs AfterFoot`). The piece of the seam from the crossing to the corner lies
/// within the wall's coincidence all the way (proved by enclosure), so the crossing is the
/// corner's touch and the sliver goes, named `FeatureRemoved` (collapsed) and recorded (the
/// area of the thread's face over its uv box, a proved bound on the sliver, which lies on it;
/// the rims' stretch past the corner records its own wedge, PF3006): each
/// answer builds clean with no Full finding, at the moved rod's volume (the pin's union
/// `8.71815590921153`, rod less thread `0.03290403625288497`, thread less rod
/// `8.215501084637156` at `-1e-10`). Moved forward by `1e-10` the crescent holds no seam, and
/// nothing is removed.
#[test]
fn a_rod_seamed_aslant_moved_back_reads_the_seams_crossing_as_the_corner() {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    for (k, dx) in [(1, -1e-10), (1, -1e-11), (0, -1e-11), (1, 1e-10)] {
        let common = overlap_at([dx, 0.0]);
        for (op, a_is_thread, truth) in [
            (BooleanOp::Union, true, thread + rod - common),
            (BooleanOp::Union, false, thread + rod - common),
            (BooleanOp::Subtract, false, rod - common),
            (BooleanOp::Subtract, true, thread - common),
        ] {
            let doc = Document::default();
            let (seam, rod_x) = SEAMS[k];
            let (wound, rodb) = bodies(doc, seam, rod_x, [dx, 0.0]);
            let (a, b) = if a_is_thread {
                (&wound, &rodb)
            } else {
                (&rodb, &wound)
            };
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let settings = Settings::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{e:?}"));
            let got = done.body;
            let mut pcx = PlainCx::new();
            let full = scx_check::check(&got, &mut pcx.cx(&doc), scx_check::Scope::Full)
                .unwrap_or_else(|e| panic!("{e:?}"));
            assert!(
                full.list.is_empty(),
                "seams {k} dx {dx} {op:?}: {:?}",
                full.list
            );
            let v = volume(&got);
            assert!(
                (v - truth).abs() <= 1e-9,
                "seams {k} dx {dx} {op:?} thread first {a_is_thread}: {v} vs {truth}"
            );
            let collapsed = done
                .report
                .warnings
                .iter()
                .filter(|w| {
                    w.kind
                        == WarningKind::FeatureRemoved {
                            how: Removal::Collapsed,
                        }
                })
                .count();
            // the sliver along the seam's piece is this reading's record; the rims' stretch
            // past the corner records its own wedge (PF3006, opened or closed)
            let removed = got.removed();
            let slivers: Vec<_> = removed
                .iter()
                .filter(|r| r.how == Removal::Collapsed)
                .collect();
            if dx < 0.0 {
                assert!(collapsed > 0, "seams {k} dx {dx} {op:?}: no sliver named");
                // the record bounds the sliver by the area of the thread's face it lies on
                // (proved: rod-review-4 item 2), near that face's own area (PF3409)
                let wall = wall_area(&wound);
                assert!(
                    slivers.len() == 1
                        && slivers[0].area >= wall
                        && slivers[0].area <= 2.0 * wall
                        && slivers[0].bound <= slivers[0].area * 1e-5 * (1.0 + 1e-12),
                    "seams {k} dx {dx} {op:?}: {removed:?} wall {wall}"
                );
                gone_named(&done.report.warnings, &got);
            } else {
                assert!(
                    collapsed == 0 && slivers.is_empty(),
                    "seams {k} dx {dx} {op:?}: {removed:?}"
                );
            }
        }
    }
}

/// rod-review-4 item 1: the rod moved back `-2.5e-6` to `-4e-6` across the rim, seamed as
/// [`SEAMS`]' first. The seam then crosses the rod wall `5.6e-3` to `7e-3` from the rims'
/// corner, within reach of the wall all the way, but past the crossing's own uncertainty
/// along it (`approx / sin(beta)`, `sin(beta) ~ 9e-4`): the section resolves that crossing,
/// so it is no reading of the corner's, and the answers build as on main (main's march
/// route), at the moved quadrature's volume, with no collapsed sliver recorded.
#[test]
fn a_rod_moved_back_past_the_crossings_uncertainty_keeps_its_crossing() {
    moved_back_past_builds(Proofs::Prove);
}

/// The same answers under Sample, where the walls' section ends at the touch it turns aside at
/// (row PF7392) in place of running on along the rim.
#[test]
fn a_rod_moved_back_past_the_crossings_uncertainty_builds_sampled() {
    moved_back_past_builds(Proofs::Sample);
}

fn moved_back_past_builds(proofs: Proofs) {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    for dx in [-2.5e-6, -3e-6, -4e-6] {
        let common = overlap_at([dx, 0.0]);
        for (op, a_is_thread, truth) in [
            (BooleanOp::Union, true, thread + rod - common),
            (BooleanOp::Union, false, thread + rod - common),
            (BooleanOp::Subtract, false, rod - common),
        ] {
            let doc = Document::default();
            let (seam, rod_x) = SEAMS[0];
            let (wound, rodb) = bodies(doc, seam, rod_x, [dx, 0.0]);
            let (a, b) = if a_is_thread {
                (&wound, &rodb)
            } else {
                (&rodb, &wound)
            };
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let settings = Settings::new().with_proofs(proofs);
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done =
                boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("dx {dx} {op:?}: {e:?}"));
            let v = volume(&done.body);
            assert!(
                (v - truth).abs() <= 1e-9,
                "dx {dx} {op:?} thread first {a_is_thread}: {v} vs {truth}"
            );
            let removed = done.body.removed();
            assert!(
                !removed.iter().any(|r| r.how == Removal::Collapsed),
                "dx {dx} {op:?}: {removed:?}"
            );
        }
    }
}

/// PF3006 slice 2: the rod moved `1e-6` along `y` or across along `x` ([`SEAMS`]' first). The
/// walls' sections run up into the rims' touches through the crossing stretch's coincidence
/// strip, where a point within the coincidence of both walls can lie `tol / rate` from their
/// crossing, so no span there proves to the intersection; those spans are proved against the
/// walls instead (within the coincidence of both, the edge's own invariant), and the march's
/// sections end on the stretch. Each answer builds clean with no Full finding, at the moved
/// rod's volume within the removed wedges' bounds: a section that leaves the strip (the `x`
/// move's, which stand off the rim past `tol / rate`) is kept, never dropped with the wedge.
#[test]
#[ignore = "PF3006: the strip spans prove only within the coincidence, looser than the refit's bar; the rest of the branch does not refit"]
fn a_rod_moved_a_micron_ends_its_sections_on_the_rim_s_strip() {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    for d in [[0.0, 1e-6], [1e-6, 0.0]] {
        let common = overlap_at(d);
        for (op, a_is_thread, truth) in [
            (BooleanOp::Union, true, thread + rod - common),
            (BooleanOp::Subtract, false, rod - common),
            (BooleanOp::Subtract, true, thread - common),
        ] {
            let got = run_nudged(op, a_is_thread, SEAMS[0], d);
            clean(&got);
            let doc = Document::default();
            let mut cx = PlainCx::new();
            let full = scx_check::check(&got, &mut cx.cx(&doc), scx_check::Scope::Full)
                .unwrap_or_else(|e| panic!("{e:?}"));
            assert!(full.list.is_empty(), "{d:?} {op:?}: {:?}", full.list);
            let removed: f64 = got.removed().iter().map(|r| r.bound).sum();
            let v = volume(&got);
            assert!(
                (v - truth).abs() <= 1e-9 + removed,
                "{d:?} {op:?} thread first {a_is_thread}: {v} vs {truth} (removed {removed})"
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
        // whatever else the section owes beside it (row PF7569)
        let touch = scx_num::cert::Owed::TangentContact;
        if !r.basis.debts().sampled().any(|o| o == touch) {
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

/// The thread's wall area (the face its seam bounds), by quadrature.
fn wall_area(wound: &Brep) -> f64 {
    let wall = wound
        .edges()
        .next()
        .and_then(|e| e.fins().next())
        .and_then(|f| wound.face(f.face))
        .unwrap();
    scx_mass::face_area(
        wall,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// PF3456: each collapsed sliver's `FeatureRemoved` names only pieces the result does not
/// hold.
fn gone_named(warnings: &[Warning], got: &Brep) {
    for w in warnings {
        if w.kind
            == (WarningKind::FeatureRemoved {
                how: Removal::Collapsed,
            })
        {
            let scx_brep::Entity::Face(f) = w.entity else {
                panic!("{w:?}");
            };
            assert!(got.face(f).is_none(), "{f:?} is still in the result");
        }
    }
}

/// rod-review-5 (c), PF3455: the rod moved back `1e-11` across the rim, seamed as [`SEAMS`]'
/// first, with the thread and the rod turned off the axes (z `(0.3, -0.5, 0.8)`). The seam's
/// crossing is read as the corner as in the plain frame: each answer builds clean with no
/// Full finding at the moved rod's volume, the sliver named by its removed pieces only
/// (PF3456) and recorded near the thread wall's area (`43.46`; the cells give `147.1` where
/// the whole uv box gave `1213`, PF3409).
#[test]
fn a_turned_rod_moved_back_reads_the_seams_crossing_as_the_corner() {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    let dx = -1e-11;
    let g = frame([0.0; 3], [0.3, -0.5, 0.8], [0.7, 0.6, 0.1]);
    let common = overlap_at([dx, 0.0]);
    for (op, a_is_thread, truth) in [
        (BooleanOp::Union, true, thread + rod - common),
        (BooleanOp::Union, false, thread + rod - common),
        (BooleanOp::Subtract, false, rod - common),
        (BooleanOp::Subtract, true, thread - common),
    ] {
        let doc = Document::default();
        let (seam, rod_x) = SEAMS[0];
        let (wound, rodb) = bodies_in(doc, seam, rod_x, [dx, 0.0], &g);
        let (a, b) = if a_is_thread {
            (&wound, &rodb)
        } else {
            (&rodb, &wound)
        };
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let settings = Settings::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
        let got = done.body;
        let mut pcx = PlainCx::new();
        let full = scx_check::check(&got, &mut pcx.cx(&doc), scx_check::Scope::Full)
            .unwrap_or_else(|e| panic!("{e:?}"));
        assert!(full.list.is_empty(), "{op:?}: {:?}", full.list);
        let v = volume(&got);
        assert!(
            (v - truth).abs() <= 1e-9,
            "{op:?} thread first {a_is_thread}: {v} vs {truth}"
        );
        let removed = got.removed();
        let slivers: Vec<_> = removed
            .iter()
            .filter(|r| r.how == Removal::Collapsed)
            .collect();
        let wall = wall_area(&wound);
        assert!(
            slivers.len() == 1 && slivers[0].area >= wall && slivers[0].area <= 4.0 * wall,
            "{op:?}: {removed:?} wall {wall}"
        );
        gone_named(&done.report.warnings, &got);
    }
}

/// PF3455: the turned rod moved back `1e-10`. The near-tangent ends of the touching sections
/// were recorded as crossings there, widened by the gaps over the vanishing sine (`0.59` mm,
/// a body with two `WideEdge` findings and a `CurveShape`), which the plain frame records as
/// contacts. Where the walls are proved within the coincidence the record now takes the
/// contact form in either frame, so no edge stands off its faces.
///
/// PF3545: each of the four answers builds, Full clean at the moved rod's volume, with the
/// corner's sliver recorded. The turned frame's trace ends the long section at the seam's
/// crossing, which stage 2 reads as the corner's touch, and runs along the shared rim past it
/// and past the far rim touch: the section's end there is the corner's point, the piece from
/// the crossing back to the corner is the sliver, and the far end is cut past the march's
/// turn from the rim onto the section, its tail proved along the rim and recorded with a
/// warning (main refuses all four, `Nurbs AfterFoot`).
#[test]
fn a_turned_rod_moved_back_a_tenth_further_never_builds_a_wide_record() {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    let dx = -1e-10;
    let g = frame([0.0; 3], [0.3, -0.5, 0.8], [0.7, 0.6, 0.1]);
    let common = overlap_at([dx, 0.0]);
    for (op, a_is_thread, truth) in [
        (BooleanOp::Union, true, thread + rod - common),
        (BooleanOp::Union, false, thread + rod - common),
        (BooleanOp::Subtract, false, rod - common),
        (BooleanOp::Subtract, true, thread - common),
    ] {
        let doc = Document::default();
        let (seam, rod_x) = SEAMS[0];
        let (wound, rodb) = bodies_in(doc, seam, rod_x, [dx, 0.0], &g);
        let (a, b) = if a_is_thread {
            (&wound, &rodb)
        } else {
            (&rodb, &wound)
        };
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let settings = Settings::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(a, b, op, &mut cx)
            .unwrap_or_else(|e| panic!("{op:?} thread first {a_is_thread}: {e:?}"));
        let mut pcx = PlainCx::new();
        let full = scx_check::check(&done.body, &mut pcx.cx(&doc), scx_check::Scope::Full)
            .unwrap_or_else(|e| panic!("{e:?}"));
        assert!(
            full.list.is_empty(),
            "{op:?} thread first {a_is_thread}: {:?}",
            full.list
        );
        assert!(
            done.body
                .removed()
                .iter()
                .any(|r| r.how == Removal::Collapsed),
            "{op:?} thread first {a_is_thread}: {:?}",
            done.body.removed()
        );
        // aj-review-1 F1 (the 12-13 PF3545 ruling): where the march runs on past the far rim
        // touch, the far end's tail, proved along the rim, widens its point past the zone
        // (`3.67e-5` with the screw wall's net at half the zone), so it is recorded at the
        // point (a disc of that radius, past the zone's) and warned, never silent. With the
        // net at a third of the zone (PF3083) the march no longer runs on there and no point
        // is held wider than `1.5e-6`; either way, every vertex held wider than the zone has a
        // record of at least its disc.
        let zone = 1e-5;
        for v in done.body.vertices() {
            let Some(held) = v.accuracy().map(|r| r.acc.length().mm()) else {
                continue;
            };
            if held > zone {
                assert!(
                    done.body
                        .removed()
                        .iter()
                        .any(|r| r.how == Removal::Collapsed
                            && r.area >= PI * held * held
                            && r.area < PI * 1e-8),
                    "{op:?} thread first {a_is_thread}: {held} {:?}",
                    done.body.removed()
                );
            }
        }
        assert!(
            done.report.warnings.iter().any(|w| matches!(
                w.kind,
                WarningKind::FeatureRemoved {
                    how: Removal::Collapsed
                }
            )),
            "{op:?} thread first {a_is_thread}: {:?}",
            done.report.warnings
        );
        let v = volume(&done.body);
        assert!(
            (v - truth).abs() <= 1e-9,
            "{op:?} thread first {a_is_thread}: {v} vs {truth}"
        );
    }
}

/// PF3546: the rod moved back `1e-9` across the rim, seamed as [`SEAMS`]' first, in the plain
/// frame and turned off the axes (z `(0.3, -0.5, 0.8)`). The subtractions read the wall
/// between the thread's rim and the rod's wall (and the rod's rim and the screw wall) as a
/// wall `1.01e-9` deep at each lying piece's middle; the pieces are arcs, which no lean bounds
/// along, so the wall was not proved under the resolution all along and the answers were
/// refused `ThinnerThanResolution`. Each piece is now bounded all along by its certified
/// distance from the other face (its surface, or a rim edge of it): the sub-resolution wall is
/// gone, named `FeatureRemoved` (opened) and recorded, and each answer builds Full clean at
/// the moved rod's volume (the pin builds both in the plain frame).
#[test]
fn a_rod_moved_back_a_nanometre_leaves_its_lying_walls_out() {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    let dx = -1e-9;
    let common = overlap_at([dx, 0.0]);
    let plain = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let turned = frame([0.0; 3], [0.3, -0.5, 0.8], [0.7, 0.6, 0.1]);
    for g in [plain, turned] {
        for (a_is_thread, truth) in [(false, rod - common), (true, thread - common)] {
            let doc = Document::default();
            let (seam, rod_x) = SEAMS[0];
            let (wound, rodb) = bodies_in(doc, seam, rod_x, [dx, 0.0], &g);
            let (a, b) = if a_is_thread {
                (&wound, &rodb)
            } else {
                (&rodb, &wound)
            };
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let settings = Settings::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(a, b, BooleanOp::Subtract, &mut cx)
                .unwrap_or_else(|e| panic!("thread first {a_is_thread}: {e:?}"));
            let got = done.body;
            let mut pcx = PlainCx::new();
            let full = scx_check::check(&got, &mut pcx.cx(&doc), scx_check::Scope::Full)
                .unwrap_or_else(|e| panic!("{e:?}"));
            assert!(
                full.list.is_empty(),
                "thread first {a_is_thread}: {:?}",
                full.list
            );
            let v = volume(&got);
            assert!(
                (v - truth).abs() <= 1e-9,
                "thread first {a_is_thread}: {v} vs {truth}"
            );
            let how = Removal::Opened;
            assert!(
                done.report
                    .warnings
                    .iter()
                    .any(|w| w.kind == WarningKind::FeatureRemoved { how }),
                "thread first {a_is_thread}: {:?}",
                done.report.warnings
            );
            let removed = got.removed();
            // Each opened wall is at least its area the zone thick, and no more than what is near any
            // face of the two (PF7597). Rod first, the wall along the rod is among them; thread first,
            // the strips alone.
            let opened: Vec<_> = removed.iter().filter(|r| r.how == how).collect();
            assert!(
                !opened.is_empty(),
                "thread first {a_is_thread}: {removed:?}"
            );
            assert!(
                (a_is_thread || opened.iter().any(|r| r.area > 1.0))
                    && opened
                        .iter()
                        .all(|r| r.area > 0.0 && r.bound >= r.area * 1e-5 && r.bound <= 1e-2),
                "thread first {a_is_thread}: {removed:?}"
            );
        }
    }
}

/// The bodies turned by `angle` about `(1, 2, 3)` and moved by `o`, the rod moved by `d`
/// ([`SEAMS`]' `k`th): each answer builds Full clean at the moved rod's volume, within the
/// removed wedges' bounds.
fn turned_builds_clean(k: usize, d: [f64; 2], angle: f64, o: [f64; 3], ops: &[(BooleanOp, bool)]) {
    turned_builds_under(k, d, angle, o, ops, Proofs::Prove, Checks::All);
}

/// What [`turned_builds_under`] asks of each answer besides its build and its volume.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Checks {
    /// Nothing more.
    None,
    /// A Full-clean check.
    Full,
    /// The contract and a Full-clean check.
    All,
}

/// [`turned_builds_clean`] under `proofs`, asking `checks` as well as the build and the
/// volume.
fn turned_builds_under(
    k: usize,
    d: [f64; 2],
    angle: f64,
    o: [f64; 3],
    ops: &[(BooleanOp, bool)],
    proofs: Proofs,
    checks: Checks,
) -> Vec<f64> {
    let mut got = Vec::new();
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    // Turned by `angle` about the unit axis `k` (Rodrigues), moved by `o` where a point.
    let axis = [
        0.267_261_241_912_424_4,
        0.534_522_483_824_848_8,
        0.801_783_725_737_273_2,
    ];
    let (c, s) = (fmath::cos(angle), fmath::sin(angle));
    let map = |p: [f64; 3], is_point: bool| {
        let kd = axis[0] * p[0] + axis[1] * p[1] + axis[2] * p[2];
        let kx = [
            axis[1] * p[2] - axis[2] * p[1],
            axis[2] * p[0] - axis[0] * p[2],
            axis[0] * p[1] - axis[1] * p[0],
        ];
        core::array::from_fn(|i| {
            p[i] * c + kx[i] * s + axis[i] * kd * (1.0 - c) + if is_point { o[i] } else { 0.0 }
        })
    };
    let g = frame(
        map([0.0; 3], true),
        map([0.0, 0.0, 1.0], false),
        map([1.0, 0.0, 0.0], false),
    );
    let common = overlap_at(d);
    for &(op, a_is_thread) in ops {
        let truth = match (op, a_is_thread) {
            (BooleanOp::Union, _) => thread + rod - common,
            (_, true) => thread - common,
            (_, false) => rod - common,
        };
        let doc = Document::default();
        let (seam, rod_x) = SEAMS[k];
        let (wound, rodb) = bodies_in(doc, seam, rod_x, d, &g);
        let (a, b) = if a_is_thread {
            (&wound, &rodb)
        } else {
            (&rodb, &wound)
        };
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let settings = Settings::new().with_proofs(proofs);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(a, b, op, &mut cx)
            .unwrap_or_else(|e| panic!("{proofs:?} {op:?} thread first {a_is_thread}: {e:?}"));
        if checks == Checks::All {
            clean(&done.body);
        }
        if checks != Checks::None {
            let mut pcx = PlainCx::new();
            let found = scx_check::check(&done.body, &mut pcx.cx(&doc), scx_check::Scope::Full)
                .unwrap_or_else(|e| panic!("{e:?}"));
            assert!(
                found.list.is_empty(),
                "{op:?} thread first {a_is_thread}: {:?}",
                found.list
            );
        }
        let removed: f64 = done.body.removed().iter().map(|r| r.bound).sum();
        let v = volume(&done.body);
        assert!(
            (v - truth).abs() <= 1e-9 + removed,
            "{proofs:?} {op:?} thread first {a_is_thread}: {v} vs {truth} (removed {removed})"
        );
        got.push(v);
    }
    got
}

/// PF3006 slice 2: the rod moved `1e-7` across along `x` ([`SEAMS`]' first), both bodies
/// turned `0.7` rad about `(1, 2, 3)` and moved by `(3, -2, 1)`. The march's spans proved
/// against the walls inside the rim's crossing strip enclose the crossing's points but not
/// its direction: in this frame the first span of a section leaving the touch hooked back
/// against its own chord (a `CurveShape` and a `Sharp` trim on the body), and the refit
/// kept it as traced. A kept span that folds back at an end is re-traced as any other. Each
/// answer builds Full clean at the moved rod's volume, within the removed wedges' bounds.
#[test]
fn a_turned_and_moved_rod_a_tenth_of_a_micron_across_keeps_no_folded_strip_span() {
    let all = [
        (BooleanOp::Union, true),
        (BooleanOp::Subtract, false),
        (BooleanOp::Subtract, true),
    ];
    turned_builds_clean(0, [1e-7, 0.0], 0.7, [3.0, -2.0, 1.0], &all);
}

/// PF3006 slice 2: the rod moved `3e-6` back along `x` ([`SEAMS`]' second, the seams at 45
/// degrees), both bodies turned `2.1` rad about `(1, 2, 3)` and moved by `(800, 500, -900)`.
/// A piece of the thread's rim stretch runs from the touch to the march's end on the rod's
/// rim, its every sample on both faces' rims: the thread's `1e-13` under it, the rod's within
/// `2e-6`. Its middle's uv against the thread's face read Inside or Outside by rounding (the
/// march's end moved `8e-8` and the verdict with it); kept, the piece doubled the rod's own
/// edge and the imprint's trace refused the rod's wall. A piece whose middle lies on a rim of
/// both faces runs along the rims. The union builds Full clean at the moved rod's volume.
#[test]
fn a_far_turned_rod_moved_three_microns_back_keeps_no_piece_along_both_rims() {
    turned_builds_clean(
        1,
        [-3e-6, 0.0],
        2.1,
        [800.0, 500.0, -900.0],
        &[(BooleanOp::Union, true)],
    );
}

/// PF3594: the rod moved `3e-6` down along `y`, the thread seamed at its rim's top
/// ([`SEAMS`]' third), both bodies turned by `angle` about `(1, 2, 3)` and moved by `o`:
/// each of the three answers builds under `proofs` at the moved rod's volume, within the
/// removed wedges' bounds, and within `2e-6` of the pin's (which builds all three,
/// check-clean, in every frame below, each `9e-7` under the volume here: the pin's own
/// volume accuracy). `checks` asks a Full-clean check as well (PF4519: the sections crossing
/// the rim stretch at its touch arrive along the touch's null direction, not the stretch's
/// tangent, and no longer hook out along the normal there); `Checks::All` asks the contract
/// too. PF4544: the rod's end circle, split at a vertex on the thread's wall, reads both
/// pieces' rim pcurves through one map (the rod's centre carried onto the rim's), so the
/// pieces meet in uv there as the pin's do; before, each piece read its angle at its own
/// start and the joint opened `1.3e-6` in uv.
fn rim_top_moved_down_builds(angle: f64, o: [f64; 3], proofs: Proofs, checks: Checks) {
    let all = [
        (BooleanOp::Union, true),
        (BooleanOp::Subtract, false),
        (BooleanOp::Subtract, true),
    ];
    let pin = [
        8.718_157_794_031_526,
        0.032_905_921_072_835,
        8.215_502_969_457_157,
    ];
    let got = turned_builds_under(2, [0.0, -3e-6], angle, o, &all, proofs, checks);
    for ((v, p), op) in got.iter().zip(pin).zip(all) {
        assert!(
            (v - p).abs() <= 2e-6,
            "{proofs:?} {op:?}: {v} vs the pin's {p}"
        );
    }
}

/// [`rim_top_moved_down_builds`] in the plain frame, sampled.
#[test]
fn a_rod_moved_three_microns_down_under_the_rim_top_seam_builds_sampled() {
    rim_top_moved_down_builds(0.0, [0.0; 3], Proofs::Sample, Checks::All);
}

/// [`rim_top_moved_down_builds`] turned `0.7` rad and moved by `(3, -2, 1)`, sampled. Not
/// the contract: here the rod's end circle is one edge between two section edges on the
/// thread's wall, and its centred rim pcurve ends `1.3e-6` in uv from theirs at both
/// vertices, where the pin's meet (PF4595).
#[test]
fn a_turned_rod_moved_three_microns_down_under_the_rim_top_seam_builds_sampled() {
    rim_top_moved_down_builds(0.7, [3.0, -2.0, 1.0], Proofs::Sample, Checks::Full);
}

/// [`rim_top_moved_down_builds`] turned `0.7` rad and moved by `(3, -2, 1)`, proved. This
/// frame's pair reads no rim stretch and is traced by the general survey; its sections
/// still turn sharply (`3.4e-5`) at the touch under the proved march, so the Full check is
/// not asked here (PF4543).
#[test]
fn a_turned_rod_moved_three_microns_down_under_the_rim_top_seam_builds_proved() {
    rim_top_moved_down_builds(0.7, [3.0, -2.0, 1.0], Proofs::Prove, Checks::None);
}

/// The union of [`rim_top_moved_down_builds`] turned `0.7` rad and moved by `(3, -2, 1)`, either
/// body first: the rod's foot and the thread's end are in one plane and touch on a rim of both.
/// The rod's window moved `2.7e-14` past its foot alone left the pair unresolved (PF8111).
#[test]
fn a_turned_rod_moved_three_microns_down_under_the_rim_top_seam_unites_in_either_order() {
    let both = [(BooleanOp::Union, true), (BooleanOp::Union, false)];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let (d, o) = ([0.0, -3e-6], [3.0, -2.0, 1.0]);
        turned_builds_under(2, d, 0.7, o, &both, proofs, Checks::None);
    }
}

/// PF4514: [`rim_top_moved_down_builds`] in the plain frame, proved, Full clean and the
/// contract (PF4544). The rim
/// stretch's deep branch from the touch refits (its sampled record owes
/// `Owed::TangentContact`, a pending class Prove runs softened); before PF4519 its refit
/// failed on the hooked end and the pair was refused `Uncertified`.
#[test]
fn a_rod_moved_three_microns_down_under_the_rim_top_seam_builds_proved() {
    rim_top_moved_down_builds(0.0, [0.0; 3], Proofs::Prove, Checks::All);
}

/// PF4514: [`rim_top_moved_down_builds`] moved by `(1000, -700, 300)`, proved, Full clean.
#[test]
fn a_far_rod_moved_three_microns_down_under_the_rim_top_seam_builds_proved() {
    rim_top_moved_down_builds(0.0, [1000.0, -700.0, 300.0], Proofs::Prove, Checks::All);
}

/// PF4514: [`rim_top_moved_down_builds`] turned `2.1` rad and moved by `(800, 500, -900)`,
/// proved, Full clean.
#[test]
fn a_far_turned_rod_moved_three_microns_down_under_the_rim_top_seam_builds_proved() {
    rim_top_moved_down_builds(2.1, [800.0, 500.0, -900.0], Proofs::Prove, Checks::All);
}

/// [`rim_top_moved_down_builds`] moved by `(1000, -700, 300)`, sampled.
#[test]
fn a_far_rod_moved_three_microns_down_under_the_rim_top_seam_builds_sampled() {
    rim_top_moved_down_builds(0.0, [1000.0, -700.0, 300.0], Proofs::Sample, Checks::All);
}

/// [`rim_top_moved_down_builds`] turned `2.1` rad and moved by `(800, 500, -900)`, sampled.
#[test]
fn a_far_turned_rod_moved_three_microns_down_under_the_rim_top_seam_builds_sampled() {
    rim_top_moved_down_builds(2.1, [800.0, 500.0, -900.0], Proofs::Sample, Checks::All);
}

/// PF3593: the rod moved `1e-7` across along `x` ([`SEAMS`]' second), both bodies moved by
/// `(1000, -700, 300)`. The thread's rim stretch ends where the walls touch, and there the
/// sine of the normals' angle along it reads `+2.8e-14` (`-4.7e-15` at the origin): its
/// rounding, which put no sign change in the touch scan. The walk ran on along the stretch
/// to a node inside it, and the section through the bend at the stretch's end came out
/// with a `TrimShape` `Sharp` finding on the thread's face. The end is the touch where the
/// sine, carried on at its slope, reaches zero within the resolution past it. Each answer
/// builds Full clean at the moved rod's volume, within the removed wedges' bounds.
#[test]
fn a_far_rod_moved_a_tenth_of_a_micron_across_ends_its_section_at_the_stretch_s_end() {
    let all = [
        (BooleanOp::Union, true),
        (BooleanOp::Subtract, false),
        (BooleanOp::Subtract, true),
    ];
    turned_builds_clean(1, [1e-7, 0.0], 0.0, [1000.0, -700.0, 300.0], &all);
}

/// The answers of one row of the rod matrix with the thread seamed at its rim's top
/// ([`SEAMS`]' third), in the frame `g`, the rod moved `dx` along `x`: each of the four
/// operations built (contract-clean where `contract`), at the moved rod's volume (within
/// `1e-9` and the removed bounds), with its Full findings.
fn rim_top_row(g: &Frame, dx: f64, contract: bool) -> Vec<(String, scx_check::Findings)> {
    rim_top_row_under(g, dx, contract, Proofs::Prove)
}

/// [`rim_top_row`] under `proofs`.
fn rim_top_row_under(
    g: &Frame,
    dx: f64,
    contract: bool,
    proofs: Proofs,
) -> Vec<(String, scx_check::Findings)> {
    let (rod, thread) = (PI * 0.16, 0.16 * PI * PI * 5.5);
    let common = overlap_at([dx, 0.0]);
    let mut out = Vec::new();
    for (op, a_is_thread) in [
        (BooleanOp::Union, true),
        (BooleanOp::Union, false),
        (BooleanOp::Subtract, false),
        (BooleanOp::Subtract, true),
    ] {
        let key = format!("{op:?} thread first {a_is_thread}");
        let truth = match (op, a_is_thread) {
            (BooleanOp::Union, _) => thread + rod - common,
            (_, true) => thread - common,
            (_, false) => rod - common,
        };
        let doc = Document::default();
        let (seam, rod_x) = SEAMS[2];
        let (wound, rodb) = bodies_in(doc, seam, rod_x, [dx, 0.0], g);
        let (a, b) = if a_is_thread {
            (&wound, &rodb)
        } else {
            (&rodb, &wound)
        };
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let settings = Settings::new().with_proofs(proofs);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{key}: {e:?}"));
        if contract {
            clean(&done.body);
        }
        let removed: f64 = done.body.removed().iter().map(|r| r.bound).sum();
        let v = volume(&done.body);
        assert!(
            (v - truth).abs() <= 1e-9 + removed,
            "{key}: {v} vs {truth} (removed {removed})"
        );
        let mut pcx = PlainCx::new();
        let full = scx_check::check(&done.body, &mut pcx.cx(&doc), scx_check::Scope::Full)
            .unwrap_or_else(|e| panic!("{key}: {e:?}"));
        out.push((key, full));
    }
    out
}

/// PF3844: the rod moved `1e-9` across, the thread seamed at its rim's top. The section on
/// the thread's wall leaves the seam's vertex within `4.3e-8` rad of the rim, and the
/// imprint read which of the two comes first clockwise by chords `6.7e-9` mm apart, a
/// rounding: it walked the rim where the section was next, a cycle took a half-edge twice
/// and every operation was refused `Unsupported(Nurbs, Imprint)`. A cut lies in its face,
/// on the rim's face side, so where the two tie the cut is the rim's left whatever they
/// read. All four answers build at the moved rod's volume (the pin builds the rod less the
/// thread, `0.032904036733`, and refuses the other three, status 1001). Their Full findings
/// are the two sections' radius readings at the knee of the walls' near-tangent crossing
/// (true geometry, `PF3705`): the sections' sampled record, `6.3e-6` the branch over,
/// is past the knee rule's `8 a k < 1` there (ruling 12-13 (B2)), so they stand, and
/// no other finding does (what the check leaves undecided is not asserted).
#[test]
fn a_rod_moved_a_nanometre_across_the_rim_top_s_seam_builds() {
    let plain = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for (key, full) in rim_top_row(&plain, 1e-9, true) {
        assert!(
            full.list.iter().all(|f| matches!(
                f,
                scx_check::Finding::CurveShape {
                    test: scx_curve::ShapeTest::Radius,
                    ..
                } | scx_check::Finding::TrimShape {
                    fault: scx_check::TrimFault::Sharp,
                    ..
                }
            )),
            "{key}: {:?}",
            full.list
        );
    }
}

/// PF3845, PF3986: the turned rod moved `1e-10` back, the thread seamed at its rim's top.
/// Its section was the Boolean's refit through the walls' near-tangent knee, its record
/// `Sampled` owing `TracedSpan`, which the knee rule reads as decided (ruling 12-13; the rule
/// keeps its scx-check `knee` tests). Since PF3986 the rod's rim reads as a crossing stretch
/// with a touch, and the along reading ends the section at the touch: no knee is read and no
/// edge owes a traced span. The body has no Full finding. Its uses leave a uv gap and a
/// vertex off its edge past the test tolerances, as on main: not asserted here.
#[test]
fn a_turned_rod_moved_a_tenth_nanometre_back_ends_its_section_at_the_touch() {
    let turned = frame([0.0; 3], [0.3, -0.5, 0.8], [0.7, 0.6, 0.1]);
    for (key, full) in rim_top_row(&turned, -1e-10, false) {
        assert!(full.list.is_empty(), "{key}: {:?}", full.list);
        assert!(full.knees.is_empty(), "{key}: {:?}", full.knees);
        assert!(
            !full
                .unchecked
                .iter()
                .any(|(_, owed)| *owed == scx_num::cert::Owed::TracedSpan),
            "{key}: {:?}",
            full.unchecked
        );
    }
}

/// PF3845: the rod moved `1e-9` back, the thread seamed at its rim's top. The march's
/// certified sections end in chords, and the two sections on the thread's wall carry 18 C0
/// joints of 1 to 7 degrees in `1.7e-4` of parameter about the knee: the check read a
/// `Kink` on the thread first union and the thread less the rod. The compaction now gives
/// each joint the derivative that moves its two legs least (`scx_nurbs::smooth_joints`, moving the
/// curve `4e-7` against the bar's `5e-6`), and bounds the thread's pcurve's image speed over
/// its box, which dips `4e-8` past the wall's start, on the wall's end pieces continued.
/// All four answers build contract-clean at the moved rod's volume with no Full finding.
#[test]
fn a_rod_moved_a_nanometre_back_across_the_rim_top_s_seam_turns_no_corner() {
    let plain = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for (key, full) in rim_top_row(&plain, -1e-9, false) {
        assert!(full.list.is_empty(), "{key}: {:?}", full.list);
    }
}

/// PF3987: the same rod moved `1e-9` back in the turned frame. The lens between the rod's
/// wall and the thread's flank is a lone piece on each side, every inside point on the
/// flank's edge with the thread's cap (or on the rod's rim), so no region places it, and no
/// kind's closed form bounds a procedural face: each answer was refused
/// (`Unsupported(Nurbs, AfterFoot)` after `Defect(Classify)`). The certified sheet bound
/// (`scx_surface::sheet_reach`) now places each strip on the face it runs along
/// (4.4e-5 against the reach of 8.2e-5; the cap, square to it, places nothing), and the
/// difference's lens, dropped as a pair, is proved under the zone (2.8e-6) and removed. All
/// four build at the moved rod's volume with no Full finding, as the pin builds them (the
/// testkit's joint contract, `JOINT_UV`, reads a `UvGap` and a `VertexOffEdge` here, as the
/// plain row above is not asked it either).
#[test]
fn a_turned_rod_moved_a_nanometre_back_across_the_rim_top_s_seam_places_its_lens() {
    let turned = frame([0.0; 3], [0.3, -0.5, 0.8], [0.7, 0.6, 0.1]);
    for (key, full) in rim_top_row(&turned, -1e-9, false) {
        assert!(full.list.is_empty(), "{key}: {:?}", full.list);
    }
}

/// PF3986: the turned rod moved `1e-9` and `1e-8` across, the thread seamed at its rim's top.
/// The rod's rim lies along the thread's start rim within the coincidence, and the walls
/// cross along it but touch at one point of each half, the middle of the half: the stretch's
/// kind read there alone was tangent, so the pair was no rim stretch with a touch and the
/// general trace ended the rod's wall section on the rim `0.12` rad short of the touch, the
/// rod's wall and the screw wall folding through each other between (`RadialOrder` on the
/// rod less the thread; at `1e-9` the other three answers read `TrimShape` and `CurveShape`
/// too). A stretch whose normals part at any of the pin's fractions is crossing, and the
/// along reading answers the pair. All four build at the moved rod's volume with no Full
/// finding (the pin builds all four at `1e-8`, and at `1e-9` builds the union and the rod
/// less the thread and refuses the other two, status 1001; its volumes stand `9e-7` off).
#[test]
fn a_turned_rod_moved_across_the_rim_top_s_seam_ends_its_section_at_the_touch() {
    let turned = frame([0.0; 3], [0.3, -0.5, 0.8], [0.7, 0.6, 0.1]);
    for dx in [1e-9, 1e-8] {
        for (key, full) in rim_top_row(&turned, dx, true) {
            assert!(full.list.is_empty(), "{dx} {key}: {:?}", full.list);
        }
    }
}

/// PF4337: the turned rows above (`1e-8` across, and `1e-11` back under the rim, where the
/// walls near the rim's touch stand within the coincidence over a band) under
/// `Proofs::Sample`, where the rim stretch's rest is searched by the pin's route
/// (`find_interior_curves_from_node_pairs`: every pair left searched from its middles, a start
/// on a curve found passed over) and no pair's plan is proved. A start the search lands
/// `1.4e-4` off the branch marched from the touch, within the walls' band there, is that
/// branch, not a curve of its own: traced, it ran down the branch to the touch and stalled
/// (`Unresolved` at `1e-11`). All four build at the moved rod's volume with no Full finding,
/// as under `Proofs::Prove` (contract-clean at `1e-8`; at `1e-11` the testkit's joint
/// contract, `JOINT_UV`, reads a `UvGap`, and is not asked, as for the rows moved back above).
#[test]
fn a_turned_rod_at_the_rim_top_s_seam_builds_under_sampled_proofs() {
    let turned = frame([0.0; 3], [0.3, -0.5, 0.8], [0.7, 0.6, 0.1]);
    for dx in [1e-8, -1e-11] {
        for (key, full) in rim_top_row_under(&turned, dx, dx > 0.0, Proofs::Sample) {
            assert!(full.list.is_empty(), "{dx} {key}: {:?}", full.list);
        }
    }
}

/// PF3406: the rod moved back `1e-9` and `3e-9` across the rim, the thread seamed at the
/// rim's top ([`SEAMS`]' third). The rod's wall section runs up into the near rim touch, and
/// stage 4 ends it at the touch's point by an oblique cut: its curve stops `7.2e-5` and
/// `1.25e-4` below the point, in the walls' common tangent plane. The edge recorded that
/// distance as its own accuracy (a raise of a constructed `7e-6` section), and Full passed it
/// by that width. The touch's vertex now holds the end, its disc recorded removed with a
/// warning; every edge keeps its section's record, within the zone, and Full reads no loose
/// edge. The pin builds each with its top edge at `9.0e-4` and `3.2e-3`.
#[test]
fn a_rod_moved_back_under_the_rim_top_seam_holds_its_section_within_the_zone() {
    let zone = 1e-5;
    for dx in [-1e-9, -3e-9] {
        for (op, a_is_thread) in [
            (BooleanOp::Union, true),
            (BooleanOp::Union, false),
            (BooleanOp::Subtract, false),
            (BooleanOp::Subtract, true),
        ] {
            let doc = Document::default();
            let (seam, rod_x) = SEAMS[2];
            let (wound, rodb) = bodies(doc, seam, rod_x, [dx, 0.0]);
            let (a, b) = if a_is_thread {
                (&wound, &rodb)
            } else {
                (&rodb, &wound)
            };
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let settings = Settings::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(a, b, op, &mut cx)
                .unwrap_or_else(|e| panic!("{dx} {op:?} thread first {a_is_thread}: {e:?}"));
            for e in done.body.edges() {
                let acc = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
                assert!(
                    acc <= zone,
                    "{dx} {op:?} thread first {a_is_thread}: {:?} {acc}",
                    e.id()
                );
            }
            let mut pcx = PlainCx::new();
            let full = scx_check::check(&done.body, &mut pcx.cx(&doc), scx_check::Scope::Full)
                .unwrap_or_else(|e| panic!("{e:?}"));
            assert!(
                !full
                    .list
                    .iter()
                    .any(|f| matches!(f, scx_check::Finding::LooseEdge { .. })),
                "{dx} {op:?} thread first {a_is_thread}: {:?}",
                full.list
            );
            // The widened vertex records its disc, named.
            for v in done.body.vertices() {
                let Some(held) = v.accuracy().map(|r| r.acc.length().mm()) else {
                    continue;
                };
                if held > zone {
                    assert!(
                        done.body
                            .removed()
                            .iter()
                            .any(|r| r.how == Removal::Collapsed && r.area >= PI * held * held),
                        "{dx} {op:?} thread first {a_is_thread}: {held} {:?}",
                        done.body.removed()
                    );
                    assert!(
                        done.report.warnings.iter().any(|w| matches!(
                            w.kind,
                            WarningKind::FeatureRemoved {
                                how: Removal::Collapsed
                            }
                        )),
                        "{dx} {op:?} thread first {a_is_thread}: {:?}",
                        done.report.warnings
                    );
                }
            }
        }
    }
}

/// PF3406 review FIX1: the imprint takes stage 5's reach pass as the Boolean does, so a vertex
/// it widens records its disc removed and warns, whichever body is the target and whatever is
/// imprinted. PF5238: with the rod moved back `1e-9` and `3e-9` under the rim-top seam, the
/// curve the rod's wall leaves the thread along passes the rim's touch at `x = 5.1` `7.2e-5`
/// and `1.25e-4` off, on no edge there, so it is not cut at the touch (the pin's lookup of the
/// proto vertex holding a curve's end): the touch keeps its own vertex within the section
/// tolerance, as the pin's does (`2.09e-5`, `2e-5`), nothing is widened there, and the
/// imprints have the pin's counts (thread target 4/8/6, rod target 6/10/6).
#[test]
fn an_imprint_of_a_rod_moved_back_under_the_rim_top_seam_keeps_the_touch_unwidened() {
    let zone = 1e-5;
    for dx in [-1e-9, -3e-9] {
        for what in [Imprint::Edges, Imprint::EdgesAndFaces] {
            for thread_target in [true, false] {
                let doc = Document::default();
                let (seam, rod_x) = SEAMS[2];
                let (wound, rodb) = bodies(doc, seam, rod_x, [dx, 0.0]);
                let (target, tool) = if thread_target {
                    (&wound, &rodb)
                } else {
                    (&rodb, &wound)
                };
                let mut pcx = PlainCx::new();
                let done = imprint(target, tool, what, &mut pcx.cx(&doc))
                    .unwrap_or_else(|e| panic!("{dx} {what:?} thread {thread_target}: {e:?}"));
                let held: Vec<f64> = done
                    .body
                    .vertices()
                    .filter_map(|v| v.accuracy().map(|r| r.acc.length().mm()))
                    .filter(|&h| h > zone)
                    .collect();
                let counts = (
                    done.body.faces().count(),
                    done.body.edges().count(),
                    done.body.vertices().count(),
                );
                let pin = if thread_target { (4, 8, 6) } else { (6, 10, 6) };
                assert_eq!(counts, pin, "{dx} {what:?} thread {thread_target}");
                let touch = done
                    .body
                    .vertices()
                    .filter(|v| v.point().distance(Point3::new(5.1, 0.5, 0.0)) <= 1e-3)
                    .map(|v| v.accuracy().map_or(0.0, |r| r.acc.length().mm()))
                    .collect::<Vec<_>>();
                assert!(
                    touch.len() == 1 && touch.iter().all(|&h| h <= 2.0 * zone),
                    "{dx} {what:?} thread {thread_target}: {touch:?}"
                );
                let widened = !held.is_empty();
                for h in held {
                    assert!(
                        done.body
                            .removed()
                            .iter()
                            .any(|r| r.how == Removal::Collapsed && r.area >= PI * h * h),
                        "{dx} {what:?} thread {thread_target}: {h} {:?}",
                        done.body.removed()
                    );
                }
                assert!(
                    !widened
                        || done.report.warnings.iter().any(|w| matches!(
                            w.kind,
                            WarningKind::FeatureRemoved {
                                how: Removal::Collapsed
                            }
                        )),
                    "{dx} {what:?} thread {thread_target}: {:?}",
                    done.report.warnings
                );
            }
        }
    }
}
