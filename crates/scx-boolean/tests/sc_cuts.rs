// Written for solidcorex. Apache-2.0.
//! SolidCraft's boolean tests (PF3018 batch B7), restated as the booleans they call. What
//! the app adds (extents "to" a face or point, picks, placements, hidden bodies, which body
//! a join goes to) is SolidCraft's own; the kernel's part is the boolean of the bodies it
//! builds, judged here against closed forms (or a quadrature of one, to 1e-12) and a Full
//! check. Each test names the SolidCraft test it restates and its path.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use scx_num::fmath;

use scx_boolean::{BooleanError, BooleanOp, Tool, split, split_faces};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::Segment;

use crate::sc::{
    area, clean, cuboid, frame, near, p, polygon, prism, quad, rod, run, strip, try_run, volume,
};

/// SolidCraft's `grazing_cut_names_the_original_selectable_face`
/// (`apps/solidcraft-cli/tests/run_strict.rs`, #27977): a triangle prism (z -50 to 50) cut
/// by a cylinder along x (x -16 to 6.5) about the line y 0, z 25, whose bottom grazes the
/// near-flat side from (-2.3934, -7.5499) to (2.3928, -7.5501). Diameters 15.09 (clear of
/// that side) and 15.11 (crossing it) build one solid, Full-clean, to the volume the
/// quadrature of the cylinder's section strips gives (SolidCraft's recorded 846.30598672909
/// and 845.82867782461 agree with it to 3e-11). At 15.10 the cylinder's bottom line crosses the
/// side's plane at a 2e-5 slope: SolidCraft refuses there (the pin's `CurveCusp`); here
/// it builds to truth or refuses by name, never a defect. The triangle given from each of its
/// corners first (SolidCraft rotates its DXF order) must not change the answer.
#[test]
fn grazing_cut_names_the_original_selectable_face() {
    let (a, b, c): ([f64; 2], [f64; 2], [f64; 2]) =
        ([8.2373, -3.7476], [-2.3934, -7.5499], [2.3928, -7.5501]);
    let tri = [a, b, c];
    let prism_area = 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs();
    let along = |x: f64| -> Option<(f64, f64)> {
        let ys: Vec<f64> = [(a, b), (b, c), (c, a)]
            .iter()
            .filter(|(p, q)| (p[0] - x) * (q[0] - x) <= 0.0 && p[0] != q[0])
            .map(|(p, q)| p[1] + (x - p[0]) / (q[0] - p[0]) * (q[1] - p[1]))
            .collect();
        let lo = ys.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = ys.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (lo <= hi).then_some((lo, hi))
    };
    let truth = |r: f64| {
        let mut breaks = vec![b[0], c[0], 6.5];
        for (p, q) in [(a, b), (b, c), (c, a)] {
            for yy in [-r, r] {
                if (p[1] - yy) * (q[1] - yy) < 0.0 {
                    breaks.push(p[0] + (yy - p[1]) / (q[1] - p[1]) * (q[0] - p[0]));
                }
            }
        }
        breaks.retain(|x| (b[0]..=6.5).contains(x));
        breaks.sort_by(f64::total_cmp);
        breaks.dedup();
        let removed = quad(
            |x| along(x).map_or(0.0, |(lo, hi)| strip(r, lo, hi)),
            &breaks,
            400,
        );
        prism_area * 100.0 - removed
    };
    for (d, recorded) in [
        (15.09, Some(846.305_986_729_093_8)),
        (15.11, Some(845.828_677_824_610_6)),
        (15.10, None),
    ] {
        let want = truth(d / 2.0);
        if let Some(sc) = recorded {
            near(want, sc, 1e-12, "SolidCraft's recorded volume");
        }
        for first in 0..3 {
            let corners: Vec<[f64; 2]> = (0..3).map(|i| tri[(first + i) % 3]).collect();
            let body = prism(polygon(&corners), vec![], &Frame::WORLD, -50.0, 50.0);
            let tool = rod([-16.0, 0.0, 25.0], [1.0, 0.0, 0.0], d / 2.0, 22.5);
            let what = format!("diameter {d}, corner {first} first");
            match try_run(&body, &tool, BooleanOp::Subtract) {
                Ok(res) => {
                    clean(&res, 1, &what);
                    near(volume(&res), want, 1e-9, &what);
                }
                Err(e) => {
                    assert!(recorded.is_none(), "{what}: {e:?}");
                    assert!(
                        matches!(e, BooleanError::Refused(_) | BooleanError::Unsupported(_)),
                        "{what}: {e:?}"
                    );
                }
            }
        }
    }
}

/// SolidCraft's `blind_cut_inside_a_cylinder_keeps_only_planes_and_cylinders`
/// (`crates/engine/src/cmd/face_tests.rs`, #308): a 40 x 30 x 3 hinge leaf, a knuckle (r 4
/// along x about y 33, z 4) joined to it, a pin hole (r 2) through the knuckle, and a gap
/// (x 12 to 28, y 29 to 40) cut from the floor up to z 3.3, ending inside the knuckle. Only
/// planes and cylinders are left (12 and 2), one solid, Full-clean, its volume the section's
/// area times 40 less the gap's share times 16.
#[test]
fn blind_cut_inside_a_cylinder_keeps_only_planes_and_cylinders() {
    let leaf = cuboid([0.0; 3], [40.0, 30.0, 3.0]);
    let knuckle = rod([0.0, 33.0, 4.0], [1.0, 0.0, 0.0], 4.0, 40.0);
    let hinge = run(&leaf, &knuckle, BooleanOp::Union);
    let pin = rod([-50.0, 33.0, 4.0], [1.0, 0.0, 0.0], 2.0, 100.0);
    let hinge = run(&hinge, &pin, BooleanOp::Subtract);
    let gap = cuboid([12.0, 29.0, 0.0], [28.0, 40.0, 3.3]);
    let res = run(&hinge, &gap, BooleanOp::Subtract);
    clean(&res, 1, "hinge");
    let (mut planes, mut cylinders, mut others) = (0, 0, 0);
    for f in res.faces() {
        match f.surface() {
            Surface::Plane(_) => planes += 1,
            Surface::Cylinder(_) => cylinders += 1,
            _ => others += 1,
        }
    }
    assert_eq!((planes, cylinders, others), (12, 2, 0));
    // The section at y: the leaf's [0, 3] (y up to 30) with the knuckle's [4 - s, 4 + s],
    // less the hole's [4 - t, 4 + t], up to `top`.
    let length = |y: f64, top: f64| {
        let dy = y - 33.0;
        let s = (16.0 - dy * dy).max(0.0).sqrt();
        let t = (4.0 - dy * dy).max(0.0).sqrt();
        let mut parts: Vec<(f64, f64)> = Vec::new();
        if (0.0..=30.0).contains(&y) {
            parts.push((0.0, 3.0));
        }
        if s > 0.0 {
            parts.push((4.0 - s, 4.0 + s));
        }
        parts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut union: Vec<(f64, f64)> = Vec::new();
        for (lo, hi) in parts {
            match union.last_mut() {
                Some(last) if lo <= last.1 => last.1 = last.1.max(hi),
                _ => union.push((lo, hi)),
            }
        }
        union
            .iter()
            .map(|&(lo, hi)| {
                let (lo, hi) = (lo.max(0.0), hi.min(top));
                let full = (hi - lo).max(0.0);
                let hole = (hi.min(4.0 + t) - lo.max(4.0 - t)).max(0.0);
                if t > 0.0 { full - hole } else { full }
            })
            .sum::<f64>()
    };
    // Kinks: where the knuckle meets the leaf's top (s 1) and the gap's (s 0.7), and the
    // hole the gap's top (t 0.7).
    let (r15, r1551, r351) = (15f64.sqrt(), 15.51f64.sqrt(), 3.51f64.sqrt());
    let breaks = [
        0.0,
        29.0,
        33.0 - r1551,
        33.0 - r15,
        30.0,
        31.0,
        33.0 - r351,
        33.0,
        33.0 + r351,
        35.0,
        33.0 + r15,
        33.0 + r1551,
        37.0,
    ];
    let section = quad(|y| length(y, f64::INFINITY), &breaks, 4);
    let gap_part = quad(|y| length(y, 3.3), &breaks[1..], 4);
    near(
        volume(&res),
        40.0 * section - 16.0 * gap_part,
        1e-9,
        "hinge",
    );
}

/// SolidCraft's `a_cut_to_a_point_on_a_round_wall_flush_with_the_profile_stops_at_that_height`
/// (`crates/engine/src/cmd/features_more_tests.rs`, #7330), the kernel's half: a cylinder
/// (r 5, 40 tall) less the cylinder its end face makes extruded 5 (the same wall, flush with
/// the end): pi 25 35 left, one solid. (The second half, a ring extruded to a point, is a new
/// body: no boolean.)
#[test]
fn a_cut_to_a_point_on_a_round_wall_flush_with_the_profile_stops_at_that_height() {
    let body = rod([0.0; 3], [0.0, 0.0, 1.0], 5.0, 40.0);
    let tool = rod([0.0; 3], [0.0, 0.0, 1.0], 5.0, 5.0);
    let res = run(&body, &tool, BooleanOp::Subtract);
    clean(&res, 1, "round wall");
    near(volume(&res), PI * 25.0 * 35.0, 1e-9, "round wall");
}

/// SolidCraft's `a_cut_to_a_point_on_a_wall_along_the_cut_stops_at_that_height`
/// (`crates/engine/src/cmd/features_more_tests.rs`, #11923): a 12 mm square from the top of
/// a cylinder (r 20, 25 tall) cut down to z 12.5 takes 12 x 12 x 12.5.
#[test]
fn a_cut_to_a_point_on_a_wall_along_the_cut_stops_at_that_height() {
    let body = rod([0.0; 3], [0.0, 0.0, 1.0], 20.0, 25.0);
    let res = run(
        &body,
        &cuboid([-6.0, -6.0, 12.5], [6.0, 6.0, 25.0]),
        BooleanOp::Subtract,
    );
    clean(&res, 1, "slot");
    near(volume(&res), PI * 400.0 * 25.0 - 1800.0, 1e-9, "slot");
}

/// SolidCraft's `a_cut_to_a_point_on_a_wall_flush_with_the_profile_stops_at_that_height`
/// (`crates/engine/src/cmd/features_more_tests.rs`, #7330): a 10 x 6 x 40 box less its end
/// face extruded 5 (flush with all four walls) keeps 2100; less a 10 x 4 strip of that face
/// (flush with the end walls, short of the long ones) extruded 5 keeps 2200.
#[test]
fn a_cut_to_a_point_on_a_wall_flush_with_the_profile_stops_at_that_height() {
    let body = cuboid([0.0; 3], [10.0, 6.0, 40.0]);
    for (tool, want) in [
        (cuboid([0.0; 3], [10.0, 6.0, 5.0]), 2100.0),
        (cuboid([0.0, 1.0, 0.0], [10.0, 5.0, 5.0]), 2200.0),
    ] {
        let res = run(&body, &tool, BooleanOp::Subtract);
        clean(&res, 1, "flush cut");
        near(volume(&res), want, 1e-10, "flush cut");
    }
}

/// SolidCraft's `a_cut_to_a_cylinder_on_both_sides_of_the_profile_ends_on_the_side_picked`
/// (`crates/engine/src/extent_tests.rs`, #23614): the cylinder r 5 about x 0, y 1 (10
/// tall) less the 1 x 1 bar over x -0.5 to 0.5, z 2 to 3 from y 0 out through either side:
/// toward -y it takes `A - 1`, toward +y `A + 1`, `A` the integral of sqrt(25 - x^2) over x
/// -0.5 to 0.5. (Ending it on the side picked is the app's extent.)
#[test]
fn a_cut_to_a_cylinder_on_both_sides_of_the_profile_ends_on_the_side_picked() {
    let (a, r) = (0.5_f64, 5.0_f64);
    let big = a * (r * r - a * a).sqrt() + r * r * fmath::asin(a / r);
    let body = rod([0.0, 1.0, 0.0], [0.0, 0.0, 1.0], r, 10.0);
    for (y0, y1, want) in [(-10.0, 0.0, big - 1.0), (0.0, 10.0, big + 1.0)] {
        let res = run(
            &body,
            &cuboid([-a, y0, 2.0], [a, y1, 3.0]),
            BooleanOp::Subtract,
        );
        clean(&res, 1, "bar");
        near(PI * r * r * 10.0 - volume(&res), want, 1e-9, "bar");
    }
}

/// SolidCraft's `far_end_through_all_join_outward_from_the_far_face_builds`
/// (`crates/engine/src/extent_tests.rs`), the kernel's half: a 16 x 16 pad on the top of a
/// 20 x 20 x 10 block, 11.2 tall (the app's margined reach), joins to one solid of
/// 4000 + 256 x 11.2.
#[test]
fn far_end_through_all_join_outward_from_the_far_face_builds() {
    let block = cuboid([0.0; 3], [20.0, 20.0, 10.0]);
    let pad = cuboid([2.0, 2.0, 10.0], [18.0, 18.0, 21.2]);
    let res = run(&block, &pad, BooleanOp::Union);
    clean(&res, 1, "pad");
    near(volume(&res), 6867.2, 1e-10, "pad");
}

/// SolidCraft's `combine_placement_takes_a_between_faces_pick_with_a_snap`
/// (`crates/engine/src/tests.rs`, #23542), the kernel's half: the 10 x 10 x 30 key, placed
/// centred on the 100 x 60 x 10 plate and flush with its bottom, cuts a 10 x 10 x 10 pocket
/// through it: 59000 left.
#[test]
fn combine_placement_takes_a_between_faces_pick_with_a_snap() {
    let plate = cuboid([0.0; 3], [100.0, 60.0, 10.0]);
    let key = cuboid([45.0, 25.0, 0.0], [55.0, 35.0, 30.0]);
    let res = run(&plate, &key, BooleanOp::Subtract);
    clean(&res, 1, "keyed plate");
    near(volume(&res), 59000.0, 1e-10, "keyed plate");
}

/// SolidCraft's `combine_tube_and_overlapping_quarter_sector` (`crates/engine/src/tests.rs`,
/// #1865): a tube (r 15 to 20, z 0 to 20) and a quarter of the same annulus (z 10 to 30)
/// share both walls; the union is one solid of pi (20^2 - 15^2) (20 + 10 / 4).
#[test]
fn combine_tube_and_overlapping_quarter_sector() {
    let tube = prism(
        vec![Segment::circle(p(0.0, 0.0), 20.0, Sense::Forward)],
        vec![vec![Segment::circle(p(0.0, 0.0), 15.0, Sense::Reversed)]],
        &Frame::WORLD,
        0.0,
        20.0,
    );
    let sector = prism(
        vec![
            Segment::line(p(15.0, 0.0), p(20.0, 0.0)),
            Segment::arc(p(0.0, 0.0), p(20.0, 0.0), p(0.0, 20.0), Sense::Forward),
            Segment::line(p(0.0, 20.0), p(0.0, 15.0)),
            Segment::arc(p(0.0, 0.0), p(0.0, 15.0), p(15.0, 0.0), Sense::Reversed),
        ],
        vec![],
        &Frame::WORLD,
        10.0,
        30.0,
    );
    let res = run(&tube, &sector, BooleanOp::Union);
    clean(&res, 1, "tube and sector");
    near(
        volume(&res),
        PI * (400.0 - 225.0) * 22.5,
        1e-9,
        "tube and sector",
    );
}

/// SolidCraft's `join_meeting_nothing_keeps_the_first_body` (`crates/engine/src/tests.rs`):
/// a 4 mm cube 30 clear of a 10 mm one joins as a second solid of the one body: 1064.
#[test]
fn join_meeting_nothing_keeps_the_first_body() {
    let res = run(
        &cuboid([0.0; 3], [10.0; 3]),
        &cuboid([40.0, 0.0, 0.0], [44.0, 4.0, 4.0]),
        BooleanOp::Union,
    );
    clean(&res, 2, "apart");
    near(volume(&res), 1064.0, 1e-10, "apart");
}

/// SolidCraft's `join_merges_into_the_body_it_meets` (`crates/engine/src/tests.rs`), the
/// kernel's half: a 4 mm cube standing on a 10 mm cube's top (a face contact, no shared
/// volume) joins to one solid of 1064.
#[test]
fn join_merges_into_the_body_it_meets() {
    let res = run(
        &cuboid([20.0, 0.0, 0.0], [30.0, 10.0, 10.0]),
        &cuboid([23.0, 3.0, 10.0], [27.0, 7.0, 14.0]),
        BooleanOp::Union,
    );
    clean(&res, 1, "stacked");
    near(volume(&res), 1064.0, 1e-10, "stacked");
}

/// SolidCraft's `cut_whose_end_touches_an_arc_side_leaves_no_sliver`
/// (`crates/engine/src/tests/robustness.rs`, #897): a 42.5 x 20 plate with a half-round end
/// (centre (0, 10), r 10), 27.5 thick, less a cylinder (r 5 along x about y 12.5, z 12.5,
/// 17.5 long) whose end at x -10 touches the round only at its apex line (y 10), and the same
/// cylinder 0.1 further out. Each is one solid, Full-clean, its volume the plate's less the
/// quadrature of the cylinder's section strips inside the plate; the touching cut has
/// pi 5^2 0.1 less volume and 2 pi 5 0.1 more area than the clear one (no sliver on the arc).
#[test]
fn cut_whose_end_touches_an_arc_side_leaves_no_sliver() {
    let mut outline = polygon(&[[0.0, 0.0], [42.5, 0.0], [42.5, 20.0], [0.0, 20.0]]);
    outline.pop();
    outline.push(Segment::arc(
        p(0.0, 10.0),
        p(0.0, 20.0),
        p(0.0, 0.0),
        Sense::Forward,
    ));
    let plate = prism(outline, vec![], &Frame::WORLD, 0.0, 27.5);
    let plate_v = 42.5 * 20.0 * 27.5 + PI * 50.0 * 27.5;
    let cut = |x0: f64| {
        let res = run(
            &plate,
            &rod([x0, 12.5, 12.5], [1.0, 0.0, 0.0], 5.0, 17.5),
            BooleanOp::Subtract,
        );
        clean(&res, 1, &format!("cut from x {x0}"));
        // In the plate at x < 0: y within 10 +- sqrt(100 - x^2); the section's strip there.
        let inside = |x: f64| {
            if x >= 0.0 {
                PI * 25.0
            } else {
                let h = (100.0 - x * x).max(0.0).sqrt();
                strip(5.0, 10.0 - h - 12.5, 10.0 + h - 12.5)
            }
        };
        let x1 = x0 + 17.5;
        // Kinks where the strip's ends pass the section's (h 2.5 and 7.5).
        let (k1, k2) = (-(93.75f64.sqrt()), -(43.75f64.sqrt()));
        let removed = quad(inside, &[x0, -10.0f64.max(x0), k1, k2, 0.0, x1], 50);
        near(
            volume(&res),
            plate_v - removed,
            1e-9,
            &format!("cut from x {x0}"),
        );
        res
    };
    let (touching, clear) = (cut(-10.0), cut(-10.1));
    near(
        volume(&clear) - volume(&touching),
        PI * 25.0 * 0.1,
        1e-7,
        "volume: clear - touching",
    );
    near(
        area(&touching) - area(&clear),
        2.0 * PI * 5.0 * 0.1,
        1e-7,
        "area: touching - clear",
    );
}

/// SolidCraft's `a_cut_ending_on_a_face_leaves_the_rib_beyond_it`
/// (`crates/engine/tests/unit/exact_tool_tests.rs`): a tee (a 200 x 10 slab at z 20 to 30
/// on a 4 mm rib at x 88 to 92), 200 long, less a 100 x 100 window cut from its top down to
/// the slab's underside: exactly 100 x 100 x 10 goes, the rib stays whole (one solid).
#[test]
fn a_cut_ending_on_a_face_leaves_the_rib_beyond_it() {
    let tee = [
        [0.0, 20.0],
        [88.0, 20.0],
        [88.0, 0.0],
        [92.0, 0.0],
        [92.0, 20.0],
        [200.0, 20.0],
        [200.0, 30.0],
        [0.0, 30.0],
    ];
    // The section on x, z, extruded along -y.
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let body = prism(polygon(&tee), vec![], &f, 0.0, 200.0);
    let before = (200.0 * 10.0 + 4.0 * 20.0) * 200.0;
    near(volume(&body), before, 1e-10, "tee");
    let res = run(
        &body,
        &cuboid([50.0, -150.0, 20.0], [150.0, -50.0, 30.0]),
        BooleanOp::Subtract,
    );
    clean(&res, 1, "windowed tee");
    near(volume(&res), before - 100_000.0, 1e-10, "windowed tee");
}

/// SolidCraft's `a_cut_leaves_what_stands_beside_it`
/// (`crates/engine/tests/unit/exact_tool_tests.rs`): a slot cut 0.2 from a plate's edge
/// leaves the 0.2 web (one solid); a block cut flush with a big plate's end face leaves one
/// solid. (The second body 0.8 away is not an operand.)
#[test]
fn a_cut_leaves_what_stands_beside_it() {
    let res = run(
        &cuboid([0.0; 3], [200.0, 100.0, 10.0]),
        &cuboid([0.2, 20.0, 0.0], [10.0, 80.0, 10.0]),
        BooleanOp::Subtract,
    );
    clean(&res, 1, "web");
    near(
        volume(&res),
        200.0 * 100.0 * 10.0 - 9.8 * 60.0 * 10.0,
        1e-10,
        "web",
    );
    let res = run(
        &cuboid([0.0; 3], [1000.0, 600.0, 200.0]),
        &cuboid([900.0, 100.0, 0.0], [1000.0, 500.0, 200.0]),
        BooleanOp::Subtract,
    );
    clean(&res, 1, "notch");
    near(
        volume(&res),
        1000.0 * 600.0 * 200.0 - 100.0 * 400.0 * 200.0,
        1e-10,
        "notch",
    );
}

/// SolidCraft's `a_join_adds_only_its_sketch` (`crates/engine/tests/unit/exact_tool_tests.rs`):
/// a block against a wall narrower than it adds only itself (one solid); a block 0.1 from
/// the wall stays apart (two solids, the gap kept); a pad flush with a block's side adds
/// only itself.
#[test]
fn a_join_adds_only_its_sketch() {
    let wall = cuboid([0.0, 10.0, 0.0], [2.0, 50.0, 30.0]);
    let res = run(
        &wall,
        &cuboid([2.0, 0.0, 0.0], [20.0, 60.0, 30.0]),
        BooleanOp::Union,
    );
    clean(&res, 1, "against");
    near(
        volume(&res),
        2.0 * 40.0 * 30.0 + 18.0 * 60.0 * 30.0,
        1e-10,
        "against",
    );
    let res = run(
        &wall,
        &cuboid([2.1, 10.0, 0.0], [20.0, 50.0, 30.0]),
        BooleanOp::Union,
    );
    clean(&res, 2, "apart");
    near(
        volume(&res),
        2.0 * 40.0 * 30.0 + 17.9 * 40.0 * 30.0,
        1e-10,
        "apart",
    );
    let res = run(
        &cuboid([0.0; 3], [300.0, 200.0, 100.0]),
        &cuboid([280.0, 50.0, 100.0], [300.0, 150.0, 120.0]),
        BooleanOp::Union,
    );
    clean(&res, 1, "pad");
    near(
        volume(&res),
        300.0 * 200.0 * 100.0 + 20.0 * 100.0 * 20.0,
        1e-10,
        "pad",
    );
}

/// SolidCraft's `repeated_and_nested_sheet_cuts_are_redundant`
/// (`crates/engine/src/cmd/sheet_tests.rs`), the kernel's half: a 100 x 60 x 2.5 plate cut
/// through by holes of r 3, then r 5, then r 5 again about one axis: the second takes the
/// first's wall away, the third meets only its own hole's wall. One solid of
/// (6000 - 25 pi) 2.5.
#[test]
fn repeated_and_nested_sheet_cuts_are_redundant() {
    let mut body = cuboid([0.0; 3], [100.0, 60.0, 2.5]);
    for r in [3.0, 5.0, 5.0] {
        body = run(
            &body,
            &rod([20.0, 30.0, -1.0], [0.0, 0.0, 1.0], r, 4.5),
            BooleanOp::Subtract,
        );
        clean(&body, 1, &format!("hole r {r}"));
    }
    near(volume(&body), (6000.0 - PI * 25.0) * 2.5, 1e-10, "holes");
}

/// The face of `b` whose every vertex has coordinate `axis` at `at`.
fn face_at(b: &Brep, axis: usize, at: f64) -> FaceId {
    b.faces()
        .find(|f| {
            f.loops().all(|l| {
                l.uses().all(|u| {
                    let q = u.start().point();
                    ([q.x, q.y, q.z][axis] - at).abs() < 1e-9
                })
            })
        })
        .unwrap()
        .id()
}

/// The volume of `b`'s regions `rs`: each shell's enclosure midpoint, at most 1e-4 wide.
fn regions_volume(b: &Brep, rs: &[RegionId]) -> f64 {
    let mut v = 0.0;
    for &r in rs {
        for s in b.region(r).unwrap().shells() {
            let e =
                scx_mass::enclose_shell(b, s.id(), 1e-4, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
            v += 0.5 * (e.lo + e.hi);
        }
    }
    v
}

/// SolidCraft's `partitions_and_face_splits_are_named_after_their_features`
/// (`crates/exchange/tests/edits.rs`), the kernel's half: a 20 x 20 x 10 block with an r 3
/// hole through it at (10, 10), split by the plane x 5, is two solids of 1000 and
/// 3000 - 90 pi (the hole whole in the second); its top split by the plane x 15 (clear of
/// the hole) is in two pieces, the body 8 faces and its volume unchanged. (The names are
/// the app's.)
#[test]
fn partitions_and_face_splits_are_named_after_their_features() {
    let holed = run(
        &cuboid([0.0; 3], [20.0, 20.0, 10.0]),
        &rod([10.0, 10.0, -1.0], [0.0, 0.0, 1.0], 3.0, 12.0),
        BooleanOp::Subtract,
    );
    let whole = 4000.0 - PI * 90.0;
    near(volume(&holed), whole, 1e-10, "holed");
    let x5 = Surface::Plane(Plane::new(frame(
        [5.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
    )));
    let doc = Document::default();
    let sides = split(&holed, &Tool::Surface(&x5), &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!((sides.front.len(), sides.back.len()), (1, 1));
    let b = &sides.done.body;
    near(regions_volume(b, &sides.back), 1000.0, 1e-6, "back");
    near(
        regions_volume(b, &sides.front),
        whole - 1000.0,
        1e-6,
        "front",
    );
    near(volume(b), whole, 1e-10, "split");
    let top = face_at(&holed, 2, 10.0);
    let x15 = Surface::Plane(Plane::new(frame(
        [15.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
    )));
    let done = split_faces(
        &holed,
        &[top],
        &[Tool::Surface(&x15)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    clean(&done.body, 1, "split top");
    assert_eq!(done.body.faces().count(), 8);
    near(volume(&done.body), whole, 1e-10, "split top");
}
