// Written for solidcorex. Apache-2.0.
//! SolidCraft's `boxes_joined_flush_to_a_shelled_box_stay_local` (`crates/kernel-solidcore/
//! src/issue_616_tests.rs`, #616, batch B22 of row PF3018) as an scx library test: small boxes
//! joined flush to the walls and floor of a shelled box with rounded corners, and of the same
//! box with a window through its floor, never lose volume and never change the part away from
//! the box. Each join is held to the volume of the target plus the part of the box outside it
//! (the same two bodies' subtraction), to the full check, and to the target's classification
//! of points away from the box.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::FRAC_PI_4;

use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_planar::Segment;

use crate::sc::{clean, cuboid, frame, p, prism, run, try_run, volume};

fn bx(c: [f64; 3], s: [f64; 3]) -> Brep {
    cuboid(c, [c[0] + s[0], c[1] + s[1], c[2] + s[2]])
}

/// The `w` x `d` rectangle from the origin, its corners rounded `r`.
fn rounded_rect(w: f64, d: f64, r: f64) -> Vec<Segment> {
    vec![
        Segment::line(p(r, 0.0), p(w - r, 0.0)),
        Segment::arc(p(w - r, r), p(w - r, 0.0), p(w, r), Sense::Forward),
        Segment::line(p(w, r), p(w, d - r)),
        Segment::arc(p(w - r, d - r), p(w, d - r), p(w - r, d), Sense::Forward),
        Segment::line(p(w - r, d), p(r, d)),
        Segment::arc(p(r, d - r), p(r, d), p(0.0, d - r), Sense::Forward),
        Segment::line(p(0.0, d - r), p(0.0, r)),
        Segment::arc(p(r, r), p(0.0, r), p(r, 0.0), Sense::Forward),
    ]
}

/// Where `q` lies against `b`: 0 outside, 1 on, 2 inside.
fn class(b: &Brep, q: [f64; 3]) -> u8 {
    match scx_bodyq::classify_point(
        b,
        Point3::new(q[0], q[1], q[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    {
        scx_bodyq::PointClass::On(_) => 1,
        scx_bodyq::PointClass::In(r) if r == b.outside().id() => 0,
        _ => 2,
    }
}

#[test]
fn boxes_joined_flush_to_a_shelled_box_stay_local() {
    let (w, d, h, t) = (60.0, 40.0, 20.0, 2.0);
    // The 60 x 40 x 20 box with its four upright corners rounded 3 (SolidCraft fillets them).
    let outer = prism(
        rounded_rect(w, d, 3.0),
        vec![],
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        0.0,
        h,
    );
    let outer_volume = (w * d - 4.0 * 9.0 * (1.0 - FRAC_PI_4)) * h;
    assert!((volume(&outer) - outer_volume).abs() < 1e-6);
    let shelled = run(
        &outer,
        &bx([t, t, t], [w - 2.0 * t, d - 2.0 * t, h]),
        BooleanOp::Subtract,
    );
    // The window leaves a 1.5 ledge inside the walls.
    let (ledge, gap) = (t + 1.5, 6.0);
    let framed = run(
        &shelled,
        &bx(
            [ledge, gap, -1.0],
            [w - 2.0 * ledge, d - 2.0 * gap, t + 2.0],
        ),
        BooleanOp::Subtract,
    );
    let mut seed = 0x616_u64;
    let mut next = |lo: f64, hi: f64| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        lo + (hi - lo) * ((seed >> 11) as f64 / (1u64 << 53) as f64)
    };
    // Sizes and places on a 0.1 grid, like typed values.
    let q = |x: f64| (x * 10.0).round() / 10.0;
    let (mut joined, mut refused) = (0, Vec::new());
    for (name, target) in [("shelled", &shelled), ("framed", &framed)] {
        let base = volume(target);
        for case in 0..20 {
            let s = [q(next(1.0, 6.0)), q(next(1.0, 6.0)), q(next(1.0, 12.0))];
            let (x, y) = (q(next(t + 1.0, w - t - 8.0)), q(next(gap, d - gap - 8.0)));
            let c = match (name, case % 4) {
                // On the floor.
                ("shelled", 0) => [x, y, t],
                // On the floor against the -x wall.
                ("shelled", 1) => [t, y, t],
                // Into the +y wall, flush with its top, overlapping it.
                ("shelled", 2) => [x, d - t - s[1] / 2.0, h - s[2]],
                // On the floor in the corner of the -x and -y walls, sunk into both.
                ("shelled", _) => [t - 0.5, t - 0.5, t],
                // On the ledge over the wall, flush with the window's -x or +x side.
                (_, 0) => [ledge - 1.6, y, t],
                (_, 1) => [w - ledge, y, t],
                // On the ledge against the -x wall, short of the window.
                (_, 2) => [t, y, t],
                // On the ledge and sunk 0.8 into the +x wall.
                _ => [w - t - 0.8, y, t],
            };
            let s = if name == "framed" && case % 4 != 2 {
                [1.6, s[1], s[2]]
            } else {
                s
            };
            let tool = bx(c, s);
            let what = format!("{name} case {case}: corner {c:?} size {s:?}");
            match try_run(target, &tool, BooleanOp::Union) {
                Ok(r) => {
                    clean(&r, 1, &what);
                    let got = volume(&r);
                    assert!(
                        got >= base - 1e-6,
                        "{what}: the join lost volume ({got} < {base})"
                    );
                    let added = volume(&run(&tool, target, BooleanOp::Subtract));
                    assert!(
                        (got - base - added).abs() < 1e-6,
                        "{what}: {got} != {base} + {added}"
                    );
                    // Away from the box (more than 0.01 past it) the part classifies as before.
                    for i in 0..=4 {
                        for j in 0..=4 {
                            for k in 0..=4 {
                                let at = [
                                    -1.0 + (w + 2.0) * f64::from(i) / 4.0,
                                    -1.0 + (d + 2.0) * f64::from(j) / 4.0,
                                    -1.0 + (h + 2.0) * f64::from(k) / 4.0,
                                ];
                                let near = (0..3)
                                    .all(|a| at[a] > c[a] - 0.01 && at[a] < c[a] + s[a] + 0.01);
                                if !near {
                                    assert_eq!(class(&r, at), class(target, at), "{what}: {at:?}");
                                }
                            }
                        }
                    }
                    joined += 1;
                }
                Err(e) => refused.push(format!("{what}: {e:?}")),
            }
        }
    }
    assert!(refused.is_empty(), "{refused:#?}");
    assert_eq!(joined, 40, "every one of these joins works");
}
