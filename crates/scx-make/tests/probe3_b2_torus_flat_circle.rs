// Written for solidcorex. Apache-2.0.
//! A torus's flat top or bottom circle touching a box edge or a perpendicular cylinder's extreme
//! generator (pin PR #30994).
//!
//! Pin test: `solidcore-ops/tests/boolean.rs::torus_flat_circle_tangency_with_box_edge_and_cylinder_generator`.
//! Case 1: the box `[0, 30] x [0, 20] x [15, 25]` and the torus about z through (10, 15, 22.5),
//! R 10, r 2.5: its top circle (z = 25) touches the box edge `x = 0, z = 25` at (0, 15, 25).
//! Case 2: the torus about z through (30, 12.5, 15), R 12.5, r 2.5 and the cylinder along x from
//! (17.5, 0, 20), r 7.5, h 22.5, its seam at 0.6131 rad: the torus's bottom circle (z = 12.5)
//! touches the cylinder's lowest generator at (30, 0, 12.5). The pin builds every operation,
//! union, either less the other and intersection, in both operand orders, with the operands
//! as made and read back from a record: each result Full-clean (a box less the torus need not
//! be a manifold solid in case 1), the others manifold, with the volume of the independently
//! integrated horizontal slices to `1e-4 * max(want, 1)`: the intersection of the torus with
//! the box is `simpson` over the tube's angle of the disk-with-rectangle areas, the torus's
//! volume `2 pi^2 R r^2`.
#![allow(
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope};
use scx_make::{block, cylinder, torus};

use crate::probe3_b2_support::{frame, full_clean, mm, roundtrip, run, simpson, volume};

/// The exact area of the disk of radius `r` about the origin and the rectangle `[x0, x1] x
/// [y0, y1]` (the pin test's own oracle).
fn disk_rect_area(r: f64, x0: f64, x1: f64, y0: f64, y1: f64) -> f64 {
    if !(r > 0.0 && x0 < x1 && y0 < y1) {
        return 0.0;
    }
    let y_lo = y0.max(-r);
    let y_hi = y1.min(r);
    if y_lo >= y_hi {
        return 0.0;
    }
    let mut ys = vec![y_lo, y_hi];
    for c in [x0, x1] {
        if c.abs() < r {
            let y = (r * r - c * c).sqrt();
            for cand in [-y, y] {
                if cand > y_lo && cand < y_hi {
                    ys.push(cand);
                }
            }
        }
    }
    ys.sort_by(f64::total_cmp);
    let r2 = r * r;
    let anti = |y: f64| {
        let clamped = (y / r).clamp(-1.0, 1.0);
        0.5 * (y * (r2 - y * y).max(0.0).sqrt() + r2 * clamped.asin())
    };
    let mut area = 0.0;
    for w in ys.windows(2) {
        let (a, b) = (w[0], w[1]);
        if b - a <= 1e-15 {
            continue;
        }
        let m = 0.5 * (a + b);
        let wm = (r2 - m * m).max(0.0).sqrt();
        if x1.min(wm) <= x0.max(-wm) {
            continue;
        }
        let int_hi = if x1 < wm {
            x1 * (b - a)
        } else {
            anti(b) - anti(a)
        };
        let int_lo = if x0 > -wm {
            x0 * (b - a)
        } else {
            -(anti(b) - anti(a))
        };
        area += int_hi - int_lo;
    }
    area
}

fn torus_vol(major: f64, minor: f64) -> f64 {
    2.0 * PI * PI * major * minor * minor
}

/// About the contact the ring's wall and the rod's change sides over four sectors, so either
/// body less the other keeps two that share only the point. The Full check names that vertex
/// (the recorded difference of PF3050) and nothing else.
fn pinched_once(b: &Brep, tag: &str) {
    let doc = Document::default();
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        matches!(r.list[..], [Finding::VertexNotManifold { pieces: 2, .. }]),
        "{tag}: {r:?}"
    );
    assert!(r.undecided.is_empty(), "{tag}: {r:?}");
}

fn made(b: Brep, use_rt: bool) -> Brep {
    if use_rt { roundtrip(&b) } else { b }
}

#[test]
fn probe3_torus_top_circle_touching_a_box_edge_builds_every_operation() {
    let doc = Document::default();
    let v_box = 30.0 * 20.0 * 10.0;
    let v_t = torus_vol(10.0, 2.5);
    // Horizontal slice at z = 22.5 + 2.5 sin(theta), dz = 2.5 cos(theta) dtheta.
    let v_inter = simpson(
        |theta| {
            let c = theta.cos();
            let w = 2.5 * c;
            let area = disk_rect_area(10.0 + w, -10.0, 20.0, -15.0, 5.0)
                - disk_rect_area(10.0 - w, -10.0, 20.0, -15.0, 5.0);
            area * 2.5 * c
        },
        -0.5 * PI,
        0.5 * PI,
        2000,
    );
    let mk_box = |rt| {
        made(
            block(
                &frame([0.0, 0.0, 15.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                [mm(30.0), mm(20.0), mm(10.0)],
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body,
            rt,
        )
    };
    let mk_torus = |rt| {
        made(
            torus(
                &frame([10.0, 15.0, 22.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                mm(10.0),
                mm(2.5),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body,
            rt,
        )
    };
    for (tag, rt) in [("case1 native", false), ("case1 round-trip", true)] {
        for (name, op, swap, want, manifold) in [
            (
                "box U torus",
                BooleanOp::Union,
                false,
                v_box + v_t - v_inter,
                true,
            ),
            (
                "box - torus",
                BooleanOp::Subtract,
                false,
                v_box - v_inter,
                false,
            ),
            ("box * torus", BooleanOp::Intersect, false, v_inter, true),
            (
                "torus U box",
                BooleanOp::Union,
                true,
                v_box + v_t - v_inter,
                true,
            ),
            (
                "torus - box",
                BooleanOp::Subtract,
                true,
                v_t - v_inter,
                true,
            ),
            ("torus * box", BooleanOp::Intersect, true, v_inter, true),
        ] {
            let tag = format!("{tag} {name}");
            let (a, b) = if swap {
                (mk_torus(rt), mk_box(rt))
            } else {
                (mk_box(rt), mk_torus(rt))
            };
            let res = run(&a, &b, op, &tag);
            full_clean(&res, &tag);
            if manifold {
                assert!(res.lumps().count() >= 1, "{tag}: not a solid");
            }
            let vol = volume(&res);
            assert!(
                (vol - want).abs() <= 1e-4 * want.max(1.0),
                "{tag}: vol={vol:.6} != oracle={want:.6}"
            );
        }
    }
}

#[test]
fn probe3_torus_bottom_circle_touching_a_cylinders_lowest_generator_builds_every_operation() {
    let doc = Document::default();
    let v_t = torus_vol(12.5, 2.5);
    let v_cyl = PI * 7.5 * 7.5 * 22.5;
    let v_inter = simpson(
        |theta| {
            let (s, c) = (theta.sin(), theta.cos());
            let z = 15.0 + 2.5 * s;
            let hy = (7.5 * 7.5 - (z - 20.0) * (z - 20.0)).max(0.0).sqrt();
            let w = 2.5 * c;
            let area = disk_rect_area(12.5 + w, -12.5, 10.0, -12.5 - hy, -12.5 + hy)
                - disk_rect_area(12.5 - w, -12.5, 10.0, -12.5 - hy, -12.5 + hy);
            area * 2.5 * c
        },
        -0.5 * PI,
        0.5 * PI,
        2000,
    );
    let mk_torus = |rt| {
        made(
            torus(
                &frame([30.0, 12.5, 15.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                mm(12.5),
                mm(2.5),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body,
            rt,
        )
    };
    // The pin's circle about (17.5, 0, 20) along x, seam at 0.6131 rad from +y.
    let seam = 0.6131_f64;
    let mk_cyl = |rt| {
        made(
            cylinder(
                &frame(
                    [17.5, 0.0, 20.0],
                    [1.0, 0.0, 0.0],
                    [0.0, seam.cos(), seam.sin()],
                ),
                mm(7.5),
                mm(22.5),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body,
            rt,
        )
    };
    for (tag, rt) in [("case2 native", false), ("case2 round-trip", true)] {
        for (name, op, swap, want) in [
            (
                "torus U cyl",
                BooleanOp::Union,
                false,
                v_t + v_cyl - v_inter,
            ),
            ("torus - cyl", BooleanOp::Subtract, false, v_t - v_inter),
            ("torus * cyl", BooleanOp::Intersect, false, v_inter),
            ("cyl U torus", BooleanOp::Union, true, v_t + v_cyl - v_inter),
            ("cyl - torus", BooleanOp::Subtract, true, v_cyl - v_inter),
            ("cyl * torus", BooleanOp::Intersect, true, v_inter),
        ] {
            let tag = format!("{tag} {name}");
            let (a, b) = if swap {
                (mk_cyl(rt), mk_torus(rt))
            } else {
                (mk_torus(rt), mk_cyl(rt))
            };
            let res = run(&a, &b, op, &tag);
            if op == BooleanOp::Subtract {
                pinched_once(&res, &tag);
            } else {
                full_clean(&res, &tag);
            }
            assert!(res.lumps().count() >= 1, "{tag}: not a solid");
            let vol = volume(&res);
            assert!(
                (vol - want).abs() <= 1e-4 * want.max(1.0),
                "{tag}: vol={vol:.6} != oracle={want:.6}"
            );
        }
    }
}
