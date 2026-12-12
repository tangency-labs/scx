// Written for solidcorex. Apache-2.0.
//! SolidCraft's tests of variable-radius and chord rounds (row `PF3018`, batch B4; SolidCraft
//! `crates/kernel-solidcore/src/blend_variable.rs` at 3ca17ff6e4), restated on scx's laws: its
//! `RadiusSpline` is a rolling-ball [`EdgeLaw`](scx_blend::EdgeLaw) B-spline of the radius
//! ([`law_ask`], [`through`]), its `fillet_chord` a [`Size::ChordWidth`]. The truth is
//! SolidCraft's quadrature of the balls' union ([`removed_by_balls`]) on the 10 x 20 x 30 box's
//! edge x = 10, z = 30.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use crate::sc::b4::base::{block, edge_at, full_clean, mm, p3, round_ask, vol};
use crate::sc::b4::{
    blended, de_boor, inside, law_ask, open, outside, removed_by_balls, reversed, through,
};
use scx_blend::{BlendAsk, Size};
use scx_brep::Brep;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-9)
}

fn bx() -> Brep {
    block([0.0; 3], [10.0, 20.0, 30.0])
}

const AT: Point3 = Point3::new(10.0, 10.0, 30.0);
const START: Point3 = Point3::new(10.0, 0.0, 30.0);
const END: Point3 = Point3::new(10.0, 20.0, 30.0);

/// The box with the law (degree, knots, radii) on its edge from `start`.
fn law_round(start: Point3, degree: usize, knots: &[f64], radii: &[f64]) -> Option<Brep> {
    let b = bx();
    let ask = law_ask(&b, AT, start, degree, knots, radii).ok()?;
    blended(&b, &[ask]).ok().map(|m| m.done.body)
}

/// SolidCraft's `fillet_variable(r0, r1)`: the straight law.
fn linear(start: Point3, r0: f64, r1: f64) -> Brep {
    law_round(start, 1, &[0.0, 0.0, 1.0, 1.0], &[r0, r1]).unwrap()
}

/// The 10 x 20 x 30 box's section about its edge x = 10, z = 30: 10 along the top, 30 down
/// the side.
fn slab(_x: f64, t: f64) -> f64 {
    (10.0 / scx_num::fmath::cos(t).max(1e-300)).min(30.0 / scx_num::fmath::sin(t).max(1e-300))
}

/// SolidCraft `blend_variable.rs::variable_radius_on_a_box_edge`: 2 → 5 removes the balls'
/// union to 1e-4 of itself, the same from the other end; equal radii are the constant round;
/// 2 → 50, past both faces' far edges, removes the balls' union inside the box's section.
#[test]
fn variable_radius_on_a_box_edge() {
    let f = linear(START, 2.0, 5.0);
    full_clean(&f, "2 to 5");
    let removed = removed_by_balls(20.0, &|u| 2.0 + 3.0 * u, &open, &[]);
    let v = vol(&f);
    assert!(
        rel(6000.0 - v, removed) < 1e-4,
        "{} removed vs {removed}",
        6000.0 - v
    );
    let h = linear(END, 5.0, 2.0);
    assert!(rel(vol(&h), v) < 1e-9, "{} vs {v}", vol(&h));
    let g = linear(START, 3.0, 3.0);
    let b = bx();
    let k = blended(&b, &[round_ask(vec![edge_at(&b, AT)], 3.0)])
        .unwrap()
        .done
        .body;
    assert!(rel(vol(&g), vol(&k)) < 1e-6, "{} vs {}", vol(&g), vol(&k));
    let w = linear(START, 2.0, 50.0);
    full_clean(&w, "2 to 50");
    let removed_w = removed_by_balls(
        20.0,
        &|u| 2.0 + 48.0 * u,
        &slab,
        &[20.0 * 8.0 / 48.0, 20.0 * 28.0 / 48.0],
    );
    let vw = vol(&w);
    assert!(
        rel(6000.0 - vw, removed_w) < 1e-4,
        "{} removed vs {removed_w}",
        6000.0 - vw
    );
}

/// SolidCraft `blend_variable.rs::variable_radius_with_a_corner_through_a_middle_point`:
/// straight pieces 2 → 4 → 2, a corner in the law where the two sides' rounds cross; the
/// balls' union takes 39.541034, and the envelope meets the diagonal (10 - d, y, 30 - d) at
/// d = 0.871530 at y = 5 and 15, 1.162041 at y = 10.
#[test]
fn variable_radius_with_a_corner_through_a_middle_point() {
    let removed = removed_by_balls(20.0, &|u| 4.0 - 4.0 * (u - 0.5).abs(), &open, &[10.0]);
    assert!((removed - 39.541_034).abs() < 1e-5, "{removed}");
    let (degree, knots, radii) = through(&[(0.0, 2.0), (0.5, 4.0), (1.0, 2.0)], false);
    let f = law_round(START, degree, &knots, &radii).expect("the corner law builds");
    full_clean(&f, "corner law");
    let v = vol(&f);
    assert!(
        rel(6000.0 - v, removed) < 1e-4,
        "{} removed vs {removed}",
        6000.0 - v
    );
    for (y, d) in [(5.0, 0.871_530), (10.0, 1.162_041), (15.0, 0.871_530)] {
        assert!(
            outside(&f, p3(10.0 - (d - 0.003), y, 30.0 - (d - 0.003))),
            "y {y}"
        );
        assert!(
            inside(&f, p3(10.0 - (d + 0.003), y, 30.0 - (d + 0.003))),
            "y {y}"
        );
    }
}

/// SolidCraft `blend_variable.rs::variable_radius_through_a_middle_point`: smooth through 2, 4,
/// 2 (Catmull-Rom cubic pieces) removes the balls' union, the same from the other end; a
/// middle radius too big for the faces, a position or radius that is not one, are refused.
/// (The pin's points missing an end are its adapter's: an scx law's knots span the edge.)
#[test]
fn variable_radius_through_a_middle_point() {
    let pts = [(0.0, 2.0), (0.5, 4.0), (1.0, 2.0)];
    let (degree, knots, radii) = through(&pts, true);
    assert!((de_boor(degree, &knots, &radii, 0.5) - 4.0).abs() < 1e-12);
    assert!((de_boor(degree, &knots, &radii, 0.0) - 2.0).abs() < 1e-12);
    let s = law_round(START, degree, &knots, &radii).unwrap();
    full_clean(&s, "smooth law");
    let removed = removed_by_balls(20.0, &|u| de_boor(degree, &knots, &radii, u), &open, &[]);
    let v = vol(&s);
    assert!(
        rel(6000.0 - v, removed) < 1e-4,
        "{} removed vs {removed}",
        6000.0 - v
    );
    let (bk, br) = reversed(&knots, &radii);
    let r = law_round(END, degree, &bk, &br).unwrap();
    assert!(rel(vol(&r), v) < 1e-9, "{} vs {v}", vol(&r));
    for bad in [
        through(&[(0.0, 2.0), (0.5, 40.0), (1.0, 2.0)], false),
        through(&[(0.0, 2.0), (f64::NAN, 4.0), (1.0, 2.0)], false),
        through(&[(0.0, 2.0), (1.0, -1.0)], false),
    ] {
        assert!(law_round(START, bad.0, &bad.1, &bad.2).is_none(), "{bad:?}");
    }
}

/// SolidCraft `blend_variable.rs::variable_radius_from_a_spline`: a cubic law 2, 2, 6, 3, 0
/// (knots 0⁴, 0.5, 1⁴) removes the balls' union, the same from the other end; refused
/// unclamped; a middle radius 40, whose balls' envelope folds over
/// itself at the peak, is refused naming the radius where it folds (the pin: too large;
/// scx's `law.rs` has the same refusal).
#[test]
fn variable_radius_from_a_spline() {
    let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let radii = [2.0, 2.0, 6.0, 3.0, 0.0];
    let f = law_round(START, 3, &knots, &radii).unwrap();
    full_clean(&f, "spline law");
    let removed = removed_by_balls(20.0, &|u| de_boor(3, &knots, &radii, u), &open, &[]);
    let v = vol(&f);
    assert!(
        rel(6000.0 - v, removed) < 1e-4,
        "{} removed vs {removed}",
        6000.0 - v
    );
    let (bk, br) = reversed(&knots, &radii);
    let r = law_round(END, 3, &bk, &br).unwrap();
    assert!(rel(vol(&r), v) < 1e-9, "{} vs {v}", vol(&r));
    let unclamped = [0.0, 0.0, 0.0, 0.1, 0.5, 1.0, 1.0, 1.0, 1.0];
    assert!(law_round(START, 3, &unclamped, &radii).is_none());
    // The pin's adapter refuses a zero control radius; the law 2, 0, 0, 3, 2 is positive
    // inside the edge, and scx builds it, clean.
    if let Some(dips) = law_round(START, 3, &knots, &[2.0, 0.0, 0.0, 3.0, 2.0]) {
        full_clean(&dips, "zero control radii");
    }
    let b = bx();
    let ask = law_ask(&b, AT, START, 3, &knots, &[2.0, 2.0, 40.0, 3.0, 2.0]).unwrap();
    let e = blended(&b, &[ask]).unwrap_err();
    let scx_blend::InsertError::Plan(scx_blend::PlanError::Trace {
        cause:
            scx_blend::TraceError::Blend {
                cause: scx_surface::blend::BlendError::BallsFold { radius },
            },
        ..
    }) = e
    else {
        panic!("{e:?}")
    };
    // the pin's (wr685) radius where the fold starts
    assert!((radius - 19.635_63).abs() < 1e-4, "{radius}");
}

/// SolidCraft `blend_variable.rs::chord_length_on_a_right_angle`: on a right angle chord 4 is
/// radius 4/√2.
#[test]
fn chord_length_on_a_right_angle() {
    let b = bx();
    let e = edge_at(&b, AT);
    let chord = BlendAsk {
        edges: vec![e],
        size: Size::ChordWidth(mm(4.0)),
        section: Section::Circle,
    };
    let f = blended(&b, &[chord]).unwrap().done.body;
    let k = blended(&b, &[round_ask(vec![e], 4.0 / 2f64.sqrt())])
        .unwrap()
        .done
        .body;
    assert!(rel(vol(&f), vol(&k)) < 1e-9, "{} vs {}", vol(&f), vol(&k));
}
