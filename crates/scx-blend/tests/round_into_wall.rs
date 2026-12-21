// Written for solidcorex. Apache-2.0.
//! A round of a disc's bottom rim where a boss stands on the bottom face near the rim (the
//! pin's `round_into_wall` tests in solidcore-ops tests/blend.rs, tangency-labs/solidcore#3466,
//! T-6921, row `PF5313`). Where the face between the rim and the boss's foot is narrower than
//! the round, the round's contact line on it would lie inside the boss's foot: refused as
//! running into the material, and where the foot touches the rim, as a face that narrows to a
//! point. The round is built on the disc as if the boss were not there and cut off by the
//! boss's wall carried on up into the disc: the boss stays whole.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};

use scx_brep::Brep;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::Segment;

use crate::sc::{chamfer, cylinder, edge_at, extrude_xy, rel, round, sound, union, vol};

/// The disc's radius (5 thick, z 0 to 5) and the boss's (3 tall, under the disc).
const DISC: f64 = 10.0;
const BOSS: f64 = 5.0;

/// A disc of radius [`DISC`] from z = 0 to 5 with a boss of radius [`BOSS`] from z = -3 to 0
/// under it, the boss's axis `off` along x from the disc's. At `off` = 5 the boss's foot
/// touches the rim at (10, 0, 0).
fn boss_under_disc(off: f64) -> Brep {
    let disc = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], DISC, 5.0);
    let boss = cylinder([off, 0.0, -3.0], [0.0, 0.0, 1.0], BOSS, 3.0);
    union(&disc, &boss)
}

/// The volume a blend of the disc's bottom rim takes off, less what lies within the boss's
/// cylinder carried on up. About the disc's axis the blend's section is `height` tall above
/// the bottom at the distance `rho` from it; its points lie outside the boss's cylinder over
/// the angles `phi` (from the side facing the boss) with
/// `rho^2 - 2 off rho cos(phi) + off^2 > BOSS^2`, exactly. `section(t)` gives, for `t` in
/// [0, 1], `(rho, d rho / d t, height)`; the integral in `t` is the midpoint rule on 400000
/// points (the angle has a square-root kink where the cut begins).
fn taken(off: f64, section: impl Fn(f64) -> (f64, f64, f64)) -> f64 {
    let angle = |rho: f64| {
        let c = (rho * rho + off * off - BOSS * BOSS) / (2.0 * off * rho);
        if c >= 1.0 {
            TAU
        } else if c <= -1.0 {
            0.0
        } else {
            TAU - 2.0 * fmath::acos(c)
        }
    };
    let n = 400_000_u32;
    let mut sum = 0.0;
    for i in 0..n {
        let (rho, drho, height) = section((f64::from(i) + 0.5) / f64::from(n));
        sum += rho * angle(rho) * height * drho.abs();
    }
    sum / f64::from(n)
}

/// A round's section at the rim: the square of side `r` in the corner less the ball's
/// quarter disc, through the ball's angle `theta = t pi / 2`: at
/// `rho = DISC - r (1 - sin theta)` it is `r (1 - cos theta)` tall.
fn round_section(r: f64) -> impl Fn(f64) -> (f64, f64, f64) {
    move |t: f64| {
        let theta = t * FRAC_PI_2;
        (
            DISC - r * (1.0 - fmath::sin(theta)),
            r * fmath::cos(theta) * FRAC_PI_2,
            r * (1.0 - fmath::cos(theta)),
        )
    }
}

/// An equal chamfer's section at the rim: the right triangle of legs `d` in the corner.
fn chamfer_section(d: f64) -> impl Fn(f64) -> (f64, f64, f64) {
    move |t: f64| (DISC - d * t, d, d * (1.0 - t))
}

/// The blend of the disc's bottom rim on [`boss_under_disc`] at `off` (a round, else an equal
/// chamfer, of `size`): built, one sound solid, and what it takes off within 1e-7 relative of
/// `expect`.
fn rim_blend_takes(off: f64, rounded: bool, size: f64, expect: f64) {
    let at = format!("off {off} round {rounded} {size}");
    let b = boss_under_disc(off);
    let before = vol(&b);
    let rim = edge_at(&b, [-DISC, 0.0, 0.0]);
    let made = if rounded {
        round(&b, &[rim], size)
    } else {
        chamfer(&b, &[rim], size)
    }
    .unwrap_or_else(|e| panic!("{at}: {e:?}"));
    sound(&at, &made);
    let got = before - vol(&made);
    assert!(
        rel(got, expect) < 1e-7,
        "{at}: took {got}, the round cut by the boss's wall {expect}"
    );
}

/// The round's curve on the boss's wall leaves the touch along the round's crossing with the
/// wall, a regular end (row PF5329; `scx-ssi` `cyl_torus`
/// `a_tube_touching_a_cylinder_on_its_seam_leaves_the_node_along_both_branches`).
#[test]
fn a_rim_round_into_a_boss_touching_the_rim_dies_out_at_the_touch() {
    for r in [1.0, 0.2] {
        rim_blend_takes(BOSS, true, r, taken(BOSS, round_section(r)));
    }
}

#[test]
fn a_rim_round_into_a_boss_short_of_the_rim_stops_on_its_wall() {
    rim_blend_takes(4.9, true, 1.0, taken(4.9, round_section(1.0)));
}

#[test]
fn a_rim_chamfer_into_a_boss_touching_the_rim_dies_out_at_the_touch() {
    rim_blend_takes(BOSS, false, 1.0, taken(BOSS, chamfer_section(1.0)));
}

/// Where the bottom face is wider than the round everywhere, the round is the whole ring's,
/// as before (the oracle there is Pappus's: the section `(1 - pi/4) r^2` about its centroid
/// `r (5/6 - pi/4) / (1 - pi/4)` in from the rim).
#[test]
fn a_rim_round_clear_of_the_boss_is_the_whole_ring() {
    let r = 1.0;
    let area = (1.0 - FRAC_PI_4) * r * r;
    let centroid = DISC - r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
    let ring = TAU * centroid * area;
    assert!(rel(taken(4.0, round_section(r)), ring) < 1e-9);
    rim_blend_takes(4.0, true, r, ring);
}

/// A disc as [`boss_under_disc`]'s with, under it, the elliptic boss of semi-axes 6 (x) and 4
/// (y) about (4, 0), 3 tall: its wall the extrusion of the ellipse's two halves (NURBS
/// surfaces of extrusion). The ellipse's end at (10, 0) touches the rim from inside: its
/// curvature there, 6 / 4^2, is more than the rim's 1 / 10, and
/// `x^2 + y^2 = 32 + 48 cos t + 20 cos^2 t <= 100` all round.
fn elliptic_boss_under_disc() -> Brep {
    let disc = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], DISC, 5.0);
    let half = |start: [f64; 2], end: [f64; 2]| Segment::Ellipse {
        centre: Point2::new(4.0, 0.0),
        major: Vec2::new(6.0, 0.0),
        ratio: 4.0 / 6.0,
        start: Point2::new(start[0], start[1]),
        end: Point2::new(end[0], end[1]),
        sense: Sense::Forward,
    };
    let boss = extrude_xy(
        vec![
            half([10.0, 0.0], [-2.0, 0.0]),
            half([-2.0, 0.0], [10.0, 0.0]),
        ],
        vec![],
        -3.0,
        0.0,
    );
    union(&disc, &boss)
}

/// [`taken`] outside the elliptic boss's wall carried on: at radius `rho` the circle meets the
/// ellipse `(x - 4)^2 / 36 + y^2 / 16 = 1` where `5 rho^2 c^2 + 32 rho c - (9 rho^2 - 80) = 0`,
/// `c = cos(phi)`; inside it for `c` past the larger root.
fn taken_by_ellipse(section: impl Fn(f64) -> (f64, f64, f64)) -> f64 {
    let angle = |rho: f64| {
        let disc = 1024.0 * rho * rho + 20.0 * rho * rho * (9.0 * rho * rho - 80.0);
        if disc < 0.0 {
            return TAU;
        }
        let c = (-32.0 * rho + disc.sqrt()) / (10.0 * rho * rho);
        if c >= 1.0 {
            TAU
        } else if c <= -1.0 {
            0.0
        } else {
            TAU - 2.0 * fmath::acos(c)
        }
    };
    let n = 400_000_u32;
    let mut sum = 0.0;
    for i in 0..n {
        let (rho, drho, height) = section((f64::from(i) + 0.5) / f64::from(n));
        sum += rho * angle(rho) * height * drho.abs();
    }
    sum / f64::from(n)
}

/// The round of the disc with the elliptic boss: what it takes off, against
/// [`taken_by_ellipse`].
fn elliptic_round() -> Brep {
    let b = elliptic_boss_under_disc();
    let before = vol(&b);
    let rim = edge_at(&b, [-DISC, 0.0, 0.0]);
    let made = round(&b, &[rim], 1.0).unwrap_or_else(|e| panic!("{e:?}"));
    let got = before - vol(&made);
    let expect = taken_by_ellipse(round_section(1.0));
    assert!(rel(got, expect) < 1e-7, "took {got}, expected {expect}");
    made
}

/// T-6921's shape: the boss's wall a spline (an extruded ellipse) touching the rim. The round
/// is cut off by the boss's wall carried on into the disc and keeps its size: what it takes is
/// the section's integral outside the wall (row `PF5330`: the rim circle touches the wall's
/// quarter at its end, and the touch was placed five zones inside the quarter, so the join of
/// the column's material found no loops on the round's face; `scx-surface`
/// `touch_at_side.rs`).
#[test]
fn a_rim_round_into_an_elliptic_boss_touching_the_rim_takes_the_round_outside_its_wall() {
    // the nine faces the pin's body has
    assert_eq!(elliptic_round().faces().count(), 9);
}

/// [`a_rim_round_into_an_elliptic_boss_touching_the_rim_takes_the_round_outside_its_wall`]'s
/// body under the full check, as the pin's test asks. The round's face passes the touch twice
/// (between the wall's two halves), and the wall's quarter is tangent to it there: the corner's
/// ball is proved on the pass the two share an edge on, the other pass's sector clear of the
/// quarter's (row `PF5356`, `scx-check` `corner` module doc, "A face passing twice").
#[test]
fn a_rim_round_into_an_elliptic_boss_touching_the_rim_dies_out_at_the_touch() {
    sound("elliptic", &elliptic_round());
}

/// Geometry promotion (row `PF6194`): the elliptic boss's wall is a NURBS net that the round
/// reads as an extrusion along the disc's normal (the pin's `net_is_extrusion`) to stop on it
/// as a column. With promotion disabled the net is not read so, and the round does not take
/// the column route: it refuses typed (`FaceClosesToPoint`) where the column built
/// [`taken_by_ellipse`]'s shape.
#[test]
fn without_promotion_the_elliptic_wall_is_not_a_column() {
    let b = elliptic_boss_under_disc();
    let before = vol(&b);
    let rim = edge_at(&b, [-DISC, 0.0, 0.0]);
    let ask = scx_blend::BlendAsk {
        edges: vec![rim],
        size: scx_blend::Size::Radius(scx_num::units::Length::from_mm(1.0)),
        section: scx_surface::blend::Section::Circle,
    };
    let doc = scx_brep::Document::default();
    let settings = scx_brep::op::Settings::new().with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
    let mut cx =
        scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    let got = scx_blend::blend(&b, &[ask], &mut cx).map(|d| d.done.body);
    // the wall not read as a column, the round meets the boss's wall as any face and refuses
    // where its face closes to a point at the touch (no general route there: a finding)
    assert!(
        matches!(got, Err(scx_blend::InsertError::FaceClosesToPoint { .. })),
        "{:?}",
        got.map(|m| before - vol(&m))
    );
}
