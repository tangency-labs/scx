// Written for solidcorex. Apache-2.0.
//! Springs of a section that reaches far from its path (#4804): helix radius 10, 4 turns, the
//! section a bar 1 wide and 6 tall in the plane through the axis, its inner lower corner on the
//! path. Its farthest point is 6.08 from the path, so the turns were told apart only from a pitch
//! of about 12.3 on, though the bars clear each other from 6.08 on.
//!
//! The volumes are by hand: a flat region of area `A` and centroid `w` from the path, carried
//! along it without turning about it, sweeps `A` times the way its centroid goes square to it,
//! `A (L n . t + kappa n . (integral of B) x w)`, and seen from the carried section the helix's
//! binormal `B` turns about the tangent at the helix's torsion ([`volume`]).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

#[path = "../../scx-make/tests/issue_kit/mod.rs"]
mod issue_kit;

use core::f64::consts::TAU;

use issue_kit::{BOTH, Kit, Wrong, circle, frame, polygon, short};
use scx_brep::Brep;
use scx_make::{MakeError, PathFrame, Refusal, Shape};
use scx_num::budget::Budget;
use scx_num::fmath::{cos, hypot, sin, sin_cos, tan};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PathSeg, PathSweepCause, PointPath, SpaceBezier, sweep_point_path};
use scx_planar::Segment;

const RADIUS: f64 = 10.0;
/// Cubics to a turn: 3e-10 off the helix.
const SPANS: u32 = 32;

/// The helix about Z from (10, 0, 0), rising `pitch` a turn, right-handed for `hand` 1 and
/// left-handed for -1, as cubics.
fn helix(pitch: f64, turns: u32, hand: f64) -> PointPath {
    let step = TAU / f64::from(SPANS);
    let pull = RADIUS * 4.0 / 3.0 * tan(0.25 * step);
    let rise = pitch / f64::from(SPANS);
    // the height rises with the angle, so the ends' tangents are the helix's own
    let lift = pull / RADIUS * pitch / TAU;
    let segs = (0..turns * SPANS)
        .map(|i| {
            let at = |j: u32| {
                let (s, c) = sin_cos(step * f64::from(j));
                let z = rise * f64::from(j);
                let on = Point3::new(RADIUS * c, hand * RADIUS * s, z);
                (on, Vec3::new(-s * pull, hand * c * pull, lift))
            };
            let ((a, u), (b, v)) = (at(i), at(i + 1));
            PathSeg::Bezier(SpaceBezier::cubic([a, a + u, b - v, b]).unwrap())
        })
        .collect();
    PointPath {
        pieces: vec![PathPiece::Segs(segs)],
    }
}

/// `outer`, x outwards and y up from the path's start, carried along the helix.
fn spring(
    k: Kit,
    outer: Vec<Segment>,
    (pitch, turns, hand): (f64, u32, f64),
    budget: &mut Budget,
) -> Result<Brep, PathSweepCause> {
    let region = k.region(outer);
    let upright = frame([RADIUS, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let path = helix(pitch, turns, hand);
    let how = PathFrame::Shaped(Shape::PLAIN);
    k.cx(|cx| sweep_point_path(&region, &upright, &path, &how, cx, budget).map(|m| m.body))
}

/// The volume by hand (module docs) for the area `area` with its centroid `out` and `up` from the
/// path's start.
fn volume((area, out, up): (f64, f64, f64), (pitch, turns, hand): (f64, u32, f64)) -> f64 {
    let c = pitch / TAU;
    let s = hypot(RADIUS, c);
    let (kappa, tau) = (RADIUS / (s * s), hand * c / (s * s));
    let long = TAU * f64::from(turns) * s;
    let t = Vec3::new(0.0, hand * RADIUS / s, c / s);
    let b = t.cross(Vec3::new(-1.0, 0.0, 0.0));
    let turned = b * (sin(tau * long) / tau) + t.cross(b) * ((1.0 - cos(tau * long)) / tau);
    let n = Vec3::new(0.0, hand, 0.0);
    area * (long * n.dot(t) + kappa * n.dot(turned.cross(Vec3::new(out, 0.0, up))))
}

fn bar() -> Vec<Segment> {
    polygon(&[[0.0, 0.0], [1.0, 0.0], [1.0, 6.0], [0.0, 6.0]])
}

/// Each side as a cubic, each circle as four rational quarters, started elsewhere.
fn copied(outer: &[Segment]) -> Vec<Segment> {
    outer
        .iter()
        .flat_map(|s| {
            if let Segment::Circle { centre, radius, .. } = *s {
                (0..4)
                    .map(|i| {
                        let (y, x) = sin_cos(0.3 + TAU / 4.0 * f64::from(i));
                        let out = Vec2::new(x, y) * radius;
                        let on = Vec2::new(-y, x) * radius;
                        let half = core::f64::consts::FRAC_1_SQRT_2;
                        Segment::rational(centre + out, centre + out + on, centre + on, half)
                            .unwrap()
                    })
                    .collect()
            } else {
                let (a, b) = (s.start(), s.end());
                let on = |t: f64| a + (b - a) * t;
                vec![Segment::cubic(a, on(1.0 / 3.0), on(2.0 / 3.0), b)]
            }
        })
        .collect()
}

fn met(r: &Result<Brep, PathSweepCause>) -> bool {
    matches!(
        r,
        Err(PathSweepCause::Make(MakeError::Refused(
            Refusal::MeetsItself { .. }
        )))
    )
}

/// The pitches of the report, whose turns lie 1.245, 3.133 and 4.468 apart, and the first two that
/// built before, right-handed and left-handed.
#[test]
fn a_spring_of_a_tall_section_builds_while_its_turns_stay_apart() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for (pitch, known) in [
            (8.0, 1224.531),
            (10.0, 1303.313),
            (12.0, 1398.513),
            (12.5, 1420.189),
            (14.0, 1472.873),
        ] {
            for hand in [1.0, -1.0] {
                let how = (pitch, 4, hand);
                let want = volume((6.0, 0.5, 3.0), how);
                assert!((want - known).abs() < 1e-3, "{pitch}: {want}");
                let r = spring(k, bar(), how, &mut Budget::unlimited());
                let r = r.map_err(|e| short(&e));
                wrong.solid((&format!("{how:?}"), k), r, (want, 1e-6 * want), Some(6));
            }
        }
    }
    wrong.done();
}

/// The bar's turns touch at a pitch of 6.083: 0.037 apart at 6.12 it builds, 0.007 into each other
/// at 6.075 it is refused, and so it is below. The same section with cubics for sides gets the same
/// answers.
#[test]
fn a_spring_is_refused_from_where_its_turns_touch() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for hand in [1.0, -1.0] {
            for (side, outer) in [("lines", bar()), ("cubics", copied(&bar()))] {
                let how = (6.12, 4, hand);
                let want = volume((6.0, 0.5, 3.0), how);
                let r = spring(k, outer.clone(), how, &mut Budget::unlimited());
                let r = r.map_err(|e| short(&e));
                let what = format!("{side} {how:?}");
                wrong.solid((&what, k), r, (want, 1e-6 * want), Some(6));
                for pitch in [6.075, 6.0, 5.0] {
                    let how = (pitch, 4, hand);
                    let r = spring(k, outer.clone(), how, &mut Budget::unlimited());
                    if !met(&r) {
                        wrong.say(&format!("{side} {how:?}"), k, short(&r.map(|_| "built")));
                    }
                }
            }
        }
    }
    wrong.done();
}

/// A wire of radius 2 whose middle stands 3 above the path, 5 from it at most: its turns lie 0.22
/// apart at a pitch of 6 and cross at 5. A circle and its four rational quarters are told alike.
#[test]
fn a_spring_of_a_wire_beside_its_path_builds_while_its_turns_stay_apart() {
    let wire = vec![Segment::circle(
        Point2::new(0.0, 3.0),
        2.0,
        scx_num::frame::Sense::Forward,
    )];
    let area = 4.0 * core::f64::consts::PI;
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for (side, outer) in [("circle", wire.clone()), ("quarters", copied(&wire))] {
            let how = (6.0, 4, 1.0);
            let want = volume((area, 0.0, 3.0), how);
            let r = spring(k, outer.clone(), how, &mut Budget::unlimited());
            let r = r.map_err(|e| short(&e));
            wrong.solid((side, k), r, (want, 1e-6 * want), None);
            let r = spring(k, outer, (5.0, 4, 1.0), &mut Budget::unlimited());
            if !met(&r) {
                wrong.say(side, k, short(&r.map(|_| "built")));
            }
        }
    }
    wrong.done();
}

/// A round wire centred on its path keeps its limits: 2 thick, it builds at a pitch of 2.05.
#[test]
fn a_spring_of_round_wire_builds_as_before() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let how = (2.05, 4, 1.0);
        let want = volume((core::f64::consts::PI, 0.0, 0.0), how);
        let r = spring(k, circle(1.0), how, &mut Budget::unlimited());
        let r = r.map_err(|e| short(&e));
        wrong.solid(("2.05", k), r, (want, 1e-6 * want), None);
    }
    wrong.done();
}

/// Twenty-five turns are told apart as four are: the pairs allowed grow with the path.
#[test]
fn a_long_spring_of_a_tall_section_builds() {
    let k = Kit(scx_brep::op::Proofs::Sample);
    let how = (8.0, 25, 1.0);
    let b = spring(k, bar(), how, &mut Budget::unlimited()).unwrap();
    let (got, want) = (issue_kit::volume(&b), volume((6.0, 0.5, 3.0), how));
    assert!((got - want).abs() < 1e-5 * want, "{got}, not {want}");
}

/// What the whole sweep charges is enough, a unit less is not, and says so itself. Sixteen turns
/// lie beside each other 15 times, four turns 3 times: the charge grows about so, not as the
/// square of the turns, which would be 16 times.
#[test]
fn a_spring_pays_for_its_turns_being_told_apart() {
    for k in BOTH.map(Kit) {
        let cost = |turns: u32| {
            let mut budget = Budget::unlimited();
            spring(k, bar(), (8.0, turns, 1.0), &mut budget).unwrap();
            budget.used()
        };
        let (four, sixteen) = (cost(4), cost(16));
        println!("{:?}: {four} units, {sixteen} for 16 turns", k.0);
        assert!(sixteen < 8 * four, "{four} {sixteen}");
        let grant = |units: u64| spring(k, bar(), (8.0, 4, 1.0), &mut Budget::new(units));
        assert!(grant(four).is_ok());
        for units in [four - 1, four / 2, four / 4] {
            let r = grant(units);
            // the bends' search, the guard and the skin each say it in their own words
            let said = short(&r.map(|_| "built"));
            assert!(said.contains("Exhausted"), "{units}: {said}");
        }
    }
}
