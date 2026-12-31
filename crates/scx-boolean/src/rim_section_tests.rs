// Written for solidcorex. Apache-2.0.
//! The crossing of two walls beside a rim (PF12366, review 1403V): near the rim where the angle of the walls says
//! so, and not told where the rim is near both walls and the crossing is not near the rim.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Line};
use scx_num::fmath::{asin, atan};
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cone, Cylinder, Plane};

use super::*;

const REACH: f64 = 1e-5;
/// What the piece is traced within.
const OFF: f64 = 2.3e-6;

fn asked(
    rim: (&Curve, Extent1d),
    walls: [&Surface; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    follows_rim(rim, walls, (REACH, OFF, 0.0), budget, stop)
}

fn told(rim: (&Curve, Extent1d), walls: [&Surface; 2]) -> bool {
    asked(rim, walls, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The cap `z = 0`, its straight rim along `x` from 0 to 1, and a cone whose circle on the cap passes through
/// the rim's two ends and stands `bulge` inside the cap at the middle. The cone's radius grows by `slope` a unit of
/// height: it stands off the cap at the angle whose sine is `1 / sqrt(1 + slope^2)`.
fn chord(bulge: f64, slope: f64) -> (Curve, Extent1d, [Surface; 2]) {
    let r = 0.125 / bulge + 0.5 * bulge;
    let at = Point3::new(0.5, bulge - r, 0.0);
    let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
    let cone = Cone::new(frame, Length::from_mm(r), atan(slope), Sense::Forward).unwrap();
    let cap = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
    let rim = Line::new(Point3::ORIGIN, Vec3::X).unwrap();
    let over = Extent1d::new(0.0, 1.0).unwrap();
    (rim.into(), over, [cap.into(), cone.into()])
}

/// The reviewer's walls: the whole rim is within 1.1e-6 of the wall and the crossing leaves it by 1.1e-5. The
/// wall that stands up and leaves by less than the resolution is told, the one that leaves by more is not.
#[test]
fn a_rim_near_both_walls_is_no_crossing_where_they_meet_at_a_small_angle() {
    let (rim, over, [cap, wall]) = chord(1.1e-5, 10.0);
    let near = stays_within(
        &rim,
        &over,
        &wall,
        1.2e-6,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(near.unwrap(), "the rim is near the wall");
    assert!(!told((&rim, over), [&cap, &wall]));
    for (bulge, slope, want) in [
        (0.9e-5, 0.1, true),
        (0.9e-5, 1e-3, true),
        (0.999e-5, 1.0, true),
        (1.1e-5, 0.1, false),
        (1.1e-5, 1.0, false),
        (1.1e-5, 1.7, false),
    ] {
        let (rim, over, [cap, wall]) = chord(bulge, slope);
        assert_eq!(told((&rim, over), [&cap, &wall]), want, "{bulge} {slope}");
    }
}

/// The rim is a true crossing, and the wall comes back through the cap beside it: which of the two a piece
/// is, the rim does not say. Alone, the same rim and a wall that does not come back are told.
#[test]
fn a_second_crossing_beside_the_rim_is_not_told_from_the_first() {
    let (rim, over, [cap, _]) = chord(1e-6, 1e-3);
    let rod = |r: f64, apart: f64| -> Surface {
        // crosses the cap at `y = 0` and `y = apart`
        let half = 0.5 * apart;
        let at = Point3::new(0.0, half, (r * r - half * half).max(0.0).sqrt());
        let frame = Frame::new(at, Vec3::X, Vec3::Y).unwrap();
        Cylinder::new(frame, Length::from_mm(r), Sense::Forward)
            .unwrap()
            .into()
    };
    for (r, apart) in [(8e-6, 1.6e-5), (1.0, 1.6e-5), (1.0, 1e-3)] {
        assert!(!told((&rim, over), [&cap, &rod(r, apart)]), "{r} {apart}");
    }
    assert!(told((&rim, over), [&cap, &rod(1.0, 1.9)]));
}

/// The rim of a bore's flat end that touches another bore's wall, from the touch to `share` of the place where the
/// wall stands the resolution off the flat, the whole turned and moved.
fn beside_touch(share: f64, far: Vec3) -> (Curve, Extent1d, [Surface; 2]) {
    let (r, cross) = (10.0, 11.0);
    let x = Vec3::new(0.48, 0.6, 0.64);
    let y = Vec3::new(-0.8, 0.6, 0.0);
    let z = x.cross(y);
    let at = Point3::ORIGIN + far;
    let bore = Frame::new(at, z, x).unwrap();
    let bore = Cylinder::new(bore, Length::from_mm(r), Sense::Forward).unwrap();
    let end = Frame::new(at + x * r, x, z).unwrap();
    let wall = Cylinder::new(end, Length::from_mm(cross), Sense::Forward).unwrap();
    let rim = Circle::new(end, Length::from_mm(cross), Sense::Forward).unwrap();
    // `y` is `cross sin t` one way or the other: the wall stands off alike on both sides
    let to = asin(share * (2.0 * r * REACH).sqrt() / cross);
    let over = Extent1d::new(0.0, to).unwrap();
    (rim.into(), over, [wall.into(), bore.into()])
}

#[test]
fn the_rim_of_a_flat_that_touches_a_wall_is_the_crossing_up_to_the_resolution() {
    for far in [Vec3::ZERO, Vec3::new(3e4, -7e4, 5e4)] {
        for (share, want) in [
            (0.5, true),
            (0.985, true),
            (0.999, true),
            (0.999_99, true),
            (1.001, false),
            (1.03, false),
        ] {
            let (rim, over, [wall, bore]) = beside_touch(share, far);
            assert_eq!(
                told((&rim, over), [&wall, &bore]),
                want,
                "{share} at {far:?}"
            );
        }
    }
}

/// A rim that turns away along the crossing's lines is not told, nor a kind without a closed distance.
#[test]
fn a_long_turn_is_not_told() {
    let (rim, _, [wall, bore]) = beside_touch(0.5, Vec3::ZERO);
    let turn = Extent1d::new(0.0, TAU).unwrap();
    assert!(!told((&rim, turn), [&wall, &bore]));
    let quarter = Extent1d::new(FRAC_PI_2 - 0.1, FRAC_PI_2 + 0.1).unwrap();
    assert!(!told((&rim, quarter), [&wall, &bore]));
}

/// The chord as a spline of `spans` straight spans: each span a box meets is paid for, and one of very many is
/// declined before any is read.
#[test]
fn a_spline_rim_is_paid_for_by_the_span() {
    let (_, over, [cap, wall]) = chord(0.9e-5, 0.1);
    let rim = |spans: u32| {
        let at = |i: u32| f64::from(i) / f64::from(spans);
        let inner = (0..=spans).map(at);
        let knots: Vec<f64> = [0.0].into_iter().chain(inner).chain([1.0]).collect();
        let poles = (0..=spans).map(|i| [at(i), 0.0, 0.0]).collect();
        let knots = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
    };
    let mut paid = Vec::new();
    for spans in [16, 160] {
        let mut budget = Budget::unlimited();
        let got = asked(
            (&rim(spans), over),
            [&cap, &wall],
            &mut budget,
            &Stop::new(),
        );
        assert!(got.unwrap(), "{spans}");
        paid.push(budget.used());
        let short = asked(
            (&rim(spans), over),
            [&cap, &wall],
            &mut Budget::new(u64::from(spans)),
            &Stop::new(),
        );
        assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
    }
    assert!(paid[1] >= paid[0] + 144, "{paid:?}");
    let mut budget = Budget::unlimited();
    let got = asked(
        (&rim(100_000), over),
        [&cap, &wall],
        &mut budget,
        &Stop::new(),
    );
    assert!(!got.unwrap());
    assert_eq!(budget.used(), 0);
}

#[test]
fn a_short_grant_ends_it_and_so_does_a_stop() {
    let (rim, over, [wall, bore]) = beside_touch(0.5, Vec3::ZERO);
    let walls = [&wall, &bore];
    for units in 0..16 {
        let got = asked((&rim, over), walls, &mut Budget::new(units), &Stop::new());
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{units}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let got = asked((&rim, over), walls, &mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(BooleanError::Cancelled)));
}
