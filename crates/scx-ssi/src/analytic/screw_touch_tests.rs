// Written for solidcorex. Apache-2.0.
//! A screw wall whose profile comes to a coaxial cylinder and leaves it again (row PF7888):
//! `x = 5 + side (gap + 4 (v - 1/2)^2)`, `z = v`, screwed about `z` at pitch 2 through two turns,
//! against the cylinder of radius 5. By how far it stops short of the radius, or passes it, the
//! two miss, touch along one helix, or cross along two.

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Closed, Cylinder, Procedural, Screw, Surface, Sweep};

use super::screw::Asked;
use super::screw_touch::touches;
use super::{Contact, Intersection, intersect};

const RADIUS: f64 = 5.0;
const RES: f64 = 1e-5;

/// The wall of the profile with these control points and degree, against the cylinder.
fn meets(degree: usize, points: Vec<[f64; 3]>) -> Closed<Intersection> {
    meets_by(degree, points, None, true)
}

/// [`meets`] with the profile's weights, the wall the first operand or the second.
fn meets_by(
    degree: usize,
    points: Vec<[f64; 3]>,
    weights: Option<Vec<f64>>,
    wall_first: bool,
) -> Closed<Intersection> {
    let res = Resolution::new(Length::from_mm(RES)).unwrap();
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 2.0, turn, None, res).unwrap();
    let pieces = (points.len() - 1) / degree;
    let mut knots = vec![0.0];
    for k in 0..=pieces {
        knots.extend(vec![k as f64 / pieces as f64; degree]);
    }
    knots.push(1.0);
    let profile =
        NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), points, weights).unwrap();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::new(&Curve::Nurbs(profile.into()), range, m).unwrap();
    let wall = Surface::Procedural(std::sync::Arc::new(Procedural::new(sweep).unwrap()));
    let f = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let rod = Cylinder::new(f, Length::from_mm(RADIUS), Sense::Forward).unwrap();
    let rod = Surface::Cylinder(rod);
    let on_wall = Extent2d::from_bounds(0.0, 0.0, 2.0 * TAU, 1.0).unwrap();
    let on_rod = Extent2d::from_bounds(0.0, 0.0, TAU * RADIUS, 10.0).unwrap();
    let exact = [Accuracy::ZERO; 2];
    if wall_first {
        intersect(&wall, &on_wall, &rod, &on_rod, exact, res)
    } else {
        intersect(&rod, &on_rod, &wall, &on_wall, exact, res)
    }
}

/// Each helix found, on the cylinder to `within` and both turns high, by its contact.
fn helices(met: Closed<Intersection>, within: f64) -> Vec<Contact> {
    let Closed::Solved(met) = met else {
        panic!("{met:?}");
    };
    let Intersection::Pieces { curves, .. } = met else {
        assert!(matches!(met, Intersection::Empty), "{met:?}");
        return Vec::new();
    };
    for c in &curves {
        let at = |s: f64| c.curve.point(c.span.evaluate(s));
        for i in 0..=64 {
            let p = at(f64::from(i) / 64.0);
            assert!((hypot(p.x, p.y) - RADIUS).abs() <= within + 1e-12, "{p:?}");
        }
        assert!(((at(1.0).z - at(0.0).z).abs() - 4.0).abs() < 1e-9);
    }
    curves.iter().map(|c| c.contact).collect()
}

/// A wall that crosses the cylinder and comes back to it at its edge crosses it twice, also where it ends a
/// little short of it, and once where that is more than the tolerance.
#[test]
fn a_wall_that_ends_at_the_radius_crosses_there_too() {
    for (gap, times) in [
        (0.0, 2),
        (1e-9, 2),
        (1e-7, 2),
        (6e-6, 2),
        (-1e-9, 2),
        (-1e-7, 2),
        (1.2e-5, 1),
        (1.4e-5, 1),
    ] {
        for degree in [1, 2] {
            let x = [RADIUS - 0.5, RADIUS + 2.0, RADIUS + gap];
            let up = |z: f64| if degree == 1 { z } else { 0.5 * z };
            let mut points: Vec<[f64; 3]> = [0.0, 0.5, 1.0]
                .iter()
                .zip(x)
                .map(|(&z, x)| [x, 0.0, up(z)])
                .collect();
            for _ in 0..2 {
                let found = helices(meets(degree, points.clone()), gap.abs() + 1e-9);
                assert_eq!(
                    found,
                    vec![Contact::Transversal; times],
                    "{degree}, {gap:e} off"
                );
                points.reverse();
            }
        }
    }
    // an end farther off than the tolerance, and nearer than the wall is known to: no helix there, and not known
    // to be clear of the cylinder either
    let evenly = |x: &[f64]| -> Vec<[f64; 3]> {
        let step = 1.0 / (x.len() - 1) as f64;
        let at = |(i, &x): (usize, &f64)| [x, 0.0, 0.5 * step * i as f64];
        x.iter().enumerate().map(at).collect()
    };
    let off = RADIUS + 1.2e-5;
    let mut x = [RADIUS - 0.5, 7.0, 7.0, 6.0, off];
    for _ in 0..2 {
        assert_eq!(helices(meets(2, evenly(&x)), 1e-9), [Contact::Transversal]);
        x.reverse();
    }
    let alone = meets(2, evenly(&[7.0, 6.0, off]));
    assert!(
        !matches!(alone, Closed::Solved(Intersection::Empty)),
        "{alone:?}"
    );
}

#[test]
fn a_profile_within_the_resolution_of_the_radius_touches_it_and_past_it_crosses() {
    for side in [1.0, -1.0] {
        for (gap, want) in [
            (0.0, vec![Contact::Tangent]),
            (0.5 * RES, vec![Contact::Tangent]),
            (-0.5 * RES, vec![Contact::Tangent]),
            (3.0 * RES, vec![]),
            (-3.0 * RES, vec![Contact::Transversal; 2]),
        ] {
            let x = |off: f64| RADIUS + side * (gap + off);
            let points = vec![[x(1.0), 0.0, 0.0], [x(-1.0), 0.0, 0.5], [x(1.0), 0.0, 1.0]];
            let found = helices(meets(2, points), gap.abs());
            assert_eq!(found, want, "side {side} gap {gap:e}");
        }
    }
}

#[test]
fn a_profile_that_starts_at_its_touch_touches_there() {
    for side in [1.0, -1.0] {
        let x = |off: f64| RADIUS + side * off;
        let points = vec![[x(0.0), 0.0, 0.0], [x(0.0), 0.0, 0.5], [x(1.0), 0.0, 1.0]];
        assert_eq!(helices(meets(2, points), 0.0), [Contact::Tangent]);
    }
}

/// A profile that leaves the radius, or comes to it, at an angle at its own end does not touch it.
#[test]
fn a_profile_that_ends_on_the_radius_at_an_angle_is_no_touch() {
    let points = vec![[5.0, 0.0, 0.0], [5.5, 0.0, 0.5], [6.0, 0.0, 1.0]];
    assert_eq!(helices(meets(2, points), 0.0), [Contact::Transversal]);
}

/// The pin's `a_coil_with_a_straight_side_along_the_rod_is_no_single_touch`: a profile with a
/// straight piece along the radius shares a strip with the cylinder, not a line.
#[test]
fn a_profile_straight_along_the_radius_is_no_touch() {
    let points = [
        [6.0, 0.0],
        [5.5, 0.1],
        [5.0, 0.2],
        [5.0, 0.35],
        [5.0, 0.5],
        [5.0, 0.6],
        [5.0, 0.7],
        [5.0, 0.8],
        [5.5, 0.9],
        [6.0, 1.0],
    ];
    let met = meets(3, points.map(|[x, z]| [x, 0.0, z]).to_vec());
    if let Closed::Solved(Intersection::Pieces { curves, .. }) = &met {
        assert!(
            curves.iter().all(|c| c.contact != Contact::Tangent),
            "{met:?}"
        );
    }
}

/// The touches of a rational profile, its control points and weights as given and run the other
/// way, the wall the first operand and the second.
fn all_ways(degree: usize, points: &[[f64; 3]], weights: &[f64], want: &[Contact]) {
    for back in [false, true] {
        let (mut points, mut weights) = (points.to_vec(), weights.to_vec());
        if back {
            points.reverse();
            weights.reverse();
        }
        for wall_first in [true, false] {
            let met = meets_by(degree, points.clone(), Some(weights.clone()), wall_first);
            assert_eq!(
                helices(met, 0.0),
                want,
                "back {back} wall first {wall_first}"
            );
        }
    }
}

/// A rational cubic whose distance from the axis is level at both its ends: 6 at one, the most, and
/// 5 at the other, where it touches. Its `w^2 (d^2 - R^2)` is convex all along, with the coefficients
/// 11, 11/4, 8.6/16, 5/64, 2/256, 0, 0, so that says nothing of where `d` is least.
#[test]
fn a_profile_level_at_both_ends_touches_at_the_nearer() {
    let points = [
        [6.0, 0.0, 0.0],
        [6.0, 0.0, 0.25],
        [5.0, 0.0, 0.5],
        [5.0, 0.0, 0.75],
    ];
    let weights = [1.0, 1.0 / 4.0, 1.0 / 16.0, 1.0 / 64.0];
    all_ways(3, &points, &weights, &[Contact::Tangent]);
}

/// Two arches of a profile that leaves the radius and comes back to it: it touches at each end and
/// at the knot between, three helices, however the weights run.
#[test]
fn a_profile_that_leaves_and_comes_back_touches_each_time() {
    let xs = [5.0, 5.0, 5.6, 5.0, 5.0, 5.0, 5.3, 5.0, 5.0];
    let points: Vec<_> = (0..9).map(|i| [xs[i], 0.0, i as f64 / 8.0]).collect();
    let weights = [1.0, 0.5, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0];
    all_ways(4, &points, &weights, &[Contact::Tangent; 3]);
}

/// The heights of the touches of the profile of degree 2 with these control points and these
/// breakpoints, run as given and back; `None` where the reading declines.
fn heights(points: &[[f64; 3]], breaks: &[f64]) -> [Option<Vec<f64>>; 2] {
    let mut knots = vec![breaks[0]];
    knots.extend(breaks.iter().flat_map(|&k| [k; 2]));
    knots.push(breaks[breaks.len() - 1]);
    let knots = KnotVector::new(2, knots).unwrap();
    let there = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
    let back = there.reversed();
    [there, back].map(|n| {
        let (min, max) = (n.domain().min(), n.domain().max());
        let at = Asked {
            o: Point3::ORIGIN,
            k: Vec3::Z,
            radius: RADIUS,
            range: Extent1d::new(min, max).unwrap(),
            window: [min, max],
            clear: RES,
            surfaces: 0.0,
            told: RES,
            quadratic: None,
        };
        touches(&n, &at).map(|roots| roots.iter().map(|r| r.at.z).collect())
    })
}

/// A profile that passes the radius beside it, `(x, D (2 h - 1), h)`, nearest at its middle. Over a
/// parameter of one unit in the last place no number stands for the middle, and both ends are 2.4e-5
/// from the radius: the touch is then not told, never answered as none.
#[test]
fn a_touch_between_two_neighbouring_parameters_is_not_lost() {
    const D: f64 = 1.0 / 64.0;
    let past = |x: f64| [[x, -D, 0.0], [x, 0.0, 0.5], [x, D, 1.0]];
    let (wide, narrow) = ([0.0, 1.0], [1.0, 1.0 + f64::EPSILON]);
    for found in heights(&past(RADIUS), &wide) {
        let found = found.unwrap();
        assert!(
            matches!(found[..], [z] if (z - 0.5).abs() < 1e-9),
            "{found:?}"
        );
    }
    assert_eq!(heights(&past(RADIUS), &narrow), [None, None]);
    // Clear of the radius all along, it is none on both.
    let none = [Some(Vec::new()), Some(Vec::new())];
    assert_eq!(heights(&past(RADIUS + 5.0 * RES), &wide), none);
    assert_eq!(heights(&past(RADIUS + 5.0 * RES), &narrow), none);
    // Nearer than its ends show by what the bend holds: proved by halving where there is a middle.
    assert_eq!(heights(&past(RADIUS + 1.5 * RES), &wide), none);
}

/// The same short piece after one that leaves the radius: the touch before it does not stand for
/// the one in it.
#[test]
fn a_touch_in_a_short_piece_after_another_touch_is_not_lost() {
    const D: f64 = 1.0 / 64.0;
    let points = [
        [RADIUS, 0.0, 0.0],
        [RADIUS, -0.5 * D, 0.5],
        [RADIUS, -D, 1.0],
        [RADIUS, 0.0, 1.5],
        [RADIUS, D, 2.0],
    ];
    for found in heights(&points, &[0.0, 1.0, 2.0]) {
        let mut found = found.unwrap();
        found.sort_by(f64::total_cmp);
        assert!(
            matches!(found[..], [a, b] if a.abs() < 1e-9 && (b - 1.5).abs() < 1e-9),
            "{found:?}"
        );
    }
    let short = heights(&points, &[0.0, 1.0, 1.0 + f64::EPSILON]);
    assert_eq!(short, [None, None]);
}
