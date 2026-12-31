// Written for solidcorex. Apache-2.0.
//! Lofts of circles alone that start at different angles (issue #637,
//! `bug:loft-circle-seam-twists`). A circle is the same set of points wherever it starts, so
//! where a later one starts changes nothing: every circle starts where the first does, in the
//! carried frame. (The first one's own start still changes a loft of three or more circles that
//! are moved aside or tilted a little.)
//!
//! **Truth.** Between circles of radii `r` and `s` on parallel planes `h` apart, wherever their
//! centres are, the solid whose rulings join equal angles has the volume
//! `pi h (r^2 + r s + s^2) / 3`: its slices are the circles between. With rulings turned by `phi`
//! from the one circle to the other the middle term is `r s cos phi`. No volume here is read
//! from a kernel.

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::loft::{Loft, LoftFaces, LoftRules, Section, SectionPoint, loft, loft_rails};
use scx_make::{Made, RailFit};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;

/// The starts tried, in degrees.
const STARTS: [f64; 6] = [0.0, 1.0, 37.0, 90.0, 179.0, 180.0];

/// A circle about its frame's origin starting `degrees` round from the frame's x axis.
fn disc(r: f64, degrees: f64, sense: Sense) -> Vec<Segment> {
    let (sin, cos) = fmath::sin_cos(degrees.to_radians());
    let seam = if degrees == 0.0 {
        UnitVec2::X
    } else {
        Vec2::new(cos, sin).normalized().unwrap()
    };
    vec![Segment::circle_from(Point2::new(0.0, 0.0), r, seam, sense)]
}

/// The plane through `at` of normal `n`, its x axis toward `x`.
fn plane(at: [f64; 3], n: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(Point3::from_array(at), Vec3::from(n), Vec3::from(x)).unwrap()
}

fn level(z: f64) -> Frame {
    plane([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// The forward circle of radius `r` at the height `z`, starting at `degrees`.
fn at(z: f64, r: f64, degrees: f64) -> Section {
    Section::new(level(z), disc(r, degrees, Sense::Forward))
}

#[track_caller]
fn made_how(sections: &[Section], how: &Loft) -> Made<LoftFaces> {
    let made = loft(sections, how, &mut PlainCx::new().cx(&Document::default()));
    made.unwrap()
}

/// The loft: one wall and two caps, which the full check finds nothing wrong with.
#[track_caller]
fn made(sections: &[Section]) -> Brep {
    let m = made_how(sections, &Loft::new(LoftRules::as_saved()));
    assert_eq!(m.faces.walls.len(), 1);
    assert_eq!(m.body.faces().len(), 3);
    clean(&m.body);
    m.body
}

#[track_caller]
fn clean(b: &Brep) {
    let cx = &mut PlainCx::new();
    let found = scx_check::check(b, &mut cx.cx(&Document::default()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn holds(b: &Brep, want: f64) {
    let got = volume_of(b);
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}

/// `pi h (r^2 + r s cos phi + s^2) / 3`, the circles' rulings turned by `phi` degrees.
fn between(h: f64, r: f64, s: f64, phi: f64) -> f64 {
    PI * h / 3.0 * (r * r + r * s * fmath::cos(phi.to_radians()) + s * s)
}

/// The body's vertices are at `on` and nowhere else.
#[track_caller]
fn seamed_at(b: &Brep, on: &[Point3]) {
    let at: Vec<Point3> = b.vertices().map(scx_brep::Vertex::point).collect();
    assert_eq!(at.len(), on.len(), "{at:?}");
    for p in on {
        let near = at.iter().any(|q| q.distance(*p) <= 1e-9);
        assert!(near, "no vertex at {p:?}: {at:?}");
    }
}

/// The table of issue #637: two equal circles, two of different radii, and three with the middle
/// one turned. The second started the wall where it was drawn from, and the body was twisted.
#[test]
fn circles_loft_the_same_wherever_the_later_ones_start() {
    for start in STARTS {
        let cylinder = made(&[at(0.0, 5.0, 0.0), at(10.0, 5.0, start)]);
        holds(&cylinder, 250.0 * PI);
        seamed_at(
            &cylinder,
            &[Point3::new(5.0, 0.0, 0.0), Point3::new(5.0, 0.0, 10.0)],
        );
        let frustum = made(&[at(0.0, 5.0, 0.0), at(10.0, 3.0, start)]);
        holds(&frustum, 490.0 * PI / 3.0);
        seamed_at(
            &frustum,
            &[Point3::new(5.0, 0.0, 0.0), Point3::new(3.0, 0.0, 10.0)],
        );
        let three = [at(0.0, 5.0, 0.0), at(10.0, 5.0, start), at(20.0, 5.0, 0.0)];
        let three = made(&three);
        holds(&three, 500.0 * PI);
        seamed_at(
            &three,
            &[Point3::new(5.0, 0.0, 0.0), Point3::new(5.0, 0.0, 20.0)],
        );
    }
}

/// Issue 1477: a circle of radius 20 and one of 18, 40 above it and begun on the far side, make the
/// frustum of 45406.486 mm3, whichever start either has.
#[test]
fn two_circles_begun_on_opposite_sides_make_the_frustum() {
    let want = between(40.0, 20.0, 18.0, 0.0);
    assert!((want - 45_406.486).abs() < 1e-3, "{want}");
    for first in STARTS {
        for second in STARTS {
            holds(&made(&[at(0.0, 20.0, first), at(40.0, 18.0, second)]), want);
        }
    }
}

/// Issue 1477: circles of radius 20, 15 and 18 at z = 0, 20 and 40, any of them begun elsewhere (the
/// last on the far side pulled the wall through a waist of 26868.945 mm3), are one solid of
/// revolution: of the quadratic through the three at the parameters 0, `m` and 1. The skin takes
/// `m` from the mean over the circles' control points of the first step's share of both
/// (`loft/slab.rs`): the first point, which is the last again, and three more on the circle, and
/// four corners of the square round it. That is 33739.329 mm3. The issue's 33741.347 is the same
/// solid with `m` from the points on the circle alone.
#[test]
fn three_circles_begun_anywhere_are_one_solid_of_revolution() {
    let (z, r) = ([0.0, 20.0, 40.0], [20.0, 15.0, 18.0]);
    // Lagrange's weights on 0, m and 1, and their slopes.
    let by = |m: f64| {
        let at = |t: f64, q: [f64; 3]| {
            q[0] * (t - m) * (t - 1.0) / m
                + q[1] * t * (t - 1.0) / (m * (m - 1.0))
                + q[2] * t * (t - m) / (1.0 - m)
        };
        let slope = |t: f64, q: [f64; 3]| {
            q[0] * (2.0 * t - m - 1.0) / m
                + q[1] * (2.0 * t - 1.0) / (m * (m - 1.0))
                + q[2] * (2.0 * t - m) / (1.0 - m)
        };
        // A polynomial of degree 5 in t: Simpson's rule on 2000 steps is it to the rounding.
        let n = 2000;
        let sum: f64 = (0..=n)
            .map(|k| {
                let t = f64::from(k) / f64::from(n);
                let w = match k {
                    k if k == 0 || k == n => 1.0,
                    k if k % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                w * PI * at(t, r) * at(t, r) * slope(t, z)
            })
            .sum();
        sum / (3.0 * f64::from(n))
    };
    // The share of the first step, from the circles' points or the corners `out` times as far out.
    let share = |out: f64| {
        let [d0, d1] = [0, 1].map(|k| fmath::hypot(z[k + 1] - z[k], out * (r[k + 1] - r[k])));
        d0 / (d0 + d1)
    };
    let (on, corner) = (share(1.0), share(2.0_f64.sqrt()));
    assert!((by(on) - 33_741.347).abs() < 1e-3, "{}", by(on));
    let want = by((5.0 * on + 4.0 * corner) / 9.0);
    assert!((want - 33_739.329).abs() < 1e-3, "{want}");
    for starts in [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 180.0],
        [0.0, 180.0, 0.0],
        [180.0, 0.0, 0.0],
        [37.0, 217.0, 90.0],
        [0.0, 1.0, 270.0],
    ] {
        let sections = [0, 1, 2].map(|k| at(z[k], r[k], starts[k]));
        holds(&made(&sections), want);
    }
}

/// The first circle keeps the start it was drawn with, and the wall's seam is the ruling through
/// it, whether the second starts at angle 0, there or elsewhere.
#[test]
fn the_seam_is_where_the_first_circle_starts() {
    for start in STARTS {
        let (sin, cos) = fmath::sin_cos(start.to_radians());
        for other in [0.0, start, 211.0] {
            let b = made(&[at(0.0, 5.0, start), at(10.0, 3.0, other)]);
            holds(&b, 490.0 * PI / 3.0);
            seamed_at(
                &b,
                &[
                    Point3::new(5.0 * cos, 5.0 * sin, 0.0),
                    Point3::new(3.0 * cos, 3.0 * sin, 10.0),
                ],
            );
        }
    }
}

/// Neither the sense a circle is drawn in, nor its plane's own x axis, nor the side its plane's
/// normal points to changes the solid.
#[test]
fn circles_drawn_the_other_way_round_loft_the_same() {
    let senses = [Sense::Forward, Sense::Reversed];
    for start in STARTS {
        for (first, second) in senses.into_iter().flat_map(|a| senses.map(|b| (a, b))) {
            for up in [1.0, -1.0] {
                let top = plane([0.0, 0.0, 10.0], [0.0, 0.0, up], [-0.6, 0.8, 0.0]);
                let b = made(&[
                    Section::new(level(0.0), disc(5.0, 0.0, first)),
                    Section::new(top, disc(3.0, start, second)),
                ]);
                holds(&b, 490.0 * PI / 3.0);
                seamed_at(
                    &b,
                    &[Point3::new(5.0, 0.0, 0.0), Point3::new(3.0, 0.0, 10.0)],
                );
            }
        }
    }
}

/// Turned in space with its axis along (2, 3, 6) / 7 and moved off the origin, and with the second
/// circle moved aside by four radii, the volume is the closed form's: a slice is a circle still.
#[test]
fn circles_in_a_turned_place_or_moved_aside_loft_the_same() {
    let (n, x) = ([2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0], [3.0, -2.0, 0.0]);
    let from = Vec3::new(40.0, -7.0, 12.0);
    let up = Vec3::from(n);
    let aside = Vec3::from(x).normalized().unwrap();
    for start in STARTS {
        for off in [0.0, 20.0] {
            let top = from + up * 10.0 + *aside * off;
            let b = made(&[
                Section::new(
                    plane(from.to_array(), n, x),
                    disc(5.0, 37.0, Sense::Forward),
                ),
                Section::new(
                    plane(top.to_array(), n, x),
                    disc(3.0, start, Sense::Forward),
                ),
            ]);
            holds(&b, 490.0 * PI / 3.0);
        }
    }
}

/// The second circle's plane tilted by `a` about the y axis, its centre `h` up the first's axis.
/// The point `(x, y)` of the first disc runs to `(x cos a, y, h - x sin a)`, and the Jacobian of
/// that, over the disc, leaves `h (1 - v + v cos a)` at the share `v` of the way: the volume is
/// `pi r^2 h (1 + cos a) / 2`.
#[test]
fn a_tilted_circle_follows_the_start_of_the_first() {
    let (r, h, a) = (5.0, 20.0, 30f64.to_radians());
    let (sin, cos) = fmath::sin_cos(a);
    for start in STARTS {
        let top = plane([0.0, 0.0, h], [sin, 0.0, cos], [cos, 0.0, -sin]);
        let b = made(&[
            at(0.0, r, 37.0),
            Section::new(top, disc(r, start, Sense::Forward)),
        ]);
        holds(&b, PI * r * r * h * (1.0 + cos) / 2.0);
    }
}

/// Connectors say which points pair, so they still turn a loft of circles: joined at their own
/// starts, two circles `phi` apart make the twisted wall, whichever way the starts are given.
#[test]
fn connectors_still_twist_circles_on_purpose() {
    let joined = |sections: &[Section], fractions: [f64; 2]| {
        let on = |fraction| SectionPoint {
            segment: 0,
            fraction,
        };
        let m = made_how(
            sections,
            &Loft::new(LoftRules::as_saved()).with_connectors(vec![fractions.map(on).to_vec()]),
        );
        assert_eq!(m.faces.walls.len(), 1);
        clean(&m.body);
        m.body
    };
    for phi in [0.0, 37.0, 90.0] {
        let want = between(10.0, 5.0, 3.0, phi);
        let own = joined(&[at(0.0, 5.0, 0.0), at(10.0, 3.0, phi)], [0.0, 0.0]);
        holds(&own, want);
        let round = joined(&[at(0.0, 5.0, 0.0), at(10.0, 3.0, 0.0)], [0.0, phi / 360.0]);
        holds(&round, want);
        // the points at angle 0 of both joined: straight, though the starts are `phi` apart
        let back = if phi == 0.0 { 0.0 } else { 1.0 - phi / 360.0 };
        let straight = joined(&[at(0.0, 5.0, 0.0), at(10.0, 3.0, phi)], [0.0, back]);
        holds(&straight, 490.0 * PI / 3.0);
    }
}

/// Straight rails up a frustum's side hold it wherever the circles start: one rail, two and four.
#[test]
fn straight_rails_hold_circles_wherever_they_start() {
    let rail = |degrees: f64| {
        let (sin, cos) = fmath::sin_cos(degrees.to_radians());
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![[5.0 * cos, 5.0 * sin, 0.0], [3.0 * cos, 3.0 * sin, 10.0]],
            None,
        )
        .unwrap()
    };
    for start in STARTS {
        for rails in [vec![0.0], vec![0.0, 180.0], vec![0.0, 90.0, 180.0, 270.0]] {
            let m = loft_rails(
                &[at(0.0, 5.0, 0.0), at(10.0, 3.0, start)],
                &Loft::new(LoftRules::as_saved()),
                &rails.iter().copied().map(rail).collect::<Vec<_>>(),
                RailFit::Scale,
                Accuracy::new(Length::from_mm(1e-3)).unwrap(),
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap();
            holds(&m.body, 490.0 * PI / 3.0);
        }
    }
}

/// Three rails that bow out and turn round the loft: they say where the wall runs, a circle's start
/// does not. The body is the one of circles that both start at angle 0, also where a rail meets
/// each circle at that circle's own start.
#[test]
fn bowed_and_turned_rails_are_followed_wherever_circles_start() {
    let on = |r: f64, z: f64, degrees: f64| {
        let (sin, cos) = fmath::sin_cos(degrees.to_radians());
        [r * cos, r * sin, z]
    };
    for turn in [0.0, 25.0] {
        let rails: Vec<_> = [0.0, 120.0, 240.0]
            .map(|a| {
                NurbsCurve::new(
                    KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                    vec![
                        on(5.0, 0.0, a),
                        on(6.0, 5.0, a + 0.5 * turn),
                        on(3.0, 10.0, a + turn),
                    ],
                    None,
                )
                .unwrap()
            })
            .into();
        let railed = |start: f64| {
            let m = loft_rails(
                &[at(0.0, 5.0, 0.0), at(10.0, 3.0, start)],
                &Loft::new(LoftRules::as_saved()),
                &rails,
                RailFit::Scale,
                Accuracy::new(Length::from_mm(1e-3)).unwrap(),
                &mut PlainCx::new().cx(&Document::default()),
            );
            let b = m.unwrap().body;
            clean(&b);
            b
        };
        let plain = volume_of(&railed(0.0));
        // more than the frustum, by the bow
        assert!(plain > 490.0 * PI / 3.0 + 1.0, "{plain}");
        for start in [turn, 90.0, 180.0, 300.0] {
            holds(&railed(start), plain);
        }
    }
}
