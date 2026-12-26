// Written for solidcorex. Apache-2.0.
//! A curve that leaves the tolerance between two places it is near the surface.

use core::f64::consts::{FRAC_PI_3, FRAC_PI_4, PI, SQRT_2, TAU};

use super::super::{
    Contact, CurveSurfaceHit, Event, Kind, Map, OnSurface, Path, Shape, Target, curve_on_surface,
    intersect_curve,
};
use super::{Pace, Side, Strip};
use crate::common::Axes;
use crate::error::SurfaceError;
use crate::{Cone, Extrusion, Procedural, Surface, Torus};
use scx_curve::{Circle, Curve, Line, Parabola};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

const ZONE: f64 = 1e-6;
/// `2^26`.
const FAR_UP: f64 = 67_108_864.0;

/// The cone of radius 0.01 at 45 degrees about z.
fn cone() -> Surface {
    let r = Length::from_mm(0.01);
    Surface::Cone(Cone::new(Frame::WORLD, r, FRAC_PI_4, Sense::Forward).unwrap())
}

/// A parabola in the plane of a generator of [`cone`]: `side rise (1 - s^2)` out from the wall
/// at `t = s a`, where it stands `(s + 1) / sqrt(2)` along the wall from the plane z = 0. It
/// meets the wall at `s = -1` and `1` alone.
fn grazing(rise: f64, side: f64) -> (Curve, f64) {
    let vertex = Point3::new(0.51 + side * rise / SQRT_2, 0.0, 0.5 - side * rise / SQRT_2);
    let bend = Vec3::new(-side, 0.0, side) / SQRT_2;
    let frame = Frame::from_axes(vertex, bend, Vec3::new(0.0, side, 0.0)).unwrap();
    let focal = Length::from_mm(1.0 / (8.0 * rise));
    let curve = Curve::Parabola(Parabola::new(frame, focal, Sense::Forward).unwrap());
    (curve, 2.0 * SQRT_2 * rise)
}

/// The same parabola from `lo` to `hi` as a quadratic NURBS curve: its ends and the meeting of
/// their tangents.
fn as_nurbs(c: &Curve, lo: f64, hi: f64) -> Curve {
    let (p, q) = (c.point(lo), c.point(hi));
    // B-spline middle point: 2 c(mid) - (p + q) / 2.
    let m = c.point(0.5 * (lo + hi));
    let mid = m + (m - p) * 0.5 + (m - q) * 0.5;
    let knots = KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap();
    let points = [p, mid, q].map(|p| [p.x, p.y, p.z]).to_vec();
    Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::new(knots, points, None).unwrap(),
    ))
}

/// The torus about z of radii 30 and 10.
fn ring_torus() -> Surface {
    let (big, small) = (Length::from_mm(30.0), Length::from_mm(10.0));
    Surface::Torus(Torus::new(Frame::WORLD, big, small, Sense::Forward).unwrap())
}

fn whole() -> Extent2d {
    Extent2d::from_intervals(
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(-0.01, 100.0).unwrap(),
    )
}

/// Where `c` over `[lo, hi]` meets [`cone`], as `(t / a, contact)`.
fn meets(c: &Curve, lo: f64, hi: f64, a: f64) -> Vec<(f64, Contact)> {
    let res = Resolution::new(Length::from_mm(ZONE)).unwrap();
    let over = Extent1d::new(lo, hi).unwrap();
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    intersect_curve(c, &over, &cone(), &whole(), res, budget, stop)
        .unwrap()
        .iter()
        .map(|h| match h {
            CurveSurfaceHit::Point { t, contact, .. } => (t / a, *contact),
            CurveSurfaceHit::Overlap { .. } => panic!("{h:?}"),
        })
        .collect()
}

/// The parabola that rises `1.05` of the tolerance off the wall between two crossings of it
/// (t2 1222sF) meets it twice; at `0.95` it is within the tolerance throughout and touches it
/// once. Out from the wall and in, as a parabola and as its NURBS twin.
#[test]
fn a_rise_past_the_tolerance_between_two_near_places_parts_the_run() {
    for side in [1.0, -1.0] {
        for (rise, parted) in [(1.05 * ZONE, true), (0.95 * ZONE, false)] {
            let (curve, a) = grazing(rise, side);
            let (lo, hi) = (-a, 7.0 * a);
            for c in [curve.clone(), as_nurbs(&curve, lo, hi)] {
                // The middle of the rise, by hand.
                let top = c.point(0.0);
                let off = (top.x - top.z - 0.01) / SQRT_2;
                assert!((off - side * rise).abs() < 1e-3 * ZONE, "{off}");
                let hits = meets(&c, lo, hi, a);
                if parted {
                    let [(s0, _), (s1, second)] = hits.as_slice() else {
                        panic!("{side} {rise}: {hits:?}");
                    };
                    assert!((s0 + 1.0).abs() < 1e-3 && (s1 - 1.0).abs() < 1e-3);
                    assert_eq!(*second, Contact::Crossing);
                } else {
                    assert_eq!(hits.len(), 1, "{side} {rise}: {hits:?}");
                    assert_eq!(hits.first().map(|h| h.1), Some(Contact::Tangent));
                }
            }
        }
    }
}

/// From one crossing to the other the parabola has every root, turn and end within the
/// tolerance, and lies on the cone only where its rise is.
#[test]
fn a_curve_near_at_every_event_lies_on_the_cone_only_within_the_tolerance() {
    let res = Resolution::new(Length::from_mm(ZONE)).unwrap();
    for (rise, lies) in [(1.05 * ZONE, false), (0.95 * ZONE, true)] {
        let (curve, a) = grazing(rise, 1.0);
        for c in [curve.clone(), as_nurbs(&curve, -a, a)] {
            let over = Extent1d::new(-a, a).unwrap();
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let on = curve_on_surface(&c, &over, &cone(), &whole(), res, budget, stop).unwrap();
            let is = !matches!(on, OnSurface::Leaves(_));
            assert_eq!(is, lies, "{rise}: {on:?}");
        }
    }
}

/// `c` over `[lo, hi]` as [`stray`](super::stray) takes it.
fn strips(c: &Curve, lo: f64, hi: f64, target: &Target) -> Vec<Strip> {
    let path = Path::of(c, &Extent1d::new(lo, hi).unwrap()).unwrap();
    Strip::all(&path, target).unwrap()
}

/// A spent budget and a stop end the search.
#[test]
fn the_search_is_charged_and_polled() {
    let (c, a) = grazing(1.05 * ZONE, 1.0);
    let target = Target::of(&cone()).unwrap();
    let ends = [-a, a / 3.0];
    let strips = strips(&c, -a, a, &target);
    let read = |budget: &mut Budget, stop: &Stop| {
        super::stray(&c, &target, &strips, ends, ZONE, budget, stop).map(|t| t.is_some())
    };
    assert_eq!(read(&mut Budget::unlimited(), &Stop::new()), Ok(true));
    assert!(read(&mut Budget::new(0), &Stop::new()).is_err());
    let stop = Stop::new();
    stop.set();
    assert!(read(&mut Budget::unlimited(), &stop).is_err());
}

/// A stretch that is neither proved near nor found far is undecided, at a place of its own:
/// one whose coordinates are known too loosely to prove anything, one with no middle, and one
/// no piece of the curve covers.
#[test]
fn what_is_not_settled_is_undecided() {
    let (c, a) = grazing(0.95 * ZONE, 1.0);
    let target = Target::of(&cone()).unwrap();
    let mut loose = strips(&c, -a, a, &target);
    for f in loose.iter_mut().flat_map(|s| &mut s.forms) {
        f.err = f64::INFINITY;
    }
    // The last is off the curve's own extent.
    let half = 0.5 * a;
    for ends in [[-a, a], [half, half.next_up()], [half, 2.0 * a]] {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        match super::stray(&c, &target, &loose, ends, ZONE, budget, stop) {
            Err(SurfaceError::Undecided { t }) => {
                assert!(ends[0] <= t && t <= ends[1], "{ends:?} {t}");
            }
            other => panic!("{ends:?} {other:?}"),
        }
    }
    let tight = strips(&c, -a, a, &target);
    let ends = [-a, a];
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let read = super::stray(&c, &target, &tight, ends, ZONE, budget, stop);
    assert_eq!(read, Ok(None));
}

/// The Bezier coefficients of the polynomial with the power coefficients `a`.
fn bezier(a: &[f64]) -> Vec<f64> {
    let n = a.len() - 1;
    let of = |i: usize| {
        let terms = a.iter().take(i + 1).enumerate();
        terms
            .map(|(k, x)| x * binomial(i, k) / binomial(n, k))
            .sum::<f64>()
    };
    (0..=n).map(of).collect()
}

fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |b, j| b * (n - j) as f64 / (j + 1) as f64)
}

/// t2's curve beside the world cone `R = 1 + z` (1222uV): `x = 1 + t + d(t)`, `z = t`, with
/// `d = sqrt(2) q (0.99999 + bump t^8 (t - 1/2)^2 (1 - t))`. The cone's equation has neither root
/// nor turn between its ends. For a bump of 1.5 it stands `0.99999 q` off at both ends and at the
/// middle, and `1.0103 q` at `t = 0.9`; `flip` runs it the other way. All of it at `y = up`.
fn late_rise(q: f64, bump: f64, flip: bool, up: f64) -> Curve {
    let mut d = [0.0; 12];
    // t^8 (t^2 - t + 1/4) (1 - t), by hand.
    for (at, x) in [(8, 0.25), (9, -1.25), (10, 2.0), (11, -1.0)] {
        d[at] = SQRT_2 * q * bump * x;
    }
    d[0] = SQRT_2 * q * 0.99999;
    let mut x = d;
    x[0] += 1.0;
    x[1] += 1.0;
    let mut z = [0.0; 12];
    z[1] = 1.0;
    let mut points: Vec<[f64; 3]> = bezier(&x)
        .into_iter()
        .zip(bezier(&z))
        .map(|(x, z)| [x, up, z])
        .collect();
    if flip {
        points.reverse();
    }
    let knots = [[0.0; 12], [1.0; 12]].concat();
    let knots = KnotVector::new(11, knots).unwrap();
    Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::new(knots, points, None).unwrap(),
    ))
}

/// A rise far along a stretch that is within a hundred-thousandth of the tolerance everywhere
/// before it is found, from either end; the same curve without it lies on the cone. So too with
/// both moved `2^26` along y, where that coordinate's error, `6e-8`, is no part of the distance
/// (t2 1222xE).
#[test]
fn a_rise_late_in_a_stretch_barely_within_the_tolerance_is_found() {
    let q = 1e-5;
    let r = Length::from_mm(1.0);
    let res = Resolution::new(Length::from_mm(q)).unwrap();
    let over = Extent1d::new(0.0, 1.0).unwrap();
    // 0.99999 + 0.0000066 at the most: within the tolerance, by a third of what was left.
    let within = 1e-6 / (fmath::powi(0.9, 8) * 0.16 * 0.1);
    for (bump, lies) in [(1.5, false), (0.0, true), (within, true)] {
        for (flip, up) in [(false, 0.0), (true, 0.0), (false, FAR_UP), (true, FAR_UP)] {
            let frame = Frame::from_axes(
                Point3::new(0.0, up, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap();
            let cone = Surface::Cone(Cone::new(frame, r, FRAC_PI_4, Sense::Forward).unwrap());
            let c = late_rise(q, bump, flip, up);
            let at = |t: f64| {
                let p = c.point(if flip { 1.0 - t } else { t });
                (p.x - 1.0 - p.z) / (SQRT_2 * q)
            };
            for t in [0.0, 0.5, 1.0] {
                assert!((at(t) - 0.99999).abs() < 1e-9, "{t}: {}", at(t));
            }
            assert_eq!(at(0.9) < 1.0, lies, "{}", at(0.9));
            if bump == 1.5 {
                assert!((at(0.9) - 1.010_321_213_04).abs() < 1e-9);
            }
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let on = curve_on_surface(&c, &over, &cone, &whole(), res, budget, stop).unwrap();
            assert_eq!(!matches!(on, OnSurface::Leaves(_)), lies, "{bump}: {on:?}");
            let hits = intersect_curve(&c, &over, &cone, &whole(), res, budget, stop).unwrap();
            let overlap = hits
                .iter()
                .any(|h| matches!(h, CurveSurfaceHit::Overlap { .. }));
            assert_eq!(overlap, lies, "{bump}: {hits:?}");
        }
    }
}

/// t2's curve beside the world cone `R = 1 + z` (1222xE), a quadratic whose `x` is
/// `1 + t + sqrt(2) q (low + 4 (high - low) (t - 1/2)^2)`: `high q` off the cone at both ends and
/// `low q` in the middle, moving away from the axis all the while.
fn dip(q: f64, high: f64, low: f64, flip: bool) -> Curve {
    // The middle control value of a quadratic from `high` through `low` to `high`.
    let b = [high, 2.0 * low - high, high];
    let mut points: Vec<[f64; 3]> = [0.0, 0.5, 1.0]
        .into_iter()
        .zip(b)
        .map(|(z, b)| [1.0 + z + SQRT_2 * q * b, 0.0, z])
        .collect();
    if flip {
        points.reverse();
    }
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::new(knots, points, None).unwrap(),
    ))
}

/// A curve that comes within the tolerance of a cone and leaves again, its distance from the
/// axis growing all the while, touches the cone once, at its nearest place; one that only
/// comes to `1.0001` of the tolerance does not. From near ends that rise past it between, it is
/// parted there. As a parabola too, beside [`cone`], each way out.
#[test]
fn an_approach_between_two_far_places_is_a_touch() {
    let q = 1e-5;
    let r = Length::from_mm(1.0);
    let world = Surface::Cone(Cone::new(Frame::WORLD, r, FRAC_PI_4, Sense::Forward).unwrap());
    let touches = |c: &Curve, lo: f64, hi: f64, s: &Surface, tol: f64| {
        let res = Resolution::new(Length::from_mm(tol)).unwrap();
        let over = Extent1d::new(lo, hi).unwrap();
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let on = curve_on_surface(c, &over, s, &whole(), res, budget, stop).unwrap();
        assert!(matches!(on, OnSurface::Leaves(_)), "{on:?}");
        intersect_curve(c, &over, s, &whole(), res, budget, stop)
            .unwrap()
            .iter()
            .map(|h| match h {
                CurveSurfaceHit::Point { t, contact, .. } => (*t, *contact),
                CurveSurfaceHit::Overlap { .. } => panic!("{h:?}"),
            })
            .collect::<Vec<_>>()
    };
    for flip in [false, true] {
        for (high, low, found) in [
            (1.05, 0.95, true),
            (1.0001, 0.9999, true),
            (3.0, 0.2, true),
            (1.05, 1.0001, false),
        ] {
            let c = dip(q, high, low, flip);
            let off = |t: f64| {
                let p = c.point(t);
                (p.x - 1.0 - p.z) / (SQRT_2 * q)
            };
            for (t, want) in [(0.0, high), (0.5, low), (1.0, high)] {
                assert!((off(t) - want).abs() < 1e-9, "{t}: {}", off(t));
            }
            let hits = touches(&c, 0.0, 1.0, &world, q);
            if found {
                let [(t, Contact::Tangent)] = hits.as_slice() else {
                    panic!("{high} {low}: {hits:?}");
                };
                // Where it dips deep the cone's equation turns too, by the nearest place.
                assert!((t - 0.5).abs() < 1e-2, "{t}");
                assert!(off(*t) < low * 1.01, "{t}: {}", off(*t));
            } else {
                assert!(hits.is_empty(), "{high} {low}: {hits:?}");
            }
        }
        // Near at both ends and `1.05 q` between: a hit at each.
        let hits = touches(&dip(q, 0.95, 1.05, flip), 0.0, 1.0, &world, q);
        assert_eq!(hits.len(), 2, "{hits:?}");
    }
    // `side rise (1 - s^2)` off the wall, from `s = 1/2` to `1.4`: far at both ends for a
    // tolerance of half the rise, and through the wall once.
    for side in [1.0, -1.0] {
        let (c, a) = grazing(ZONE, side);
        let ways = touches(&c, 0.5 * a, 1.4 * a, &cone(), 0.5 * ZONE);
        assert_eq!(ways.len(), 1, "{ways:?}");
        assert_eq!(ways.first().map(|w| w.1), Some(Contact::Crossing));
    }
}

/// A crossing at any but a grazing angle is told by its slope, and no cell is read; a touch is
/// not.
#[test]
fn a_crossing_is_told_by_its_slope() {
    let whole = Extent1d::new(-4.0, 4.0).unwrap();
    for (s, at) in [
        (cone(), Point3::new(5.01, 0.0, 5.0)),
        (ring_torus(), Point3::new(40.0, 0.0, 0.0)),
    ] {
        let target = Target::of(&s).unwrap();
        for (along, told) in [
            (Vec3::new(1.0, 0.2, 0.1), true),
            (Vec3::new(1.0, 0.0, 0.999), matches!(s, Surface::Torus(_))),
            (Vec3::new(0.0, 1.0, 0.0), false),
        ] {
            let line = Curve::Line(Line::new(at, along).unwrap());
            let path = Path::of(&line, &whole).unwrap();
            let bends = path.bends(&target);
            for up in [false, true] {
                assert_eq!(
                    bends.moves_off(&line, &target, 0.0, up, ZONE),
                    told,
                    "{along:?}"
                );
            }
        }
    }
}

/// A straight curve as a cubic with its middle points where a line's are.
fn straight(from: Point3, to: Point3) -> Curve {
    let points = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0]
        .map(|t| from + (to - from) * t)
        .map(|p| [p.x, p.y, p.z])
        .to_vec();
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::new(knots, points, None).unwrap(),
    ))
}

/// A line beside or through a cone has its signed distance least at one place, where it is
/// looked for; and none where it runs no steeper from the axis than the wall.
#[test]
fn a_line_is_farthest_into_a_cone_at_one_place() {
    let (mut some, mut none, mut apex) = (0, 0, 0);
    for i in 0..400 {
        let x = f64::from(i);
        let k = 2.5 * fmath::sin(0.37 * x);
        let shape = Shape::Cone { r: 0.8, k, dz: 1.0 };
        let axes = Axes::new(&Frame::WORLD, Sense::Forward);
        let target = Target { axes, shape };
        let at = Point3::new(
            2.0 * fmath::sin(1.7 * x),
            2.0 * fmath::cos(2.3 * x),
            3.0 * fmath::sin(0.9 * x),
        );
        let along = Vec3::new(
            fmath::cos(3.1 * x),
            fmath::sin(1.3 * x),
            1.5 * fmath::cos(0.7 * x),
        );
        let c = Curve::Line(Line::new(at, along).unwrap());
        let signed = |t: f64| {
            let (x, y, z) = target.axes.local(c.point(t));
            let d = target.distance((x, y, z));
            if fmath::hypot(x, y) < 0.8 + k * z {
                -d
            } else {
                d
            }
        };
        // Within a tolerance of its own distance there and not of less.
        let found = |tol: f64| super::line::lowest(&c, &target, [-1e9, 1e9], tol).unwrap();
        let ts = (0..=8000).map(|j| f64::from(j) * 0.01 - 40.0);
        let (best, at) = ts
            .map(|t| (signed(t), t))
            .fold((f64::INFINITY, 0.0), |a, b| if b.0 < a.0 { b } else { a });
        let Some(low) = found(1.0) else {
            assert!(at.abs() > 39.9, "{i}: {best} at {at}");
            none += 1;
            continue;
        };
        if low.t.abs() < 39.0 {
            assert!(signed(low.t) <= best + 1e-12, "{i}: {} at {at}", low.t);
            assert!(
                best - signed(low.t) < 1e-3 && (low.t - at).abs() < 1.0,
                "{i}"
            );
            let d = signed(low.t).abs();
            assert_eq!(
                found(d * (1.0 + 1e-9) + 1e-12).unwrap().near,
                Some(true),
                "{i}"
            );
            if d > 1e-3 {
                assert_eq!(found(d * (1.0 - 1e-9)).unwrap().near, Some(false), "{i}");
            }
            some += 1;
            let (_, _, z) = target.axes.local(c.point(low.t));
            apex += i32::from(0.8 + k * z < 0.0);
        }
    }
    assert!(some > 100 && none > 50 && apex > 5, "{some} {none} {apex}");
}

/// Lines along a cone's axis, and one a rounding off it, pass the tolerance once by the apex: no
/// place there shows a sign of the squared equation, and they meet the cone at its apex alone.
/// As a line and as a cubic, both ways.
#[test]
fn a_line_along_the_axis_meets_a_cone_at_its_apex() {
    let q = 1e-5;
    let res = Resolution::new(Length::from_mm(q)).unwrap();
    let r = Length::from_mm(5.0);
    let cone = Surface::Cone(Cone::new(Frame::WORLD, r, FRAC_PI_4, Sense::Forward).unwrap());
    for off in [0.0, 4e-16] {
        for (from, to) in [(-5.0, 0.0), (0.0, -5.0), (-9.0, 3.0), (3.0, -9.0)] {
            let [a, b] = [from, to].map(|z| Point3::new(off, 0.0, z));
            let over = Extent1d::new(0.0, 1.0).unwrap();
            for c in [Curve::Line(Line::new(a, b - a).unwrap()), straight(a, b)] {
                let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                let hits = intersect_curve(&c, &over, &cone, &whole_up(), res, budget, stop);
                let hits = hits.unwrap_or_else(|e| panic!("{off} {from} {to} {c:?}: {e:?}"));
                let [CurveSurfaceHit::Point { point, .. }] = hits.as_slice() else {
                    panic!("{off} {from} {to}: {hits:?}");
                };
                assert!((point.z + 5.0).abs() < 1.5 * q, "{point:?}");
            }
        }
    }
}

/// Every height of a cone's nappe above its apex at z = -5.
fn whole_up() -> Extent2d {
    Extent2d::from_intervals(
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(-5.0, 100.0).unwrap(),
    )
}

/// A line that passes a cone's wall, or its apex, with both ends far: a touch at its nearest place
/// up to the tolerance, nothing past it.
#[test]
fn a_line_that_passes_a_cone_within_the_tolerance_touches_it() {
    let q = 1e-5;
    let res = Resolution::new(Length::from_mm(q)).unwrap();
    let r = Length::from_mm(5.0);
    let cone = Surface::Cone(Cone::new(Frame::WORLD, r, FRAC_PI_4, Sense::Forward).unwrap());
    for (off, touches) in [(0.3, true), (0.999, true), (1.001, false), (3.0, false)] {
        // Beside the wall at z = 0, level; and across the axis below the apex, leaning.
        let beside = (
            Point3::new(5.0 + SQRT_2 * off * q, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        );
        let below = (
            Point3::new(0.0, 0.0, -5.0) + Vec3::new(-0.6, 0.0, -0.8) * (off * q),
            Vec3::new(0.8, 0.0, -0.6),
        );
        for (at, along) in [beside, below] {
            let (from, to) = (at - along * 0.7, at + along);
            let over = Extent1d::new(-0.7, 1.0).unwrap();
            let c = Curve::Line(Line::new(at, along).unwrap());
            assert!((c.point(1.0) - to).length() < 1e-12 && (from - to).length() > 1.0);
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let hits = intersect_curve(&c, &over, &cone, &whole_up(), res, budget, stop).unwrap();
            if touches {
                let [CurveSurfaceHit::Point { t, contact, .. }] = hits.as_slice() else {
                    panic!("{off} {along:?}: {hits:?}");
                };
                assert_eq!(*contact, Contact::Tangent, "{off} {along:?}");
                assert!(t.abs() < 1e-9, "{off} {along:?}: {t}");
            } else {
                assert!(hits.is_empty(), "{off} {along:?}: {hits:?}");
            }
        }
    }
}

/// Lines past the rim of a thin torus of a large radius: the tolerance is told there, where the
/// square of the radius' square rounds by a thousand times as much.
#[test]
fn a_line_past_a_large_thin_torus_is_decided() {
    let mm = Length::from_mm;
    let q = 1e-5;
    let res = Resolution::new(mm(q)).unwrap();
    let of = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let all = Extent2d::from_intervals(of(0.0, 1.0), of(0.0, 1.0));
    for big in [1e3, 1e6] {
        let torus = Torus::new(Frame::WORLD, mm(big), mm(0.01), Sense::Forward).unwrap();
        let torus = Surface::Torus(torus);
        for along in [
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::new(0.0, 0.8, -0.6),
        ] {
            for (off, hit) in [
                (-0.01, vec![Contact::Crossing; 2]),
                (0.0, vec![Contact::Tangent]),
                (0.9 * q, vec![Contact::Tangent]),
                (1.1 * q, vec![]),
            ] {
                let at = Point3::new(big + 0.01 + off, 0.0, 0.0);
                let line = Curve::Line(Line::new(at, along).unwrap());
                let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                let read = intersect_curve(&line, &of(-0.5, 0.7), &torus, &all, res, budget, stop);
                let read = read.unwrap_or_else(|e| panic!("{big} {along:?} {off}: {e:?}"));
                let kinds: Vec<Contact> = read
                    .iter()
                    .map(|h| match h {
                        CurveSurfaceHit::Point { contact, .. } => *contact,
                        CurveSurfaceHit::Overlap { .. } => panic!("{h:?}"),
                    })
                    .collect();
                assert_eq!(kinds, hit, "{big} {along:?} {off}");
                // Each stands on the wall, or at its nearest place: not where the rounded equation
                // is zero, 1e-3 off.
                for h in &read {
                    let CurveSurfaceHit::Point { point, .. } = h else {
                        panic!("{h:?}")
                    };
                    let out = fmath::hypot(point.x, point.y) - big;
                    let d = (fmath::hypot(out, point.z) - 0.01).abs();
                    assert!(d <= q, "{big} {along:?} {off}: {d}");
                }
            }
        }
    }
}

/// Curves on a cone, a torus and beside them at the tolerance itself are read without trouble,
/// up to and through the apex, in few cells: a ruling to the apex, one through it onto the far
/// nappe's side, a rim, and a rim a thousandth inside the tolerance.
#[test]
fn curves_on_the_surface_and_at_the_tolerance_are_settled_in_few_cells() {
    let near = |c: &Curve, over: [f64; 2], s: &Surface, cells: u64| {
        let target = Target::of(s).unwrap();
        let strips = strips(c, over[0], over[1], &target);
        let (budget, stop) = (&mut Budget::new(cells), &Stop::new());
        super::stray(c, &target, &strips, over, ZONE, budget, stop)
    };
    let cone = cone();
    let apex = Point3::new(0.0, 0.0, -0.01);
    let ruling = Curve::Line(Line::new(apex, Vec3::new(1.0, 0.0, 1.0)).unwrap());
    assert_eq!(near(&ruling, [0.0, 100.0], &cone, 24), Ok(None));
    assert_eq!(near(&ruling, [-0.5 * ZONE, 100.0], &cone, 64), Ok(None));
    let past = near(&ruling, [-3.0 * ZONE, 100.0], &cone, 64).unwrap();
    assert!(past.is_some_and(|t| t < -0.9 * ZONE), "{past:?}");
    let ring = |r: f64, z: f64| {
        let frame = Frame::from_axes(
            Point3::new(0.0, 0.0, z),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    };
    let torus = ring_torus();
    for off in [0.0, 0.5 * ZONE, -0.5 * ZONE, 0.999 * ZONE, -0.999 * ZONE] {
        let rim = ring(50.01 + off * SQRT_2, 50.0);
        assert_eq!(near(&rim, [0.3, 0.3 + TAU], &cone, 32), Ok(None), "{off}");
        let equator = ring(40.0 + off, 0.0);
        assert_eq!(
            near(&equator, [0.3, 0.3 + TAU], &torus, 32),
            Ok(None),
            "{off}"
        );
    }
    for off in [1.001 * ZONE, -1.001 * ZONE] {
        let rim = ring(50.01 + off * SQRT_2, 50.0);
        assert!(near(&rim, [0.3, 0.3 + TAU], &cone, 32).unwrap().is_some());
        let equator = ring(40.0 + off, 0.0);
        assert!(
            near(&equator, [0.3, 0.3 + TAU], &torus, 32)
                .unwrap()
                .is_some()
        );
    }
}

/// A run over many spans is covered from any stretch's own first span to its last, and a stretch
/// off the ends, or over a gap, is not. The short cut by the ends counts what they may be off.
#[test]
fn a_stretch_takes_the_spans_it_runs_over() {
    let target = Target::of(&cone()).unwrap();
    let (c, a) = grazing(0.95 * ZONE, 1.0);
    let spans = |from: u32, to: u32| {
        (from..to).flat_map(|i| {
            let mut one = strips(&c, -a, a, &target);
            for s in &mut one {
                s.map = Map::Segment {
                    lo: f64::from(i),
                    hi: f64::from(i + 1),
                };
            }
            one
        })
    };
    let whole: Vec<Strip> = spans(0, 100).collect();
    let taken = |strips: &[Strip], ends: [f64; 2]| {
        super::cover(strips, ends).map(|parts| {
            let first = parts.first().map(|p| p.0.map.t(p.2[0]));
            let last = parts.last().map(|p| p.0.map.t(p.2[1]));
            (parts.len(), first, last)
        })
    };
    for (ends, n) in [([0.0, 100.0], 100), ([41.0, 42.0], 1), ([41.5, 44.25], 4)] {
        let (len, first, last) = taken(&whole, ends).unwrap();
        assert_eq!(len, n, "{ends:?}");
        assert!(first.is_some_and(|t| (t - ends[0]).abs() < 1e-12));
        assert!(last.is_some_and(|t| (t - ends[1]).abs() < 1e-12));
    }
    assert!(taken(&whole, [-0.5, 3.0]).is_none() && taken(&whole, [99.5, 100.5]).is_none());
    let gapped: Vec<Strip> = spans(0, 7).chain(spans(8, 20)).collect();
    assert!(taken(&gapped, [6.5, 8.5]).is_none() && taken(&gapped, [8.5, 9.5]).is_some());

    let at = |distance: f64| Event {
        t: 1.0,
        kind: Kind::End,
        distance,
        near: true,
    };
    let still = Pace {
        speed: 0.0,
        rounding: 1e-12,
    };
    assert!(still.farthest(&at(ZONE), &at(ZONE), 1.0) > ZONE);
    assert!(still.farthest(&at(ZONE), &at(ZONE - 3e-12), 1.0) < ZONE);
}

/// t2's quadratic beside the world cone `R = 1 + z` (1223G), all of it moved `along` along x:
/// its ends stand `948 u / sqrt(2)` off (`u = 2^-26`), its middle `952 u / sqrt(2)`, which is
/// `1.0031` of the tolerance, and the cone's equation has neither root nor turn between.
/// The middle is found from either end, by both readings, also `2^26` out, where one rounding
/// of a world coordinate is as large as what is looked for. With the middle at the ends' height it
/// lies on the cone within the tolerance.
#[test]
fn a_rise_of_a_few_roundings_of_the_world_is_found() {
    let q = 1e-5;
    let u = 1.0 / FAR_UP;
    let res = Resolution::new(Length::from_mm(q)).unwrap();
    let over = Extent1d::new(0.0, 1.0).unwrap();
    for (along, flip, bump, lies) in [0.0, FAR_UP].into_iter().flat_map(|along| {
        [false, true]
            .into_iter()
            .flat_map(move |flip| [(8.0, false), (0.0, true)].map(|(b, l)| (along, flip, b, l)))
    }) {
        let mut points = vec![
            [along + 1.0 + 948.0 * u, 0.0, 0.0],
            [along + 1.5 + (948.0 + bump) * u, 0.0, 0.5],
            [along + 2.0 + 948.0 * u, 0.0, 1.0],
        ];
        let [first, _, last] = points.as_slice() else {
            unreachable!()
        };
        assert_eq!(
            (first[0] - along - 1.0, last[0] - along - 2.0),
            (948.0 * u, 948.0 * u)
        );
        if flip {
            points.reverse();
        }
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let c = Curve::Nurbs(std::sync::Arc::new(
            NurbsCurve::new(knots, points, None).unwrap(),
        ));
        let middle = c.point(0.5);
        let off = (middle.x - along - 1.0 - middle.z) / SQRT_2;
        assert!(
            (off - (948.0 + 0.5 * bump) * u / SQRT_2).abs() < 1e-14,
            "{off}"
        );
        assert_eq!(off <= q, lies);
        let frame = Frame::from_axes(
            Point3::new(along, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let r = Length::from_mm(1.0);
        let cone = Surface::Cone(Cone::new(frame, r, FRAC_PI_4, Sense::Forward).unwrap());
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let on = curve_on_surface(&c, &over, &cone, &whole(), res, budget, stop).unwrap();
        assert_eq!(
            !matches!(on, OnSurface::Leaves(_)),
            lies,
            "{along} {flip}: {on:?}"
        );
        let hits = intersect_curve(&c, &over, &cone, &whole(), res, budget, stop).unwrap();
        let overlap = |h: &CurveSurfaceHit| matches!(h, CurveSurfaceHit::Overlap { .. });
        assert_eq!(hits.iter().any(overlap), lies, "{along} {flip}: {hits:?}");
    }
}

/// A ruling's parallel is near a millionth inside the tolerance and is found over it; a hair
/// inside, less than its forms tell, it is near or undecided. Also where both are moved `2^26` along y or x.
#[test]
fn a_line_a_hair_over_the_tolerance_is_never_read_as_near() {
    let q = 1e-5;
    for from in [[0.0, 0.0], [0.0, FAR_UP], [FAR_UP, 0.0]] {
        let [ox, oy] = from;
        let frame = Frame::from_axes(
            Point3::new(ox, oy, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let r = Length::from_mm(1.0);
        let cone = Surface::Cone(Cone::new(frame, r, FRAC_PI_4, Sense::Forward).unwrap());
        let target = Target::of(&cone).unwrap();
        for at in [
            1.0 - 1e-3,
            1.0 - 1e-6,
            1.0 - 1e-9,
            1.0 + 1e-9,
            1.0001,
            1.003,
        ] {
            let at_x = ox + 1.0 + SQRT_2 * q * at;
            // What the coordinate itself holds: `2^26` out, one of its roundings is 1.5e-8.
            let off = (at_x - ox - 1.0) / SQRT_2;
            let line = Line::new(Point3::new(at_x, oy, 0.0), Vec3::new(1.0, 0.0, 1.0));
            let line = Curve::Line(line.unwrap());
            let strips = strips(&line, 0.0, 1.0, &target);
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let read = super::stray(&line, &target, &strips, [0.0, 1.0], q, budget, stop);
            if off <= q * (1.0 - 1e-7) {
                assert_eq!(read, Ok(None), "{from:?} {at}");
            } else if off <= q {
                assert!(!matches!(read, Ok(Some(_))), "{from:?} {at}: {read:?}");
            } else {
                assert!(matches!(read, Ok(Some(_))), "{from:?} {at}: {read:?}");
            }
        }
    }
}

/// `c` over a turn, as `(its points, all of it lies on the surface)`. (A circle about a cone's
/// axis is read by [`intersect_curve`] by the gap of the radii, by `curve_on_surface` square to
/// the wall.)
fn round(c: &Curve, s: &Surface, tol: f64) -> (Vec<Contact>, bool) {
    let (hits, lies) = over_turn(c, s, tol, 0.3, TAU).unwrap();
    (hits.into_iter().map(|h| h.1).collect(), lies)
}

/// `c`'s contacts with `s` from `from` on over `long`, each at its parameter, and whether it lies
/// on it.
fn over_turn(
    c: &Curve,
    s: &Surface,
    tol: f64,
    from: f64,
    long: f64,
) -> Result<(Vec<(f64, Contact)>, bool), SurfaceError> {
    let res = Resolution::new(Length::from_mm(tol)).unwrap();
    let over = Extent1d::new(from, from + long).unwrap();
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let of = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let all = match s {
        Surface::Torus(_) => Extent2d::from_intervals(of(0.0, 1.0), of(0.0, 1.0)),
        _ => whole(),
    };
    let hits = intersect_curve(c, &over, s, &all, res, budget, stop)?;
    let on = curve_on_surface(c, &over, s, &all, res, budget, stop)?;
    let contact = |h: &CurveSurfaceHit| match h {
        CurveSurfaceHit::Point { t, contact, .. } => Some((*t, *contact)),
        CurveSurfaceHit::Overlap { .. } => None,
    };
    let lies = !matches!(on, OnSurface::Leaves(_));
    Ok((hits.iter().filter_map(contact).collect(), lies))
}

/// A rod's circle in a torus's equator plane, its farthest place past the rim by the tolerance:
/// one touch up to the threshold for its centre rounded once, the tie with it, and two crossings
/// from the next number on. Either way round, out along x and y; and so too where its nearest
/// place passes the inner rim.
#[test]
fn a_circle_past_a_rim_by_the_tolerance_touches_up_to_one_threshold() {
    let mm = Length::from_mm;
    let (big, small, r, q) = (1.8, 0.6, 0.07, 1e-5);
    let torus = Torus::new(Frame::WORLD, mm(big), mm(small), Sense::Forward).unwrap();
    let torus = Surface::Torus(torus);
    let last = super::circle::rounded([big, small, 0.0, -r, q]);
    // The stored number a boss set the tolerance past the rim has, 1.2e-16 past it exactly.
    assert_eq!(last, 2.33 + q);
    let first = super::circle::rounded([big, -small, 0.0, r, -q]);
    let places = [
        (last, true),
        (last.next_down(), true),
        (last.next_up(), false),
        (first, true),
        (first.next_up(), true),
        (first.next_down(), false),
    ];
    for (m, touches) in places {
        for (x, y) in [(m, 0.0), (-m, 0.0), (0.0, m), (0.0, -m)] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let frame = Frame::from_axes(
                    Point3::new(x, y, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                )
                .unwrap();
                let rim = Curve::Circle(Circle::new(frame, mm(r), sense).unwrap());
                let (hits, _) = round(&rim, &torus, q);
                let want: &[Contact] = if touches {
                    &[Contact::Tangent]
                } else {
                    &[Contact::Crossing; 2]
                };
                assert_eq!(hits, want, "{x:?} {y:?} {sense:?}");
            }
        }
    }
}

/// A circle about a cone's or torus's axis is at one distance from it: at the tolerance, and at
/// the numbers beside, all of it lies on the surface or none does, wherever the two stand.
#[test]
fn a_circle_about_the_axis_is_near_all_round_or_nowhere() {
    let mm = Length::from_mm;
    let q = 1e-5;
    for (o, z) in [
        ([0.0; 3], [0.0, 0.0, 1.0]),
        ([FAR_UP, -3.0, 0.7], [0.0, 0.0, 1.0]),
        ([0.1, 0.2, 0.3], [0.0, 1.0, 0.0]),
    ] {
        let [ox, oy, oz] = o;
        let o = Point3::new(ox, oy, oz);
        let frame = Frame::from_axes(o, Vec3::new(1.0, 0.0, 0.0), Vec3::from(z)).unwrap();
        let cone = Cone::new(frame, mm(1.0), FRAC_PI_4, Sense::Forward).unwrap();
        let torus = Torus::new(frame, mm(3.0), mm(1.0), Sense::Forward).unwrap();
        for (s, r) in [
            (Surface::Cone(cone), 1.0 + SQRT_2 * q),
            (Surface::Torus(torus), 4.0 + q),
        ] {
            for (r, lies) in [
                (r - 1e-3 * q, Some(true)),
                (r.next_down(), None),
                (r, None),
                (r.next_up(), None),
                (r + 1e-3 * q, Some(false)),
            ] {
                let rim = Curve::Circle(Circle::new(frame, mm(r), Sense::Forward).unwrap());
                let (hits, on) = round(&rim, &s, q);
                assert!(hits.is_empty(), "{o:?} {r}: {hits:?}");
                assert!(lies.is_none_or(|lies| lies == on), "{o:?} {r}");
            }
        }
    }
}

/// A circle's centre, normal and radius, by how far past the surface it goes.
type Ring<'a> = dyn Fn(f64) -> (Point3, Vec3, f64) + 'a;

/// The seam of a ball on a cone's axis, `off` larger than the ball inscribed: it goes `off` past
/// the wall at its farthest place on either side. A touch on each up to the tolerance, two
/// crossings past it; to the last bits at it, one of the two or a located Undecided. So too a
/// rod's circle past a torus's rim. Wherever the two stand and however they are turned.
#[test]
fn a_circle_that_reaches_the_tolerance_at_its_farthest_place_is_decided_however_it_stands() {
    let mm = Length::from_mm;
    let q = 1e-5_f64;
    let x = Vec3::new(1.0, 0.0, 0.0);
    for (o, z, x) in [
        ([0.0; 3], Vec3::new(0.0, 0.0, 1.0), x),
        ([3.0, -2.0, 0.7], Vec3::new(0.3, -0.5, 0.8), x),
        ([FAR_UP, 5.0, -FAR_UP], Vec3::new(0.0, 1.0, 0.0), x),
        (
            [0.1, 0.2, 0.3],
            Vec3::new(-0.6, 0.1, 0.2),
            Vec3::new(0.2, 1.0, 0.4),
        ),
    ] {
        let [ox, oy, oz] = o;
        let frame = Frame::new(Point3::new(ox, oy, oz), z, x).unwrap();
        let (fx, fy, fz) = (*frame.x(), *frame.y(), *frame.z());
        let cone = Cone::new(frame, mm(2.0), FRAC_PI_4, Sense::Forward).unwrap();
        let torus = Torus::new(frame, mm(1.8), mm(0.6), Sense::Forward).unwrap();
        // The ball's seam in the plane of `x` and the axis, and the rod's rim square to it.
        let seam = |off: f64| (frame.origin() + fz * 5.0, fy, 7.0 / SQRT_2 + off);
        let rim = |off: f64| {
            (
                frame.origin() + (fx * 0.6 + fy * 0.8) * (2.33 + off),
                fz,
                0.07,
            )
        };
        // The rim of a boss square to the cone's axis.
        let foot = |off: f64| {
            (
                frame.origin() + (fx * 0.8 - fy * 0.6) * (1.93 + SQRT_2 * off),
                fz,
                0.07,
            )
        };
        let ways: [(Surface, &Ring<'_>, usize); 3] = [
            (Surface::Cone(cone), &seam, 2),
            (Surface::Cone(cone), &foot, 1),
            (Surface::Torus(torus), &rim, 1),
        ];
        for (s, of, sides) in ways {
            // `2^26` out a stored centre is up to 1.5e-8 off.
            let hair = if o[0] == FAR_UP { 1e-2 * q } else { 1e-6 * q };
            for (off, touch) in [
                (q - hair, Some(true)),
                (q.next_down(), None),
                (q, None),
                (q.next_up(), None),
                (q + hair, Some(false)),
            ] {
                let (at, normal, r) = of(off);
                let place = Frame::new(at, normal, fx).unwrap();
                let c = Curve::Circle(Circle::new(place, mm(r), Sense::Forward).unwrap());
                let read = over_turn(&c, &s, q, 0.3, TAU);
                if touch.is_none() && matches!(read, Err(SurfaceError::Undecided { .. })) {
                    continue;
                }
                let hits = read.unwrap().0;
                let right = |t: f64| (c.point(t) - at).dot(fx) > 0.0;
                for side in [true, false].into_iter().take(sides) {
                    let here: Vec<Contact> = hits
                        .iter()
                        .filter(|(t, _)| sides == 1 || right(*t) == side)
                        .map(|(_, contact)| *contact)
                        .collect();
                    let touches = here == [Contact::Tangent];
                    let crosses = here == [Contact::Crossing; 2];
                    // At the tolerance each side is one or the other, by itself.
                    assert!(touches || crosses, "{o:?} {off:e}: {hits:?}");
                    if let Some(touch) = touch {
                        assert_eq!(touches, touch, "{o:?} {off:e}: {hits:?}");
                    }
                }
            }
        }
    }
}

/// A circle about a point of the ring a torus's tube runs round, of the tube's own radius, leaning
/// against the tube's section (t2 1230H): both ends of a half turn and the turn of the equation
/// between are within the tolerance, and it goes `1.04 tol` in beyond that turn. Its centre is on
/// the ring, but the ring's point nearest a place of it is another, so its centre bounds nothing.
#[test]
fn a_circle_leaning_in_a_tube_is_parted_where_it_leaves_the_wall() {
    let mm = Length::from_mm;
    let q = 1e-5;
    let torus = Torus::new(Frame::WORLD, mm(2.0), mm(1.0), Sense::Forward).unwrap();
    let torus = Surface::Torus(torus);
    let s = 1.94e-5_f64.sqrt();
    let c = (1.0 - s * s).sqrt();
    let out = Vec3::new(1.0, 0.0, 0.0);
    let at = Frame::new(Point3::new(2.0, 0.0, 0.0), Vec3::new(0.0, -c, s), out).unwrap();
    for sense in [Sense::Forward, Sense::Reversed] {
        let ring = Circle::new(at, mm(1.0), sense).unwrap();
        let far = ring.point(fmath::acos(3.0_f64.sqrt() - 2.0));
        let gap = 1.0 - fmath::hypot(fmath::hypot(far.x, far.y) - 2.0, far.z);
        assert!((gap / q - 1.0396).abs() < 1e-3, "{gap:e}");
        for (long, least) in [(PI, 2), (TAU, 2)] {
            let (hits, lies) = over_turn(&Curve::Circle(ring), &torus, q, 0.0, long).unwrap();
            assert!(!lies, "{sense:?} {long}");
            assert!(hits.len() >= least, "{sense:?} {long}: {hits:?}");
        }
    }
}

/// An oblique cylinder is not turned about its axis: a circle square to it with its centre on it
/// crosses the wall like any other (t2 1233A). The unit circle extruded along (1, 0, 1), and the
/// one at z = 1 about the axis: `(x - 1)^2 + y^2 = 1` meets it at `cos t = 1/2` alone. Either way
/// round, and wherever the turn is begun, at a crossing too.
#[test]
fn a_circle_square_to_an_oblique_cylinders_axis_crosses_it() {
    let mm = Length::from_mm;
    let turn = Extent1d::new(0.0, TAU).unwrap();
    let rod = Circle::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
    let up = Extent1d::new(0.0, 2.0).unwrap();
    let along = Vec3::new(1.0, 0.0, 1.0);
    let wall = Extrusion::new(&Curve::Circle(rod), turn, along, up).unwrap();
    let (u, v) = (wall.range(), wall.v_range());
    let all = Extent2d::from_intervals(u, v);
    let wall = Surface::Procedural(std::sync::Arc::new(Procedural::new(wall).unwrap()));
    let x = Vec3::new(1.0, 0.0, 0.0);
    let at = Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    for sense in [Sense::Forward, Sense::Reversed] {
        let c = Curve::Circle(Circle::new(at, mm(1.0), sense).unwrap());
        for from in [0.0, 1.0, PI / 3.0, 4.0] {
            let over = Extent1d::new(from, from + TAU).unwrap();
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let hits = intersect_curve(&c, &over, &wall, &all, res, budget, stop).unwrap();
            let mut ts = Vec::new();
            for h in &hits {
                match h {
                    CurveSurfaceHit::Point {
                        t,
                        contact: Contact::Crossing,
                        ..
                    } => ts.push(t.rem_euclid(TAU)),
                    h => panic!("{sense:?} {from}: {h:?}"),
                }
            }
            ts.sort_by(f64::total_cmp);
            assert_eq!(ts.len(), 2, "{sense:?} {from}: {hits:?}");
            for (t, want) in ts.iter().zip([PI / 3.0, 5.0 * PI / 3.0]) {
                assert!((t - want).abs() < 1e-12, "{sense:?} {from}: {t}");
            }
            let on = curve_on_surface(&c, &over, &wall, &all, res, budget, stop).unwrap();
            assert!(matches!(on, OnSurface::Leaves(_)), "{sense:?} {from}");
        }
    }
}

/// A tube's section circle a rounding off the tube's middle, off the plane through the axis, or
/// leaning from it: where its distance turns is not told, and no stretch of it is taken as near
/// that a rounding could take past the tolerance (t2 1233A). A thousandth of the tolerance either
/// side is decided.
#[test]
fn a_circle_a_rounding_off_a_plane_through_the_axis_is_near_only_with_its_departure() {
    let mm = Length::from_mm;
    let q = 1e-5;
    let torus = Torus::new(Frame::WORLD, mm(2.0), mm(1.0), Sense::Forward).unwrap();
    let torus = Surface::Torus(torus);
    let target = Target::of(&torus).unwrap();
    let x = Vec3::new(1.0, 0.0, 0.0);
    let (bit, tiny) = (2.0_f64.next_up(), f64::EPSILON);
    for (centre, normal) in [
        ([2.0, 0.0], [0.0, 1.0, 0.0]),
        ([bit, 0.0], [0.0, 1.0, 0.0]),
        ([2.0, tiny], [0.0, 1.0, 0.0]),
        ([2.0, 0.0], [0.0, 1.0, tiny]),
        ([bit, -tiny], [0.0, 1.0, -tiny]),
    ] {
        let [cx, cy] = centre;
        let at = Frame::new(Point3::new(cx, cy, 0.0), Vec3::from(normal), x).unwrap();
        let ring = |r: f64| Curve::Circle(Circle::new(at, mm(r), Sense::Forward).unwrap());
        for (r, lies) in [(1.0 + 0.999 * q, true), (1.0 + 1.001 * q, false)] {
            let read = over_turn(&ring(r), &torus, q, 0.3, TAU).unwrap();
            assert_eq!(read.1, lies, "{centre:?} {normal:?} {r}");
            assert!(read.0.is_empty(), "{read:?}");
        }
        // How far it goes, exactly: `r - 1` beside what the centre and the lean add.
        let off = (cx - 2.0) + cy.abs() + normal[2].abs();
        let mut r = 1.0 + q - 64.0 * tiny;
        let mut skipped = 0;
        while r < 1.0 + q + 64.0 * tiny {
            let c = ring(r);
            let turns = super::circle::Turns::of(&c, &target, q).unwrap();
            let [a, b] = [0.3, 1.4].map(|t| Event::new(&c, &target, t, Kind::Probe, q));
            if turns.falls(&c, &target, [&a, &b], b.t, q, 0.0) {
                skipped += 1;
                assert!((r - 1.0) + off <= q, "{centre:?} {normal:?} {r}");
            }
            r = r.next_up();
        }
        assert!(skipped > 0, "{centre:?} {normal:?}");
    }
}

/// The seam of a ball set into a cone, a little past the wall: the touch is reported where the seam is
/// farthest past it, square to the wall, not at the turn of the equation, 2e-6 beside.
#[test]
fn a_seam_past_a_wall_touches_where_it_is_farthest() {
    let mm = Length::from_mm;
    let q = 1e-5;
    let cone = Cone::new(Frame::WORLD, mm(2.0), FRAC_PI_4, Sense::Forward).unwrap();
    let y = Vec3::new(0.0, 1.0, 0.0);
    let at = Frame::new(Point3::new(0.0, 0.0, 5.0), y, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let seam = Circle::new(at, mm(7.0 / SQRT_2 + 0.9 * q), Sense::Forward).unwrap();
    let hits = intersect_curve(
        &Curve::Circle(seam),
        &Extent1d::new(0.3, 0.3 + TAU).unwrap(),
        &Surface::Cone(cone),
        &whole(),
        Resolution::new(mm(q)).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let ts: Vec<f64> = hits
        .iter()
        .map(|h| match h {
            CurveSurfaceHit::Point {
                t,
                contact: Contact::Tangent,
                ..
            } => *t,
            h => panic!("{h:?}"),
        })
        .collect();
    assert_eq!(ts.len(), 2, "{ts:?}");
    for (t, want) in ts.iter().zip([FRAC_PI_4, 3.0 * FRAC_PI_4]) {
        assert!((t - want).abs() < 1e-14, "{t}");
    }
}

/// Circles in planes through the axis that pass it, inside a cone and through a torus's hole: every
/// part of each that is within the tolerance, by 20,000 places of it, is a contact, and there is no
/// other. The distance has a ridge at the axis; no cell is read there.
#[test]
fn a_circle_over_the_axis_meets_a_wall_where_its_places_are_near() {
    let mm = Length::from_mm;
    let q = 1e-2;
    let cone = Cone::new(Frame::WORLD, mm(2.0), FRAC_PI_4, Sense::Forward).unwrap();
    let torus = Torus::new(Frame::WORLD, mm(3.0), mm(1.0), Sense::Forward).unwrap();
    let (mut over, mut met) = (0, 0);
    for surface in [Surface::Cone(cone), Surface::Torus(torus)] {
        let target = Target::of(&surface).unwrap();
        for i in 0..240 {
            let x = f64::from(i);
            let s = 0.9 * fmath::sin(1.7 * x);
            let (z, reach) = if matches!(target.shape, Shape::Cone { .. }) {
                // Its centre `(z + 2 - |s|) / sqrt(2)` from the nearer wall.
                (6.0, (8.0 - s.abs()) / SQRT_2)
            } else {
                let z = 1.5 * fmath::sin(0.9 * x);
                (z, fmath::hypot(3.0 - s.abs(), z) - 1.0)
            };
            // From well short of the surface to well past it, most of them about the tolerance.
            let r = reach + q * 3.0 * fmath::sin(2.3 * x);
            let turn = 0.37 * x;
            let out = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
            let normal = Vec3::new(-fmath::sin(turn), fmath::cos(turn), 0.0);
            let from = out * fmath::cos(x) + Vec3::new(0.0, 0.0, fmath::sin(x));
            let at = Frame::new(
                Point3::ORIGIN + out * s + Vec3::new(0.0, 0.0, z),
                normal,
                from,
            );
            let c = Curve::Circle(Circle::new(at.unwrap(), mm(r), Sense::Forward).unwrap());
            let n = 20_000_u32;
            let t = |k: u32| 0.3 + TAU * f64::from(k % n) / f64::from(n);
            let far: Vec<f64> = (0..n)
                .map(|k| target.distance(target.axes.local(c.point(t(k)))))
                .collect();
            let turns = super::circle::Turns::of(&c, &target, q).unwrap();
            let Some(axis) = turns.axis_place([0.3, 0.3 + TAU]) else {
                continue;
            };
            assert!(target.axes.local(c.point(axis)).0.abs() < 1e-12);
            let cone = matches!(target.shape, Shape::Cone { .. });
            over += i32::from(cone && turns.over_axis(&target, [axis - 0.1, axis + 0.1]));
            // One at the tolerance to the places' own spacing is not told by them.
            let place = |k: u32| far[usize::try_from(k % n).unwrap()];
            let tied = (0..n).any(|k| {
                let (a, b, c) = (place(k + n - 1), place(k), place(k + 1));
                (b <= a && b <= c || b >= a && b >= c) && (b - q).abs() < 1e-5
            });
            if tied {
                continue;
            }
            let runs: Vec<f64> = (0..n)
                .filter(|&k| place(k) <= q && place(k + n - 1) > q)
                .map(t)
                .collect();
            let hits = over_turn(&c, &surface, q, 0.3, TAU).unwrap().0;
            // The run a contact is in, the last one round the start.
            let of = |hit: f64| {
                let before = runs.iter().rposition(|&from| from <= hit + 1e-9);
                before.unwrap_or_else(|| runs.len().wrapping_sub(1))
            };
            let mut seen: Vec<usize> = hits.iter().map(|h| of(h.0)).collect();
            seen.sort_unstable();
            seen.dedup();
            assert_eq!(seen, (0..runs.len()).collect::<Vec<_>>(), "{i}: {hits:?}");
            for (hit, _) in &hits {
                let d = target.distance(target.axes.local(c.point(*hit)));
                assert!(d <= q, "{i}: {hit} at {d}");
            }
            met += runs.len();
        }
    }
    assert!(over > 100 && met > 300, "{over} {met}");
}

/// The contacts of a circle with the torus of radii `big` and `small` about z, over `over`, an end where
/// `apart` known to be apart from it; each in the extent asked and within the tolerance of the wall, by
/// the hit's own parameter.
fn on_torus(
    [big, small]: [f64; 2],
    circle: &Curve,
    over: [f64; 2],
    apart: [bool; 2],
    back: Sense,
) -> Result<Vec<(f64, Contact)>, SurfaceError> {
    let (mm, q) = (Length::from_mm, 1e-5);
    let of = |[a, b]: [f64; 2]| Extent1d::new(a, b).unwrap();
    let torus = Torus::new(Frame::WORLD, mm(big), mm(small), back).unwrap();
    let hits = super::super::intersect_curve_apart(
        circle,
        &of(over),
        &Surface::Torus(torus),
        &Extent2d::from_intervals(of([0.0, 1.0]), of([0.0, 1.0])),
        Resolution::new(mm(q)).unwrap(),
        apart,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .inspect_err(|e| {
        let SurfaceError::Undecided { t } = e else {
            panic!("{big} {circle:?} {over:?}: {e:?}")
        };
        assert!(over[0] <= *t && *t <= over[1], "{over:?}: {t}");
    })?;
    let told = hits.iter().map(|h| {
        let CurveSurfaceHit::Point { t, contact, .. } = h else {
            panic!("{big} {circle:?}: {h:?}")
        };
        let p = circle.point(*t);
        let d = fmath::hypot(fmath::hypot(p.x, p.y) - big, p.z) - small;
        assert!(
            over[0] <= *t && *t <= over[1],
            "{big} {circle:?} {over:?}: {t}"
        );
        assert!(d.abs() <= q, "{big} {circle:?} {over:?}: {t} at {d}");
        (*t, *contact)
    });
    Ok(told.collect())
}

/// The contacts of a circle with the torus of tube 0.01 about z, `big` from it, from `lo` over `long`.
fn on_thin(big: f64, circle: &Curve, [lo, long]: [f64; 2], back: Sense) -> Vec<(f64, Contact)> {
    on_torus([big, 0.01], circle, [lo, lo + long], [false; 2], back)
        .unwrap_or_else(|e| panic!("{big} {circle:?}: {e:?}"))
}

/// A circle that passes a torus's wall once in an arc whose parameters stand far from nothing, where two
/// neighbouring ones are up to a thousandth of a turn apart: the parameter given is in the arc and its place
/// within the tolerance, or the place is undecided (t2, 1241Q: at `2^42` the nearest stands 4e-4 off). Either
/// way round, before nothing and after it; the crossing by the arc's start, its middle and its end; and
/// no answer of none.
#[test]
fn a_crossing_is_given_only_where_a_parameter_of_the_arc_reaches_it() {
    let mm = Length::from_mm;
    let mut told = [0; 2];
    let mut size = 0.5;
    for k in 0..=44 {
        size *= 2.0;
        for (sign, sense) in [
            (1.0, Sense::Forward),
            (1.0, Sense::Reversed),
            (-1.0, Sense::Forward),
            (-1.0, Sense::Reversed),
        ] {
            let t0 = sign * size;
            for before in [0.0, 1.0 / 32.0, 1.0 / 16.0 - 1.0 / 1024.0] {
                // The place's angle about the circle's centre from X towards Z is `lean +- t`, and the wall is
                // at 120 degrees: half a step past a parameter of the arc, at `2^42`.
                let way = sense.sign();
                let from = 2.0 * FRAC_PI_3 - way * (before + 1.0 / 2048.0);
                let lean = from - way * fmath::atan2(fmath::sin(t0), fmath::cos(t0));
                let first = Vec3::new(fmath::cos(lean), 0.0, fmath::sin(lean));
                let normal = Vec3::new(0.0, -1.0, 0.0);
                let frame = Frame::new(Point3::new(11.0, 0.0, 0.0), normal, first).unwrap();
                let circle = Curve::Circle(Circle::new(frame, mm(1.0), sense).unwrap());
                let over = [t0, t0 + 1.0 / 16.0];
                let at = format!("2^{k} {sign} {sense:?} {before}");
                match on_torus([10.0, 1.0], &circle, over, [false; 2], Sense::Forward) {
                    Ok(hits) => {
                        assert_eq!(hits.len(), 1, "{at}: {hits:?}");
                        assert_eq!(hits[0].1, Contact::Crossing, "{at}");
                        told[0] += 1;
                    }
                    Err(e) => {
                        assert!(k > 30, "{at}: {e:?}");
                        told[1] += 1;
                    }
                }
                if (k, sign, sense, before) == (42, 1.0, Sense::Forward, 0.0) {
                    let read = on_torus([10.0, 1.0], &circle, over, [false; 2], Sense::Forward);
                    assert!(
                        matches!(read, Err(SurfaceError::Undecided { .. })),
                        "{at}: {read:?}"
                    );
                }
            }
        }
    }
    assert!(told[0] >= 31 * 12 && told[1] > 0, "{told:?}");
}

/// The circles of [`a_circle_across_a_large_thin_torus_crosses_its_wall`] on tori so large that the rounding of a
/// place's distance may reach the tolerance, and the equation has no root in the tube: each contact is found
/// or a place is undecided, never none where one is due. Whole, and in short arcs with an end near the wall that
/// the caller knows to be apart from it.
#[test]
fn a_circle_across_a_torus_past_the_rounding_is_met_or_undecided() {
    let mm = Length::from_mm;
    let r = 0.01;
    let mut met = 0;
    for big in [1.0, 1e3, 1e6, 1e8, 1e9, 1e10] {
        for d in [0.01, 0.008, 0.014, -0.008] {
            for sense in [Sense::Forward, Sense::Reversed] {
                for normal in [Vec3::new(0.0, -1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)] {
                    let centre = Point3::new(big + d, 0.0, 0.0);
                    let frame = Frame::new(centre, normal, Vec3::new(1.0, 0.0, 0.0)).unwrap();
                    let circle = Curve::Circle(Circle::new(frame, mm(r), sense).unwrap());
                    let d = centre.x - big;
                    let level = normal.z != 0.0;
                    // Level, on a torus this large; at 1 the bend of the tube's middle moves it by 1e-2.
                    let want = if level {
                        fmath::acos((r.copysign(d) - d) / r)
                    } else {
                        fmath::acos(-d / (2.0 * r))
                    };
                    let bend = if level { r / big } else { 0.0 };
                    let near = 1e-9 + 2.0 * bend + 256.0 * f64::EPSILON * big / r;
                    let at = format!("{big} {d} {sense:?} level {level}");
                    let mut see = |over: [f64; 2], apart: [bool; 2], due: &[f64]| {
                        let hits = match on_torus([big, r], &circle, over, apart, Sense::Forward) {
                            Ok(hits) => hits,
                            Err(e) => {
                                assert!(big > 1e6, "{at} {over:?} {apart:?}: {e:?}");
                                return;
                            }
                        };
                        assert_eq!(hits.len(), due.len(), "{at} {over:?} {apart:?}: {hits:?}");
                        for want in due {
                            let found = hits.iter().any(|h| (h.0 - want).abs() < near);
                            assert!(found, "{at} {over:?} {apart:?}: {want} {hits:?}");
                        }
                        met += 1;
                    };
                    see([0.0, TAU], [false; 2], &[want, TAU - want]);
                    see([0.3, 0.3 + TAU], [false; 2], &[want, TAU - want]);
                    see([0.1, PI], [false; 2], &[want]);
                    see([want + 0.1, TAU - want - 0.1], [false; 2], &[]);
                    if big == 1.0 && level {
                        continue;
                    }
                    // `5e-4` of a turn is half the tolerance and less, off the wall.
                    let by = 5e-4;
                    see([want - by, want + 0.2], [true, false], &[want]);
                    see([want - 0.2, want + by], [false, true], &[want]);
                    see([want + by, want + 0.2], [true, false], &[]);
                    see([want - 0.2, want - by], [false, true], &[]);
                    see([want - 0.2, want + 0.2], [true, true], &[want]);
                }
            }
        }
    }
    assert!(met > 400, "{met}");
}

/// A circle as large as the tube, across it: in a plane through the axis it passes the wall at the two
/// places `cos t = -d / 2r`, `d` its centre's distance from the tube's middle. Between the places where
/// its distance turns, both far, the equation has no root to tell: it rounds by more than it is worth
/// in the tube (t2, 1237Y: no hit at all). Whole, by parts, either way round, and level too.
#[test]
fn a_circle_across_a_large_thin_torus_crosses_its_wall() {
    let mm = Length::from_mm;
    let r = 0.01;
    let x = Vec3::new(1.0, 0.0, 0.0);
    for big in [1.0, 1e2, 1e3, 1e4, 1e5, 1e6] {
        for d in [0.01, 0.008, 0.014, -0.008] {
            for (sense, normal) in [
                (Sense::Forward, Vec3::new(0.0, -1.0, 0.0)),
                (Sense::Reversed, Vec3::new(0.0, -1.0, 0.0)),
                (Sense::Forward, Vec3::new(0.0, 0.0, 1.0)),
                (Sense::Reversed, Vec3::new(0.0, 0.0, 1.0)),
            ] {
                let centre = Point3::new(big + d, 0.0, 0.0);
                let frame = Frame::new(centre, normal, x).unwrap();
                let circle = Curve::Circle(Circle::new(frame, mm(r), sense).unwrap());
                let d = centre.x - big;
                let level = normal.z != 0.0;
                // Level, the place is `r^2 sin^2 t / 2 big` farther from the axis, and the walls are at
                // `+-r`; there `d < 0` meets the inner one.
                let want = if level {
                    let side = r.copysign(d);
                    let mut cos = (side - d) / r;
                    for _ in 0..40 {
                        let rho = big + side;
                        cos =
                            (side - d - (1.0 - cos * cos) * r * r / (rho + big + d + r * cos)) / r;
                    }
                    fmath::acos(cos)
                } else {
                    fmath::acos(-d / (2.0 * r))
                };
                // The place's own rounding, over the slope of its distance there.
                let near = 1e-9 + 64.0 * f64::EPSILON * big / r;
                let at = format!("{big} {d} {sense:?} {normal:?}");
                for back in [Sense::Forward, Sense::Reversed] {
                    for lo in [0.0, 0.3, want + 0.2, 4.0] {
                        let hits = on_thin(big, &circle, [lo, TAU], back);
                        assert_eq!(hits.len(), 2, "{at} {lo}: {hits:?}");
                        for sign in [1.0, -1.0] {
                            let t = lo + (sign * want - lo).rem_euclid(TAU);
                            let found = hits
                                .iter()
                                .any(|h| h.1 == Contact::Crossing && (h.0 - t).abs() < near);
                            assert!(found, "{at} {lo}: {t} {hits:?}");
                        }
                    }
                    let one = on_thin(big, &circle, [0.1, PI], back);
                    assert_eq!(one.len(), 1, "{at}: {one:?}");
                    let none = on_thin(big, &circle, [want + 0.1, TAU - 2.0 * want - 0.2], back);
                    assert_eq!(none, vec![], "{at}");
                }
            }
        }
    }
}

/// An arc in a torus's tube that starts where it is nearest the wall, within the tolerance: a touch at
/// its start, and none where the caller knows that end to be apart from the surface. It goes down and
/// in from 45 degrees; the equation's own turn is a little higher, off the arc.
#[test]
fn an_end_apart_from_a_torus_is_no_touch_though_the_distance_turns_there() {
    let mm = Length::from_mm;
    let q = 1e-5;
    let of = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let torus = Torus::new(Frame::WORLD, mm(3.0), mm(1.0), Sense::Forward).unwrap();
    let out = (0.5 - 0.5 * q) / SQRT_2;
    let centre = Point3::new(3.0 + out, 0.0, out);
    let (normal, from) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 1.0));
    let frame = Frame::new(centre, normal, from).unwrap();
    let arc = Curve::Circle(Circle::new(frame, mm(0.5), Sense::Forward).unwrap());
    for lo in [-1e-15, 0.0, 1e-15] {
        for (apart, touches) in [([false; 2], 1), ([true, false], 0)] {
            let read = super::super::intersect_curve_apart(
                &arc,
                &of(lo, 1.5),
                &Surface::Torus(torus),
                &Extent2d::from_intervals(of(0.0, 1.0), of(0.0, 1.0)),
                Resolution::new(mm(q)).unwrap(),
                apart,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(read.len(), touches, "{lo} {apart:?}: {read:?}");
            assert!(read.iter().all(|h| h.order_t() < 1e-9), "{lo}: {read:?}");
        }
    }
}

/// Circles in planes through the axis of a thin torus: how far each comes into the tube and out of it is
/// its centre's distance from the tube's middle and its radius, added and taken off. One that passes the
/// wall meets it twice, one that comes to it within the tolerance, from either side, touches it
/// once, and any other not at all.
#[test]
fn a_circle_meets_a_large_thin_torus_as_its_two_farthest_places_tell() {
    let mm = Length::from_mm;
    let (r, q) = (0.01, 1e-5);
    let mut seen = [0; 3];
    for big in [1.0, 1e3, 1e6] {
        for i in 0..600 {
            let x = f64::from(i);
            let radius = 0.004 + 0.02 * fmath::sin(0.71 * x).abs();
            let mut mid = 0.03 * fmath::sin(1.3 * x).abs();
            // Every other one is set beside the wall.
            let beside = q * 0.9 * fmath::sin(2.9 * x);
            match i % 6 {
                1 => mid = radius + r + beside,
                3 => mid = (radius - r).abs() + beside,
                5 => mid = radius + r + 1.2 * q,
                _ => {}
            }
            let (turn, lean) = (0.37 * x, 0.9 * x);
            let out = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
            let normal = Vec3::new(-fmath::sin(turn), fmath::cos(turn), 0.0);
            let up = Vec3::new(0.0, 0.0, 1.0);
            let centre = Point3::ORIGIN
                + out * (big + mid * fmath::cos(lean))
                + up * (mid * fmath::sin(lean));
            let from = out * fmath::cos(x) + up * fmath::sin(x);
            let frame = Frame::new(centre, normal, from).unwrap();
            let circle = Curve::Circle(Circle::new(frame, mm(radius), Sense::Forward).unwrap());
            let mid = fmath::hypot(fmath::hypot(centre.x, centre.y) - big, centre.z);
            let (far, close) = (mid + radius - r, (mid - radius).abs() - r);
            // One tied at the tolerance is not told by these, and one near all round is no point.
            let tied = |g: f64| (g.abs() - q).abs() < 1e-8;
            if tied(far) || tied(close) || (far.abs() < 2.0 * q && close.abs() < 2.0 * q) {
                continue;
            }
            let hits = on_thin(big, &circle, [0.3, TAU], Sense::Forward);
            let kinds: Vec<Contact> = hits.iter().map(|h| h.1).collect();
            let want = if far.abs() <= q || close.abs() <= q {
                vec![Contact::Tangent]
            } else if far > 0.0 && close < 0.0 {
                vec![Contact::Crossing; 2]
            } else {
                vec![]
            };
            seen[want.len()] += 1;
            assert_eq!(kinds, want, "{big} {i} {far} {close}: {hits:?}");
        }
    }
    assert!(seen.iter().all(|&n| n > 200), "{seen:?}");
}

/// What is proved near is near at every place looked at, on every shape whose equation is no
/// function of the distance, by lines and circles through each; and a short piece is proved
/// for a tolerance half as large again as its farthest place.
#[test]
fn what_is_proved_near_is_near_on_every_shape() {
    let shapes = [
        Shape::Cone {
            r: 0.01,
            k: 1.0,
            dz: 1.0,
        },
        Shape::Cone {
            r: 2.0,
            k: -0.3,
            dz: 1.0,
        },
        Shape::Torus {
            big: 3.0,
            small: 1.0,
        },
        Shape::Torus {
            big: 1.0,
            small: 1.5,
        },
        Shape::Hyperboloid {
            r: 0.5,
            c: 0.8,
            dy: 0.8,
            dz: 1.0,
            v0: 0.0,
        },
        Shape::Oblique {
            r: 1.0,
            a: 0.7,
            b: -0.4,
            dz: 1.0,
        },
    ];
    let mut curves = Vec::new();
    for i in 0..12 {
        let x = f64::from(i);
        let from = Point3::new(
            fmath::sin(1.7 * x) * 3.0,
            fmath::cos(2.3 * x) * 2.0,
            fmath::sin(0.9 * x),
        );
        let along = Vec3::new(
            fmath::cos(3.1 * x),
            fmath::sin(1.3 * x),
            0.4 + fmath::cos(0.7 * x),
        );
        curves.push(Curve::Line(Line::new(from, along).unwrap()));
        let frame = Frame::new(from, along, Vec3::new(0.2, 1.0, 0.3)).unwrap();
        let r = Length::from_mm(0.5 + 0.2 * x);
        curves.push(Curve::Circle(
            Circle::new(frame, r, Sense::Forward).unwrap(),
        ));
    }
    let (mut proved, mut short) = (0, 0);
    for shape in shapes {
        let target = Target {
            axes: Axes::new(&Frame::WORLD, Sense::Forward),
            shape,
        };
        for c in &curves {
            let strips = strips(c, 0.0, TAU, &target);
            for (parts, i) in [4_u32, 64, 4096].iter().flat_map(|n| {
                (0..*n)
                    .step_by((*n as usize / 64).max(1))
                    .map(move |i| (*n, i))
            }) {
                let w = TAU / f64::from(parts);
                let a = w * f64::from(i);
                let far = (0..=16)
                    .map(|k| a + w * f64::from(k) / 16.0)
                    .map(|t| target.distance(target.axes.local(c.point(t))))
                    .fold(0.0, f64::max);
                let clear = |tol: f64| {
                    super::cover(&strips, [a, a + w])
                        .unwrap()
                        .iter()
                        .all(|(s, _, ab)| s.side(&target, *ab, tol).unwrap() == Side::Near)
                };
                for part in [0.3, 0.9, 0.999] {
                    assert!(!clear(far * part - 1e-12), "{shape:?} {part} {far}");
                }
                // And what is proved far is farther than its nearest.
                let near = (0..=16)
                    .map(|k| a + w * f64::from(k) / 16.0)
                    .map(|t| target.distance(target.axes.local(c.point(t))))
                    .fold(f64::INFINITY, f64::min);
                for part in [1.001, 1.1, 3.0] {
                    let tol = near * part + 1e-12;
                    let beyond = super::cover(&strips, [a, a + w])
                        .unwrap()
                        .iter()
                        .all(|(s, _, ab)| s.side(&target, *ab, tol).unwrap() == Side::Far);
                    assert!(!beyond, "{shape:?} {part} {near}");
                }
                proved += i32::from(clear(1.5 * far + 1e-9));
                short += i32::from(parts == 4096);
            }
        }
    }
    assert!(proved > short * 95 / 100, "{proved} of {short}");
}

/// What a line and its two NURBS twins, of degree one and two, give of `torus` between `at(lo)` and
/// `at(hi)`: each contact's height and kind.
fn along_axis(
    at: &dyn Fn(f64) -> Point3,
    [lo, hi]: [f64; 2],
    torus: &Surface,
    q: f64,
) -> [Result<Vec<(f64, Contact)>, SurfaceError>; 3] {
    let res = Resolution::new(Length::from_mm(q)).unwrap();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let all = Extent2d::from_intervals(unit, unit);
    let line = Curve::Line(Line::new(at(0.0), at(1.0) - at(0.0)).unwrap());
    let knots = KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
    let ends = [at(lo), at(hi)].map(|p| [p.x, p.y, p.z]).to_vec();
    let straight = NurbsCurve::new(knots, ends, None).unwrap();
    let raised = as_nurbs(&line, lo, hi);
    [line, Curve::Nurbs(std::sync::Arc::new(straight)), raised].map(|c| {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let over = Extent1d::new(lo, hi).unwrap();
        intersect_curve(&c, &over, torus, &all, res, budget, stop).map(|hits| {
            hits.iter()
                .map(|h| match h {
                    CurveSurfaceHit::Point { t, contact, .. } => (*t, *contact),
                    CurveSurfaceHit::Overlap { .. } => panic!("{h:?}"),
                })
                .collect()
        })
    })
}

/// The world, a leaning frame and one far off.
fn places() -> [Frame; 3] {
    let leaning = Frame::new(
        Point3::new(3.0, -70.0, 11.0),
        Vec3::new(0.48, -0.6, 0.64),
        Vec3::new(0.8, 0.0, -0.6),
    );
    let far = Frame::from_axes(Point3::new(1e4, -2e4, 3e4), Vec3::Y, Vec3::Z);
    [Frame::WORLD, leaning.unwrap(), far.unwrap()]
}

/// A line along the axis of a torus, or beside it: `gap` is the axis' distance from the tube, `off`
/// the line's from the axis. Its distance from the wall is `hypot(big - off, z) - small`: least at
/// `z = 0`, where it is `gap - off`. Nearer than the tolerance there it touches; less than minus the
/// tolerance it crosses the wall at `z^2 = small^2 - (big - off)^2`.
#[test]
fn a_line_along_the_axis_touches_a_torus_where_its_tube_comes_nearest() {
    let mm = Length::from_mm;
    let q = 1e-5;
    for (place, frame) in places().into_iter().enumerate() {
        for (small, gap, off) in [
            (1.0, 0.0, 0.0),
            (1.0, 0.0, 0.5 * q),
            (1.0, 0.0, 1.5 * q),
            (1.0, 0.0, 1e-3),
            (1.0, 0.5 * q, 0.0),
            (1.0, 1.5 * q, 0.0),
            (1.0, 1.5 * q, q),
            (1.0, 1.5 * q, 4.0 * q),
            (25.0, 0.0, 0.0),
            (0.1, 0.0, 0.0),
        ] {
            let big = small + gap;
            let torus = if gap == 0.0 {
                Torus::horn(frame, mm(big), Sense::Forward)
            } else {
                Torus::new(frame, mm(big), mm(small), Sense::Forward)
            };
            let torus = Surface::Torus(torus.unwrap());
            let dip = gap - off;
            let want = if dip > q {
                vec![]
            } else if dip >= -q {
                vec![(0.0, Contact::Tangent)]
            } else {
                let z = ((small - big + off) * (small + big - off)).sqrt();
                vec![(-z, Contact::Crossing), (z, Contact::Crossing)]
            };
            for over in [[-6.0, 7.0], [-3.7, 0.9], [-40.0, 30.0]] {
                for up in [1.0, -1.0] {
                    let at = |z: f64| {
                        frame.origin()
                            + frame.x().as_vec() * (0.6 * off)
                            + frame.y().as_vec() * (0.8 * off)
                            + frame.z().as_vec() * (up * z)
                    };
                    let read = along_axis(&at, over, &torus, q);
                    for (k, read) in read.into_iter().enumerate() {
                        let case = format!("{place} {k} {small} {gap} {off} {over:?} {up}");
                        // (A NURBS curve that comes to 1.5 of the tolerance and no nearer is not always
                        // told: the proof between two far events is its own, in `nurbs_curve`.)
                        if k > 0 && want.is_empty() && read.is_err() {
                            assert!(
                                matches!(read, Err(SurfaceError::Undecided { .. })),
                                "{case}"
                            );
                            continue;
                        }
                        let read = read.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                        assert_eq!(read.len(), want.len(), "{case}: {read:?}");
                        for ((t, is), (z, kind)) in read.iter().zip(&want) {
                            assert_eq!(is, kind, "{case}: {read:?}");
                            // On its side, and on the wall to the tolerance: the line grazes it, so
                            // the height itself is told far less well.
                            let out = fmath::hypot(big - off, *t) - small;
                            assert!(out.abs() <= 1.001 * q, "{case}: {read:?}");
                            assert!(*z == 0.0 || t * z > 0.0, "{case}: {read:?}");
                        }
                    }
                }
            }
        }
    }
}

/// A line through the pole of a horn torus, `m` away from the axis for each unit along it, touches the
/// tube there from inside, both ways, and leaves it at `z = 2 R m / (1 + m^2)` on either side.
#[test]
fn a_line_through_the_pole_of_a_horn_torus_touches_it_there_and_leaves_twice() {
    let q = 1e-5;
    for (place, frame) in places().into_iter().enumerate() {
        for r in [0.1, 1.0, 25.0, 400.0] {
            let torus = Torus::horn(frame, Length::from_mm(r), Sense::Forward).unwrap();
            let torus = Surface::Torus(torus);
            for m in [1e-3, 0.1, 1.0, 3.0] {
                // As deep as `R m^2 / 2`, near enough, between the pole and the wall.
                if 0.5 * r * m * m < 1.2 * q {
                    continue;
                }
                let z = 2.0 * r * m / (1.0 + m * m);
                for ([a, b], n) in [([-1.7, 1.3], 3), ([-0.6, 1.3], 2), ([-0.6, 0.7], 1)] {
                    let at =
                        |t: f64| frame.origin() + (frame.x().as_vec() * m + frame.z().as_vec()) * t;
                    let read = along_axis(&at, [a * z, b * z], &torus, q);
                    for (k, read) in read.into_iter().enumerate() {
                        let case = format!("{place} {k} {r} {m} [{a}, {b}]");
                        let read = read.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                        let want = [
                            (0.0, Contact::Tangent),
                            (z, Contact::Crossing),
                            (-z, Contact::Crossing),
                        ];
                        assert_eq!(read.len(), n, "{case}: {read:?}");
                        for (at, kind) in &want[..n] {
                            let found = read
                                .iter()
                                .any(|(t, is)| is == kind && (t - at).abs() < 0.02 * z);
                            assert!(found, "{case}: {read:?}");
                        }
                    }
                }
            }
        }
    }
}
