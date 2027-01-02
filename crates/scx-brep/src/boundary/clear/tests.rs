// Written for solidcorex. Apache-2.0.

use core::f64::consts::{FRAC_PI_2, TAU};
use core::sync::atomic::Ordering::Relaxed;
use std::sync::Arc;

use scx_curve::{Chart, ChartKind, Circle2, Ellipse, Line2};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::*;
use crate::id::{EdgeId, ShellId};
use crate::record::{EdgeUse, LoopRecord};

fn used(curve: Curve2, [a, b]: [f64; 2], sense: Sense) -> EdgeUse {
    let interval = Extent1d::new(a, b).unwrap();
    EdgeUse::new(
        EdgeId::from_raw(0),
        sense,
        UseGeom::Pcurve { curve, interval },
    )
}

fn at(r: f64, a: f64) -> Point2 {
    Point2::new(r * fmath::cos(a), r * fmath::sin(a))
}

fn circle(r: f64, sense: Sense) -> EdgeUse {
    let c = Circle2::new(Frame2::WORLD, Length::from_mm(r), Sense::Forward).unwrap();
    used(Curve2::Circle(c), [0.0, TAU], sense)
}

/// The same circle as a spline: four rational quarters joined at double knots.
fn copied(r: f64, sense: Sense) -> EdgeUse {
    let w = fmath::cos(0.25 * core::f64::consts::PI);
    let corner = [
        (1, 0),
        (1, 1),
        (0, 1),
        (-1, 1),
        (-1, 0),
        (-1, -1),
        (0, -1),
        (1, -1),
        (1, 0),
    ];
    let points = corner
        .map(|(x, y)| [r * f64::from(x), r * f64::from(y)])
        .to_vec();
    let weights = (0..9).map(|i| if i % 2 == 0 { 1.0 } else { w }).collect();
    let knots = [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4].map(f64::from).to_vec();
    let n = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, Some(weights)).unwrap();
    used(Curve2::Nurbs(Arc::new(n)), [0.0, 4.0], sense)
}

fn face(loops: Vec<Vec<EdgeUse>>) -> FaceRecord {
    let s = ShellId::from_raw(0);
    let loops = loops.into_iter().map(LoopRecord::new).collect();
    FaceRecord::new(Surface::Plane(Plane::new(Frame::WORLD)), [s, s], loops)
}

fn polygon(points: &[(f64, f64)]) -> Vec<EdgeUse> {
    let next = points.iter().cycle().skip(1);
    let side = |(&(a, b), &(c, d)): (&(f64, f64), &(f64, f64))| {
        let (p, q) = (Point2::new(a, b), Point2::new(c, d));
        used(
            Curve2::Line(Line2::through(p, q).unwrap()),
            [0.0, 1.0],
            Sense::Forward,
        )
    };
    points.iter().zip(next).map(side).collect()
}

/// The cubic nearest to the arc of radius `r` from angle `a` over `turn`.
fn arc(r: f64, a: f64, turn: f64) -> [Point2; 4] {
    let k = 4.0 / 3.0 * fmath::tan(0.25 * turn) * r;
    let (p, q) = (at(r, a), at(r, a + turn));
    let (d, e) = (at(k, a + FRAC_PI_2), at(k, a + turn + FRAC_PI_2));
    let less = |p: Point2, d: Point2| Point2::new(p.x - d.x, p.y - d.y);
    [p, p + d.to_vec(), less(q, e), q]
}

fn way(controls: [Point2; 4], off: f64) -> UvWay {
    UvWay {
        controls,
        over: [0.0, 1.0],
        off: [off; 2],
        per_length: [1.0; 2],
    }
}

/// The answer and what it cost, a face's boundary read before.
fn asked(f: &FaceRecord, w: &UvWay) -> (Option<UvSide>, u64) {
    asked_beside(f, w, None)
}

fn asked_beside(f: &FaceRecord, w: &UvWay, drawn: Option<AsDrawn<'_>>) -> (Option<UvSide>, u64) {
    let mut paid = 0;
    let side = Boundary::build(f).side_way_by(f, (w, drawn), None, &mut |n| {
        paid += n;
        Ok::<_, ()>(())
    });
    (side.unwrap(), paid)
}

type Rim = fn(f64, Sense) -> EdgeUse;
const RIMS: [Rim; 2] = [circle, copied];

#[test]
fn a_way_a_hair_inside_or_outside_a_rim_is_told_however_thin_the_hair() {
    for rim in RIMS {
        for gap in [1.0, 1e-1, 1e-2, 1e-3, 1e-4, 2e-5] {
            let mut most = 0;
            // round the whole turn: over the rim's own ends and over a spline's knots
            for k in 0..16 {
                let ring = |r: f64| {
                    face(vec![
                        vec![rim(r, Sense::Forward)],
                        vec![rim(9000.0, Sense::Reversed)],
                    ])
                };
                let w = way(arc(10_000.0, -0.05 + 0.4 * f64::from(k), 0.12), 1e-6);
                let (inside, paid) = asked(&ring(10_000.0 + gap), &w);
                assert_eq!(inside, Some(UvSide::Inside), "{gap:e} {k}");
                most = most.max(paid);
                let (outside, paid) = asked(&ring(10_000.0 - gap), &w);
                assert_eq!(outside, Some(UvSide::Outside), "{gap:e} {k}");
                most = most.max(paid);
            }
            // the work hardly grows as the gap narrows: 165 at 1, then up to 362
            assert!(most <= 500, "{gap:e}: {most}");
        }
    }
}

#[test]
fn a_way_that_touches_or_starts_on_a_rim_is_near() {
    for rim in RIMS {
        for k in 0..16 {
            let a = 0.4 * f64::from(k);
            let f = face(vec![vec![rim(100.0, Sense::Forward)]]);
            let along = arc(100.0, a, 0.3);
            // a chord starts and ends on it, one more ends on it
            let straight =
                |p: Point2, q: Point2| [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0].map(|s| p + (q - p) * s);
            let chord = straight(at(100.0, a), at(100.0, a + 0.3));
            let ends = straight(at(90.0, a), at(100.0, a));
            // and one inside touches it in its middle, one goes out and in again
            let touch = arc(100.0, a, 0.3).map(|p| p + at(-0.5, a + 0.15).to_vec());
            let mut out = touch;
            for i in [1, 2] {
                out[i] += at(1.0, a + 0.15).to_vec();
            }
            for (i, w) in [along, chord, ends, out].into_iter().enumerate() {
                let (side, paid) = asked(&f, &way(w, 0.0));
                assert_eq!(side, Some(UvSide::Near), "{k} {i}");
                // an end on an edge across the way, as most rails have, is seen at once
                let most = if i == 2 { 40 } else { 5000 };
                assert!(paid <= most, "{k} {i}: {paid}");
            }
        }
    }
}

#[test]
fn the_ways_tube_and_the_rims_own_bound_are_kept_clear() {
    for rim in RIMS {
        let w = arc(100.0, 0.3, 0.2);
        let clean = face(vec![vec![rim(100.001, Sense::Forward)]]);
        assert_eq!(asked(&clean, &way(w, 0.0005)).0, Some(UvSide::Inside));
        assert_eq!(asked(&clean, &way(w, 0.0011)).0, Some(UvSide::Near));
        for (bound, side) in [(0.0005, UvSide::Inside), (0.0011, UvSide::Near)] {
            let mut u = rim(100.001, Sense::Forward);
            u.bound = Some(Arc::new(
                Recorded::measured(Length::from_mm(bound)).unwrap(),
            ));
            let f = face(vec![vec![u]]);
            assert_eq!(asked(&f, &way(w, 1e-6)).0, Some(side), "{bound}");
            // twice the parameter to a length, twice the room
            let wide = UvWay {
                per_length: [2.0; 2],
                ..way(w, 1e-6)
            };
            assert_eq!(asked(&f, &wide).0, Some(UvSide::Near), "{bound}");
            // a rim named is read as it stands where its bound is within the most asked for, no other
            let named = |id: u32, most: f64| {
                let edges = |e: EdgeId| e == EdgeId::from_raw(id);
                let drawn = AsDrawn {
                    edges: &edges,
                    most,
                };
                asked_beside(&f, &way(w, 1e-6), Some(drawn)).0
            };
            assert_eq!(named(0, bound), Some(UvSide::Inside), "{bound}");
            assert_eq!(named(0, bound.next_down()), Some(side), "{bound}");
            assert_eq!(named(1, 1.0), Some(side), "{bound}");
        }
    }
}

#[test]
fn a_way_past_a_corner_is_told() {
    let f = face(vec![polygon(&[
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 5.0),
        (5.0, 5.0),
        (5.0, 10.0),
        (0.0, 10.0),
    ])]);
    // the inner corner is at (5, 5): the way bends round it
    for gap in [1.0, 1e-2, 1e-4, 1e-6] {
        for (sign, want) in [(-1.0, UvSide::Inside), (1.0, UvSide::Outside)] {
            let x = 5.0 + sign * gap;
            let w = [
                (x - 2.0, x + 2.0),
                (x - 2.0 / 3.0, x + 2.0 / 3.0),
                (x + 2.0 / 3.0, x - 2.0 / 3.0),
                (x + 2.0, x - 2.0),
            ];
            let (side, _) = asked(&f, &way(w.map(|(x, y)| Point2::new(x, y)), 1e-9));
            // the straight way past it is outside only between the two walls
            let want = if sign > 0.0 { UvSide::Near } else { want };
            assert_eq!(side, Some(want), "{gap:e} {sign}");
        }
    }
}

/// Ways of every kind over faces of lines, circles and their copies: one told on a side has all its
/// points there.
#[test]
fn a_way_told_on_a_side_has_every_point_there() {
    let mut seed = 7_u64;
    let mut next = || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    let mut told = [0; 2];
    for rim in RIMS {
        let square = polygon(&[(-12.0, -12.0), (12.0, -12.0), (12.0, 12.0), (-12.0, 12.0)]);
        let f = face(vec![square, vec![rim(5.0, Sense::Reversed)]]);
        let b = Boundary::build(&f);
        for _ in 0..3000 {
            let p = Point2::new(24.0 * next() - 12.0, 24.0 * next() - 12.0);
            let reach = 8.0 * next() * next();
            let mut c = [p; 4];
            for q in c.iter_mut().skip(1) {
                *q = p + Vec2::new(reach * (2.0 * next() - 1.0), reach * (2.0 * next() - 1.0));
            }
            let w = way(c, 1e-9);
            let Some(side @ (UvSide::Inside | UvSide::Outside)) = asked(&f, &w).0 else {
                continue;
            };
            told[usize::from(side == UvSide::Inside)] += 1;
            for i in 0..=64 {
                let s = f64::from(i) / 64.0;
                let mix = |p: Point2, q: Point2| p + (q - p) * s;
                let [d0, d1, d2] = [mix(c[0], c[1]), mix(c[1], c[2]), mix(c[2], c[3])];
                let q = mix(mix(d0, d1), mix(d1, d2));
                assert_eq!(b.side(&f, q), Some(side), "{c:?} at {s}");
            }
        }
    }
    assert!(told.iter().all(|n| *n > 300), "{told:?}");
}

/// A part of the way is asked alone, and either way round it answers the same.
#[test]
fn a_part_of_the_way_is_asked_alone() {
    let f = face(vec![polygon(&[
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 10.0),
        (0.0, 10.0),
    ])]);
    let c = [(5.0, 5.0), (8.0, 5.0), (11.0, 5.0), (14.0, 5.0)].map(|(x, y)| Point2::new(x, y));
    let over = |over: [f64; 2]| {
        asked(
            &f,
            &UvWay {
                over,
                ..way(c, 1e-9)
            },
        )
        .0
    };
    assert_eq!(over([0.0, 0.5]), Some(UvSide::Inside));
    assert_eq!(over([0.6, 1.0]), Some(UvSide::Outside));
    assert_eq!(over([0.0, 1.0]), Some(UvSide::Near));
    let mut back = c;
    back.reverse();
    let back = |over: [f64; 2]| {
        asked(
            &f,
            &UvWay {
                over,
                ..way(back, 1e-9)
            },
        )
        .0
    };
    assert_eq!(back([0.5, 1.0]), Some(UvSide::Inside));
    assert_eq!(back([0.0, 0.4]), Some(UvSide::Outside));
}

/// Each step is paid for before it is done: the exact grant answers, one unit less does not, and a payer
/// that ends it anywhere is heard at once.
#[test]
fn the_look_is_paid_for_and_ends_when_told() {
    let f = face(vec![
        vec![copied(10_000.000_02, Sense::Forward)],
        vec![circle(9000.0, Sense::Reversed)],
    ]);
    let w = way(arc(10_000.0, 1.5, 0.12), 1e-6);
    let (side, whole) = asked(&f, &w);
    let b = Boundary::build(&f);
    let granted = |grant: u64| {
        let mut left = grant;
        let mut calls = 0;
        let got = b.side_way_by(&f, (&w, None), None, &mut |n| {
            calls += 1;
            left = left.checked_sub(n).ok_or(calls)?;
            Ok(())
        });
        (got, calls)
    };
    assert_eq!(granted(whole).0, Ok(side));
    for grant in 0..whole {
        let (got, calls) = granted(grant);
        assert_eq!(got, Err(calls), "{grant} of {whole}");
    }
}

/// A triangle whose first side, from (0, 0) to (1, 1), is a rational line of one long span to its middle,
/// `n` spans over the next 0.00005 and one more.
fn crowded(n: u32) -> FaceRecord {
    let inner = (0..=n).map(|i| 0.5 + 0.000_05 * f64::from(i) / f64::from(n));
    let places: Vec<f64> = core::iter::once(0.0).chain(inner).chain([1.0]).collect();
    let mut knots = vec![0.0];
    knots.extend(&places);
    knots.push(1.0);
    let mut weights = vec![1.25; places.len()];
    weights[0] = 1.0;
    let points = places.iter().map(|&t| [t, t]).collect();
    let n = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, Some(weights)).unwrap();
    let mut sides = vec![used(Curve2::Nurbs(Arc::new(n)), [0.0, 1.0], Sense::Forward)];
    let all = polygon(&[(0.0, 0.0), (1.0, 1.0), (0.0, 1.0)]);
    sides.extend(all.into_iter().skip(1));
    face(vec![sides])
}

/// A question of a face, each of its payments told to the caller's.
type Ask<'a> = &'a dyn Fn(&FaceRecord, &mut dyn FnMut(u64) -> Result<(), u64>) -> Result<bool, u64>;

/// A window past the piece compared may meet any number of knots: both questions pay for each of them before
/// they read it, so a short grant ends them, and so does a stop at any payment.
#[test]
fn a_window_over_many_knots_is_paid_for_before_it_is_read() {
    const MANY: u32 = 8192;
    let beside = |d: f64| {
        let w = way(
            [0.2, 0.299_999_9, 0.399_999_8, 0.499_999_7].map(|x| Point2::new(x, x + d)),
            0.0,
        );
        move |f: &FaceRecord, pay: &mut dyn FnMut(u64) -> Result<(), u64>| {
            Boundary::build(f)
                .side_way_by(f, (&w, None), None, &mut |n| pay(n))
                .map(|side| side.unwrap() == UvSide::Inside)
        }
    };
    let on = |f: &FaceRecord, pay: &mut dyn FnMut(u64) -> Result<(), u64>| {
        let w = way(
            [0.2, 0.299_999_9, 0.399_999_8, 0.499_999_7].map(|x| Point2::new(x, x)),
            0.0,
        );
        let within = OnBoundary {
            most: 1e-5,
            off: 0.0,
            length_per: [1.0; 2],
            reach: [1e-5; 2],
        };
        Boundary::build(f).way_on_by(f, &w, &within, &mut |n| pay(n))
    };
    let (near, clear) = (beside(0.0), beside(1e-4));
    let asks: [(&str, Ask<'_>, bool); 3] = [
        ("near", &near, false),
        ("clear", &clear, true),
        ("on", &on, true),
    ];
    for (name, ask, want) in asks {
        // what it pays in all, and in how many payments
        let paid = |n: u32| {
            let (mut whole, mut calls) = (0, 0);
            let got = ask(&crowded(n), &mut |n| {
                whole += n;
                calls += 1;
                Ok(())
            });
            assert_eq!(got, Ok(want), "{name} {n}");
            (whole, calls)
        };
        let ((few, _), (whole, calls)) = (paid(16), paid(MANY));
        println!("{name}: {few} units at 16 spans, {whole} at {MANY} in {calls} payments");
        assert!(whole >= few + u64::from(MANY) - 16, "{name}: {few} {whole}");
        let f = crowded(MANY);
        let granted = |grant: u64| {
            let (mut left, mut made) = (grant, 0);
            let got = ask(&f, &mut |n| {
                made += 1;
                left = left.checked_sub(n).ok_or(made)?;
                Ok(())
            });
            (got, made)
        };
        assert_eq!(granted(whole).0, Ok(want), "{name}");
        for grant in [0, few, u64::from(MANY), whole - 1] {
            let (got, made) = granted(grant);
            assert_eq!(got, Err(made), "{name}: {grant} of {whole}");
        }
        // stopped at each payment in turn
        for at in 1..=calls {
            let mut made = 0;
            let got = ask(&f, &mut |_| {
                made += 1;
                if made == at { Err(at) } else { Ok(()) }
            });
            assert_eq!((got, made), (Err(at), at), "{name}");
        }
    }
}

/// A way along a rim is told on it, as far off as it is and no farther, over the rim's start and a spline's
/// knots too; one that leaves it is not.
#[test]
fn a_way_along_the_boundary_is_told_on_it() {
    let most_paid = core::sync::atomic::AtomicU64::new(0);
    let asks = |f: &FaceRecord, w: &UvWay, most: f64| {
        let within = OnBoundary {
            most,
            off: 1e-7,
            length_per: [1.0; 2],
            reach: [most; 2],
        };
        let mut paid = 0;
        let on = Boundary::build(f).way_on_by(f, w, &within, &mut |n| {
            paid += n;
            Ok::<_, ()>(())
        });
        most_paid.fetch_max(paid, Relaxed);
        on.unwrap()
    };
    for rim in RIMS {
        for sense in [Sense::Forward, Sense::Reversed] {
            let outer = vec![rim(100.0, Sense::Forward)];
            let f = match sense {
                Sense::Forward => face(vec![outer]),
                Sense::Reversed => face(vec![
                    vec![rim(200.0, Sense::Forward)],
                    vec![rim(100.0, sense)],
                ]),
            };
            for k in 0..16 {
                let a = 0.4 * f64::from(k) - 0.05;
                for off in [0.0, 3e-6, -3e-6] {
                    let w = way(arc(100.0 + off, a, 0.1), 1e-7);
                    assert!(asks(&f, &w, 1e-5), "{k} {off:e}");
                    assert_eq!(asks(&f, &w, 2e-6), off == 0.0, "{k} {off:e}");
                }
                // on it at one end, at both, and beside it
                let straight = |p: Point2, q: Point2| {
                    [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0].map(|s| p + (q - p) * s)
                };
                let chord = straight(at(100.0, a), at(100.0, a + 0.1));
                let leaves = straight(at(100.0, a), at(99.0, a + 0.1));
                let beside = arc(100.1, a, 0.1);
                for w in [chord, leaves, beside] {
                    assert!(!asks(&f, &way(w, 1e-7), 1e-5), "{k}");
                }
            }
        }
    }
    // from one side of a square to the next, and a curve's own bound
    let square = polygon(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
    let f = face(vec![square]);
    let line = [1.0, 4.0, 7.0, 10.0].map(|x| Point2::new(x, 0.0));
    assert!(asks(&f, &way(line, 1e-7), 1e-5));
    let past = line.map(|p| p + Vec2::new(1.0, 0.0));
    assert!(!asks(&f, &way(past, 1e-7), 1e-5));
    for (bound, on) in [(5e-6, true), (1.1e-5, false)] {
        let mut u = circle(100.0, Sense::Forward);
        u.bound = Some(Arc::new(
            Recorded::measured(Length::from_mm(bound)).unwrap(),
        ));
        let f = face(vec![vec![u]]);
        assert_eq!(
            asks(&f, &way(arc(100.0, 0.3, 0.1), 1e-7), 1e-5),
            on,
            "{bound:e}"
        );
    }
    // 131 at the most
    assert!(
        most_paid.load(Relaxed) <= 200,
        "{}",
        most_paid.load(Relaxed)
    );
}

/// The cut of a cylinder of radius 10 by the plane `z = x / 2`, from the angle `a` on in the cylinder's own
/// parameters, as an edge has it: the ellipse seen through the cylinder's chart, or a spline of it.
fn cut(splined: bool, [a, b]: [f64; 2]) -> Curve2 {
    let x = Vec3::new(1.0, 0.0, 0.5);
    let curve = if splined {
        let w = fmath::cos(0.25 * core::f64::consts::PI);
        let corner = [
            (1, 0),
            (1, 1),
            (0, 1),
            (-1, 1),
            (-1, 0),
            (-1, -1),
            (0, -1),
            (1, -1),
            (1, 0),
        ];
        let points = corner.map(|(x, y)| [x, y].map(|c| 10.0 * f64::from(c)));
        let points = points.map(|[x, y]| [x, y, 0.5 * x]).to_vec();
        let weights = (0..9).map(|i| if i % 2 == 0 { 1.0 } else { w }).collect();
        let knots = [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4].map(f64::from).to_vec();
        let n = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, Some(weights));
        Curve::Nurbs(Arc::new(n.unwrap()))
    } else {
        let frame = Frame::new(Point3::ORIGIN, Vec3::new(-0.5, 0.0, 1.0), x).unwrap();
        let long = Length::from_mm(10.0 * x.length());
        Curve::Ellipse(Ellipse::new(frame, long, Length::from_mm(10.0), Sense::Forward).unwrap())
    };
    let radius = Length::from_mm(10.0);
    let chart = Chart::new(Frame::WORLD, Sense::Forward, ChartKind::Cylinder { radius }).unwrap();
    let over = Extent1d::new(a, b).unwrap();
    let turn = if splined { 4.0 } else { TAU };
    let ends = [a, b].map(|t| {
        let p = chart.inverse(curve.point(t));
        let u = 20.0 * core::f64::consts::PI * (t / turn);
        // the lift nearest the even one
        let turns = ((u - p.x) / (20.0 * core::f64::consts::PI)).round();
        Point2::new(p.x + turns * 20.0 * core::f64::consts::PI, p.y)
    });
    Curve2::from(OnChart::new(curve, chart, over, ends).unwrap())
}

/// The part of the cylinder's wall under `top` over `over`, its parameter running with `u`.
fn under(top: &Curve2, over: [f64; 2]) -> FaceRecord {
    let [p, q] = over.map(|t| top.point(t));
    let line = |p: Point2, q: Point2| {
        let l = Line2::through(p, q).unwrap();
        used(Curve2::Line(l), [0.0, 1.0], Sense::Forward)
    };
    let (low, high) = (Point2::new(p.x, -20.0), Point2::new(q.x, -20.0));
    face(vec![vec![
        line(p, low),
        line(low, high),
        line(high, q),
        used(top.clone(), over, Sense::Reversed),
    ]])
}

/// A way beside an edge seen through its wall's chart is told as one beside a plain curve is, also where the
/// chart goes over from one of its four arcs to the next beside it and where the curve has a knot there.
#[test]
fn a_way_beside_an_edge_on_a_chart_is_told() {
    for splined in [false, true] {
        let quarter = if splined { 1.0 } else { FRAC_PI_2 };
        let over = [0.1 * quarter, 3.9 * quarter];
        let top = cut(splined, over);
        let f = under(&top, over);
        for at in [0.5, 0.99, 1.0, 1.3, 2.01, 2.7, 2.995, 3.4] {
            // 0.03 of a quarter, its ends' own tangents: 1e-8 off at most
            let ends = [at - 0.015, at + 0.015].map(|t| top.jet::<1>(t * quarter, Approach::Above));
            let third = 0.01 * quarter;
            let [p, q] = ends.map(|j| j.point);
            let [d, e] = ends.map(|CurveJet2 { d: [d], .. }| d * third);
            // `u`'s second derivative leaps where the chart goes over, and a cubic over that keeps to the edge
            // within 1e-3 only
            let over = (at - f64::round(at)).abs() < 0.015;
            for gap in [1e-1, 1e-2, 1e-3, 1e-5]
                .into_iter()
                .take(if over { 2 } else { 4 })
            {
                for (v, want) in [(-gap, UvSide::Inside), (gap, UvSide::Outside)] {
                    let by = Vec2::new(0.0, v);
                    let w = way([p + by, p + d + by, q - e + by, q + by], 1e-8);
                    let (side, paid) = asked(&f, &w);
                    assert_eq!(side, Some(want), "{splined} {at} {v:e}");
                    // at most 220 off a break, up to 328 beside one
                    assert!(paid <= 400, "{splined} {at} {v:e}: {paid}");
                }
            }
        }
    }
}

/// A rail that closes in on the edge's end at a flat angle, the end on the wall's seam, is told from it in
/// one question for each half of what is left, down to where the two are a tube's width apart.
#[test]
fn a_way_that_closes_in_on_an_edges_end_on_the_seam_is_told() {
    for splined in [false, true] {
        let quarter = if splined { 1.0 } else { FRAC_PI_2 };
        for end in [0, 1] {
            let over = [0.0, 4.0 * quarter];
            let top = cut(splined, over);
            let f = under(&top, over);
            let (from, to) = if end == 0 { (0.03, 0.0) } else { (3.97, 4.0) };
            let ends = [from, to].map(|t| {
                top.jet::<1>(
                    t * quarter,
                    if t == 4.0 {
                        Approach::Below
                    } else {
                        Approach::Above
                    },
                )
            });
            let third = (to - from) * quarter / 3.0;
            let [p, q] = ends.map(|j| j.point);
            let [d, e] = ends.map(|CurveJet2 { d: [d], .. }| d * third);
            // 1e-3 under it where it starts, and nearer evenly
            let by = |s: f64| Vec2::new(0.0, -1e-3 * (1.0 - s));
            let (third, two) = (by(1.0 / 3.0), by(2.0 / 3.0));
            let whole = way([p + by(0.0), p + d + third, q - e + two, q], 1e-8);
            let mut left = 1.0;
            while left > 1e-3 {
                let w = UvWay {
                    over: [1.0 - left, 1.0 - 0.5 * left],
                    ..whole
                };
                let (side, paid) = asked(&f, &w);
                assert_eq!(side, Some(UvSide::Inside), "{splined} {end} {left}");
                assert!(paid <= 250, "{splined} {end} {left}: {paid}");
                left *= 0.5;
            }
            let last = UvWay {
                over: [1.0 - left, 1.0],
                ..whole
            };
            assert_eq!(asked(&f, &last).0, Some(UvSide::Near));
        }
    }
}

/// A way that runs to the end of an edge whose straight pcurve lies up to `bound` off it. The edge rises
/// over the pcurve between its ends, the way less: it is inside the pcurve and past the edge. Told from the
/// pcurve as it stands it reads inside, which is true only as far as the bound is a contact that is allowed.
#[test]
fn a_way_between_an_edge_and_its_pcurve_is_inside_only_where_the_bound_is_allowed() {
    const MOST: f64 = 1e-5;
    for long in [0.02, 0.1] {
        for bound in [4.9e-6, 4.9e-5] {
            let mut uses = polygon(&[(0.0, 0.0), (long, long), (long, long + 1.0), (0.0, 1.0)]);
            uses[0].bound = Some(Arc::new(
                Recorded::measured(Length::from_mm(bound)).unwrap(),
            ));
            for (k, u) in (0..).zip(&mut uses) {
                u.edge = EdgeId::from_raw(k);
            }
            let f = face(vec![uses]);
            let edge = |s: f64| Point2::new(long * s, long * s + 4.0 * bound * s * (1.0 - s));
            // `start` over the pcurve at first, and nearer to it as the square of what is left
            let rail = |start: f64| {
                let p = |t: f64, up: f64| {
                    let x = long * (0.1 + 0.9 * t);
                    Point2::new(x, x + up)
                };
                // the cubic of `start (1 - t)^2`
                way(
                    [
                        p(0.0, start),
                        p(1.0 / 3.0, start / 3.0),
                        p(2.0 / 3.0, 0.0),
                        p(1.0, 0.0),
                    ],
                    1e-12,
                )
            };
            let named = |e: EdgeId| e == EdgeId::from_raw(0);
            let drawn = AsDrawn {
                edges: &named,
                most: MOST,
            };
            let piece = |start: f64, left: f64| UvWay {
                over: [1.0 - left, 1.0 - 0.5 * left],
                ..rail(start)
            };
            let between = 6e-6 / 4.9e-6 * bound;
            // it is past the edge in its middle, and by more than the contact where the bound is
            let curve = rail(between).curve().unwrap();
            let past = |t: f64| {
                let q = curve.point(t);
                let near = (0..=10_000)
                    .map(|i| (edge(f64::from(i) * 1e-4) - q).length())
                    .fold(f64::INFINITY, f64::min);
                let s = q.x / long;
                (q.y < edge(s).y).then_some(near)
            };
            let most = (0..=100)
                .filter_map(|i| past(0.01 * f64::from(i)))
                .fold(0.0, f64::max);
            assert!(0.5 * bound < most && most <= bound, "{bound:e}: {most:e}");
            assert_eq!(most <= MOST, bound <= MOST);
            for left in [1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625] {
                let w = piece(between, left);
                assert_eq!(asked(&f, &w).0, Some(UvSide::Near), "{bound:e} {left}");
                let side = if bound <= MOST {
                    UvSide::Inside
                } else {
                    UvSide::Near
                };
                let got = asked_beside(&f, &w, Some(drawn)).0;
                assert_eq!(got, Some(side), "{long} {bound:e} {left}");
            }
            // truly inside: over the pcurve by three times the bound and more, told either way
            let w = UvWay {
                over: [0.0, 0.25],
                ..rail(6.0 * bound)
            };
            assert_eq!(asked(&f, &w).0, Some(UvSide::Inside), "{bound:e}");
            let got = asked_beside(&f, &w, Some(drawn)).0;
            assert_eq!(got, Some(UvSide::Inside), "{bound:e}");
        }
    }
}
