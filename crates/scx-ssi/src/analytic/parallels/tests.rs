// Written for solidcorex. Apache-2.0.
//! An elliptic section turned about z against every kind on that axis: how many circles there
//! are is worked out by hand, and each is held to both surfaces and to `n_a x n_b` by evaluation.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::UnitVec3;
use scx_surface::{Cone, Cylinder, Generator, Plane, Procedural, Revolution, Sphere, Torus};

use super::*;
use crate::analytic::IntersectionCurve;

const TOL: f64 = 1e-5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn extent([u0, u1]: [f64; 2], [v0, v1]: [f64; 2]) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// The ellipse about `(rho, z)`, half axes 6 out and 14 along the axis, from its outermost point,
/// turned about z from the half-plane at `deg`.
fn ring_at([rho, z]: [f64; 2], deg: f64) -> Surface {
    let (sn, cs) = fmath::sin_cos(deg.to_radians());
    let g = Generator::Conic {
        origin: Point3::new(rho * cs, rho * sn, z),
        a: Vec3::new(6.0 * cs, 6.0 * sn, 0.0),
        b: Vec3::new(0.0, 0.0, 14.0),
    };
    let r = Revolution::from_generator(
        &g,
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        UnitVec3::Z,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

fn all() -> Extent2d {
    extent([0.0, 1.0], [0.0, 1.0])
}

/// The whole turn of `s`, and `[v0, v1]` along it.
fn turned_over(s: &Surface, v: [f64; 2]) -> Extent2d {
    extent([0.0, s.domain().u.period().unwrap()], v)
}

fn upright(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

fn bar(r: f64) -> (Surface, Extent2d) {
    beside(0.0, r)
}

fn beside(x: f64, r: f64) -> (Surface, Extent2d) {
    let c = Cylinder::new(upright([x, 0.0, 0.0]), mm(r), Sense::Forward).unwrap();
    let s = Surface::Cylinder(c);
    let e = turned_over(&s, [-20.0, 20.0]);
    (s, e)
}

/// The curves of the pair both ways round, each held to both surfaces and to the cross product of
/// their normals.
fn circles(a: (&Surface, &Extent2d), b: (&Surface, &Extent2d)) -> Vec<IntersectionCurve> {
    circles_on(a, b, a.0)
}

/// As [`circles`], those of `a` held to `alike` in its place: the same surface, with the same normal,
/// where a point of `a` cannot be read to the rounding from a parameter that is a number.
fn circles_on(
    a: (&Surface, &Extent2d),
    b: (&Surface, &Extent2d),
    alike: &Surface,
) -> Vec<IntersectionCurve> {
    let foot = |s: &Surface, p: Point3| {
        s.invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .foot()
            .at
    };
    let mut out = Vec::new();
    for ((a, ae), (b, be), on) in [(b, a, [b.0, alike]), (a, b, [alike, b.0])] {
        let (curves, points) = match meet(a, ae, b, be, TOL, TOL) {
            Some(Intersection::Pieces { curves, points }) => (curves, points),
            Some(Intersection::Empty) => (Vec::new(), Vec::new()),
            other => panic!("not told: {other:?}"),
        };
        assert!(points.is_empty(), "{points:?}");
        for c in &curves {
            // a touch runs half-way between the two
            let off = if c.contact == Contact::Tangent {
                0.5 * TOL
            } else {
                1e-9
            };
            for f in [0.0, 0.31, 0.5, 0.77, 1.0] {
                let t = c.span.min() + f * c.span.length();
                let p = c.curve.point(t);
                let mut normals = Vec::new();
                for s in on {
                    let uv = foot(s, p);
                    assert!((s.point(uv) - p).length() < off, "{c:?} at {t}");
                    normals.push(s.normal(uv, [Approach::Above; 2]).unwrap().as_vec());
                }
                if c.contact == Contact::Transversal {
                    let [_, along] = [p, c.curve.point(t + 1e-6)];
                    let along = along - p;
                    assert!(
                        normals[0].cross(normals[1]).dot(along) > 0.0,
                        "{c:?} at {t}"
                    );
                }
            }
        }
        out = curves;
    }
    out
}

#[test]
fn an_elliptic_ring_meets_a_bar_and_a_plane_and_a_ring_and_a_ball_and_a_cone() {
    let ring = ring_at([25.0, 0.0], 0.0);
    let flat = |z: f64| {
        let e = extent([-60.0, 60.0], [-60.0, 60.0]);
        (Surface::Plane(Plane::new(upright([0.0, 0.0, z]))), e)
    };
    let ball = Sphere::new(upright([0.0; 3]), mm(26.0), Sense::Forward).unwrap();
    let torus = Torus::new(upright([0.0; 3]), mm(25.0), mm(8.0), Sense::Forward).unwrap();
    let cone = Cone::new(upright([0.0; 3]), mm(25.0), 0.2, Sense::Forward).unwrap();
    let over = |s: Surface, v: [f64; 2]| {
        let e = turned_over(&s, v);
        (s, e)
    };
    let cases = [
        ("bar through the ellipse's tips", bar(25.0), 2),
        ("bar inside", bar(21.0), 2),
        ("bar clear of it", bar(18.9), 0),
        ("bar round it", bar(31.1), 0),
        ("plane", flat(5.0), 2),
        ("plane through the middle", flat(0.0), 2),
        ("plane over it", flat(14.1), 0),
        ("ball", over(Surface::Sphere(ball), [0.0, 1.0]), 2),
        ("torus", over(Surface::Torus(torus), [0.0, 1.0]), 4),
        ("cone", over(Surface::Cone(cone), [-20.0, 20.0]), 2),
    ];
    for (what, (s, e), n) in cases {
        let found = circles((&ring, &all()), (&s, &e));
        assert_eq!(found.len(), n, "{what}: {found:?}");
        for c in &found {
            assert_eq!(c.contact, Contact::Transversal, "{what}");
            assert!((c.span.length() - TAU).abs() < 1e-12, "{what}");
        }
    }
}

/// The two crossings of the bar at the ellipse's own tips stand at its height to the rounding.
#[test]
fn a_ring_centred_on_the_wall_crosses_it_at_its_tips() {
    let (s, e) = bar(25.0);
    for deg in [0.0, 0.6131, 90.0, 180.0] {
        let mut z: Vec<f64> = circles((&ring_at([25.0, 0.0], deg), &all()), (&s, &e))
            .iter()
            .map(|c| c.curve.point(0.0).z)
            .collect();
        z.sort_by(f64::total_cmp);
        assert!(
            (z[0] + 14.0).abs() < 1e-9 && (z[1] - 14.0).abs() < 1e-9,
            "{deg}: {z:?}"
        );
    }
}

/// Two such rings, one with a net in place of its record: the two ellipses cross at two places
/// halfway between their centres.
#[test]
fn two_elliptic_rings_on_one_axis_cross_in_circles() {
    let (a, b) = (ring_at([25.0, 0.0], 0.0), ring_at([25.0, 8.0], 40.0));
    let Surface::Procedural(p) = &b else {
        panic!("a record")
    };
    let net = Surface::Nurbs(Arc::new(p.to_nurbs(&all()).unwrap()));
    for s in [&b, &net] {
        let found = circles((&a, &all()), (s, &all()));
        assert_eq!(found.len(), 2);
        for c in &found {
            assert!((c.curve.point(0.3).z - 4.0).abs() < 1e-9);
        }
    }
}

/// A ring turned part of the way keeps the part of each circle over its own angles.
#[test]
fn part_of_a_turn_keeps_part_of_each_circle() {
    let ring = ring_at([25.0, 0.0], 30.0);
    let (s, e) = bar(25.0);
    // the second quarter turn from the half-plane at 30 degrees
    let part = extent([0.25, 0.5], [0.0, 1.0]);
    let found = circles((&ring, &part), (&s, &e));
    assert_eq!(found.len(), 2);
    for c in &found {
        assert!((c.span.length() - FRAC_PI_2).abs() < 1e-9, "{c:?}");
        let p = c.curve.point(c.span.mid());
        let deg = fmath::atan2(p.y, p.x).to_degrees().rem_euclid(360.0);
        assert!((deg - 165.0).abs() < 1e-6, "{deg}");
    }
}

/// A bar that the ellipse's inner end dips into: under the zone one touch, over it two crossings
/// (D190: a wall exactly that thin stays).
#[test]
fn a_dip_under_the_zone_is_one_touch_and_a_deeper_one_two_crossings() {
    for (depth, n, contact) in [
        (4e-6, 1, Contact::Tangent),
        (1.2e-5, 2, Contact::Tangent),
        (1e-2, 2, Contact::Tangent),
    ] {
        let (s, e) = bar(25.0);
        let ring = ring_at([31.0 - depth, 0.0], 0.0);
        let found = circles((&ring, &all()), (&s, &e));
        assert_eq!(found.len(), n, "{depth}: {found:?}");
        assert!(found.iter().all(|c| c.contact == contact), "{depth}");
    }
    // Exactly the zone, to the rounding of its place: one touch or two crossings is not told.
    let (s, e) = bar(25.0);
    for depth in [1e-5, 1e-5 - 1e-15, 1e-5 + 1e-15] {
        let ring = ring_at([31.0 - depth, 0.0], 0.0);
        assert!(meet(&ring, &all(), &s, &e, TOL, TOL).is_none(), "{depth:e}");
    }
}

/// An axis a hair off the bar's is read on it and told; one further off is the general method's.
#[test]
fn an_axis_beside_the_bars_is_told_or_left() {
    let ring = ring_at([25.0, 0.0], 0.0);
    let (s, e) = beside(1e-6, 25.0);
    let Some(Intersection::Pieces { curves, .. }) = meet(&ring, &all(), &s, &e, TOL, TOL) else {
        panic!("not told")
    };
    assert_eq!(curves.len(), 2);
    assert!(
        curves
            .iter()
            .all(|c| c.near >= mm(1e-6) && c.near <= mm(1.1e-6))
    );
    let (s, e) = beside(1e-4, 25.0);
    assert!(meet(&ring, &all(), &s, &e, TOL, TOL).is_none());
}

/// What of [`circles`] tells two answers apart: height, where each starts and ends, whole or not.
fn told(found: &[IntersectionCurve]) -> Vec<[f64; 4]> {
    let mut out: Vec<[f64; 4]> = found
        .iter()
        .map(|c| {
            let deg = |t: f64| {
                let p = c.curve.point(t);
                fmath::atan2(p.y, p.x).to_degrees().rem_euclid(360.0)
            };
            let mid = deg(c.span.mid());
            let whole = c.span.length() >= super::super::clip::FULL_TURN;
            let from = if whole { 0.0 } else { mid };
            let r = c.curve.point(0.0);
            [r.z, fmath::hypot(r.x, r.y), c.span.length(), from]
        })
        .collect();
    out.sort_by(|a, b| a[0].total_cmp(&b[0]));
    out
}

/// The same part of a turn asked for from any period of it is the same part of each circle: whole
/// turns that start on the seam and off it, parts that run over it and parts that do not, on the
/// record, on its net that repeats, and on that net with its two directions swapped.
#[test]
fn a_window_whole_turns_off_the_domain_is_the_same_window() {
    for deg in [0.0, 20.0, 180.0] {
        let ring = ring_at([25.0, 0.0], deg);
        let Surface::Procedural(p) = &ring else {
            panic!("a record")
        };
        let net = p.to_nurbs(&all()).unwrap();
        let net = net.with_period(ParamAxis::U).unwrap();
        assert_eq!(net.period(ParamAxis::U), Some(1.0));
        let across = net.swapped();
        assert_eq!(across.period(ParamAxis::V), Some(1.0));
        let kinds = [
            (ring, false),
            (Surface::Nurbs(Arc::new(net)), false),
            (Surface::Nurbs(Arc::new(across)), true),
        ];
        let (s, e) = bar(25.0);
        for (kind, (ring, swapped)) in kinds.iter().enumerate() {
            let over = |[t0, t1]: [f64; 2]| {
                let (turn, along) = ([t0, t1], [0.0, 1.0]);
                let on = if *swapped {
                    extent(along, turn)
                } else {
                    extent(turn, along)
                };
                told(&circles((ring, &on), (&s, &e)))
            };
            for [t0, t1] in [
                [0.0, 1.0],
                [0.001, 1.001],
                [0.6131, 1.6131],
                [0.25, 0.5],
                [0.1, 0.9],
                [0.7, 1.4],
                [0.001, 1.0],
            ] {
                let turn = 360.0 * (t1 - t0);
                for k in [-1000.0, -4.0, -3.0, -1.0, 0.0, 1.0, 2.0, 3.0, 7.0, 1000.0] {
                    let what = format!("{deg}, kind {kind}, {t0}..{t1} and {k} turns");
                    let found = over([t0 + k, t1 + k]);
                    assert_eq!(found.len(), 2, "{what}: {found:?}");
                    for ([z, r, long, mid], at) in found.into_iter().zip([-14.0, 14.0]) {
                        assert!((z - at).abs() < 1e-9 && (r - 25.0).abs() < 1e-9, "{what}");
                        // The parameter is the turn's only at the quarters, so a part is held to
                        // the ends' own places.
                        if turn >= 360.0 - 1e-9 {
                            assert!((long - TAU).abs() < 1e-9, "{what}: {long}");
                            continue;
                        }
                        let place = |t: f64| {
                            let t = t.rem_euclid(1.0);
                            let at = if *swapped {
                                Point2::new(0.0, t)
                            } else {
                                Point2::new(t, 0.0)
                            };
                            let p = ring.point(at);
                            fmath::atan2(p.y, p.x).to_degrees()
                        };
                        let (from, to) = (place(t0), place(t1));
                        let want = (to - from).rem_euclid(360.0);
                        let off = (long.to_degrees() - want).abs();
                        assert!(off < 1e-8, "{what}: {long} for {want}");
                        let off = (mid - from - 0.5 * want + 180.0).rem_euclid(360.0) - 180.0;
                        assert!(off.abs() < 1e-8, "{what}: middle at {mid}");
                    }
                }
            }
        }
    }
}

/// The section's own seam likewise: a window along it that is whole periods off.
#[test]
fn a_window_along_the_section_may_be_periods_off_too() {
    let ring = ring_at([25.0, 0.0], 20.0);
    let (s, e) = bar(25.0);
    assert_eq!(ring.domain().v.period(), Some(1.0));
    for k in [-3.0, 0.0, 1.0, 5.0] {
        // the ellipse from its outermost point: its tips are a quarter and three quarters on
        for ([v0, v1], n) in [
            ([0.0, 1.0], 2),
            ([0.3, 1.3], 2),
            ([0.1, 0.5], 1),
            ([0.8, 1.1], 0),
            ([0.7, 1.4], 2),
        ] {
            let on = extent([0.0, 1.0], [v0 + k, v1 + k]);
            let found = circles((&ring, &on), (&s, &e));
            assert_eq!(found.len(), n, "{v0}..{v1} and {k}: {found:?}");
        }
    }
}

/// Where the periods taken off an extent leave more of an end open than the tolerance allows on the
/// circle, or it leaves a turn that does not repeat, no part of a circle is told.
#[test]
fn a_turn_whose_ends_are_not_told_is_left() {
    let (s, e) = bar(25.0);
    // The turn over [0.1, 1.2]: its length is no number, and is off by more each time round.
    let net = turn_over([0.1, 1.2], 0.25);
    let l = net.period(ParamAxis::U).unwrap();
    let ring = Surface::Nurbs(Arc::new(net));
    let part = |k: f64| {
        let from = 0.1 + k * l;
        meet(
            &ring,
            &extent([from, from + 0.5], [0.0, 1.0]),
            &s,
            &e,
            TOL,
            TOL,
        )
    };
    assert!(part(3.0).is_some());
    assert!(part(1e12).is_none());
    let marks = [0.0, 0.25, 0.5, 0.75, 1.0];
    assert!(Held::of([0.5, 1.5], &marks, None).is_none());
    assert!(Held::of([0.5, 0.5], &marks, Some(1.0)).is_none());
    let held = Held::of([3.0, 4.0], &marks, Some(1.0)).unwrap();
    assert!(held.whole && held.steps.len() == 9);
}

/// Far out the two places on either side of an end may be one place while all the turn lies between
/// them: the ends of these windows are open by half the turn, or by more than all of it. No circle
/// is told, in either order.
#[test]
fn an_end_open_by_most_of_the_turn_is_left() {
    let (s, e) = bar(25.0);
    let ring = Surface::Nurbs(Arc::new(turn_over([0.1, 1.2], 0.25)));
    let left = |from: f64, to: f64| {
        let on = extent([from, to], [0.0, 1.0]);
        assert!(meet(&ring, &on, &s, &e, TOL, TOL).is_none(), "{from}..{to}");
        assert!(meet(&s, &e, &ring, &on, TOL, TOL).is_none(), "{from}..{to}");
    };
    let t = 7_265_807_398_824_399.0;
    for by in [-1e10, -2.0, -1.0, 0.0, 1.0, 2.0, 1e10] {
        left(t + by, t + by + 1.0);
    }
    let far = 18_014_398_509_481_984.0_f64;
    left(far, far.next_up());
}

/// What an end leaves open is gone along knot by knot, over the seam too, and is nothing told where
/// it comes to the whole turn.
#[test]
fn the_arc_an_end_may_lie_on_holds_its_marks() {
    let marks = [0.0, 0.25, 0.5, 0.75, 1.0];
    let over = about(&marks, 0.125, 0.25).unwrap();
    for t in [0.875, 1.0, 0.25] {
        assert!(over.iter().any(|&x| (x - t).abs() < 1e-12), "{t}: {over:?}");
    }
    let past = about(&marks, 0.875, 0.25).unwrap();
    for t in [0.75, 1.0, 0.125] {
        assert!(past.iter().any(|&x| (x - t).abs() < 1e-12), "{t}: {past:?}");
    }
    let whole_or_more = [0.5, 0.55, 1.36, f64::INFINITY, f64::NAN];
    assert!(
        whole_or_more
            .iter()
            .all(|&by| about(&marks, 0.5, by).is_none())
    );
}

/// The pair pays every step from one allowance: the least that tells it is far under what a pair is
/// given, less tells nothing, and a stop is seen. A section of 400 spans more is dearer.
#[test]
fn a_pair_is_told_within_its_allowance_alone() {
    let (s, e) = bar(25.0);
    let plain = turn_over([0.0, 1.0], 0.25);
    let mut long = plain.clone();
    for i in 1..400 {
        let t = f64::from(i) / 400.0;
        if i % 100 != 0 {
            long = long.insert_knot(ParamAxis::V, t, 1).unwrap();
        }
    }
    let on = extent([0.0, 1.0], [0.0, 1.0]);
    let least = |net: scx_nurbs_surface::NurbsSurface<3>| {
        let ring = Surface::Nurbs(Arc::new(net));
        let clear = Stop::new();
        let told = |units: u64, stop: &Stop| {
            let mut work = Work::new(units, stop);
            meet_within((&ring, &on), (&s, &e), TOL, TOL, &mut work).is_some()
        };
        assert!(told(ALLOWANCE, &clear));
        let (mut none, mut some) = (0, ALLOWANCE);
        assert!(!told(none, &clear));
        while some - none > 1 {
            let mid = u64::midpoint(none, some);
            if told(mid, &clear) {
                some = mid;
            } else {
                none = mid;
            }
        }
        for part in [2, 3, 10] {
            assert!(!told(some / part, &clear), "{some} / {part}");
        }
        let set = Stop::new();
        set.set();
        assert!(!told(ALLOWANCE, &set));
        some
    };
    let (short, dear) = (least(plain), least(long));
    assert!(short < ALLOWANCE / 100, "{short}");
    assert!(dear > 400 && dear < ALLOWANCE / 10, "{dear}");
}

/// An end is told by all of the circle it may lie on, not by the places read. A bar a hair off the
/// ring's axis, its offset between two of the turn's marks, leaves less of the quarter of the
/// tolerance to the end: six times the offset less.
#[test]
fn what_the_axes_leave_open_is_taken_off_an_end() {
    let net = turn_over([0.1, 1.2], 0.25);
    let l = net.period(ParamAxis::U).unwrap();
    let ring = Surface::Nurbs(Arc::new(net));
    // the most turns off that a window is told over
    let most = |x: f64| {
        let (s, e) = beside(x, 25.0);
        let told = |k: u32| {
            let from = 0.2 + f64::from(k) * l;
            let on = extent([from, from + 0.5], [0.0, 1.0]);
            meet(&ring, &on, &s, &e, TOL, TOL).is_some()
        };
        let (mut some, mut none) = (1, u32::MAX);
        assert!(told(some) && !told(none), "{x}");
        while none - some > 1 {
            let mid = u32::midpoint(some, none);
            if told(mid) {
                some = mid;
            } else {
                none = mid;
            }
        }
        f64::from(some)
    };
    let own = most(0.0);
    for x in [1e-7_f64, -1e-7, 2e-7] {
        let left = 1.0 - 6.0 * x.abs() / (0.25 * TOL);
        let share = most(x) / own;
        assert!(share <= left + 0.01 && share > 0.5 * left, "{x}: {share}");
    }
}

/// A window a little longer than the turn, its start not told exactly once it is carried back, holds
/// whole circles however far apart the axes are within the slack: none has an end to tell. One that
/// ends as loosely is left there.
#[test]
fn a_whole_turn_has_no_end_to_tell() {
    let net = turn_over([0.1, 1.2], 0.25);
    let marks = net.knot_vector(ParamAxis::U).knots().to_vec();
    let l = net.period(ParamAxis::U).unwrap();
    let ring = Surface::Nurbs(Arc::new(net));
    let by = 1e-3 / 3.0;
    let longer = [0.1 - by, 0.1 + l + by];
    let short = [0.1 - by, 0.1 + 0.5 * l];
    for (window, whole) in [(longer, true), (short, false)] {
        let held = Held::of(window, &marks, Some(l)).unwrap();
        assert_eq!(held.whole, whole);
        assert!(!held.open.unwrap().is_empty(), "an end is open");
        for x in [0.0, 1e-6] {
            let (s, e) = beside(x, 25.0);
            let on = extent(window, [0.0, 1.0]);
            let found = meet(&ring, &on, &s, &e, TOL, TOL);
            assert_eq!(found.is_some(), whole || x == 0.0, "{window:?} {x}");
            let Some(Intersection::Pieces { curves, .. }) = found else {
                continue;
            };
            assert_eq!(curves.len(), 2);
            for c in &curves {
                let turned = c.span.length();
                assert_eq!((turned - TAU).abs() < 1e-9, whole, "{turned}");
            }
        }
    }
}

/// A section that crosses the radius 25 again and again on its way up, of `n` control points.
fn wavy(n: i32) -> Procedural {
    let points = (0..n)
        .map(|i| {
            let out = if i % 2 == 0 { 0.5 } else { -0.5 };
            [
                25.0 + out,
                0.0,
                -10.0 + 20.0 * f64::from(i) / f64::from(n - 1),
            ]
        })
        .collect();
    let mut knots = vec![0.0; 2];
    knots.extend((0..=n - 2).map(|i| f64::from(i) / f64::from(n - 2)));
    knots.extend([1.0; 2]);
    let curve = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap();
    let r = Revolution::from_generator(
        &Generator::Nurbs(Arc::new(curve)),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        UnitVec3::Z,
    );
    Procedural::new(r.unwrap()).unwrap()
}

/// A long generator is paid for before it is made: under its price nothing is told, whatever is left.
#[test]
fn a_long_generator_is_paid_for_first() {
    let (s, e) = bar(40.0);
    let long = wavy(20_000);
    let Definition::Revolution(r) = long.definition() else {
        panic!("a revolution")
    };
    assert_eq!(
        r.generator_points(),
        r.generator_nurbs().unwrap().points().len()
    );
    let price = PASSES * pass(20_000) + WALKS;
    let ring = Surface::Procedural(Arc::new(long));
    let clear = Stop::new();
    for units in [0, 1, 100, price - 1] {
        let mut work = Work::new(units, &clear);
        assert!(
            Turned::of(&ring, &all(), TOL, &mut work).is_none(),
            "{units}"
        );
        let mut work = Work::new(units, &clear);
        assert!(meet_within((&ring, &all()), (&s, &e), TOL, TOL, &mut work).is_none());
        assert_eq!(work.left(), 0, "{units}");
    }
    let mut work = Work::new(price, &clear);
    assert!(Turned::of(&ring, &all(), TOL, &mut work).is_some());
    assert_eq!(work.left(), 0);
}

/// Many circles over a narrow window, whose ends are open: the turn's marks are gone through once for
/// the pair, not again for each circle.
#[test]
fn a_narrow_window_on_many_circles_reads_its_marks_once() {
    let (s, e) = bar(25.0);
    let plain = laid_over(&wavy(22).to_nurbs(&all()).unwrap(), [0.1, 1.2], 0.25);
    let l = plain.period(ParamAxis::U).unwrap();
    let from = 0.3003 + 3.0 * l;
    let on = extent([from, from + 0.0001], [0.0, 1.0]);
    let took = |parts: i32| {
        let mut net = plain.clone();
        for i in 1..parts {
            let t = 0.1 + 1.1 * f64::from(i) / f64::from(parts);
            if i * 4 % parts != 0 {
                // twice: read as a turn, it is in Bezier pieces
                net = net.insert_knot(ParamAxis::U, t, 2).unwrap();
            }
        }
        let marks = net.knot_vector(ParamAxis::U).knots().len();
        let first = (PROVED + PASSES) * pass(net.points().points().len()) + WALKS * pass(marks);
        let ring = Surface::Nurbs(Arc::new(net));
        let clear = Stop::new();
        let mut work = Work::new(ALLOWANCE, &clear);
        let turned = Turned::of(&ring, &on, TOL, &mut work).unwrap();
        assert_eq!(turned.held.open.unwrap().len(), 2);
        let mut work = Work::new(ALLOWANCE, &clear);
        let found = meet_within((&ring, &on), (&s, &e), TOL, TOL, &mut work);
        let Some(Intersection::Pieces { curves, .. }) = found else {
            panic!("not told: {found:?}, {} left", work.left())
        };
        // one at each of its 19 inner knots, and one inside its first span and its last
        assert_eq!(curves.len(), 21);
        ALLOWANCE - work.left() - first
    };
    assert_eq!(took(4), took(100));
}

/// A caller's stop is looked at before each pair, a closed form's too.
#[test]
fn a_stop_is_seen_before_a_pair() {
    let (s, e) = bar(25.0);
    let ring = ring_at([25.0, 0.0], 0.0);
    let acc = [scx_num::units::Accuracy::ZERO; 2];
    let res = scx_num::units::Resolution::new(mm(TOL)).unwrap();
    let stop = Stop::new();
    let ask = |stop: &Stop| {
        let budget = &mut Budget::unlimited();
        crate::intersect(&ring, &all(), &s, &e, acc, res, mm(TOL), budget, stop)
    };
    assert!(matches!(ask(&stop), Ok(crate::Answer::Closed(_))));
    stop.set();
    assert!(matches!(ask(&stop), Err(crate::SsiError::Stopped)));
}

/// The net of the elliptic ring at 20 degrees that repeats, its turn laid over `[lo, hi]` with the
/// last quarter in the share `g` of it, every pole and weight as it is.
fn turn_over([lo, hi]: [f64; 2], g: f64) -> scx_nurbs_surface::NurbsSurface<3> {
    let Surface::Procedural(p) = ring_at([25.0, 0.0], 20.0) else {
        panic!("a record")
    };
    laid_over(&p.to_nurbs(&all()).unwrap(), [lo, hi], g)
}

/// `net`, a whole turn along `u` in quarters, laid so.
fn laid_over(
    net: &scx_nurbs_surface::NurbsSurface<3>,
    [lo, hi]: [f64; 2],
    g: f64,
) -> scx_nurbs_surface::NurbsSurface<3> {
    let old = net.knot_vector(ParamAxis::U);
    let at = |t: f64| {
        let t = if (t - 0.75).abs() < 1e-9 { 1.0 - g } else { t };
        if t >= 1.0 { hi } else { lo + t * (hi - lo) }
    };
    let knots = old.knots().iter().map(|&t| at(t)).collect();
    let knots = KnotVector::new(old.degree(), knots).unwrap();
    let net = net.laid(ParamAxis::U, knots, 1).unwrap();
    net.with_period(ParamAxis::U).unwrap()
}

/// A quarter of the ring in a stretch of its parameter no longer than a few roundings far out: a
/// window that stops short of it holds three quarters, and one that holds it alone holds a quarter,
/// however many periods off, on the net and on it with its directions swapped, both ways round.
#[test]
fn a_quarter_in_a_short_stretch_is_not_taken_for_none() {
    let (s, e) = bar(25.0);
    for g in [0.25, 1.0 / 1_073_741_824.0, 1.0 / 2_147_483_648.0] {
        let net = turn_over([0.0, 1.0], g);
        for swapped in [false, true] {
            let made = |net: &scx_nurbs_surface::NurbsSurface<3>| {
                let net = if swapped { net.swapped() } else { net.clone() };
                Surface::Nurbs(Arc::new(net))
            };
            // One rounding of a parameter in the short stretch is 5e-6 mm along the circle.
            let (ring, even) = (made(&net), made(&turn_over([0.0, 1.0], 0.25)));
            for k in [-1_048_576.0, -3.0, 0.0, 1.0, 1_048_576.0] {
                for ([t0, t1], turn, middle) in [
                    ([0.0, 1.0 - g], 270.0, 155.0),
                    ([1.0 - g, 1.0], 90.0, 335.0),
                    // over the seam, the short quarter and the first
                    ([1.0 - g, 1.25], 180.0, 20.0),
                    ([0.0, 1.0], 360.0, 0.0),
                    ([1.0 - g, 2.0 - g], 360.0, 0.0),
                ] {
                    let (turned, along) = ([t0 + k, t1 + k], [0.0, 1.0]);
                    let on = if swapped {
                        extent(along, turned)
                    } else {
                        extent(turned, along)
                    };
                    let what = format!("{g:e}, swapped {swapped}, {k} turns, {t0}..{t1}");
                    let found = told(&circles_on((&ring, &on), (&s, &e), &even));
                    assert_eq!(found.len(), 2, "{what}: {found:?}");
                    for ([z, _, long, mid], at) in found.into_iter().zip([-14.0, 14.0]) {
                        assert!((z - at).abs() < 1e-9, "{what}: {z}");
                        assert!((long.to_degrees() - turn).abs() < 1e-7, "{what}: {long}");
                        let off = (mid - middle + 180.0).rem_euclid(360.0) - 180.0;
                        assert!(turn == 360.0 || off.abs() < 1e-7, "{what}: {mid}");
                    }
                }
            }
        }
    }
}

/// A window whose end is so little short of a seam that the turn before rounds it onto the domain's
/// end is told from the seam, on either parameter: a face's extent is rounded outward.
#[test]
fn a_window_from_a_hair_before_the_seam_is_told() {
    let (s, e) = bar(25.0);
    let ring = Surface::Nurbs(Arc::new(turn_over([0.0, 1.0], 0.25)));
    let hair = 2e-300;
    let whole = [-hair, 1.0_f64.next_up()];
    for (on, turn) in [
        (extent(whole, [0.0, 1.0]), 360.0),
        (extent([-hair, 0.5], [0.0, 1.0]), 180.0),
        (extent([-1.0, -hair], [0.0, 1.0]), 360.0),
        (extent([-0.5, -hair], [0.0, 1.0]), 180.0),
    ] {
        let found = told(&circles((&ring, &on), (&s, &e)));
        assert_eq!(found.len(), 2, "{on:?}: {found:?}");
        for [_, _, long, _] in found {
            assert!((long.to_degrees() - turn).abs() < 1e-7, "{on:?}: {long}");
        }
    }
    let Surface::Procedural(p) = ring_at([25.0, 0.0], 0.0) else {
        panic!("a record")
    };
    let net = p.to_nurbs(&all()).unwrap();
    let ring = Surface::Nurbs(Arc::new(net.with_period(ParamAxis::V).unwrap()));
    let on = extent([0.0, 1.0], whole);
    assert_eq!(circles((&ring, &on), (&s, &e)).len(), 2);
}

/// The bar's place in a short stretch of the section's own parameter: a window that stops before it
/// does not hold it, however many periods off.
#[test]
fn a_tip_in_a_short_stretch_of_the_section_is_held_by_its_own_window_alone() {
    let (s, e) = bar(25.0);
    let g = 1.0 / 1024.0;
    let Surface::Procedural(p) = ring_at([25.0, 0.0], 0.0) else {
        panic!("a record")
    };
    let net = p.to_nurbs(&all()).unwrap();
    // the section's lower outer quarter, from the tip to the outer end, in the last `g`
    let old = net.knot_vector(ParamAxis::V);
    let at = |t: &f64| {
        if (*t - 0.75).abs() < 1e-9 {
            1.0 - g
        } else {
            *t
        }
    };
    let knots = KnotVector::new(old.degree(), old.knots().iter().map(at).collect()).unwrap();
    let net = net.laid(ParamAxis::V, knots, 1).unwrap();
    let ring = Surface::Nurbs(Arc::new(net.with_period(ParamAxis::V).unwrap()));
    for k in [0.0, 5.0, 1_073_741_824.0] {
        for ([v0, v1], n) in [
            ([0.0, 1.0], 2),
            ([1.0 - 0.5 * g, 1.125], 0),
            ([1.0 - 0.5 * g, 1.5], 1),
            ([0.5, 1.0], 1),
        ] {
            let on = extent([0.0, 1.0], [v0 + k, v1 + k]);
            let found = circles((&ring, &on), (&s, &e));
            assert_eq!(found.len(), n, "{v0}..{v1} and {k}: {found:?}");
        }
    }
}

/// The farthest any point of `c` stands from either surface.
fn farthest(c: &IntersectionCurve, on: [&Surface; 2]) -> f64 {
    let mut most = 0.0_f64;
    for i in 0..=48 {
        let p = c
            .curve
            .point(c.span.min() + c.span.length() * f64::from(i) / 48.0);
        for s in on {
            let uv = s
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            most = most.max((s.point(uv.foot().at) - p).length());
        }
    }
    most
}

/// A touch across a gap or a dip stands off both surfaces, and says by how much at most, on one axis
/// and on two a hair apart.
#[test]
fn a_touch_states_its_distance_from_the_surfaces() {
    for (dip, aside) in [
        (5e-6, 0.0),
        (-5e-6, 0.0),
        (5e-6, 2e-6),
        (-5e-6, 2e-6),
        (0.0, 2e-6),
    ] {
        let ring = ring_at([31.0 - dip, 0.0], 0.0);
        let (s, e) = beside(aside, 25.0);
        for (a, ae, b, be) in [(&ring, &all(), &s, &e), (&s, &e, &ring, &all())] {
            let Some(Intersection::Pieces { curves, .. }) = meet(a, ae, b, be, TOL, TOL) else {
                panic!("not told: {dip} {aside}")
            };
            assert_eq!(curves.len(), 1, "{dip} {aside}");
            let c = &curves[0];
            assert_eq!(c.contact, Contact::Tangent);
            let (off, said) = (farthest(c, [a, b]), c.on_surfaces.unwrap().mm());
            assert!(off <= said, "{dip} {aside}: {off} over {said}");
            assert!(said <= dip.abs() + aside + 1e-9, "{dip} {aside}: {said}");
            assert_eq!(c.near.mm(), said);
        }
    }
}

/// Two axes 2e-6 apart: the dip is that much deeper on one side of them than on the other. Where it
/// is thinner than the resolution on the one and not on the other, neither one touch nor two
/// crossings is right all the way round.
#[test]
fn a_dip_on_both_sides_of_the_resolution_is_left() {
    let (s, e) = beside(2e-6, 25.0);
    let of = |dip: f64| {
        let ring = ring_at([31.0 - dip, 0.0], 0.0);
        let one = meet(&ring, &all(), &s, &e, TOL, TOL);
        let two = meet(&s, &e, &ring, &all(), TOL, TOL);
        let count = |x: Option<Intersection>| match x {
            Some(Intersection::Pieces { curves, .. }) => Some(curves.len()),
            Some(Intersection::Empty) => Some(0),
            _ => None,
        };
        let (one, two) = (count(one), count(two));
        assert_eq!(one, two, "{dip}");
        one
    };
    assert_eq!(of(7.9e-6), Some(1));
    for dip in [8.1e-6, 9.5e-6, 1e-5, 1.001e-5, 1.1e-5, 1.19e-5] {
        assert_eq!(of(dip), None, "{dip}");
    }
    assert_eq!(of(1.21e-5), Some(2));
}

/// The same for a corner of the section that dips in: its two crossings are never one touch, and are
/// told apart only where the dip is the resolution all the way round.
#[test]
fn a_corner_that_dips_in_by_the_resolution_on_one_side_alone_is_left() {
    let ring = |dip: f64| {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let at = 25.0 - dip;
        let points = vec![
            [at + 6.0, 0.0, -14.0],
            [at, 0.0, 0.0],
            [at + 6.0, 0.0, 14.0],
        ];
        let g = Generator::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let r = Revolution::from_generator(&g, over, Point3::ORIGIN, UnitVec3::Z).unwrap();
        Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
    };
    for (aside, dip, n) in [
        (0.0, 1.001e-5, Some(2)),
        (0.0, 0.1, Some(2)),
        (2e-6, 1.001e-5, None),
        (2e-6, 1.19e-5, None),
        (2e-6, 1.21e-5, Some(2)),
    ] {
        let (s, e) = beside(aside, 25.0);
        let ring = ring(dip);
        let found = match meet(&ring, &all(), &s, &e, TOL, TOL) {
            Some(Intersection::Pieces { curves, .. }) => Some(curves.len()),
            Some(Intersection::Empty) => Some(0),
            _ => None,
        };
        assert_eq!(found, n, "{aside} {dip}");
    }
}
