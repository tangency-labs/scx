// Written for solidcorex. Apache-2.0.
//! The lengths a search runs up are never over the sum of their parts, told exactly.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use scx_curve::Line;
use scx_num::frame::Frame;

use super::*;
use crate::plane::Plane;
use crate::surface::Surface;

const Z: f64 = 1e-5;

/// The sign of `a - (the sum of parts)`, exact: each addition's rounding is kept as a part of its
/// own (Knuth's two-sum), largest last.
fn against(a: f64, parts: &[f64]) -> f64 {
    let mut kept: Vec<f64> = Vec::new();
    for x in core::iter::once(a).chain(parts.iter().map(|p| -p)) {
        let mut q = x;
        let mut next = Vec::new();
        for e in kept {
            let s = q + e;
            let t = s - q;
            let lost = (q - (s - t)) + (e - t);
            if lost != 0.0 {
                next.push(lost);
            }
            q = s;
        }
        next.push(q);
        kept = next;
    }
    kept.iter()
        .rev()
        .copied()
        .find(|e| *e != 0.0)
        .unwrap_or(0.0)
}

/// The least number over the exact sum of the parts, all positive.
fn just_over(parts: &[f64]) -> f64 {
    let mut s: f64 = parts.iter().sum();
    while against(s, parts) > 0.0 {
        s = s.next_down();
    }
    while against(s, parts) <= 0.0 {
        s = s.next_up();
    }
    s
}

/// Whether adding the parts one after the other, each sum rounded to the nearest, goes over their sum.
fn plain_goes_over(parts: &[f64]) -> bool {
    against(parts.iter().sum(), parts) > 0.0
}

/// Lengths no step of the searches divides evenly.
fn lengths() -> impl Iterator<Item = f64> {
    (1..=40).map(|i| f64::from(i) / 7.0)
}

/// The line from the origin that comes `x` along and `z` up over its parameter `0..1`.
fn line(x: f64, z: f64) -> Vec<Hb> {
    vec![
        ([0.0, 0.0, 0.0, 1.0], [0.0; 4]),
        ([x, 0.0, z, 1.0], [0.0; 4]),
    ]
}

/// How long the line stays in the zone from its start on, asked up to `limit`.
fn stay(net: &[Hb], limit: f64) -> [f64; 2] {
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let target = Target::of(&Surface::Plane(Plane::new(frame))).unwrap();
    let curve = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap());
    let law = Law {
        curve: &curve,
        over: [0.0, 1.0],
        net: Some(net.to_vec()),
        rate: 1.0,
        length: polygon(net)[1],
    };
    asked(|work| law.stays(&target, (0.0, true), (Z, 0.0), limit, work))
}

fn asked<T>(f: impl FnOnce(&mut Work<'_>) -> Result<T, SurfaceError>) -> T {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    f(&mut Work {
        budget: &mut budget,
        stop: &stop,
    })
    .unwrap()
}

fn least_of(net: &[Hb], a: f64, b: f64) -> f64 {
    asked(|work| length(&restrict(net, a, b), work))[0]
}

/// `least` is the parts' sum from below, and no more under it than the additions round.
fn is_their_sum_from_below(least: f64, parts: &[f64]) {
    assert!(against(least, parts) <= 0.0, "{least} is over {parts:?}");
    assert!(
        least > just_over(parts) * (1.0 - 1e-13),
        "{least}: {parts:?}"
    );
}

#[test]
fn a_length_from_below_stays_below_however_many_are_added() {
    // Each is three quarters of the last place of 1, which the nearest sum takes as a whole one.
    let bit = 1.5 * (0.5 * f64::EPSILON);
    let parts = [vec![1.0], vec![bit; 1000]].concat();
    assert!(plain_goes_over(&parts));
    let sum = parts.iter().fold(0.0, |s, p| down_by(s, *p));
    assert!(against(sum, &parts) <= 0.0);
    // Zero stays zero, and adds nothing to round.
    assert_eq!(down_by(0.0, 0.0).to_bits(), 0);
    assert_eq!(down_by(0.0, 0.3).to_bits(), 0.3_f64.to_bits());
    assert_eq!(down_by(0.3, 0.0).to_bits(), 0.3_f64.to_bits());
}

/// A point on the line: the search halves towards it and proves each half before it clear, so
/// what is clear comes to the sum of the halves, and never to more than that.
#[test]
fn a_miss_is_proved_for_no_more_than_the_parts_it_cleared() {
    let mut over = 0;
    for x in lengths() {
        let (net, p) = (line(1.0, 0.0), Vec3::new(x, 0.0, 0.0));
        let (start, speed) = net_at(&net, 0.0).unwrap();
        let (mut c, d) = (0.0, (p - start).length() / speed.length());
        let mut parts = Vec::new();
        for _ in 0..39 {
            let mid = 0.5 * (c + d);
            parts.push(polygon(&restrict(&net, c, mid))[0]);
            c = mid;
        }
        let clear = |most: f64| asked(|work| misses(&net, (0.0, 1.0), (p, Vec3::ZERO), most, work));
        let most = just_over(&parts);
        assert!(clear(most * (1.0 - 1e-13)), "{x}");
        assert!(!clear(most), "{x}");
        over += usize::from(plain_goes_over(&parts));
    }
    assert!(over > 0, "no length tells the sums apart");
}

/// A line in the plane, asked for ever longer: each time twice the parameter as far.
#[test]
fn a_stay_is_no_longer_than_the_parts_proved_within_the_zone() {
    let mut over = 0;
    for x in lengths() {
        let net = line(x, 0.0);
        let (mut a, mut step, mut parts) = (0.0, 1.0, Vec::new());
        for _ in 0..20 {
            parts.push(least_of(&net, a, a + step));
            (a, step) = (a + step, 2.0 * step);
            let [least, _] = stay(&net, 0.9 * just_over(&parts));
            is_their_sum_from_below(least, &parts);
            over += usize::from(plain_goes_over(&parts));
        }
    }
    assert!(over > 0, "no length tells the sums apart");
}

/// A line that is out of the zone from its parameter 2.5 on. It is within over `0..1`, then over the
/// first half of `1..3`; the next quarter ends on the zone's edge, which is not told, so the length
/// proved ends at 2.
#[test]
fn a_stay_up_to_the_zones_edge_is_no_longer_than_its_parts() {
    let mut over = 0;
    for x in lengths() {
        let net = line(x, Z / 2.5);
        let parts = [least_of(&net, 0.0, 1.0), least_of(&net, 1.0, 2.0)];
        let [least, most] = stay(&net, 100.0 * x);
        is_their_sum_from_below(least, &parts);
        assert!(most >= 2.5 * x && most < 2.6 * x, "{most}");
        over += usize::from(plain_goes_over(&parts));
    }
    assert!(over > 0, "no length tells the sums apart");
}

/// The quadratic through (0, 0, 0), (-a/2, 2, 0) and (a, 0, 0) is at (0, 1, 0) in its middle, so the tube
/// about its chord doesn't leave that point out. From a chord of 1e155 on, the square of its length is past
/// the largest double: that proves nothing, and neither does a point or a pole as far away.
#[test]
fn a_tube_about_a_chord_past_all_squares_proves_nothing() {
    let pole = |x: f64, y: f64| ([x, y, 0.0, 1.0], [0.0; 4]);
    let on = Vec3::new(0.0, 1.0, 0.0);
    for a in [1.0, 1e153, 1e155, 1e200, 1e308] {
        let net = [pole(0.0, 0.0), pole(-0.5 * a, 2.0), pole(a, 0.0)];
        let off = tube(&net, on);
        assert!(off.is_none_or(|off| off <= 0.0), "{a:e}: {off:?}");
        assert_eq!(off.is_none(), a > 1e154, "{a:e}: {off:?}");
    }
    let net = |x: f64| [pole(0.0, 0.0), pole(x, 2.0), pole(1.0, 0.0)];
    assert_eq!(tube(&net(0.5), Vec3::new(1e200, 1e200, 0.0)), None);
    assert_eq!(tube(&net(-1e200), on), None);
    assert!(tube(&net(0.5), Vec3::new(0.0, 9.0, 0.0)).is_some_and(|off| off > 6.9));
}
