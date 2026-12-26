// Written for solidcorex. Apache-2.0.
//! `hole_rim_over_round`'s chamfer rails, held to their distance at every point (rows `PF1992`,
//! `PF6732`): the body's volume alone would not show a rail that hooks near the seam.

use scx_brep::EdgeShape;
use scx_lab::case::Value;
use scx_lab::run::{Mode, shown_body, surface_kind};
use scx_lab::{Point, load};
use scx_num::fmath;
use scx_num::vector3d::Point3;

const CASE: &str = include_str!("../cases/hole_rim_over_round.rhai");
/// The hole's radius, and the round's; the round's axis is `x = 10, z = 0`, along `y`.
const HOLE: f64 = 5.0;
const ROUND: f64 = 10.0;
/// How far a rail may lie from its exact curve: the kernel's zone.
const ZONE: f64 = 1e-5;

/// The top's height at `x`, and its slope: the round up to `x = 10`, flat past it.
fn top(x: f64) -> (f64, f64) {
    let off = (ROUND - x).max(0.0);
    let z = (ROUND * ROUND - off * off).sqrt();
    (z, off / z)
}

/// Simpson's rule over `[a, b]`.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 200;
    let h = (b - a) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let weight = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(a + h * f64::from(i))
        })
        .sum();
    sum * h / 3.0
}

/// The root of `f` nearest `from`, by Newton with a central difference.
fn root(from: f64, f: impl Fn(f64) -> f64) -> f64 {
    let mut x = from;
    for _ in 0..50 {
        let slope = (f(x + 1e-6) - f(x - 1e-6)) / 2e-6;
        x -= f(x) / slope;
    }
    assert!(f(x).abs() < 1e-9, "no plane square to the rim: {}", f(x));
    x
}

/// The rim at the angle `a` about the hole's axis `x = hx`: `x`, height, and its tangent's `z`
/// over the hole's radius (the tangent is `HOLE (-sin a, cos a, rise)`).
fn rim(hx: f64, a: f64) -> (f64, f64, f64) {
    let x = hx + HOLE * fmath::cos(a);
    let (z, slope) = top(x);
    (x, z, -slope * fmath::sin(a))
}

/// The length along the top (flat, then round) from the rim to its point over `(x, y)`, `y`
/// from the hole's axis, in the plane square to the rim through that point.
fn along_top(hx: f64, x: f64, y: f64) -> f64 {
    let z = top(x).0;
    let a = root(fmath::atan2(y, x - hx), |a| {
        let (cx, cz, rise) = rim(hx, a);
        -fmath::sin(a) * (x - cx) + fmath::cos(a) * (y - HOLE * fmath::sin(a)) + rise * (z - cz)
    });
    let (cx, _, rise) = rim(hx, a);
    if x >= ROUND && cx >= ROUND {
        return fmath::hypot(x - cx, y - HOLE * fmath::sin(a));
    }
    // over x, from the plane's own equation
    let speed = |x: f64| {
        let slope = top(x).1;
        let across = (fmath::sin(a) - rise * slope) / fmath::cos(a);
        (1.0 + slope * slope + across * across).sqrt()
    };
    // in two at the tangent line, where the curvature steps
    let line = ROUND.clamp(x, cx.max(x));
    integral(x, line, speed) + integral(line, cx, speed)
}

/// The length down the hole's wall from the rim to its point at the angle `b` and height `z`,
/// in the plane square to the rim through that point.
fn along_wall(hx: f64, b: f64, z: f64) -> f64 {
    let a = root(b, |a| {
        let (_, cz, rise) = rim(hx, a);
        HOLE * fmath::sin(b - a) + rise * (z - cz)
    });
    let (_, cz, rise) = rim(hx, a);
    integral(z, cz, |z| {
        let sine = -rise * (z - cz) / HOLE;
        (1.0 + rise * rise / (1.0 - sine * sine)).sqrt()
    })
}

/// How far `length` at `(p, q)` is from `asked`, and how far a point within [`ZONE`] of the
/// exact rail may be: the zone times the length's gradient there.
fn miss(asked: f64, (p, q): (f64, f64), length: impl Fn(f64, f64) -> f64) -> (f64, f64) {
    let h = 1e-5;
    let dp = (length(p + h, q) - length(p - h, q)) / (2.0 * h);
    let dq = (length(p, q + h) - length(p, q - h)) / (2.0 * h);
    ((length(p, q) - asked).abs(), ZONE * fmath::hypot(dp, dq))
}

/// Every rail of the chamfer `d` at `hx` holds `d` along its face, and lies on it.
fn rails_hold(hx: f64, d: f64, nurbs: &str) {
    let mut at = Point::new();
    for (k, v) in [("R", ROUND), ("hx", hx), ("d", d)] {
        at.insert(k.to_string(), Value::Num(v));
    }
    for (k, v) in [("nurbs", nurbs), ("second", "chamfer")] {
        at.insert(k.to_string(), Value::Text(v.to_string()));
    }
    let body = shown_body(&load(CASE, &at).unwrap(), Mode::Sample).unwrap();
    let mut read = [0; 2];
    for e in body.edges() {
        let made = e
            .fins()
            .filter(|f| {
                // the chamfer across the flat top is an exact cone, and nothing else here is one
                let kind = surface_kind(body.face(f.face).unwrap().surface());
                kind == "procedural" || kind == "cone"
            })
            .count();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        // a rail bounds one face the chamfer made, a rib between two of them two
        if made != 1 {
            continue;
        }
        for i in 0..=1000 {
            let p: Point3 = curve.point(interval.min() + interval.length() * f64::from(i) / 1000.0);
            let (x, y) = (p.x - hx, p.y - 25.0);
            let r = fmath::hypot(x, y);
            let on_wall = r < HOLE + 0.1;
            let (off, (err, may)) = if on_wall {
                let at = (HOLE * fmath::atan2(y, x), p.z);
                let length = |s: f64, z: f64| along_wall(hx, s / HOLE, z);
                ((r - HOLE).abs(), miss(d, at, length))
            } else {
                let length = |x: f64, y: f64| along_top(hx, x, y);
                ((p.z - top(p.x).0).abs(), miss(d, (p.x, y), length))
            };
            let what = format!("hx {hx} nurbs {nurbs} {:?} {p:?}", e.id());
            // the height over a steep round moves faster than the point does
            let steep = if on_wall { 0.0 } else { top(p.x).1 };
            assert!(
                off <= ZONE * (1.0 + steep),
                "{what}: off its face by {off:e}"
            );
            assert!(
                err <= may,
                "{what}: {err:e} from the distance, may be {may:e}"
            );
            read[usize::from(on_wall)] += 1;
        }
    }
    assert!(read.iter().all(|n| *n > 1000), "rails read: {read:?}");
}

#[test]
fn each_rail_stands_its_distance_from_the_rim_across_the_rounds_tangent_line() {
    for hx in [11.0, 13.0] {
        for nurbs in ["off", "on"] {
            rails_hold(hx, 8.1, nurbs);
        }
    }
}
