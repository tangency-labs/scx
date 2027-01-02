// Written for solidcorex. Apache-2.0.
//! Truth for a plane along the sweep: the pin's `plane_patch` and sweep-parallel tests
//! (`surf_of_extrusion/p2.rs`), each answer checked against its closed form: a polyline's
//! crossing by a plane is a ratio of its vertices' heights, a strip's area its width times
//! the sweep.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Closed, Extrusion, Plane, Procedural, Surface};

use super::super::super::section::Order;
use super::super::super::{Contact, Intersection, IntersectionCurve, Overlap, intersect};
use super::stands_alone;

const TOL: f64 = 1e-9;

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(TOL)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(TOL)).unwrap()
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Extent2d {
    Extent2d::from_bounds(x0, y0, x1, y1).unwrap()
}

/// The plane through `o` with normal `z` and first axis `x`.
fn plane(o: Point3, z: Vec3, x: Vec3) -> Surface {
    Surface::Plane(Plane::new(Frame::new(o, z, x).unwrap()))
}

/// The plane `z = 0`, uv its `x` and `y`.
fn ground() -> Surface {
    plane(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X)
}

/// The polyline through `pts` (degree 1, a knot at each vertex) swept along `along` over
/// `v`, and its extent.
fn polyline(pts: &[[f64; 3]], along: Vec3, v: [f64; 2]) -> (Surface, Extent2d) {
    let n = pts.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), pts.to_vec(), None).unwrap();
    swept(c, along, v)
}

fn swept(c: NurbsCurve<3>, along: Vec3, v: [f64; 2]) -> (Surface, Extent2d) {
    let d = c.domain();
    let u = Extent1d::new(d.min(), d.max()).unwrap();
    let v = Extent1d::new(v[0], v[1]).unwrap();
    let e = Extrusion::new(&Curve::Nurbs(Arc::new(c)), u, along, v).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(e).unwrap()));
    (s, rect(u.min(), v.min(), u.max(), v.max()))
}

fn area(poly: &[Point2]) -> f64 {
    0.5 * poly
        .iter()
        .zip(poly.iter().cycle().skip(1))
        .map(|(p, q)| p.x * q.y - p.y * q.x)
        .sum::<f64>()
}

/// The ends of `c` over its span.
fn ends(c: &IntersectionCurve) -> [Point3; 2] {
    [c.curve.point(c.span.min()), c.curve.point(c.span.max())]
}

fn near(p: Point3, q: [f64; 3]) -> bool {
    (p - Point3::new(q[0], q[1], q[2])).length() <= 1e-12 * (1.0 + q[0].abs().max(q[1].abs()))
}

/// The overlaps' area in the plane's uv, each piece's vertices on both surfaces checked to
/// be one point.
fn plane_area(s: &Surface, p: &Surface, o: &[Overlap]) -> f64 {
    for piece in o {
        assert_eq!(piece.on_a.len(), piece.on_b.len());
        for (a, b) in piece.on_a.iter().zip(&piece.on_b) {
            assert!((s.point(*a) - p.point(*b)).length() <= 1e-12, "{a:?} {b:?}");
        }
    }
    o.iter().map(|x| area(&x.on_b).abs()).sum()
}

/// The `x` of each curve, checking each is a transversal line in `z = 0` along `y` over
/// `[-5, 5]`: a crossing directrix, or a range's end at a crease inside the sweep's extent
/// (PF1075, the pin's `RegionBoundary` there), in the order given.
fn directrices(curves: &[IntersectionCurve]) -> Vec<f64> {
    curves
        .iter()
        .map(|c| {
            assert_eq!(c.contact, Contact::Transversal, "{c:?}");
            let [a, b] = ends(c);
            assert!(
                near(a, [a.x, a.y, 0.0]) && near(b, [a.x, b.y, 0.0]),
                "{c:?}"
            );
            assert!(
                (a.y.abs() - 5.0).abs() <= 1e-12 && (a.y + b.y).abs() <= 1e-12,
                "{c:?}"
            );
            a.x
        })
        .collect()
}

fn general(got: &Closed<Intersection>) -> bool {
    matches!(got, Closed::General)
}

/// The pin's `plane_parallel_to_the_extrusion_gives_directrices`: a quadratic arc from
/// `(1, 0)` to `(0, 1)` swept along `2 z`, the plane `x = 1/2` crossing it once: one
/// crossing line at `x = 1/2`, `z` over `[0, 2]`, through the arc's point there.
#[test]
fn plane_parallel_to_the_extrusion_gives_directrices() {
    let c = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    let (s, se) = swept(c, Vec3::new(0.0, 0.0, 2.0), [0.0, 1.0]);
    let p = plane(Point3::new(0.5, 0.0, 0.0), Vec3::X, Vec3::Y);
    let got = intersect(&s, &se, &p, &rect(-5.0, -5.0, 5.0, 5.0), acc(), res());
    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
        panic!("{got:?}");
    };
    assert_eq!((curves.len(), points.len()), (1, 0));
    let c = &curves[0];
    assert_eq!(c.contact, Contact::Transversal);
    // x(t) = 1 - t^2 = 1/2 at t = 1/sqrt 2, y(t) = 2 t (1 - t) + t^2 = 2 t - t^2.
    let t = core::f64::consts::FRAC_1_SQRT_2;
    let y = 2.0 * t - t * t;
    let [a, b] = ends(c);
    let (lo, hi) = if a.z < b.z { (a, b) } else { (b, a) };
    assert!(near(lo, [0.5, y, 0.0]), "{lo:?}");
    assert!(near(hi, [0.5, y, 2.0]), "{hi:?}");
    // Along `n_s x n_p = E (G' . n)`: the arc runs to `-x` there, so down the sweep.
    assert!(a.z > b.z);
}

/// The pin's `parallel_directrix_respects_the_requested_plane_domain`: the directrix at
/// plane `u = 0` misses a plane extent from `u = 1/4`; inside one from `u = -1/4` it is cut
/// to the extent's `v` in `[1/4, 3/4]`.
#[test]
fn parallel_directrix_respects_the_requested_plane_domain() {
    let (s, se) = polyline(
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        Vec3::Z,
        [0.0, 1.0],
    );
    // uv: (y, z).
    let p = plane(Point3::new(0.5, 0.0, 0.0), Vec3::X, Vec3::Y);
    let miss = intersect(&s, &se, &p, &rect(0.25, 0.25, 1.0, 0.75), acc(), res());
    assert!(
        matches!(miss, Closed::Solved(Intersection::Empty)),
        "{miss:?}"
    );
    let got = intersect(&s, &se, &p, &rect(-0.25, 0.25, 1.0, 0.75), acc(), res());
    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
        panic!("{got:?}");
    };
    assert_eq!((curves.len(), points.len()), (1, 0));
    let [a, b] = ends(&curves[0]);
    let (lo, hi) = if a.z < b.z { (a, b) } else { (b, a) };
    assert!(
        near(lo, [0.5, 0.0, 0.25]) && near(hi, [0.5, 0.0, 0.75]),
        "{a:?} {b:?}"
    );
}

/// The pin's `two_ranges_give_two_regions`: a polyline in `z = 0` over `0 <= x <= 1` and
/// `3 <= x <= 4`, a hump between, swept along `y` over `[-5, 5]`: the strips `1 x 10`
/// twice, and the directrices `x = 1` and `x = 3` where the hump leaves and meets the plane
/// at the strips' inner ends (PF1075): the pin's `RegionBoundary` segments there, its other
/// boundary sides the extent's own (`x = 0`, `x = 4`, `y = -5`, `y = 5`).
#[test]
fn two_ranges_give_two_regions() {
    let (s, se) = polyline(
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 1.0],
            [3.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
        ],
        Vec3::Y,
        [-5.0, 5.0],
    );
    let g = ground();
    let got = intersect(&s, &se, &g, &rect(-1.0, -5.0, 5.0, 5.0), acc(), res());
    let Closed::Solved(Intersection::Mixed {
        overlaps: o,
        curves,
        points,
    }) = got
    else {
        panic!("{got:?}");
    };
    assert!(points.is_empty());
    assert_eq!(directrices(&curves), [1.0, 3.0]);
    assert!((plane_area(&s, &g, &o) - 20.0).abs() <= 1e-9);
    // Each strip's own: x in [0, 1] or [3, 4].
    for piece in &o {
        let xs: Vec<f64> = piece.on_b.iter().map(|q| q.x).collect();
        let (lo, hi) = xs
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
                (a.min(x), b.max(x))
            });
        assert!((0.0..=1.0).contains(&lo) && hi <= 1.0 || (3.0..=4.0).contains(&lo) && hi <= 4.0);
    }
}

/// A straight quadratic span whose height falls monotonically from 5.7e-14 to 0 (the wall
/// segment of case 4305), then a span rising out of the plane: the span lies in the plane, a
/// strip, where it came back as one end point and an empty answer; its end the directrix
/// at `x = 2` (the double knot, where the rise begins: PF1075).
#[test]
fn a_straight_span_within_rounding_of_the_plane_is_its_strip() {
    let c = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        vec![
            [0.0, 0.0, 5.7e-14],
            [1.0, 0.0, 1.4e-14],
            [2.0, 0.0, 0.0],
            [2.5, 0.0, 0.5],
            [3.0, 0.0, 1.0],
        ],
        None,
    )
    .unwrap();
    let (s, se) = swept(c, Vec3::Y, [-5.0, 5.0]);
    let g = ground();
    let got = intersect(&s, &se, &g, &rect(-1.0, -5.0, 5.0, 5.0), acc(), res());
    let Closed::Solved(Intersection::Mixed {
        overlaps: o,
        curves,
        points,
    }) = got
    else {
        panic!("{got:?}");
    };
    assert!(points.is_empty());
    assert_eq!(directrices(&curves), [2.0]);
    assert!((plane_area(&s, &g, &o) - 20.0).abs() <= 1e-9);
}

/// The pin's `crossing_directrix_through_the_region_declines`: in the plane over
/// `0 <= x <= 1`, the generator leaves it and crosses back at `x = 3/4`, whose directrix runs
/// through the region: the general method.
#[test]
fn crossing_directrix_through_the_region_declines() {
    let (s, se) = polyline(
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [0.5, 0.0, -1.0],
        ],
        Vec3::Y,
        [-5.0, 5.0],
    );
    let got = intersect(
        &s,
        &se,
        &ground(),
        &rect(-5.0, -5.0, 5.0, 5.0),
        acc(),
        res(),
    );
    assert!(general(&got), "{got:?}");
}

/// The pin's `touching_directrix_on_the_region_edge_declines`: the generator comes back to
/// touch the plane at `x = 1`, the region's end: the general method.
#[test]
fn touching_directrix_on_the_region_edge_declines() {
    let (s, se) = polyline(
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.5, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            [0.5, 0.0, 1.0],
        ],
        Vec3::Y,
        [-5.0, 5.0],
    );
    let got = intersect(
        &s,
        &se,
        &ground(),
        &rect(-5.0, -5.0, 5.0, 5.0),
        acc(),
        res(),
    );
    assert!(general(&got), "{got:?}");
}

/// The pin's `partly_coincident_generator_keeps_its_crossing_directrix`, the mixed answer
/// against its closed form: in the plane over `0 <= x <= 1`, up to `(1, 0, 1)`, down through
/// it at `x = 3/2` (the heights `1` and `-1` at `x = 1` and `2`). The strip `1 x 10`, and
/// the crossing line `x = 3/2`, `y` over `[-5, 5]`, running along `-y` (`G' . n < 0`, the
/// surface first) or `+y` (the plane first); and the strip's end at the crease `x = 1`, the
/// generator rising there (`G' . n > 0`: `+y` surface first), the pin's `RegionBoundary`
/// directrix (PF1075; its other three sides are the extent's).
#[test]
fn partly_coincident_generator_keeps_its_crossing_directrix() {
    let (s, se) = polyline(
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [2.0, 0.0, -1.0],
        ],
        Vec3::Y,
        [-5.0, 5.0],
    );
    let g = ground();
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    for plane_first in [false, true] {
        let got = if plane_first {
            intersect(&g, &pe, &s, &se, acc(), res())
        } else {
            intersect(&s, &se, &g, &pe, acc(), res())
        };
        let Closed::Solved(Intersection::Mixed {
            overlaps,
            curves,
            points,
        }) = got
        else {
            panic!("{got:?}");
        };
        let overlaps: Vec<Overlap> = if plane_first {
            overlaps
                .into_iter()
                .map(|o| Overlap {
                    on_a: o.on_b,
                    on_b: o.on_a,
                })
                .collect()
        } else {
            overlaps
        };
        assert!((plane_area(&s, &g, &overlaps) - 10.0).abs() <= 1e-9);
        assert!(points.is_empty());
        assert_eq!(directrices(&curves), [1.5, 1.0]);
        let down = if plane_first { 5.0 } else { -5.0 };
        for (c, end) in curves.iter().zip([down, -down]) {
            let [_, b] = ends(c);
            assert_eq!(b.y, end, "{plane_first}: {c:?}");
        }
    }
}

/// A generator above the plane by more than the tolerance everywhere: nothing.
#[test]
fn a_generator_above_the_plane_meets_nothing() {
    let (s, se) = polyline(
        &[[0.0, 0.0, 1.0], [1.0, 0.0, 2.0], [2.0, 0.0, 1e-6]],
        Vec3::Y,
        [-1.0, 1.0],
    );
    let got = intersect(
        &s,
        &se,
        &ground(),
        &rect(-5.0, -5.0, 5.0, 5.0),
        acc(),
        res(),
    );
    assert!(
        matches!(got, Closed::Solved(Intersection::Empty)),
        "{got:?}"
    );
}

/// A parabola touching the plane `y = 0` at its vertex `(0, 0)`, swept along `z`: one
/// tangent line there.
#[test]
fn a_touching_generator_gives_its_tangent_line() {
    let c = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[-1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    let (s, se) = swept(c, Vec3::Z, [0.0, 1.0]);
    let p = plane(Point3::new(0.0, 0.0, 0.0), Vec3::Y, Vec3::Z);
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    let got = intersect(&s, &se, &p, &pe, acc(), res());
    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
        panic!("{got:?}");
    };
    assert_eq!(
        (curves.len(), points.len()),
        (1, 0),
        "{curves:?} {points:?}"
    );
    let c = &curves[0];
    assert_eq!(c.contact, Contact::Tangent);
    for e in ends(c) {
        assert!(e.x.abs() <= 1e-9 && e.y.abs() <= 1e-15, "{e:?}");
    }
}

/// The touching parabola against the plane's extent ending at its tangent line, to
/// rounding: the line is kept (a corner arc meeting a wall face at their shared edge, case
/// 4305, where the edge's plane uv came out 2e-15 outside the face). Past the tolerance the
/// line is outside the extent: nothing.
#[test]
fn a_tangent_line_on_the_planes_edge_to_rounding_is_kept() {
    let c = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[-1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    let (s, se) = swept(c, Vec3::Z, [0.0, 1.0]);
    // uv `(z, x)`: the line `x = 0` is the extent's `v` edge.
    let p = plane(Point3::new(0.0, 0.0, 0.0), Vec3::Y, Vec3::Z);
    let got = intersect(&s, &se, &p, &rect(-5.0, 1e-13, 5.0, 5.0), acc(), res());
    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
        panic!("{got:?}");
    };
    assert_eq!(
        (curves.len(), points.len()),
        (1, 0),
        "{curves:?} {points:?}"
    );
    assert_eq!(curves[0].contact, Contact::Tangent);
    let got = intersect(&s, &se, &p, &rect(-5.0, 1e-4, 5.0, 5.0), acc(), res());
    assert!(
        matches!(got, Closed::Solved(Intersection::Empty)),
        "{got:?}"
    );
}

/// A directrix whose piece inside the plane's extent is no longer than the tolerance: a
/// point.
#[test]
fn a_directrix_cut_to_a_hair_is_a_point() {
    let (s, se) = polyline(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], Vec3::Z, [0.0, 1.0]);
    // uv: (y, z); the extent's `v` reaches the sweep's top by 1e-10.
    let p = plane(Point3::new(0.5, 0.0, 0.0), Vec3::X, Vec3::Y);
    let got = intersect(
        &s,
        &se,
        &p,
        &rect(-1.0, 1.0 - 1e-10, 1.0, 2.0),
        acc(),
        res(),
    );
    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
        panic!("{got:?}");
    };
    assert_eq!((curves.len(), points.len()), (0, 1));
    assert!((points[0].point - Point3::new(0.5, 0.0, 1.0)).length() <= 1e-9);
}

/// A generator in the plane over `0 <= x <= 1` leaving it at 45 degrees: the strip `1 x 10`,
/// its end the directrix at `x = 1` (the generator within the tolerance past it only over
/// the tolerance's run), a curve of the answer there (PF1075, the pin's `RegionBoundary`).
#[test]
fn a_steep_departure_ends_the_strip_at_its_knot() {
    let (s, se) = polyline(
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 1.0]],
        Vec3::Y,
        [-5.0, 5.0],
    );
    let g = ground();
    let got = intersect(&s, &se, &g, &rect(-5.0, -5.0, 5.0, 5.0), acc(), res());
    let Closed::Solved(Intersection::Mixed {
        overlaps: o,
        curves,
        points,
    }) = got
    else {
        panic!("{got:?}");
    };
    assert!(points.is_empty());
    assert_eq!(directrices(&curves), [1.0]);
    assert!((plane_area(&s, &g, &o) - 10.0).abs() <= 1e-9);
    let most = o
        .iter()
        .flat_map(|p| p.on_b.iter().map(|q| q.x))
        .fold(f64::NEG_INFINITY, f64::max);
    assert_eq!(most, 1.0);
}

/// A quadratic generator over the control heights `h` on the plane, `x` its parameter,
/// with a knot at `x = 1`.
fn leaving_over(h: [f64; 4]) -> Closed<Intersection> {
    let c = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        [0.0, 0.5, 1.5, 2.0]
            .iter()
            .zip(h)
            .map(|(&x, z)| [x, 0.0, z])
            .collect(),
        None,
    )
    .unwrap();
    let (s, se) = swept(c, Vec3::Y, [-1.0, 1.0]);
    let over = rect(-50.0, -50.0, 50.0, 50.0);
    intersect(&s, &se, &ground(), &over, acc(), res())
}

/// The control heights of the pin's `tangential_departure_declines`: in the plane over `[0, 1]` as
/// stored and leaving it tangentially (`0, 0, 0, h`), within the tolerance
/// past the knot over far more than a steep departure's run: the strip to the knot, `1 x 2`,
/// and its end the directrix there, tangent (PF7486). Every height past the knot has the
/// sign of `h`, so nothing past it is on the plane. The pin leaves it to its general method,
/// which reads the strip there (#36480).
#[test]
fn a_tangential_departure_ends_the_strip_at_its_knot() {
    for h in [1e-3, 1.0, -1.0, 1e3] {
        let got = leaving_over([0.0, 0.0, 0.0, h]);
        let Closed::Solved(Intersection::Mixed {
            overlaps,
            curves,
            points,
        }) = got
        else {
            panic!("h {h:e}: {got:?}");
        };
        assert!(points.is_empty(), "h {h:e}: {points:?}");
        assert_eq!(curves.len(), 1, "h {h:e}: {curves:?}");
        assert_eq!(curves[0].contact, Contact::Tangent, "h {h:e}");
        for p in ends(&curves[0]) {
            assert!(near(p, [1.0, p.y, 0.0]), "h {h:e}: {p:?}");
        }
        let strip: f64 = overlaps.iter().map(|x| area(&x.on_b).abs()).sum();
        assert!((strip - 2.0).abs() <= 1e-12, "h {h:e}: {strip}");
    }
}

/// A span near the plane (a height of 1e-10, within the tolerance and past the working precision)
/// is the strip `1 x 2` too, and ends at its knot 5e-11 off the plane. Leaving to the other
/// side, it crosses the plane past the knot, at `x = 1 + s` with `s^2 1e-3 = 5e-11 (1 - s)^2`
/// (the last span's Bezier heights are `5e-11, 0, -1e-3`): a directrix of its own.
#[test]
fn a_tangential_departure_from_a_span_beside_the_plane_keeps_its_crossing() {
    let r = 5e-8_f64.sqrt();
    let crossing = 1.0 + r / (1.0 + r);
    for near in [1e-10, -1e-10] {
        for (end, xs) in [(1e-3, vec![1.0]), (-1e-3, vec![1.0, crossing])] {
            let got = leaving_over([0.0, near, 0.0, end * near.signum()]);
            let Closed::Solved(Intersection::Mixed {
                overlaps, curves, ..
            }) = got
            else {
                panic!("{near:e}, {end:e}: {got:?}");
            };
            let strip: f64 = overlaps.iter().map(|x| area(&x.on_b).abs()).sum();
            assert!((strip - 2.0).abs() <= 1e-12, "{near:e}, {end:e}: {strip}");
            let mut at: Vec<f64> = curves.iter().map(|c| ends(c)[0].x).collect();
            at.sort_by(f64::total_cmp);
            assert_eq!(at.len(), xs.len(), "{near:e}, {end:e}: {at:?}");
            for (a, x) in at.iter().zip(xs) {
                assert!((a - x).abs() <= 1e-9, "{near:e}, {end:e}: {a} for {x}");
            }
        }
    }
}

/// A plane a part of the tolerance off a flat span (PF12662): the strip `1 x 2` ends at the knot at
/// `x = 1`, and the knot's line is all there is. Past it the height is `d + (h - d) s^2`, of one sign
/// where `h` has the sign of `d`, however slowly it leaves.
#[test]
fn a_plane_a_part_of_the_tolerance_off_a_flat_span_shares_it_to_its_knot() {
    for (d, h) in [1e-10, 4e-10, 9e-10]
        .into_iter()
        .flat_map(|d| [1e-3, 1.0, 1e3].map(|h| (d, h)))
        .flat_map(|(d, h)| [(d, h), (-d, -h)])
    {
        let got = leaving_over([d, d, d, h]);
        let Closed::Solved(Intersection::Mixed {
            overlaps,
            curves,
            points,
        }) = got
        else {
            panic!("d {d:e}, h {h:e}: {got:?}");
        };
        assert!(points.is_empty(), "d {d:e}, h {h:e}: {points:?}");
        let [curve] = curves.as_slice() else {
            panic!("d {d:e}, h {h:e}: {curves:?}");
        };
        let x = ends(curve)[0].x;
        assert!((x - 1.0).abs() <= 1e-9, "d {d:e}, h {h:e}: {x}");
        let strip: f64 = overlaps.iter().map(|x| area(&x.on_b).abs()).sum();
        assert!((strip - 2.0).abs() <= 1e-11, "d {d:e}, h {h:e}: {strip}");
    }
}

/// A closed wall whose flat span, `d` off the plane over `x` in `[0, 2]`, ends at the wall's own seam
/// (PF12662). The strip `2 x 2` is answered, as where a knot is there and no seam, level at the seam or sloping
/// on through it. A wall that stands still there is the general method's. The wall stands on one side of the
/// plane, either one.
#[test]
fn a_flat_span_that_ends_at_the_seam_is_answered_as_at_a_knot() {
    let over = |poles: &[[f64; 2]], up: f64, back: bool| {
        let mut points: Vec<[f64; 3]> = poles.iter().map(|&[x, z]| [x, 0.0, up * z]).collect();
        if back {
            points.reverse();
        }
        let n = points.len() - 2;
        let mut knots = vec![0.0; 2];
        knots.extend((0..=n).map(|k| k as f64));
        knots.extend([n as f64; 2]);
        let c = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap();
        let (s, se) = swept(c, Vec3::Y, [-1.0, 1.0]);
        let over = rect(-50.0, -50.0, 50.0, 50.0);
        intersect(&s, &se, &ground(), &over, acc(), res())
    };
    // from the seam at (2, d + slope) round and back to it, the last pole at (last, d)
    let d = 4e-10;
    let wall = |slope: f64, last: f64| {
        let seam = [2.0, d + slope];
        [
            seam,
            [3.0, d + 2.0 * slope],
            [4.0, 5.0],
            [4.0, 9.0],
            [-4.0, 9.0],
            [-4.0, 5.0],
            [-1.0, d],
            [last, d],
            seam,
        ]
    };
    for (up, back) in [(1.0, false), (1.0, true), (-1.0, false), (-1.0, true)] {
        let level = [0.0, 0.5e-12, -0.5e-12, 0.9e-12];
        let sloping = [1.1e-12, -1.1e-12, 2e-12, 1e-10];
        for slope in level.into_iter().chain(sloping) {
            let got = over(&wall(slope, 1.0), up, back);
            let what = format!("up {up}, back {back}, slope {slope:e}: {got:?}");
            let Closed::Solved(Intersection::Mixed { overlaps, .. }) = got else {
                panic!("{what}");
            };
            let strip: f64 = overlaps.iter().map(|x| area(&x.on_b).abs()).sum();
            assert!((strip - 4.0).abs() <= 1e-8, "{strip}, {what}");
        }
        let still = over(&wall(0.0, 2.0), up, back);
        assert!(general(&still), "up {up}, back {back}: {still:?}");
    }
}

/// SolidCraft #36862: a side of degree 5 that starts on the plane, rises 9.8e-6 off it as the cube of the way, dips
/// through it at `t = 0.2008` and lies in it from the knot at 5 on. Both of the first are inside the tolerance, and
/// turned in space the start is at the plane to the rounding of its coordinates for longer than that: its height is read
/// more closely there, beside the strip as on a side without one. Upright and turned: the start's ruling, the
/// crossing's and the strip's end.
#[test]
fn a_rise_and_a_dip_beside_a_strip_keep_their_lines_when_turned() {
    let turned = Frame::new(
        Point3::new(
            -14.739_209_906_460_555,
            13.310_551_970_676_826,
            -16.787_552_928_783_71,
        ),
        Vec3::new(0.0, 0.885_555_617_277_934_9, 0.464_533_366_624_504_2).cross(Vec3::new(
            -0.840_803_754_411_6,
            0.251_470_514_556_500_77,
            -0.479_386_719_544_927_06,
        )),
        Vec3::new(0.0, 0.885_555_617_277_934_9, 0.464_533_366_624_504_2),
    )
    .unwrap();
    for (what, f) in [("upright", Frame::WORLD), ("turned", turned)] {
        let at = |x: f64, y: f64, z: f64| f.origin() + *f.x() * x + *f.y() * y + *f.z() * z;
        let points = (0..12)
            .map(|i| {
                let y = match i {
                    3 => 0.007_432_072_195_712_461_5,
                    4 => -0.261_707_758_106_173_86,
                    _ => 0.0,
                };
                let p = at(0.2 * f64::from(i), y, 0.0);
                [p.x, p.y, p.z]
            })
            .collect();
        let mut knots = vec![0.0; 5];
        knots.extend((0..=7).map(f64::from));
        knots.extend([7.0; 5]);
        let c = NurbsCurve::new(KnotVector::new(5, knots).unwrap(), points, None).unwrap();
        let start = c.point(0.200_8, scx_nurbs::Approach::Above).unwrap();
        let crossing = Point3::new(start[0], start[1], start[2]);
        let (s, se) = swept(c, *f.z(), [0.0, 0.4]);
        let top = plane(at(0.0, 0.0, 0.0), *f.y(), *f.x());
        let over = rect(-5.0, -5.0, 5.0, 5.0);
        let tol = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let got = intersect(
            &s,
            &se,
            &top,
            &over,
            [Accuracy::new(Length::from_mm(1e-5)).unwrap(); 2],
            tol,
        );
        let Closed::Solved(Intersection::Mixed { curves, .. }) = got else {
            panic!("{what}: {got:?}");
        };
        let along = |p: Point3| (p - f.origin()).dot(*f.x());
        let mut xs: Vec<f64> = curves.iter().map(|c| along(ends(c)[0])).collect();
        xs.sort_by(f64::total_cmp);
        let [a, b, c] = xs[..] else {
            panic!("{what}: {xs:?}");
        };
        // turned, the coordinates' rounding moves where the cube leaves the plane by some 1e-5
        assert!(a.abs() < 1e-4, "{what}: {xs:?}");
        assert!((b - along(crossing)).abs() < 1e-4, "{what}: {xs:?}");
        assert!(c > 1.0 && c < 2.2, "{what}: {xs:?}");
    }
}

/// The same side upright, the plane turned by 1e-15 about its x, so that along the rulings its height
/// changes by 4e-16 mm: the true section leaves the side's end along a curve, and is as far from it as
/// where the side is 4e-16 up, over 1e-5 mm on. The end's line answers for it and says so, and
/// where the plane keeps too little of it for a line, no point is given in its place.
#[test]
fn a_side_s_end_answers_for_the_rounding_beside_it_with_its_true_bound() {
    let points = (0..12)
        .map(|i| {
            let y = match i {
                3 => 0.007_432_072_195_712_461_5,
                4 => -0.261_707_758_106_173_86,
                _ => 0.0,
            };
            [0.2 * f64::from(i), y, 0.0]
        })
        .collect();
    let mut knots = vec![0.0; 5];
    knots.extend((0..=7).map(f64::from));
    knots.extend([7.0; 5]);
    let c = NurbsCurve::new(KnotVector::new(5, knots).unwrap(), points, None).unwrap();
    let at = |t: f64| c.point(t, scx_nurbs::Approach::Above).unwrap();
    let (mut lo, mut hi) = (0.0, 0.1);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if at(m)[1] < 4e-16 { lo = m } else { hi = m }
    }
    let far = at(lo)[0];
    assert!(far > 1e-5 && far < 1e-4, "{far:e}");
    let (s, se) = swept(c, Vec3::Z, [0.0, 0.4]);
    let top = plane(Point3::ORIGIN, Vec3::new(0.0, 1.0, -1e-15), Vec3::X);
    let mm = |x: f64| Length::from_mm(x);
    let ask = |over: Extent2d, flip: bool| {
        let acc = [Accuracy::new(mm(1e-5)).unwrap(); 2];
        let res = Resolution::new(mm(1e-5)).unwrap();
        if flip {
            intersect(&top, &over, &s, &se, acc, res)
        } else {
            intersect(&s, &se, &top, &over, acc, res)
        }
    };
    for flip in [false, true] {
        let got = ask(rect(-5.0, -5.0, 5.0, 5.0), flip);
        let Closed::Solved(Intersection::Mixed { curves, .. }) = got else {
            panic!("{flip}: {got:?}");
        };
        let end = curves.iter().find(|c| ends(c)[0].x.abs() < 1e-12);
        let near = end.map(|c| c.near.mm());
        assert!(
            near.is_some_and(|n| n >= far && n <= 2.0 * far),
            "{flip}: {far:e} {near:?}"
        );
        // The plane's second axis is -z: it keeps the last 5e-6 mm of the rulings, where the section
        // is `far` from the end's. A point there could not say so (t2's control).
        let got = ask(rect(-5.0, -5.0, 5.0, -0.399_995), flip);
        assert!(matches!(got, Closed::General), "{flip}: {got:?}");
    }
}

/// A ruling kept over 3e-6 mm, from 11e-6 to 14e-6 along z: its middle stands for it at the origin,
/// and not at z = 2^37, where a double's spacing is 3e-5 and the point stored is 11e-6 short of the
/// nearer end though both ends round to it (t2's control, PF8063).
#[test]
fn a_point_stands_for_a_short_ruling_only_as_it_is_stored() {
    let (along, kept) = (Vec3::Z, [11e-6, 14e-6]);
    for (z, want) in [(0.0, true), (137_438_953_472.0, false)] {
        let q = Point3::new(0.0, 0.0, z);
        let [a, b] = kept.map(|v| q + along * v);
        let point = a + (b - a) * 0.5;
        assert!((b - a).length() <= 1e-5);
        let line = (q.map(Ivl::from), along);
        let alone = |near: f64| stands_alone(point, line, kept, Ivl::from(near), 1e-5);
        assert_eq!(alone(0.0), want, "{z}");
        // half the ruling is 1.5e-6: what is left of the tolerance is 8.5e-6
        assert_eq!(alone(8.4e-6), want, "{z}");
        assert!(!alone(8.6e-6), "{z}");
    }
    // the same as a wall that leaves the plane at a crease, on the ruling the plane cuts to 3e-6
    for (z, flip) in [(0.0, false), (0.0, true)]
        .into_iter()
        .chain([(137_438_953_472.0, false), (137_438_953_472.0, true)])
    {
        let pts = [[-1.0, 0.0, z], [0.0, 0.0, z], [1.0, 1.0, z]];
        let (s, se) = polyline(&pts, along, [11e-6, 1.0]);
        let p = plane(Point3::new(0.0, 0.0, z), Vec3::Y, Vec3::X);
        let pe = rect(-5.0, -14e-6, 5.0, 5.0);
        let mm = |x: f64| Length::from_mm(x);
        let acc = [Accuracy::new(mm(1e-5)).unwrap(); 2];
        let res = Resolution::new(mm(1e-5)).unwrap();
        let got = if flip {
            intersect(&p, &pe, &s, &se, acc, res)
        } else {
            intersect(&s, &se, &p, &pe, acc, res)
        };
        let points = match &got {
            Closed::Solved(Intersection::Mixed { points, .. }) => &points[..],
            _ => &[],
        };
        if z == 0.0 {
            let [at] = points else { panic!("{got:?}") };
            assert!(near(at.point, [0.0, 0.0, 12.5e-6]), "{at:?}");
        } else {
            assert!(points.is_empty(), "{flip}: {got:?}");
        }
    }
}

/// scx's own extrude of the partly coincident polyline (a ruled net of two rows `10 y`
/// apart over `v` in `[2, 3]`, the pin's `IsNurbSurfaceSurfOfExtrusion`): the same strip and
/// crossing as the procedural extrusion (and its crease directrix `x = 1`), the net's own
/// `v` in the pieces.
#[test]
fn a_ruled_net_partly_in_the_plane_is_its_extrusion() {
    let pts = [
        [0.0, -5.0, 0.0],
        [1.0, -5.0, 0.0],
        [1.0, -5.0, 1.0],
        [2.0, -5.0, -1.0],
    ];
    let net_pts: Vec<[f64; 3]> = pts
        .iter()
        .flat_map(|p| [*p, [p[0], p[1] + 10.0, p[2]]])
        .collect();
    let net = scx_nurbs_surface::NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap(),
        KnotVector::new(1, vec![2.0, 2.0, 3.0, 3.0]).unwrap(),
        scx_nurbs_surface::Net::new(4, 2, net_pts).unwrap(),
        None,
    )
    .unwrap();
    let s = Surface::Nurbs(Arc::new(net));
    let se = rect(0.0, 2.0, 3.0, 3.0);
    let g = ground();
    let got = intersect(&s, &se, &g, &rect(-5.0, -5.0, 5.0, 5.0), acc(), res());
    let Closed::Solved(Intersection::Mixed {
        overlaps,
        curves,
        points,
    }) = got
    else {
        panic!("{got:?}");
    };
    assert!((plane_area(&s, &g, &overlaps) - 10.0).abs() <= 1e-9);
    for piece in &overlaps {
        assert!(
            piece.on_a.iter().all(|q| (2.0..=3.0).contains(&q.y)),
            "{piece:?}"
        );
    }
    assert!(points.is_empty());
    assert_eq!(directrices(&curves), [1.5, 1.0]);
    let [a, b] = ends(&curves[0]);
    assert!(
        near(a, [1.5, 5.0, 0.0]) && near(b, [1.5, -5.0, 0.0]),
        "{a:?} {b:?}"
    );
}

/// Row PF2077: a half circle of radius 2 (a conic generator) swept aslant along `(3, 1, 2)`,
/// an oblique extrusion no quadric holds, cut by planes along the sweep in closed form, on its
/// exact rational arcs: the plane tangent to the surface along the slide of `(0, 2, 0)` meets
/// it in that one line, a tangent contact; the plane `x = 3 y` through the axis crosses it
/// along the slide of the half circle's point there.
#[test]
fn a_conic_slid_aslant_is_cut_along_its_slide_in_closed_form() {
    let along = Vec3::new(3.0, 1.0, 2.0);
    let Ok((generator, range, _)) = scx_surface::Generator::conic_arc(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.0, 2.0, 0.0),
        Extent1d::new(0.0, core::f64::consts::PI).unwrap(),
    ) else {
        panic!("a half circle")
    };
    let v = Extent1d::new(0.0, 1.0).unwrap();
    let e = Extrusion::from_generator(&generator, range, along, v).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(e).unwrap()));
    let se = rect(range.min(), 0.0, range.max(), 1.0);
    // Tangent along the slide of `(0, 2, 0)`: the plane holding the circle's tangent there
    // and the sweep, normal `(0, 2, -1)`.
    let top = Point3::new(0.0, 2.0, 0.0);
    let p = plane(top, Vec3::new(0.0, 2.0, -1.0), Vec3::new(1.0, 0.0, 0.0));
    let got = intersect(&s, &se, &p, &rect(-5.0, -5.0, 5.0, 5.0), acc(), res());
    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
        panic!("{got:?}");
    };
    assert_eq!(
        (curves.len(), points.len()),
        (1, 0),
        "{curves:?} {points:?}"
    );
    let c = &curves[0];
    assert_eq!(c.contact, Contact::Tangent);
    let [a, b] = ends(c);
    let [lo, hi] = if a.z < b.z { [a, b] } else { [b, a] };
    assert!(
        (lo - top).length() <= 1e-9 && (hi - (top + along)).length() <= 1e-9,
        "{c:?}"
    );
    // Across the half circle at its point on `x = 3 y`, `(3, 1) 2 / sqrt(10)`.
    let p = plane(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, -3.0, 0.0),
        Vec3::new(3.0, 1.0, 0.0),
    );
    let got = intersect(&s, &se, &p, &rect(-9.0, -9.0, 9.0, 9.0), acc(), res());
    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
        panic!("{got:?}");
    };
    assert_eq!(
        (curves.len(), points.len()),
        (1, 0),
        "{curves:?} {points:?}"
    );
    let c = &curves[0];
    assert_eq!(c.contact, Contact::Transversal);
    let at = Point3::new(3.0, 1.0, 0.0);
    let at =
        Point3::new(0.0, 0.0, 0.0) + (at - Point3::new(0.0, 0.0, 0.0)) * (2.0 / 10.0_f64.sqrt());
    let [a, b] = ends(c);
    let [lo, hi] = if a.z < b.z { [a, b] } else { [b, a] };
    assert!(
        (lo - at).length() <= 1e-9 && (hi - (at + along)).length() <= 1e-9,
        "{c:?}"
    );
}

/// A wall that leaves the plane's side at a tangent (PF5027): the parabola `y = x^2` over
/// `[0, 1]` swept along `z`, against the plane `y = d` inside the tolerance of its flat end.
/// The end lies under the plane and the wall crosses it once, at `x = sqrt(d)`, far past the
/// tolerance: the line is there, not at the end. With the plane at the end (`d = 0`) it is the
/// end's.
#[test]
fn a_wall_flat_at_its_end_is_crossed_where_it_meets_the_plane() {
    let c = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    let (s, se) = swept(c, Vec3::Z, [0.0, 1.0]);
    for d in [0.0, 1e-10, 4e-10] {
        let p = plane(Point3::new(0.0, d, 0.0), Vec3::Y, Vec3::X);
        let got = intersect(&s, &se, &p, &rect(-5.0, -5.0, 5.0, 5.0), acc(), res());
        let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
            panic!("{d}: {got:?}");
        };
        assert_eq!((curves.len(), points.len()), (1, 0), "{d}");
        assert_eq!(curves[0].contact, Contact::Tangent, "{d}");
        for q in ends(&curves[0]) {
            assert!((q.x - d.sqrt()).abs() <= 1e-10, "{d}: {q:?}");
        }
    }
}

/// A wall that weaves through the plane inside its tolerance (PF5027): `y = (x - c)^3 -
/// a^2 (x - c)`, `a = 2e-4`, over `[0, 1]`, swept along `z`, against `y = 0`. It crosses at
/// `c - a`, `c` and `c + a`, no farther than 3.1e-12 from the plane between, so all three lie in
/// one stretch within the tolerance. Its ends stand on opposite sides, as a single crossing's do,
/// but no one directrix stands for three 2e-4 apart: each has its line (PF6749).
#[test]
fn a_wall_crossing_the_plane_three_times_inside_its_tolerance_has_three_lines() {
    let (a, c) = (2e-4, 257.0 / 1024.0);
    // the cubic's coefficients in x, then its Bezier heights
    let k = [a * a * c - c * c * c, 3.0 * c * c - a * a, -3.0 * c, 1.0];
    let y = [
        k[0],
        k[0] + k[1] / 3.0,
        k[0] + (2.0 * k[1] + k[2]) / 3.0,
        k[0] + k[1] + k[2] + k[3],
    ];
    let c = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, y[0], 0.0],
            [1.0 / 3.0, y[1], 0.0],
            [2.0 / 3.0, y[2], 0.0],
            [1.0, y[3], 0.0],
        ],
        None,
    )
    .unwrap();
    let x = lines_at(swept(c, Vec3::Z, [0.0, 1.0]), [-5.0, 5.0]);
    let mid = 257.0 / 1024.0;
    assert!(
        x.len() == 3
            && x.iter()
                .zip([-a, 0.0, a])
                .all(|(x, r)| (x - mid - r).abs() <= 1e-8),
        "{x:?}"
    );
}

/// The `x` of the lines a wall along `z` meets `y = 0` in, over the plane's `x` in `over`.
fn lines_at((s, se): (Surface, Extent2d), over: [f64; 2]) -> Vec<f64> {
    let p = plane(Point3::ORIGIN, Vec3::Y, Vec3::X);
    // the plane's own second axis is -z
    let got = intersect(
        &s,
        &se,
        &p,
        &rect(over[0], -5.0, over[1], 5.0),
        acc(),
        res(),
    );
    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
        panic!("{got:?}");
    };
    assert!(points.is_empty(), "{points:?}");
    let mut x: Vec<f64> = curves.iter().map(|l| ends(l)[0].x).collect();
    x.sort_by(f64::total_cmp);
    x
}

/// The Bezier curve of heights `y` over `x` in `[0, 1]`, swept along `z`.
fn bezier(y: &[f64]) -> (Surface, Extent2d) {
    let n = y.len() - 1;
    let points = y.iter().enumerate();
    let c = NurbsCurve::new(
        KnotVector::new(n, [vec![0.0; n + 1], vec![1.0; n + 1]].concat()).unwrap(),
        points
            .map(|(i, &y)| [i as f64 / n as f64, y, 0.0])
            .collect(),
        None,
    )
    .unwrap();
    swept(c, Vec3::Z, [0.0, 1.0])
}

/// A wall that dips past the plane and back (PF6749): `y = (x - c)^2 - d`, swept along `z`,
/// against `y = 0`, crossed at `x = c -+ sqrt(d)`. The two crossings are its answer at every
/// depth, within the tolerance (1e-9) too, where the search answers the dip as one stretch, as
/// two crossings, or (at 9.5e-10) as a stretch between two crossings: a trim between them keeps
/// one and not the other, and none is seen here. A side of the plane's extent there does. A
/// wall that only touches the plane is one line.
#[test]
fn a_wall_that_dips_past_the_plane_and_back_is_crossed_twice_at_any_depth() {
    let c = 257.0 / 1024.0;
    let dip = |d: f64| {
        let f = c * c - d;
        bezier(&[f, f - c, (1.0 - c) * (1.0 - c) - d])
    };
    for d in [1e-12_f64, 2e-10, 9e-10, 9.5e-10, 1.1e-9, 4e-9] {
        let r = d.sqrt();
        // each root is good to the heights' rounding over the slope there, 2 sqrt(d)
        let near = |x: &[f64], want: &[f64]| {
            x.len() == want.len() && x.iter().zip(want).all(|(x, w)| (x - c - w).abs() <= 1e-9)
        };
        let two = lines_at(dip(d), [-5.0, 5.0]);
        assert!(near(&two, &[-r, r]), "{d}: {two:?}");
        for (over, at) in [([-5.0, c], -r), ([c, 5.0], r)] {
            let one = lines_at(dip(d), over);
            assert!(near(&one, &[at]), "{d} over {over:?}: {one:?}");
        }
    }
    let (s, se) = dip(0.0);
    let p = plane(Point3::ORIGIN, Vec3::Y, Vec3::X);
    let got = intersect(&s, &se, &p, &rect(-5.0, -5.0, 5.0, 5.0), acc(), res());
    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
        panic!("{got:?}");
    };
    assert!(curves.len() == 1 && points.is_empty(), "{curves:?}");
    assert!((ends(&curves[0])[0].x - c).abs() <= 1e-7, "{curves:?}");
}

/// Two dips in one stretch within the tolerance (PF6749): `y = ((x - c)^2 - a^2) ((x - c)^2 -
/// 4 a^2)`, `a = 2e-3`, is no farther than `4 a^4 = 6.4e-11` from the plane between its four
/// crossings. Each has its line.
#[test]
fn a_wall_that_dips_twice_inside_the_tolerance_is_crossed_four_times() {
    let (a, c) = (2e-3, 257.0 / 1024.0);
    let roots = [c - 2.0 * a, c - a, c + a, c + 2.0 * a];
    // the Bezier heights: the blossom of the product of `x - r`, at `i` ones and `4 - i` zeros,
    // is the mean over which of the factors take the ones
    let y: Vec<f64> = (0..5_u32)
        .map(|i| {
            let picks: Vec<u32> = (0..16_u32).filter(|m| m.count_ones() == i).collect();
            let sum: f64 = picks
                .iter()
                .map(|m| {
                    (0..4)
                        .map(|k| f64::from((m >> k) & 1) - roots[k])
                        .product::<f64>()
                })
                .sum();
            sum / picks.len() as f64
        })
        .collect();
    let x = lines_at(bezier(&y), [-5.0, 5.0]);
    assert!(
        x.len() == 4 && x.iter().zip(roots).all(|(x, r)| (x - r).abs() <= 1e-7),
        "{x:?}"
    );
}

/// t2's control (PF6749): `(x, x^2 - d, 1e5 (d - x^2))` over `|x| <= 1e-4`, `d = 9.5e-10`, swept 1
/// along `z`, against `y = 0` over `|x| <= 1`, `z` in `[-0.01, 5e-5]`. The dip between the
/// crossings is within the tolerance, but the wall stands `1e5 d = 9.5e-5` up at its middle, past
/// the plane's side: a line there for the two of them lay off the plane, and both were lost. Each
/// crossing starts at `z = 0` and is cut at `5e-5`.
#[test]
fn a_dip_whose_middle_is_off_the_planes_extent_keeps_both_crossings() {
    let (h, d) = (1e-4, 9.5e-10_f64);
    let at = |x: f64, xx: f64| [x, xx - d, 1e5 * (d - xx)];
    let c = NurbsCurve::new(
        KnotVector::new(2, vec![-h, -h, -h, h, h, h]).unwrap(),
        vec![at(-h, h * h), at(0.0, -h * h), at(h, h * h)],
        None,
    )
    .unwrap();
    let (s, se) = swept(c, Vec3::Z, [0.0, 1.0]);
    let p = plane(Point3::ORIGIN, Vec3::Y, Vec3::X);
    // the plane's own second axis is -z
    let got = intersect(&s, &se, &p, &rect(-1.0, -5e-5, 1.0, 0.01), acc(), res());
    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
        panic!("{got:?}");
    };
    assert!(points.is_empty(), "{points:?}");
    let mut got: Vec<[f64; 3]> = curves
        .iter()
        .map(|l| {
            let [a, b] = ends(l);
            [a.x, a.z.min(b.z), a.z.max(b.z)]
        })
        .collect();
    got.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let r = d.sqrt();
    assert!(
        got.len() == 2
            && got.iter().zip([-r, r]).all(|(g, x)| {
                (g[0] - x).abs() <= 1e-10 && g[1].abs() <= 1e-9 && (g[2] - 5e-5).abs() <= 1e-9
            }),
        "{got:?}"
    );
}

/// A wall that starts on the plane, dips 4e-10 past it and comes back at `x = 4e-5` (PF6749):
/// `y = x^2 - 4e-5 x`. The search proves both crossings, the one at the end too, and each has its
/// line.
#[test]
fn a_wall_that_dips_from_an_end_on_the_plane_is_crossed_there_and_where_it_comes_back() {
    let e = 4e-5;
    let x = lines_at(bezier(&[0.0, -0.5 * e, 1.0 - e]), [-5.0, 5.0]);
    assert!(
        x.len() == 2 && x[0].abs() <= 1e-10 && (x[1] - e).abs() <= 1e-10,
        "{x:?}"
    );
}

/// The dips of `a_wall_that_dips_past_the_plane_and_back_is_crossed_twice_at_any_depth` run the
/// other way, and one as high at `x = 1/2 - s` as at `1/2 + s` to the last bit (t2's control,
/// PF6749): which end of a stretch is read first decides nothing.
#[test]
fn a_dip_is_crossed_twice_whichever_way_its_wall_runs() {
    for c in [0.5, 257.0 / 1024.0] {
        for d in [1e-12_f64, 2e-10, 9e-10, 9.5e-10, 1.1e-9, 4e-9] {
            let (f, r) = (c * c - d, d.sqrt());
            let y = [f, f - c, (1.0 - c) * (1.0 - c) - d];
            let back = [y[2], y[1], y[0]];
            for (y, c) in [(y, c), (back, 1.0 - c)] {
                let x = lines_at(bezier(&y), [-5.0, 5.0]);
                let near = |x: f64, want: f64| (x - want).abs() <= 1e-9;
                assert!(
                    x.len() == 2 && near(x[0], c - r) && near(x[1], c + r),
                    "{c} {d}: {x:?}"
                );
            }
        }
    }
}

/// A wall that crosses the plane, turns back towards it inside the tolerance and turns away
/// (PF6749, t2's control): `y = (x - c) ((x - c - a)^2 + e)`, `a = 1e-3`, `e = 1e-9`, is up to
/// `4/27 a^3 = 1.5e-10` high between the crossing and `x = c + a`, where it comes down to
/// `a e = 1e-12`. The crossing does not stand for the contact 1e-3 on: both have their line,
/// whichever way the wall runs.
#[test]
fn a_contact_past_a_turn_from_a_crossing_is_kept() {
    let (a, e, c) = (1e-3, 1e-9, 257.0 / 1024.0);
    let q = c + a;
    // `y = (x - c) (x^2 - 2 q x + q^2 + e)`, by its blossom at `i` ones and `3 - i` zeros
    let [c2, c1, c0] = [-2.0 * q - c, q * q + e + 2.0 * q * c, -c * (q * q + e)];
    let y = [
        c0,
        c0 + c1 / 3.0,
        c0 + 2.0 * c1 / 3.0 + c2 / 3.0,
        c0 + c1 + c2 + 1.0,
    ];
    let back = [y[3], y[2], y[1], y[0]];
    for (y, at) in [(y, [c, q]), (back, [1.0 - q, 1.0 - c])] {
        let x = lines_at(bezier(&y), [-5.0, 5.0]);
        assert!(
            x.len() == 2 && x.iter().zip(at).all(|(x, w)| (x - w).abs() <= 2e-6),
            "{x:?}"
        );
    }
}

/// Two crossings closer than the tolerance (1e-9) whose lines are cut apart (PF6749, t2's control):
/// the wall `y = |x| - 2e-10`, a polyline through `(0, -2e-10)`, swept along `z` over
/// `[-1, 1]`, crosses `y = 0` at `x = -+2e-10`. The plane's side `x' = 0` leans 1e-8 to the lines,
/// so one is kept up to `z = 0.02` and the other up to `-0.02`. One line for the two would be off
/// by 0.04.
#[test]
fn two_crossings_closer_than_the_tolerance_are_cut_each_by_itself() {
    let (d, lean) = (2e-10, 1e-8);
    let up = 1.0 - d;
    let (s, se) = polyline(
        &[[-1.0, up, 0.0], [0.0, -d, 0.0], [1.0, up, 0.0]],
        Vec3::Z,
        [-1.0, 1.0],
    );
    let p = plane(Point3::ORIGIN, Vec3::Y, Vec3::new(1.0, 0.0, lean));
    let got = intersect(&s, &se, &p, &rect(-5.0, -5.0, 0.0, 5.0), acc(), res());
    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
        panic!("{got:?}");
    };
    assert!(points.is_empty(), "{points:?}");
    let mut got: Vec<[f64; 3]> = curves
        .iter()
        .map(|l| {
            let [a, b] = ends(l);
            [a.x, a.z.min(b.z), a.z.max(b.z)]
        })
        .collect();
    got.sort_by(|a, b| a[0].total_cmp(&b[0]));
    assert!(
        got.len() == 2
            && got.iter().zip([-d, d]).all(|(g, x)| {
                (g[0] - x).abs() <= 1e-15
                    && (g[1] + 1.0).abs() <= 1e-12
                    && (g[2] + x / lean).abs() <= 1e-6
            }),
        "{got:?}"
    );
}

/// A wall that leaves the plane to the third order, `y = k x^3`, touches it at `x = 0` only: its
/// slope is under rounding for up to 1e-7 past there, and the contact is the rim, or the knot
/// where a slanted span comes down to it, not a place inside that stretch.
#[test]
fn a_contact_flat_to_rounding_from_a_rim_or_a_knot_is_at_it() {
    let accuracy = [Accuracy::new(Length::from_mm(1e-5)).unwrap(); 2];
    let at = |(s, se): (Surface, Extent2d)| {
        let p = plane(Point3::ORIGIN, Vec3::Y, Vec3::X);
        let pe = rect(-5.0, -5.0, 5.0, 5.0);
        let got = intersect(&s, &se, &p, &pe, accuracy, Resolution::DEFAULT);
        let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
            panic!("{got:?}");
        };
        assert!(
            curves.len() == 1 && points.is_empty(),
            "{curves:?} {points:?}"
        );
        ends(&curves[0]).map(|q| q.x)
    };
    for k in [5.0, 50.0, 200.0] {
        let rim = at(bezier(&[0.0, 0.0, 0.0, k]));
        assert!(rim.iter().all(|x| x.abs() <= 1e-14), "{k}: {rim:?}");
        let rim = at(bezier(&[k, 0.0, 0.0, 0.0]));
        assert!(rim.iter().all(|x| (x - 1.0).abs() <= 1e-14), "{k}: {rim:?}");
        let y = [0.5, 1.0 / 3.0, 1.0 / 6.0, 0.0, 0.0, 0.0, k / 8.0];
        for back in [false, true] {
            let points = y.iter().enumerate().map(|(i, &y)| {
                let x = i as f64 / 6.0;
                [if back { 1.0 - x } else { x }, y, 0.0]
            });
            let knots = [vec![0.0; 4], vec![0.5; 3], vec![1.0; 4]].concat();
            let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points.collect(), None);
            let knot = at(swept(c.unwrap(), Vec3::Z, [0.0, 1.0]));
            assert!(
                knot.iter().all(|x| (x - 0.5).abs() <= 1e-14),
                "{k} back {back}: {knot:?}"
            );
        }
    }
}

/// A wall `x = 10 + 0.2 s + 0.1 s^2` of two cubics joined at the knot `s = 0`, against planes a few
/// floats either side of the knot: the span that ends there answers the knot, at the plane to
/// rounding, and the other the crossing beside it. That is one crossing, one line, where the wall
/// is at the plane.
#[test]
fn a_crossing_a_hair_past_a_knot_is_one_line() {
    let at = |s: f64| [10.0 + 0.2 * s + 0.1 * s * s, 4.0 * s, 0.0];
    let rate = |s: f64| [0.2 + 0.2 * s, 4.0, 0.0];
    let handle = |s: f64, h: f64| -> [f64; 3] {
        let (p, d) = (at(s), rate(s));
        std::array::from_fn(|i| p[i] + h * d[i])
    };
    let h = 1.0 / 3.0;
    let points = vec![
        at(-1.0),
        handle(-1.0, h),
        handle(0.0, -h),
        at(0.0),
        handle(0.0, h),
        handle(1.0, -h),
        at(1.0),
    ];
    let knots = [vec![-1.0; 4], vec![0.0; 3], vec![1.0; 4]].concat();
    let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
    let (s, se) = swept(c, Vec3::Z, [0.0, 1.0]);
    for k in -40..=40 {
        let x = 10.0 + f64::from(k) * 10.0 * f64::EPSILON;
        let p = plane(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y);
        let got = intersect(&s, &se, &p, &rect(-9.0, -9.0, 9.0, 9.0), acc(), res());
        let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
            panic!("{k}: {got:?}");
        };
        assert!(curves.len() == 1 && points.is_empty(), "{k}: {curves:?}");
        assert_eq!(curves[0].contact, Contact::Transversal, "{k}");
        for q in ends(&curves[0]) {
            // The knot stands for a crossing no farther from it in height than an enclosure at
            // 10 rounds, some tens of floats; along the wall, that over its slope of 0.05. The
            // line's gap holds it.
            assert!((q.x - x).abs() <= 1e-13, "{k}: {q:?}");
            assert!((q.y - 20.0 * (x - 10.0)).abs() <= 2e-12, "{k}: {q:?}");
            assert!((q.x - x).abs() <= curves[0].near.mm(), "{k}: {q:?}");
        }
    }
}

/// A fold whose tip is past the plane by a few floats, or on it to rounding: one touch at the tip,
/// as its two crossings are 1e-12 apart at most and the plane's extent cuts them alike.
#[test]
fn a_fold_a_hair_past_the_plane_is_one_touch() {
    let (s, se) = polyline(
        &[[10.2, -4.0, 0.0], [10.0, 0.0, 0.0], [10.2, 4.0, 0.0]],
        Vec3::Z,
        [0.0, 1.0],
    );
    for k in 0..=40 {
        let x = 10.0 + f64::from(k) * 10.0 * f64::EPSILON;
        let p = plane(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y);
        let got = intersect(&s, &se, &p, &rect(-9.0, -9.0, 9.0, 9.0), acc(), res());
        let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
            panic!("{k}: {got:?}");
        };
        assert!(points.is_empty() && curves.len() == 1, "{k}: {curves:?}");
        for q in ends(&curves[0]) {
            assert!(q.y == 0.0 && q.x == 10.0, "{k}: {q:?}");
        }
        // it answers for both crossings, 20 times the depth to either side
        let away = 20.0 * f64::from(k) * 10.0 * f64::EPSILON;
        assert!(curves[0].near.mm() >= away, "{k}: {curves:?}");
    }
}

/// A closed polygon that lies in the plane about its seam and crosses it once more, met on both
/// sides of the seam. The two are one crossing where the way through the seam is within the
/// tolerance; each within it of the seam does not make them so.
#[test]
fn two_crossings_are_one_through_a_seam_only_where_they_are_within_the_tolerance_together() {
    let points = [
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, 1.0],
        [-1.0, -1.0],
        [-1.0, 0.0],
        [0.0, 0.0],
    ]
    .map(|[x, y]| [x, y, 0.0]);
    let knots = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0];
    let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap();
    let curve = Curve::Nurbs(Arc::new(c.clone()));
    let sweep = super::Sweep {
        generator: &c,
        along: Vec3::Z,
        u: [0.0, 5.0],
        v: [0.0, 1.0],
        v_at: 0.0,
        swapped: false,
        off: 0.0,
        held: 0.0,
        read: 0.0,
        net: None,
    };
    let at = super::Heights {
        sweep: &sweep,
        curve: &curve,
        plane: &Plane::new(Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap()),
        pe: &rect(-5.0, -5.0, 5.0, 5.0),
        tol: TOL,
        room: TOL,
        drift: 0.0,
        loose: 0.0,
        lean: 0.0,
        climb: Ivl::from(0.0),
        fine: None,
    };
    for (part, n) in [(0.4, 2), (0.6, 3), (0.8, 3)] {
        let roots = [part * TOL, 2.5, 5.0 - part * TOL].map(super::Found::at);
        let each = at
            .each_crossing(roots.to_vec(), &[], |_, _| Ok(Vec::new()))
            .unwrap();
        assert_eq!(each.len(), n, "{part}: {each:?}");
        if n == 2 {
            // the line kept holds the other end of the way in its gap
            assert!(each[0].reach >= 2.0 * part * TOL * (1.0 - 1e-6), "{each:?}");
            assert!(each[0].reach <= TOL, "{each:?}");
        }
    }
}

/// `2^-32`, a fourth of the coincidence: two rulings that far apart are cut quite differently by
/// the side of [`leaning`]'s plane.
const HAIR: f64 = 1.0 / 4_294_967_296.0;

/// The answers of the crate's own entry point ([`crate::intersect`]) for the pair in both operand
/// orders: no pair here may go to the general method, which does not take a procedural wall.
fn entered(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    r: Resolution,
) -> [Closed<Intersection>; 2] {
    [(a, ae, b, be), (b, be, a, ae)].map(|(a, ae, b, be)| {
        let within = Length::from_mm(TOL);
        let mut budget = Budget::new(1 << 40);
        let got = crate::intersect(a, ae, b, be, acc, r, within, &mut budget, &Stop::new());
        match got {
            Ok(crate::Answer::Closed(i)) => Closed::Solved(i),
            other => panic!("{other:?}"),
        }
    })
}

/// The answers of `wall` with the plane across `y` through `o`, its first axis leaning 1e-10 to
/// the rulings and its extent ending at `x = o.x` there, in both operand orders: it keeps the
/// ruling at `o.x` from `z = -1` to 0 and nothing of the one a [`HAIR`] on. The wall as a sweep, then
/// as the net it is.
fn leaning((s, se): &(Surface, Extent2d), o: Point3, tol: f64) -> [Closed<Intersection>; 4] {
    let p = plane(o, Vec3::Y, Vec3::new(1.0, 0.0, 1e-10));
    let (pe, a) = (
        rect(-5.0, -5.0, 0.0, 5.0),
        Accuracy::new(Length::from_mm(tol)).unwrap(),
    );
    let r = Resolution::new(Length::from_mm(tol)).unwrap();
    let net = Surface::Nurbs(Arc::new(s.to_nurbs(se).unwrap()));
    let [x, y] = entered([s, &p], [se, &pe], [a, a], r);
    let [z, w] = entered([&net, &p], [se, &pe], [a, a], r);
    [x, y, z, w]
}

/// Whether `got` is the one line at `o.x` from `z = -1` to 0, met as `contact`.
fn is_the_ruling_kept(got: &Closed<Intersection>, o: Point3, contact: Contact) -> bool {
    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
        return false;
    };
    let [line] = &curves[..] else { return false };
    let [a, b] = ends(line);
    points.is_empty()
        && line.contact == contact
        && (a.x - o.x).abs() <= 1e-15 * (1.0 + o.x.abs())
        && (b.x - o.x).abs() <= 1e-15 * (1.0 + o.x.abs())
        && (a.z.min(b.z) + 1.0).abs() <= 1e-12
        && a.z.max(b.z).abs() <= 1e-4
}

/// An open polyline whose ends are a [`HAIR`] apart, both on the plane, is not closed there (t2's
/// control, PF6749): the plane's extent keeps nothing of the ruling at one end and half of the
/// other's, which is the answer whichever end is first. A polygon closed there has the same line.
#[test]
fn two_ends_near_each_other_are_not_a_seam() {
    for o in [[0.0, 0.0], [0.0, 10.0], [3.0, 10.0]] {
        let at = Point3::new(o[0], o[1], 0.0);
        for hair in [HAIR, 0.0] {
            let mut points = [[hair, 0.0], [1.0, 1.0], [-1.0, 1.0], [0.0, 0.0]]
                .map(|[x, y]| [o[0] + x, o[1] + y, 0.0]);
            for back in [false, true] {
                for got in leaning(&polyline(&points, Vec3::Z, [-1.0, 1.0]), at, TOL) {
                    assert!(
                        is_the_ruling_kept(&got, at, Contact::Transversal),
                        "{o:?} {hair} {back}: {got:?}"
                    );
                }
                points.reverse();
            }
        }
    }
}

/// A wall that starts on the plane and crosses it again a [`HAIR`] on (t2's control, PF6749):
/// `x = d - t`, `y = t (t - d)` over `[0, 1]`. The extent keeps nothing of the ruling at the end
/// and half of the crossing's, which is the answer from either end of the wall, at `y = 10` too,
/// where the dip between them, `2^-66`, is far under a double's rounding, and within a tolerance
/// the whole stretch is shorter than.
#[test]
fn an_end_does_not_stand_for_a_crossing_the_extent_keeps_beside_it() {
    let d = HAIR;
    for o in [[0.0, 0.0], [0.0, 10.0], [3.0, 10.0]] {
        let at = Point3::new(o[0], o[1], 0.0);
        let mut points = [[d, 0.0], [d - 0.5, -0.5 * d], [d - 1.0, 1.0 - d]]
            .map(|[x, y]| [o[0] + x, o[1] + y, 0.0]);
        for back in [false, true] {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let c = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
            let wall = swept(c, Vec3::Z, [-1.0, 1.0]);
            for tol in [TOL, 1e-6] {
                for got in leaning(&wall, at, tol) {
                    assert!(
                        is_the_ruling_kept(&got, at, Contact::Tangent),
                        "{o:?} {back} {tol}: {got:?}"
                    );
                }
            }
            points.reverse();
        }
    }
}

/// A fold whose tip is past the plane by `h`, one or two floats, crosses it at `x = -5 h` and
/// `5 h`: a side leaning 1e-10 to the two rulings cuts them `1e11 h` apart, each at its own place. A
/// tip on the plane to the last bit is one contact.
#[test]
fn a_fold_a_float_past_the_plane_is_cut_at_both_its_crossings() {
    let points = [[-4.0, 10.8, 0.0], [0.0, 10.0, 0.0], [4.0, 10.8, 0.0]];
    let wall = polyline(&points, Vec3::Z, [-1.0, 1.0]);
    for k in 0..=2 {
        let h = f64::from(k) * 8.0 * f64::EPSILON;
        let at = Point3::new(0.0, 10.0 + h, 0.0);
        for got in leaning(&wall, at, TOL) {
            if k == 0 {
                assert!(
                    is_the_ruling_kept(&got, at, Contact::Transversal),
                    "{got:?}"
                );
                continue;
            }
            let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
                panic!("{k}: {got:?}");
            };
            assert!(points.is_empty(), "{k}: {points:?}");
            let mut tops: Vec<f64> = curves
                .iter()
                .map(|c| ends(c).map(|e| e.z).into_iter().fold(-1.0, f64::max))
                .collect();
            tops.sort_by(f64::total_cmp);
            // a float of the parameter there is 1e-15 of `x` at most, 1e-5 along the side
            let want = [-5e10 * h, 5e10 * h];
            assert!(
                tops.len() == 2 && tops.iter().zip(want).all(|(t, w)| (t - w).abs() <= 1e-5),
                "{k}: {tops:?} {want:?}"
            );
        }
    }
}

/// The touching parabola `y = (2 t - 1)^2` has its tangent line at 1e-9 whether the plane's extent is
/// whole, ends at the line, or ends 1e-13 past it, through the crate's own entry point, from
/// either end of the wall and in both operand orders, at the origin and away from it (t2's
/// control, PF6749: a double hides the touch's height for some 1e-8 of the wall).
#[test]
fn a_touch_keeps_its_line_at_the_entry_point() {
    for o in [[0.0, 0.0], [3.0, 10.0], [128.0, 1024.0]] {
        let at = Point3::new(o[0], o[1], 0.0);
        let p = plane(at, Vec3::Y, Vec3::Z);
        let mut points =
            [[-1.0, 1.0], [0.0, -1.0], [1.0, 1.0]].map(|[x, y]| [o[0] + x, o[1] + y, 0.0]);
        for _ in 0..2 {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let c = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
            let (s, se) = swept(c, Vec3::Z, [0.0, 1.0]);
            for low in [-5.0, 0.0, 1e-13] {
                let pe = rect(-5.0, low, 5.0, 5.0);
                for got in entered([&s, &p], [&se, &pe], acc(), res()) {
                    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
                        panic!("{o:?} {low}: {got:?}");
                    };
                    assert!(points.is_empty(), "{o:?} {low}: {points:?}");
                    let [line] = &curves[..] else {
                        panic!("{o:?} {low}: {curves:?}")
                    };
                    assert_eq!(line.contact, Contact::Tangent);
                    let [a, b] = ends(line);
                    assert!((a.z - b.z).abs() == 1.0, "{line:?}");
                    for e in [a, b] {
                        assert!((e.x - o[0]).abs() <= 1e-12 && e.y == o[1], "{line:?}");
                    }
                }
            }
            points.reverse();
        }
    }
}

/// A wall whose stored numerators, `3 P` rounded, take it 1.85e-17 past the plane its control points
/// stay 5.55e-17 off (t2's control, PF6749): at 1e-9 it is its two crossings, 5.25e-9 of `x` to each
/// side of the middle, never one contact between them. Where only the net's first row goes past, its
/// other stored a float higher, no one ruling is all of the wall's: [`super::super::ruled`] leaves it
/// open.
#[test]
fn a_wall_is_read_from_the_numerators_it_is_evaluated_from() {
    let (a, b) = (1.672_000_000_000_000_2, 0.327_999_999_999_999_96);
    let ends_only = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let p = plane(Point3::new(0.0, 1.0, 0.0), Vec3::Y, Vec3::Z);
    let (se, pe) = (rect(0.0, 0.0, 1.0, 1.0), rect(-5.0, -5.0, 5.0, 5.0));
    for even in [true, false] {
        let row = |b: f64, z: f64| [[0.0, 3.0 * a, z], [3.0, b, z], [6.0, 3.0 * a, z]];
        let past = 3.0 * b;
        let rows = [
            row(past, 0.0),
            row(if even { past } else { past.next_up() }, 3.0),
        ];
        let points = (0..3).flat_map(|i| rows.map(|r| r[i])).collect();
        let net = scx_nurbs_surface::NurbsSurface::from_homogeneous(
            ends_only.clone(),
            up.clone(),
            scx_nurbs_surface::Net::new(3, 2, points).unwrap(),
            scx_nurbs_surface::Net::new(3, 2, vec![3.0; 6]).unwrap(),
        )
        .unwrap();
        if !even {
            let Surface::Plane(plane) = &p else {
                panic!("a plane")
            };
            for order in [Order::PlaneSecond, Order::PlaneFirst] {
                let got = super::super::ruled(&net, &se, plane, &pe, TOL, order);
                assert!(got.is_none(), "{got:?}");
            }
            // the first row's crossings, 5.25e-9 to each side of the middle, are at z = 0
            let s = Surface::Nurbs(Arc::new(net));
            let arms = [-5.25e-9, 5.25e-9].map(|x| Point3::new(1.0 + x, 1.0, 0.0));
            holds_or_says([&s, &p], [&se, &pe], &arms);
            continue;
        }
        let s = Surface::Nurbs(Arc::new(net));
        for (x, xe, y, ye) in [(&s, &se, &p, &pe), (&p, &pe, &s, &se)] {
            let within = Length::from_mm(TOL);
            let mut budget = Budget::new(1 << 40);
            let got = crate::intersect(
                x,
                xe,
                y,
                ye,
                acc(),
                res(),
                within,
                &mut budget,
                &Stop::new(),
            );
            let lines = match &got {
                Ok(crate::Answer::Closed(Intersection::Pieces { curves, .. })) => {
                    let mut xs: Vec<f64> = curves.iter().map(|c| ends(c)[0].x).collect();
                    xs.sort_by(f64::total_cmp);
                    xs
                }
                other => panic!("{even}: {other:?}"),
            };
            let [x, y] = lines[..] else {
                panic!("{even}: {got:?}")
            };
            for off in [1.0 - x, y - 1.0] {
                assert!((off - 5.25e-9).abs() <= 2e-11, "{even}: {lines:?}");
            }
        }
    }
}

/// Only heights that do not tell a side are read more closely: a search that spent its budget is
/// left as it is, in doubles and to twice the precision, and both spend one account.
#[test]
fn a_spent_search_is_not_asked_again() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![[-1.0, 11.0, 0.0], [0.0, 9.0, 0.0], [1.0, 11.0, 0.0]];
    let c = NurbsCurve::new(knots, points, None).unwrap();
    let curve = Curve::Nurbs(Arc::new(c.clone()));
    let plane = Plane::new(Frame::new(Point3::new(0.0, 10.0, 0.0), Vec3::Y, Vec3::X).unwrap());
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    let sweep = super::Sweep {
        generator: &c,
        along: Vec3::Z,
        u: [0.0, 1.0],
        v: [0.0, 1.0],
        v_at: 0.0,
        swapped: false,
        off: 0.0,
        held: 0.0,
        read: 0.0,
        net: None,
    };
    let at = super::Heights {
        sweep: &sweep,
        curve: &curve,
        plane: &plane,
        pe: &pe,
        tol: TOL,
        room: TOL,
        drift: 0.0,
        loose: 0.0,
        lean: 0.0,
        climb: Ivl::from(0.0),
        fine: None,
    };
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let mut spent = Budget::new(0);
    assert_eq!(at.turns(over, &mut spent).err(), Some(super::Left::Unread));
    assert_eq!(
        at.closer([0.0, 1.0], &[], &mut spent).err(),
        Some(super::Left::Unread)
    );
    let mut budget = Budget::new(super::PIECE_BUDGET);
    let turns = at.turns(over, &mut budget).unwrap();
    let used = budget.used();
    // the touch at 10 from the origin is under a double's rounding for longer than 1e-9
    assert_eq!(at.met(&turns).err(), Some(super::Left::Sign));
    assert_eq!(at.closer([0.0, 1.0], &[], &mut budget).unwrap().len(), 1);
    assert!(used > 0 && budget.used() > used);
}

/// A net's wall that only passes near a plane is decided at the entry point, never left unresolved:
/// the arc of radius 2 whose lowest point is `gap` over the plane meets nothing where the gap is past
/// the tolerance, one line at most within it, and two lines `2 sqrt(2 r d)` apart a depth `d` past it.
#[test]
fn a_net_wall_near_a_plane_is_decided() {
    let (r, tol) = (2.0, 1e-5);
    let turn = Extent1d::new(1.25 * core::f64::consts::PI, 1.75 * core::f64::consts::PI).unwrap();
    for x in [0.0, 100.0, 1000.0] {
        for gap in [0.5, 2.0, 10.0, 100.0].map(|k| k * tol) {
            for gap in [gap, -gap] {
                let (generator, range, _) = scx_surface::Generator::conic_arc(
                    Point3::new(x, r + gap, 0.0),
                    Vec3::new(r, 0.0, 0.0),
                    Vec3::new(0.0, r, 0.0),
                    turn,
                )
                .unwrap();
                let v = Extent1d::new(0.0, 10.0).unwrap();
                let e = Extrusion::from_generator(&generator, range, Vec3::Z, v).unwrap();
                let s = Surface::Procedural(Arc::new(Procedural::new(e).unwrap()));
                let se = rect(range.min(), 0.0, range.max(), 10.0);
                let net = Surface::Nurbs(Arc::new(s.to_nurbs(&se).unwrap()));
                let p = plane(Point3::new(x, 0.0, 0.0), Vec3::Y, Vec3::X);
                let pe = rect(-20.0, -20.0, 20.0, 20.0);
                let a = Accuracy::new(Length::from_mm(tol)).unwrap();
                let res = Resolution::new(Length::from_mm(tol)).unwrap();
                for got in entered([&net, &p], [&se, &pe], [a, a], res) {
                    let lines = match got {
                        Closed::Solved(Intersection::Empty) => 0,
                        Closed::Solved(Intersection::Pieces { curves, .. }) => curves.len(),
                        other => panic!("{x} {gap}: {other:?}"),
                    };
                    let right = if gap > tol {
                        lines == 0
                    } else if gap > 0.0 {
                        lines <= 1
                    } else {
                        lines == 2
                    };
                    assert!(right, "{x} {gap}: {lines} lines");
                }
            }
        }
    }
}

/// A net's wall that crosses a plane and passes half the tolerance over it elsewhere touches it there
/// too: a zigzag whose first valley is 1 under the plane and whose second is `gap` over it meets it at
/// x = -1.5 and -0.5, and at the second valley, x = 1, where `gap` is within the tolerance.
#[test]
fn a_wall_that_crosses_a_plane_touches_it_where_it_passes_near() {
    let tol = 1e-5;
    let a = Accuracy::new(Length::from_mm(tol)).unwrap();
    let res = Resolution::new(Length::from_mm(tol)).unwrap();
    let p = plane(Point3::ORIGIN, Vec3::Y, Vec3::X);
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    for (gap, want) in [
        (0.5 * tol, &[-1.5, -0.5, 1.0][..]),
        (2.0 * tol, &[-1.5, -0.5][..]),
    ] {
        let points = vec![
            [-2.0, 1.0, 0.0],
            [-1.0, -1.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, gap, 0.0],
            [2.0, 1.0, 0.0],
        ];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let c = NurbsCurve::new(knots, points, None).unwrap();
        let (s, se) = swept(c, Vec3::Z, [-1.0, 1.0]);
        let net = Surface::Nurbs(Arc::new(s.to_nurbs(&se).unwrap()));
        for got in entered([&net, &p], [&se, &pe], [a, a], res) {
            let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
                panic!("{gap}: {got:?}");
            };
            let mut x: Vec<f64> = curves.iter().map(|c| ends(c)[0].x).collect();
            x.sort_by(f64::total_cmp);
            assert!(points.is_empty() && x.len() == want.len(), "{gap}: {x:?}");
            assert!(
                x.iter().zip(want).all(|(x, w)| (x - w).abs() <= 1e-9),
                "{gap}: {x:?}"
            );
        }
    }
}

/// A touch whose ruling a side leaning 1e-10 cuts: where on it the touch lies is known to 1e-12, and
/// the side cuts the rulings that far apart 1e-2 differently. No line is proved, and the entry
/// point says so for the wall as a sweep and as a net alike, never that nothing is there.
#[test]
fn a_touch_a_leaning_side_cuts_is_never_nothing() {
    let points = vec![[-1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 1.0, 0.0]];
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(knots, points, None).unwrap();
    let (s, se) = swept(c, Vec3::Z, [-1.0, 1.0]);
    let net = Surface::Nurbs(Arc::new(s.to_nurbs(&se).unwrap()));
    let p = plane(Point3::ORIGIN, Vec3::Y, Vec3::new(1.0, 0.0, 1e-10));
    let pe = rect(-5.0, -5.0, 0.0, 5.0);
    for wall in [&s, &net] {
        for (a, ae, b, be) in [(wall, &se, &p, &pe), (&p, &pe, wall, &se)] {
            let within = Length::from_mm(TOL);
            let mut budget = Budget::new(1 << 40);
            let got = crate::intersect(
                a,
                ae,
                b,
                be,
                acc(),
                res(),
                within,
                &mut budget,
                &Stop::new(),
            );
            let told = match &got {
                Err(crate::SsiError::Procedural { .. } | crate::SsiError::Unresolved { .. }) => {
                    true
                }
                Ok(crate::Answer::Closed(Intersection::Pieces { curves, points })) => {
                    !curves.is_empty() || !points.is_empty()
                }
                Ok(crate::Answer::Traced(t)) => !t.branches.is_empty() || !t.touches.is_empty(),
                _ => false,
            };
            assert!(told, "{got:?}");
        }
    }
}

/// An arc wall touching a plane 100 from the origin, its height under a double's rounding for longer
/// than the tolerance: a line where the arc as given comes nearest the plane, or its two crossings
/// where its rounded control points take it past. The height those may be off, `h`, puts either
/// within `sqrt(2 r h)` of the touch.
#[test]
fn an_arc_away_from_the_origin_touches_a_plane_in_closed_form() {
    for r in [5.0, 50.0] {
        for (from, to) in [(0.0, 0.5), (0.25, 0.75)] {
            let turn = |t: f64| t * core::f64::consts::PI;
            let (generator, range, _) = scx_surface::Generator::conic_arc(
                Point3::new(100.0, 100.0 + r, 0.0),
                Vec3::new(r, 0.0, 0.0),
                Vec3::new(0.0, -r, 0.0),
                Extent1d::new(
                    turn(from + 0.5 * f64::from(u8::from(from == 0.0))),
                    turn(to + 0.5 * f64::from(u8::from(from == 0.0))),
                )
                .unwrap(),
            )
            .unwrap();
            let v = Extent1d::new(0.0, 10.0).unwrap();
            let e = Extrusion::from_generator(&generator, range, Vec3::Z, v).unwrap();
            let s = Surface::Procedural(Arc::new(Procedural::new(e).unwrap()));
            let se = rect(range.min(), 0.0, range.max(), 10.0);
            let p = plane(Point3::new(100.0, 100.0, 0.0), Vec3::Y, Vec3::X);
            let pe = rect(-200.0, -200.0, 200.0, 200.0);
            for tol in [1e-5, 1e-6, 1e-7, 1e-9] {
                let a = Accuracy::new(Length::from_mm(tol)).unwrap();
                let res = Resolution::new(Length::from_mm(tol)).unwrap();
                for got in entered([&s, &p], [&se, &pe], [a, a], res) {
                    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
                        panic!("{r} {from} {tol}: {got:?}");
                    };
                    assert!(
                        points.is_empty() && matches!(curves.len(), 1 | 2),
                        "{curves:?}"
                    );
                    let reach = (2.0 * r * 1e-13_f64).sqrt();
                    for c in &curves {
                        assert_eq!(c.contact, Contact::Tangent);
                        for e in ends(c) {
                            assert!((e.x - 100.0).abs() <= reach, "{r} {from} {tol}: {e:?}");
                        }
                    }
                }
            }
        }
    }
}

/// Two roots at floats next to each other are one crossing where the wall is on opposite sides
/// about them, and two where it is on one side: a fold's.
#[test]
fn crossings_at_the_next_float_are_one_only_between_opposite_sides() {
    let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap());
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    for (end, want) in [(1.0, 2), (-1.0, 1)] {
        let points = vec![[-1.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.0, end, 0.0]];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let c = NurbsCurve::new(knots, points, None).unwrap();
        let curve = Curve::Nurbs(Arc::new(c.clone()));
        let sweep = super::Sweep {
            generator: &c,
            along: Vec3::Z,
            u: [0.0, 2.0],
            v: [0.0, 1.0],
            v_at: 0.0,
            swapped: false,
            off: 0.0,
            held: 0.0,
            read: 0.0,
            net: None,
        };
        let at = super::Heights {
            sweep: &sweep,
            curve: &curve,
            plane: &plane,
            pe: &pe,
            tol: TOL,
            room: TOL,
            drift: 0.0,
            loose: 0.0,
            lean: 0.0,
            climb: Ivl::from(0.0),
            fine: None,
        };
        let roots = [1.0_f64, 1.0_f64.next_up()].map(super::Found::at);
        let each = at
            .each_crossing(roots.to_vec(), &[], |_, _| Ok(Vec::new()))
            .unwrap();
        assert_eq!(each.len(), want, "{end}: {each:?}");
    }
}

/// Where the general method found nothing, each ruling of a wall that may lie on the plane is told:
/// the two crossings of a parabola 1e-4 past it, none of one 1e-4 off it, and one stretch holding
/// both crossings where the search does not part them.
#[test]
fn the_rulings_a_pair_may_meet_on_are_told_where_nothing_was_found() {
    let found = crate::general::Traced::default();
    for (d, want) in [(1e-4, 2), (-1e-4, 0), (0.0, 1)] {
        let points = vec![[-1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 1.0, 0.0]];
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let (s, se) = swept(
            NurbsCurve::new(knots, points, None).unwrap(),
            Vec3::Z,
            [0.0, 2.0],
        );
        let s = Surface::Nurbs(Arc::new(s.to_nurbs(&se).unwrap()));
        let p = plane(Point3::new(0.0, d, 0.0), Vec3::Y, Vec3::X);
        let pe = rect(-5.0, -5.0, 5.0, 5.0);
        for swapped in [false, true] {
            let (pair, extents) = if swapped {
                ([&p, &s], [&pe, &se])
            } else {
                ([&s, &p], [&se, &pe])
            };
            let open = crate::left_open(pair, extents, acc(), res(), &found);
            assert_eq!(open.len(), want, "{d}: {open:?}");
            for &[a, b] in &open {
                assert!((a.x - b.x).abs() < 1e-12 && (a.x * a.x - d).abs() < 2e-5);
                assert!((b.z - a.z).abs() > 1.9, "{open:?}");
            }
        }
    }
}

/// Each of the points `at`, on both surfaces, is within the tolerance of what the entry point answers
/// for the pair in both orders, or it answers nothing and says so by an error (PF7402).
fn holds_or_says([a, b]: [&Surface; 2], [ae, be]: [&Extent2d; 2], at: &[Point3]) {
    for (x, xe, y, ye) in [(a, ae, b, be), (b, be, a, ae)] {
        let within = Length::from_mm(TOL);
        let mut budget = Budget::new(1 << 40);
        let (acc, stop) = (acc(), Stop::new());
        let got = crate::intersect(x, xe, y, ye, acc, res(), within, &mut budget, &stop);
        let curves: Vec<(Curve, Extent1d)> = match &got {
            Err(_) => continue,
            // it says so
            Ok(crate::Answer::Traced(t)) if t.owed == Some(Owed::BesideTangent) => continue,
            Ok(crate::Answer::Closed(Intersection::Pieces { curves, .. })) => {
                curves.iter().map(|c| (c.curve.clone(), c.span)).collect()
            }
            Ok(crate::Answer::Closed(_)) => Vec::new(),
            Ok(crate::Answer::Traced(t)) => t
                .branches
                .iter()
                .map(|b| (Curve::Nurbs(b.curve.clone()), b.curve.domain()))
                .collect(),
        };
        for &q in at {
            // the chords of 4096 steps: a line's own, and a branch's to far under the tolerance here
            let near = curves.iter().any(|(c, e)| {
                let step = |k: i32| c.point(e.min() + e.length() * f64::from(k) / 4096.0);
                (0..4096).any(|k| super::off(q, [step(k), step(k + 1)]) <= TOL)
            });
            assert!(near, "{q:?} is on both and not answered: {got:?}");
        }
    }
}

/// A net of degrees 2 and 1 whose control heights are the same in both rows, one weight a float under
/// 1 in the first and one over in the second (t2's control, PF6749). With `s = 2 u - 1` and `d` a
/// float's step the second row's height over the plane is `(s^2 - d (1 - s^2) / 2) / W`: two roots
/// `s^2 = d / (2 + d)`, 1.054e-8 to each side of the middle, over ten tolerances. The first row's is
/// `s^2 + d (1 - s^2) / 2` over its weight: it misses. No one ruling is the wall's: the closed form
/// says nothing, and the entry point answers both arms or refuses, in both orders, with the rows
/// turned round and with an extent that keeps one arm or half the wall. With the weights alike in
/// both rows there is one touch, or none, or two lines, all along the wall.
#[test]
fn a_wall_whose_weights_change_along_it_has_no_ruling_for_its_section() {
    let d = f64::EPSILON;
    let p = plane(Point3::new(0.0, 1.0, 0.0), Vec3::Y, Vec3::Z);
    let Surface::Plane(flat) = &p else {
        panic!("a plane")
    };
    let x = (d / (2.0 + d)).sqrt();
    // the plane's first axis is `z`, its second `x`
    let whole = rect(-5.0, -5.0, 5.0, 5.0);
    let right = rect(-5.0, 1.0, 5.0, 5.0);
    let net = |w: [f64; 2], turned: bool| {
        let mut rows = [(0.0, w[0]), (1.0, w[1])];
        if turned {
            rows.reverse();
        }
        let points = [[0.0, 2.0], [1.0, 0.0], [2.0, 2.0]];
        let mut hs = Vec::new();
        let mut ws = Vec::new();
        for (i, [x, y]) in points.into_iter().enumerate() {
            for (z, w) in rows {
                let w = if i == 1 { w } else { 1.0 };
                hs.push([x * w, y * w, z * w]);
                ws.push(w);
            }
        }
        scx_nurbs_surface::NurbsSurface::from_homogeneous(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            scx_nurbs_surface::Net::new(3, 2, hs).unwrap(),
            scx_nurbs_surface::Net::new(3, 2, ws).unwrap(),
        )
        .unwrap()
    };
    for turned in [false, true] {
        // the half of the wall that holds the second row
        let half = if turned {
            rect(0.0, 0.0, 1.0, 0.5)
        } else {
            rect(0.0, 0.5, 1.0, 1.0)
        };
        for se in [rect(0.0, 0.0, 1.0, 1.0), half] {
            for (pe, arms) in [(whole, vec![-x, x]), (right, vec![x])] {
                let n = net([1.0 - d, 1.0 + d], turned);
                for order in [Order::PlaneSecond, Order::PlaneFirst] {
                    let got = super::super::ruled(&n, &se, flat, &pe, TOL, order);
                    assert!(got.is_none(), "{turned}: {got:?}");
                }
                let arms: Vec<Point3> = arms
                    .into_iter()
                    .map(|x| Point3::new(1.0 + x, 1.0, 1.0))
                    .collect();
                let s = Surface::Nurbs(Arc::new(n));
                holds_or_says([&s, &p], [&se, &pe], &arms);
            }
        }
        let se = rect(0.0, 0.0, 1.0, 1.0);
        // the whole wall is answered by one tangent curve, which says that it may not be all
        let s = Surface::Nurbs(Arc::new(net([1.0 - d, 1.0 + d], turned)));
        for ([a, b], [ae, be]) in [([&s, &p], [&se, &whole]), ([&p, &s], [&whole, &se])] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let within = Length::from_mm(TOL);
                let mut budget = Budget::new(1 << 40);
                let got = crate::general::intersect_within_under(
                    a,
                    ae,
                    b,
                    be,
                    acc(),
                    res(),
                    within,
                    proofs,
                    &mut budget,
                    &Stop::new(),
                );
                let t = got.unwrap().settle_with(|_| ());
                assert_eq!(
                    t.owed,
                    Some(Owed::BesideTangent),
                    "{turned} {proofs:?}: {t:?}"
                );
                assert!(!t.branches.is_empty(), "{turned} {proofs:?}");
            }
        }
        // alike in both rows: over the plane by d / 2, on it, and past it by as much
        for (w, off) in [(1.0 - d, None), (1.0, Some(0.0)), (1.0 + d, Some(x))] {
            let s = Surface::Nurbs(Arc::new(net([w, w], turned)));
            for got in entered([&s, &p], [&se, &whole], acc(), res()) {
                let Closed::Solved(Intersection::Pieces { curves, .. }) = &got else {
                    panic!("{w}: {got:?}")
                };
                let mut xs: Vec<f64> = curves.iter().map(|c| ends(c)[0].x - 1.0).collect();
                xs.sort_by(f64::total_cmp);
                let right = match off {
                    Some(x) if x > 0.0 => {
                        matches!(xs[..], [a, b] if (a + x).abs() <= 1e-10 && (b - x).abs() <= 1e-10)
                    }
                    _ => matches!(xs[..], [a] if a.abs() <= 1e-9),
                };
                assert!(right, "{w}: {xs:?}");
                assert!(curves.iter().all(|c| (c.span.length() - 1.0).abs() <= 1e-9));
            }
        }
    }
}

/// Walls off an extrusion by half the tolerance, one and a half and three of it, so to both sides of
/// where [`super::super::ruled`] still reads them as one: over the plane `y = 1` the near row stands
/// `s^2` and the far one `s^2 (1 + f / 2)` or `s^2 - f / 2`, `s` the way along from the contact, `f` the
/// tolerances off. The first touches the plane along `s = 0` and nowhere else, and is answered so with
/// nothing owed at each. The second crosses it over a stretch of its far part, to `s = sqrt(f / 2)` on
/// the far row: each place there is answered, or the answer says that it may be missing one, with
/// the contact in the middle of the wall, on its side and a hair in from it.
#[test]
fn a_wall_a_little_off_an_extrusion_loses_no_crossing_beside_its_contact() {
    let p = plane(Point3::new(0.0, 1.0, 0.0), Vec3::Y, Vec3::Z);
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    let knots =
        |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
    // `k s^2 - d` over `s` from `a` to `a + 2`, as a Bezier's heights
    let row = |a: f64, k: f64, d: f64| {
        let b = a + 2.0;
        [k * a * a - d, k * a * b - d, k * b * b - d]
    };
    for f in [0.5, 1.5, 3.0] {
        for a in [-1.0, 0.0, -1e-5] {
            for crossing in [false, true] {
                let off = 0.5 * f * TOL;
                let far = if crossing {
                    row(a, 1.0, off)
                } else {
                    row(a, 1.0 + off, 0.0)
                };
                let mut points = Vec::new();
                for (i, near) in row(a, 1.0, 0.0).into_iter().enumerate() {
                    let x = a + i as f64;
                    points.push([x, 1.0 + near, 0.0]);
                    points.push([x, 1.0 + far[i], 1.0]);
                }
                let net = scx_nurbs_surface::Net::new(3, 2, points).unwrap();
                let n =
                    scx_nurbs_surface::NurbsSurface::new(knots(2), knots(1), net, None).unwrap();
                let (s, se) = (Surface::Nurbs(Arc::new(n)), rect(0.0, 0.0, 1.0, 1.0));
                let name = format!("{f} {a} {crossing}");
                let within = Length::from_mm(TOL);
                let mut budget = Budget::new(1 << 40);
                let got = crate::intersect(
                    &s,
                    &se,
                    &p,
                    &pe,
                    acc(),
                    res(),
                    within,
                    &mut budget,
                    &Stop::new(),
                );
                if crossing {
                    let arm = off.sqrt();
                    let at: Vec<Point3> = [-arm, arm]
                        .into_iter()
                        .filter(|&x| x >= a)
                        .map(|x| Point3::new(x, 1.0, 1.0))
                        .collect();
                    holds_or_says([&s, &p], [&se, &pe], &at);
                } else {
                    holds_or_says(
                        [&s, &p],
                        [&se, &pe],
                        &[0.0, 0.5, 1.0].map(|z| Point3::new(0.0, 1.0, z)),
                    );
                    if let Ok(crate::Answer::Traced(t)) = &got {
                        assert_eq!(t.owed, None, "{name}");
                    }
                }
            }
        }
    }
}

/// A curve found answers for its own length alone (PF7402, t2's control of review 1246T): the wall
/// `(x, x^2 + g(z), z)`, `x` from -1 to 1, straight between the rows `z` = 0 to 4 at `g` = 0, 0, 1/16,
/// 0 and `-2^-40`, against the plane `y = 0` at a coincidence of 1e-5. It touches the plane along
/// `x = 0` from `z` = 0 to 1, leaves it by a sixteenth, touches it again at `z = 3` and crosses it past
/// there, at `z = 4` at `x = 2^-20` to each side. All of that is within the coincidence of the line
/// `x = 0`, and 2 mm and more from the segment of it from 0 to 1.
#[test]
fn a_tangent_curve_answers_for_its_own_length_alone() {
    let knots = |d: usize, k: Vec<f64>| KnotVector::new(d, k).unwrap();
    let heights = [0.0, 0.0, 0.0625, 0.0, -1.0 / (1_u64 << 40) as f64];
    let points: Vec<[f64; 3]> = [(-1.0, 1.0), (0.0, -1.0), (1.0, 1.0)]
        .iter()
        .flat_map(|&(x, y)| {
            (0_u8..)
                .zip(heights)
                .map(move |(z, g)| [x, y + g, f64::from(z)])
        })
        .collect();
    let bent = knots(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let rows = knots(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]);
    let net = scx_nurbs_surface::Net::new(3, 5, points.clone()).unwrap();
    let along =
        scx_nurbs_surface::NurbsSurface::new(bent.clone(), rows.clone(), net, None).unwrap();
    // the same wall with its rows the other parameter
    let turned = (0..5)
        .flat_map(|j| (0..3).map(move |i| (i, j)))
        .map(|(i, j)| points[5 * i + j])
        .collect();
    let net = scx_nurbs_surface::Net::new(5, 3, turned).unwrap();
    let across = scx_nurbs_surface::NurbsSurface::new(rows, bent, net, None).unwrap();
    let Surface::Plane(p) = plane(Point3::ORIGIN, Vec3::Y, Vec3::Z) else {
        panic!("a plane")
    };
    // the plane's uv is `(z, x)`; its box keeps `z` up to `top`
    let upto = |top: f64| rect(-5.0, -5.0, top, 5.0);
    // `x = bow (1 - t^2)` over the segment from `z0` to `z1`, and its image on the wall
    let found = |[z0, z1]: [f64; 2], bow: f64| {
        let c = [
            [0.0, 0.0, z0],
            [2.0 * bow, 0.0, 0.5 * (z0 + z1)],
            [0.0, 0.0, z1],
        ];
        let k = knots(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
        let image = c.map(|[x, _, z]| [0.5 * (x + 1.0), z]);
        (NurbsCurve::new(k, c.to_vec(), None).unwrap(), image)
    };
    let doubted = |segments: &[[f64; 2]], bow: f64, [v0, v1]: [f64; 2], top: f64| {
        let curves: Vec<_> = segments.iter().map(|&s| found(s, bow)).collect();
        let answers = [false, true].map(|swapped| {
            let images: Vec<_> = curves
                .iter()
                .map(|(_, i)| i.map(|[u, v]| if swapped { [v, u] } else { [u, v] }))
                .collect();
            let curves: Vec<super::beside::Found<'_>> = curves
                .iter()
                .zip(&images)
                .map(|((c, _), i)| (c, &i[..]))
                .collect();
            let (n, e) = if swapped {
                (&across, rect(v0, 0.0, v1, 1.0))
            } else {
                (&along, rect(0.0, v0, 1.0, v1))
            };
            super::beside::beside(n, &e, &p, &upto(top), 1e-5, &curves)
        });
        assert_eq!(answers[0].is_some(), answers[1].is_some(), "{segments:?}");
        answers[0]
    };
    let whole = [0.0, 4.0];
    for one in [[0.0, 1.0], [1.0, 0.0]] {
        // the control, and the wall's far strip alone, whole and in part
        for over in [whole, [3.0, 4.0], [3.5, 4.0]] {
            let at = doubted(&[one], 0.0, over, 5.0).unwrap();
            // a place of the first strip in doubt: over 2 to 3, which touches at its far end, or 3 to 4
            assert!(at.z > 2.0 && at.x.abs() < 1e-3, "{one:?} {over:?}: {at:?}");
        }
        // cut where the curve ends, by the wall's extent or by the plane's: it is the whole contact
        assert_eq!(doubted(&[one], 0.0, [0.0, 1.0], 5.0), None, "{one:?}");
        assert_eq!(doubted(&[one], 0.0, whole, 1.0), None, "{one:?}");
        // the plane cut past the far touch
        assert!(doubted(&[one], 0.0, whole, 3.5).is_some(), "{one:?}");
    }
    // curves over the whole contact, in one piece and in two that end inside a strip, either way round
    for all in [&[[0.0, 4.0]][..], &[[4.0, 0.0]], &[[0.0, 3.5], [4.0, 3.5]]] {
        assert_eq!(doubted(all, 0.0, whole, 5.0), None, "{all:?}");
        assert_eq!(doubted(all, 1e-6, whole, 5.0), None, "{all:?}");
        // one that strays as far as the coincidence covers nothing
        assert!(doubted(all, 1.1e-5, whole, 5.0).is_some(), "{all:?}");
    }
    // a gap between two of them where the wall still crosses
    assert!(doubted(&[[0.0, 3.2], [3.4, 4.0]], 0.0, whole, 5.0).is_some());
}

/// A wall in the plane over a whole span whose next one has the heights `[0, 0, -d, 3 d]`: it
/// dips to `-d / 9` and crosses the plane halfway along that span. Whatever the size of the
/// coordinates along the plane, the strip is no answer without that crossing; where the dip is
/// within the tolerance the strip's end is not proved and the general method has the pair
/// (PF7486). Both ways along, over a short span too.
#[test]
fn a_wall_that_dips_past_its_strip_and_crosses_back_loses_no_crossing() {
    let mut faults = Vec::new();
    for x in [0.0, 1e9] {
        let floor = plane(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X);
        for (d, width) in [
            (0.0008, 1.0),
            (5e-6, 1.0),
            (0.0008, 1.0 / 64.0),
            (5e-6, 1.0 / 64.0),
        ] {
            for sign in [1.0, -1.0] {
                for back in [false, true] {
                    let end = 1.0 + width;
                    let mut points: Vec<[f64; 3]> = [
                        (0.0, 0.0),
                        (1.0 / 3.0, 0.0),
                        (2.0 / 3.0, 0.0),
                        (1.0, 0.0),
                        (1.0 + width / 3.0, 0.0),
                        (1.0 + width * 2.0 / 3.0, -d),
                        (end, 3.0 * d),
                    ]
                    .iter()
                    .map(|&(t, z)| [x + t, 0.0, sign * z])
                    .collect();
                    let mut knot = 1.0;
                    if back {
                        points.reverse();
                        knot = width;
                    }
                    let knots = vec![0.0, 0.0, 0.0, 0.0, knot, knot, knot, end, end, end, end];
                    let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None);
                    let (s, se) = swept(c.unwrap(), Vec3::Y, [-1.0, 1.0]);
                    let over = rect(-50.0, -50.0, 50.0, 50.0);
                    let got = intersect(&s, &se, &floor, &over, acc(), res());
                    let half = x + 1.0 + 0.5 * width;
                    let kept = match &got {
                        Closed::General => true,
                        Closed::Solved(Intersection::Mixed { curves, .. }) => {
                            curves.iter().any(|c| (ends(c)[0].x - half).abs() <= 1e-6)
                        }
                        _ => false,
                    };
                    if !kept {
                        faults.push(format!(
                            "x {x:e}, d {d:e}, width {width}, sign {sign}, back {back}: {got:?}"
                        ));
                    }
                }
            }
        }
    }
    assert!(faults.is_empty(), "\n{}", faults.join("\n"));
}

/// A wall in the plane over a span as stored, asked past its knot alone, in a frame turned in space
/// (PF7402 with PF7486): leaving as the cube of the way it is within the rounding of the plane for ten
/// tolerances, and the line at the knot, or where extents drawn in by less than the tolerance
/// begin, answers for that. One that dips past the plane and crosses back
/// halfway keeps its doubt, and so does one that comes from no span
/// in the plane and crosses it `1e-14^(1/3) = 2.2e-5` past the knot.
#[test]
fn a_line_that_ends_a_strip_answers_for_the_rounding_past_it() {
    let x = Vec3::new(2.0, 1.0, -2.0) * (1.0 / 3.0);
    let z = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let y = z.cross(x);
    let o = Point3::new(3.7, -1.3, 5.1);
    let frame = Frame::new(o, z, x).unwrap();
    let floor = Plane::new(frame);
    let at = |t: f64, v: f64, h: f64| (o + x * t + y * v + z * h).to_vec().to_array();
    let thirds = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0].map(|i| i / 3.0);
    for (name, heights, open) in [
        ("leaves", [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0], false),
        ("dips", [0.0, 0.0, 0.0, 0.0, 0.0, -1e-3, 3e-3], true),
        ("no strip", [1.0, 0.0, 0.0, -1e-14, 0.0, 0.0, 1.0], true),
    ] {
        for (side, from) in [
            (1.0, 1.0),
            (-1.0, 1.0),
            (1.0, 1.0 + 4e-10),
            (-1.0, 1.0 + 4e-10),
        ] {
            let points: Vec<[f64; 3]> = thirds
                .iter()
                .zip(heights)
                .flat_map(|(&t, h)| [0.0, 2.0].map(|v| at(t, v, side * h)))
                .collect();
            let net = scx_nurbs_surface::NurbsSurface::new(
                KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 2.]).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                scx_nurbs_surface::Net::new(7, 2, points).unwrap(),
                None,
            )
            .unwrap();
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let line = NurbsCurve::new(knots, vec![at(from, 0.0, 0.0), at(from, 2.0, 0.0)], None);
            let line = line.unwrap();
            let image = [[from, 0.0], [from, 1.0]];
            let got = super::beside::beside(
                &net,
                &rect(from, 0.0, 2.0, 1.0),
                &floor,
                &rect(-50.0, -50.0, 50.0, 50.0),
                TOL,
                &[(&line, &image)],
            );
            assert_eq!(got.is_some(), open, "{name} {side} {from}: {got:?}");
        }
    }
}

/// Two rows that leave the end of a strip at different places (t2's control, PF7402): over the span past
/// it the first rises by `3 x^2 (1 - x)` and comes back to `e = 1e-15`, the second is at `-e`; both stay so
/// over the next span and end high over the plane. Each row ends on the same side of it, and halfway
/// between them the wall rises 0.22 and is on the plane again all over the third span. That is no
/// rounding beside the strip's end: it is said that the wall may meet the plane there, whichever row
/// comes first and whichever way along.
#[test]
fn rows_that_leave_a_strip_at_different_places_keep_the_doubt_between_them() {
    let e = 1e-15;
    let first = [0., 0., 0., 0., 0., 1., e, e, e, e, e, 1., 1.];
    let second = [0., 0., 0., 0., 0., -e, -e, -e, -e, -e, -e, 1., 1.];
    let floor = Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap());
    for back in [false, true] {
        for mut rows in [[first, second], [second, first]] {
            let mut ends = (1.0, [1.0, 4.0]);
            if back {
                for r in &mut rows {
                    r.reverse();
                }
                ends = (3.0, [0.0, 3.0]);
            }
            let (from, [u0, u1]) = ends;
            let points = (0..13_u32)
                .flat_map(|i| {
                    let x = f64::from(i) / 3.0;
                    let [h, k] = rows.map(|r| r[i as usize]);
                    [[x, 0.0, h], [x, 1.0, k]]
                })
                .collect();
            let across = [
                0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 3., 3., 3., 4., 4., 4., 4.,
            ];
            let net = scx_nurbs_surface::NurbsSurface::new(
                KnotVector::new(3, across.to_vec()).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                scx_nurbs_surface::Net::new(13, 2, points).unwrap(),
                None,
            )
            .unwrap();
            let line = NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                vec![[from, 0.0, 0.0], [from, 1.0, 0.0]],
                None,
            )
            .unwrap();
            let image = [[from, 0.0], [from, 1.0]];
            let got = super::beside::beside(
                &net,
                &rect(u0, 0.0, u1, 1.0),
                &floor,
                &rect(-50.0, -50.0, 50.0, 50.0),
                TOL,
                &[(&line, &image)],
            );
            assert!(got.is_some(), "{back}");
        }
    }
}

/// A strip's end beside a span one step of a double wide (t2's control, PF7402): the rows leave the plane
/// to either side over it, by four times the rounding, so they are within the rounding for some 0.6 of the
/// span and off the plane at its end, a millimetre from the strip's; halfway between them the wall is
/// on the plane there. No parameter stands inside the span: none of it is the strip's end, and the doubt
/// stays, with the narrow span after the strip and before it.
#[test]
fn a_strips_end_takes_nothing_of_a_span_no_double_parts() {
    let next = 1.0_f64.next_up();
    let floor = Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap());
    let flat = [[0.0, 0.0, 0.0], [2.0, 1.0, 0.0]];
    let off = scx_surface::parting::rounding(Vec3::Z, Point3::new(0.0, 0.0, 0.0), &flat);
    for back in [false, true] {
        let (at, across) = if back {
            (0, [1., 1., 1., 1., next, next, next, 2., 2., 2., 2.])
        } else {
            (6, [0., 0., 0., 0., 1., 1., 1., next, next, next, next])
        };
        for side in [1.0, -1.0] {
            let points = (0..7_u32)
                .flat_map(|i| {
                    let h = if i == at { side * 4.0 * off } else { 0.0 };
                    let x = f64::from(i) / 3.0;
                    [[x, 0.0, h], [x, 1.0, -h]]
                })
                .collect();
            let net = scx_nurbs_surface::NurbsSurface::new(
                KnotVector::new(3, across.to_vec()).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                scx_nurbs_surface::Net::new(7, 2, points).unwrap(),
                None,
            )
            .unwrap();
            let line = NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
                None,
            )
            .unwrap();
            let knot = if back { next } else { 1.0 };
            let image = [[knot, 0.0], [knot, 1.0]];
            let got = super::beside::beside(
                &net,
                &rect(1.0, 0.0, next, 1.0),
                &floor,
                &rect(-50.0, -50.0, 50.0, 50.0),
                TOL,
                &[(&line, &image)],
            );
            assert!(got.is_some(), "{back} {side}");
        }
    }
}

/// Row PF9176: a flat net wall a hair to one side of the plane all the way, a tenth of the tolerance
/// off it and a little nearer at one end, is in it as one that crosses it by a hair is. The nearest
/// ruling was read as all there is, and where the plane's extent ends before it, as nothing. The
/// strip the two share is the plane's extent, `3 x 4`, whichever end is nearer and on either side;
/// a plane that ends before the wall shares nothing with it, and past the tolerance neither does any.
#[test]
fn a_flat_wall_a_hair_beside_the_plane_all_the_way_is_in_it() {
    let g = ground();
    for side in [1.0, -1.0] {
        for (h, meets) in [
            ([1e-10, 1.1e-10], true),
            ([1.1e-10, 1e-10], true),
            ([2e-8, 2.1e-8], false),
        ] {
            let at = |x: f64, y: f64, h: f64| [x, y, side * h];
            let rows = [
                at(0.0, 0.0, h[0]),
                at(0.0, 10.0, h[0]),
                at(6.0, 0.0, h[1]),
                at(6.0, 10.0, h[1]),
            ];
            let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = scx_nurbs_surface::NurbsSurface::new(
                knots(),
                knots(),
                scx_nurbs_surface::Net::new(2, 2, rows.to_vec()).unwrap(),
                None,
            )
            .unwrap();
            let s = Surface::Nurbs(Arc::new(net));
            let se = rect(0.0, 0.0, 1.0, 1.0);
            let over = |pe: &Extent2d| intersect(&s, &se, &g, pe, acc(), res());
            let got = over(&rect(1.0, 2.0, 4.0, 6.0));
            if !meets {
                assert!(
                    matches!(got, Closed::Solved(Intersection::Empty)),
                    "{got:?}"
                );
                continue;
            }
            let Closed::Solved(Intersection::Coincident(o)) = got else {
                panic!("{side} {h:?}: {got:?}");
            };
            let shared: f64 = o.iter().map(|x| area(&x.on_b).abs()).sum();
            assert!((shared - 12.0).abs() <= 1e-9, "{side} {h:?}: {shared}");
            let miss = over(&rect(7.0, 2.0, 9.0, 6.0));
            assert!(
                matches!(miss, Closed::Solved(Intersection::Empty)),
                "{miss:?}"
            );
        }
    }
}

/// A wall flat a part of the tolerance beside the plane for two spans, a little farther off by the end of
/// the third, that then goes through the plane: the search answers the crossing alone, for the strip is
/// nowhere at the plane. The strip is told beside it, up to its knot, and the crossing at the place by hand,
/// `h (1 - s^2) = s^2` on the last span. Either side of the plane, the wall run either way, and with
/// such a crossing at both ends.
#[test]
fn a_strip_beside_the_plane_is_told_with_the_crossing_past_it() {
    let (near, off) = (0.4 * TOL, 0.7 * TOL);
    let s = (off / (1.0 + off)).sqrt();
    let one = [
        [0.0, near],
        [0.5, near],
        [1.5, near],
        [2.5, off],
        [3.5, off],
        [4.0, -1.0],
    ];
    let both = [
        [0.0, -1.0],
        [0.5, off],
        [1.5, off],
        [2.5, off],
        [3.5, off],
        [4.0, -1.0],
    ];
    for (name, points, strip, met) in [
        ("one end", one, [0.0, 3.0], vec![3.0 + s]),
        ("both ends", both, [1.0, 3.0], vec![1.0 - s, 3.0 + s]),
    ] {
        for side in [1.0, -1.0] {
            for back in [false, true] {
                let mut poles = points.map(|[x, h]| [x, 0.0, side * h]).to_vec();
                if back {
                    poles.reverse();
                }
                let knots = vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0];
                let c = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), poles, None);
                let (wall, se) = swept(c.unwrap(), Vec3::Y, [0.0, 2.0]);
                let got = intersect(
                    &wall,
                    &se,
                    &ground(),
                    &rect(-9.0, -9.0, 9.0, 9.0),
                    acc(),
                    res(),
                );
                let Closed::Solved(Intersection::Mixed {
                    overlaps,
                    curves,
                    points,
                }) = &got
                else {
                    panic!("{name} {side} {back}: {got:?}");
                };
                assert!(points.is_empty(), "{name} {side} {back}: {points:?}");
                let shared: f64 = overlaps.iter().map(|x| area(&x.on_b).abs()).sum();
                let wide = 2.0 * (strip[1] - strip[0]);
                assert!(
                    (shared - wide).abs() <= 1e-9,
                    "{name} {side} {back}: {shared}"
                );
                // the lines past the strip, beside those that bound it at its knots
                let mut at: Vec<f64> = (curves.iter())
                    .map(|c| ends(c)[0].x)
                    .filter(|x| *x < strip[0] - 1e-6 || strip[1] + 1e-6 < *x)
                    .collect();
                at.sort_by(f64::total_cmp);
                assert!(
                    at.len() == met.len()
                        && at.iter().zip(&met).all(|(a, b)| (a - b).abs() <= 1e-9),
                    "{name} {side} {back}: {at:?}"
                );
            }
        }
    }
}

/// The width of the strip that a closed wall shares with the plane `z = 0`'s face over `x` from -3 to `end`, or
/// from `-end` to 3 (`other`). The wall is flat from x = -3 to 1 and from there on `off / 2` over the plane at
/// x = 3 and `off` at x = 5. It is cut a share `within` of a span past the knot after its control point
/// `cut`.
fn shared_to(
    end: f64,
    off: f64,
    (cut, within): (usize, f64),
    [other, below, swap]: [bool; 3],
) -> f64 {
    let poles = [
        [-6.0, -2.0],
        [-4.0, 0.0],
        [-2.0, 0.0],
        [0.0, 0.0],
        [2.0, 0.0],
        [4.0, off],
        [6.0, off],
        [8.0, 4.0],
        [8.0, 9.0],
        [-8.0, 9.0],
        [-8.0, -3.0],
    ];
    let n = poles.len();
    let pole = |k: usize| {
        let [x, z] = poles[(k + cut) % n];
        let (x, z) = (if other { -x } else { x }, if below { -z } else { z });
        [x, 0.0, z]
    };
    let mix = |a: [f64; 3], b: [f64; 3], t: f64| [0, 1, 2].map(|i| a[i] + t * (b[i] - a[i]));
    // the points of the spline cut at `within`: its blossoms at the knots about the cut
    let before = mix(pole(0), pole(1), 0.5 * (1.0 + within));
    let after = mix(pole(1), pole(2), 0.5 * within);
    let seam = mix(before, after, within);
    let mut points = vec![seam, after];
    points.extend((2..=n).map(pole));
    points.extend([before, seam]);
    let mut knots = vec![within; 3];
    knots.extend((1..=n).map(|k| k as f64));
    knots.extend([n as f64 + within; 3]);
    if within == 0.0 {
        // no second knot at the cut
        points.remove(n + 1);
        knots.remove(n + 2);
    }
    let c = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap();
    let (wall, se) = swept(c, Vec3::Y, [0.0, 2.0]);
    let face = if other {
        rect(-end, -9.0, 3.0, 9.0)
    } else {
        rect(-3.0, -9.0, end, 9.0)
    };
    let got = if swap {
        intersect(&ground(), &face, &wall, &se, acc(), res())
    } else {
        intersect(&wall, &se, &ground(), &face, acc(), res())
    };
    let Closed::Solved(Intersection::Mixed { overlaps, .. } | Intersection::Coincident(overlaps)) =
        &got
    else {
        panic!("end {end} off {off} cut {cut}+{within}: {got:?}");
    };
    let shared = |x: &Overlap| area(if swap { &x.on_a } else { &x.on_b }).abs();
    0.5 * overlaps.iter().map(shared).sum::<f64>()
}

/// A face that ends past a strip's last knot, at x = 3, where the wall is within the tolerance of it to the
/// face's own side: the strip goes on to that side, wherever the wall's cut is, at either end, from
/// either side of the plane and in either order. A wall that is off by the tolerance itself at the side,
/// or by a little more, leaves the strip at the knot.
#[test]
fn a_strip_goes_on_to_the_faces_side_where_the_wall_is_within_the_tolerance_all_the_way() {
    // the wall's height at x = 4 is 7/8 of `off`
    let at_side = TOL / 0.875;
    for (end, off, wide) in [
        (4.0, 0.99 * at_side, 7.0),
        (4.0, at_side, 6.0),
        (4.0, 1.01 * at_side, 6.0),
        (4.0, 1.5 * at_side, 6.0),
        (3.2, 1.6 * TOL, 6.2),
        (2.5, 1.6 * TOL, 5.5),
        (3.0, 1.6 * TOL, 6.0),
        // the side at the knot but for the rounding of its place
        (3.0 + 4e-15, 1.6 * TOL, 6.0),
        (3.0 - 4e-15, 1.6 * TOL, 6.0),
    ] {
        for cut in 0..11 {
            for within in [0.0, 0.3, 0.5, 0.75] {
                for k in 0..8 {
                    let how = [k & 1 == 1, k & 2 == 2, k & 4 == 4];
                    let got = shared_to(end, off, (cut, within), how);
                    assert!(
                        (got - wide).abs() <= 1e-7,
                        "end {end} off {off:e} cut {cut}+{within} {how:?}: {got} for {wide}"
                    );
                }
            }
        }
    }
}

/// The runs of whole spans of the wall over `c` in the plane at the height `up` ([`super::lying`]), to 1e-5.
fn runs_of(c: &NurbsCurve<3>, up: f64) -> Option<Vec<[f64; 2]>> {
    let d = c.domain();
    let wall = super::Sweep {
        generator: c,
        along: Vec3::Y,
        u: [d.min(), d.max()],
        v: [0.0, 1.0],
        v_at: 0.0,
        off: 0.0,
        held: 0.0,
        read: 0.0,
        swapped: false,
        net: None,
    };
    let pieces = super::WholePieces::new(c);
    let at = (Vec3::Z, Point3::new(0.0, 0.0, up));
    super::lying(&wall, &pieces, at, 1e-5, wall.u)
}

/// A curve of the degree `p` over the spans between the `ends`, through a corner at each, and the same run
/// backwards over `[0, last - t]`.
fn cornered(p: usize, points: &[[f64; 3]], ends: &[f64]) -> [NurbsCurve<3>; 2] {
    let last = ends[ends.len() - 1];
    let made = |points: Vec<[f64; 3]>, ends: Vec<f64>| {
        let mut knots = vec![ends[0]];
        for &t in &ends {
            knots.extend(std::iter::repeat_n(t, p));
        }
        knots.push(last);
        NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, None).unwrap()
    };
    [
        made(points.to_vec(), ends.to_vec()),
        made(
            points.iter().rev().copied().collect(),
            ends.iter().rev().map(|t| last - t).collect(),
        ),
    ]
}

/// A flat span and one that bends off the plane by many tolerances, the two one polynomial to the rounding of a
/// height of 1 km or of the degree 31: only the flat one is in the plane. The bend's middle is
/// `0.001 * 924 / 4096` off it, and `C(31, 15) / 2^31`. With the flat span after the bent one, before it,
/// and before it through the wall's seam, where a third span is off the plane.
#[test]
fn a_span_that_bends_within_the_rounding_of_its_piece_is_not_in_the_plane() {
    for (p, up, bent, bend) in [(12, 1e6, 18, 1e-3), (31, 0.0, 46, 1.0)] {
        let mut points: Vec<[f64; 3]> = (0..=2 * p).map(|i| [i as f64, 0.0, up]).collect();
        points[bent][2] += bend;
        let [forth, back] = cornered(p, &points, &[0.0, 1.0, 2.0]);
        assert_eq!(runs_of(&forth, up), Some(vec![[0.0, 1.0]]), "{p}");
        assert_eq!(runs_of(&back, up), Some(vec![[1.0, 2.0]]), "{p}");

        // the bent span first, then the way round, then the flat one up to the seam
        let n = p as f64;
        let mut ring: Vec<[f64; 3]> = points[p..].to_vec();
        for i in 1..p {
            ring.push([2.0 * n - 2.0 * i as f64, 0.0, up + 5.0]);
        }
        ring.extend_from_slice(&points[..=p]);
        let [forth, back] = cornered(p, &ring, &[0.0, 1.0, 2.0, 3.0]);
        assert_eq!(runs_of(&forth, up), Some(vec![[2.0, 3.0]]), "{p}, seam");
        assert_eq!(runs_of(&back, up), Some(vec![[0.0, 1.0]]), "{p}, seam");
    }
}

/// Two knots one step apart on a polyline: it falls a millimetre to the plane between them, and lies in the plane
/// from the second one on alone.
#[test]
fn a_span_between_two_knots_a_step_apart_is_not_read_as_the_next() {
    let points = [
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [2.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
    ];
    let (a, b) = (1.0 + f64::EPSILON, 1.0 + 2.0 * f64::EPSILON);
    let [forth, back] = cornered(1, &points, &[0.0, a, b, 2.0]);
    assert_eq!(runs_of(&forth, 0.0), Some(vec![[b, 2.0]]));
    assert_eq!(runs_of(&back, 0.0), Some(vec![[0.0, 2.0 - b]]));
}
