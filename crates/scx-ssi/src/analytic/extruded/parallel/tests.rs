// Written for solidcorex. Apache-2.0.
//! Truth for a plane along the sweep: the pin's `plane_patch` and sweep-parallel tests
//! (`surf_of_extrusion/p2.rs`), each answer checked against its closed form: a polyline's
//! crossing by a plane is a ratio of its vertices' heights, a strip's area its width times
//! the sweep.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Closed, Extrusion, Plane, Procedural, Surface};

use super::super::super::{Contact, Intersection, IntersectionCurve, Overlap, intersect};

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
    for e in ends(c) {
        assert!(e.x.abs() <= 1e-6 && e.y.abs() <= TOL, "{e:?}");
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
    let got = intersect(&s, &se, &p, &rect(-5.0, 1e-6, 5.0, 5.0), acc(), res());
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

/// The pin's `tangential_departure_declines`: a quadratic generator in the plane over
/// `[0, 1]` leaving it tangentially (control heights `0, 0, h`), within the tolerance past
/// the end over far more than a steep departure's run: the general method.
#[test]
fn tangential_departure_declines() {
    for h in [1e-3, 1.0, 1e3] {
        let c = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
            vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.5, 0.0, 0.0],
                [2.0, 0.0, h],
            ],
            None,
        )
        .unwrap();
        let (s, se) = swept(c, Vec3::Y, [-1.0, 1.0]);
        let got = intersect(
            &s,
            &se,
            &ground(),
            &rect(-50.0, -50.0, 50.0, 50.0),
            acc(),
            res(),
        );
        assert!(general(&got), "h {h:e}: {got:?}");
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
