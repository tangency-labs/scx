// Written for solidcorex. Apache-2.0.
//! A narrow bump in an otherwise straight spline side: the pin's #36536 (it is extruded, not
//! taken for a line), #36796 (its rails are drawn with the bump) and #37355 (its facets follow
//! the bump all the way up). A cubic B-spline at even knots with one control point raised `h`
//! has a bump `2 h / 3` high and four spans wide, of area `h` times the span: all closed forms.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Brep;
use scx_make::{Span, extrude_joined};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment, nurbs_segments};
use scx_tess::{Mesh, TessSpec, display_mesh, plan, tessellate};

use crate::sc_b13::{clean, doc, mm, p2, volume, with_cx, xy};

const LENGTH: f64 = 8.0;
const HEIGHT: f64 = 10.0;

/// The span between the knots of a side on `n` control points.
fn step(n: usize) -> f64 {
    LENGTH / (n - 3) as f64
}

/// The straight side on `n` control points but for control point `at`, raised `h`.
fn side(n: usize, at: usize, h: f64) -> NurbsCurve<2> {
    let last = n - 3;
    let mut knots = vec![0.0; 3];
    knots.extend((0..=last).map(|i| LENGTH * i as f64 / last as f64));
    knots.extend([LENGTH; 3]);
    let points = (0..n)
        .map(|i| {
            let x = (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0;
            [x, if i == at { h } else { 0.0 }]
        })
        .collect();
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
}

/// The 8 x 4 x 10 block whose side y = 0 is that spline.
fn block(n: usize, at: usize, h: f64) -> Brep {
    let mut outer = nurbs_segments(&side(n, at, h)).unwrap();
    let mut joins: Vec<bool> = (0..outer.len()).map(|i| i > 0).collect();
    outer.extend([
        Segment::line(p2(LENGTH, 0.0), p2(LENGTH, -4.0)),
        Segment::line(p2(LENGTH, -4.0), p2(0.0, -4.0)),
        Segment::line(p2(0.0, -4.0), p2(0.0, 0.0)),
    ]);
    joins.extend([false; 3]);
    // Counter-clockwise, as a region's outer loop runs.
    let outer: Vec<Segment> = outer.iter().rev().map(Segment::reversed).collect();
    // A joint is marked on the later of its two segments, which is the other one run backwards.
    let k = joins.iter().filter(|j| **j).count();
    let joins: Vec<bool> = (0..outer.len()).map(|i| i > 3 && i < 4 + k).collect();
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(HEIGHT));
    with_cx(|cx| extrude_joined(&region, &[joins], &xy(), span, cx))
        .unwrap()
        .body
}

/// How high the side stands at `x`.
fn stands(n: usize, at: usize, h: f64, x: f64) -> f64 {
    let t = (x / step(n) - (at as f64 - 1.0)).abs();
    let b = if t < 1.0 {
        2.0 / 3.0 - t * t + t * t * t / 2.0
    } else if t < 2.0 {
        (2.0 - t) * (2.0 - t) * (2.0 - t) / 6.0
    } else {
        0.0
    };
    h * b
}

/// The farthest a facet's side near y = 0 runs from the spline side, square to it.
fn strays(
    (points, triangles): &(Vec<Point3>, Vec<[u32; 3]>),
    height: impl Fn(f64) -> f64,
) -> (f64, Point3) {
    let mut worst = (0.0_f64, Point3::ORIGIN);
    for t in triangles {
        let c = t.map(|i| points[i as usize]);
        // The spline side's facets alone: not the caps' (one z) nor the end walls' (one x).
        let flat = |of: fn(&Point3) -> f64| c.iter().all(|q| (of(q) - of(&c[0])).abs() < 1e-9);
        if c.iter().any(|q| q.y < -0.5) || flat(|q| q.z) || flat(|q| q.x) {
            continue;
        }
        for (p, q) in [(c[0], c[1]), (c[1], c[2]), (c[2], c[0])] {
            let cuts = ((q.x - p.x).abs() / 0.005).ceil().max(1.0) as u32;
            for i in 0..=cuts {
                let at = p + (q - p) * (f64::from(i) / f64::from(cuts));
                if (at.y - height(at.x)).abs() <= worst.0.max(1e-3) {
                    continue;
                }
                let near = (-200..=200)
                    .map(|j| at.x + f64::from(j) * 0.001)
                    .map(|x| Point3::new(x, height(x), at.z).distance(at))
                    .fold(f64::INFINITY, f64::min);
                if near > worst.0 {
                    worst = (near, at);
                }
            }
        }
    }
    worst
}

/// The pin's `a_narrow_bump_in_a_straight_spline_side_is_extruded` (#36536).
#[test]
fn a_narrow_bump_in_a_straight_spline_side_is_extruded() {
    for h in [0.0, 0.3, 0.03] {
        let b = block(200, 71, h);
        let (want, got) = ((LENGTH * 4.0 + h * step(200)) * HEIGHT, volume(&b));
        assert!((got - want).abs() < 1e-7, "{h}: {got}, not {want}");
        assert_eq!(b.faces().count(), 6, "{h}");
        clean(&b, "bump");
    }
}

/// The pin's `a_narrow_bump_between_a_spline_s_quarter_points_is_drawn` (#36796) and
/// `a_narrow_bump_in_an_extruded_spline_side_is_as_high_all_the_way_up` (#37355), on the block:
/// every facet stays within a tenth over the chord of the side, on the rails and between them.
#[test]
fn a_narrow_bump_in_a_spline_side_is_meshed_all_the_way_up() {
    let mut wrong = Vec::new();
    for (n, at) in [(41, 20), (201, 71), (201, 90)] {
        let b = block(n, at, 0.3);
        for chord in [0.0027, 0.01] {
            for how in ["proved", "drawn", "plan"] {
                let spec = TessSpec::new(mm(chord), b.resolution()).unwrap();
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let whole = |m: Mesh| (m.positions, m.triangles);
                let m = match how {
                    "drawn" => {
                        let (m, _) = display_mesh(&b, &spec, &mut budget, &stop).unwrap();
                        (m.positions().to_vec(), m.triangles().to_vec())
                    }
                    "plan" => whole(plan(&b, &spec, &mut budget, &stop).unwrap().0),
                    _ => whole(tessellate(&b, &spec, &mut budget, &stop).unwrap()),
                };
                let (off, place) = strays(&m, |x| stands(n, at, 0.3, x));
                // Its two rims joined and no point between: the pin draws 172 triangles at most at 201
                // points, where a lattice refined all over the bump took 22,074.
                let most = if how == "drawn" { 400 } else { 4000 };
                if off > 1.1 * chord || m.1.len() > most {
                    wrong.push((n, at, chord, how, off, place, m.1.len()));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}
