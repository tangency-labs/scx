// Written for solidcorex. Apache-2.0.
//! A plane against a bevel whose rim stands a few `1e-6` off it, within the coincidence
//! (row PF7189, review 1222vP's two controls). The bevel rises at 0.3 from a closed rim of
//! radius 20. With the rim `6e-6` under the plane all round, the crossing is one circle
//! `2e-5` further out, two coincidences from the rim. With the rim `6e-6 cos 2 theta` under
//! it, the bevel crosses the plane beside two stretches of the rim and stays above it
//! beside the other two: two arcs, each from the rim to the rim. The rim is no part of the
//! answer in either, although all of it lies within the coincidence of the plane.
//!
//! And two straight bevels with the rail a chamfer's net has: on the plane at its knots, off
//! it by `6e-6` between them (the reported groove's rail on its torus). One touches the plane
//! at the knots to second order; the other crosses it `5e-6` past a knot.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::super::Survey;
use super::super::field;
use super::super::traced::{Branch, OnSurface, Traced};
use super::super::zeros::{Chain, Open};
use crate::error::SsiError;

const DIP: f64 = 6e-6;
const SLOPE: f64 = 0.3;
const TOL: f64 = 1e-5;

/// The bevel: `v` outward from radius 20 to 21, `u` once round, at height
/// `SLOPE (r - 20) - dip`; `dip` is `most` all round, or runs through `most`, 0, `-most`, 0
/// twice.
fn ring(varies: bool, most: f64) -> Surface {
    let mut knots = vec![0.0; 3];
    knots.extend((1..8).flat_map(|i| [f64::from(i) / 8.0; 2]));
    knots.extend([1.0; 3]);
    let half = fmath::cos(core::f64::consts::PI / 8.0);
    let dips = [1.0, 1.0, 0.0, -1.0, -1.0, -1.0, 0.0, 1.0];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..17_u32 {
        let odd = i % 2 == 1;
        let a = core::f64::consts::TAU * f64::from(i % 16) / 16.0;
        let far = if odd { 1.0 / half } else { 1.0 };
        let dip = most * if varies { dips[(i % 8) as usize] } else { 1.0 };
        for r in [20.0, 21.0] {
            points.push([
                r * far * fmath::cos(a),
                r * far * fmath::sin(a),
                SLOPE * (r - 20.0) - dip,
            ]);
            weights.push(if odd { half } else { 1.0 });
        }
    }
    let net = NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(17, 2, points).unwrap(),
        Some(Net::new(17, 2, weights).unwrap()),
    );
    Surface::Nurbs(Arc::new(net.unwrap()))
}

/// A straight bevel, `v` across it from `y = 0` to 1 at height `SLOPE y - h(x)`: each span
/// of `heights` is one unit of `x`, its row the Bernstein coefficients of `h` over it.
fn straight(heights: &[[f64; 5]]) -> (Surface, Extent2d) {
    turned(heights, 0.0)
}

/// [`straight`], shifted in `y` by `turn` a unit of `x` past the first span: its rail turns at
/// the knot there, and the heights stay.
fn turned(heights: &[[f64; 5]], turn: f64) -> (Surface, Extent2d) {
    let mut knots = vec![0.0];
    let mut points = Vec::new();
    let mut end = 0.0;
    for (k, row) in heights.iter().enumerate() {
        let at = |i: usize| end + f64::from(u8::try_from(i).unwrap()) / 4.0;
        knots.extend([end; 4]);
        for (i, h) in row.iter().enumerate().skip(usize::from(k > 0)) {
            let y = turn * (at(i) - 1.0).max(0.0);
            points.extend([[at(i), y, -h], [at(i), y + 1.0, SLOPE - h]]);
        }
        end += 1.0;
    }
    knots.extend([end; 5]);
    let net = NurbsSurface::new(
        KnotVector::new(4, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(points.len() / 2, 2, points).unwrap(),
        None,
    );
    let uv = Extent2d::from_bounds(0.0, 0.0, end, 1.0).unwrap();
    (Surface::Nurbs(Arc::new(net.unwrap())), uv)
}

/// The field path's answer between the plane and `net` over `uv`, in either order of the two,
/// no march after it.
fn trace(net: &Surface, uv: &Extent2d, plane_first: bool) -> Result<Traced, SsiError> {
    let wide = Extent2d::from_bounds(-30.0, -30.0, 30.0, 30.0).unwrap();
    trace_in(net, uv, &wide, plane_first)
}

/// [`trace`] with the plane over `window` alone.
fn trace_in(
    net: &Surface,
    uv: &Extent2d,
    window: &Extent2d,
    plane_first: bool,
) -> Result<Traced, SsiError> {
    trace_on(net, uv, &Plane::new(Frame::WORLD), window, plane_first)
}

/// [`trace_in`] with the plane `plane` in place of `z = 0` over the world's x and y.
fn trace_on(
    net: &Surface,
    uv: &Extent2d,
    plane: &Plane,
    window: &Extent2d,
    plane_first: bool,
) -> Result<Traced, SsiError> {
    let plane = Surface::Plane(*plane);
    let (a, ae, b, be) = if plane_first {
        (&plane, window, net, uv)
    } else {
        (net, uv, &plane, window)
    };
    let exact = Accuracy::new(Length::from_mm(0.0)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let survey = Survey::new(a, ae, b, be, [exact; 2], res, &mut budget, &stop).unwrap();
    let found = survey.candidates();
    field::trace(
        found,
        [a, b],
        [ae, be],
        found.floor(),
        1e-5,
        &[],
        &mut budget,
        &stop,
    )
    .map(Option::unwrap)
}

/// The branches of [`trace`], which answers by itself and gives nothing else.
fn branches(net: &Surface, uv: &Extent2d, plane_first: bool) -> Vec<Branch> {
    let t =
        trace(net, uv, plane_first).unwrap_or_else(|e| panic!("plane first {plane_first}: {e:?}"));
    assert!(t.touches.is_empty() && t.coincident.is_empty(), "{t:?}");
    t.branches
}

/// Each branch of the closed bevel's section: its length and the least and greatest `v` it
/// reaches on the bevel.
fn section(varies: bool, most: f64, plane_first: bool) -> Vec<[f64; 3]> {
    let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let mut out: Vec<[f64; 3]> = branches(&ring(varies, most), &uv, plane_first)
        .iter()
        .map(|b| {
            let on = &b.pcurves[usize::from(plane_first)];
            let d = b.curve.domain();
            let c = Curve::Nurbs(Arc::clone(&b.curve));
            let at = |k: u32| d.min() + (d.max() - d.min()) * f64::from(k) / 512.0;
            let len = (0..512)
                .map(|k| c.point(at(k + 1)).distance(c.point(at(k))))
                .sum();
            let v = |k| on.point(at(k)).y;
            [
                len,
                (0..=512).map(v).fold(f64::INFINITY, f64::min),
                (0..=512).map(v).fold(0.0, f64::max),
            ]
        })
        .collect();
    out.sort_by(|x, y| x[0].total_cmp(&y[0]));
    out
}

/// The crossing is the circle of radius `20 + dip / SLOPE`, not the rim: in `v`, 2e-5 out, or
/// 3.3e-5 where the rim lies a hair within the coincidence, which no bound of the answer
/// (1e-5 at a slope of 0.3) reaches the rim from.
#[test]
fn a_rim_wholly_under_the_plane_leaves_the_circle_beside_it() {
    for (dip, first) in [(DIP, false), (DIP, true), (9.9e-6, false), (9.9e-6, true)] {
        let s = section(false, dip, first);
        assert_eq!(s.len(), 1, "{s:?}");
        let around = core::f64::consts::TAU * (20.0 + dip / SLOPE);
        // the chords of 512 steps fall short of the circle by (2 pi / 512)^2 / 24 of it
        assert!((s[0][0] - around).abs() < 1e-3, "{s:?} {around}");
        assert!((s[0][1] - dip / SLOPE).abs() < 1e-7, "{s:?}");
        assert!((s[0][2] - dip / SLOPE).abs() < 1e-7, "{s:?}");
    }
}

/// Two arcs, over the two quarters of the rim that lie under the plane, each as far out as
/// the whole circle at its middle and on the rim at its ends; none over the other quarters.
/// The net's seam runs through the middle of one, which is cut there into its halves.
#[test]
fn a_rim_that_crosses_the_plane_leaves_an_arc_over_each_part_under_it() {
    let quarter = 10.0 * core::f64::consts::PI;
    for first in [false, true] {
        let s = section(true, DIP, first);
        assert_eq!(s.len(), 3, "{s:?}");
        for (a, len) in s.iter().zip([0.5 * quarter, 0.5 * quarter, quarter]) {
            assert!((a[0] - len).abs() < 1e-3, "{a:?} {len}");
            assert!(a[1].abs() < 1e-7, "{a:?}");
            assert!((a[2] - DIP / SLOPE).abs() < 1e-7, "{a:?}");
        }
    }
}

/// The bevel's points under the branches of [`straight`]'s section, in order of `x`: one row
/// per branch.
fn feet(heights: &[[f64; 5]], plane_first: bool) -> Vec<Vec<[f64; 2]>> {
    let (net, uv) = straight(heights);
    let mut out: Vec<Vec<[f64; 2]>> = branches(&net, &uv, plane_first)
        .iter()
        .map(|b| {
            let on = &b.pcurves[usize::from(plane_first)];
            let d = b.curve.domain();
            let mut row: Vec<[f64; 2]> = (0..=512_u32)
                .map(|k| on.point(d.min() + (d.max() - d.min()) * f64::from(k) / 512.0))
                .map(|p| [p.x, p.y])
                .collect();
            if row[0][0] > row[512][0] {
                row.reverse();
            }
            row
        })
        .collect();
    out.sort_by(|a, b| a[0][0].total_cmp(&b[0][0]));
    out
}

/// The bar of a rim span: an eighth of the coincidence, which a rail this near the plane is
/// taken as the section within.
const SPAN: f64 = 1.25e-6;

/// `h` over one span, `16 DIP x^2 (1 - x)^2`: 0 to second order at both knots, `DIP` between.
const TOUCHES: [f64; 5] = [0.0, 0.0, 16.0 * DIP / 6.0, 0.0, 0.0];

/// Two spans whose rail dips under the plane and one whose rail rises over it. The section
/// is the graph `y = h(x) / 0.3` over the first two, one curve through the knot between
/// them; over the third only the rail's ends, within a span's bar of the plane, belong to it.
#[test]
fn a_rail_on_the_plane_at_its_knots_leaves_the_graph_between_them() {
    let over = TOUCHES.map(|h| -h);
    for first in [false, true] {
        let rows = feet(&[TOUCHES, TOUCHES, over], first);
        assert_eq!(rows.len(), 2, "{first}: {rows:?}");
        let (start, end) = (rows[0][0], rows[0][512]);
        assert!(start[0].abs() < 1e-9 && end[0] >= 2.0, "{start:?} {end:?}");
        assert!((rows[1][512][0] - 3.0).abs() < 1e-9, "{:?}", rows[1][512]);
        for &[x, y] in rows.iter().flatten() {
            let t = x - x.floor();
            let h = 16.0 * DIP * t * t * (1.0 - t) * (1.0 - t);
            let graph = if x < 2.0 { h / SLOPE } else { 0.0 };
            assert!((y - graph).abs() < SPAN, "{x} {y} {graph}");
            assert!(x < 2.0 || h / SLOPE < SPAN, "{x} {h}");
        }
    }
}

/// The rail follows the plane to `3e-10` up to its knot at 1, is `1e-10` over it there and
/// crosses it `5e-6` further on: one curve, its first half the rail, its second the graph.
#[test]
fn a_rail_that_leaves_the_plane_just_past_a_knot_leaves_one_curve() {
    // h = s (t - e) (1.2 - t) over the second span, 6.1e-6 at most
    let (s, e) = (1.7e-5, 5e-6);
    let b = [-1.2 * e, 0.6 - 0.7 * e, 0.2 * (1.0 - e)].map(|x| s * x);
    // raised from degree 2 to 4
    let past = [
        b[0],
        0.5 * (b[0] + b[1]),
        (b[0] + 4.0 * b[1] + b[2]) / 6.0,
        0.5 * (b[1] + b[2]),
        b[2],
    ];
    let along = [0.0, 3e-10, -3e-10, 3e-10, b[0]];
    for first in [false, true] {
        let rows = feet(&[along, past], first);
        assert_eq!(rows.len(), 1, "{first}: {rows:?}");
        let (start, end) = (rows[0][0], rows[0][512]);
        assert!(
            start[0].abs() < 1e-9 && (end[0] - 2.0).abs() < 1e-9,
            "{start:?} {end:?}"
        );
        for &[x, y] in &rows[0] {
            let t = x - 1.0;
            let graph = (s * (t - e) * (1.2 - t) / SLOPE).max(0.0);
            assert!(
                (y - if x < 1.0 { 0.0 } else { graph }).abs() < SPAN,
                "{x} {y} {graph}"
            );
        }
    }
}

/// The rail of the last test, turning at the knot: the second span runs off in `y` too. The
/// stretch from the knot to the crossing is `5e-6` long and ends `2.5e-6` off the first span's
/// line, so a chord past the knot misses the rail's corner by that much. The curve holds its
/// stated bounds there, and the corner within them.
#[test]
fn a_run_past_a_knot_where_the_rail_turns_holds_its_stated_bounds() {
    let (s, e, turn) = (1.7e-5, 5e-6, 0.5);
    // h = s (t - e) (1.2 - t) over the second span
    let past = quartic([-1.2 * e, 1.2 + e, -1.0, 0.0, 0.0].map(|c| s * c));
    let along = [0.0, 3e-10, -3e-10, 3e-10, past[0]];
    let (net, uv) = turned(&[along, past], turn);
    for first in [false, true] {
        let found = branches(&net, &uv, first);
        assert_eq!(found.len(), 1, "{first}: {found:?}");
        let b = &found[0];
        let side = usize::from(first);
        let claim = b.certificate.curve.to_surfaces().mm();
        let OnSurface::Within(on) = b.certificate.on_surface[side] else {
            panic!("{first}: a net has no closed form");
        };
        let d = b.curve.domain();
        let curve = Curve::Nurbs(b.curve.clone());
        let x = |t: f64| curve.point(t).x;
        // the parameter at `x`, which the curve runs along or against
        let at = |to: f64| {
            let (mut lo, mut hi) = (d.min(), d.max());
            if x(lo) > x(hi) {
                std::mem::swap(&mut lo, &mut hi);
            }
            for _ in 0..200 {
                let m = 0.5 * (lo + hi);
                if x(m) < to { lo = m } else { hi = m }
            }
            0.5 * (lo + hi)
        };
        for k in -40..=80_i32 {
            let to = 1.0 + 2.5e-7 * f64::from(k);
            let t = at(to);
            let p = curve.point(t);
            let off = (net.point(b.pcurves[side].point(t)) - p).length();
            assert!(off <= on.mm(), "{first} {to}: {off:e} over {:e}", on.mm());
            let t = (to - 1.0).max(0.0);
            let graph = (s * (t - e) * (1.2 - t) / SLOPE).max(0.0);
            let miss = (p.y - turn * t - graph).abs();
            assert!(
                miss <= claim + SPAN,
                "{first} {to}: {miss:e} over {claim:e}"
            );
        }
    }
}

/// Far from the parameters' origin a short chain has its ends within the rounding that tells two
/// places apart, and is longer than the tolerance: it is no point. One whose ends are the same
/// bits is, unless its error or its sag says it may be longer.
#[test]
fn a_short_chain_far_out_is_no_point() {
    let u = f64::from(1_u32 << 30);
    let same = Point2::new(u, 0.0);
    let is = |to: Point2, err: f64, sag: f64| {
        let c = Chain {
            verts: vec![(same, err), (to, err)],
            ends: Some([Open::Rim; 2]),
            sag,
            net: 0.0,
            d2: 0.0,
        };
        field::is_point(&c, 1e-5)
    };
    assert!(!is(Point2::new(u, 1e-3), 0.0, 0.0));
    assert!(!is(Point2::new(u, 11e-6), 0.0, 0.0));
    assert!(!is(Point2::new(u + 11e-6, 0.0), 0.0, 0.0));
    assert!(is(same, 0.0, 0.0));
    assert!(is(same, 1e-7, 1e-7));
    assert!(!is(same, 1e-6, 0.0));
    assert!(!is(same, 0.0, 2e-6));
}

/// A bevel whose rail follows the plane to its knot, and a contact there by the span before it.
/// Where the plane's window holds the rail, the run answers the contact and there is no touch.
/// Where the window starts inside the bevel by less than the coincidence, it clips the run
/// away, and the contact, within the coincidence of the window, stands: it is not lost with
/// the run.
#[test]
fn a_contact_of_a_run_the_window_clips_away_stands() {
    let s = 16.0 * DIP;
    let mut before = cubic([0.0, 0.0, -1.2 * s, 0.0]);
    before.reverse();
    let (net, uv) = straight(&[before, dips(s, 1e-4)]);
    for first in [false, true] {
        let whole = trace(&net, &uv, first).unwrap();
        assert!(whole.touches.is_empty(), "{first}: {whole:?}");
        assert!(!whole.branches.is_empty(), "{first}");
        // The window's edge below the rail keeps the curve, and the curve answers the contact.
        for y in [-1.0, -5e-6] {
            let window = Extent2d::from_bounds(-30.0, y, 30.0, 30.0).unwrap();
            let kept = trace_in(&net, &uv, &window, first).unwrap();
            assert!(kept.touches.is_empty(), "{first} {y:e}: {kept:?}");
            assert_eq!(kept.branches.len(), whole.branches.len(), "{first} {y:e}");
        }
        // Past the rail, by less than the coincidence, it clips the curve away. The contact at
        // the knot is still within the coincidence of the window, and nothing else answers it.
        for y in [5e-7, 2e-6, 5e-6, 9e-6] {
            let window = Extent2d::from_bounds(-30.0, y, 30.0, 30.0).unwrap();
            let cut = trace_in(&net, &uv, &window, first).unwrap();
            assert!(cut.branches.is_empty(), "{first} {y:e}: {cut:?}");
            let [touch] = &cut.touches[..] else {
                panic!("{first} {y:e}: {cut:?}");
            };
            let off = (touch.point - Point3::new(1.0, 0.0, 0.0)).length();
            assert!(off <= TOL, "{first} {y:e}: {off:e}");
        }
    }
}

/// The rail lies over the plane by up to `6e-6`, dips under it for `e` before its knot at 1,
/// by a rounding's worth, and is on it at the knot, as at its far one; after the knot it
/// follows the plane, or leaves it the same way, or ends. The crossing at `e` is taken at the
/// knot or a hair before it, an arc of next to no length inside the run by the knot: one
/// curve, and no touch in its middle (the reported groove's bevel, where the Boolean refused
/// two).
#[test]
fn a_rail_that_meets_the_plane_just_before_a_knot_leaves_one_curve_and_no_touch() {
    let s = 16.0 * DIP;
    for e in [1e-5, 5e-6, 1e-7, 1e-9, 0.0] {
        let away = dips(s, e);
        let mut before = away;
        before.reverse();
        for (spans, to) in [
            (vec![before, ALONG], 2.0),
            (vec![before, away], 1.0),
            (vec![before], 1.0),
        ] {
            for first in [false, true] {
                // `branches` holds that there is no touch
                let row = by_the_knot(feet(&spans, first));
                let (start, end) = (row[0][0], row[512][0]);
                assert!(start < 1.0 && end >= to, "{e:e} {first} {start} {end}");
                for &[x, y] in &row {
                    let t = (x - 1.0).abs();
                    let off = if x > 1.0 && to > 1.0 {
                        0.0
                    } else {
                        s * fmath::powi(t * (1.0 - t), 2)
                    };
                    assert!(y.abs() < SPAN && off / SLOPE < 2.0 * SPAN, "{x} {y}");
                }
            }
        }
    }
}

/// The rail of the last test, but over the plane by up to `6e-6` after the knot, 16 of a
/// span's bars out, before it crosses the plane half a unit on: two curves, the run along the
/// rail and the crossing, and nothing between them.
#[test]
fn a_rail_that_leaves_the_plane_before_it_crosses_it_leaves_two_curves() {
    // h = s t^2 (t - 1/2): least at t = 1/3, -s / 54
    let s = 54.0 * DIP;
    let past = [0.0, 0.0, -s / 12.0, 0.0, 0.5 * s];
    let along = [0.0, 3e-10, -3e-10, 3e-10, 0.0];
    for first in [false, true] {
        let rows = feet(&[along, past], first);
        assert_eq!(rows.len(), 2, "{first}: {rows:?}");
        // the first ends while the rail is within the bar of the plane
        let t = rows[0][512][0] - 1.0;
        assert!(t >= 0.0 && s * t * t * (0.5 - t) / SLOPE <= SPAN, "{t}");
        assert!((rows[1][0][0] - 1.5).abs() < 1e-6, "{:?}", rows[1][0]);
        assert!((rows[1][512][0] - 2.0).abs() < 1e-9, "{:?}", rows[1][512]);
    }
}

/// `h = c0 + c1 t + ... + c4 t^4` over one span, in Bernstein coefficients.
fn quartic(c: [f64; 5]) -> [f64; 5] {
    [
        c[0],
        c[0] + c[1] / 4.0,
        c[0] + c[1] / 2.0 + c[2] / 6.0,
        c[0] + 0.75 * c[1] + 0.5 * c[2] + 0.25 * c[3],
        c[0] + c[1] + c[2] + c[3] + c[4],
    ]
}

/// `h = c0 + c1 t + c2 t^2 + c3 t^3` over one span, in Bernstein coefficients.
fn cubic([c0, c1, c2, c3]: [f64; 4]) -> [f64; 5] {
    quartic([c0, c1, c2, c3, 0.0])
}

/// `h = s t (e - t) (1 - t)^2` over one span, `t` from the knot at 1: under the plane for `e`
/// past the knot, over it by up to `s / 16` further on, and on it at the span's far knot.
fn dips(s: f64, e: f64) -> [f64; 5] {
    quartic([0.0, e, -1.0 - 2.0 * e, 2.0 + e, -1.0].map(|c| s * c))
}

/// The one of `rows` by the knot at 1. The others lie by a far knot of a rail of [`dips`],
/// which is on the plane there too.
fn by_the_knot(rows: Vec<Vec<[f64; 2]>>) -> Vec<[f64; 2]> {
    let (mut near, far): (Vec<_>, Vec<_>) = rows
        .into_iter()
        .partition(|r| r[0][0] < 1.5 && r[512][0] > 0.5);
    assert_eq!(near.len(), 1, "{near:?}");
    for &[x, y] in far.iter().flatten() {
        let t = (x - 1.0).abs();
        assert!(
            y.abs() < SPAN && 16.0 * DIP * fmath::powi(1.0 - t, 2) / SLOPE < 2.0 * SPAN,
            "{x} {y}"
        );
    }
    near.remove(0)
}

/// A rail along the plane, to `3e-10`, up to its knot at 1.
const ALONG: [f64; 5] = [0.0, 3e-10, -3e-10, 3e-10, 0.0];

/// The rail follows the plane to its knot, is under it by a slope of `1e-6` after it, and
/// crosses it 0.049 further on. The arc over that stretch starts at the run's end: the curve
/// goes on along it to the crossing, no stretch of the rail laid over the arc in its place.
#[test]
fn a_run_goes_on_as_the_arc_that_starts_at_its_end() {
    let (lean, bend) = (1e-6, 2.04e-5);
    let past = cubic([0.0, lean, -bend, 0.0]);
    for first in [false, true] {
        let rows = feet(&[ALONG, past], first);
        assert_eq!(rows.len(), 1, "{first}: {rows:?}");
        let (start, end) = (rows[0][0][0], rows[0][512][0]);
        assert!(
            start.abs() < 1e-9 && end >= 1.0 + lean / bend - 1e-6,
            "{start} {end}"
        );
    }
}

/// The rail follows the plane to its knot, is `1e-14` under it there, up to `4e-12` over it for
/// a thousandth after, then under it to the end. The crossing by the knot is one place, taken
/// at the knot: a point of the one curve that runs from end to end, neither its end nor a
/// touch on it.
#[test]
fn a_crossing_at_a_knot_inside_a_run_is_a_point_of_it() {
    let (s, e) = (1.7e-5, 1e-3);
    let mut along = ALONG;
    along[4] = 1e-14;
    let past = cubic([1e-14, -1.2 * s * e, s * (1.2 + e), -s]);
    for first in [false, true] {
        // `branches` holds that there is no touch
        let rows = feet(&[along, past], first);
        assert_eq!(rows.len(), 1, "{first}: {rows:?}");
        let (start, end) = (rows[0][0], rows[0][512]);
        assert!(
            start[0].abs() < 1e-9 && (end[0] - 2.0).abs() < 1e-9,
            "{start:?} {end:?}"
        );
        for &[x, y] in &rows[0] {
            let t = x - 1.0;
            let graph = (s * t * (t - e) * (1.2 - t) / SLOPE).max(0.0);
            assert!(
                (y - if x < 1.0 { 0.0 } else { graph }).abs() < SPAN,
                "{x} {y} {graph}"
            );
        }
    }
}

/// The rail comes down onto the plane at its knot, from over it, to second order, dips under
/// it by some `1e-11` at most for `e`, and rises again: within a span's bar of the plane it is
/// one curve from the knot on, and the contact the span before the knot sees there is that
/// curve's end. It was refused, and one touch before the runs were.
#[test]
fn a_contact_at_the_end_of_a_run_is_the_runs() {
    let s = 16.0 * DIP;
    let mut before = cubic([0.0, 0.0, -1.2 * s, 0.0]);
    before.reverse();
    for e in [1e-5, 1e-4, 3e-4, 1e-3] {
        for first in [false, true] {
            let row = by_the_knot(feet(&[before, dips(s, e)], first));
            let (start, end) = (row[0][0], row[512][0]);
            assert!((start - 1.0).abs() < TOL && end > 1.0 + e, "{start} {end}");
            for &[x, y] in &row {
                let t = x - 1.0;
                assert!(
                    y.abs() < SPAN && s * fmath::powi(t * (1.0 - t), 2) / SLOPE < 2.0 * SPAN,
                    "{x} {y}"
                );
            }
        }
    }
}

/// A rail on the plane at its knots and under it between them but for a point inside, where it
/// touches the plane to second order: a point the grid has (a half) and one it has not (three
/// tenths). The section is the graph on both sides of the touch, whole, however it is cut
/// there.
#[test]
fn a_rail_that_touches_the_plane_between_its_knots_loses_none_of_the_graph() {
    for at in [0.5_f64, 0.3] {
        // h = s t (1 - t) (t - at)^2, some 5e-6 at most
        let s = 16.0 * DIP / fmath::powi(at.max(1.0 - at), 2);
        let c = [0.0, at * at, -at * (2.0 + at), 1.0 + 2.0 * at, -1.0].map(|c| s * c);
        whole(quartic(c), &|t| s * t * (1.0 - t) * (t - at) * (t - at));
    }
}

/// A rail on the plane at a knot, under it after, and over it past three fifths: the edge
/// is zero at one end only and crossed once. The section is the graph from the knot to the
/// crossing. The same rail turned over: the graph from the crossing to the span's end.
#[test]
fn a_rail_on_the_plane_at_one_knot_keeps_the_graph_to_its_crossing() {
    let (s, at) = (6e-5, 0.6);
    // h = s t (at - t)
    let b = quartic([0.0, s * at, -s, 0.0, 0.0]);
    whole(b, &|t| s * t * (at - t));
    whole(b.map(|x| -x), &|t| -s * t * (at - t));
}

/// A rail under the plane by `1e-10 (2 - x)`, on it at its end alone. The section is one graph
/// a hair inside the rail, from the first span's far side through the knot to the end (a
/// shelled loft's end wall on the block joined to it, whose second span was read as a run
/// along the rail: its end and the first span's arc lay apart at the knot, and the pair was
/// refused).
#[test]
fn a_rail_that_comes_onto_the_plane_only_at_its_end_leaves_one_graph() {
    let a = 1e-10;
    let spans = [2.0, 1.0].map(|c| cubic([c * a, -a, 0.0, 0.0]));
    for first in [false, true] {
        let rows = feet(&spans, first);
        assert_eq!(rows.len(), 1, "{first}: {rows:?}");
        let (start, end) = (rows[0][0][0], rows[0][512][0]);
        assert!(
            start.abs() < 1e-9 && (end - 2.0).abs() < 1e-9,
            "{start} {end}"
        );
        for &[x, y] in &rows[0] {
            assert!((y - a * (2.0 - x) / SLOPE).abs() < 1e-11, "{x} {y}");
        }
    }
}

/// A rail on the plane at one knot alone, over it by up to eight of a span's bars after, is
/// not the pair's shared edge: the field path leaves it to the routes after it, as it did
/// before rails were split into spans. Split, it gave a run by the knot that nothing went on
/// from (a post beside a bent round, `scx-offset`'s
/// `planes_beside_a_round_about_a_post_move_with_their_corner`: the run's end was refused where
/// the pair's own floors answer).
#[test]
fn a_rail_on_the_plane_at_one_knot_alone_is_not_split_into_runs() {
    let s = 16.0 * DIP;
    let (net, uv) = straight(&[quartic([0.0, -0.1 * s, 0.08 * s, 0.0, 0.0])]);
    for first in [false, true] {
        assert!(trace(&net, &uv, first).is_err(), "{first}");
    }
}

/// Checks the section of a one-span bevel whose rail dips by the span of Bernstein
/// coefficients `row`, which is `h`: every point on the graph `y = h / 0.3`, and the graph
/// covered wherever it lies off the rail by more than a span's bar.
fn whole(row: [f64; 5], h: &dyn Fn(f64) -> f64) {
    for first in [false, true] {
        let rows = feet(&[row], first);
        for &[x, y] in rows.iter().flatten() {
            assert!(
                (y - (h(x) / SLOPE).max(0.0)).abs() < SPAN,
                "{x} {y} {}",
                h(x)
            );
        }
        for k in 0..=1000_u32 {
            let x = f64::from(k) / 1000.0;
            let covered = rows
                .iter()
                .any(|r| r[0][0] <= x + 1e-9 && r[512][0] >= x - 1e-9);
            assert!(
                covered || h(x) / SLOPE < SPAN,
                "{first} lost at {x}: {}",
                h(x)
            );
        }
    }
}

/// The rail of [`a_crossing_at_a_knot_inside_a_run_is_a_point_of_it`], whose crossing by the knot
/// is a chain of one place on the run, and a square window of the plane with a corner at the knot
/// or up to `1e-6` beyond the rail, its sides at 45 degrees to it. The window holds the knot and
/// of the run no more than `2e-6` beside it: the crossing is the pair's one touch, not lost with
/// the run. With the corner a hair inside the bevel the window holds neither.
#[test]
fn a_crossing_at_a_knot_stands_where_the_windows_corner_leaves_no_run() {
    let (s, e) = (1.7e-5, 1e-3);
    let mut along = ALONG;
    along[4] = 1e-14;
    let past = cubic([1e-14, -1.2 * s * e, s * (1.2 + e), -s]);
    let (net, uv) = straight(&[along, past]);
    let half = 0.5_f64.sqrt();
    let x = Vec3::new(half, half, 0.0);
    let window = Extent2d::from_bounds(0.0, 0.0, 30.0, 30.0).unwrap();
    for first in [false, true] {
        for y in [-1e-6, -1e-8, -1e-10, 0.0, 1e-8, 1e-6] {
            let frame = Frame::new(Point3::new(1.0, y, 0.0), Vec3::new(0.0, 0.0, 1.0), x);
            let got = trace_on(&net, &uv, &Plane::new(frame.unwrap()), &window, first).unwrap();
            assert!(got.branches.is_empty(), "{first} {y:e}: {got:?}");
            if y > 0.0 {
                assert!(got.touches.is_empty(), "{first} {y:e}: {got:?}");
                continue;
            }
            let [touch] = &got.touches[..] else {
                panic!("{first} {y:e}: {got:?}");
            };
            let off = (touch.point - Point3::new(1.0, 0.0, 0.0)).length();
            assert!(off <= TOL, "{first} {y:e}: {off:e}");
        }
    }
}
