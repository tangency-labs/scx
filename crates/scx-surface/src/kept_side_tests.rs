// Written for solidcorex. Apache-2.0.
//! The way of a pcurve, on curves whose derivatives are known, and the sides told from it at knots
//! of small nets. On faces the sides are tested by what reads them (`scx-make`'s sheet blends and
//! held lofts, `scx-repair`'s fills).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

use std::sync::Arc;

use scx_curve::{Chart, ChartKind, Circle2, Curve, Curve2, Line2, OnChart, ParamShift};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::rational::Rational;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::{KeptSide, NoSide, by_derivatives, terms_of};
use crate::surface::Surface;

/// The way of `c` at `t` to rising parameters, read on its side `inside`.
fn way_of(c: &NurbsCurve<2>, t: f64, inside: Approach) -> Option<[f64; 2]> {
    let way = terms_of(c, t, inside, false)?.way;
    Some(if inside == Approach::Below {
        way.map(|d| -d)
    } else {
        way
    })
}

/// `x` moved by `n` steps of the doubles.
fn ulps(mut x: f64, n: i64) -> f64 {
    for _ in 0..n.abs() {
        x = if n > 0 { x.next_up() } else { x.next_down() };
    }
    x
}

/// The way of a curve at rest at its start is that of its first span however short that is, with
/// the parameters in either order and on any scale.
#[test]
fn a_curve_at_rest_runs_the_way_of_its_first_span() {
    let poles = [
        [1.0, 0.0],
        [1.0, 0.0],
        [0.9, 0.1],
        [0.8, 0.2],
        [1.2, 0.3],
        [1.6, 0.4],
        [1.6, 0.9],
    ];
    for h in [0.25, 1.0 / 4096.0] {
        for swap in [false, true] {
            for wide in [1.0, 1e10, 1e-10] {
                let turned = |[x, y]: [f64; 2]| if swap { [y, x] } else { [x, y] };
                let points = poles.map(|[x, y]| turned([x * wide, y]));
                let knots = vec![0.0, 0.0, 0.0, h, h, 2.0 * h, 2.0 * h, 1.0, 1.0, 1.0];
                let k = KnotVector::new(2, knots).unwrap();
                let c = NurbsCurve::<2>::new(k, points.to_vec(), None).unwrap();
                let [x, y] = turned(way_of(&c, 0.0, Approach::Above).unwrap());
                assert!(x < 0.0 && y > 0.0, "{h} {swap} {wide}: {x}, {y}");
            }
        }
    }
}

/// The way of a curve at rest at its start is that of its first term whatever its weights are, and
/// read from the other end it is the same turned round. The start lies at `at`; a middle weight
/// that is a power of two leaves the stored numerators in proportion there. Three times 0.3 and
/// 0.7 round down, so with that weight the curve as stored is not at rest and first runs back.
#[test]
fn a_rational_curve_at_rest_runs_the_way_of_its_first_term() {
    let clamped = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    for (at, middle, on) in [
        ([0.0, 0.0], 1.0, 1.0),
        ([0.0, 0.0], 3.0, 1.0),
        ([0.0, 0.0], 1_073_741_824.0, 1.0),
        ([0.3, 0.7], 1.0, 1.0),
        ([0.3, 0.7], 0.5, 1.0),
        ([0.3, 0.7], 1024.0, 1.0),
        ([0.3, 0.7], 1_073_741_824.0, 1.0),
        ([0.3, 0.7], 3.0, -1.0),
    ] {
        let mut poles = vec![at, at, [at[0] + 0.5, at[1] + 0.5]];
        for (t, inside, sign) in [(0.0, Approach::Above, on), (1.0, Approach::Below, -on)] {
            let w = Some(vec![1.0, middle, 1.0]);
            let c = NurbsCurve::<2>::new(clamped(), poles.clone(), w).unwrap();
            let [x, y] = way_of(&c, t, inside).unwrap();
            assert!(
                sign * x > 0.0 && sign * y > 0.0,
                "{at:?} {middle} {t}: {x}, {y}"
            );
            poles.reverse();
        }
    }
}

/// A curve that stands still has no way, whatever its weights are.
#[test]
fn a_curve_that_stands_still_has_no_way() {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    for w in [1.0, 2.0, 1_073_741_824.0] {
        let points = vec![[0.3, 0.7]; 3];
        let c = NurbsCurve::<2>::new(k.clone(), points, Some(vec![1.0, w, 1.0])).unwrap();
        assert_eq!(way_of(&c, 0.0, Approach::Above), None, "{w}");
    }
}

/// Between the ends too a derivative that all but cancels is read as it is: at 1/2 this cubic's
/// `u` falls by a rounding of 9, and its second derivative there is 6.
#[test]
fn a_derivative_that_all_but_cancels_is_read_exactly() {
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    for (least, sign) in [(9.0_f64.next_down(), -1.0), (9.0_f64.next_up(), 1.0)] {
        let poles = vec![[12.0, 0.0], [9.0, 1.0], [least, 2.0], [12.0, 3.0]];
        let c = NurbsCurve::<2>::new(k.clone(), poles, None).unwrap();
        for inside in [Approach::Above, Approach::Below] {
            let [x, y] = way_of(&c, 0.5, inside).unwrap();
            assert!(sign * x > 0.0 && x.abs() < 1e-14 && y > 0.0, "{x}, {y}");
        }
    }
    let poles = vec![[12.0, 0.0], [9.0, 1.0], [9.0, 2.0], [12.0, 3.0]];
    let c = NurbsCurve::<2>::new(k, poles, None).unwrap();
    let [x, y] = way_of(&c, 0.5, Approach::Above).unwrap();
    assert!(x == 0.0 && y > 0.0, "{x}, {y}");
}

/// t2's curve (1348B), read past its knots, where its end span goes on: over `[-1, 0]` it stays
/// below `u = 10` and rises in `v`, though within its knots it runs up in both. The derivative at
/// -1 is `(-0.8, 0.48)`; and the same reversed.
#[test]
fn a_curve_past_its_knots_is_read_where_it_is() {
    let poles = [[10.0, 3.0], [10.5, 3.5], [11.6, 3.8]];
    let weights = [1.0, 1.0, 1.25];
    for back in [false, true] {
        let (mut p, mut w) = (poles.to_vec(), weights.to_vec());
        let (ends, t, inside, end, sign) = if back {
            p.reverse();
            w.reverse();
            ([-1.0, 0.0], 1.0, Approach::Below, -1.0, -1.0)
        } else {
            ([0.0, 1.0], -1.0, Approach::Above, 1.0, 1.0)
        };
        let k = KnotVector::new(2, ends.map(|k| vec![k; 3]).concat()).unwrap();
        let c = NurbsCurve::<2>::new(k, p, Some(w)).unwrap();
        let [x, y] = way_of(&c, t, inside).unwrap();
        assert!(sign * x < 0.0 && sign * y > 0.0, "{back}: {x}, {y}");
        assert!((x / y + 0.8 / 0.48).abs() < 1e-12, "{back}: {x}, {y}");
        let within = KeptSide::new([x, y], Some(end));
        let sides = within.sides([1.0; 2]);
        assert_eq!(
            sides,
            [Some(Approach::Below), Some(Approach::Above)],
            "{back}"
        );
    }
}

/// Where a curve on `[0, 1]` with no inner knots is at `t`, exactly, as its numerators and weight.
fn exactly(c: &NurbsCurve<2>, t: &Rational) -> [Rational; 3] {
    let exact = |x: f64| Rational::from_f64(x).unwrap();
    let from = c.weighted_points().unwrap_or_else(|| c.points());
    let mut p: Vec<[Rational; 3]> = (0..from.len())
        .map(|i| [from[i][0], from[i][1], c.weights().map_or(1.0, |w| w[i])].map(exact))
        .collect();
    while p.len() > 1 {
        p = (1..p.len())
            .map(|i| {
                [0, 1, 2].map(|k| {
                    let (a, b) = (&p[i - 1][k], &p[i][k]);
                    let on = b.checked_sub(a).unwrap().checked_mul(t).unwrap();
                    a.checked_add(&on).unwrap()
                })
            })
            .collect();
    }
    p.remove(0)
}

/// How each parameter of random curves whose first controls are 0 to 4 roundings apart first changes
/// is what an exact evaluation `2^-1280` beside the place finds, at both ends, between them and past
/// them, with weights and without: none only where it is constant. The way is the lowest of those
/// terms, with the same signs.
#[test]
fn a_way_agrees_with_an_exact_step_along_the_curve() {
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = |n: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed % n
    };
    let small = |k: u64| i64::try_from(k).unwrap();
    // 2^-1280: beside 0 a rounding is 2^-1074
    let mut tiny = Rational::from_f64(scx_num::rational::scale_by_pow2(1.0, -160)).unwrap();
    for _ in 0..3 {
        tiny = tiny.checked_mul(&tiny).unwrap();
    }
    let mut still = 0;
    for case in 0..600 {
        let degree = 2 + usize::try_from(next(3)).unwrap();
        let start = [[10.0, 2.0], [0.3, 0.7], [0.0, 1.0 / 3.0]][usize::try_from(next(3)).unwrap()];
        let mut poles: Vec<[f64; 2]> = (0..=degree)
            .map(|i| {
                start.map(|x| match i {
                    0 => x,
                    _ if i < degree => ulps(x, small(next(9)) - 4),
                    _ => x + small(next(5)) as f64 - 2.0,
                })
            })
            .collect();
        let mut weights: Option<Vec<f64>> = (next(2) == 0).then(|| {
            (0..=degree)
                .map(|_| [1.0, 2.0, 3.0, 0.7, 1024.0][usize::try_from(next(5)).unwrap()])
                .collect()
        });
        let (t, inside) = match next(6) {
            0 => (0.0, Approach::Above),
            1 => {
                poles.reverse();
                if let Some(w) = weights.as_mut() {
                    w.reverse();
                }
                (1.0, Approach::Below)
            }
            2 => (0.1, Approach::Above),
            // past the knots
            3 => (-0.1, Approach::Above),
            4 => (1.1, Approach::Below),
            _ => (0.5, Approach::Below),
        };
        let ends = [0.0, 1.0].map(|k| vec![k; degree + 1]).concat();
        let c =
            NurbsCurve::<2>::new(KnotVector::new(degree, ends).unwrap(), poles, weights).unwrap();
        let at = Rational::from_f64(t).unwrap();
        let on = if inside == Approach::Above {
            at.checked_add(&tiny)
        } else {
            at.checked_sub(&tiny)
        };
        let ([x0, y0, w0], [x1, y1, w1]) = (exactly(&c, &at), exactly(&c, &on.unwrap()));
        let moved = |a: &Rational, b: &Rational| {
            let b = b.checked_div(&w1).unwrap();
            b.checked_sub(&a.checked_div(&w0).unwrap()).unwrap()
        };
        let step = [moved(&x0, &x1), moved(&y0, &y1)];
        let Some(terms) = terms_of(&c, t, inside, true) else {
            assert!(
                step.iter().all(Rational::is_zero),
                "case {case}: a way untold"
            );
            still += 1;
            continue;
        };
        assert!(terms.whole, "case {case}");
        let (first, way) = (terms.first(), way_of(&c, t, inside).unwrap());
        let out = if inside == Approach::Below { -1.0 } else { 1.0 };
        for k in 0..2 {
            let told = i8::from(first[k] > 0.0) - i8::from(first[k] < 0.0);
            assert_eq!(told, step[k].signum(), "case {case}: {first:?}");
            assert!(out * way[k] * first[k] >= 0.0, "case {case}: {way:?}");
        }
    }
    assert!(still < 60, "{still} curves stand still");
}

/// The net of degree one over the knots `u` and `v` with the points `rows[i][j]`.
fn bilinear(u: &[f64], v: &[f64], rows: &[Vec<[f64; 3]>]) -> Surface {
    let k = |k: &[f64]| KnotVector::new(1, k.to_vec()).unwrap();
    let net = Net::new(rows.len(), rows[0].len(), rows.concat()).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(u), k(v), net, None).unwrap()))
}

fn straight(a: [f64; 2], b: [f64; 2]) -> Curve2 {
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Curve2::Nurbs(Arc::new(NurbsCurve::new(k, vec![a, b], None).unwrap()))
}

/// A net flat for `u` in `[0, 1]`, then a wall `far` parameters long. The face is the
/// flat triangle (1, 1), (0, 0), (1, 0), read at the corner on the knot where its slanting edge
/// starts. How the wall is parametrized says nothing of the face, with the parameters exchanged or
/// `u` stored backwards too.
#[test]
fn the_strip_past_the_face_does_not_choose_its_side() {
    for far in [1.0, 1_048_576.0, 1.125_899_906_842_624e15] {
        for swap in [false, true] {
            for back in [false, true] {
                let end = 1.0 + far;
                let mut u = vec![0.0, 0.0, 1.0, end, end];
                let mut rows = [[0.0, 0.0], [2048.0, 0.0], [2048.0, 1.0]]
                    .map(|[x, z]| vec![[x, 0.0, z], [x, 2048.0, z]])
                    .to_vec();
                if back {
                    u = u.iter().rev().map(|k| end - k).collect();
                    rows.reverse();
                }
                let v = [0.0, 0.0, 1.0, 1.0];
                let s = if swap {
                    let turned: Vec<Vec<_>> = (0..2)
                        .map(|j| rows.iter().map(|r| r[j]).collect())
                        .collect();
                    bilinear(&v, &u, &turned)
                } else {
                    bilinear(&u, &v, &rows)
                };
                let at = |u: f64, v: f64| {
                    let u = if back { end - u } else { u };
                    if swap { [v, u] } else { [u, v] }
                };
                let (from, to) = (at(1.0, 1.0), at(0.0, 0.0));
                let sense = if swap == back {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                let over = Extent1d::new(0.0, 1.0).unwrap();
                let edge = straight(from, to);
                let kept = KeptSide::at(&s, &edge, over, sense, 0.0, 2).unwrap();
                let uv = Point2::from_array(from);
                let what = format!("{far} {swap} {back}");
                let n = kept.normal(&s, uv).unwrap();
                assert_eq!(n.z.abs(), 1.0, "{what}: {n:?}");
                let tangent = Vec3::new(-1.0, -1.0, 0.0) * sense.sign();
                let sides = kept.sides_across(&s, uv, tangent).unwrap();
                let n = s.normal(uv, sides).unwrap().as_vec();
                assert_eq!(n.z.abs(), 1.0, "{what}, across: {n:?}");
            }
        }
    }
}

/// Between its ends an edge crosses the bottom of a valley, square to it. What leaves along the
/// bottom ties and is read above it; what leans to a side is read there. Straight up out of the
/// valley leads into both its walls and straight down into neither: no side is told.
#[test]
fn a_tie_at_a_crease_is_not_a_reading_that_does_not_settle() {
    let rows = [[-1.0, 1.0], [0.0, 0.0], [1.0, 1.0]]
        .map(|[x, z]| vec![[x, 0.0, z], [x, 1.0, z]])
        .to_vec();
    let s = bilinear(&[0.0, 0.0, 1.0, 2.0, 2.0], &[0.0, 0.0, 1.0, 1.0], &rows);
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let edge = straight([0.5, 0.0], [1.5, 0.0]);
    let kept = KeptSide::at(&s, &edge, over, Sense::Forward, 0.5, 2).unwrap();
    let read = |x: f64, z: f64| {
        let leave = Vec3::new(x, 1.0, z);
        kept.sides_toward(&s, Point2::new(1.0, 0.0), leave)
            .map(|s| s[0])
    };
    assert_eq!(read(0.0, 0.0), Ok(Approach::Above));
    assert_eq!(read(0.1, 0.0), Ok(Approach::Above));
    assert_eq!(read(-0.1, 0.0), Ok(Approach::Below));
    assert_eq!(read(0.0, 1.0), Err(NoSide));
    assert_eq!(read(0.0, -1.0), Err(NoSide));
}

/// A curve at rest on one of many simple knots of a cubic: two derivatives are the same on both
/// sides by the knots alone, the third is compared, and an order past those read is told only where
/// there is no knot.
#[test]
fn a_curve_at_rest_among_many_knots() {
    let n = 5000_u32;
    let mut knots = vec![0.0; 3];
    knots.extend((0..=n).map(f64::from));
    knots.extend([f64::from(n); 3]);
    let k = KnotVector::new(3, knots).unwrap();
    let points = (0..n + 3)
        .flat_map(|i| {
            let x = f64::from(i);
            [0.0, 1.0].map(|y| [x, y, f64::from(i * i % 7)])
        })
        .collect();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(n as usize + 3, 2, points).unwrap();
    let s = Surface::Nurbs(Arc::new(NurbsSurface::new(k, v, net, None).unwrap()));
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let told = |u: f64, most: usize| {
        let still = straight([u, 0.5], [u, 0.5]);
        KeptSide::at(&s, &still, over, Sense::Forward, 0.0, most).is_ok()
    };
    for most in [0, 1, 2] {
        assert!(told(2500.0, most), "{most}");
    }
    for most in [3, 4, 5, usize::MAX] {
        assert!(!told(2500.0, most), "{most}");
        assert!(told(2500.5, most), "{most}");
    }
}

/// The sides of the face of `s` whose first edge runs from `from` to `to` in the use's sense, at
/// that edge's start: those the normal is read on, and those read straight across it.
fn at_start(s: &Surface, from: [f64; 2], to: [f64; 2]) -> Result<[f64; 2], NoSide> {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let kept = KeptSide::at(s, &straight(from, to), over, Sense::Forward, 0.0, 2)?;
    let uv = Point2::from_array(from);
    let tangent = s.point(Point2::from_array(to)) - s.point(uv);
    let across = kept.sides_across(s, uv, tangent)?;
    let read = s.normal(uv, across).unwrap().as_vec();
    Ok([kept.normal(s, uv).unwrap().z, read.z])
}

/// A floor in `z = 0` that turns up into a wall at the middle knot of `u`, `x` running from `low` at
/// the first knot to `wide` there, and `y` to `wide`.
fn floor_and_wall(u: [f64; 3], low: f64, wide: f64) -> Surface {
    let rows =
        [[low, 0.0], [wide, 0.0], [wide, wide]].map(|[x, z]| vec![[x, 0.0, z], [x, wide, z]]);
    let knots = [u[0], u[0], u[1], u[2], u[2]];
    bilinear(&knots, &[0.0, 0.0, 1.0, 1.0], &rows)
}

/// t2's triangle (1368X): all of it on the floor, one corner on the knot, and the edge from there
/// leaves the knot by 5e-10 of the span, and of its own length. That is far over rounding, so it is
/// read on the floor. The same triangle on a span as wide as itself is, and that moved two million
/// along `u`, where its width is one step of the doubles.
#[test]
fn an_edge_that_hardly_leaves_the_knot_is_read_where_it_runs() {
    let (m, d) = (131_072.0, 1.0 / 2_147_483_648.0);
    let s = floor_and_wall([0.0, 1.0, 2.0], 0.0, m);
    assert_eq!(at_start(&s, [1.0, 1.0], [1.0 - d, 0.0]), Ok([1.0; 2]));
    for by in [0.0, 2_097_152.0] {
        let u = [by, by + d, by + 2.0 * d];
        assert!(u[0] < u[1] && u[1] < u[2]);
        let s = floor_and_wall(u, m - m * d, m);
        assert_eq!(at_start(&s, [u[1], 1.0], [u[0], 0.0]), Ok([1.0; 2]), "{by}");
    }
}

/// An edge that runs along the knot has its face on its left, floor or wall, wherever `u` has its
/// zero.
#[test]
fn an_edge_along_the_knot_has_its_face_on_the_left() {
    for by in [0.0, 2_097_152.0] {
        let s = floor_and_wall([by, by + 1.0, by + 2.0], 0.0, 131_072.0);
        let (low, high) = ([by + 1.0, 0.0], [by + 1.0, 1.0]);
        assert_eq!(at_start(&s, low, high), Ok([1.0; 2]), "{by}");
        assert_eq!(at_start(&s, high, low), Ok([0.0; 2]), "{by}");
    }
}

/// An edge that leaves the knot by a rounding or two may be one along it. Where that puts its face
/// on the side it runs on, that is read; where it doesn't, the floor and the wall are two answers.
#[test]
fn a_rounding_off_the_knot_tells_no_side_of_a_crease() {
    for by in [0.0, 2_097_152.0] {
        let s = floor_and_wall([by, by + 1.0, by + 2.0], 0.0, 131_072.0);
        let on = by + 1.0;
        for n in [1, 2] {
            let (less, more) = (ulps(on, -n), ulps(on, n));
            assert_eq!(at_start(&s, [on, 1.0], [less, 0.0]), Err(NoSide), "{by}");
            assert_eq!(at_start(&s, [on, 0.0], [more, 1.0]), Err(NoSide), "{by}");
            assert_eq!(at_start(&s, [on, 0.0], [less, 1.0]), Ok([1.0; 2]), "{by}");
            assert_eq!(at_start(&s, [on, 1.0], [more, 0.0]), Ok([0.0; 2]), "{by}");
        }
    }
}

/// Between its ends an edge that passes the knot by a millionth of the spans passes it wherever `u`
/// has its zero, and one along the knot doesn't: the face is on both sides, or on the left.
#[test]
fn whether_an_edge_passes_the_knot_has_no_origin() {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    for by in [0.0, 2_097_152.0] {
        let s = floor_and_wall([by, by + 1.0, by + 2.0], 0.0, 131_072.0);
        let on = by + 1.0;
        let off = 1.0 / 1_048_576.0;
        for (d, want) in [(off, None), (0.0, Some(Approach::Below))] {
            let edge = straight([on - d, 0.0], [on + d, 1.0]);
            let kept = KeptSide::at(&s, &edge, over, Sense::Forward, 0.5, 2).unwrap();
            // the lengths in space left out, which would tell the same
            assert_eq!(kept.sides([0.0, 1.0])[0], want, "{by} {d}");
        }
    }
}

/// The clamped quadratic with the controls `p`, over [0, 1].
fn bent(p: [[f64; 2]; 3]) -> Curve2 {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    Curve2::Nurbs(Arc::new(NurbsCurve::new(k, p.to_vec(), None).unwrap()))
}

/// The heights of the normals [`at_start`] reads, for the edge `p` from (1, 1) down along the knot
/// `u = 1`, as stored and stored backwards with the sense reversed.
fn down_the_knot(s: &Surface, p: [[f64; 2]; 3]) -> [Result<[f64; 2], NoSide>; 2] {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let uv = Point2::new(1.0, 1.0);
    let [a, b, c] = p;
    [
        (bent(p), Sense::Forward, 0.0),
        (bent([c, b, a]), Sense::Reversed, 1.0),
    ]
    .map(|(edge, sense, t)| {
        let kept = KeptSide::at(s, &edge, over, sense, t, 2)?;
        let across = kept.sides_across(s, uv, Vec3::new(0.0, -1.0, 0.0))?;
        let read = s.normal(uv, across).unwrap().as_vec();
        Ok([kept.normal(s, uv).unwrap().z, read.z])
    })
}

/// t2's edge (1369Y): `u = 1 - t^2 / 2`, `v = 1 - t` starts along the knot and bends away from it onto
/// the floor, and all of it but its start is there, so the floor is read. Bent the other way it is on
/// the wall, and straight down the knot the face is on its left, the wall. Stored backwards the bend
/// is the even term at the high end.
#[test]
fn an_edge_that_bends_away_from_the_knot_is_read_where_it_bends_to() {
    let s = floor_and_wall([0.0, 1.0, 2.0], 0.0, 1.0);
    for (to, want) in [(0.5, 1.0), (1.5, 0.0), (1.0, 0.0)] {
        let p = [[1.0, 1.0], [1.0, 0.5], [to, 0.0]];
        assert_eq!(down_the_knot(&s, p), [Ok([want; 2]); 2], "{to}");
    }
}

/// An edge that leaves the knot by a rounding first and then bends back over it: the side of the
/// rounding and of the bend are two answers, and where they are one it is told, whatever the left
/// says.
#[test]
fn a_rounding_before_a_bend_tells_no_side_against_it() {
    let s = floor_and_wall([0.0, 1.0, 2.0], 0.0, 1.0);
    let (less, more) = (ulps(1.0, -1), ulps(1.0, 1));
    for (first, to, want) in [
        (more, 0.5, Err(NoSide)),
        (less, 1.5, Err(NoSide)),
        (less, 0.5, Ok([1.0; 2])),
        (more, 1.5, Ok([0.0; 2])),
    ] {
        let p = [[1.0, 1.0], [first, 0.5], [to, 0.0]];
        assert_eq!(down_the_knot(&s, p), [want; 2], "{first} {to}");
    }
}

/// An arc that touches the knot where it starts is read where it bends to, also at the angle pi,
/// whose sine is not zero in the doubles: from (1, 1/2) round a centre on the floor or on the wall,
/// both ways round and stored both ways. A line down the knot has the face on its left.
#[test]
fn an_arc_that_touches_the_knot_is_read_where_it_bends_to() {
    let s = floor_and_wall([0.0, 1.0, 2.0], 0.0, 1.0);
    let uv = Point2::new(1.0, 0.5);
    let pi = core::f64::consts::PI;
    let read = |edge: &Curve2, sense: Sense, over: [f64; 2], t: f64| {
        let over = Extent1d::new(over[0], over[1]).unwrap();
        let kept = KeptSide::at(&s, edge, over, sense, t, 2).unwrap();
        let along = edge.jet::<1>(t, Approach::Above).d[0].y * sense.sign();
        let tangent = Vec3::new(0.0, along.signum(), 0.0);
        let across = kept.sides_across(&s, uv, tangent).unwrap();
        let read = s.normal(uv, across).unwrap().as_vec();
        [kept.normal(&s, uv).unwrap().z, read.z]
    };
    for (centre, t, want) in [(0.75, 0.0, 1.0), (1.25, pi, 0.0)] {
        let frame = Frame2::new(Point2::new(centre, 0.5), Vec2::new(1.0, 0.0)).unwrap();
        for turn in [Sense::Forward, Sense::Reversed] {
            let arc = Curve2::Circle(Circle2::new(frame, Length::from_mm(0.25), turn).unwrap());
            for sense in [Sense::Forward, Sense::Reversed] {
                for over in [[t, t + 1.0], [t - 1.0, t]] {
                    let what = format!("{centre} {turn:?} {sense:?} {over:?}");
                    assert_eq!(read(&arc, sense, over, t), [want; 2], "{what}");
                }
            }
        }
    }
    let line = Curve2::Line(Line2::new(uv, Vec2::new(0.0, -1.0)).unwrap());
    assert_eq!(read(&line, Sense::Forward, [0.0, 0.5], 0.0), [0.0; 2]);
    assert_eq!(read(&line, Sense::Reversed, [-0.5, 0.0], 0.0), [1.0; 2]);
}

/// t2's edge (1371G): `u = 1 - s / 2 + s^2 / 4`, `v = 1 - s` leaves the knot onto the floor and turns
/// only at its other end. Run over a very short parameter its derivatives are long, the second far
/// longer than the first, and say the same: as a NURBS curve and as one seen through a plane's
/// chart, stored both ways.
#[test]
fn a_short_parameter_does_not_make_a_bend_of_a_slope() {
    let s = floor_and_wall([0.0, 1.0, 2.0], 0.0, 1.0);
    let uv = Point2::new(1.0, 1.0);
    let down = [[1.0, 1.0], [0.75, 0.5], [0.75, 0.0]];
    let up = [down[2], down[1], down[0]];
    for h in [1.0, fmath::powi(0.5, 51)] {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, h, h, h]).unwrap();
        let over = Extent1d::new(0.0, h).unwrap();
        for (p, sense, t) in [(down, Sense::Forward, 0.0), (up, Sense::Reversed, h)] {
            let direct = NurbsCurve::<2>::new(k.clone(), p.to_vec(), None).unwrap();
            let space = p.map(|[x, y]| [x, y, 0.0]).to_vec();
            let space = Curve::Nurbs(Arc::new(
                NurbsCurve::<3>::new(k.clone(), space, None).unwrap(),
            ));
            let chart = Chart::new(Frame::WORLD, Sense::Forward, ChartKind::Plane).unwrap();
            let ends = [p[0], p[2]].map(Point2::from_array);
            let seen = OnChart::new(space, chart, over, ends).unwrap();
            for edge in [
                Curve2::Nurbs(Arc::new(direct)),
                Curve2::OnChart(Arc::new(seen)),
            ] {
                let kept = KeptSide::at(&s, &edge, over, sense, t, 2).unwrap();
                assert_eq!(
                    kept.normal(&s, uv).unwrap().z,
                    1.0,
                    "{h} {sense:?} {edge:?}"
                );
                let across = kept
                    .sides_across(&s, uv, Vec3::new(-0.5, -1.0, 0.0))
                    .unwrap();
                let read = s.normal(uv, across).unwrap();
                assert_eq!(read.z, 1.0, "{h} {sense:?} {edge:?}, across");
            }
        }
    }
}

/// t2's arc (1371G) at an angle so far out that the next doubles are an eighth apart: it leaves the
/// knot onto the wall and turns 0.4 later. That is within a few roundings of the angle, but no
/// rounding of the arc. Run in either direction, from its start and to its end.
#[test]
fn an_arc_far_round_is_read_by_its_slope() {
    let s = floor_and_wall([0.0, 1.0, 2.0], 0.0, 1.0);
    let t = fmath::powi(2.0, 49) + 5.625;
    let frame = Frame2::new(Point2::new(1.0 - fmath::cos(t), 0.5), Vec2::new(1.0, 0.0)).unwrap();
    for (turn, t) in [(Sense::Forward, t), (Sense::Reversed, -t)] {
        let arc = Curve2::Circle(Circle2::new(frame, Length::from_mm(1.0), turn).unwrap());
        let over = match turn {
            Sense::Forward => Extent1d::new(t, t + 0.25),
            Sense::Reversed => Extent1d::new(t - 0.25, t),
        };
        let uv = arc.point(t);
        assert_eq!(uv.x, 1.0);
        for sense in [Sense::Forward, Sense::Reversed] {
            let kept = KeptSide::at(&s, &arc, over.unwrap(), sense, t, 2).unwrap();
            assert_eq!(kept.normal(&s, uv).unwrap().z, 0.0, "{turn:?} {sense:?}");
        }
    }
}

/// t2's arcs. Next to the angle `2^43 + 2.9375` one turns 6.8e-6 past the knot (1372C), and next to
/// `2^35 + 1143535 / 131072` one turns 4.1e-10 past it (1373D), which on a wall so large is 5e-5 in
/// space. Each is more than a rounding of the span, so its slope is read, wherever `u` has its zero:
/// far out four roundings of `u` are more than that. Onto the wall, and mirrored onto the floor.
#[test]
fn how_far_an_arc_goes_before_it_turns_has_no_origin() {
    let far = fmath::powi(2.0, 43) + 2.9375;
    let near = fmath::powi(2.0, 35) + 1_143_535.0 / 131_072.0;
    for (t, k, wide) in [
        (far, 1.0, 1.0),
        (far, fmath::powi(2.0, 34) - 1.0, 1.0),
        (near, 1.0, 131_072.0),
        (near, 524_287.0, 131_072.0),
    ] {
        let s = floor_and_wall([k - 1.0, k, k + 1.0], 0.0, wide);
        for (way, want) in [(1.0, 0.0), (-1.0, 1.0)] {
            let centre = Point2::new(k - way * fmath::cos(t), 0.5);
            let frame = Frame2::new(centre, Vec2::new(way, 0.0)).unwrap();
            for (turn, t) in [(Sense::Forward, t), (Sense::Reversed, -t)] {
                let arc = Curve2::Circle(Circle2::new(frame, Length::from_mm(1.0), turn).unwrap());
                let over = match turn {
                    Sense::Forward => Extent1d::new(t, t + 0.25),
                    Sense::Reversed => Extent1d::new(t - 0.25, t),
                };
                let uv = arc.point(t);
                assert_eq!(uv.x, k);
                for sense in [Sense::Forward, Sense::Reversed] {
                    let kept = KeptSide::at(&s, &arc, over.unwrap(), sense, t, 2).unwrap();
                    let n = kept.normal(&s, uv).unwrap();
                    assert_eq!(n.z, want, "{k} {way} {turn:?} {sense:?}");
                }
            }
        }
    }
}

/// A curve seen through a chart with 100000 knots next to its start, and then one long span: it is
/// read on the one piece at the start, over all of the curve and over a trim of its first
/// piece (on a surface with spans as short, or that would be no more than a rounding), and never asked for a turn, which would look at every piece. With its parameter
/// moved by 1 the start is within a rounding of them all, and no side is told.
#[test]
fn a_dense_curve_through_a_chart_is_read_on_one_piece() {
    let (n, step) = (100_000_u32, fmath::powi(0.5, 70));
    let mut knots = vec![0.0; 2];
    knots.extend((0..=n).map(|i| f64::from(i) * step));
    knots.extend([1.0; 3]);
    let count = knots.len() - 3;
    // a line up from (0, 0) onto the wall by the averages of the knots, which are told apart there
    let poles = knots
        .windows(2)
        .skip(1)
        .take(count)
        .map(|k| {
            let m = f64::midpoint(k[0], k[1]);
            [0.5 * m, m, 0.0]
        })
        .collect();
    let k = KnotVector::new(2, knots).unwrap();
    let space = Curve::Nurbs(Arc::new(NurbsCurve::<3>::new(k, poles, None).unwrap()));
    let chart = Chart::new(Frame::WORLD, Sense::Forward, ChartKind::Plane).unwrap();
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let ends = [Point2::new(0.0, 0.0), Point2::new(0.5, 1.0)];
    let seen = OnChart::new(space, chart, whole, ends).unwrap();
    let moved = seen
        .reparametrized(ParamShift::try_affine(1.0, 1.0).unwrap())
        .unwrap();
    let edge = Curve2::OnChart(Arc::new(seen));
    let on = |wide: f64| floor_and_wall([-wide, 0.0, wide], 0.0, 1.0);
    for long in [1.0, step] {
        let (s, over) = (on(long), Extent1d::new(0.0, long).unwrap());
        let kept = KeptSide::at(&s, &edge, over, Sense::Forward, 0.0, 2);
        let kept = kept.unwrap_or_else(|e| panic!("{long}: {e}"));
        let n = kept.normal(&s, Point2::new(0.0, 0.0)).unwrap();
        assert_eq!(n.z, 0.0, "{over:?}");
        let terms = by_derivatives(&edge, 0.0, Approach::Above, over.length(), true);
        assert!(terms.turns.iter().all(Option::is_none), "{over:?}");
    }
    assert!(moved.spans_over(1.0, 1.0) > n as usize / 2);
    let edge = Curve2::OnChart(Arc::new(moved));
    let over = Extent1d::new(1.0, 2.0).unwrap();
    let kept = KeptSide::at(&on(1.0), &edge, over, Sense::Forward, 1.0, 2);
    assert_eq!(kept.err(), Some(NoSide));
}
