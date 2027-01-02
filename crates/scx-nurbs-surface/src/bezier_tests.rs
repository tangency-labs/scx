// Written for solidcorex. Apache-2.0.
//! A net cut to a part of its domain in floating point, against the net's own points there (row
//! PF7608, its review). And a patch blossomed in one list against one with a list for every line.

use scx_base::hash::Rng;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs::bezier_net::{Hb, blossoms};

use crate::bezier::{
    Patch, hodograph, patch_deriv_on, patch_on, patches, patches_within, restriction_error,
};
use crate::hull::Hull;
use crate::{Net, NurbsSurface, ParamAxis};

/// 2^k.
fn two(k: i32) -> f64 {
    scx_num::fmath::powi(2.0, k)
}

/// The bilinear net on `u` in -1..1, `v` in 0..1, whose `x` runs from 2^40 down to 0; one far
/// point is raised, so that it is not planar.
fn far_net() -> NurbsSurface<3> {
    let kv = |a: f64, b: f64| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let far = two(40);
    let points = vec![
        [far, 0.0, 0.0],
        [far, 1.0, far],
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    NurbsSurface::new(
        kv(-1.0, 1.0),
        kv(0.0, 1.0),
        Net::new(2, 2, points).unwrap(),
        None,
    )
    .unwrap()
}

fn most_x(hulls: &[Hull]) -> f64 {
    let xs = hulls
        .iter()
        .flat_map(|h| h.points().iter().map(|p| p[0].hi));
    xs.fold(f64::NEG_INFINITY, f64::max)
}

/// The part from `u = 1 - 2^-35 - 2^-53` begins at `x = 16 + 2^-14`: its fraction of the net,
/// `2^-36 + 2^-54`, is lost where `u + 1` is rounded first, and the restriction begins at 16. The
/// patches cut from the net's own points reach the true end, and the restriction's error is
/// proved no less than what it lost, and little more.
#[test]
fn a_sliver_of_a_net_is_cut_at_its_own_end() {
    let n = far_net();
    let uv = Extent2d::from_bounds(1.0 - two(-35) - two(-53), 0.0, 1.0, 1.0).unwrap();
    let end = 16.0 + two(-14);
    let hulls =
        |ps: Vec<Patch>| -> Vec<Hull> { ps.iter().map(|p| Hull::of(p, 0.0).unwrap()).collect() };
    let part = n.restrict(&uv).unwrap();
    assert!(
        most_x(&hulls(patches(&part))) < 16.0 + two(-15),
        "nothing lost"
    );
    let reach = most_x(&hulls(patches_within(&n, &uv).unwrap()));
    assert!(reach >= end && reach < end + 1e-9, "{reach}");
    let off = restriction_error(&n, &uv, &part).unwrap();
    // It lost 2^-14 of `x`, and as much of `z` at the raised point.
    assert!(off >= two(-14) && off < 2.0 * two(-14), "{off}");
}

/// An ordinary part, over whole spans and parts of them, plain and rational: the error is
/// rounding, and holds the distance at every place tried. A part of another extent has none.
#[test]
fn a_restriction_lies_within_its_proved_error() {
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let (x, y) = (f64::from(i), f64::from(j));
            points.push([10.0 * x, 7.0 * y + x, (x - 1.5) * (y - 1.0)]);
        }
    }
    let weights = (0..16).map(|k| 1.0 + 0.25 * f64::from(k % 3)).collect();
    for w in [None, Some(Net::new(4, 4, weights).unwrap())] {
        let net = Net::new(4, 4, points.clone()).unwrap();
        let n = NurbsSurface::new(kv.clone(), kv.clone(), net, w).unwrap();
        for [a, b, c, d] in [[0.1, 0.9, 0.0, 0.4], [0.4, 0.7, 0.3, 1.0]] {
            let uv = Extent2d::from_bounds(a, c, b, d).unwrap();
            let part = n.restrict(&uv).unwrap();
            let off = restriction_error(&n, &uv, &part).unwrap();
            assert!(off < 1e-12, "{off}");
            let other = Extent2d::from_bounds(a, c, b, 0.5 * (c + d)).unwrap();
            assert!(restriction_error(&n, &other, &part).is_none());
        }
        let past = Extent2d::from_bounds(0.5, 0.0, 1.5, 1.0).unwrap();
        assert!(patches_within(&n, &past).is_none());
    }
}

/// What [`patch_on`] blossoms, with a list of its own for every column and every row.
fn patch_by_lists(
    n: &NurbsSurface<3>,
    (su, sv): (usize, usize),
    lo: Point2,
    hi: Point2,
) -> Option<Patch> {
    let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let (tu, tv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
    let inside = |t: &[f64], s: usize, a: f64, b: f64| matches!((t.get(s), t.get(s + 1)), (Some(&t0), Some(&t1)) if t0 <= a && a < b && b <= t1);
    if !(inside(tu, su, lo.x, hi.x) && inside(tv, sv, lo.y, hi.y)) {
        return None;
    }
    let (tu, tv) = (tu.get(su.checked_sub(p)?..)?, tv.get(sv.checked_sub(q)?..)?);
    let mut d = Vec::new();
    let columns: Vec<Vec<Hb>> = (sv - q..=sv)
        .map(|j| {
            let col: Vec<Hb> = (su - p..=su).map(|i| point_of(n, i, j)).collect();
            blossoms(tu, p, &col, p, (lo.x, hi.x), &mut d)
        })
        .collect();
    let net: Vec<Hb> = (0..=p)
        .flat_map(|k| {
            let row: Vec<Hb> = columns
                .iter()
                .map(|c| c.get(k).copied().unwrap_or(NO_POINT))
                .collect();
            blossoms(tv, q, &row, q, (lo.y, hi.y), &mut d)
        })
        .collect();
    let euclid = net
        .iter()
        .map(|(h, _)| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]));
    Extent3d::hull(euclid)?;
    Some(Patch {
        lo,
        hi,
        degrees: (p, q),
        net,
    })
}

/// What [`patch_deriv_on`] blossoms, with a list of its own for every line.
fn partial_by_lists(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    (su, sv): (usize, usize),
    lo: Point2,
    hi: Point2,
) -> Option<Patch> {
    let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let base = patch_by_lists(n, (su, sv), lo, hi)?;
    let (tu, tv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
    let (tu, tv) = (tu.get(su.checked_sub(p)?..)?, tv.get(sv.checked_sub(q)?..)?);
    let along_u = axis == ParamAxis::U;
    let (deg, other, t, t_other, on, across_on) = if along_u {
        (p, q, tu, tv, (lo.x, hi.x), (lo.y, hi.y))
    } else {
        (q, p, tv, tu, (lo.y, hi.y), (lo.x, hi.x))
    };
    let point = |k: usize, l: usize| {
        if along_u {
            point_of(n, su - p + k, sv - q + l)
        } else {
            point_of(n, su - p + l, sv - q + k)
        }
    };
    let mut d = Vec::new();
    let lines: Vec<Vec<Hb>> = (0..=other)
        .map(|l| {
            let hodo: Vec<Hb> = (1..=deg)
                .map(|k| hodograph(&point(k - 1, l), &point(k, l), deg, t[k], t[k + deg]))
                .collect();
            blossoms(t, deg - 1, &hodo, deg, on, &mut d)
        })
        .collect();
    let across: Vec<Vec<Hb>> = (0..deg)
        .map(|k| {
            let row: Vec<Hb> = lines
                .iter()
                .map(|line| line.get(k).copied().unwrap_or(NO_POINT))
                .collect();
            blossoms(t_other, other, &row, other, across_on, &mut d)
        })
        .collect();
    let net: Vec<Hb> = if along_u {
        across.into_iter().flatten().collect()
    } else {
        (0..=other)
            .flat_map(|i| {
                let of = |col: &Vec<Hb>| col.get(i).copied().unwrap_or(NO_POINT);
                across.iter().map(of).collect::<Vec<_>>()
            })
            .collect()
    };
    let degrees = if along_u { (p - 1, q) } else { (p, q - 1) };
    Some(Patch {
        degrees,
        net,
        ..base
    })
}

const NO_POINT: Hb = ([f64::NAN; 4], [f64::NAN; 4]);

/// The homogeneous point `(i, j)` of `n`, exact; not a number past the net.
fn point_of(n: &NurbsSurface<3>, i: usize, j: usize) -> Hb {
    let (x, w) = match (n.weighted_points(), n.weights()) {
        (Some(wp), Some(w)) => (wp.get(i, j), w.get(i, j).copied()),
        _ => (n.points().get(i, j), Some(1.0)),
    };
    let h = x.zip(w).map(|(x, w)| [x[0], x[1], x[2], w]);
    (h.unwrap_or([f64::NAN; 4]), [0.0; 4])
}

/// Every bit of a patch; one pattern for whatever is not a number.
fn patch_bits(p: &Patch) -> Vec<u64> {
    let bits = |x: &f64| if x.is_nan() { u64::MAX } else { x.to_bits() };
    let mut out = vec![p.degrees.0 as u64, p.degrees.1 as u64];
    out.extend([p.lo.x, p.lo.y, p.hi.x, p.hi.y].iter().map(bits));
    for (h, e) in &p.net {
        out.extend(h.iter().chain(e).map(bits));
    }
    out
}

/// A net of degrees `(p, q)`, a knot inside each way (twice along `u` from degree 2 on), its ends
/// clamped or not, its points within `size` and some of their coordinates a zero of either sign.
fn mixed_net(
    (p, q): (usize, usize),
    size: f64,
    weights: Option<f64>,
    clamped: bool,
    rng: &mut Rng,
) -> NurbsSurface<3> {
    let knots = |n: usize, inner: &[f64]| {
        let out = |k: usize| if clamped { 0.0 } else { 0.125 * k as f64 };
        let mut t: Vec<f64> = (0..=n).rev().map(|k| -out(k)).collect();
        t.extend(inner);
        t.extend((0..=n).map(|k| 1.0 + out(k)));
        KnotVector::new(n, t).unwrap()
    };
    let u = knots(p, if p > 1 { &[0.4, 0.4] } else { &[0.4] });
    let v = knots(q, &[0.3]);
    let (rows, cols) = (u.point_count(), v.point_count());
    let points = (0..rows * cols)
        .map(|_| {
            core::array::from_fn(|_| match rng.next_u64() % 8 {
                0 => 0.0,
                1 => -0.0,
                _ => size * rng.next_signed_unit(),
            })
        })
        .collect();
    // the least weight is `least`, the others about 1
    let weights = weights.map(|least| {
        let mut w: Vec<f64> = (0..rows * cols).map(|_| 0.5 + rng.next_f64()).collect();
        w[0] = least;
        Net::new(rows, cols, w).unwrap()
    });
    NurbsSurface::new(u, v, Net::new(rows, cols, points).unwrap(), weights).unwrap()
}

/// The patch over a box and its partials' are the same bits as with a list for every line, and
/// refused for the same boxes: whole spans, parts, slivers, boxes of no width, turned round, past
/// their span, not a number, and spans the net does not have.
#[test]
fn a_patch_in_one_list_is_the_same_bits() {
    let mut rng = Rng::new(0x5eed_0403);
    let degrees = [
        (1, 1),
        (1, 4),
        (2, 2),
        (3, 3),
        (4, 2),
        (9, 10),
        (31, 2),
        (2, 31),
    ];
    for weights in [None, Some(0.7), Some(1e-300)] {
        for (size, clamped) in [(5.0, true), (5.0, false), (1e-300, true), (1e300, false)] {
            let mut seen = [0_usize; 2];
            for (p, q) in degrees {
                let n = mixed_net((p, q), size, weights, clamped, &mut rng);
                let last = n.points().nrows();
                let nan = f64::NAN;
                let boxes = [
                    // whole spans, a part, slivers at a knot and off one
                    ((p, q), [0.0, 0.4, 0.0, 0.3]),
                    ((last - 1, q + 1), [0.4, 1.0, 0.3, 1.0]),
                    ((p, q + 1), [0.1, 0.3, 0.5, 0.75]),
                    ((p, q), [0.0, 1e-300, 0.1, 0.1_f64.next_up()]),
                    // of no width, turned round, past the span, not a number
                    ((p, q), [0.2, 0.2, 0.0, 0.3]),
                    ((p, q), [0.0, 0.4, 0.2, 0.1]),
                    ((p, q), [0.0, 0.5, 0.0, 0.3]),
                    ((p, q), [0.0, 0.4, nan, 0.3]),
                    // a span of no length, one under the degree, one past the net
                    ((p + 1, q), [0.4, 0.4, 0.0, 0.3]),
                    ((p - 1, q), [-0.1, 0.0, 0.0, 0.3]),
                    ((last, q), [1.0, 1.1, 0.0, 0.3]),
                    ((last + 1, q), [1.125, 1.2, 0.0, 0.3]),
                    ((last + 99, q), [0.0, 0.4, 0.0, 0.3]),
                ];
                for ((su, sv), [a, b, c, d]) in boxes {
                    let (lo, hi) = (Point2::new(a, c), Point2::new(b, d));
                    let what = format!("{p} {q}, {size:e}, {weights:?}, {su} {sv}, {lo:?} {hi:?}");
                    let now = patch_on(&n, su, sv, lo, hi);
                    let want = patch_by_lists(&n, (su, sv), lo, hi);
                    assert_eq!(
                        now.as_ref().map(patch_bits),
                        want.as_ref().map(patch_bits),
                        "{what}"
                    );
                    seen[usize::from(now.is_none())] += 1;
                    for axis in [ParamAxis::U, ParamAxis::V] {
                        let now = patch_deriv_on(&n, axis, (su, sv), lo, hi);
                        let want = partial_by_lists(&n, axis, (su, sv), lo, hi);
                        assert_eq!(
                            now.as_ref().map(patch_bits),
                            want.as_ref().map(patch_bits),
                            "{what}, along {axis:?}"
                        );
                    }
                }
            }
            assert!(seen[0] > 0 && seen[1] > 0, "{seen:?}");
        }
    }
}
