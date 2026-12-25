// Written for solidcorex. Apache-2.0.
//! A 3D cubic and its cylindrical pcurve fitted on the same stations.
//! Bounding each separately loses their common motion. Keep one parameter
//! through the cylinder's rational chart and subtract before taking ranges.
use super::{chart::SelfGap, compose::span_piece};
use crate::{Cylinder, Surface};
use scx_curve::{Curve, Curve2};
use scx_num::{
    budget::Stop,
    interval::{Ivl, norm3_upper},
    taylor_model::TmN,
    vector2d::Point2,
};

type Model = TmN<6>;

// Cubic Bernstein basis at (1+t)/2, in powers of t on [-1,1].
// These are interval coefficients. There is no truncation until
// the chart is evaluated, where Model encloses the remainder.
fn model([a, b, c, d]: [Ivl; 4]) -> Model {
    let three = Ivl::from(3.);
    let eighth = Ivl::from(0.125);
    Model::from_poly(
        &[
            (a + d + (b + c) * three) * eighth,
            (d - a + c - b) * three * eighth,
            (a - b + d - c) * three * eighth,
            (d - a + (b - c) * three) * eighth,
        ],
        Ivl::from(0.),
    )
}

// At an arc boundary enclose both continuations, each over the
// entire interval. The selected chart at any t is one of them.
fn bound(s: &Cylinder, pts: &[[Ivl; 5]], target: f64, depth: u32) -> Option<f64> {
    let &[a, b, c, d] = pts else { return None };
    let coord = |k: usize| Some(model([*a.get(k)?, *b.get(k)?, *c.get(k)?, *d.get(k)?]));
    let [u, v, x, y, z] = [coord(0)?, coord(1)?, coord(2)?, coord(3)?, coord(4)?];
    let range = u.range();
    let arcs = s.arcs();
    // Restrict the shortcut to nearby parameter turns, where the arc
    // index and both adjacent break indices are exactly representable.
    if !range.is_finite() || range.mag() > arcs.length() * 1024. {
        return None;
    }
    let mut near = arcs.breaks(range.lo, range.hi)?;
    if near.len() > 1 {
        return None;
    }
    near.insert(0, range.lo);
    near.push(range.hi);
    let mut upper = 0_f64;
    let mut previous = None;
    for at in near {
        let piece = arcs.piece(at, scx_nurbs::Approach::Above);
        if previous == Some(piece) {
            continue;
        }
        previous = Some(piece);
        let p = s.eval(u, v, Point2::new(at, 0.));
        let diff = [p.x - x, p.y - y, p.z - z].map(|a| a.range());
        if !diff.iter().all(|d| d.is_finite()) {
            return None;
        }
        let g = norm3_upper(diff.map(Ivl::mag));
        if !g.is_finite() {
            return None;
        }
        upper = upper.max(g);
    }
    if upper <= target {
        return Some(upper);
    }
    if depth == 0 {
        return None;
    }
    // De Casteljau on all five coordinates, so both halves
    // retain the same parameter in the chart and in space.
    let avg = |mut x: [Ivl; 5], y: [Ivl; 5]| {
        for (a, b) in x.iter_mut().zip(y) {
            *a = (*a + b) * Ivl::from(0.5);
        }
        x
    };
    let (l, m, r) = (avg(a, b), avg(b, c), avg(c, d));
    let (i, j) = (avg(l, m), avg(m, r));
    let h = avg(i, j);
    Some(bound(s, &[a, l, i, h], target, depth - 1)?.max(bound(
        s,
        &[h, j, r, d],
        target,
        depth - 1,
    )?))
}

pub(super) fn gap(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    (lo, hi): (f64, f64),
    target: f64,
    stop: &Stop,
) -> Option<SelfGap> {
    let (Surface::Cylinder(s), Curve2::Nurbs(q), Curve::Nurbs(c)) = (surface, pcurve, curve) else {
        return None;
    };
    if c.degree() != 3
        || q.degree() != 3
        || c.weights().is_some()
        || q.weights().is_some()
        || c.knots() != q.knots()
        || lo < c.domain().min()
        || hi > c.domain().max()
        || lo >= hi
    {
        return None;
    }
    let mut upper = 0_f64;
    let mut spans = 0;
    let knots = c.knots();
    for (k, w) in knots.windows(2).enumerate().take(c.points().len()).skip(3) {
        let &[a, b] = w else {
            return None;
        };
        if a >= b || b <= lo || a >= hi {
            continue;
        }
        if stop.is_set() {
            return None;
        }
        let pts = span_piece(
            knots,
            3,
            k,
            |i| {
                let &[u, v] = q.points().get(i)?;
                let &[x, y, z] = c.points().get(i)?;
                Some([u, v, x, y, z])
            },
            (Ivl::from(a.max(lo)), Ivl::from(b.min(hi))),
        )?;
        upper = upper.max(bound(s, &pts, target, 5)?);
        spans += 1;
    }
    (spans > 0).then_some(SelfGap { upper, spans })
}
