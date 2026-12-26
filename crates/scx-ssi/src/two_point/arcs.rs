// Written for solidcorex. Apache-2.0.
//! Which branch through a node a point of the sides' crossing lies on (row PF6070).
//!
//! No reading of a trace's directions tells it: a branch may bend away and come back between any
//! two stations, and point along the other one at each. What does is a bound on how the sides part
//! over the whole piece between the point and the node.
//!
//! At a node the sides share a tangent plane. Over it their height difference `w` begins with a
//! quadratic form that is zero along the two branches, unit `d1` and `d2`. In the coordinates `p`,
//! `q` of `p c1 + q c2`, `c1 = (d1 + d2) / 2` and `c2 = (d1 - d2) / 2`, the branches are `p = q` and
//! `p = -q`, one half of one in each quadrant, and the form is `m (p^2 - q^2) / 2`. Let `m > 0` (else
//! turn `w` over), and let `w`'s second partials over the triangle from the node to `(r, 0)` and
//! `(0, r)`, in one quadrant, keep `w_pp - |w_pq| >= m'` and `-w_qq - |w_pq| >= m'`, `m' > 0`. Then
//! along `p + q = r` `w` falls strictly from the `p` axis to the `q` axis, above 0 on the one and below
//! it on the other, once `m' r^2 / 2` is more than what the sides miss each other by at the node and
//! what the slope of `w` there adds: they cross on it once. So they do on each line nearer, down to
//! where that miss hides them: the crossing in the quadrant is one arc, and it is the half branch
//! of that quadrant.
//!
//! The second partials say how the first go on only where those are continuous: across a knot line of
//! a net as many times over as its degree, or where a closed net's end meets its start, they may
//! jump, and the crossing may pass through another node there. So no such line may cross the piece
//! ([`clear_of_creases`]).

use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::partials;
use crate::general::lift;

/// What is told of the branch a point is on ([`branch_of`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Told {
    /// It is on the half branch that runs into the node this way, unit.
    In(Vec3),
    /// Not from there: the sides are not bounded well enough over so large a piece.
    Nearer,
    /// Not at all: a side has no enclosure, or the sides' miss at the node hides the branches.
    Not,
}

/// One side's height over the common tangent plane, along [`branch_of`]'s two coordinates.
struct Height {
    /// Its slopes at the node.
    slope: [f64; 2],
    /// Its second partials over the piece: `pp`, `pq`, `qq`.
    bend: [Ivl; 3],
}

/// The inverse of the matrix of rows `[a, b]`, `[c, d]`; `None` where it may have none.
fn inverse([[a, b], [c, d]]: [[Ivl; 2]; 2]) -> Option<[[Ivl; 2]; 2]> {
    let det = a * d - b * c;
    let zero = Ivl::from(0.0);
    (det.is_finite() && det.mig() > 0.0)
        .then(|| [[d / det, (zero - b) / det], [(zero - c) / det, a / det]])
}

/// Which half branch into the node the point `at` of the sides' crossing is on. At the node, at the
/// sides' parameters `uv` and midway at `p`, their branches are `dirs`; `miss` is how far they are
/// apart there and at `at` together. The sides are read over their extents `e`: past an extent's
/// edge there is no crossing to be on. Nearer than `least` the question is not asked again.
#[allow(clippy::too_many_arguments)]
pub(super) fn branch_of(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    uv: [Point2; 2],
    p: Point3,
    dirs: [Vec3; 2],
    at: Point3,
    miss: f64,
    least: f64,
) -> Told {
    let [d1, d2] = dirs;
    let (c1, c2) = ((d1 + d2) * 0.5, (d1 - d2) * 0.5);
    let (g1, g2) = (c1 / c1.dot(c1), c2 / c2.dot(c2));
    let Some(n) = c1.cross(c2).normalized().map(Vec3::from) else {
        return Told::Not;
    };
    let (x, y) = ((at - p).dot(g1), (at - p).dot(g2));
    let r = x.abs() + y.abs();
    // on an axis, between the branches, it is on neither
    if !(x != 0.0 && y != 0.0 && r.is_finite()) {
        return Told::Nearer;
    }
    let corner = [r.copysign(x), r.copysign(y)];
    let share = least / at.distance(p);
    let mut heights = [const { None }; 2];
    for (slot, ((s, e), uv)) in heights.iter_mut().zip(s.into_iter().zip(e).zip(uv)) {
        match height(s, e, uv, [n, g1, g2], corner, share) {
            Ok(h) => *slot = Some(h),
            Err(told) => return told,
        }
    }
    let [Some(a), Some(b)] = heights else {
        return Told::Not;
    };
    let [pp, pq, qq] = [0, 1, 2].map(|k| {
        let zero = Ivl::from(0.0);
        let of = |h: &Height| h.bend.get(k).copied().unwrap_or(zero);
        of(&a) - of(&b)
    });
    let zero = Ivl::from(0.0);
    let (up, down) = if pp.mid() > 0.0 {
        (pp, zero - qq)
    } else {
        (zero - pp, qq)
    };
    let slope: f64 = a
        .slope
        .iter()
        .zip(b.slope)
        .map(|(a, b)| (a - b).abs())
        .sum();
    let hides = miss + slope * r;
    let clear = |least: f64| 0.5 * least * r * r > hides;
    if clear(up.lo.min(down.lo) - pq.mag()) {
        // both unit: `c1 + c2` is `d1` and `c1 - c2` is `d2`
        let out = c1 * 1.0_f64.copysign(x) + c2 * 1.0_f64.copysign(y);
        return Told::In(-out);
    }
    // the form at the node is among the enclosed: where the most they hold is hidden, it is
    // from any nearer point too
    if clear(up.hi.min(down.hi)) {
        Told::Nearer
    } else {
        Told::Not
    }
}

/// The parameters within `d` of `at`, rounded outward: past `at` itself on both sides, also where it
/// is so large that `d` is lost beside it. A line through `at` is always strictly inside.
fn reached(at: f64, d: Ivl) -> Ivl {
    Ivl::outward_ulp(at + d.lo, at + d.hi)
}

/// Whether no line of `s` across which its first partials may jump, by the knots' multiplicities,
/// lies within `d` of the parameters `uv`, whatever extent the surface is read over: the node may
/// itself be on one at the extent's edge. Else [`Told::Nearer`], and [`Told::Not`] where one is still
/// within `share` of `d`, as one through `uv` is, or the lines cannot be told.
fn clear_of_creases(s: &Surface, uv: Point2, d: [Ivl; 2], share: f64) -> Result<(), Told> {
    let mut told = Ok(());
    let mut meet = |line: f64, at: f64, d: Ivl| {
        let off = line - at;
        let reach = if off < 0.0 { d.lo } else { d.hi };
        if off == 0.0 || off / reach < share {
            told = Err(Told::Not);
        } else if told.is_ok() {
            told = Err(Told::Nearer);
        }
    };
    let axes = [(ParamAxis::U, uv.x), (ParamAxis::V, uv.y)];
    match s {
        Surface::Nurbs(n) => {
            for ((axis, at), d) in axes.into_iter().zip(d) {
                let Ivl { lo, hi } = reached(at, d);
                let kv = n.knot_vector(axis);
                // past an open net's own end its last span goes on, as smooth as within; a closed
                // one's end is where another copy starts
                let (a, b) = if n.period(axis).is_some() {
                    (f64::NEG_INFINITY, f64::INFINITY)
                } else {
                    kv.ends()
                };
                for k in n.knot_lines(axis, lo, hi).ok_or(Told::Not)? {
                    if a < k.own && k.own < b && k.times >= kv.degree() {
                        meet(k.at, at, d);
                    }
                }
            }
        }
        Surface::Procedural(p) => {
            let [u, v] = [reached(uv.x, d[0]), reached(uv.y, d[1])];
            let piece = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi).ok_or(Told::Not)?;
            let lines = p.smoothness(piece).below(1);
            for ((axis, at), d) in axes.into_iter().zip(d) {
                for &(line, _) in lines.lines(axis) {
                    meet(line, at, d);
                }
            }
            if told.is_ok() && !lines.is_empty() {
                return Err(Told::Not);
            }
        }
        // an analytic side is one smooth surface, however its arcs are written
        _ => {}
    }
    told
}

/// The height of `s` over the plane through its point at `uv` across `n`, over the triangle from
/// there to `corner[0]` along the first coordinate and `corner[1]` along the second, whose dual
/// vectors are `g1` and `g2` ([`branch_of`]; `share` is [`clear_of_creases`]'s).
fn height(
    s: &Surface,
    e: &Extent2d,
    uv: Point2,
    [n, g1, g2]: [Vec3; 3],
    corner: [f64; 2],
    share: f64,
) -> Result<Height, Told> {
    let at = |v: f64| Ivl::from(v);
    let (_, su, sv) = partials(s, uv).ok_or(Told::Not)?;
    let here = inverse([
        [at(g1.dot(su)), at(g1.dot(sv))],
        [at(g2.dot(su)), at(g2.dot(sv))],
    ])
    .ok_or(Told::Not)?;
    // the parameters at the two corners, to first order, with half as much again to each side
    let zero = Ivl::from(0.0);
    let reach = |[a, b]: [Ivl; 2]| {
        let [c1, c2] = corner.map(at);
        zero.hull(a * c1).hull(b * c2)
    };
    let [du, dv] = here.map(|row| {
        let to = reach(row);
        let more = 0.25 * (to.hi - to.lo);
        Ivl::new(to.lo - more, to.hi + more)
    });
    clear_of_creases(s, uv, [du, dv], share)?;
    let [u, v] = [reached(uv.x, du), reached(uv.y, dv)];
    let piece = Extent2d::from_bounds(
        u.lo.max(e.x_min()),
        v.lo.max(e.y_min()),
        u.hi.min(e.x_max()),
        v.hi.min(e.y_max()),
    )
    .ok_or(Told::Not)?;
    let j = s.swept_jet_over(piece).ok_or(Told::Not)?;
    let [n1, h1, h2] = [n, g1, g2].map(lift);
    let over = inverse([[h1.dot(j.su), h1.dot(j.sv)], [h2.dot(j.su), h2.dot(j.sv)]])
        .ok_or(Told::Nearer)?;
    // no point of the triangle is past the piece, but for the extent's edges
    let within = |row: [Ivl; 2], d: Ivl| {
        let to = reach(row);
        d.lo <= to.lo && to.hi <= d.hi
    };
    let [ou, ov] = over;
    if !(within(ou, du) && within(ov, dv)) {
        return Err(Told::Nearer);
    }
    let slopes = |v: [[Ivl; 2]; 2], nu: Ivl, nv: Ivl| {
        let [[up, uq], [vp, vq]] = v;
        [nu * up + nv * vp, nu * uq + nv * vq]
    };
    let slope = slopes(here, at(n.dot(su)), at(n.dot(sv))).map(Ivl::mid);
    // the second partials of a height over the plane, by the chain rule through the parameters
    let [hp, hq] = slopes(over, n1.dot(j.su), n1.dot(j.sv));
    let m = n1 - h1 * hp - h2 * hq;
    let (uu, uv, vv) = (m.dot(j.suu), m.dot(j.suv), m.dot(j.svv));
    let [[up, uq], [vp, vq]] = over;
    let form = |[u1, v1]: [Ivl; 2], [u2, v2]: [Ivl; 2]| {
        uu * u1 * u2 + uv * (u1 * v2 + v1 * u2) + vv * v1 * v2
    };
    let (along_p, along_q) = ([up, vp], [uq, vq]);
    Ok(Height {
        slope,
        bend: [
            form(along_p, along_p),
            form(along_p, along_q),
            form(along_q, along_q),
        ],
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// The first partials may jump across a knot as many times over as the degree and across a closed
    /// net's cut, not across a single knot, nor past an open net's end: a square ring of degree 2,
    /// its corner at `u = 2` a double knot, open and closed.
    #[test]
    fn creases_are_repeated_knots_and_a_closed_nets_cut() {
        let ku = vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
        let ring = [
            [2.0, 0.0],
            [2.0, 3.0],
            [0.0, 3.0],
            [-2.0, 3.0],
            [-2.0, 0.0],
            [2.0, 0.0],
        ];
        let points = ring
            .iter()
            .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
            .collect();
        let open = NurbsSurface::new(
            KnotVector::new(2, ku).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(6, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let closed = open.clone().with_period(ParamAxis::U).unwrap();
        let [open, closed] = [open, closed].map(|n| Surface::Nurbs(Arc::new(n)));
        let (not, nearer) = (Err(Told::Not), Err(Told::Nearer));
        for (at, on_open, on_closed) in [
            (1.0, Ok(()), Ok(())),
            (2.0, not, not),
            (1.75, nearer, nearer),
            (2.25, nearer, nearer),
            (0.0, Ok(()), not),
            (3.0, Ok(()), not),
            (2.75, Ok(()), nearer),
            (0.25, Ok(()), nearer),
            (3.25, Ok(()), nearer),
        ] {
            let d = [Ivl::new(-0.5, 0.5); 2];
            for (s, want) in [(&open, on_open), (&closed, on_closed)] {
                let got = clear_of_creases(s, Point2::new(at, 0.0), d, 1e-6);
                assert_eq!(got, want, "u {at}");
            }
        }
        // a line through the node is met however little of the parameter is asked for
        let d = [Ivl::new(-1e-30, 1e-30); 2];
        for (at, on_open, on_closed) in [(1.0, Ok(()), Ok(())), (2.0, not, not), (3.0, Ok(()), not)]
        {
            for (s, want) in [(&open, on_open), (&closed, on_closed)] {
                let got = clear_of_creases(s, Point2::new(at, 0.0), d, 1e-6);
                assert_eq!(got, want, "u {at}");
            }
        }
    }
}
