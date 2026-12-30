// Written for solidcorex. Apache-2.0.
//! The proof that one sheet of a surface passes through another.
//!
//! A patch `x = x0 + (h0 a, h1 b)`, `|a|, |b| <= 1`, of the one sheet, `h0` and `h1` no more than
//! the way from `x0` to the nearer end of the box its partials are enclosed over, a line `L(t)` of the other
//! along a parameter, `X0` near `S(x0)`, `B` two rows and `n` a vector, each a plain number taken
//! as it stands. Every other quantity is enclosed, rounded outward.
//!
//! 1. `F(a, b) = B (S(x) - X0)` has partials `B [Su h0, Sv h1]`. Let `k` bound the row sums of
//!    `I` less these over the patch, and `d` those of `F(0, 0)`. For `|y| <= 1 - k - d` the map
//!    `a -> a - F(a) + y` takes the square into itself and brings points nearer by `k < 1`, so it
//!    has one fixed point, where `F = y`, and that point moves continuously with `y`.
//! 2. `B (L(t) - X0)` stays within that square for all `t`. So over each `t` there is one point
//!    `x(t)` of the patch with `B S(x(t)) = B L(t)`.
//! 3. `n . (L(t) - S(x(t)))` is continuous. At one end of the line it is below minus two zones, at
//!    the other above two. It is 0 between them, and there `L = S`, since `n` and the rows of `B`
//!    are independent. At either end `x(t)` is `(a, b) = B (L(t) - X0)` to within `k + d`, by 1, so
//!    `S(x(t))` is enclosed over that part of the patch alone.
//!
//! The patch and the line are apart in the domain, round a closed side too: two places of the surface are one point, and the one sheet comes out of the other on
//! both sides by more than the zone.

use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::settled;
use super::sheet::{Box3, Sheet, about, dot, dual};
use super::{Cell, Crossing, Halt, Range, Work};

/// The steps toward a place where two sheets meet.
const STEPS: usize = 24;
/// How often the patch is halved.
const HALVED: usize = 12;

/// The two places of a proved crossing near the cells `a` and `b`.
pub(super) fn proved(
    s: &Sheet<'_>,
    a: Cell,
    b: Cell,
    work: &mut Work<'_>,
) -> Result<Crossing, Halt> {
    let [p, q] = match settled(meet(s, [a, b], [a, b].map(middle), work))? {
        Some(met) => met,
        None => meet(s, [a, b], nearest(s, a, b, work)?, work)?,
    };
    let reach = [(a, p), (b, q)]
        .into_iter()
        .filter_map(|([u, v], at)| {
            let [su, sv] = Jet::at(s, at)?.along;
            Some((su.length() * (u[1] - u[0])).max(sv.length() * (v[1] - v[0])))
        })
        .fold(0.0_f64, f64::max);
    // Each sheet as the patch, the other's line along either parameter, the steepest first.
    let mut ways = Vec::new();
    for (p, q) in [(p, q), (q, p)] {
        let (Some(at), Some(other)) = (Jet::at(s, p), Jet::at(s, q)) else {
            continue;
        };
        let n = at.along[0].cross(at.along[1]).normalized();
        let n = Vec3::from(n.ok_or(Halt::Unproved)?);
        for (k, d) in other.along.into_iter().enumerate() {
            let sine = d.normalized().map_or(0.0, |d| Vec3::from(d).dot(n).abs());
            ways.push((sine, p, q, k));
        }
    }
    ways.sort_by(|a, b| b.0.total_cmp(&a.0));
    for (_, patch, line, k) in ways.into_iter().filter(|w| w.0 > 1.0e-3) {
        if let Some(by) = settled(through(s, patch, line, k, reach, work))? {
            return Ok(Crossing { at: [p, q], by });
        }
    }
    Err(Halt::Unproved)
}

/// A point and its two partials, plain numbers.
struct Jet {
    point: Vec3,
    along: [Vec3; 2],
}

impl Jet {
    fn at(s: &Sheet<'_>, uv: [f64; 2]) -> Option<Self> {
        let jet = s.net.jet::<1>(uv, [Approach::Above; 2]).ok()?;
        Some(Self {
            point: Vec3::from(jet.point()),
            along: [jet.get(1, 0)?.into(), jet.get(0, 1)?.into()],
        })
    }
}

fn middle(c: Cell) -> [f64; 2] {
    c.map(|[lo, hi]| f64::midpoint(lo, hi))
}

/// The corners of `a` and `b` that are nearest in space. Where two sheets run into each other at
/// their borders by far less than a cell, they meet beside these, and from the middles the steps
/// end at the borders.
fn nearest(s: &Sheet<'_>, a: Cell, b: Cell, work: &mut Work<'_>) -> Result<[[f64; 2]; 2], Halt> {
    work.step(8 * s.units)?;
    let corners = |[[u0, u1], [v0, v1]]: Cell| {
        [[u0, v0], [u1, v0], [u1, v1], [u0, v1]].map(|at| Some((at, Jet::at(s, at)?.point)))
    };
    let others = corners(b);
    corners(a)
        .into_iter()
        .flatten()
        .flat_map(|(p, x)| {
            let to = move |(q, y): ([f64; 2], Vec3)| ((x - y).length(), [p, q]);
            others.into_iter().flatten().map(to)
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, at)| at)
        .ok_or(Halt::Unproved)
}

/// Two places of the cells `a` and `b` or near them with one image, about, sought from `p` and `q`.
fn meet(
    s: &Sheet<'_>,
    [a, b]: [Cell; 2],
    [mut p, mut q]: [[f64; 2]; 2],
    work: &mut Work<'_>,
) -> Result<[[f64; 2]; 2], Halt> {
    // Each parameter measured by its cell's width.
    let wide = |c: Cell| c.map(|[lo, hi]| hi - lo);
    let (wp, wq) = (wide(a), wide(b));
    let within = |x: f64, axis: usize| match s.domain.get(axis) {
        Some(&[lo, hi]) => x.clamp(lo, hi),
        None => x,
    };
    for _ in 0..STEPS {
        work.step(2 * s.units)?;
        let (Some(at), Some(other)) = (Jet::at(s, p), Jet::at(s, q)) else {
            break;
        };
        let off = at.point - other.point;
        if off.length() <= 1.0e-3 * s.zone {
            return Ok([p, q]);
        }
        let columns = [
            at.along[0] * wp[0],
            at.along[1] * wp[1],
            other.along[0] * -wq[0],
            other.along[1] * -wq[1],
        ];
        // The shortest step: `x = J' y`, `(J J') y = -off`.
        let row = |e: Vec3| columns.iter().fold(Vec3::ZERO, |s, &c| s + c * c.dot(e));
        let (x, y, z) = (row(Vec3::X), row(Vec3::Y), row(Vec3::Z));
        let det = x.dot(y.cross(z));
        if !(det.is_finite() && det != 0.0) {
            break;
        }
        let r = off * (-1.0 / det);
        let w = y.cross(z) * r.x + z.cross(x) * r.y + x.cross(y) * r.z;
        let step = columns.map(|c| c.dot(w));
        // No farther than a few cells at once.
        let most = step.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let part = if most > 2.0 { 2.0 / most } else { 1.0 };
        p = [
            within(p[0] + part * step[0] * wp[0], 0),
            within(p[1] + part * step[1] * wp[1], 1),
        ];
        q = [
            within(q[0] + part * step[2] * wq[0], 0),
            within(q[1] + part * step[3] * wq[1], 1),
        ];
    }
    Err(Halt::Unproved)
}

/// The line through `q` along the parameter `k` proved to pass through a patch about `p`.
fn through(
    s: &Sheet<'_>,
    p: [f64; 2],
    q: [f64; 2],
    k: usize,
    reach: f64,
    work: &mut Work<'_>,
) -> Result<f64, Halt> {
    let no = || Halt::Unproved;
    let at = Jet::at(s, p).ok_or_else(no)?;
    let other = Jet::at(s, q).ok_or_else(no)?;
    let n = at.along[0].cross(at.along[1]).normalized();
    let n = Vec3::from(n.ok_or_else(no)?);
    let along = *other.along.get(k).ok_or_else(no)?;
    // No wider than there is room for: beside a border there may be far less of it than of a cell.
    let room = |at: [f64; 2], d: Vec3, axis: usize| match (s.domain.get(axis), at.get(axis)) {
        (Some(&[lo, hi]), Some(&t)) => 0.99 * (t - lo).min(hi - t) * d.length(),
        _ => 0.0,
    };
    let mut size = (0.5 * reach)
        .min(room(p, at.along[0], 0))
        .min(room(p, at.along[1], 1))
        .min(room(q, along, k));
    if size.is_nan() || size <= 0.0 {
        return Err(no());
    }
    for _ in 0..HALVED {
        let h = at.along.map(|d| size / d.length());
        let rows = dual(at.along[0] * h[0], at.along[1] * h[1]).ok_or_else(no)?;
        // The line covers half the patch, or as much of its height as the patch is wide.
        let across = rows.map(|r| r.dot(along).abs());
        let t = (0.5 / across[0].max(across[1])).min(size / along.length());
        let ask = Ask {
            p,
            q,
            k,
            h,
            t,
            n,
            rows,
            about: at.point,
        };
        if let Some(by) = settled(passes(s, &ask, work))? {
            return Ok(by);
        }
        size *= 0.5;
    }
    Err(Halt::Unproved)
}

/// What [`passes`] is asked.
struct Ask {
    p: [f64; 2],
    q: [f64; 2],
    /// The parameter the line runs along.
    k: usize,
    /// The patch's half widths, and the line's half length.
    h: [f64; 2],
    t: f64,
    n: Vec3,
    rows: [Vec3; 2],
    /// `X0`.
    about: Vec3,
}

/// The range `t - h ..= t + h`, where it lies in the domain.
fn range(s: &Sheet<'_>, axis: usize, t: f64, h: f64) -> Option<Range> {
    let &[lo, hi] = s.domain.get(axis)?;
    let made = [t - h, t + h];
    (lo <= made[0] && made[0] < t && t < made[1] && made[1] <= hi).then_some(made)
}

/// The three steps of the module's proof.
fn passes(s: &Sheet<'_>, ask: &Ask, work: &mut Work<'_>) -> Result<f64, Halt> {
    let no = || Halt::Unproved;
    let &Ask {
        p,
        q,
        k,
        h,
        t,
        n,
        rows,
        about: x0,
    } = ask;
    let patch = [
        range(s, 0, p[0], h[0]).ok_or_else(no)?,
        range(s, 1, p[1], h[1]).ok_or_else(no)?,
    ];
    let run = range(s, k, *q.get(k).ok_or_else(no)?, t).ok_or_else(no)?;
    let line = if k == 0 {
        [run, [q[1], q[1]]]
    } else {
        [[q[0], q[0]], run]
    };
    let apart = (0..2).any(|axis| match (patch.get(axis), line.get(axis)) {
        (Some(&a), Some(&b)) => s.between(axis, a, b) > 0.0,
        _ => false,
    });
    // `n` and the rows are independent
    let [a, b] = rows;
    let det = dot(a, cross(n, b));
    if !apart || det.mig() <= 0.0 {
        return Err(no());
    }
    let net = s.net;
    let from = |uv: [f64; 2]| -> Box3 {
        let [x, y, z] = net.point_over(uv.map(Ivl::from), [Approach::Above; 2]);
        let [a, b, c] = x0.to_array().map(Ivl::from);
        [x - a, y - b, z - c]
    };
    // From a place to the farther end of a range as it is stored, rounded up.
    let reach = |[lo, hi]: Range, t: f64| {
        let t = Ivl::from(t);
        ((Ivl::from(hi) - t).hi).max((t - Ivl::from(lo)).hi)
    };
    // `h0` and `h1`: to the nearer end, rounded down. `x0` need not be the middle of the patch: its
    // ends are rounded, and may be a double or two away. The square must not leave the patch.
    let within = |[lo, hi]: Range, t: f64| {
        let t = Ivl::from(t);
        ((Ivl::from(hi) - t).lo).min((t - Ivl::from(lo)).lo)
    };
    let (hu, hv) = (within(patch[0], p[0]), within(patch[1], p[1]));
    if !(hu > 0.0 && hv > 0.0) {
        return Err(no());
    }
    // 1
    let parts = s.partials(patch, work)?;
    let middle = from(p);
    let (mut most, mut off) = (0.0_f64, 0.0_f64);
    for (i, r) in rows.into_iter().enumerate() {
        let one = |k: usize| Ivl::from(if i == k { 1.0 } else { 0.0 });
        most = parts
            .iter()
            .map(|part| {
                let a = one(0) - dot(r, part[0]).times_point(hu);
                let b = one(1) - dot(r, part[1]).times_point(hv);
                (Ivl::from(a.mag()) + Ivl::from(b.mag())).hi
            })
            .fold(most, f64::max);
        off = off.max(dot(r, middle).mag());
    }
    let left = (Ivl::from(1.0) - Ivl::from(most) - Ivl::from(off)).lo;
    if left.is_nan() || left <= 0.0 {
        return Err(no());
    }
    // 2
    let pieces = s.partials(line, work)?;
    let (from_q, half) = (from(q), reach(run, *q.get(k).ok_or_else(no)?));
    for r in rows {
        let slope = pieces
            .iter()
            .filter_map(|part| Some(dot(r, *part.get(k)?)))
            .reduce(Ivl::hull)
            .ok_or_else(no)?;
        let far = (dot(r, from_q) + slope * about(half)).mag();
        if far.is_nan() || far > left {
            return Err(no());
        }
    }
    // 3
    let near = (Ivl::from(most) + Ivl::from(off)).hi;
    // How far the line stands off the patch at `t`, along `n`.
    let mut over = |t: f64| -> Result<Ivl, Halt> {
        let at = from(if k == 0 { [t, q[1]] } else { [q[0], t] });
        let mut held = patch;
        for (((range, r), &p), h) in held.iter_mut().zip(rows).zip(&p).zip([hu, hv]) {
            let x = Ivl::from(p) + (dot(r, at) + about(near)).times_point(h);
            *range = [x.lo.max(range[0]), x.hi.min(range[1])];
            if range[0] >= range[1] {
                return Err(no());
            }
        }
        let middle = held.map(|[lo, hi]| f64::midpoint(lo, hi));
        let parts = s.partials(held, work)?;
        let mut height = dot(n, from(middle));
        for (axis, (&range, &m)) in held.iter().zip(&middle).enumerate() {
            let slope = parts
                .iter()
                .filter_map(|part| Some(dot(n, *part.get(axis)?)))
                .reduce(Ivl::hull)
                .ok_or_else(no)?;
            height = height + slope * about(reach(range, m));
        }
        Ok(dot(n, at) - height)
    };
    let (first, last) = (over(run[0])?, over(run[1])?);
    // `n` is a unit vector but for rounding
    let unit = 1.0 + 1.0e-12;
    let by = (-first.hi).min(last.lo).max(first.lo.min(-last.hi)) / unit;
    if by > 2.0 * s.zone { Ok(by) } else { Err(no()) }
}

/// `a x b`, enclosed.
fn cross(a: Vec3, b: Vec3) -> Box3 {
    let term =
        |p: f64, q: f64, r: f64, s: f64| Ivl::from(p).times_point(q) - Ivl::from(r).times_point(s);
    [
        term(a.y, b.z, a.z, b.y),
        term(a.z, b.x, a.x, b.z),
        term(a.x, b.y, a.y, b.x),
    ]
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_num::budget::{Budget, Stop};
    use scx_nurbs::KnotVector;

    use super::super::{PIECES, Work, settled};
    use super::{Sheet, proved};
    use crate::{Net, NurbsSurface};

    /// A strip bent along straight lines whose place `p` is a double or two from the ends of its
    /// first span, not midway: a patch about it that is as wide as its farther half leaves the span,
    /// whose partials are all that was enclosed. The sheet is simple: past the span it turns away
    /// before the other part of it, 1e-9 off, is reached.
    #[test]
    fn a_patch_with_unequal_halves_is_not_left() {
        for size in [1.0, 1_048_576.0, 1_099_511_627_776.0] {
            let e = size * f64::EPSILON;
            let (lo, hi) = (size - 1.5 * e, size + e);
            let u = vec![
                lo,
                lo,
                hi,
                size + 1.0,
                size + 1.75,
                size + 3.0,
                size + 5.0,
                size + 5.0,
            ];
            let points = [
                (-1.5, 0.0),
                (1.0, 0.0),
                (1.2, -0.01),
                (1.2, 5.0e-10),
                (0.0, 1.0e-9),
                (0.0, 2.0 + 1.0e-9),
            ]
            .into_iter()
            .flat_map(|(x, z)| [[x, -2.0, z], [x, 2.0, z]])
            .collect();
            let net = NurbsSurface::new(
                KnotVector::new(1, u).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(6, 2, points).unwrap(),
                None,
            )
            .unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut work = Work {
                budget: &mut budget,
                stop: &stop,
                steps: 0,
                pieces: PIECES,
                stopped_at: u64::MAX,
            };
            let sheet = Sheet::new(&net, 1.0e-5, &mut work).unwrap().unwrap();
            let across = [0.1275, 0.8725];
            let (a, b) = ([[lo, hi], across], [[size + 2.9, size + 3.1], across]);
            let found = settled(proved(&sheet, a, b, &mut work)).unwrap();
            assert_eq!(found, None, "size {size}");
        }
    }
}
