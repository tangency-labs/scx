// Written for solidcorex. Apache-2.0.
//! How a net goes on past its own ends (row `PF9819`).
//!
//! What a net is read as holds over its own domain and no further: a last span 0.002 wide may turn
//! up beyond its end while the whole net stays within 1e-7 of a plane. Where a face is asked for
//! past its ends the kernel goes on along the polynomial of its end span ([`scx_surface::extend`]).
//! That very polynomial is enclosed here, in intervals, over the parameters it is asked for:
//! [`Surface::box_over`] and [`Surface::range_along`] take a box past the domain and read the end
//! span there. No bound is grown from the net's own domain.
use super::{OffsetError, Surface};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::SurfaceError;

/// A ball: its centre and its radius.
pub(super) type Ball = (Point3, f64);

/// How often a side is moved out in [`reach`], twice as far each time.
const MOVES: usize = 40;

/// How often a side is halved in [`leaves`], and a box in [`departs`].
const HALVINGS: usize = 12;

/// The most knot spans enclosed between two polls of the stop.
const BATCH: u64 = 64;

/// What one question about a net may cost, in knot spans enclosed and poles copied: past it the
/// question has no proof. The caller's own budget and stop are errors, not answers.
pub(super) struct Allowance(u64);

impl Allowance {
    pub(super) const fn new() -> Self {
        Self(1 << 18)
    }

    /// `work` units off the allowance and off `budget`, the stop polled; `false` where the
    /// allowance does not hold them, and nothing is charged.
    pub(super) fn takes(
        &mut self,
        work: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        let Some(left) = self.0.checked_sub(work) else {
            return Ok(false);
        };
        budget.charge(work).map_err(|_| OffsetError::Exhausted)?;
        self.0 = left;
        Ok(true)
    }

    /// Pays for an enclosure of `surface` over `uv`, a unit a knot span: a box of more spans than
    /// [`BATCH`] is cut at a knot line instead, and has no answer where no parameter lies inside it to
    /// cut it at, as between two doubles next to each other on a far copy of a period.
    pub(super) fn open(
        &mut self,
        surface: &Surface,
        uv: Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Opened, OffsetError> {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        let (work, opened) = match spans(surface, uv) {
            Some((spans, _)) if spans <= BATCH => (spans, Opened::Whole(spans)),
            Some((_, Some(parts))) => (1, Opened::Cut(parts)),
            _ => return Ok(Opened::Spent),
        };
        Ok(if self.takes(work, budget, stop)? {
            opened
        } else {
            Opened::Spent
        })
    }
}

/// What [`Allowance::open`] makes of a box.
pub(super) enum Opened {
    /// Paid for, with its knot spans, no more than [`BATCH`].
    Whole(u64),
    /// To be asked for in these two parts.
    Cut([Extent2d; 2]),
    /// The allowance is spent, or what an enclosure would walk cannot be told or cannot be cut.
    Spent,
}

/// How many knot spans of `surface` an enclosure over `uv` walks, and `uv` cut at the knot line in
/// the middle of the direction with more of them. The spans are those of the parameters the net is
/// read at ([`NurbsSurface::parts_read`]): one that closes is read on its own copy whatever copy `uv`
/// is on. `None` where that cannot be told.
fn spans(surface: &Surface, uv: Extent2d) -> Option<(u64, Option<[Extent2d; 2]>)> {
    let Some(net) = surface.exact_net() else {
        return Some((1, None));
    };
    let (lo, hi) = (uv.min(), uv.max());
    let along = |axis, lo: f64, hi: f64| {
        let parts = if net.read_in_place(axis, lo, hi) {
            vec![Ivl::new(lo, hi)]
        } else {
            net.parts_read(axis, Ivl::new(lo, hi))?
        };
        let knots = net.knots(axis);
        let (mut count, mut most, mut cut) = (0_u64, 0, None);
        let mut at = lo;
        for p in parts {
            let from = knots.partition_point(|k| *k <= p.lo);
            let to = knots.partition_point(|k| *k < p.hi).max(from);
            let inner = knots.get(from..to).unwrap_or(&[]);
            count += inner.len() as u64 + 1;
            if inner.len() > most {
                most = inner.len();
                // the knot on the copy that `uv` is on
                let lifted = |k: &f64| if at == p.lo { *k } else { at + (k - p.lo) };
                cut = inner.get(inner.len() / 2).map(lifted);
            }
            at += p.hi - p.lo;
        }
        let inside = |x: &f64| lo < *x && *x < hi;
        let cut = cut
            .filter(inside)
            .or_else(|| Some(0.5 * (lo + hi)).filter(inside));
        Some((count, cut))
    };
    let (us, u) = along(ParamAxis::U, lo.x, hi.x)?;
    let (vs, v) = along(ParamAxis::V, lo.y, hi.y)?;
    let cut = if us >= vs {
        u.map(|x| [Point2::new(x, hi.y), Point2::new(x, lo.y)])
    } else {
        v.map(|y| [Point2::new(hi.x, y), Point2::new(lo.x, y)])
    };
    let parts = cut.and_then(|[a, b]| {
        Some([
            Extent2d::from_corners(lo, a)?,
            Extent2d::from_corners(b, hi)?,
        ])
    });
    Some((us.saturating_mul(vs), parts))
}

/// The poles of a net, which every copy of it walks.
pub(super) fn poles(net: &NurbsSurface<3>) -> u64 {
    let along = |axis| (net.knots(axis).len() - net.degree(axis) - 1) as u64;
    along(ParamAxis::U) * along(ParamAxis::V)
}

/// The parameters a wall on the net `surface` is continued over ([`scx_local::wall_range`], which
/// the removal of a round itself takes), where these take it past `ball`: every side of them is
/// proved outside it and outside `others`, and a point of them is in it. What the net does past
/// them is never built. `None` where they do not: how such a wall went on is not told.
///
/// A clear perimeter alone says nothing of what lies past it, so it is asked of this range and of
/// no smaller one: whatever comes back to the ball within the range is inside the perimeter.
pub(super) fn wall(
    surface: &Surface,
    ball: Ball,
    others: &[Ball],
    left: &mut Allowance,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, OffsetError> {
    let Surface::Nurbs(net) = surface else {
        return Ok(None);
    };
    // the range is read on the net gone on, a copy of it
    if !left.takes(2 * poles(net), budget, stop)? {
        return Ok(None);
    }
    let Some(to) = scx_local::wall_range(surface) else {
        return Ok(None);
    };
    for (sides, closed) in edges(to).into_iter().zip(closed(surface)) {
        for side in sides.into_iter().filter(|_| !closed) {
            let Some(side) = side else {
                return Ok(None);
            };
            if !leaves(surface, side, ball, others, left, budget, stop)? {
                return Ok(None);
            }
        }
    }
    let foot = foot(surface, to, ball.0, left, budget, stop)?;
    let near = foot
        .and_then(|foot| Extent2d::from_corners(foot, foot))
        .and_then(|at| surface.box_over(at));
    Ok(near
        .is_some_and(|b| b.max_distance_to_point(ball.0) <= ball.1)
        .then_some(to))
}

/// Which directions `surface` closes in.
fn closed(surface: &Surface) -> [bool; 2] {
    let domain = surface.domain();
    [domain.u, domain.v].map(|d| matches!(d, ParamDomain::Periodic { .. }))
}

/// Parameters of the net `surface`, gone on past its ends, over which it has passed `ball`: every
/// side of them is proved outside it and outside `others`, and a point of them is in it. A direction
/// the net closes in has no sides. `None` where none are found: the net may turn back before.
///
/// This says where the net is by the ball as it first gets there, not that it is there nowhere else:
/// it may come back past these parameters. Whoever builds on it proves that of what was built
/// ([`super::relied::Relied`]).
pub(super) fn reach(
    surface: &Surface,
    ball: Ball,
    others: &[Ball],
    left: &mut Allowance,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, OffsetError> {
    let Surface::Nurbs(net) = surface else {
        return Ok(None);
    };
    let (own, closed) = (net.domain(), closed(surface));
    let (lo, hi) = (own.min(), own.max());
    let wide = [hi.x - lo.x, hi.y - lo.y];
    let mut more = [[0.0_f64; 2]; 2];
    for _ in 0..MOVES {
        let [[a, b], [c, d]] = more;
        let to = Extent2d::from_bounds(
            lo.x - a * wide[0],
            lo.y - c * wide[1],
            hi.x + b * wide[0],
            hi.y + d * wide[1],
        );
        let Some(to) = to else {
            return Ok(None);
        };
        let mut short = [[false; 2]; 2];
        for ((sides, short), closed) in edges(to).into_iter().zip(&mut short).zip(closed) {
            if closed {
                continue;
            }
            for (side, short) in sides.into_iter().zip(short) {
                let Some(side) = side else {
                    return Ok(None);
                };
                *short = !leaves(surface, side, ball, others, left, budget, stop)?;
            }
        }
        if !short.iter().flatten().any(|s| *s) {
            // where the ball is, the sides being about it or all to one side: a proposal
            let Some(foot) = foot(surface, to, ball.0, left, budget, stop)? else {
                return Ok(None);
            };
            let near = Extent2d::from_corners(foot, foot).and_then(|at| surface.box_over(at));
            if near.is_some_and(|b| b.max_distance_to_point(ball.0) <= ball.1) {
                return Ok(Some(to));
            }
            let (lo, hi) = (to.min(), to.max());
            for (short, [at, lo, hi, wide]) in short
                .iter_mut()
                .zip([[foot.x, lo.x, hi.x, wide[0]], [foot.y, lo.y, hi.y, wide[1]]])
            {
                *short = [at - lo <= 1e-9 * wide, hi - at <= 1e-9 * wide];
            }
            for (short, closed) in short.iter_mut().zip(closed) {
                if closed {
                    *short = [false; 2];
                }
            }
        }
        if !short.iter().flatten().any(|s| *s) {
            return Ok(None);
        }
        for (more, short) in more.iter_mut().flatten().zip(short.iter().flatten()) {
            if *short {
                *more = if *more > 0.0 { 2.0 * *more } else { 0.5 };
            }
        }
    }
    Ok(None)
}

/// The sides of `to` across the first parameter, low and high, and those across the second.
fn edges(to: Extent2d) -> [[Option<Extent2d>; 2]; 2] {
    let (lo, hi) = (to.min(), to.max());
    [
        [lo.x, hi.x].map(|x| Extent2d::from_bounds(x, lo.y, x, hi.y)),
        [lo.y, hi.y].map(|y| Extent2d::from_bounds(lo.x, y, hi.x, y)),
    ]
}

/// The nearest point to `p` of `surface` over `to`.
fn foot(
    surface: &Surface,
    to: Extent2d,
    p: Point3,
    left: &mut Allowance,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, OffsetError> {
    // the copy the search is made on
    let copied = surface.exact_net().map_or(1, poles);
    if !left.takes(copied, budget, stop)? {
        return Ok(None);
    }
    let on = scx_surface::extend_paid(surface, to, budget, stop);
    match on.and_then(|on| on.surface.invert(p, None, None, budget, stop)) {
        Ok(foot) => Ok(Some(foot.foot().at)),
        Err(SurfaceError::Exhausted(_)) => Err(OffsetError::Exhausted),
        Err(SurfaceError::Stopped) => Err(OffsetError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Whether the line `side` of `surface` is proved outside `ball` and `others`.
fn leaves(
    surface: &Surface,
    side: Extent2d,
    ball: Ball,
    others: &[Ball],
    left: &mut Allowance,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let mut open = vec![(side, 0)];
    while let Some((uv, depth)) = open.pop() {
        match left.open(surface, uv, budget, stop)? {
            Opened::Whole(_) => {}
            Opened::Cut(parts) => {
                open.extend(parts.map(|p| (p, depth)));
                continue;
            }
            Opened::Spent => return Ok(false),
        }
        let Some(held) = surface.box_over(uv) else {
            return Ok(false);
        };
        let mut balls = std::iter::once(&ball).chain(others);
        if balls.all(|(p, r)| held.min_distance_to_point(*p) > *r) {
            continue;
        }
        let mut balls = std::iter::once(&ball).chain(others);
        let inside = |(p, r): &Ball| held.max_distance_to_point(*p) <= *r;
        if depth >= HALVINGS || balls.any(inside) {
            return Ok(false);
        }
        let Some(halves) = halves(uv) else {
            return Ok(false);
        };
        open.extend(halves.map(|h| (h, depth + 1)));
    }
    Ok(true)
}

/// `uv` halved across its longer side.
fn halves(uv: Extent2d) -> Option<[Extent2d; 2]> {
    let (lo, mid, hi) = (uv.min(), uv.mid(), uv.max());
    let cut = if hi.x - lo.x >= hi.y - lo.y {
        [Point2::new(mid.x, hi.y), Point2::new(mid.x, lo.y)]
    } else {
        [Point2::new(hi.x, mid.y), Point2::new(lo.x, mid.y)]
    };
    Some([
        Extent2d::from_corners(lo, cut[0])?,
        Extent2d::from_corners(cut[1], hi)?,
    ])
}

/// How far `surface` over `uv`, past its ends too, may be from the plane through `at` with the unit
/// normal `n`; `None` where that is not proved to be within `most`.
pub(super) fn departs(
    surface: &Surface,
    uv: Extent2d,
    [at, n]: [Vec3; 2],
    most: f64,
    left: &mut Allowance,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, OffsetError> {
    let high = at.dot(n);
    // the height of `at` is rounded, and so is the length of `n`
    let slip = 8.0 * f64::EPSILON * at.length();
    let (mut open, mut off) = (vec![(uv, 0)], 0.0_f64);
    while let Some((uv, depth)) = open.pop() {
        match left.open(surface, uv, budget, stop)? {
            Opened::Whole(_) => {}
            Opened::Cut(parts) => {
                open.extend(parts.map(|p| (p, depth)));
                continue;
            }
            Opened::Spent => return Ok(None),
        }
        let Some(range) = surface.range_along(n, uv) else {
            return Ok(None);
        };
        let far = (range.hi - high).max(high - range.lo) + slip;
        // a wide box says little: it is halved some times unless it is as good as flat
        if far <= 1e-3 * most || (2 * depth >= HALVINGS && far <= most) {
            off = off.max(far);
            continue;
        }
        if depth >= HALVINGS || far.is_nan() {
            return Ok(None);
        }
        let Some(halves) = halves(uv) else {
            return Ok(None);
        };
        open.extend(halves.map(|h| (h, depth + 1)));
    }
    Ok(Some(off))
}

#[cfg(test)]
pub(super) mod returning {
    /// Knots and poles of a section of one quartic span up to x 6.5 and one `h` long after it, all
    /// weights one, 3/1024 under y 0. With a `dip` c the last span goes down by up to c/16 past its end
    /// and is back at x 7.5, there level at y 0: over its own domain the net is a plane to c h^2.
    /// Without one it stays level.
    pub(in super::super) fn section(h: f64, dip: Option<f64>) -> (Vec<f64>, Vec<[f64; 2]>) {
        let (from, to) = (5.5 + h, 6.5 + h);
        let mut knots = vec![from; 5];
        knots.extend([6.5; 3]);
        knots.extend([to; 5]);
        let d = 3.0 / 1024.0;
        let mut y = [-d; 8];
        if let Some(c) = dip {
            let (a, b) = (3.0 * d - c, 2.0 * (c - d));
            y[5] += a * h * h / 6.0;
            y[6] += a * h * h / 2.0 + b * h * h * h / 4.0;
            y[7] += a * h * h + b * h * h * h - c * h * h * h * h;
        }
        let x = knots
            .windows(4)
            .skip(1)
            .map(|k| k.iter().sum::<f64>() / 4.0);
        let points = x.zip(y).map(|(x, y)| [x, y]).collect();
        (knots, points)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_num::fmath;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// A net of period 1 on 512 equal spans, a ring 2 across and 1 high.
    fn ring() -> Surface {
        let mut knots = vec![0.0];
        knots.extend((0..=512).map(|k| f64::from(k) / 512.0));
        knots.push(1.0);
        let turn = |k: u32| core::f64::consts::TAU * f64::from(k % 512) / 512.0;
        let points = (0..=512).flat_map(|k| {
            let at = turn(k);
            [0.0, 1.0].map(|z| [fmath::cos(at), fmath::sin(at), z])
        });
        let points = Net::new(513, 2, points.collect()).unwrap();
        let across = KnotVector::new(1, knots).unwrap();
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(across, along, points, None).unwrap();
        Surface::Nurbs(net.with_period(ParamAxis::U).unwrap().into())
    }

    /// Between two doubles next to each other on a far copy there is nothing to cut at: up to a batch
    /// of spans is enclosed, more are declined, and so is a copy too far out to be told. Nothing is
    /// paid for what is declined, and a stop comes before it. One of the two on the cut is read at the
    /// knots' other end too, which is a span more, and counted.
    #[test]
    fn two_doubles_side_by_side_are_no_more_than_a_batch() {
        let net = ring();
        let (mut told, mut at_cut) = (Vec::new(), Vec::new());
        for turns in [49, 50, 60] {
            let cut = fmath::powi(2.0, turns);
            let lo = cut.next_up();
            let uv = Extent2d::from_bounds(lo, 0.0, lo.next_up(), 1.0).unwrap();
            let on_cut = Extent2d::from_bounds(cut, 0.0, lo, 1.0).unwrap();
            at_cut.push(spans(&net, on_cut).map(|(n, parts)| (n, parts.is_some())));
            told.push(spans(&net, uv).map(|(n, parts)| (n, parts.is_some())));
            let open =
                |budget: &mut Budget, stop: &Stop| Allowance::new().open(&net, uv, budget, stop);
            let budget = &mut Budget::unlimited();
            let opened = open(budget, &Stop::new()).unwrap();
            if turns == 49 {
                assert!(matches!(opened, Opened::Whole(BATCH)));
                assert_eq!(budget.used(), BATCH);
            } else {
                assert!(matches!(opened, Opened::Spent), "{turns}");
                assert_eq!(budget.used(), 0, "{turns}");
                let plane = [Vec3::ZERO, Vec3::Z];
                let left = &mut Allowance::new();
                let off = departs(&net, uv, plane, 2.0, left, budget, &Stop::new());
                assert!(matches!(off, Ok(None)), "{turns}");
            }
            let stop = Stop::new();
            stop.set();
            let stopped = open(&mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(OffsetError::Stopped)), "{turns}");
        }
        assert_eq!(told, [Some((64, false)), Some((128, false)), None]);
        assert_eq!(at_cut, [Some((65, false)), Some((129, false)), None]);
    }

    /// The rim of [`ring`] from `lo` to `hi`, held to its plane.
    fn rim(net: &Surface, lo: f64, budget: &mut Budget, stop: &Stop) -> Result<bool, OffsetError> {
        let uv = Extent2d::from_bounds(lo, 0.0, lo + 0.75, 0.0).unwrap();
        let plane = [Vec3::ZERO, Vec3::Z];
        let off = departs(net, uv, plane, 1e-5, &mut Allowance::new(), budget, stop)?;
        Ok(off.is_some())
    }

    /// A window on another copy of a closed net, or over its cut, is read on the stored knots: it is
    /// cut and paid for as the window at home, and one unit too few or a stop ends it.
    #[test]
    fn a_window_on_another_copy_costs_what_it_does_at_home() {
        let net = ring();
        let mut home = None;
        for lo in [0.125, 1.125, 3.125, -1.875] {
            let budget = &mut Budget::unlimited();
            assert!(rim(&net, lo, budget, &Stop::new()).unwrap(), "{lo}");
            let used = budget.used();
            assert!(used >= 384, "{lo}: {used}");
            assert_eq!(*home.get_or_insert(used), used, "{lo}");
            let short = rim(&net, lo, &mut Budget::new(used - 1), &Stop::new());
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{lo}");
            let stop = Stop::new();
            stop.set();
            let stopped = rim(&net, lo, &mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(OffsetError::Stopped)), "{lo}");
        }
        // over the cut, and every enclosure within a batch
        for (lo, hi, least) in [(0.625, 1.375, 384), (1.1, 1.9, 409), (-0.3, 0.45, 384)] {
            let uv = Extent2d::from_bounds(lo, 0.0, hi, 0.0).unwrap();
            let (mut open, mut walked) = (vec![uv], 0);
            while let Some(uv) = open.pop() {
                match spans(&net, uv).unwrap() {
                    (n, Some(parts)) if n > BATCH => open.extend(parts),
                    (n, _) => {
                        assert!(n <= BATCH, "{lo}: {n}");
                        walked += n;
                    }
                }
            }
            assert!(walked >= least && walked <= least + 40, "{lo}: {walked}");
        }
    }
}
