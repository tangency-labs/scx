// Written for solidcorex. Apache-2.0.

//! Where one pair of offsets is the chamfer asked by distances all along a run and past its
//! ends (row `PF6877`).
//!
//! A chamfer by distances is stood for by one pair of offsets, right at the wedge they were
//! measured at. A run traced on past its end by the whole of its supports' domains
//! ([`crate::runout::REACH`]) leaves the nets' own domains, where the basis functions take both
//! signs and no mean of the poles holds the surface: a wall whose rulings differ by 2e-7 inside
//! leans 0.056 three quarters of its length past it (t2 1257N). So nothing read or enclosed
//! inside says what the longer run finds; it is proved over the box the run may use.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::convert::Infallible;

use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::wedge::length;

/// The most pieces a net's box is cut into along its sweep.
const PIECES: usize = 256;

/// Whether one pair of offsets is proved to set a chamfer back by the same distances wherever a
/// run on `supports` goes within `boxes` (each `[u, v]`, `[lo, hi]`, past the net's domain or
/// not): one is swept along one direction and the other stands square to it all over its box,
/// and both keep a normal and positive weights there. The section across the edge is then
/// straight on both, at a right angle, and each foot's distance is the other face's offset.
///
/// The angle by which the two are not so, at most `lean`, moves a foot by no more than `4 reach
/// lean`, `reach` the greater offset; that must be within `tol`. `false` proves nothing, and is
/// the answer for any pair not square, its wedge constant or not.
pub(crate) fn square_over(
    supports: [&Surface; 2],
    boxes: [[[f64; 2]; 2]; 2],
    reach: f64,
    tol: f64,
) -> bool {
    let lean = |wall: usize, floor: usize| -> Option<f64> {
        let (Surface::Nurbs(w), Surface::Nurbs(f)) = (*supports.get(wall)?, *supports.get(floor)?)
        else {
            return None;
        };
        let Ok(swept) = Swept::of(w, *boxes.get(wall)?, &mut || Ok::<(), Infallible>(()));
        let swept = swept?;
        let d = swept.along;
        let n = supports
            .get(floor)?
            .normal_direction_over(extent(on_domain(f, *boxes.get(floor)?)?)?)?;
        let square = length(n);
        if !(square.lo > 0.0 && regular_all(supports.get(wall)?, &swept)) {
            return None;
        }
        let off = length(n.cross(d)) / (square * length(d));
        Some(round_up(off.hi + swept.lean))
    };
    [lean(0, 1), lean(1, 0)]
        .into_iter()
        .flatten()
        .any(|x| round_up(round_up(4.0 * reach) * x) <= tol)
}

/// What a wall is proved to keep all along a run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Keeps {
    /// Its one normal: a net proved a plane ([`flat_past`]).
    Normal,
    /// Its normal along each ruling: a net proved swept along them ([`swept_past`]).
    Along,
    /// Neither: all that is proved is the side its normals stand to ([`smooth_past`]).
    Side,
}

/// What a net is proved to be over a box wider than the one a trace is let run over ([`carried_past`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct CarriedPast {
    keeps: Keeps,
    /// The box `[u, v]` a run may go over.
    pub(crate) run: [[f64; 2]; 2],
    /// The box it is proved over, with room for the step cut at `run` that lands past it.
    pub(crate) proved: [[f64; 2]; 2],
}

/// How far past `run`'s sides the proof reaches, of its growth ([`CarriedPast::proved`]).
const PROOF_ROOM: f64 = 1.25;

/// How far a swept wall's normal may turn along a ruling, as a share of the turn that would move a
/// foot by `tol / 2` on a plane. It is how straight a ruling is asked to be, not a bound on a foot: on
/// a wall of radius `q` the foot of a centre at the offset `r` inside it moves `q / (q - r)` times as
/// far, and `q` is not read. So no size that is right at one wedge alone is carried on by it
/// ([`one_wedge`]).
const STRAIGHT: f64 = 1.0 / 1024.0;

/// The net `s` carried on `past` (3D) beyond its sides where it is proved a plane there
/// ([`flat_past`]). Where no one wedge is asked of it (`pair` false), else where it is proved swept
/// along its rulings ([`swept_past`]), past the sides across them too if it can be, or else where its
/// normals are proved to stand to one side ([`smooth_past`]).
// perf: at most five proofs, each at a march come to the end of a wall
pub(crate) fn carried_past(
    s: &Surface,
    past: f64,
    pair: bool,
    sizes: (f64, f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<CarriedPast>, Halted> {
    if let Some(flat) = flat_past(s, past, sizes, budget, stop)? {
        return Ok(Some(flat));
    }
    if pair {
        return Ok(None);
    }
    // across its rulings as far as asked, or else by the share any wall is given
    for across in [past, 0.0] {
        if let Some(swept) = swept_past(s, past, Some(across), sizes, budget, stop)? {
            return Ok(Some(swept));
        }
    }
    if let Some(smooth) = smooth_past(s, past, budget, stop)? {
        return Ok(Some(smooth));
    }
    swept_past(s, past, None, sizes, budget, stop)
}

/// Whether the two walls are proved to meet at one angle wherever a run along their edge goes, to
/// what moves no foot by `tol / 2`: two planes do, and nets proved planes ([`Flat::holds`]).
///
/// Any other pair is declined, one that keeps its section along the run as well: rulings that lean
/// from the other wall carry the section sideways, and what that moves a foot by grows without
/// bound as the offset nears the wall's own radius, which nothing here reads.
pub(crate) fn one_wedge(supports: [&Surface; 2], past: [Option<CarriedPast>; 2]) -> bool {
    (supports.into_iter().zip(past))
        .all(|(s, x)| matches!(s, Surface::Plane(_)) || x.is_some_and(|x| x.keeps == Keeps::Normal))
}

/// The net `s` of one row of rulings carried on `past` (3D) beyond both their ends, where it is
/// proved to have a normal everywhere that turns along no ruling by more than [`STRAIGHT`] of what
/// would move a foot at the offset `reach` by `tol / 2` on a plane, beside a wall at an angle of sine
/// `sine`. Across the rulings it goes `across` (3D), no less than half its size there, and keeps its
/// own domain without one. A cylinder is its own continuation; its spline copy is that along its axis.
///
/// The point at `t` along the sweep and `h` along the ruling is `C(t) + h D(t)`, the normal
/// `(C' + h D') x D`. `D'` is `sum R_i' (D_i - D_0)` of the rational basis `R_i`, whose rates sum
/// to zero, so the normal turns along the whole ruling by at most `H |D'| |D|` over its length.
// perf: at a run traced on past its end alone, on a wall not flat
fn swept_past(
    s: &Surface,
    past: f64,
    across: Option<f64>,
    (reach, sine, tol): (f64, f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<CarriedPast>, Halted> {
    let Surface::Nurbs(net) = s else {
        return Ok(None);
    };
    stop.check().map_err(|_| Halted::Stopped)?;
    // at home and past it the poles are read and weighed, then the knots for the rate; weights not
    // all one are enclosed in pieces each time, paid for one by one
    let count = net.points().points().len().saturating_mul(4);
    let count = u64::try_from(count).unwrap_or(u64::MAX);
    budget.charge(count).map_err(Halted::Exhausted)?;
    let mut tick = || {
        stop.check().map_err(|_| Halted::Stopped)?;
        budget.charge(1).map_err(Halted::Exhausted)
    };
    let d = net.domain();
    let own = [[d.min().x, d.max().x], [d.min().y, d.max().y]];
    let Some(at_home) = Swept::of(net, own, &mut tick)? else {
        return Ok(None);
    };
    let long = length(at_home.along).lo;
    let sideways = match across {
        Some(_) if net.period(at_home.axis).is_some() => return Ok(None),
        Some(across) => match Grows::of(s, net, across, 0.5) {
            Some(grows) => grows.by,
            None => return Ok(None),
        },
        None => [0.0; 2],
    };
    let grown = |room: f64| {
        let [u, v] = own;
        let wide = |[a, b]: [f64; 2]| {
            let by = room * (b - a) * (past / long).max(1.0);
            [a - by, b + by]
        };
        let [x, y] = sideways.map(|x| room * x);
        match at_home.axis {
            ParamAxis::U => [[u[0] - x, u[1] + x], wide(v)],
            ParamAxis::V => [wide(u), [v[0] - y, v[1] + y]],
        }
    };
    let (run, proved) = (grown(1.0), grown(PROOF_ROOM));
    let Some(swept) = Swept::of(net, proved, &mut tick)? else {
        return Ok(None);
    };
    let (rulings, [a, b]) = match swept.axis {
        ParamAxis::U => (own[1], proved[1]),
        ParamAxis::V => (own[0], proved[0]),
    };
    let share = (Ivl::from(b) - Ivl::from(a)) / (Ivl::from(rulings[1]) - Ivl::from(rulings[0]));
    let Some(rate) = swept.rate(net) else {
        return Ok(None);
    };
    // the normal enclosed is by the net's own parameters, whose ruling runs over `rulings`
    let wide = Ivl::from(rulings[1]) - Ivl::from(rulings[0]);
    let turned = share * Ivl::from(rate) * Ivl::from(length(swept.along).hi) / wide;
    let room =
        Ivl::from(0.5 * STRAIGHT) * Ivl::from(tol) * Ivl::from(sine) / Ivl::from(8.0 * reach);
    let lean = Ivl::from(swept.lean);
    if !((room - lean).lo > 0.0) {
        return Ok(None);
    }
    let least = (turned / (room - lean)).hi;
    if !(least.is_finite() && regular(s, &swept, least, &mut tick)?) {
        return Ok(None);
    }
    Ok(Some(CarriedPast {
        keeps: Keeps::Along,
        run,
        proved,
    }))
}

fn mid(v: Vec3<Ivl>) -> Vec3 {
    let m = |x: Ivl| 0.5 * (x.lo + x.hi);
    Vec3::new(m(v.x), m(v.y), m(v.z))
}

/// The net `s` carried on `past` (3D) beyond each of its sides, or by all of its own size there
/// where that is more, where it is proved a plane there: no foot at the offset `reach` from it, nor
/// the line it meets another wall in at an angle of sine `sine`, stands `tol` from the plane's own.
/// `None` for any other surface, and where nothing is proved.
///
/// A plane is its own continuation and has no bound; a flat net in its place is held to one by how
/// it is written alone. A rail that needs more of it than the trace's share of its domain stopped
/// short of its crossing, and the blend was built on the unfinished rail (issue 4649).
///
/// A side whose continuation runs to a point or folds (a wall that narrows, past where its sides
/// meet) keeps its own end: each side is then asked alone, and those proved are asked together.
// perf: at a run traced on past its end alone; one box, or five more where that is not proved
fn flat_past(
    s: &Surface,
    past: f64,
    (reach, sine, tol): (f64, f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<CarriedPast>, Halted> {
    let Surface::Nurbs(net) = s else {
        return Ok(None);
    };
    if [ParamAxis::U, ParamAxis::V]
        .iter()
        .any(|&a| net.period(a).is_some())
    {
        return Ok(None);
    }
    let Some(flat) = Flat::of(net, budget, stop)? else {
        return Ok(None);
    };
    let Some(grows) = Grows::of(s, net, past, 1.0) else {
        return Ok(None);
    };
    let holds = |over, budget: &mut Budget| flat.holds(over, (reach, sine, tol), budget, stop);
    let Some(sides) = grows.sides(holds, budget)? else {
        return Ok(None);
    };
    Ok(Some(CarriedPast {
        keeps: Keeps::Normal,
        run: grows.by(sides, 1.0),
        proved: grows.by(sides, PROOF_ROOM),
    }))
}

/// How often [`smooth_past`] halves how far it asks a wall to go on.
const HALVED: usize = 4;

/// The net `s` carried on `past` (3D) beyond its sides, or half, a quarter and so on as far, where
/// its normals there all stand within 60 degrees of the one at its middle: seen along that one it
/// turns back nowhere, so near any one place it lies in one sheet. It isn't proved to lie in one sheet
/// as a whole: a net that winds about that direction can come round over itself. Nothing more is
/// proved of it, so a size that is right at one wedge alone is not carried on by it ([`one_wedge`]).
// perf: at a run traced on past its end alone, on a wall neither flat nor swept along its rulings
fn smooth_past(
    s: &Surface,
    past: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<CarriedPast>, Halted> {
    let Surface::Nurbs(net) = s else {
        return Ok(None);
    };
    if [ParamAxis::U, ParamAxis::V]
        .iter()
        .any(|&a| net.period(a).is_some())
    {
        return Ok(None);
    }
    stop.check().map_err(|_| Halted::Stopped)?;
    budget.charge(1).map_err(Halted::Exhausted)?;
    let m = net.domain().mid();
    let home = extent([[m.x, m.x], [m.y, m.y]])
        .and_then(|at| s.normal_direction_over(at))
        .and_then(|n| mid(n).normalized());
    let Some(home) = home.map(Vec3::from) else {
        return Ok(None);
    };
    let one_sheet = |over, budget: &mut Budget| {
        in_pieces(over, budget, stop, &mut |piece| {
            extent(piece)
                .and_then(|b| s.normal_direction_over(b))
                .is_some_and(|n| {
                    let up = n.x * Ivl::from(home.x) + n.y * Ivl::from(home.y);
                    let up = up + n.z * Ivl::from(home.z);
                    up.lo > 0.0 && up.lo > round_up(0.5 * length(n).hi)
                })
        })
    };
    let mut past = past;
    for _ in 0..HALVED {
        let Some(grows) = Grows::of(s, net, past, 0.5) else {
            return Ok(None);
        };
        if let Some(sides) = grows.sides(one_sheet, budget)? {
            return Ok(Some(CarriedPast {
                keeps: Keeps::Side,
                run: grows.by(sides, 1.0),
                proved: grows.by(sides, PROOF_ROOM),
            }));
        }
        past *= 0.5;
    }
    Ok(None)
}

/// Whether `holds` of `over`, or of every piece of it, halved across its longer side as often as it
/// takes, in [`PIECES`] pieces at most.
fn in_pieces(
    over: [[f64; 2]; 2],
    budget: &mut Budget,
    stop: &Stop,
    holds: &mut dyn FnMut([[f64; 2]; 2]) -> bool,
) -> Result<bool, Halted> {
    let mut open = vec![over];
    let mut asked = 0;
    while let Some([u, v]) = open.pop() {
        stop.check().map_err(|_| Halted::Stopped)?;
        budget.charge(1).map_err(Halted::Exhausted)?;
        asked += 1;
        if asked > 2 * PIECES {
            return Ok(false);
        }
        if holds([u, v]) {
            continue;
        }
        let share = |[a, b]: [f64; 2], [lo, hi]: [f64; 2]| (b - a) / (hi - lo);
        let halves = |[a, b]: [f64; 2]| {
            let m = 0.5 * (a + b);
            (a < m && m < b).then_some([[a, m], [m, b]])
        };
        if share(u, over[0]) >= share(v, over[1]) {
            let Some([a, b]) = halves(u) else {
                return Ok(false);
            };
            open.extend([[a, v], [b, v]]);
        } else {
            let Some([a, b]) = halves(v) else {
                return Ok(false);
            };
            open.extend([[u, a], [u, b]]);
        }
    }
    Ok(true)
}

/// How far a net's box is grown past each of its sides.
struct Grows {
    lo: [f64; 2],
    hi: [f64; 2],
    by: [f64; 2],
}

impl Grows {
    /// `past` (3D) beyond each side, and by no less than the share `least` of its own size there.
    fn of(s: &Surface, net: &NurbsSurface<3>, past: f64, least: f64) -> Option<Self> {
        let d = net.domain();
        let (lo, hi, m) = (d.min(), d.max(), d.mid());
        let length = |p: [f64; 2], q: [f64; 2]| {
            (s.point(Point2::new(p[0], p[1])) - s.point(Point2::new(q[0], q[1]))).length()
        };
        // the shortest of the lines across it: the same share of a longer one is a longer way
        let shortest = |l: [f64; 3]| {
            let mid = l[1];
            l.into_iter()
                .filter(|&x| x > SHORTEST * mid)
                .fold(mid, f64::min)
        };
        let along = [
            shortest([lo.y, m.y, hi.y].map(|v| length([lo.x, v], [hi.x, v]))),
            shortest([lo.x, m.x, hi.x].map(|u| length([u, lo.y], [u, hi.y]))),
        ];
        let size = [hi.x - lo.x, hi.y - lo.y];
        let by = |size: f64, along: f64| size * (past / along).max(least);
        let ([w, h], [x, y]) = (size, along);
        (along.iter().all(|l| l.is_finite() && *l > 0.0)).then(|| Self {
            lo: [lo.x, lo.y],
            hi: [hi.x, hi.y],
            by: [by(w, x), by(h, y)],
        })
    }

    /// The box grown `room` times as far at the `sides` (low and high `u`, low and high `v`).
    fn by(&self, sides: [bool; 4], room: f64) -> [[f64; 2]; 2] {
        let g = |on: bool, w: f64| if on { w * room } else { 0.0 };
        let ([a, b, c, e], Self { lo, hi, by }) = (sides, self);
        [
            [lo[0] - g(a, by[0]), hi[0] + g(b, by[0])],
            [lo[1] - g(c, by[1]), hi[1] + g(e, by[1])],
        ]
    }

    /// The sides it is proved past by `holds`: all, or else those proved alone, if together too.
    fn sides(
        &self,
        holds: impl Fn([[f64; 2]; 2], &mut Budget) -> Result<bool, Halted>,
        budget: &mut Budget,
    ) -> Result<Option<[bool; 4]>, Halted> {
        let all = [true; 4];
        if holds(self.by(all, PROOF_ROOM), budget)? {
            return Ok(Some(all));
        }
        let mut sides = [false; 4];
        for (i, side) in sides.iter_mut().enumerate() {
            *side = holds(
                self.by(core::array::from_fn(|k| k == i), PROOF_ROOM),
                budget,
            )?;
        }
        Ok((sides.contains(&true) && holds(self.by(sides, PROOF_ROOM), budget)?).then_some(sides))
    }
}

/// A line across a net shorter than this share of its middle one is a side that comes to a point,
/// which says nothing of how far a share of the net reaches ([`flat_past`]).
const SHORTEST: f64 = 1e-2;

/// Whether one pair of offsets `got` (on `supports`, in their order) sets a chamfer back by
/// `asked` at the wedge `theta`: everywhere, then, where the two walls keep it ([`one_wedge`]).
pub(crate) fn offsets_hold(got: [f64; 2], asked: [f64; 2], theta: f64, tol: f64) -> bool {
    let (s, c) = (fmath::sin(theta), fmath::cos(theta));
    let [d0, d1] = asked;
    // an offset off by `e` moves a foot by at most `2 e / s`
    let want = [(d1 - d0 * c) / s, (d0 - d1 * c) / s];
    (got.iter().zip(want)).all(|(r, w)| 2.0 * (r - w).abs() <= 0.5 * tol * s)
}

/// Why [`carried_past`] ended early.
#[derive(Debug)]
pub(crate) enum Halted {
    Exhausted(Exhausted),
    Stopped,
}

/// A net's poles read against the plane through three of them.
struct Flat<'a> {
    net: &'a NurbsSurface<3>,
    surface: Surface,
    /// Above the distance of every pole from the plane.
    off: f64,
    /// Per axis, above the rate that distance and the point itself change at over the domain.
    rates: [[f64; 2]; 2],
}

impl<'a> Flat<'a> {
    /// `None` for a net whose weights are not all one value above zero, or whose poles lie in one
    /// line.
    fn of(
        net: &'a NurbsSurface<3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Halted> {
        stop.check().map_err(|_| Halted::Stopped)?;
        let poles = net.points();
        // read for the weights, the three poles the plane is through, the heights and two rates
        let count = poles.points().len().saturating_mul(6);
        let count = u64::try_from(count).unwrap_or(u64::MAX);
        budget.charge(count).map_err(Halted::Exhausted)?;
        if let Some(w) = net.weights() {
            let first = w.points().first().copied().unwrap_or(0.0);
            if !(first > 0.0 && w.points().iter().all(|x| *x == first)) {
                return Ok(None);
            }
        }
        let all = poles.points();
        let at = |p: &[f64; 3]| Vec3::from(*p);
        let Some(a) = all.first().map(at) else {
            return Ok(None);
        };
        let farthest = |of: &dyn Fn(Vec3) -> f64| {
            (all.iter().map(|p| at(p) - a)).max_by(|p, q| of(*p).total_cmp(&of(*q)))
        };
        let Some(b) = farthest(&|p| p.length()) else {
            return Ok(None);
        };
        let Some(n) = farthest(&|p| b.cross(p).length()).and_then(|c| b.cross(c).normalized())
        else {
            return Ok(None);
        };
        let n = Vec3::from(n);
        let over = |p: &[f64; 3]| {
            let [x, y, z] = *p;
            let part = |x: f64, a: f64, n: f64| (Ivl::from(x) - Ivl::from(a)) * Ivl::from(n);
            part(x, a.x, n.x) + part(y, a.y, n.y) + part(z, a.z, n.z)
        };
        let off = all.iter().map(|p| over(p).mag()).fold(0.0, f64::max);
        let Some([u, v]) = [ParamAxis::U, ParamAxis::V]
            .map(|axis| {
                let knots = net.knot_vector(axis);
                let (p, all) = (knots.degree(), knots.knots());
                let mut rate = [0.0_f64; 2];
                for (i, row) in poles.rows().enumerate() {
                    for (j, here) in row.iter().enumerate() {
                        let (k, next) = match axis {
                            ParamAxis::U => (i, poles.get(i + 1, j)),
                            ParamAxis::V => (j, poles.get(i, j + 1)),
                        };
                        let Some(next) = next else { continue };
                        let wide = *all.get(k + p + 1)? - *all.get(k + 1)?;
                        if !(wide > 0.0) {
                            return None;
                        }
                        #[allow(clippy::cast_precision_loss)]
                        let by = Ivl::from(p as f64)
                            / (Ivl::from(*all.get(k + p + 1)?) - Ivl::from(*all.get(k + 1)?));
                        let step = Vec3::new(
                            Ivl::from(next[0]) - Ivl::from(here[0]),
                            Ivl::from(next[1]) - Ivl::from(here[1]),
                            Ivl::from(next[2]) - Ivl::from(here[2]),
                        );
                        rate[0] = rate[0].max(((over(next) - over(here)) * by).mag());
                        rate[1] = rate[1].max((length(step) * by).mag());
                    }
                }
                Some(rate)
            })
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .and_then(|x| <[[f64; 2]; 2]>::try_from(x).ok())
        else {
            return Ok(None);
        };
        Ok(Some(Self {
            net,
            surface: Surface::Nurbs(std::sync::Arc::new(net.clone())),
            off,
            rates: [u, v],
        }))
    }

    /// Whether over the box `over` the net stands so near its plane, its normal so near the plane's,
    /// that no foot at the offset `reach` is `tol / 2` from where the plane's is, nor the line in
    /// which two such nets at an angle of sine `sine` meet.
    ///
    /// Let every point lie within `off` of the plane and every normal within `tilt` of its. A
    /// centre at the offset `r` is then between `r (1 - tilt^2) - off` and `r + off` above the plane,
    /// and the foot's place in it within `r tilt` of the centre's. The distance from the line two
    /// planes meet in is `(h1 + h0 cos) / sin` of the heights: off by `2 (off + r tilt) / sine + r
    /// tilt` at most, under `4 (off + r tilt) / sine`.
    fn holds(
        &self,
        over: [[f64; 2]; 2],
        (reach, sine, tol): (f64, f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Halted> {
        let [u, v] = over;
        // of the net's basis along each axis, and of its derivative's, one degree lower: on a run many
        // times as long as the wall is wide the one is far above the other
        let both = |axis, range| {
            let knots = self.net.knot_vector(axis);
            growth(knots, range, 0).zip(growth(knots, range, 1))
        };
        let (Some((gu, du)), Some((gv, dv))) = (both(ParamAxis::U, u), both(ParamAxis::V, v))
        else {
            return Ok(false);
        };
        let off = (Ivl::from(self.off) * Ivl::from(gu) * Ivl::from(gv)).hi;
        let [along_u, along_v] = self.rates;
        let grown = |rate: [f64; 2], a: f64, b: f64| {
            rate.map(|x| (Ivl::from(x) * Ivl::from(a) * Ivl::from(b)).hi)
        };
        let ([nu, su], [nv, sv]) = (grown(along_u, du, gv), grown(along_v, gu, dv));
        // the part of `S_u x S_v` along the plane: one factor of each product is a rate off it
        let across = (Ivl::from(nu) * Ivl::from(sv) + Ivl::from(nv) * Ivl::from(su)).hi;
        let room = (Ivl::from(0.5 * tol) * Ivl::from(sine) / Ivl::from(4.0) - Ivl::from(off)).lo;
        if !(room > 0.0 && across.is_finite()) {
            return Ok(false);
        }
        // the least normal for which `tilt <= 2 across / |S_u x S_v|` fits the room
        let least = (Ivl::from(2.0 * reach) * Ivl::from(across) / Ivl::from(room)).hi;
        in_pieces(over, budget, stop, &mut |piece| {
            extent(piece)
                .and_then(|b| self.surface.normal_direction_over(b))
                .is_some_and(|n| length(n).lo > least)
        })
    }
}

/// Whether a run whose spans keep to `cells` (per span and support a box in the support's own uv
/// that holds the exact feet and the stored rail all along the span,
/// [`scx_surface::blend::RailSpan::cells`]) stays in `boxes`, between its stations too.
pub(crate) fn inside(
    cells: impl IntoIterator<Item = [Extent2d; 2]>,
    boxes: [[[f64; 2]; 2]; 2],
) -> bool {
    cells.into_iter().all(|span| {
        span.iter().zip(boxes).all(|(c, [u, v])| {
            let (lo, hi) = (c.min(), c.max());
            let holds = |[a, b]: [f64; 2], x: f64, y: f64| a <= x && y <= b;
            holds(u, lo.x, hi.x) && holds(v, lo.y, hi.y)
        })
    })
}

/// `over` with a direction the net repeats in cut to its domain, which holds every value there;
/// `None` for a box not finite else.
fn on_domain(net: &NurbsSurface<3>, over: [[f64; 2]; 2]) -> Option<[[f64; 2]; 2]> {
    let one = |axis: ParamAxis, r: [f64; 2]| {
        if net.period(axis).is_some() {
            let (a, b) = net.knot_vector(axis).ends();
            return Some([a, b]);
        }
        r.iter().all(|x| x.is_finite()).then_some(r)
    };
    let [u, v] = over;
    Some([one(ParamAxis::U, u)?, one(ParamAxis::V, v)?])
}

fn extent([[u0, u1], [v0, v1]]: [[f64; 2]; 2]) -> Option<Extent2d> {
    use scx_num::extent1d::Extent1d;
    Some(Extent2d::from_intervals(
        Extent1d::new(u0, u1)?,
        Extent1d::new(v0, v1)?,
    ))
}

/// A net of one row of rulings, read over a box.
struct Swept {
    /// The first ruling.
    along: Vec3<Ivl>,
    /// The most any ruling over the box leans from it, as a share of its length: above the sine
    /// of the angle between them.
    lean: f64,
    /// The box, cut to the domain where the net repeats.
    over: [[f64; 2]; 2],
    /// The axis the rulings are swept along.
    axis: ParamAxis,
    /// The most a ruling's translation is off the first one's.
    off: f64,
    /// Above `sum |N_i|` over the box, and a lower and an upper bound on the weight's.
    grows: f64,
    weights: [f64; 2],
}

/// The rulings of a net of one row of them, as stored ([`Swept::of`]).
struct Rulings {
    /// The first ruling's own translation.
    along: Vec3<Ivl>,
    /// The most any stored ruling is off it, weighed.
    most: f64,
    over: [[f64; 2]; 2],
    axis: ParamAxis,
    grows: f64,
    weights: Vec<[f64; 1]>,
}

impl Rulings {
    fn of(net: &NurbsSurface<3>, over: [[f64; 2]; 2]) -> Option<Self> {
        let over = on_domain(net, over)?;
        let pairs = net.ruling_pairs()?;
        // the first pair of poles stands across `u` or across `v`: the sweep is along the other
        let [(p0, _), (q0, _)] = *pairs.first()?;
        let axis = if p0 == q0 { ParamAxis::U } else { ParamAxis::V };
        let poles = net.weighted_points().unwrap_or_else(|| net.points());
        let at = |(i, j): (usize, usize)| -> Option<(Vec3<Ivl>, f64)> {
            let w = net.weights().map_or(Some(1.0), |w| w.get(i, j).copied())?;
            let [x, y, z] = *poles.get(i, j)?;
            Some((Vec3::new(Ivl::from(x), Ivl::from(y), Ivl::from(z)), w))
        };
        let scaled = |v: Vec3<Ivl>, w: Ivl| Vec3::new(v.x * w, v.y * w, v.z * w);
        let mut along: Option<Vec3<Ivl>> = None;
        let mut most = 0.0_f64;
        let mut weights = Vec::with_capacity(pairs.len());
        for [p, q] in pairs {
            let ((a, wa), (b, wb)) = (at(p)?, at(q)?);
            if wa != wb || !wa.is_finite() || wa <= 0.0 {
                return None;
            }
            let w = Ivl::from(wa);
            let ruling = b - a;
            let d =
                *along.get_or_insert_with(|| Vec3::new(ruling.x / w, ruling.y / w, ruling.z / w));
            let off = length(ruling - scaled(d, w)).hi;
            if !off.is_finite() {
                return None;
            }
            most = most.max(off);
            weights.push([wa]);
        }
        let grows = if net.period(axis).is_some() {
            1.0
        } else {
            growth(net.knot_vector(axis), along_sweep(axis, over), 0)?
        };
        Some(Self {
            along: along?,
            most,
            over,
            axis,
            grows,
            weights,
        })
    }
}

/// The range of `over` the rulings are swept over.
fn along_sweep(axis: ParamAxis, [u, v]: [[f64; 2]; 2]) -> [f64; 2] {
    match axis {
        ParamAxis::U => u,
        ParamAxis::V => v,
    }
}

impl Swept {
    /// `net` over the box `over`: every ruling there, however far past the domain.
    ///
    /// With `A_i`, `B_i` the stored homogeneous poles of ruling `i`, `w_i` the weight of both, the
    /// ruling at `t` is `sum N_i(t) (B_i - A_i) / w(t)`, `w = sum N_i w_i`. With `d` the first
    /// ruling's own translation that is `d + sum N_i (B_i - A_i - w_i d) / w`, so it is off `d`
    /// by at most `growth * most / least`: `growth` above `sum |N_i|` ([`growth`]), `most` the
    /// longest of those differences and `least` the least weight over the box.
    ///
    /// `tick` is asked before each piece of the weights is read ([`least_weight`]).
    fn of<E>(
        net: &NurbsSurface<3>,
        over: [[f64; 2]; 2],
        tick: &mut dyn FnMut() -> Result<(), E>,
    ) -> Result<Option<Self>, E> {
        let Some(read) = Rulings::of(net, over) else {
            return Ok(None);
        };
        let Rulings {
            along,
            most,
            over,
            axis,
            grows,
            weights,
        } = read;
        let heaviest = weights.iter().fold(0.0_f64, |m, [w]| m.max(*w));
        let lightest = weights.iter().fold(f64::INFINITY, |m, [w]| m.min(*w));
        let range = along_sweep(axis, over);
        let Some(least) = least_weight(net.knot_vector(axis), weights, range, tick)? else {
            return Ok(None);
        };
        let lean = (Ivl::from(grows) * Ivl::from(most)
            / (Ivl::from(least) * Ivl::from(length(along).lo)))
        .hi;
        Ok(
            (length(along).lo > 0.0 && lean.is_finite()).then_some(Self {
                along,
                lean,
                over,
                axis,
                off: (Ivl::from(most) / Ivl::from(lightest)).hi,
                grows,
                weights: [least, heaviest],
            }),
        )
    }

    /// Above the rate the ruling's translation changes at along the sweep over the box
    /// ([`swept_past`]).
    ///
    /// With `w` between `a` and `b` and `k` above `sum |N_i'|`, each `R_i' = (N_i' w_i w - N_i w_i
    /// w') / w^2`, so `sum |R_i'| <= (b / a) k + (b / a)^2 sum |N_i| k`.
    fn rate(&self, net: &NurbsSurface<3>) -> Option<f64> {
        let knots = net.knot_vector(self.axis);
        let (p, u) = (knots.degree(), knots.knots());
        let narrowest = (u.iter().skip(1))
            .zip(u.iter().skip(p + 1))
            .take(u.len().checked_sub(p + 2)?)
            .map(|(a, b)| (Ivl::from(*b) - Ivl::from(*a)).lo)
            .fold(f64::INFINITY, f64::min);
        if !(narrowest > 0.0) {
            return None;
        }
        #[allow(clippy::cast_precision_loss)]
        let k = Ivl::from(2.0 * p as f64) * Ivl::from(self.grows) / Ivl::from(narrowest);
        let [a, b] = self.weights;
        let ratio = Ivl::from(b) / Ivl::from(a);
        let sum = ratio * k + ratio * ratio * Ivl::from(self.grows) * k;
        let rate = (Ivl::from(self.off) * sum).hi;
        rate.is_finite().then_some(rate)
    }
}

/// A bound on `sum |N_i(t)|` over `range`, the end pieces' polynomials carried on past the
/// domain. Inside it is one. Past an end, each of the `p` steps of de Boor's recursion takes `(1 -
/// a) x + a y` with `a = (t - U_i) / (U_(i+p+1-r) - U_i)`, which grows the sum by at most `|a| +
/// |1 - a|`; that is greatest at the range's own end.
///
/// With `lower` one it is that sum of the derivative's basis: one degree lower, on the same knots but for
/// the first and the last.
fn growth(knots: &KnotVector, [lo, hi]: [f64; 2], lower: usize) -> Option<f64> {
    let p = knots.degree().checked_sub(lower)?;
    let all = knots.knots();
    let u = all.get(lower..all.len().checked_sub(lower)?)?;
    let (first, last) = knots.ends();
    let past = |t: f64, side: Approach, end: f64| -> Option<f64> {
        let s = knots.span(end, side).ok()?.checked_sub(lower)?;
        let mut all = Ivl::from(1.0);
        for r in 1..=p {
            let mut worst = 1.0_f64;
            for i in (s + r).checked_sub(p)?..=s {
                let (a, b) = (*u.get(i)?, *u.get(i + p + 1 - r)?);
                if b <= a {
                    return None;
                }
                let x = (Ivl::from(t) - Ivl::from(a)) / (Ivl::from(b) - Ivl::from(a));
                worst = worst.max(round_up(x.mag() + (Ivl::from(1.0) - x).mag()));
            }
            all = all * Ivl::from(worst);
        }
        all.hi.is_finite().then_some(all.hi)
    };
    let below = if lo < first {
        past(lo, Approach::Above, first)?
    } else {
        1.0
    };
    let above = if hi > last {
        past(hi, Approach::Below, last)?
    } else {
        1.0
    };
    Some(below.max(above))
}

/// A positive lower bound on the weight over `range`, its end pieces carried on past the domain;
/// `None` where none is found in [`PIECES`] pieces. `tick` is asked before each is read.
fn least_weight<E>(
    knots: &KnotVector,
    weights: Vec<[f64; 1]>,
    [lo, hi]: [f64; 2],
    tick: &mut dyn FnMut() -> Result<(), E>,
) -> Result<Option<f64>, E> {
    let least = weights.iter().fold(f64::INFINITY, |m, [w]| m.min(*w));
    if weights.iter().all(|[w]| *w == least) {
        return Ok((least > 0.0).then_some(least));
    }
    let Ok(w) = NurbsCurve::<1>::new(knots.clone(), weights, None) else {
        return Ok(None);
    };
    let mut found = f64::INFINITY;
    for [a, b] in cut([lo, hi], PIECES) {
        tick()?;
        let [x] = w.point_over(Ivl::new(a, b), Approach::Above);
        if !(x.is_finite() && x.lo > 0.0) {
            return Ok(None);
        }
        found = found.min(x.lo);
    }
    Ok((found.is_finite()).then_some(found))
}

/// `[lo, hi]` in `n` pieces end to end.
fn cut([lo, hi]: [f64; 2], n: usize) -> impl Iterator<Item = [f64; 2]> {
    #[allow(clippy::cast_precision_loss)]
    let at = move |k: usize| match k {
        0 => lo,
        k if k == n => hi,
        k => lo + (hi - lo) * (k as f64 / n as f64),
    };
    (0..n).map(move |k| [at(k), at(k + 1)])
}

/// [`regular`], at whatever length.
fn regular_all(s: &Surface, swept: &Swept) -> bool {
    regular(s, swept, 0.0, &mut || Ok::<(), Infallible>(())).is_ok_and(|x| x)
}

/// Whether the swept net keeps a normal over its box, in [`PIECES`] pieces along the sweep at
/// most. The enclosure behind it stands only where the weights are positive.
///
/// The net is `C(t) + h D(t)` with `D` the ruling, the weight the same at every `h`, so its
/// normal `(C' + h D') x D` is, at each `t`, a mean of the ones at the two ends of the `h` range:
/// a box that holds both ends' and not zero holds every height's. Over the whole range at once
/// the enclosure of a wall stood at an angle holds zero, however short the piece.
///
/// The normal is longer than `least` all over it; `tick` is asked before each piece is read.
fn regular<E>(
    s: &Surface,
    swept: &Swept,
    least: f64,
    tick: &mut dyn FnMut() -> Result<(), E>,
) -> Result<bool, E> {
    let [u, v] = swept.over;
    let clear = |piece: [f64; 2]| {
        let normal = |end: usize| {
            let over = match swept.axis {
                ParamAxis::U => [piece, [*v.get(end)?; 2]],
                ParamAxis::V => [[*u.get(end)?; 2], piece],
            };
            s.normal_direction_over(extent(over)?)
        };
        let hull = |a: Ivl, b: Ivl| Ivl::new(a.lo.min(b.lo), a.hi.max(b.hi));
        normal(0).zip(normal(1)).is_some_and(|(a, b)| {
            length(Vec3::new(hull(a.x, b.x), hull(a.y, b.y), hull(a.z, b.z))).lo > least
        })
    };
    let range = match swept.axis {
        ParamAxis::U => u,
        ParamAxis::V => v,
    };
    let mut open = vec![range];
    let mut asked = 0;
    while let Some([a, b]) = open.pop() {
        tick()?;
        asked += 1;
        if asked > 2 * PIECES {
            return Ok(false);
        }
        if !clear([a, b]) {
            let m = 0.5 * (a + b);
            if !(a < m && m < b) {
                return Ok(false);
            }
            open.extend([[a, m], [m, b]]);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_nurbs_surface::Net;
    use scx_surface::blend::{Blend, Section, Side, Size, Support};

    use super::*;

    /// `s`'s domain grown by all of its size on every side.
    fn grown(s: &Surface) -> [[f64; 2]; 2] {
        let Surface::Nurbs(n) = s else {
            panic!("a net")
        };
        [ParamAxis::U, ParamAxis::V].map(|x| {
            let (a, b) = n.knot_vector(x).ends();
            [a - (b - a), b + (b - a)]
        })
    }

    /// [`square_over`] of `face` and `wall` over their grown boxes is `want` in both orders, and
    /// with each run reversed.
    fn both_orders(what: &str, face: &Surface, wall: &Surface, want: bool) {
        let turned = |s: &Surface| match s {
            Surface::Nurbs(n) => Surface::Nurbs(Arc::new(n.reversed(ParamAxis::U))),
            _ => panic!("a net"),
        };
        for (way, a, b) in [
            ("as given", face.clone(), wall.clone()),
            ("reversed", turned(face), turned(wall)),
        ] {
            for [x, y] in [[&a, &b], [&b, &a]] {
                let got = square_over([x, y], [grown(x), grown(y)], 1.0, 5e-6);
                assert_eq!(got, want, "{what}, {way}");
            }
        }
    }

    fn net(u: KnotVector, rows: Vec<[Point3; 2]>, weights: Option<Vec<f64>>) -> Surface {
        let n = rows.len();
        let points = rows
            .into_iter()
            .flatten()
            .map(|p| [p.x, p.y, p.z])
            .collect();
        let weights = weights.map(|w| {
            Net::new(n, 2, w.into_iter().flat_map(|w| [w, w]).collect::<Vec<_>>()).unwrap()
        });
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(u, v, Net::new(n, 2, points).unwrap(), weights).unwrap(),
        ))
    }

    /// The net over `u` in `[0, 1]` with rows `row(1024 t, b)`, `v` straight across, `b` zero but
    /// for a plateau of one on `[35/128, 37/128]` with cubic smoothsteps 1/128 wide on both sides.
    fn plateau(row: impl Fn(f64, f64) -> [Point3; 2]) -> Surface {
        let at = [0.0, 34.0, 35.0, 37.0, 38.0, 128.0].map(|k| k / 128.0);
        let inner = [[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 0.0], [0.0, 0.0]];
        let mut poles = vec![(0.0, 0.0)];
        for (w, b) in at.windows(2).zip(inner) {
            let third = (w[1] - w[0]) / 3.0;
            poles.push((w[0] + third, b[0]));
            poles.push((w[1] - third, b[1]));
        }
        poles.push((1.0, 0.0));
        let mut knots = vec![0.0; 4];
        knots.extend(at[1..5].iter().flat_map(|&k| [k, k]));
        knots.extend([1.0; 4]);
        let net = poles
            .iter()
            .flat_map(|&(t, b)| row(1024.0 * t, b))
            .map(|p| [p.x, p.y, p.z])
            .collect();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(
                KnotVector::new(3, knots).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(poles.len(), 2, net).unwrap(),
                None,
            )
            .unwrap(),
        ))
    }

    /// Row PF6877, t2's control (1254I): a straight rim whose wedge is square at every
    /// sixteenth and 45 degrees between two of them is not one pair of offsets' to run on; the
    /// same rim with a wall square all along it is, a wall leaning all along it is not.
    #[test]
    fn a_wedge_that_turns_between_stations_is_not_squarely_swept() {
        let wall = plateau(|x, _| [Point3::new(x, 0.0, 0.0), Point3::new(x, 0.0, 1.0)]);
        let turning = plateau(|x, b| [Point3::new(x, 0.0, 0.0), Point3::new(x, 1.0, b)]);
        let floor = plateau(|x, _| [Point3::new(x, 0.0, 0.0), Point3::new(x, 1.0, 0.0)]);
        let leaning = plateau(|x, _| [Point3::new(x, 0.0, 0.0), Point3::new(x, 1.0, 0.1)]);
        let cos = |t: f64| {
            let n = turning.normal_over(Extent2d::from_intervals(
                Extent1d::new(t, t).unwrap(),
                Extent1d::new(0.0, 0.0).unwrap(),
            ));
            let n = n.unwrap();
            (n.y / length(n)).hi.abs()
        };
        for k in 0..=16 {
            assert!(cos(f64::from(k) / 16.0) < 1e-12, "station {k}");
        }
        assert!((cos(36.0 / 128.0) - 0.5_f64.sqrt()).abs() < 1e-9);
        for (what, face, want) in [
            ("turning", &turning, false),
            ("floor", &floor, true),
            ("leaning", &leaning, false),
        ] {
            both_orders(what, face, &wall, want);
        }
    }

    /// Row PF6877, t2's control (1257N): rulings within 2e-7 of one another inside the domain,
    /// a C1 quadratic from t .999 on, lean 0.056 at t 1.75. The box inside passes, the longer
    /// one does not.
    #[test]
    fn a_wall_that_leans_past_its_end_is_not_square_there() {
        let line = |t: f64| 10.0 * t;
        // the quadratic's poles: b is 0, 0, 0 and 0, 0, 1e-7 over the two pieces
        let at = [0.0, 0.4995, 0.9995, 1.0];
        let b = [0.0, 0.0, 0.0, 1e-7];
        let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.999, 1.0, 1.0, 1.0]).unwrap();
        let rows = |far: &dyn Fn(f64, f64) -> Point3| -> Vec<[Point3; 2]> {
            at.iter()
                .zip(b)
                .map(|(&t, b)| [Point3::new(line(t), 0.0, 0.0), far(line(t), b)])
                .collect()
        };
        let floor = net(knots(), rows(&|x, _| Point3::new(x, 1.0, 0.0)), None);
        let bent = net(knots(), rows(&|x, b| Point3::new(x, 2.0 * b, 2.0)), None);
        let straight = net(knots(), rows(&|x, _| Point3::new(x, 0.0, 2.0)), None);
        let inside = [[0.0, 1.0]; 2];
        assert!(square_over([&floor, &bent], [inside; 2], 1.0, 5e-6));
        both_orders("bent", &floor, &bent, false);
        both_orders("straight", &floor, &straight, true);
    }

    /// The nets of a slot's end, its half circle in two rational arcs, stood any way round: the
    /// rulings differ by rounding there, and the longer box is square all the same. A half circle
    /// whose floor leans is not.
    #[test]
    fn a_half_circle_stood_any_way_round_is_square_past_its_ends() {
        let c = 0.5_f64.sqrt();
        let arc = [
            (0.9, 0.0, 1.0),
            (0.9, 0.9, c),
            (0.0, 0.9, 1.0),
            (-0.9, 0.9, c),
            (-0.9, 0.0, 1.0),
        ];
        let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
        let flat = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        for (a, b) in [(0.0_f64, 0.0_f64), (0.35, 0.6), (2.1, -1.2)] {
            let (z, x) = (
                Vec3::new(
                    fmath::sin(b) * fmath::cos(a),
                    fmath::sin(b) * fmath::sin(a),
                    fmath::cos(b),
                ),
                Vec3::new(
                    fmath::cos(b) * fmath::cos(a),
                    fmath::cos(b) * fmath::sin(a),
                    -fmath::sin(b),
                ),
            );
            let y = z.cross(x);
            let at = |p: f64, q: f64, h: f64| Point3::new(3.0, -7.0, 11.0) + x * p + y * q + z * h;
            let wall = net(
                knots(),
                arc.iter()
                    .map(|&(p, q, _)| [at(p, q, 0.0), at(p, q, 10.0)])
                    .collect(),
                Some(arc.iter().map(|x| x.2).collect()),
            );
            let floor = |lean: f64| {
                net(
                    flat(),
                    vec![
                        [at(-10.0, -10.0, 0.0), at(-10.0, 10.0, 0.0)],
                        [at(10.0, -10.0, lean), at(10.0, 10.0, lean)],
                    ],
                    None,
                )
            };
            both_orders(&format!("half circle {a} {b}"), &floor(0.0), &wall, true);
            both_orders("half circle, floor leaning", &floor(1e-3), &wall, false);
        }
    }

    /// A span's cells, the feet predicted at its end from its start, and the feet at both.
    type Stepped = ([Extent2d; 2], [Point2; 2], [[Point2; 2]; 2]);

    /// The span of a unit chamfer between `floor` and `wall` along `spine` from `a` to `b`, the
    /// feet predicted at `b` from `a`, and the feet at both; `None` where the step is too long to
    /// certify.
    fn span(
        [floor, wall]: [(Surface, Side); 2],
        spine: Curve,
        [a, b]: [f64; 2],
        seeds: [[Point2; 2]; 2],
    ) -> Option<Stepped> {
        let [at_a, at_b] = seeds;
        let support = |(s, side): (Surface, Side), uv: Point2| {
            Support::new(Arc::new(s), side, crate::closed::constant2(uv).unwrap())
        };
        let blend = Blend::new(
            [support(floor, at_a[0]), support(wall, at_a[1])],
            spine,
            Size::Offsets([Length::from_mm(1.0); 2]),
            Section::Chord,
        )
        .unwrap();
        let knot = |t: f64, seed: [Point2; 2], side: Approach| {
            let s = blend.station_from(t, seed).unwrap();
            blend.rail_knot(&s, side).unwrap()
        };
        let (from, to) = (
            knot(a, at_a, Approach::Above),
            knot(b, at_b, Approach::Below),
        );
        let cells = blend.rail_span(&from, &to).ok()?.cells();
        Some((cells, from.ahead(b - a), [from.near().uv, to.near().uv]))
    }

    const WIDE: [[f64; 2]; 2] = [[-100.0, 100.0]; 2];

    /// Row PF6877, t2's control (1262W): along a straight spine run at `1.5 + 0.4 s + 0.4 s^3` the
    /// feet predicted from its start fall short of the ones found, so a clip on the prediction
    /// does not hold the run in the box.
    #[test]
    fn a_step_predicted_inside_that_ends_outside_is_not_inside() {
        let flat = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rows = |far: Vec3| {
            [0.0, 10.0]
                .map(|x| [Point3::new(x, 0.0, 0.0), Point3::new(x, 0.0, 0.0) + far])
                .to_vec()
        };
        let floor = net(flat(), rows(Vec3::Y), None);
        let wall = net(flat(), rows(Vec3::Z), None);
        let cubic = KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
        let poles = [1.5, 1.5 + 0.4 / 3.0, 1.5 + 0.8 / 3.0, 2.3]
            .map(|u| [10.0 * u, 0.0, 0.0])
            .to_vec();
        let spine = Curve::Nurbs(Arc::new(NurbsCurve::new(cubic, poles, None).unwrap()));
        // a quarter of the way in, past which the whole step's certificate is not asked
        let u = |s: f64| 1.5 + 0.4 * s + 0.4 * s * s * s;
        let (a, b) = (0.5, 0.75);
        let seeds = [a, b].map(|s| [Point2::new(u(s), 1.0); 2]);
        let (cells, ahead, ends) = span(
            [(floor, Side::Front), (wall, Side::Back)],
            spine,
            [a, b],
            seeds,
        )
        .unwrap();
        let limit = 0.5 * (ahead[0].x + ends[1][0].x);
        assert!(
            ahead[0].x < limit && limit < ends[1][0].x,
            "{ahead:?} {ends:?}"
        );
        let boxed = |hi: f64| [[[-1.0, hi], [-1.0, 2.0]], WIDE];
        assert!(!inside([cells], boxed(limit)));
        assert!(inside([cells], boxed(ends[1][0].x + 0.15)), "{cells:?}");
        // the same on the other support
        let [f, w] = boxed(limit);
        assert!(!inside([cells], [w, f]));
    }

    /// [`carried_past`] of `s` by 30, beside a wall at a right angle, with no budget to run out of.
    fn carried(s: &Surface, pair: bool) -> Option<CarriedPast> {
        let mut budget = Budget::unlimited();
        carried_past(s, 30.0, pair, (5.0, 1.0, 1e-5), &mut budget, &Stop::new()).unwrap()
    }

    /// A net of straight rulings from `rows`, each way round and with its two axes turned.
    fn ways(rows: Vec<[Point3; 2]>, weights: Option<Vec<f64>>) -> [Surface; 3] {
        let degree = rows.len() - 1;
        let u = KnotVector::new(
            degree,
            [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat(),
        );
        let s = net(u.unwrap(), rows, weights);
        let Surface::Nurbs(n) = &s else {
            panic!("a net")
        };
        let turned = |x| Surface::Nurbs(Arc::new(n.reversed(x)));
        let (a, b) = (turned(ParamAxis::U), turned(ParamAxis::V));
        [s, a, b]
    }

    /// How far `x` is carried past each side of `s`, in shares of its size there.
    fn reach(s: &Surface, x: &CarriedPast) -> [[f64; 2]; 2] {
        let Surface::Nurbs(n) = s else {
            panic!("a net")
        };
        let d = n.domain();
        let (lo, hi) = (d.min(), d.max());
        let past =
            |[a, b]: [f64; 2], lo: f64, hi: f64| [(lo - a) / (hi - lo), (b - hi) / (hi - lo)];
        let [u, v] = x.run;
        [past(u, lo.x, hi.x), past(v, lo.y, hi.y)]
    }

    fn flat_wall(end: f64, lift: f64) -> Vec<[Point3; 2]> {
        vec![
            [Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 5.0, 0.0)],
            [
                Point3::new(20.0, 2.5 - end, 0.0),
                Point3::new(20.0, 2.5 + end, lift),
            ],
        ]
    }

    /// Row PF13931: what each wall is proved to be past its sides, and that it is carried on as
    /// far as asked: 30 over a wall 20 by 5.
    #[test]
    fn a_wall_is_carried_on_by_what_is_proved_of_it() {
        let arc = || {
            vec![
                [Point3::new(9.0, 0.0, 0.0), Point3::new(9.0, 0.0, 10.0)],
                [Point3::new(9.0, 9.0, 0.0), Point3::new(9.0, 9.0, 10.0)],
                [Point3::new(0.0, 9.0, 0.0), Point3::new(0.0, 9.0, 10.0)],
            ]
        };
        for s in ways(flat_wall(2.5, 0.0), None) {
            let got = carried(&s, true).unwrap();
            assert!(got.keeps == Keeps::Normal, "{got:?}");
            let [u, v] = reach(&s, &got);
            assert!(
                u.iter().all(|x| *x >= 1.5) && v.iter().all(|x| *x >= 6.0),
                "{got:?}"
            );
        }
        for s in ways(arc(), Some(vec![1.0, 0.5_f64.sqrt(), 1.0])) {
            let got = carried(&s, false).unwrap();
            assert_eq!(got.keeps, Keeps::Along, "{got:?}");
            let [u, v] = reach(&s, &got);
            assert!(
                u.iter().all(|x| *x > 0.0) && v.iter().all(|x| *x >= 3.0),
                "{got:?}"
            );
            // for a size right at one wedge alone, nothing: its radius is not read
            assert!(carried(&s, true).is_none());
        }
        for s in ways(flat_wall(2.5, 0.01), None) {
            assert!(carried(&s, true).is_none());
            let got = carried(&s, false).unwrap();
            assert_eq!(got.keeps, Keeps::Side, "{got:?}");
        }
    }

    /// A flat wall turned so that no pole lies in its plane to the last bit, on a run forty times as
    /// long as it is wide beside a wall at a flat angle: still a plane.
    #[test]
    fn a_narrow_flat_wall_is_a_plane_far_past_its_sides() {
        let turned = |[x, y]: [f64; 2]| {
            let (s, c) = fmath::sin_cos(0.7);
            let (t, d) = fmath::sin_cos(0.3);
            Point3::new(
                c * x - s * y + 31.7,
                d * (s * x + c * y),
                t * (s * x + c * y) - 9.1,
            )
        };
        let wall = |x: f64, out: f64| [turned([x, -out]), turned([x, 5.0])];
        for s in ways(vec![wall(0.0, 0.0), wall(15.5, 8.7)], None) {
            let mut budget = Budget::unlimited();
            let sizes = (113.0, fmath::sin(0.26), 1e-5);
            let got = carried_past(&s, 200.0, true, sizes, &mut budget, &Stop::new());
            assert!(got.unwrap().is_some_and(|x| x.keeps == Keeps::Normal));
        }
    }

    /// The growth of a basis past its domain bounds the sum of its functions' sizes there, and that
    /// of its derivative's: the sums of one quadratic span, written out.
    #[test]
    fn a_basis_grows_past_its_domain_by_no_more_than_its_bound() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        for t in [1.5_f64, 4.0, 40.0] {
            let r = t - 1.0;
            let (sum, rate) = (r * r + 2.0 * t * r + t * t, r + t);
            for range in [[0.0, t], [1.0 - t, 1.0]] {
                let [own, lower] = [0, 1].map(|k| growth(&knots, range, k).unwrap());
                assert!(own >= sum && own <= sum * (1.0 + 1e-12), "{own} {sum}");
                assert!(
                    lower >= rate && lower <= rate * (1.0 + 1e-12),
                    "{lower} {rate}"
                );
            }
        }
    }

    /// A flat wall that narrows to a point 5 past its end goes on at its other sides alone: no side
    /// it is carried past holds the point.
    #[test]
    fn a_wall_is_not_carried_past_the_point_it_narrows_to() {
        for s in ways(flat_wall(0.5, 0.0), None) {
            let got = carried(&s, true).unwrap();
            assert!(got.keeps == Keeps::Normal, "{got:?}");
            let [[a, b], _] = reach(&s, &got);
            assert!(a.min(b) == 0.0 && a.max(b) >= 1.5, "{got:?}");
        }
    }

    /// A ripple a hundredth high in a wall is no plane, whatever its corners say.
    #[test]
    fn a_rippled_wall_is_no_plane() {
        let s = plateau(|x, b| [Point3::new(x, 0.0, 0.01 * b), Point3::new(x, 5.0, 0.0)]);
        let got = carried(&s, true);
        assert!(got.is_none(), "{got:?}");
    }

    /// Two planes, or nets proved planes, are one wedge wherever a run goes. Beside a cylinder none is
    /// claimed, square to the plane or not, nor beside a net nothing is proved of.
    #[test]
    fn only_planes_are_proved_one_wedge() {
        let world = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let plane = Surface::Plane(scx_surface::Plane::new(world));
        let round = Surface::Cylinder(
            scx_surface::Cylinder::new(world, Length::from_mm(9.0), Sense::Forward).unwrap(),
        );
        let [flat, ..] = ways(flat_wall(2.5, 0.0), None);
        let [twisted, ..] = ways(flat_wall(2.5, 0.01), None);
        let one = |a: &Surface, b: &Surface| {
            let past = [a, b].map(|s| carried(s, false));
            let there = one_wedge([a, b], past);
            assert_eq!(there, one_wedge([b, a], [past[1], past[0]]));
            there
        };
        assert!(one(&plane, &plane) && one(&plane, &flat) && one(&flat, &flat));
        for other in [&round, &twisted] {
            assert!(!one(&plane, other) && !one(&flat, other) && !one(other, other));
        }
        assert!(!one_wedge([&plane, &flat], [None; 2]));
    }

    /// A stop set while the weights or the pieces of a box are read ends the read before the next one:
    /// each is paid for and asked for alone.
    #[test]
    fn a_stop_in_the_middle_ends_each_walk_there() {
        let bow = vec![
            [Point3::new(9.0, 0.0, 0.0), Point3::new(9.0, 0.0, 10.0)],
            [Point3::new(9.0, 9.0, 0.0), Point3::new(9.0, 9.0, 10.0)],
            [Point3::new(0.0, 9.0, 0.0), Point3::new(0.0, 9.0, 10.0)],
        ];
        let [s, ..] = ways(bow, Some(vec![1.0, 0.5_f64.sqrt(), 1.0]));
        let Surface::Nurbs(net) = &s else {
            panic!("a net")
        };
        let d = net.domain();
        let own = [[d.min().x, d.max().x], [d.min().y, d.max().y]];
        for last in [1, 37, PIECES] {
            let mut asked = 0;
            let got = Swept::of(net, own, &mut || {
                asked += 1;
                if asked == last { Err(()) } else { Ok(()) }
            });
            assert!(got.is_err() && asked == last, "{asked} of {last}");
        }
        let mut asked = 0;
        let all = Swept::of(net, own, &mut || {
            asked += 1;
            Ok::<(), ()>(())
        });
        assert!(all.unwrap().is_some() && asked == PIECES, "{asked}");

        let (stop, mut budget, mut read) = (Stop::new(), Budget::unlimited(), 0);
        let got = in_pieces([[0.0, 1.0]; 2], &mut budget, &stop, &mut |_| {
            read += 1;
            if read == 37 {
                stop.set();
            }
            false
        });
        assert!(matches!(got, Err(Halted::Stopped)), "{got:?}");
        assert_eq!((read, budget.used()), (37, 37));
    }

    /// The proofs take the work they count and not a step more: with all of it they answer, with
    /// one less they end as spent, and a stop ends them before the first pole is read.
    #[test]
    fn a_wall_is_proved_on_its_exact_grant() {
        let bow = || {
            vec![
                [Point3::new(9.0, 0.0, 0.0), Point3::new(9.0, 0.0, 10.0)],
                [Point3::new(9.0, 9.0, 0.0), Point3::new(9.0, 9.0, 10.0)],
                [Point3::new(0.0, 9.0, 0.0), Point3::new(0.0, 9.0, 10.0)],
            ]
        };
        for (rows, weights, pair) in [
            (flat_wall(2.5, 0.0), None, true),
            (flat_wall(2.5, 0.01), None, true),
            (flat_wall(2.5, 0.01), None, false),
            // its weights are read in pieces
            (bow(), Some(vec![1.0, 0.5_f64.sqrt(), 1.0]), false),
        ] {
            let [s, ..] = ways(rows, weights);
            let ask = |budget: &mut Budget, stop: &Stop| {
                carried_past(&s, 30.0, pair, (5.0, 1.0, 1e-5), budget, stop)
            };
            let mut all = Budget::unlimited();
            let want = ask(&mut all, &Stop::new()).unwrap().map(|x| x.run);
            let took = all.used();
            assert!(took > 0);
            let got = ask(&mut Budget::new(took), &Stop::new()).unwrap();
            assert_eq!(got.map(|x| x.run), want);
            for short in [0, took / 2, took - 1] {
                let got = ask(&mut Budget::new(short), &Stop::new());
                assert!(
                    matches!(got, Err(Halted::Exhausted(_))),
                    "{short} of {took}: {got:?}"
                );
            }
            let stop = Stop::new();
            stop.set();
            let mut none = Budget::unlimited();
            assert!(matches!(ask(&mut none, &stop), Err(Halted::Stopped)));
            assert_eq!(none.used(), 0);
        }
    }

    /// Row PF6877 (t2 1262W): a rail that leaves the box between two stations inside it.
    #[test]
    fn a_run_that_bulges_out_between_its_stations_is_not_inside() {
        let flat = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let floor = net(
            flat(),
            [-10.0, 10.0]
                .map(|x| [Point3::new(x, 0.0, 0.0), Point3::new(x, 10.0, 0.0)])
                .to_vec(),
            None,
        );
        let mm = Length::from_mm;
        // turned, so that the top is not at a quarter turn, where two pieces of the circle meet
        let turn = 0.3_f64;
        let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
        let world = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let wall =
            Surface::Cylinder(scx_surface::Cylinder::new(world, mm(5.0), Sense::Forward).unwrap());
        let spine = Curve::Circle(scx_curve::Circle::new(world, mm(5.0), Sense::Forward).unwrap());
        // the circle runs by the angle, the cylinder by its quarter arcs' parameter
        // (`scx_curve::arcs`), here on the first
        let (quarter, eighth) = (2.5 * std::f64::consts::PI, std::f64::consts::FRAC_PI_4);
        let k = 2.0 * fmath::tan(0.5 * eighth) / quarter;
        let top = std::f64::consts::FRAC_PI_2 - turn;
        let at = |t: f64| {
            let (c, s) = (fmath::cos(t + turn), fmath::sin(t + turn));
            let u = 0.5 * quarter + fmath::tan(0.5 * (t - eighth)) / k;
            [
                Point2::new((10.0 + 4.0 * c) / 20.0, 0.4 * s),
                Point2::new(u, 1.0),
            ]
        };
        // the longest step about the top that is certified, halved as the march halves one
        let (cells, _, ends) = [0.1, 0.05, 0.025, 0.0125]
            .into_iter()
            .find_map(|h| {
                let (a, b) = (top - h, top + h);
                span(
                    [(floor.clone(), Side::Front), (wall.clone(), Side::Back)],
                    spine.clone(),
                    [a, b],
                    [at(a), at(b)],
                )
            })
            .unwrap();
        // the rail's top, between the ends, is at v 0.4
        let end = ends[0][0].y.max(ends[1][0].y);
        assert!(end < 0.4 - 1e-6, "{ends:?}");
        let limit = 0.5 * (end + 0.4);
        let boxed = |hi: f64| [[[-1.0, 2.0], [-1.0, hi]], WIDE];
        assert!(!inside([cells], boxed(limit)));
        assert!(inside([cells], boxed(0.45)), "{cells:?}");
    }
}
