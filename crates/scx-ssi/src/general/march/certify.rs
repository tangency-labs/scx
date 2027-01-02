// Written for solidcorex. Apache-2.0.
//! A branch's spans, proved (research 73 §4.8, row SM8): each span's residual on each
//! surface by an enclosure of the composition, and its distance to the intersection by a
//! parametric Krawczyk test; a span either test refuses is split at its middle, below the
//! resolution [`SsiError::Uncertified`] (the march's module docs, "The answer").

use core::convert::Infallible;

use scx_num::jet::SurfaceJet;
use scx_nurbs_surface::ParamAxis;

use super::super::traced::{Away, CurveBound, Definitions, Reading};
use super::super::{rims, sampled};
use super::{
    Approach, Arc, Budget, Certificate, Corr, Curve2, CutAt, Eval, Fix, Hermite, Ivl, Length,
    March, OnSurface, Point2, Point3, SsiError, State, Vec2, Vec3, Vert, coord, frame, gamma, iv,
    node_reach, set_coord, solve4, span_length, up,
};
use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_algo::krawczyk::{Invert, krawczyk_region};
use scx_num::budget::Stop;
use scx_nurbs_surface::{About, Expansion, Net, NurbsSurface};

/// A span's residual on each surface may be at most this many coincidences.
pub(super) const RESIDUAL: f64 = 1.0;

/// A span's distance to the intersection may be at most this many coincidences.
pub(super) const DISTANCE: f64 = 4.0;

/// From this many splits, a span keeps the looser bound it has: the Krawczyk test's, or
/// its distance to a node (module docs), or one looser than the caller's aim. Only a caller's
/// need ([`March::need`]) splits a span on past it.
const NODE_DEPTH: u32 = 6;

/// The work [`March::certify`] spends on `spans` spans that each split to [`NODE_DEPTH`],
/// where a span keeps the looser bound it has: a span's subspans are tested once at every
/// depth to it (`2^(D + 1) - 1` units) and each split solves one vertex (`2^D - 1`), and
/// each pass costs one unit (`D + 2` passes). The share a caller gives the proof of a run
/// it will otherwise write another way (`march::through`, PF5322); a span still unproved at
/// that depth splits on while the units the caller adds last.
pub(super) const fn refine_work(spans: u64) -> u64 {
    let leaves = 1_u64 << NODE_DEPTH;
    spans
        .saturating_mul(3 * leaves - 2)
        .saturating_add(NODE_DEPTH as u64 + 2)
}

/// The splits past [`NODE_DEPTH`] that [`March::certify`] may make on `spans` spans for the
/// caller's need ([`March::need`]), and the work they cost: a split solves one vertex and
/// tests two spans, each pass past that depth costs one unit, and the least bound the run can
/// have reads each vertex once ([`March::least`]). As much again as the splits
/// to [`NODE_DEPTH`]: at a near-tangent place a few spans of a thousand need them (#1968: 11 of
/// 1,428). Counted apart from the budget, so a run whose splits do not help keeps the bounds it has.
pub(super) const fn deep_work(spans: u64) -> (u64, u64) {
    let splits = spans.saturating_mul(1 << NODE_DEPTH);
    (
        splits,
        splits
            .saturating_mul(4)
            .saturating_add(MAX_DEPTH as u64 + 1),
    )
}

/// A split past [`NODE_DEPTH`] for the caller's need goes on only while it gains: a span whose
/// bound is more than this share of its parent's is bounded by what no split shrinks (its
/// vertices' own errors over the crossing angle), and keeps it.
const GAIN: f64 = 0.9;

/// No span is split more often than this (the resolution stops it first on any sane
/// curve).
const MAX_DEPTH: u32 = 60;

/// A knot line where a surface's first partials differ across it by more than this part of
/// their size is a turn of the curve (`March::sided`); a smaller difference is rounding.
const JUMP: f64 = 1e-9;

/// One surface's NURBS form over an extent, for the enclosures ([`nurbs`]).
pub(super) struct Form {
    pub(super) n: Arc<NurbsSurface<3>>,
    /// How far the surface may be from `n` at one parameter: nought but for a closed net laid out
    /// over copies whose knots or cuts round.
    pub(super) gap: f64,
    /// Where alone it may be so, where one direction's cuts are all that is apart; else anywhere.
    pub(super) apart: Option<Apart>,
    /// Whether arcs may be held by `n`'s partials: not where a knot of the copies rounded, which
    /// moves a crease past a point beside it.
    pub(super) exact: bool,
    /// The same, joined by the other row at each cut, where the two differ.
    pub(super) above: Option<Above>,
    /// The cuts inside the extent whose two rows are apart ([`Torn`]).
    pub(super) torn: Vec<Torn>,
    /// The ends of the extent `n` is carried on over ([`Strip`]).
    pub(super) strips: Vec<Strip>,
    /// How far `gap` grows past the surface's open ends, one for each open direction; none without a
    /// gap ([`PastEnd`]).
    pub(super) past: Vec<PastEnd>,
}

impl Form {
    /// `n` as the surface itself.
    fn of(n: Arc<NurbsSurface<3>>) -> Self {
        Self {
            n,
            gap: 0.0,
            apart: None,
            exact: true,
            above: None,
            torn: Vec::new(),
            strips: Vec::new(),
            past: Vec::new(),
        }
    }
}

/// The end of an extent past a crease by no more than the enclosure of a loop along that crease
/// rounds outward by ([`beside`]; a face's box is its loops' enclosures). Read as a span of its own
/// it would be too short to march; the net ends at the crease instead, its end piece carried on.
/// The surface turns there and the piece does not, but both are continuous and meet on the crease,
/// so how far apart they come is a gap as another.
pub(super) struct Strip {
    axis: usize,
    /// From the crease to the extent's end, or from its start to the crease.
    on: Ivl,
    /// Whether the crease is its lower end.
    from_crease: bool,
    /// The most the surface is from the carried piece over it, across a direction with an open end no
    /// further than `held`.
    pub(super) off: f64,
    held: Option<Ivl>,
}

impl Strip {
    /// Whether the box `uv` reaches past the crease, the extent's very end included: on the crease
    /// alone the surface and the piece are one.
    pub(super) fn meets(&self, uv: [Ivl; 2]) -> bool {
        // Met where a bound is no number.
        uv.get(self.axis).is_none_or(|t| {
            if self.from_crease {
                !(t.hi <= self.on.lo || self.on.hi < t.lo)
            } else {
                !(t.hi < self.on.lo || self.on.hi <= t.lo)
            }
        })
    }

    /// The most the surface is from the form over the part of the box `uv` in the strip: without bound
    /// where the box passes [`Self::held`].
    pub(super) fn off_over(&self, uv: [Ivl; 2]) -> f64 {
        let across = uv.get(1 - self.axis);
        let holds = match (self.held, across) {
            (None, _) => true,
            (Some(h), Some(t)) => h.lo <= t.lo && t.hi <= h.hi,
            (Some(_), None) => false,
        };
        if holds { self.off } else { f64::INFINITY }
    }

    /// The strip `on` across `axis`, where `n` is carried on over it in place of `whole`: from the
    /// crease each point moves at most its own partial's length times the way.
    fn new(
        [whole, n]: [&NurbsSurface<3>; 2],
        axis: ParamAxis,
        (on, from_crease): (Ivl, bool),
        e: &scx_num::extent2d::Extent2d,
    ) -> Option<Self> {
        let across = |other: ParamAxis, x: scx_num::extent1d::Extent1d| {
            let (a, b) = n.knot_vector(other).ends();
            // Past an open end by a little too: a span's widened box may be.
            let room = (b - a) / 64.0;
            let all = Ivl::new(a - room, b + room);
            // Every copy of a direction with a period has the same partials.
            match n.period(other) {
                Some(_) => Ivl::new(a, b),
                None => all.hull(Ivl::new(x.min(), x.max())),
            }
        };
        let (at, uv) = match axis {
            ParamAxis::U => (0, [on, across(ParamAxis::V, e.y_interval())]),
            ParamAxis::V => (1, [across(ParamAxis::U, e.x_interval()), on]),
        };
        let (other, held) = match axis {
            ParamAxis::U => (ParamAxis::V, uv[1]),
            ParamAxis::V => (ParamAxis::U, uv[0]),
        };
        let speed = |n: &NurbsSurface<3>| {
            let j = jets::<1>(n, uv, 0)?;
            let d = part(&j, 1 - at, at)?;
            let l = d.norm().hi;
            l.is_finite().then_some(l)
        };
        Some(Self {
            axis: at,
            on,
            from_crease,
            off: up(up(on.hi - on.lo) * up(speed(whole)? + speed(n)?)),
            held: n.period(other).is_none().then_some(held),
        })
    }
}

/// A cut inside an extent whose two rows lie apart at all, on the axis `axis` at `at`: the surface
/// jumps there. A bound on the step says how near the surface is to a net joined over it, but gives
/// no crossing: a curve may pass through the step, where each join meets it. So a crossing is proved
/// on one side or the other, where the surface is continuous and a bound serves
/// ([`March::up_to_torn`]).
pub(super) struct Torn {
    axis: usize,
    at: f64,
}

impl Torn {
    /// The cuts of `n` across `axis` inside `(lo, hi)`, where its two rows are apart; `None` where
    /// they cannot be told.
    fn within(n: &NurbsSurface<3>, axis: ParamAxis, [lo, hi]: [f64; 2]) -> Option<Vec<Self>> {
        let (a, b) = n.knot_vector(axis).ends();
        if n.period(axis).is_none() || (a <= lo && hi <= b) || n.cut_gap(axis) == Some(0.0) {
            return Some(Vec::new());
        }
        let axis_of = match axis {
            ParamAxis::U => 0,
            ParamAxis::V => 1,
        };
        let cuts = n.knot_lines(axis, lo, hi)?.filter(|l| l.own == b);
        Some(
            cuts.map(|l| Self {
                axis: axis_of,
                at: l.at,
            })
            .collect(),
        )
    }

    /// Whether the box `uv` meets the cut, or comes within the parameters' rounding of it.
    pub(super) fn meets(&self, uv: [Ivl; 2]) -> bool {
        // Met where a bound is no number.
        uv.get(self.axis).is_none_or(|t| {
            let near = beside(*t);
            !(t.hi + near < self.at || self.at < t.lo - near)
        })
    }
}

/// Whether the curve `p` on `s` over the extent `e` meets a cut there whose two rows are apart
/// ([`Torn`]), as far as its control points tell.
pub(in crate::general) fn over_torn(
    s: &scx_surface::Surface,
    e: &scx_num::extent2d::Extent2d,
    p: &Curve2,
) -> bool {
    let scx_surface::Surface::Nurbs(n) = s else {
        return false;
    };
    let (u, v) = (e.x_interval(), e.y_interval());
    let cuts = [(ParamAxis::U, u), (ParamAxis::V, v)]
        .map(|(axis, x)| Torn::within(n, axis, [x.min(), x.max()]));
    if cuts.iter().all(|c| c.as_ref().is_some_and(Vec::is_empty)) {
        return false;
    }
    let Curve2::Nurbs(c) = p else {
        return true;
    };
    let over = (c.points().iter())
        .map(|&[x, y]| [iv(x), iv(y)])
        .reduce(|[u, v], [x, y]| [u.hull(x), v.hull(y)]);
    over.is_none_or(|uv| {
        (cuts.iter()).any(|c| c.as_ref().is_none_or(|c| c.iter().any(|t| t.meets(uv))))
    })
}

/// How far from a line of a joined net a parameter of `t` may be told on its wrong side: the
/// rounding of the line, moved by whole periods, and of the parameter ([`radius`]'s).
fn beside(t: Ivl) -> f64 {
    4.0 * f64::EPSILON * (1.0 + t.mag())
}

/// A closed net laid out over copies whose cuts' two rows lie apart, each cut keeping the row above
/// it, where [`Form::n`] keeps the one below. Either is one continuous surface, as near the net's
/// own; but beside a cut each is the surface on one side and the gap off it on the other, where the
/// gap would count twice. A march is proved on one of the two from end to end, the one that is the
/// surface where a seed is nearest a cut ([`Above::nearest`]).
pub(super) struct Above {
    pub(super) n: Arc<NurbsSurface<3>>,
    pub(super) apart: Apart,
}

/// The spans of a net joined at its cuts whose end row is the other side's: the joined net is the
/// surface itself but over these, as a row moves the points of its first span alone.
#[derive(Clone, Copy)]
pub(super) struct Apart {
    /// The direction with the cuts, where one of them is, and how far apart they lie.
    axis: usize,
    cut: f64,
    period: f64,
    /// The span beside a cut, from it.
    span: [f64; 2],
}

impl Apart {
    /// Whether the box `uv` meets one of the spans, their ends among them, or comes within the
    /// parameters' rounding of one: a row put in moves the points from the cut on.
    pub(super) fn meets(&self, uv: [Ivl; 2]) -> bool {
        let Some(t) = uv.get(self.axis) else {
            return true;
        };
        let near = beside(*t);
        let [a, b] = self.span;
        let first = ((t.lo - self.cut - near - b) / self.period).ceil();
        let last = ((t.hi - self.cut + near - a) / self.period).floor();
        // Met where a bound is no number.
        first.partial_cmp(&last) != Some(core::cmp::Ordering::Greater)
    }
}

impl Above {
    /// Whether the one of `at` nearest a cut is above it; not where there is none.
    pub(super) fn nearest(&self, at: impl Iterator<Item = Point2>) -> bool {
        at.map(|uv| {
            let x = if self.apart.axis == 0 { uv.x } else { uv.y };
            let turns = (x - self.apart.cut) / self.apart.period;
            let past = turns - turns.floor();
            (past.min(1.0 - past), past < 0.5)
        })
        .reduce(|a, b| if b.0 < a.0 { b } else { a })
        .is_some_and(|(_, above)| above)
    }
}

/// How a bound on the difference of two nets with the knots and the weights of one, held over its
/// domain, grows past the domain's ends along `axis`, an open direction: read once for a form
/// ([`Form::past`]), as its weights are scanned for it.
///
/// Past an end by `x` of the end span, a polynomial of degree `d` that is at most 1 over the span is
/// at most `T_d(1 + 2 x)`, `T_d` Chebyshev's, itself at most `(y + sqrt(y^2 - 1))^d` at `y`. With
/// weights the difference times both weights is one of twice the net's degree. Along `axis` a weight
/// is within `[1, r]` times one number over the domain, `r` the largest ratio within a row of the
/// net's weights, and so at least `(1 + r) / 2 - T_p (r - 1) / 2` past it.
pub(super) struct PastEnd {
    axis: usize,
    ends: (f64, f64),
    /// The first span's length and the last's, 0 where there is none.
    spans: [Ivl; 2],
    degree: usize,
    /// The ratio `r`, rounded up; infinite with a weight that is not above 0, `None` without weights.
    ratio: Option<f64>,
}

impl PastEnd {
    /// One for each open direction of `n`; `budget` pays for the weights read.
    fn each(n: &NurbsSurface<3>, budget: &mut Budget, stop: &Stop) -> Result<Vec<Self>, SsiError> {
        let mut out = Vec::new();
        for (at, axis) in [ParamAxis::U, ParamAxis::V].into_iter().enumerate() {
            if n.period(axis).is_some() {
                continue;
            }
            let kv = n.knot_vector(axis);
            let (a, b) = kv.ends();
            let first = kv.breakpoints_from(a).map(|k| k.0).find(|k| *k > a);
            let last = kv.breakpoints_down_from(b).map(|k| k.0).find(|k| *k < b);
            out.push(Self {
                axis: at,
                ends: (a, b),
                spans: [
                    first.map_or_else(|| iv(0.0), |k| iv(k).sub_ulp(iv(a))),
                    last.map_or_else(|| iv(0.0), |k| iv(b).sub_ulp(iv(k))),
                ],
                degree: kv.degree(),
                ratio: match n.weights() {
                    Some(w) => Some(Self::ratio(w, axis, budget, stop)?),
                    None => None,
                },
            });
        }
        Ok(out)
    }

    /// The largest ratio of two weights in one row of `w` along `axis`, rounded up.
    fn ratio(
        w: &Net<f64>,
        axis: ParamAxis,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, SsiError> {
        budget.charge((w.points().len() as u64).div_ceil(POINTS_A_UNIT))?;
        let (across, long) = match axis {
            ParamAxis::U => (w.ncols(), w.nrows()),
            ParamAxis::V => (w.nrows(), w.ncols()),
        };
        let mut r = 1.0_f64;
        for i in 0..across {
            stop.check()?;
            let row = (0..long).filter_map(|j| match axis {
                ParamAxis::U => w.points().get(j * w.ncols() + i),
                ParamAxis::V => w.points().get(i * w.ncols() + j),
            });
            let (lo, hi) = row.fold((f64::INFINITY, 0.0_f64), |(lo, hi), x| {
                (lo.min(*x), hi.max(*x))
            });
            r = r.max(iv(hi).div_ulp(iv(lo)).hi);
        }
        Ok(r)
    }

    /// What the bound is taken times over the box `uv`, rounded up: 1 inside the domain. `None` where
    /// it has no bound: a weight's lower end, rounded down, is not above 0.
    pub(super) fn grown(&self, uv: [Ivl; 2]) -> Option<f64> {
        let t = *uv.get(self.axis)?;
        let (a, b) = self.ends;
        if a <= t.lo && t.hi <= b {
            return Some(1.0);
        }
        let [first, last] = self.spans;
        let before = iv(a).sub_ulp(iv(t.lo)).div_ulp(first).hi;
        let after = iv(t.hi).sub_ulp(iv(b)).div_ulp(last).hi;
        let x = iv(before.max(after).max(0.0));
        let one = iv(1.0);
        // `y^2 - 1` is `4 x (1 + x)` at `y = 1 + 2 x`: no cancellation beside the end.
        let half = x.add_ulp(x.mul_ulp(one.add_ulp(x)).sqrt_ulp());
        let root = one.add_ulp(half.mul_ulp(iv(2.0)));
        let grow = (0..self.degree).fold(one, |g, _| g.mul_ulp(root));
        let Some(r) = self.ratio.map(iv) else {
            return Some(grow.hi).filter(|g| g.is_finite());
        };
        let least = (one.add_ulp(r)).sub_ulp(r.sub_ulp(one).mul_ulp(grow));
        let weight = least.mul_ulp(iv(0.5));
        if weight.lo <= 0.0 {
            return None;
        }
        let share = r.div_ulp(weight);
        let grown = grow.mul_ulp(grow).mul_ulp(share.mul_ulp(share));
        Some(grown.hi).filter(|g| g.is_finite())
    }
}

/// The most control points [`over_copies`] lays out, and how many a unit of the budget pays for.
const LAID_POINTS: u64 = 1 << 20;
const POINTS_A_UNIT: u64 = 64;

/// One surface's NURBS form over the extent `e`; `budget` pays for a net's copies.
///
/// # Errors
///
/// Only the budget's or the stop's.
pub(super) fn nurbs(
    s: &scx_surface::Surface,
    e: &scx_num::extent2d::Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Form>, SsiError> {
    match s {
        scx_surface::Surface::Nurbs(n) => over_copies(n, e, budget, stop),
        _ => Ok(s.to_nurbs(e).ok().map(|n| Form::of(Arc::new(n)))),
    }
}

/// `n` as a net whose own knots hold the extent `e` (row PF9189). The march reads a net's pieces by
/// its own knots, an end piece carried on past an extent that ends there; a closed net's extent may
/// lie on another copy of its period, or over its cut, where the piece carried on is not the
/// surface. There it is the net laid out over the copies the extent meets, in the same parameters,
/// the cuts between them knot lines like others, and cut down to the extent at the creases it ends
/// at or short of, so that its end pieces are carried on past those as at a net's own ends: `n`
/// itself where the extent is on its own knots. A crease inside the extent stays, but one its end
/// passes by a rounding alone ([`Strip`]).
///
/// `None`, so that nothing is shown over the extent, where the copies cannot be told or have no
/// bound ([`NurbsSurface::repeated`]), or are more points than [`LAID_POINTS`]: they are counted along
/// both directions, and paid for, before any is laid.
///
/// perf: the copies the extent meets, once a march, only for an extent off the net's own knots.
fn over_copies(
    n: &Arc<NurbsSurface<3>>,
    e: &scx_num::extent2d::Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Form>, SsiError> {
    let Some((points, met)) = copies_over(n, e) else {
        return Ok(None);
    };
    if met.is_empty() {
        return Ok(Some(Form::of(Arc::clone(n))));
    }
    if points > LAID_POINTS {
        return Ok(None);
    }
    budget.charge(points.div_ceil(POINTS_A_UNIT))?;
    stop.check()?;
    let Some(mut out) = laid_out(n, e, met) else {
        return Ok(None);
    };
    if out.gap > 0.0 {
        out.past = PastEnd::each(n, budget, stop)?;
    }
    Ok(Some(out))
}

/// The copies of a net an extent passes its ends into along one axis.
struct Copies {
    axis: ParamAxis,
    /// The extent along it, and the net's own ends.
    on: [f64; 2],
    ends: [f64; 2],
    period: f64,
    range: core::ops::RangeInclusive<i32>,
}

/// The copies of `n` over the extent `e`, by axis, and the control points they take laid out along
/// both; `None` where they cannot be told.
fn copies_over(n: &NurbsSurface<3>, e: &scx_num::extent2d::Extent2d) -> Option<(u64, Vec<Copies>)> {
    let ways = [
        (ParamAxis::U, e.x_interval()),
        (ParamAxis::V, e.y_interval()),
    ];
    let mut points = n.points().points().len() as u64;
    let mut met = Vec::new();
    for (axis, x) in ways {
        let (a, b) = n.knot_vector(axis).ends();
        let (lo, hi) = (x.min(), x.max());
        let Some(period) = n.period(axis).filter(|_| lo < a || b < hi) else {
            continue;
        };
        if !n.period_meets_knots(axis) {
            return None;
        }
        let of = n.copies_met(axis, lo, hi)?;
        let copies = i32::try_from(*of.start()).ok()?..=i32::try_from(*of.end()).ok()?;
        points = points.saturating_mul(copies.clone().count() as u64);
        met.push(Copies {
            axis,
            on: [lo, hi],
            ends: [a, b],
            period,
            range: copies,
        });
    }
    Some((points, met))
}

/// `n` laid out over the copies `met` of the extent `e` ([`over_copies`]).
fn laid_out(
    n: &Arc<NurbsSurface<3>>,
    e: &scx_num::extent2d::Extent2d,
    met: Vec<Copies>,
) -> Option<Form> {
    let mut out = Form::of(Arc::clone(n));
    for of in met {
        let Copies {
            axis,
            on: [lo, hi],
            ends: [a, b],
            period,
            range: copies,
        } = of;
        let long = out.n.repeated(axis, copies.clone())?;
        let [by_u, by_v] = long.slopes;
        let whole = [by_u, by_v, long.twist, long.shift, long.gap] == [0.0; 5];
        // The rows alone moved, and no weight of theirs: `gap` bounds the other join as well.
        let above = (long.gap > 0.0 && long.shift == 0.0 && out.n.cut_gap(axis) == Some(long.gap))
            .then(|| out.n.copies_about(axis, copies.clone(), *copies.end()))
            .flatten();
        let at = match axis {
            ParamAxis::U => 0,
            ParamAxis::V => 1,
        };
        out.torn.extend(Torn::within(n, axis, [lo, hi])?);
        // A knot of the degree's multiplicity is cut at as it is; the other axis keeps its period.
        let mut strips = Vec::new();
        let mut ended = |whole: NurbsSurface<3>| -> Option<Arc<NurbsSurface<3>>> {
            let kv = whole.knot_vector(axis);
            let (a, b) = kv.ends();
            let creases: Vec<f64> = (kv.breakpoints())
                .filter(|&(k, times)| k > a && k < b && times >= kv.degree())
                .map(|(k, _)| k)
                .collect();
            let from = (creases.iter().copied()).rfind(|&k| k <= lo + beside(iv(lo)));
            let to = (creases.iter().copied()).find(|&k| k >= hi - beside(iv(hi)));
            let mut net = whole.clone();
            if let Some(k) = from {
                net = net.split(axis, k).ok()?.1;
            }
            if let Some(k) = to {
                net = net.split(axis, k).ok()?.0;
            }
            let past = [
                from.filter(|&k| lo < k).map(|k| (Ivl::new(lo, k), false)),
                to.filter(|&k| k < hi).map(|k| (Ivl::new(k, hi), true)),
            ];
            for on in past.into_iter().flatten() {
                strips.push(Strip::new([&whole, &net], axis, on, e)?);
            }
            Some(Arc::new(net))
        };
        out.n = ended(long.surface)?;
        // One direction's cuts only: laid out along both, the net below serves.
        let lone = out.above.take().is_none();
        if whole {
            out.exact &= lone;
            out.strips.append(&mut strips);
            continue;
        }
        out.gap = up(out.gap + long.gap);
        let knots = n.knots(axis);
        let first = knots.iter().find(|&&k| k > a).map_or(period, |k| k - a);
        let last = (knots.iter().rev().find(|&&k| k < b)).map_or(period, |k| b - k);
        let apart = |span| Apart {
            axis: at,
            cut: a,
            period,
            span,
        };
        out.above = above
            .filter(|_| lone && out.exact)
            .and_then(&mut ended)
            .filter(|net| net.knots(axis) == out.n.knots(axis))
            .map(|n| Above {
                n,
                apart: apart([-last, 0.0]),
            });
        out.apart = out.above.as_ref().map(|_| apart([0.0, first]));
        out.exact &= out.above.is_some();
        // Either join's, the march being proved on one of them.
        out.strips.append(&mut strips);
    }
    Some(out)
}

/// The partials of `n` to order `N` over the box `uv`: inside the domain, over it with the
/// knot lines crossed at least `continuity` times differentiable
/// ([`NurbsSurface::partials_over`]); past the domain, on the end pieces continued (the
/// pieces a parameter outside the domain evaluates), the part inside cut at its knot lines
/// as inside ([`NurbsSurface::partials_over_continued`]); else `None`.
fn jets<const N: usize>(
    n: &NurbsSurface<3>,
    uv: [Ivl; 2],
    continuity: usize,
) -> Option<SurfaceJet<[Ivl; 3], N>> {
    n.partials_over_continued::<N>(uv, continuity, About::Middle)
        .ok()
}

/// The points and the first partials of `n` over the box `uv` ([`jets`]), as `[p, u, v]`,
/// every piece it meets.
pub(super) fn tangents(n: &NurbsSurface<3>, uv: [Ivl; 2]) -> Option<[Vec3<Ivl>; 3]> {
    let j = jets::<1>(n, uv, 0)?;
    Some([part(&j, 0, 0)?, part(&j, 1, 0)?, part(&j, 0, 1)?])
}

/// The first partials of `n` over the box `uv` ([`jets`]), every piece it meets.
pub(super) fn firsts(n: &NurbsSurface<3>, uv: [Ivl; 2]) -> Option<[Vec3<Ivl>; 2]> {
    let j = jets::<1>(n, uv, 0)?;
    Some([part(&j, 1, 0)?, part(&j, 0, 1)?])
}

/// The first and second partials of `n` over the box `uv` ([`jets`]), as
/// `[u, v, uu, uv, vv]`: `None` where its first partials jump in it.
pub(super) fn seconds(n: &NurbsSurface<3>, uv: [Ivl; 2]) -> Option<[Vec3<Ivl>; 5]> {
    let j = jets::<2>(n, uv, 1)?;
    Some([
        part(&j, 1, 0)?,
        part(&j, 0, 1)?,
        part(&j, 2, 0)?,
        part(&j, 1, 1)?,
        part(&j, 0, 2)?,
    ])
}

/// A piece of a surface about a point: its place and first partials there (`[p, u, v]`), and its
/// partials over a box (`[u, v, uu, uv, vv]`).
pub(super) type Piece1 = ([Vec3<Ivl>; 3], [Vec3<Ivl>; 5]);

/// `n` about the point `at` and over the box `uv`: as one where its first partials are
/// continuous there ([`seconds`]), else each piece the box meets ([`rough_pieces`]) by itself,
/// its polynomial continued over all of the box and to `at`. A full circle's net has double
/// knots at its quarters, where the surface is smooth and its homogeneous form is not.
pub(super) fn pieces_about(n: &NurbsSurface<3>, at: Point2, uv: [Ivl; 2]) -> Option<Vec<Piece1>> {
    let at = [Ivl::from(at.x), Ivl::from(at.y)];
    if let Some(over) = seconds(n, uv) {
        return Some(vec![(tangents(n, at)?, over)]);
    }
    let of = |span: [usize; 2]| {
        let p = n.partials_over_piece::<1>(span, at, About::Middle).ok()?;
        let j = n.partials_over_piece::<2>(span, uv, About::Middle).ok()?;
        Some((
            [part(&p, 0, 0)?, part(&p, 1, 0)?, part(&p, 0, 1)?],
            [
                part(&j, 1, 0)?,
                part(&j, 0, 1)?,
                part(&j, 2, 0)?,
                part(&j, 1, 1)?,
                part(&j, 0, 2)?,
            ],
        ))
    };
    rough_pieces(n, uv, 2)?.into_iter().map(of).collect()
}

/// One surface's first partials over a span's box and over that box widened about its
/// middle, the Krawczyk test's two enclosures on that surface (research 73 §31).
/// Where the box lies inside one piece, the piece's expansion at the box's middle serves
/// both: over the box it is [`jets`]'s enclosure bit for bit, over the widened box (in the
/// same piece) the Taylor form about that middle, certified as [`jets`]'s is. Elsewhere
/// each is [`jets`]'s, except for a span ending on a knot line its surface turns across
/// (`Vert::arrive`): there the widened box reads the span's own piece beyond the line, as a
/// span at the rim reads its edge piece beyond the extent ([`jets`]), the other piece's
/// partials being no part of the span's surface.
struct Firsts<'n> {
    n: &'n NurbsSurface<3>,
    /// The expansion, with the closed knot interval of its piece in `u` and in `v`.
    near: Option<(Expansion<'n, 3, 1>, [[f64; 2]; 2])>,
    /// The span ends on a line its surface turns across: the piece serves any box.
    own: bool,
}

impl<'n> Firsts<'n> {
    fn new(n: &'n NurbsSurface<3>, uv: [Ivl; 2], own: bool) -> Self {
        let near = piece(n, uv)
            .and_then(|(span, cell)| Some((n.expansion::<1>(span, uv, About::Middle).ok()?, cell)));
        Self { n, near, own }
    }

    /// The first partials over `uv`, as [`jets`] encloses them.
    fn over(&self, uv: [Ivl; 2]) -> Option<SurfaceJet<[Ivl; 3], 1>> {
        if let Some((e, [cu, cv])) = &self.near {
            let [u, v] = uv;
            let within = |t: Ivl, [lo, hi]: [f64; 2]| lo <= t.lo && t.hi <= hi;
            if self.own || (within(u, *cu) && within(v, *cv)) {
                return e.partials_over(uv).ok();
            }
        }
        jets::<1>(self.n, uv, 0)
    }

    /// The first partials over `uv` of a rational piece by the mean value theorem about the
    /// box's middle `m`, met with `jet`'s, [`Self::over`]'s over the same box:
    /// `S_u(q) = S_u(m) + S_uu (q - m)_u + S_uv (q - m)_v` with the second partials over the
    /// box, and so `S_v`. The quotient encloses `S_u = (A_u - S w_u) / w` with `S` and `A_u`
    /// apart, so its width grows as the box's length even along a ruling, where `S_u` does
    /// not change at all; here it grows as the second partials' own change over the box.
    /// `None` for a polynomial piece (its Taylor form has no quotient) and where the box
    /// crosses a knot line: past the domain the end piece runs on, as [`jets`] reads it.
    fn centred(&self, uv: [Ivl; 2], jet: &SurfaceJet<[Ivl; 3], 1>) -> Option<[Vec3<Ivl>; 2]> {
        self.n.weights()?;
        let one = |axis: ParamAxis, t: Ivl| {
            let kv = self.n.knot_vector(axis);
            let d = kv.domain();
            let i = kv
                .span(t.mid().clamp(d.min(), d.max()), Approach::Above)
                .ok()?;
            let (lo, hi) = (*kv.knots().get(i)?, *kv.knots().get(i + 1)?);
            let held = (lo <= t.lo || lo <= d.min()) && (t.hi <= hi || hi >= d.max());
            held.then_some(i)
        };
        let [u, v] = uv;
        let span = [one(ParamAxis::U, u)?, one(ParamAxis::V, v)?];
        let e = self.n.expansion::<2>(span, uv, About::Middle).ok()?;
        let [mu, mv] = e.at().map(iv);
        let (at, over) = (e.partials_over([mu, mv]).ok()?, e.partials_over(uv).ok()?);
        let (du, dv) = (u - mu, v - mv);
        let one = |i: usize, k: usize| {
            let mean = part(&at, i, k)?
                + part(&over, i + 1, k)?.map(|x| x * du)
                + part(&over, i, k + 1)?.map(|x| x * dv);
            let was = part(jet, i, k)?;
            // Both hold the partial, so they meet.
            let meet = |a: Ivl, b: Ivl| Ivl::new(a.lo.max(b.lo), a.hi.min(b.hi));
            Some(Vec3::new(
                meet(mean.x, was.x),
                meet(mean.y, was.y),
                meet(mean.z, was.z),
            ))
        };
        Some([one(1, 0)?, one(0, 1)?])
    }
}

/// The piece the box `uv` lies in, by its spans and their closed knot intervals, where
/// `uv` is wider than a point in each direction and inside the domain: there [`jets`]
/// encloses `uv` by that piece alone.
fn piece(n: &NurbsSurface<3>, uv: [Ivl; 2]) -> Option<([usize; 2], [[f64; 2]; 2])> {
    let one = |axis: ParamAxis, t: Ivl| {
        let kv = n.knot_vector(axis);
        let d = kv.domain();
        if !(t.lo < t.hi && t.lo >= d.min() && t.hi <= d.max()) {
            return None;
        }
        let i = kv.span(t.lo, Approach::Above).ok()?;
        let k = kv.knots();
        let (lo, hi) = (*k.get(i)?, *k.get(i + 1)?);
        (lo <= t.lo && t.hi <= hi).then_some((i, [lo, hi]))
    };
    let [u, v] = uv;
    let (su, cu) = one(ParamAxis::U, u)?;
    let (sv, cv) = one(ParamAxis::V, v)?;
    Some(([su, sv], [cu, cv]))
}

/// The pieces of `n` whose cells meet the box `uv`, when the box crosses a knot line
/// strictly inside it across which `n` is not `smooth` times differentiable (its multiplicity above
/// the degree less that: twice for [`March::residual`]'s second-order form, which needs the second partials
/// bounded and the first continuous along the span, and three times for its fourth-order one); `None` when it crosses none. Every
/// piece meeting the box is listed, in `u` then `v` order, so each point of the box lies in
/// the closed cell of one of them.
fn rough_pieces(n: &NurbsSurface<3>, uv: [Ivl; 2], smooth: usize) -> Option<Vec<[usize; 2]>> {
    let mut rough = false;
    let [us, vs] = [(ParamAxis::U, uv[0]), (ParamAxis::V, uv[1])].map(|(axis, t)| {
        let kv = n.knot_vector(axis);
        let d = kv.domain();
        let (lo, hi) = (t.lo.max(d.min()), t.hi.min(d.max()));
        let first = kv.span(lo, Approach::Above).ok()?;
        let knots = kv.knots();
        let mut spans = vec![first];
        // The breakpoints strictly inside the range, from the span `lo` lies in: each run of
        // equal knots is one line, its length the multiplicity.
        let mut i = first + 1;
        while let Some(&at) = knots.get(i) {
            if at >= hi {
                break;
            }
            let run = knots
                .get(i..)
                .map_or(0, |r| r.iter().take_while(|&&k| k == at).count());
            if at > lo {
                rough |= run + smooth > kv.degree();
                spans.push(kv.span(at, Approach::Above).ok()?);
            }
            i += run.max(1);
        }
        Some(spans)
    });
    let (Some(us), Some(vs)) = (us, vs) else {
        return None;
    };
    if !rough {
        return None;
    }
    Some(
        us.iter()
            .flat_map(|&su| vs.iter().map(move |&sv| [su, sv]))
            .collect(),
    )
}

/// The bound of a branch's proved spans `spans` (between vertices `vs`) away from the nodes it
/// meets (row PF2451, [`Away`]): the greatest bound of the spans outside the node runs, plus
/// `round`, and about each node a span ends at a ball that holds its run (each Hermite's
/// Bézier points, which hull it, measured from the node, rounded up and `round` added).
/// `None` where no span ends at a node, more than two do, or a span is unproved.
fn away(vs: &[Vert], spans: &[Span], round: f64) -> Option<Away> {
    let mut within = 0.0_f64;
    let mut balls: Vec<(Point3, Length)> = Vec::new();
    for (s, w) in spans.iter().zip(vs.windows(2)) {
        let (p, [a, b]) = (s.proved?, [*w.first()?, w.get(1)?.arriving()]);
        // The span beside the first one can also be held by the node (#652).
        // Keep it in the ball if its bound covers the whole hull from that node.
        // Otherwise its bound still counts everywhere outside the balls.
        let at = [a, b].into_iter().find(|v| v.node.is_some()).or_else(|| {
            if p.read.is_some() {
                return None;
            }
            [vs.first()?, vs.last()?].into_iter().copied().find(|v| {
                v.node.is_some()
                    && a.p.distance(v.p) <= p.dist
                    && b.p.distance(v.p) <= p.dist
                    && Hermite::new(a.p, a.t, b.p, b.t)
                        .b
                        .iter()
                        .all(|q| q.distance(v.p) <= p.dist)
            })
        });
        let Some(n) = at else {
            within = within.max(p.dist);
            continue;
        };
        let c = Hermite::new(a.p, a.t, b.p, b.t);
        let far = c.b.iter().fold(0.0_f64, |r, q| r.max((*q - n.p).length()));
        let r = up(up(far * (1.0 + 4.0 * f64::EPSILON)) + round);
        match balls.iter_mut().find(|(at, _)| *at == n.p) {
            Some(ball) => ball.1 = Length::from_mm(ball.1.mm().max(r)),
            None => balls.push((n.p, Length::from_mm(r))),
        }
    }
    let ([first, rest @ ..], true) = (balls.as_slice(), balls.len() <= 2) else {
        return None;
    };
    Some(Away {
        within: Length::from_mm(up(within + round)),
        balls: [Some(*first), rest.first().copied()],
    })
}

/// The bounds of a branch's spans `spans` (between vertices `vs`) on their distance from a
/// crossing of the surfaces the reads stand for (row PF2656, [`Definitions`]): each span's
/// Hermite's Bézier points' box (which hulls it) with its bound plus `round`, infinite for a
/// span with none. `None` where no span has one, or a span is unproved.
fn definitions(vs: &[Vert], spans: &[Span], round: f64) -> Option<Definitions> {
    let mut pieces = Vec::with_capacity(spans.len());
    for (s, w) in spans.iter().zip(vs.windows(2)) {
        let (p, [a, b]) = (s.proved?, [*w.first()?, w.get(1)?.arriving()]);
        let c = Hermite::new(a.p, a.t, b.p, b.t);
        let [q0, rest @ ..] = c.b;
        let (lo, hi) = rest.iter().fold((q0, q0), |(l, h), q| {
            (
                Point3::new(l.x.min(q.x), l.y.min(q.y), l.z.min(q.z)),
                Point3::new(h.x.max(q.x), h.y.max(q.y), h.z.max(q.z)),
            )
        });
        let d = p.def.map_or(f64::INFINITY, |d| up(d + round));
        pieces.push((lo, hi, Length::from_mm(d)));
    }
    if pieces.iter().all(|p| p.2.mm().is_infinite()) {
        return None;
    }
    Definitions::of(pieces)
}

fn iv3(p: Vec3) -> Vec3<Ivl> {
    p.map(iv)
}

fn part<const N: usize>(j: &SurfaceJet<[Ivl; 3], N>, i: usize, k: usize) -> Option<Vec3<Ivl>> {
    j.get(i, k).map(Vec3::from)
}

/// The upper bound of `|v|`.
fn mag3(v: Vec3<Ivl>) -> f64 {
    v.norm().hi
}

/// The hull of the points.
fn hull2(ps: &[Vec2<Ivl>]) -> Option<Vec2<Ivl>> {
    let (f, rest) = ps.split_first()?;
    Some(
        rest.iter()
            .fold(*f, |h, p| Vec2::new(h.x.hull(p.x), h.y.hull(p.y))),
    )
}

fn hull3(ps: &[Vec3<Ivl>]) -> Option<Vec3<Ivl>> {
    let (f, rest) = ps.split_first()?;
    Some(rest.iter().fold(*f, |h, p| h.hull(*p)))
}

/// Proved bounds of `|S_k(p_k(t)) - c(t)|` on both surfaces of one Hermite span of another
/// writer ([`super::super::spindle_arc`]): each end its uv, point, unit tangent and uv
/// velocities, the pcurves' Bézier points `pcs`, each of which the end's velocities give
/// ([`March::residual`]). `None` where a side has no enclosure over the span.
pub(in crate::general) fn span_residuals(
    m: &mut March<'_, '_>,
    ends: [([Point2; 2], Point3, Vec3, [Vec2; 2]); 2],
    pcs: &[[Point2; 4]; 2],
) -> Option<[f64; 2]> {
    let [a, b] = ends.map(|(uv, p, t, vel)| Vert {
        p,
        uv,
        t,
        vel,
        node: None,
        arrive: None,
        sided: false,
        limited: None,
    });
    let c = Hermite::new(a.p, a.t, b.p, b.t);
    let delta = span_length(a.p, a.t, b.p, b.t);
    let [pa, pb] = pcs;
    Some([
        m.residual(0, &a, &b, pa, &c, delta, 2)?,
        m.residual(1, &a, &b, pb, &c, delta, 2)?,
    ])
}

/// A pcurve's span: the Bézier points of the cubic Hermite from `a` to `b` over a parameter
/// of length `delta`.
fn bez2(a: Point2, va: Vec2, b: Point2, vb: Vec2, delta: f64) -> [Point2; 4] {
    let h = delta / 3.0;
    [a, a + va * h, b - vb * h, b]
}

fn eval2(b: &[Point2; 4], s: f64) -> Point2 {
    let r = 1.0 - s;
    let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
    let x = b.iter().zip(w).fold(0.0, |acc, (p, w)| acc + p.x * w);
    let y = b.iter().zip(w).fold(0.0, |acc, (p, w)| acc + p.y * w);
    Point2::new(x, y)
}

/// Whether the box `uv` lies inside `n`'s domain, its knots' box (row PF2656: where a net's
/// gap from the surface it stands for holds).
fn inside(n: &NurbsSurface<3>, uv: [Ivl; 2]) -> bool {
    let d = n.domain();
    let [u, v] = uv;
    d.x_min() <= u.lo && u.hi <= d.x_max() && d.y_min() <= v.lo && v.hi <= d.y_max()
}

/// The box of a pcurve's span (its Bézier points' hull).
fn box2(b: &[Point2; 4]) -> [Ivl; 2] {
    let f = |g: fn(&Point2) -> f64| {
        b.iter()
            .map(g)
            .fold(Ivl::new(f64::INFINITY, f64::NEG_INFINITY), |h, x| {
                Ivl::new(h.lo.min(x), h.hi.max(x))
            })
    };
    [f(|p| p.x), f(|p| p.y)]
}

/// Vertex `v`'s velocity on surface `k` across `axis`.
pub(super) fn comp(v: &Vert, k: usize, axis: usize) -> f64 {
    let [va, vb] = v.vel;
    let w = if k == 0 { va } else { vb };
    if axis == 0 { w.x } else { w.y }
}

/// A span whose Bézier points leave the cell on one surface's axis
/// ([`March::leaves`]): its ends' velocities times the span's length, and its rise.
#[derive(Clone, Copy)]
struct Leaves {
    m0: f64,
    m1: f64,
    dx: f64,
}

impl Leaves {
    /// The pcurve's velocity changes sign over the span: its extreme is inside it, where
    /// the Fritsch-Carlson limit would cut an end's velocity to none.
    fn turns(self) -> bool {
        self.m0 * self.m1 < 0.0
    }
}

/// A span's proved bounds.
#[derive(Clone, Copy, Debug)]
struct Proved {
    on: [f64; 2],
    dist: f64,
    /// Its distance from a crossing of the surfaces the sides stand for, where the march
    /// has their gaps (`March::gaps`) and the Krawczyk test proved it with them (row PF2656);
    /// `None` otherwise.
    def: Option<f64>,
    /// Where the march's sampled arm took the span by the pin's span test (row PF3824): what
    /// the test read of it (`on`, then `dist`), which `on` and `dist`, the span's record, may
    /// pass ([`Certificate::read`]). `None` for a proved span: its bounds are what is read.
    read: Option<([f64; 2], f64)>,
}

/// What re-solving a vertex on a second knot line decided ([`March::on_both_lines`],
/// PF2521).
#[derive(Clone, Copy, Debug)]
enum Join {
    /// The vertex on both lines, its gap within the corrector's bar.
    Both(Vert),
    /// No vertex on both lines exists (decided, never a solve that stopped short).
    Apart,
}

impl Join {
    fn both(self) -> Option<Vert> {
        match self {
            Self::Both(w) => Some(w),
            Self::Apart => None,
        }
    }
}

/// What a span's test found.
enum Verdict {
    Proved(Proved),
    /// Cut at the knot line `at` of surface `k` across `axis`, which the span crosses.
    Knot {
        k: usize,
        axis: usize,
        at: f64,
    },
    /// Cut at the extreme of surface `k`'s pcurve across `axis` inside the span, where its
    /// Bézier points leave the cell ([`March::turn`]).
    Turn {
        k: usize,
        axis: usize,
    },
    /// Split at the middle past [`NODE_DEPTH`] for the caller's need ([`March::need`]), `Proved`
    /// the bound to keep where the split fails or the run's deeper splits are spent.
    Deeper(Proved),
    /// Split at the middle; `conceded`, the looser bound to keep should the split fail;
    /// `stuck`, the span lies no nearer a node than its length and the test ran but did not
    /// close: split once more, its halves then keep the bound by the node.
    Split {
        conceded: Option<Proved>,
        stuck: bool,
    },
}

/// A span of the branch being proved.
#[derive(Clone, Copy)]
struct Span {
    depth: u32,
    /// Knot lines are cut at (cleared when a cut failed: the span is split instead).
    knots: bool,
    /// Extremes leaving the cell are cut at (cleared when a cut found no vertex: the
    /// velocity there is limited instead, [`March::limit`]).
    turns: bool,
    /// Its parent was stuck beside a node (`Verdict::Split::stuck`): split once already.
    stuck: bool,
    /// The knot cuts that put an end of this span on a line without a vertex of their own
    /// (the end within the resolution of the cut is put on the line, or re-solved on both
    /// lines), one bit per end and line family ([`Span::snap`]).
    snapped: u8,
    proved: Option<Proved>,
    /// The bound its parent had where that was split past [`NODE_DEPTH`] for the caller's need
    /// ([`March::need`]); infinite where it was not.
    parent: f64,
}

impl Span {
    /// The span whose end `end` (0 its start, 1 its end) a knot cut put on a line of surface
    /// `k` across `axis` without a vertex of its own, to be tested again; `None` where a cut
    /// of this span already put that end on a line of that family. Such a cut adds no vertex,
    /// so only this bound keeps the refinement finite (PF3168): an end put on the line stays
    /// on it unless something moves it off again, and where something does (the end re-solved
    /// on both lines and moved off, or the line's two sides putting it back and forth), the
    /// same span would be cut there in every pass and the loop never end. Each end lies on at
    /// most one line of each of the four families once put there, so a span takes at most
    /// eight such cuts; the next one is a failed cut, as when the corrector finds no vertex
    /// on the line: the span is split instead (`knots` cleared).
    fn snap(self, end: usize, k: usize, axis: usize) -> Option<Self> {
        let bit = 1_u8 << (4 * end + 2 * k + axis);
        (self.snapped & bit == 0).then_some(Self {
            snapped: self.snapped | bit,
            proved: None,
            ..self
        })
    }

    /// The span a cut with a vertex of its own made: its ends are new, so none was put on a
    /// line yet.
    fn fresh(self) -> Self {
        Self {
            snapped: 0,
            proved: None,
            ..self
        }
    }
}

/// Whether the span from `a` to `b` is a gap span: a gap within the coincidence holds the
/// curve up to the node's error from it, on a hyperbola, so a span from the node no longer than
/// twice that has no point of the curve on the plane across its middle, and no split can
/// shorten it.
fn gap_span(a: &Vert, b: &Vert) -> bool {
    [a, b]
        .iter()
        .any(|v| v.node.is_some_and(|e| (b.p - a.p).length() <= 2.0 * e))
}

/// The span `c`'s bound by the nearest of `nodes` (each a node's point and error): the node's
/// error plus the span's hull's farthest point from it, and whether the span lies no nearer
/// it than its own length (so no split shrinks that bound by half).
fn by_node(c: &Hermite, nodes: &[(Point3, f64)]) -> (f64, bool) {
    nodes
        .iter()
        .fold((f64::INFINITY, false), |(d, st), &(p, e)| {
            let (near, far) = c.b.iter().fold((f64::INFINITY, 0.0_f64), |(n, f), q| {
                let r = (*q - p).length();
                (n.min(r), f.max(r))
            });
            let b = up(e + far);
            if b < d {
                (b, far <= 2.0 * near)
            } else {
                (d, st)
            }
        })
}

impl March<'_, '_> {
    /// The branch's vertices `vs`, refined until every span is proved, and the certificate
    /// (in the march's operand order). `closed`: the last vertex is the first.
    pub(super) fn certify(
        &mut self,
        mut vs: Vec<Vert>,
        closed: bool,
    ) -> Result<(Vec<Vert>, Certificate), SsiError> {
        let nodes: Vec<(Point3, f64)> =
            vs.iter().filter_map(|v| v.node.map(|e| (v.p, e))).collect();
        // perf: a side with no NURBS form over its extent (`nurbs`: the extent leaves its
        // surface's domain, as a march box padded past a cone's apex or a blend's spine does)
        // has no residual enclosure, so under the proved rule no span proves on it: the
        // Krawczyk test, the walls and the bracket read the residuals, and with no node the
        // gap and node bounds are none. Every span would split to the resolution and refuse
        // there, so it is refused here, from the sides, before any split (row PF5822:
        // 137,437 spans tested to depth 11, 24.5G of a run-out round's 24.6G under Prove).
        // What it keeps is certifiability: such a branch never proves, with the splits or
        // without them. What it changes: the refusal's point (a diagnostic only) is the
        // branch's first span's middle rather than the span the splits reached the resolution
        // at first, and the work is bounded up front, so a caller whose budget the splits
        // ran out (a `Budget` refusal) now has this geometric refusal instead and goes on to
        // its own route (`proved_through` reads it as no branch). A stop asked for still
        // stops: it is checked first, as the first pass of the splits checked it. Spans the
        // sampled rule or a tacnode's zone take ([`Self::sampled_span`]) read no residual
        // enclosure, so those runs split as before.
        if !self.rule.samples()
            && self.tacnode.is_none()
            && nodes.is_empty()
            && (0..2).any(|k| self.side(k).n.is_none())
        {
            self.stop.check()?;
            let at = match vs.as_slice() {
                [a, b, ..] => Hermite::new(a.p, a.t, b.p, b.arriving().t).point(0.5),
                _ => vs.first().map_or(Point3::new(0.0, 0.0, 0.0), |v| v.p),
            };
            return Err(SsiError::Uncertified { at });
        }
        let mut spans = vec![
            Span {
                depth: 0,
                knots: true,
                turns: true,
                stuck: false,
                snapped: 0,
                proved: None,
                parent: f64::INFINITY,
            };
            vs.len().saturating_sub(1)
        ];
        // The velocities vertices had before `limit` cut them (`Vert::limited`); a cut an
        // earlier `certify` made has no entry here and stays.
        let mut uncut = Vec::new();
        // The least bound the run can have ([`Self::least`]), once a span asks for it.
        let mut least: Option<f64> = None;
        for v in &mut vs {
            v.limited = None;
        }
        loop {
            // One unit per pass as well as per span tested (PF3168): a pass whose cuts add no
            // vertex still costs, so a budget always ends the refinement.
            self.budget.charge(1)?;
            let moved = self.sided(&mut vs, closed);
            let limited = self.limit(&mut vs, &spans, closed, &mut uncut);
            for i in moved.into_iter().chain(limited) {
                for j in [i.wrapping_sub(1), i] {
                    if let Some(s) = spans.get_mut(j) {
                        s.proved = None;
                    }
                }
            }
            let mut out_v = Vec::with_capacity(vs.len());
            let mut out_s = Vec::with_capacity(spans.len());
            let mut cut = false;
            for i in 0..spans.len() {
                let (Some(&span), Some(&a), Some(&b)) = (spans.get(i), vs.get(i), vs.get(i + 1))
                else {
                    continue;
                };
                let s = &span;
                out_v.push(a);
                let ja = out_v.len() - 1;
                if s.proved.is_some() {
                    out_s.push(*s);
                    continue;
                }
                self.budget.charge(1)?;
                self.stop.check()?;
                // The span reads its end `b` with the tangent it arrives with.
                let b_in = b.arriving();
                let at = Hermite::new(a.p, a.t, b.p, b_in.t).point(0.5);
                let mut verdict = self.span(&a, &b_in, s, &nodes);
                let mut parent = f64::INFINITY;
                if let Verdict::Deeper(p) = verdict {
                    // The run claims its loosest span's bound, so none needs one under the
                    // least the test can prove at the run's worst vertex.
                    // perf: read once a run, and only for one with a span past the need.
                    let least = match least {
                        Some(l) => l,
                        None => *least.insert(self.least(&vs)?),
                    };
                    let left = self.deeper.checked_sub(1).filter(|_| p.dist > least);
                    verdict = if let Some(left) = left {
                        self.deeper = left;
                        parent = p.dist;
                        Verdict::Split {
                            conceded: Some(p),
                            stuck: false,
                        }
                    } else {
                        Verdict::Proved(p)
                    };
                }
                match verdict {
                    Verdict::Proved(p) | Verdict::Deeper(p) => out_s.push(Span {
                        proved: Some(p),
                        ..*s
                    }),
                    Verdict::Knot { k, axis, at } => {
                        cut = true;
                        let (mut a, mut b) = (a, b);
                        // An end on the line to within the rounding of its point is that
                        // cut, found without the corrector, which cannot solve at a node
                        // where the surfaces are tangent (row PF1102).
                        let (mut m, solved) = if self.on_line(&a, k, axis, at) {
                            (Some(a), false)
                        } else if self.on_line(&b_in, k, axis, at) {
                            (Some(b_in), false)
                        } else {
                            (self.knot_vert(&a, &b_in, k, axis, at)?, true)
                        };
                        // Where lines crowd ([`March::crowded`]) the spans from line to line are
                        // far shorter than the resolution, and the corrector's bar for a point is
                        // wide enough to bend them: both ends of such a span are solved on to the
                        // rounding of their points ([`March::finest`]). `crowds`: whether the
                        // span's either end is such a vertex, within the resolution of the cut.
                        let mut crowds = [false; 2];
                        if solved && let Some(on) = &mut m {
                            let lined = |j: usize, v: &Vert| {
                                j > 0
                                    && j + 1 < vs.len()
                                    && v.node.is_none()
                                    && (on.p - v.p).length() <= self.res
                                    && self.on_a_line(v)
                            };
                            let lined = [lined(i, &a), lined(i + 1, &b)];
                            if lined.contains(&true) {
                                self.budget.charge(3)?;
                            }
                            crowds = [lined[0] && self.crowded(&a)?, lined[1] && self.crowded(&b)?];
                            if crowds != [false; 2] {
                                *on = self.finest(on).unwrap_or(*on);
                            }
                            let [first, last] = crowds;
                            if first && let Some(w) = self.finest(&a) {
                                a = w;
                                if let Some(v) = out_v.last_mut() {
                                    *v = w;
                                }
                                if let Some(l) = out_s.last_mut() {
                                    l.proved = None;
                                }
                            }
                            if last && let Some(w) = self.finest(&b) {
                                b = w;
                                if let Some(v) = vs.get_mut(i + 1) {
                                    *v = w;
                                }
                                if let Some(l) = spans.get_mut(i + 1) {
                                    l.proved = None;
                                }
                            }
                        }
                        // An inner vertex (no node) within the resolution of the cut the
                        // corrector solved is replaced by that cut, its point and tangent
                        // solved on the line with it: moving only its parameter there, up
                        // to the resolution, would leave its point off the surface by as
                        // much, past the residual's bar, so its spans never prove (PF2131:
                        // a bore's rim vertex 9.7e-6 from a quarter-arc knot line of the
                        // bore was `Uncertified`, and the field path wrote the whole rim as
                        // 4,227 chords). A run's end stays where its rim or node put it,
                        // and so does a vertex already on a knot line (`on_a_line`, and
                        // `beside` below).
                        let inner = |j: usize, v: &Vert| {
                            solved
                                && j > 0
                                && j + 1 < vs.len()
                                && v.node.is_none()
                                && !self.on_a_line(v)
                        };
                        // A vertex already on another knot line that the cut the corrector
                        // solved lands within the resolution of is kept, its parameter put on
                        // the cut's line (below), where that moves its point no further than
                        // the bound its spans must meet (the caller's aim, else the residual's
                        // bar), which then holds the move. Where it moves further (`beside`),
                        // the vertex keeps its place and the cut is a vertex of its own beside
                        // it: moved, its point would stay off that surface past the bound, so
                        // both its spans would end at `NODE_DEPTH` holding it (PF2507);
                        // replaced by the cut, it would leave the first line, which the next
                        // pass cuts again. Neither span between them crosses either line.
                        let bar = self
                            .aim
                            .map_or(RESIDUAL * self.tol, |aim| aim.min(RESIDUAL * self.tol));
                        let beside = |j: usize, v: &Vert| {
                            solved
                                && j > 0
                                && j + 1 < vs.len()
                                && v.node.is_none()
                                && self.on_a_line(v)
                                && self.moved(v, k, axis, at).is_none_or(|d| d > bar)
                        };
                        // An open run's end stays where its rim put it, at the point its curve
                        // meets the rest of the body in. Where putting its parameter on the line
                        // would move its foot past that bar, the span ran to a point off the curve
                        // and never passed, split down to the resolution there, and the points
                        // turned back and forth over those splits (row PF9234: the end of a round's
                        // cut 5e-7 from the net's knot at the round's own end). Such an end keeps its
                        // parameter too, and its span runs over the line, as after a cut that found no
                        // vertex. Only for a cut the corrector solved: an end `on_line` takes for
                        // the line, by the rounding of its point, still goes on it. The lines nearer
                        // the span's middle, by its parameter, are cut before this one.
                        let holds = |j: usize, v: &Vert| {
                            solved
                                && !closed
                                && (j == 0 || j + 1 == vs.len())
                                && v.node.is_none()
                                && self.moved(v, k, axis, at).is_none_or(|d| d > bar)
                        };
                        // An inner vertex already on a knot line of the other family (or the
                        // other surface) that the solved cut lands within the resolution of is
                        // one point with the cut (points within it are one point): it is
                        // re-solved on both lines (`on_both_lines`, PF2521) where its gap then
                        // meets the corrector's bar; else it is kept as below. Two vertices
                        // closer than the resolution make a span whose direction is set by
                        // their points' accuracy, and its cubic kinks (TrimShape and
                        // CurveShape radius readings far below tolerance).
                        let lined = |j: usize, v: &Vert| {
                            solved
                                && j > 0
                                && j + 1 < vs.len()
                                && v.node.is_none()
                                && v.arrive.is_none()
                                && self.on_a_line(v)
                        };
                        // Not where the lines crowd ([`March::crowded`]): two lines of one family
                        // have no point in common, so the points there are not one point, and a
                        // vertex moved between two lines bent the short spans on to the others.
                        // There a cut is a vertex of its own, unless it is on the end to rounding
                        // or the span to it would be one point to the check of a curve
                        // ([`sampled::LEAST`]): then the end keeps its point and is put on the
                        // line as below.
                        let one = |v: &Vert, m: &Vert, crowds: bool| {
                            let d = (m.p - v.p).length();
                            d <= self.res && (!crowds || d <= sampled::LEAST)
                        };
                        let joins = |j: usize, v: &Vert, m: &Vert, crowds: bool| {
                            let d = (m.p - v.p).length();
                            let rounding = 64.0 * 16.0 * f64::EPSILON * v.p.max_dimension();
                            lined(j, v) && d <= self.res && (!crowds || d <= rounding)
                        };
                        // The end `v` put on the line of the cut `m`, its point kept. In a crowd its
                        // image on surface `k` goes to the cut's own, along the curve: moved across
                        // the line alone it bends the short span on to the next line. Not off another
                        // line of that surface.
                        let put = |v: &mut Vert, m: &Vert, crowds: bool| {
                            if crowds
                                && self.lines_on(v).all(|(on, _)| on != k)
                                && let (Some(w), Some(&c)) = (v.uv.get_mut(k), m.uv.get(k))
                            {
                                *w = c;
                            }
                            set_coord(&mut v.uv, k, axis, at);
                        };
                        // Only a decided `Join::Apart` falls through to the arms below; a
                        // solve that decided nothing refuses (ruling 12-09, PF2521).
                        let joined = match m {
                            Some(m) if joins(i, &a, &m, crowds[0]) => self
                                .on_both_lines(&a, k, axis, at)?
                                .both()
                                .map(|w| (true, w)),
                            Some(m) if joins(i + 1, &b, &m, crowds[1]) => self
                                .on_both_lines(&b, k, axis, at)?
                                .both()
                                .map(|w| (false, w)),
                            _ => None,
                        };
                        // An inner vertex beside the cut that its own place would bend the span
                        // between them for ([`March::sliver`]) gives way to the cut. Not to one
                        // within the resolution of an end: that cut is the end (below), and a
                        // vertex there would leave a span shorter than the resolution.
                        let apart =
                            |m: &Vert| [&a, &b].iter().all(|v| (m.p - v.p).length() > self.res);
                        let gives_way = |j: usize, v: &Vert, beyond: Option<&Vert>, m: &Vert| {
                            inner(j, v)
                                && v.arrive.is_none()
                                && apart(m)
                                && beyond.is_some_and(|z| self.sliver(z, v, m))
                        };
                        let gone = m.and_then(|m| {
                            let before = ja.checked_sub(1).and_then(|j| out_v.get(j));
                            if gives_way(i, &a, before, &m) {
                                Some(0)
                            } else {
                                gives_way(i + 1, &b, vs.get(i + 2), &m).then_some(1)
                            }
                        });
                        match m {
                            Some(m) if let Some(end) = gone => {
                                let (v, longer) = if end == 0 {
                                    (out_v.last_mut(), out_s.last_mut())
                                } else {
                                    (vs.get_mut(i + 1), spans.get_mut(i + 1))
                                };
                                if let Some(v) = v {
                                    *v = m;
                                }
                                // the span beyond now runs on to the cut: a stretch its
                                // tests have not read
                                if let Some(l) = longer {
                                    *l = Span {
                                        knots: true,
                                        turns: true,
                                        stuck: false,
                                        ..l.fresh()
                                    };
                                }
                                out_s.push(s.fresh());
                                reopen(
                                    &mut out_v, &mut out_s, ja, &mut vs, &mut spans, i, closed,
                                    &uncut,
                                );
                            }
                            Some(_) if joined.is_some() => {
                                if let Some((first, w)) = joined {
                                    let Some(next) = s.snap(usize::from(!first), k, axis) else {
                                        // A second such cut of this end in this family
                                        // did not hold: the cut failed (`Span::snap`).
                                        out_s.push(Span { knots: false, ..*s });
                                        continue;
                                    };
                                    if first {
                                        if let Some(l) = out_v.last_mut() {
                                            *l = w;
                                        }
                                        if let Some(l) = out_s.last_mut() {
                                            l.proved = None;
                                        }
                                    } else {
                                        if let Some(n) = vs.get_mut(i + 1) {
                                            *n = w;
                                        }
                                        if let Some(n) = spans.get_mut(i + 1) {
                                            n.proved = None;
                                        }
                                    }
                                    out_s.push(next);
                                }
                            }
                            Some(m)
                                if (beside(i, &a) && (m.p - a.p).length() <= self.res)
                                    || (beside(i + 1, &b) && (b.p - m.p).length() <= self.res) =>
                            {
                                out_v.push(m);
                                out_s.extend([s.fresh(); 2]);
                                reopen(
                                    &mut out_v, &mut out_s, ja, &mut vs, &mut spans, i, closed,
                                    &uncut,
                                );
                            }
                            // A cut within the resolution of an end is that end (points
                            // within it are one point): the end is on the knot line to
                            // rounding (two surfaces' knot lines a rounding apart), so its
                            // parameter is put there and the spans it ends are proved again,
                            // never a span of no length (research 80 `OF3n`).
                            Some(m) if one(&a, &m, crowds[0]) => {
                                if holds(i, &a) {
                                    out_s.push(Span { knots: false, ..*s });
                                    continue;
                                }
                                let Some(next) = s.snap(0, k, axis) else {
                                    // A second such cut of this end in this family
                                    // did not hold: the cut failed (`Span::snap`).
                                    out_s.push(Span { knots: false, ..*s });
                                    continue;
                                };
                                if let Some(l) = out_v.last_mut() {
                                    if inner(i, &a) {
                                        *l = m;
                                    }
                                    put(l, &m, crowds[0]);
                                    l.sided = false;
                                }
                                if let Some(l) = out_s.last_mut() {
                                    l.proved = None;
                                }
                                if closed && i == 0 {
                                    if let Some(l) = vs.last_mut() {
                                        self.copy_moved(l, &a, k, axis, at);
                                    }
                                    if let Some(l) = spans.last_mut() {
                                        l.proved = None;
                                    }
                                }
                                out_s.push(next);
                            }
                            Some(m) if one(&b, &m, crowds[1]) => {
                                if holds(i + 1, &b) {
                                    out_s.push(Span { knots: false, ..*s });
                                    continue;
                                }
                                let Some(next) = s.snap(1, k, axis) else {
                                    // A second such cut of this end in this family
                                    // did not hold: the cut failed (`Span::snap`).
                                    out_s.push(Span { knots: false, ..*s });
                                    continue;
                                };
                                let swap = inner(i + 1, &b);
                                if let Some(n) = vs.get_mut(i + 1) {
                                    if swap {
                                        *n = m;
                                    }
                                    put(n, &m, crowds[1]);
                                    n.sided = false;
                                }
                                if let Some(n) = spans.get_mut(i + 1) {
                                    n.proved = None;
                                }
                                if closed && i + 2 == vs.len() {
                                    if let Some(f) = out_v.first_mut() {
                                        self.copy_moved(f, &b, k, axis, at);
                                    }
                                    if let Some(f) = out_s.first_mut() {
                                        f.proved = None;
                                    }
                                }
                                out_s.push(next);
                            }
                            Some(m) => {
                                out_v.push(m);
                                out_s.extend([s.fresh(); 2]);
                                reopen(
                                    &mut out_v, &mut out_s, ja, &mut vs, &mut spans, i, closed,
                                    &uncut,
                                );
                            }
                            None => out_s.push(Span { knots: false, ..*s }),
                        }
                    }
                    Verdict::Turn { k, axis } => {
                        cut = true;
                        if let Some(m) = self.turn_vert(&a, &b_in, k, axis)? {
                            out_v.push(m);
                            out_s.extend([s.fresh(); 2]);
                            reopen(
                                &mut out_v, &mut out_s, ja, &mut vs, &mut spans, i, closed, &uncut,
                            );
                        } else {
                            // No vertex at the extreme apart from the ends (it lies within
                            // the resolution of one, whose velocity there is then near none),
                            // or the corrector found none: `limit` cuts the velocity, as it
                            // does an extreme a knot cut found no vertex for (`knots`).
                            out_s.push(Span {
                                turns: false,
                                proved: None,
                                ..*s
                            });
                        }
                    }
                    Verdict::Split { conceded, stuck } => {
                        let deeper = Span {
                            depth: s.depth + 1,
                            stuck,
                            parent,
                            ..s.fresh()
                        };
                        // A span on to a stated end is not split: a vertex inside the end's disc
                        // is on the curve that passes the end by, off the way to it.
                        let short = (b.p - a.p).length() <= self.res
                            || s.depth >= MAX_DEPTH
                            || self.tied_span(&a, &b_in);
                        // A span proved against the walls splits at a wall point
                        // (`wall_vert`), chosen from where its ends lie, as its proof is.
                        let m = if short {
                            None
                        } else if let Some((own, _)) = self.walls_span(&a, &b_in) {
                            self.wall_vert(&a, &b_in, own)?
                        } else {
                            self.mid_vert(&a, &b_in)?
                        };
                        match (m, conceded) {
                            (Some(m), _) => {
                                cut = true;
                                out_v.push(m);
                                out_s.extend([deeper; 2]);
                                reopen(
                                    &mut out_v, &mut out_s, ja, &mut vs, &mut spans, i, closed,
                                    &uncut,
                                );
                            }
                            (None, Some(p)) => out_s.push(Span {
                                proved: Some(p),
                                ..*s
                            }),
                            (None, None) => return Err(SsiError::Uncertified { at }),
                        }
                    }
                }
            }
            if let Some(&l) = vs.last() {
                out_v.push(l);
            }
            vs = out_v;
            spans = out_s;
            if !cut {
                break;
            }
        }
        let reach = vs.iter().fold(0.0_f64, |r, v| r.max(v.p.max_dimension()));
        let round = up(gamma(64) * reach);
        let (on, dist) = spans.iter().filter_map(|s| s.proved).fold(
            ([0.0_f64; 2], 0.0_f64),
            |([a, b], d), p| {
                let [pa, pb] = p.on;
                ([a.max(pa), b.max(pb)], d.max(p.dist))
            },
        );
        let [oa, ob] = on;
        // What the pin's span test read where the sampled arm took a span (row PF3824,
        // `Certificate::read`): the proved spans' bounds and the taken spans' readings.
        let taken = spans
            .iter()
            .filter_map(|s| s.proved)
            .any(|p| p.read.is_some());
        let read = taken.then(|| {
            let ([ra, rb], rd) = spans.iter().filter_map(|s| s.proved).fold(
                ([0.0_f64; 2], 0.0_f64),
                |([a, b], d), p| {
                    let ([pa, pb], pd) = p.read.unwrap_or((p.on, p.dist));
                    ([a.max(pa), b.max(pb)], d.max(pd))
                },
            );
            Reading {
                curve: Length::from_mm(up(rd + round)),
                on_surface: [
                    Length::from_mm(up(ra + round)),
                    Length::from_mm(up(rb + round)),
                ],
            }
        });
        let definitions = self.gaps.and_then(|_| definitions(&vs, &spans, round));
        // A span conceded at its distance from the walls (`sampled_span`).
        let is_held = spans.iter().zip(vs.windows(2)).any(|(s, w)| {
            matches!((w, s.proved), ([a, b], Some(p)) if self.is_held_to_walls([a, b], &p))
        });
        // The spans proved against the walls, as the refit of a loose branch keeps them
        // (ruling 12-12, option (A)): the same choice from where the ends lie as their proof.
        let walls: Vec<([Point3; 2], f64)> = spans
            .iter()
            .zip(vs.windows(2))
            .filter_map(|(s, w)| {
                let ([a, b], Some(p)) = (w, s.proved) else {
                    return None;
                };
                let b_in = b.arriving();
                self.walls_span(a, &b_in)?;
                Some(([a.p, b.p], up(p.dist + round)))
            })
            .collect();
        // A span proved against the walls is bound by its distance to both walls, not to
        // their crossing (PF3776, ruling 12-13): inside the strip a point within the
        // coincidence of both lies up to `tol / rate` from the crossing, so a branch with such
        // a span claims only `ToSurfaces`, as `CurveBound::join` joins the two claims. So does one
        // with a span conceded at its distance from the walls, which names no span proved so.
        let bound = Length::from_mm(up(dist + round));
        // At a cut whose rows are apart the claim is weakened where the answer leaves
        // ([`over_torn`]), whichever way the branch was proved.
        let is_crossing = walls.is_empty() && !is_held;
        let curve = if is_crossing {
            CurveBound::ToIntersection(bound)
        } else {
            CurveBound::ToSurfaces(bound)
        };
        // `away` is a crossing's bound (distance from the intersection) away from the nodes; a
        // walls-proved span is bound only by its distance to both walls (PF3776), so a branch
        // with one states none.
        let away = is_crossing
            .then(|| away(&vs, &spans, round))
            .flatten()
            .filter(|a| a.within.mm() < up(dist + round));
        let walls = (!is_crossing).then(|| walls.into());
        Ok((
            vs,
            Certificate {
                curve,
                on_surface: [
                    OnSurface::Within(Length::from_mm(up(oa + round))),
                    OnSurface::Within(Length::from_mm(up(ob + round))),
                ],
                away,
                definitions,
                walls,
                read,
                displaced: false,
                at_cut: false,
                stretch: None,
            },
        ))
    }

    /// The end `v` of a closed branch moved with its other end, which stood at `was` and is put
    /// on the knot line `at` of surface `k`'s `axis`: by as much, within the extent, so that where
    /// the branch goes round a seam each end keeps to its own side of it. Both put on the one
    /// line, the last span ran the whole period back (row PF9141: a rim's start `4e-14` before a
    /// sphere's knot at 0, its end at 1).
    fn copy_moved(&self, v: &mut Vert, was: &Vert, k: usize, axis: usize, at: f64) {
        let sd = self.side(k);
        let x = at + (coord(&v.uv, k, axis) - coord(&was.uv, k, axis));
        set_coord(&mut v.uv, k, axis, x.max(sd.lo(axis)).min(sd.hi(axis)));
        v.sided = false;
    }

    /// Each vertex not yet `sided`: where it lies on a knot line of a NURBS side across which
    /// the side's first partials may jump (the knot's multiplicity is the degree), strictly
    /// inside the domain, its tangent and velocities from the pieces its spans lie on, the
    /// span after's as `t` and `vel` and the span before's as `arrive` where they differ
    /// (`Vert::arrive`): the curve may turn there, and a span reads its own side's surface.
    /// The vertices changed, by index.
    fn sided(&self, vs: &mut [Vert], closed: bool) -> Vec<usize> {
        let n = vs.len();
        let mut changed = Vec::new();
        for i in 0..n {
            let Some(&v) = vs.get(i) else { continue };
            if v.sided {
                continue;
            }
            // A closed branch's first vertex is its last.
            let prev = match i.checked_sub(1) {
                Some(j) => vs.get(j),
                None if closed => n.checked_sub(2).and_then(|j| vs.get(j)),
                None => None,
            }
            .copied();
            let next = if i + 1 < n {
                vs.get(i + 1)
            } else if closed {
                vs.get(1)
            } else {
                None
            }
            .copied();
            let w = self.sided_vert(v, prev.as_ref(), next.as_ref());
            if let Some(x) = vs.get_mut(i) {
                if w.t != x.t || w.vel != x.vel || w.arrive != x.arrive {
                    changed.push(i);
                }
                *x = w;
            }
        }
        changed
    }

    /// [`Self::sided`] for the vertex `v` between `prev` and `next`.
    fn sided_vert(&self, v: Vert, prev: Option<&Vert>, next: Option<&Vert>) -> Vert {
        let v = Vert { sided: true, ..v };
        if v.node.is_some() {
            return v;
        }
        let (Some(&ua), Some(&ub)) = (v.uv.first(), v.uv.get(1)) else {
            return v;
        };
        let mut out = [self.side(0).sides_at(ua), self.side(1).sides_at(ub)];
        let mut inn = out;
        let mut on = false;
        for (k, (o, i)) in out.iter_mut().zip(inn.iter_mut()).enumerate() {
            let scx_surface::Surface::Nurbs(n) = self.side(k).s else {
                continue;
            };
            for (axis, pa) in [(0, ParamAxis::U), (1, ParamAxis::V)] {
                let kv = n.knot_vector(pa);
                let d = kv.domain();
                let x = coord(&v.uv, k, axis);
                let line = x > d.min() && x < d.max() && kv.multiplicity(x) >= kv.degree();
                if !line || !self.jumps(k, axis, v.uv) {
                    continue;
                }
                let toward = |w: Option<&Vert>| {
                    let y = coord(&w?.uv, k, axis);
                    if y > x {
                        Some(Approach::Above)
                    } else if y < x {
                        Some(Approach::Below)
                    } else {
                        None
                    }
                };
                // A span along the line, or a free end, reads the other span's piece.
                let (after, before) = match (toward(next), toward(prev)) {
                    (Some(a), Some(b)) => (a, b),
                    (Some(a), None) => (a, a),
                    (None, Some(b)) => (b, b),
                    (None, None) => continue,
                };
                if let (Some(oa), Some(ia)) = (o.get_mut(axis), i.get_mut(axis)) {
                    *oa = after;
                    *ia = before;
                    on = true;
                }
            }
        }
        if !on {
            return v;
        }
        let tangent = |side: [[Approach; 2]; 2]| -> Option<(Vec3, [Vec2; 2])> {
            let [sa, sb] = side;
            let ja = self.side(0).eval_from(ua, sa)?;
            let jb = self.side(1).eval_from(ub, sb)?;
            let fr = frame(&State::new(v.uv, &[ja, jb]))?;
            let sign = if fr.t.dot(v.t) >= 0.0 { 1.0 } else { -1.0 };
            let [a, b] = fr.vel;
            Some((fr.t * sign, [a * sign, b * sign]))
        };
        let (Some((t, vel)), Some(arr)) = (tangent(out), tangent(inn)) else {
            return v;
        };
        Vert {
            t,
            vel,
            arrive: (arr != (t, vel)).then_some(arr),
            limited: None,
            ..v
        }
    }

    /// Whether surface `k`'s first partials at `uv` differ across its knot line there on
    /// `axis` by more than [`JUMP`] of their size: a line of multiplicity the degree where
    /// the surface is in fact smooth (a rational arc's joint) is no turn.
    pub(super) fn jumps(&self, k: usize, axis: usize, uv: [Point2; 2]) -> bool {
        self.across(k, axis, uv).is_some_and(|[a, b]| {
            [(a.su, b.su), (a.sv, b.sv)]
                .iter()
                .any(|&(x, y)| (x - y).length() > JUMP * x.length().max(y.length()))
        })
    }

    /// Surface `k` at `uv`, read from below and from above on `axis`.
    fn across(&self, k: usize, axis: usize, uv: [Point2; 2]) -> Option<[Eval; 2]> {
        let sd = self.side(k);
        let &at = uv.get(k)?;
        let (mut lo, mut hi) = (sd.sides_at(at), sd.sides_at(at));
        if let (Some(l), Some(h)) = (lo.get_mut(axis), hi.get_mut(axis)) {
            *l = Approach::Below;
            *h = Approach::Above;
        }
        Some([sd.eval_from(at, lo)?, sd.eval_from(at, hi)?])
    }

    /// Fritsch-Carlson's limit on the pcurves' tangents (73 §24): on each surface and axis,
    /// where a span's Bézier points leave the extent, each end's velocity component is cut
    /// so the span is monotone between its ends (`alpha, beta >= 0`, `alpha^2 + beta^2 <=
    /// 9`, `alpha = m0 delta / dx`), the least cut of a vertex's spans kept. A span whose
    /// pcurve has its extreme inside it (`spans`' `turns`, [`Self::turn`]) is cut there
    /// instead (`Verdict::Turn`): cutting an end's velocity to none leaves a tangent defect
    /// at that vertex of the velocity's size, which the residual's end terms carry into
    /// every span it ends, however short. The vertices changed, by index.
    fn limit(
        &self,
        vs: &mut [Vert],
        spans: &[Span],
        closed: bool,
        uncut: &mut Vec<Uncut>,
    ) -> Vec<usize> {
        let mut changed = Vec::new();
        for k in 0..2 {
            for axis in 0..2 {
                let mut f = vec![1.0_f64; vs.len()];
                for (i, w) in vs.windows(2).enumerate() {
                    let [a, b] = w else { continue };
                    let b = &b.arriving();
                    let Some(sp) = self.leaves(a, b, k, axis) else {
                        continue;
                    };
                    // A span across a knot line is cut there in this pass (`Verdict::Knot`).
                    // One whose pcurve also turns is not limited in this pass, wherever the
                    // turn lies: in the next, a half whose velocity no longer changes sign is
                    // limited by the velocity the knot vertex is solved with, and a half that
                    // still turns is cut at its own extreme (`Verdict::Turn`, a solved
                    // vertex), as any turning span is. The turn need not lie on the line (it
                    // did not in bulge48.11, velocities 6.7e-3 and 1.3e-6 across the cut).
                    // Limited whole, the end Fritsch-Carlson cuts had its velocity cut to
                    // none for good: a tangent defect of the velocity's size in every span
                    // that end closes (PF1843: a cylinder's pcurve turning on the torus's knot
                    // line v = 0.5, one span left at 5.2e-6, over the bar; bulge48.11 fell to
                    // its sampled rib trace). A span across a knot line that does not turn is
                    // limited whole, as before.
                    let cut = spans.get(i).is_none_or(|s| s.knots) && self.straddle(a, b).is_some();
                    let turns = sp.turns();
                    if turns && (cut || spans.get(i).is_some_and(|s| s.turns)) {
                        continue;
                    }
                    let Leaves { m0, m1, dx } = sp;
                    let (fa, fb) = if dx == 0.0 {
                        (0.0, 0.0)
                    } else {
                        let (al, be) = (m0 / dx, m1 / dx);
                        let fa = if al < 0.0 { 0.0 } else { 1.0 };
                        let fb = if be < 0.0 { 0.0 } else { 1.0 };
                        let s = (al * fa) * (al * fa) + (be * fb) * (be * fb);
                        if s > 9.0 {
                            let g = 3.0 / s.sqrt();
                            (fa * g, fb * g)
                        } else {
                            (fa, fb)
                        }
                    };
                    if let Some(x) = f.get_mut(i) {
                        *x = x.min(fa);
                    }
                    if let Some(x) = f.get_mut(i + 1) {
                        *x = x.min(fb);
                    }
                }
                if closed && let (Some(&a), Some(&b)) = (f.first(), f.last()) {
                    let m = a.min(b);
                    if let Some(x) = f.first_mut() {
                        *x = m;
                    }
                    if let Some(x) = f.last_mut() {
                        *x = m;
                    }
                }
                for (i, (v, g)) in vs.iter_mut().zip(f).enumerate() {
                    if g < 1.0 {
                        // A node's cut is kept (no entry, nothing to give back): its
                        // velocities are the arm its branch leaves along, not read from the
                        // sides of its spans, and every span it ends is held by the node's
                        // bound. Given back, a corner node's full velocity across a tight
                        // bend of its arm put a turn vertex within the bend, where the spans
                        // then could not be proved within the resolution (the slot pair's
                        // top corner, row PF2137 with PF2568).
                        if v.limited.is_none() && v.node.is_none() {
                            v.limited = CutAt::at(uncut.len());
                            uncut.push(Uncut {
                                vel: v.vel,
                                arrive: v.arrive.map(|(_, vel)| vel),
                            });
                        }
                        // Both of a kink's velocities: the cut keeps either span monotone.
                        let arrive = v.arrive.as_mut().map(|(_, vel)| vel);
                        for vel in core::iter::once(&mut v.vel).chain(arrive) {
                            let [va, vb] = vel;
                            let w = if k == 0 { va } else { vb };
                            if axis == 0 {
                                w.x *= g;
                            } else {
                                w.y *= g;
                            }
                        }
                        changed.push(i);
                    }
                }
            }
        }
        changed
    }

    /// The span from `a` to `b` (`b` with the velocities it arrives with) on surface `k`'s
    /// `axis`, where its Bézier points leave the cell ([`Self::cell`]); `None` where they
    /// stay in it.
    fn leaves(&self, a: &Vert, b: &Vert, k: usize, axis: usize) -> Option<Leaves> {
        let delta = span_length(a.p, a.t, b.p, b.t);
        let x0 = coord(&a.uv, k, axis);
        let x1 = coord(&b.uv, k, axis);
        let (lo, hi) = self.cell(k, axis, x0, x1);
        let (m0, m1) = (comp(a, k, axis) * delta, comp(b, k, axis) * delta);
        let (b1, b2) = (x0 + m0 / 3.0, x1 - m1 / 3.0);
        if [b1, b2].iter().all(|&x| x >= lo && x <= hi) {
            return None;
        }
        Some(Leaves {
            m0,
            m1,
            dx: x1 - x0,
        })
    }

    /// Whether the span from `a` to `b` stays in one cell of each surface ([`Self::cell`]) as it is:
    /// nothing in [`Self::certify`] would then cut it or limit its velocities.
    pub(super) fn stays(&self, a: &Vert, b: &Vert) -> bool {
        self.straddle(a, b).is_none() && self.keeps_in(a, b)
    }

    /// Whether the span from `a` to `b` has its control points in the cell its ends are in: its
    /// velocities would then not be limited ([`Self::limit`]). It may still be cut at a line between
    /// its ends ([`Self::straddle`]).
    pub(super) fn keeps_in(&self, a: &Vert, b: &Vert) -> bool {
        (0..2).all(|k| (0..2).all(|axis| self.leaves(a, b, k, axis).is_none()))
    }

    /// The first surface and axis on which the span from `a` to `b` has its pcurve's extreme
    /// inside it and leaves the cell ([`Leaves::turns`]).
    fn turn(&self, a: &Vert, b: &Vert) -> Option<(usize, usize)> {
        (0..2)
            .flat_map(|k| (0..2).map(move |axis| (k, axis)))
            .find(|&(k, axis)| self.leaves(a, b, k, axis).is_some_and(Leaves::turns))
    }

    /// The vertex at the extreme of surface `k`'s pcurve across `axis` between `a` and `b`
    /// (its velocity there changes sign): on the plane across the span at the parameter
    /// where that velocity is none, found by regula falsi (Illinois) on the vertices the
    /// corrector solves on the planes, each step keeping the velocity's sign change between
    /// its ends, until those ends lie within the resolution of each other (points within it
    /// are one point). `None` when the corrector finds no vertex at a step, or the extreme
    /// lies within the resolution of an end (the vertex is that end).
    fn turn_vert(
        &mut self,
        a: &Vert,
        b: &Vert,
        k: usize,
        axis: usize,
    ) -> Result<Option<Vert>, SsiError> {
        let (mut s0, mut f0, mut p0) = (0.0_f64, comp(a, k, axis), a.p);
        let (mut s1, mut f1, mut p1) = (1.0_f64, comp(b, k, axis), b.p);
        let changes = f0 * f1 < 0.0;
        if !changes {
            return Ok(None);
        }
        // The side that was kept last, whose value is halved should it be kept again
        // (Illinois).
        let mut kept = 0_i8;
        let mut best: Option<Vert> = None;
        // Each step at least halves the weight of a stale end, so the bracket shrinks
        // geometrically; the resolution ends it long before this many.
        for _ in 0..MAX_DEPTH {
            if (p1 - p0).length() <= self.res {
                break;
            }
            let s = (s0 * f1 - s1 * f0) / (f1 - f0);
            let Some(m) = self.plane_vert(a, b, s)? else {
                return Ok(None);
            };
            let f = comp(&m, k, axis);
            best = Some(m);
            if f == 0.0 {
                break;
            }
            if (f < 0.0) == (f0 < 0.0) {
                (s0, f0, p0) = (s, f, m.p);
                if kept == 1 {
                    f1 *= 0.5;
                }
                kept = 1;
            } else {
                (s1, f1, p1) = (s, f, m.p);
                if kept == -1 {
                    f0 *= 0.5;
                }
                kept = -1;
            }
        }
        Ok(best.filter(|m| (m.p - a.p).length() > self.res && (b.p - m.p).length() > self.res))
    }

    /// Whether the march cuts spans (and limits velocities) at a knot line of multiplicity
    /// `mult` of a side's net of degree `p`. Under [`super::Rule::CERTIFIED`] where the net
    /// is less than three times differentiable: the residual's enclosure reads fourth
    /// derivatives. Under the sampled rule only where its first partials may jump (the
    /// multiplicity is the degree, row PF3760): the pin's span test reads samples, never
    /// derivatives, and its trace (`SurfaceIntersector::trace_curve_with`) meets a knot line
    /// only where the surface turns a corner (`turn_corner_at_stall`). An analytic side's
    /// net is read too: its lines are the joins of the pieces its own uv is laid out in (a
    /// cylinder's four quarter arcs, `scx_surface::Cylinder`), where its partials may jump
    /// as a NURBS side's do. Without them the sampled branches of a twisted sweep against a
    /// cylinder its edge lies on were cut at no join, and the boolean's along-edge proof of
    /// that edge (`proved_apart`'s gap search) spent the op's budget (pin cases
    /// pt-2140cdd3a4a96456 and pt-6c290c44f1f2ed28).
    fn cuts_at(&self, p: usize, mult: usize) -> bool {
        if self.rule.samples() {
            mult >= p
        } else {
            p.saturating_sub(mult) < 3
        }
    }

    /// The range a span from `x0` to `x1` on surface `k`'s `axis` may cover: the extent, cut
    /// at the nearest knot line on each side the march cuts at ([`Self::cuts_at`]; one
    /// between the ends is cut at by [`Self::straddle`] instead).
    pub(super) fn cell(&self, k: usize, axis: usize, x0: f64, x1: f64) -> (f64, f64) {
        let sd = self.side(k);
        let (mut lo, mut hi) = (sd.lo(axis), sd.hi(axis));
        let (l, h) = (x0.min(x1), x0.max(x1));
        if let Some(n) = sd.n.as_deref() {
            let kv = n.knot_vector(if axis == 0 {
                ParamAxis::U
            } else {
                ParamAxis::V
            });
            // The nearest lines each side, found by a search from `l` and `h` (row PF3762):
            // the walk from the first knot cost most of a march over a dense net.
            let cuts = |&(_, mult): &(f64, usize)| self.cuts_at(kv.degree(), mult);
            if let Some((at, _)) = kv.breakpoints_down_from(l).find(cuts) {
                lo = lo.max(at);
            }
            if let Some((at, _)) = kv.breakpoints_from(h).find(|b| b.0 > l && cuts(b)) {
                hi = hi.min(at);
            }
        }
        (lo, hi)
    }

    /// Whether the span from `a` to `b` joins a stated end to the curve that passes it by: from a
    /// point inside the end's proved disc (a walk's last, [`March::walk`]), or over a strip proved
    /// to hold no other curve on the way there ([`March::join_by`]).
    pub(super) fn tied_span(&self, a: &Vert, b: &Vert) -> bool {
        self.touch.iter().enumerate().any(|(k, t)| {
            t.held > 0.0
                && [(a, b), (b, a)].iter().any(|(end, from)| {
                    end.node.is_some()
                        && (end.p - t.point).length() <= super::NEAR * self.tol
                        && ((from.p - t.point).length() <= t.held || {
                            let c = Hermite::new(a.p, a.t, b.p, b.t);
                            (self.alone.iter()).any(|(of, strip)| *of == k && strip.covers(t, c.b))
                        })
                })
        })
    }

    /// The distances of such a span from the two surfaces, enclosed along its whole length;
    /// `None` where one is not enclosed or is past the bar.
    pub(super) fn tied_bound(&mut self, a: &Vert, b: &Vert) -> Option<[f64; 2]> {
        let c = Hermite::new(a.p, a.t, b.p, b.t);
        let delta = span_length(a.p, a.t, b.p, b.t);
        let ([ua, ub], [wa, wb]) = (a.uv, b.uv);
        let ([va, vb], [xa, xb]) = (a.vel, b.vel);
        let pc = [bez2(ua, va, wa, xa, delta), bez2(ub, vb, wb, xb, delta)];
        let bar = RESIDUAL * self.tol;
        let x = self.residual(0, a, b, &pc[0], &c, delta, 3)?;
        let y = self.residual(1, a, b, &pc[1], &c, delta, 3)?;
        (x <= bar && y <= bar).then_some([x, y])
    }

    /// The test of the span from `a` to `b` (module docs).
    fn span(&mut self, a: &Vert, b: &Vert, s: &Span, nodes: &[(Point3, f64)]) -> Verdict {
        // The span from a stated end to the curve that passes it by ([`Self::tied_span`]) stands for
        // the section there, and the end's accuracy, how far off the curve passes, is no measure of
        // it: it is judged and recorded by its own distance from both surfaces, enclosed, in either
        // mode, as a span in a crossing strip is (below). Before any cut at a knot line: a vertex there is
        // on the curve that passes the end by, and the bound reads each piece it crosses by itself.
        let tied = self.tied_span(a, b);
        if tied && let Some([x, y]) = self.tied_bound(a, b) {
            return Verdict::Proved(Proved {
                on: [x, y],
                dist: x.max(y),
                def: None,
                read: None,
            });
        }
        if s.knots
            && let Some((k, axis, at)) = self.straddle(a, b)
        {
            return Verdict::Knot { k, axis, at };
        }
        if s.turns
            && let Some((k, axis)) = self.turn(a, b)
        {
            return Verdict::Turn { k, axis };
        }
        let c = Hermite::new(a.p, a.t, b.p, b.t);
        let delta = span_length(a.p, a.t, b.p, b.t);
        let pc = [0, 1].map(|k| {
            let (Some(&ua), Some(&ub)) = (a.uv.get(k), b.uv.get(k)) else {
                return [Point2::new(0.0, 0.0); 4];
            };
            let (Some(&va), Some(&vb)) = (a.vel.get(k), b.vel.get(k)) else {
                return [ua; 4];
            };
            bez2(ua, va, ub, vb, delta)
        });
        if tied {
            return Verdict::Split {
                conceded: None,
                stuck: false,
            };
        }
        if self.rule.samples() {
            return self.sampled_span(a, b, s, &c, &pc, nodes);
        }
        // The named site `Owed::TacnodeSpan` (row PF5124; Prove arm pending, so Prove takes
        // the sampled arm too and the march's answer owes the code, [`March::tacnode`]): a
        // span with both ends in the pin's zone of a torus/cylinder tacnode, where the two
        // branches lie within the coincidence of each other near the contact and no Krawczyk
        // test isolates one, takes the pin's span test, as the pin's tracer reads the
        // branches there by their closed form (`step_on_torus_cylinder_tacnode`). Chosen up
        // front from where the ends lie.
        if self
            .tacnode
            .is_some_and(|t| t.holds(a.p, 0.0) && t.holds(b.p, 0.0))
        {
            return self.sampled_span(a, b, s, &c, &pc, nodes);
        }
        let [pa, pb] = &pc;
        // The second surface's residual only where the first's
        // passed (either failing splits the span alike).
        let bar = RESIDUAL * self.tol;
        let first = self
            .residual(0, a, b, pa, &c, delta, 2)
            .filter(|&x| x <= bar);
        let second = match first {
            Some(_) => self.residual(1, a, b, pb, &c, delta, 2),
            None => None,
        };
        // The bound by the nearest node, and whether the span lies no nearer it than its
        // own length (so no split shrinks that bound by half).
        let (direct, stuck) = by_node(&c, nodes);
        let gap = gap_span(a, b);
        let on = match (first, second) {
            (Some(x), Some(y)) if x <= bar && y <= bar => [x, y],
            // A gap span off the surfaces past the bar keeps the node's bound should its
            // split find no middle (row PF2548), a concession, not a retry: a point of the
            // intersection lies within the node's error `e` of the node, so every point of
            // the span lies within `direct` (`e` plus its hull's farthest point from the
            // node) of it, and so of each surface. That holds as far as `e` does, and `e` is
            // the node's reach from the surfaces' quadratic parting there (`NodeRec::err`),
            // not an enclosure: the same `e` every node bound below reads, no more proved
            // here than there (certifying it is row PF2555). The bound is as wide as `e`,
            // and every caller reads it as a loose branch; before, the whole pair was
            // refused for a span beside a near-tangent crossing that no split can shorten.
            _ if gap && direct.is_finite() => {
                return Verdict::Split {
                    conceded: Some(Proved {
                        on: [direct; 2],
                        dist: direct,
                        def: None,
                        read: None,
                    }),
                    stuck: false,
                };
            }
            _ => {
                return Verdict::Split {
                    conceded: None,
                    stuck: false,
                };
            }
        };
        let reach = c.b.iter().fold(0.0_f64, |r, q| r.max(q.max_dimension()));
        let (near, cap) = node_reach(self.tol, reach);
        // A span both of whose ends lie in a crossing stretch's coincidence strip (row
        // PF3006, ruling 12-12 "march into a crossing strip") is proved against the walls,
        // not by the Krawczyk test: there the walls stand within the coincidence across the
        // strip, so a point within it of both lies up to `tol / rate` from their crossing and
        // the test's bound is about the strip's width by nature, never within its bar; but
        // the span's residuals `on` enclose it over its whole length within the coincidence
        // of both surfaces, the invariant the edge must hold, and the stretch stands for the
        // section there (the wedge beside it is recorded removed, `Pair::strip`). Chosen up
        // front from where the ends lie, not after a failed test. A span ending at a node in
        // the strip (the touch the section runs up into) is proved so too: the node's bound
        // (its error, the coincidence, plus the span's reach) holds no tighter there, and
        // the walls proof is the same enclosure of the span as away from it.
        if let Some((_, aim)) = self.walls_span(a, b) {
            let [oa, ob] = on;
            let proved = Proved {
                on,
                dist: oa.max(ob),
                def: None,
                read: None,
            };
            // Looser than the caller's aim, or the strip's (ruling 12-12 option (i)): split
            // as a Krawczyk bound is (below), at wall points; but only a span ending at no
            // node (ruling 12-12 after wedge-open-10 (b)). At the touch node the span's bound
            // is floored by the node's tangent term, which no split shrinks: such a span is
            // left above the aim, not kept by the refit, and refitted with the rest of its
            // branch.
            // perf: the strip's aim adds wall-point splits to the strip spans of a rim
            // curves' march (PF3006; counts in docs/research/88 PF3006 slice 2).
            if s.depth < NODE_DEPTH
                && a.node.is_none()
                && b.node.is_none()
                && aim.is_some_and(|aim| proved.dist > aim)
            {
                return Verdict::Split {
                    conceded: Some(proved),
                    stuck: false,
                };
            }
            return Verdict::Proved(proved);
        }
        let k = if a.node.is_some() || b.node.is_some() {
            None
        } else {
            self.krawczyk(&c, &pc, on, a.t + b.t, [a, b])
        };
        // Where the sides are nets standing for other surfaces within stated gaps (row
        // PF2656): the same test with each side's residual widened by its gap, after the
        // residual's bar, which judges the reads alone (no split shrinks a gap). It proves a
        // crossing of the surfaces stood for (existence; the Jacobian is the nets', so not
        // uniqueness), its boxes held inside the nets' knots, where the gaps hold: a span at
        // a net's rim, whose boxes reach past the knots, has no such bound (its section is
        // recorded Sampled, `Owed::NetGap`; a certified rim term is row PF2997). Only the
        // Krawczyk test's bound carries the gaps: a node's bound or a corner's bracket holds
        // of the reads only, so a span they prove has no such bound.
        // perf: a second Krawczyk test per span the first proves, on net pairs only.
        let def = match (k, self.gaps) {
            (Some(_), Some(g)) => self.krawczyk_by(&c, &pc, on, a.t + b.t, [a, b], Some(g)),
            _ => None,
        };
        // Beside a crossing corner, the span's bracket (row PF2533): a second proof of the
        // same bound, read from each surface's enclosed height over the corner's plane, where the Krawczyk test's
        // inverse Jacobian grows as one over the surfaces' angle. Both are proofs; the span
        // keeps the tighter.
        // perf: per span within a crossing corner's reach, a Hessian enclosure per quadrant
        // of both nets and up to `BRACKET_PIECES` sign tests a side.
        let k = [k, self.bracket(&c, [a.uv[0], a.uv[1]], on)]
            .into_iter()
            .flatten()
            .reduce(f64::min);
        let dist = k.unwrap_or(f64::INFINITY).min(direct);
        if dist <= DISTANCE * self.tol {
            let proved = Proved {
                on,
                dist,
                def,
                read: None,
            };
            // Proved to the march's own bar but looser than the caller needs (`aim`): split,
            // keeping this bound should the split not close, and from `NODE_DEPTH` splits
            // keep it (a bound its vertices' own errors dominate no split shrinks), as the
            // node-side bounds below are kept (row PF1556).
            let [oa, ob] = on;
            let wide = self.aim.is_some_and(|aim| dist.max(oa).max(ob) > aim);
            // perf: the aim splits add vertices (a general pair +17.6% instructions).
            if wide && s.depth < NODE_DEPTH {
                return Verdict::Split {
                    conceded: Some(proved),
                    stuck: false,
                };
            }
            return Verdict::Proved(proved);
        }
        // Proved, but looser: by the test where the residual's ends dominate it (the
        // vertices' own coincidence over the conditioning by a near node, which no split
        // shrinks), or by the distance to a node.
        // A stuck span the test ran on is split once more before it keeps the bound by
        // the node: no split halves that bound, but the halves may close the test.
        let late = s.depth >= NODE_DEPTH;
        let retry =
            late && stuck && k.is_none() && !s.stuck && a.node.is_none() && b.node.is_none();
        let conceded = (k.is_some() || direct <= cap || gap).then_some(Proved {
            on,
            dist,
            def,
            read: None,
        });
        // A span beside a node whose bound by the node is past the caller's aim is split on
        // past `NODE_DEPTH` (row PF2451): its half away from the node may close the test, and
        // the half beside it is bounded by its own, shorter reach. It stops where the
        // resolution or the corrector stops the split (`Self::certify`), keeping its bound by
        // the node. Only the node-side spans pay it (`Away`).
        // perf: about log2(reach / resolution) more splits per node end where an aim is
        // given (26766's gate ask f3 x f5: 7 per node end).
        if late
            && (a.node.is_some() || b.node.is_some())
            && self.aim.is_some_and(|aim| dist > aim)
            && conceded.is_some()
        {
            return Verdict::Split {
                conceded,
                stuck: false,
            };
        }
        // A span away from the nodes that the test proved, but past what the caller needs of the
        // run, is split on past `NODE_DEPTH` while that gains (#1968): beside a near-tangent
        // place a few short spans kept a loose bound there, and the whole run was refused for
        // them. It stops where a split gains nothing, and in `certify` at the least distance the
        // test can prove over the run and where the run's deeper splits are spent.
        // perf: only the spans past the need pay it, and only under a caller that states one.
        if late
            && k.is_some()
            && self
                .need
                .is_some_and(|need| up(dist + up(gamma(64) * reach)) > need)
            && dist <= GAIN * s.parent
            && let Some(p) = conceded
        {
            return Verdict::Deeper(p);
        }
        if late
            && (k.is_some() || direct <= near || (stuck && !retry))
            && let Some(p) = conceded
        {
            return Verdict::Proved(p);
        }
        Verdict::Split {
            conceded,
            stuck: retry,
        }
    }

    /// The greatest [`point_floor`] over the vertices `vs`: the least distance to the
    /// intersection the test can prove of a run through them all. 0 where a side has no NURBS
    /// form or no vertex gives a floor. One unit a vertex.
    fn least(&mut self, vs: &[Vert]) -> Result<f64, SsiError> {
        let mut least = 0.0_f64;
        for v in vs {
            self.budget.charge(1)?;
            self.stop.check()?;
            if let (Some(na), Some(nb)) = (&self.side(0).n, &self.side(1).n)
                && let Some(d) = point_floor([na, nb], v.uv)
            {
                least = least.max(d);
            }
        }
        Ok(least)
    }

    /// The sampled arm of `DecisionSite::MarchCert` for the span from `a` to `b` (its cubic
    /// `c` and pcurves' Bézier points `pc`), past the knot-line and turn cuts, which it keeps
    /// (the march's `Rule`): the pin's span test (`SurfaceIntersector::test_span_accuracy`) in
    /// place of the residual enclosure and the Krawczyk test. The span is taken where its
    /// samples read each surface within the residual's bar and the intersection within the
    /// distance's ([`sampled::span_reading`]) and, on a span longer than the coincidence, its
    /// ends' tangents turn by at most the pin's 20 degrees ([`sampled::PIN_SPAN_TURN`]); else
    /// it is split at its middle, as the pin halves a step it rejects. The caller's aim splits
    /// it as under Prove. A span the split cannot shorten (the resolution, or no middle vertex)
    /// keeps what its samples read where they read both surfaces within the residual's bar,
    /// or a gap span's bound by its node, where the Prove arm keeps its own (the same route,
    /// so a sampled result is marked, not refused, where Prove builds); one with neither
    /// refuses its run as under Prove. From [`NODE_DEPTH`] splits a span within a node's near
    /// reach keeps that, as under Prove.
    fn sampled_span(
        &mut self,
        a: &Vert,
        b: &Vert,
        s: &Span,
        c: &Hermite,
        pc: &[[Point2; 4]; 2],
        nodes: &[(Point3, f64)],
    ) -> Verdict {
        let [ba, bb] = pc;
        // the ends and the pin's inner samples (`span_reading`); the ends are the vertices
        let at = |s: f64| {
            if s <= 0.0 {
                (a.p, a.uv)
            } else if s >= 1.0 {
                (b.p, b.uv)
            } else {
                (c.point(s), [eval2(ba, s), eval2(bb, s)])
            }
        };
        let walls = [self.side(0).s, self.side(1).s];
        // which way round the walls cross along the walk, as an end on the curve tells it
        let way = [a, b].into_iter().find(|v| v.node.is_none()).and_then(|v| {
            let ([wa, wb], [ua, ub]) = (walls, v.uv);
            let (na, nb) = (rims::normal(wa, ua), rims::normal(wb, ub));
            let along = na?.cross(nb?).dot(v.t);
            (along != 0.0).then(|| along.signum())
        });
        let read = sampled::span_reading(at, walls, way, self.tol);
        // `Owed::TacnodeSpan`'s site (row PF5124, chosen up front from where the ends lie, as
        // in `span`): a span in the pin's zone of a torus/cylinder tacnode reads its distance
        // from the intersection off the branch's closed form (`Tacnode::off_branch`), as
        // its vertices are placed by it, not by the first-order reading: beside the contact
        // the surfaces lie within far less than the coincidence of each other across the
        // branch, so a residual over the vanishing angle between them reads neither way
        // true (a span 4.7e-6 off its branch 2e-3 from the contact read 2e-9, with residuals
        // of 1e-11).
        let read = match self.tacnode {
            Some(t) if t.holds(a.p, 0.0) && t.holds(b.p, 0.0) => read.and_then(|r| {
                let off = if t.along(a.p).abs() >= t.along(b.p).abs() {
                    a.p
                } else {
                    b.p
                };
                let d = t.off_branch(
                    &core::array::from_fn::<_, { sampled::SPAN_POINTS }, _>(|i| {
                        at(sampled::span_point([0.0, 1.0], i)).0
                    }),
                    off,
                )?;
                let inner = d
                    .iter()
                    .skip(1)
                    .take(sampled::SPAN_POINTS - 2)
                    .fold(0.0_f64, |m, &x| m.max(x));
                Some(sampled::SpanReading {
                    dist: inner,
                    bound: (r.bound.0, sampled::record(&d)),
                    ..r
                })
            }),
            _ => read,
        };
        let (direct, _) = by_node(c, nodes);
        let bar = RESIDUAL * self.tol;
        let turned = (b.p - a.p).length() > self.tol
            && a.t.dot(b.t) < scx_num::fmath::cos(sampled::PIN_SPAN_TURN);
        // A span both of whose ends lie in a crossing stretch's coincidence strip is taken by
        // its samples' distances from the two walls, as the Prove arm proves it (`span`): the
        // crossing is known no finer than the strip there, and at a touch, where the walls'
        // angle vanishes, the distance over that angle has no bound, so no split brought it
        // within the bar and the span was halved down to the resolution (row PF7392: 7,700
        // knots in the last 0.1 before a loft's touch).
        let strip = self.walls_span(a, b);
        // Not where a sample is on another crossing than the span's (row PF8424).
        let read = read.filter(|r| r.held(strip.is_some(), self.tol));
        let read = read.map(|r| match strip {
            Some(_) => {
                let ([oa, ob], [ba, bb]) = (r.on, r.bound.0);
                sampled::SpanReading {
                    dist: oa.max(ob),
                    bound: (r.bound.0, ba.max(bb)),
                    ..r
                }
            }
            None => r,
        });
        if let Some(r) = read
            && !turned
            && r.on.iter().all(|&o| o <= bar)
            && r.dist <= DISTANCE * self.tol
        {
            // recorded within what the span's points read with the sag between them (row
            // PF3824), taken by the pin's test of its inner samples
            let (on, dist) = r.bound;
            let proved = Proved {
                on,
                dist,
                def: None,
                read: Some((r.on, r.dist)),
            };
            let [oa, ob] = r.on;
            // in the strip the strip's own aim too, but at no node: both as under Prove
            let aim = match strip {
                Some(_) if a.node.is_some() || b.node.is_some() => None,
                Some((_, aim)) => aim,
                None => self.aim,
            };
            let wide = aim.is_some_and(|aim| r.dist.max(oa).max(ob) > aim);
            if wide && s.depth < NODE_DEPTH {
                return Verdict::Split {
                    conceded: Some(proved),
                    stuck: false,
                };
            }
            return Verdict::Proved(proved);
        }
        // What a span that fails keeps should its split find no middle, conceded where the
        // Prove arm concedes (`span`): a span whose samples read both surfaces within the
        // residual's bar keeps that reading (or its bound by a node, if tighter), as a span
        // whose residuals pass keeps its looser test bound; one off a surface past the bar
        // keeps only a gap span's bound by its node (row PF2548), else nothing, so a split
        // with no middle refuses the run as under Prove (a run through vertices of two
        // different branches has no middle on the chord between them, and its samples read
        // the surfaces a whole radius off).
        // A span that ends at a touch of a crossing stretch, its other end outside the strip,
        // is conceded at no more than its distance from the two walls: beside the touch they
        // part by less than the coincidence, and its distance from the section, a residual over
        // their vanishing angle, says how far aside the section turns, not how far the span is
        // off them (row PF7452: 0.055 recorded on a span within 1.05e-5 of both). Only what it
        // keeps when no split helps is read so: it is split on as before. The branch then claims
        // its distance from the surfaces alone ([`Self::is_held_to_walls`]).
        let gap = gap_span(a, b);
        let at_touch = self.ends_at_strip_node([a, b]);
        let held = |[x, y]: [f64; 2]| if at_touch { x.max(y) } else { f64::INFINITY };
        let conceded = match read {
            Some(r) if r.on.iter().all(|&o| o <= bar) => Some(Proved {
                on: r.bound.0,
                dist: r.bound.1.min(direct).min(held(r.bound.0)),
                def: None,
                read: Some((r.on, r.dist.min(direct).min(held(r.on)))),
            }),
            _ if gap && direct.is_finite() => Some(Proved {
                on: [direct; 2],
                dist: direct,
                def: None,
                read: None,
            }),
            _ => None,
        };
        let reach = c.b.iter().fold(0.0_f64, |r, q| r.max(q.max_dimension()));
        let (near, _) = node_reach(self.tol, reach);
        if s.depth >= NODE_DEPTH
            && direct <= near
            && let Some(p) = conceded
        {
            return Verdict::Proved(p);
        }
        Verdict::Split {
            conceded,
            stuck: false,
        }
    }

    /// Whether an end of a span is a node inside the coincidence strip of a crossing stretch.
    fn ends_at_strip_node(&mut self, ends: [&Vert; 2]) -> bool {
        ends.into_iter()
            .any(|v| v.node.is_some() && self.strip_at(&v.uv).is_some())
    }

    /// Whether the span between `ends`, taken as `p`, may state its distance from the walls in
    /// place of the section's (`sampled_span`): one that ends at a node in a crossing stretch's
    /// strip, taken by its samples, and stating no more than they read off the walls.
    fn is_held_to_walls(&mut self, ends: [&Vert; 2], p: &Proved) -> bool {
        let [x, y] = p.on;
        p.read.is_some() && p.dist <= x.max(y) && self.ends_at_strip_node(ends)
    }

    /// The bound the span `c` (first vertex at `uv`, residuals `on`) is proved within by
    /// a crossing corner's bracket (row PF2533, [`super::Corner::bracket`]), within the
    /// march's bar (a bound looser than the caller's aim is then split on as the Krawczyk
    /// test's is), the tightest over the corners whose reach holds it.
    fn bracket(&self, c: &Hermite, uv: [Point2; 2], on: [f64; 2]) -> Option<f64> {
        let room = DISTANCE * self.tol;
        self.corners
            .iter()
            .flatten()
            .filter_map(|(k, cap)| k.bracket(&c.b, uv, on, room, *cap))
            .reduce(f64::min)
    }

    /// A knot line of either surface strictly between the span's ends that the march cuts at
    /// ([`Self::cuts_at`]): the one nearest the middle.
    fn straddle(&self, a: &Vert, b: &Vert) -> Option<(usize, usize, f64)> {
        let mut best: Option<(f64, (usize, usize, f64))> = None;
        for k in 0..2 {
            let Some(n) = self.side(k).n.as_deref() else {
                continue;
            };
            let d = n.domain();
            for (axis, pa) in [(0, ParamAxis::U), (1, ParamAxis::V)] {
                let kv = n.knot_vector(pa);
                let (lo, hi) = if axis == 0 {
                    (d.x_min(), d.x_max())
                } else {
                    (d.y_min(), d.y_max())
                };
                let (x0, x1) = (coord(&a.uv, k, axis), coord(&b.uv, k, axis));
                let (l, h) = (x0.min(x1), x0.max(x1));
                if h <= l {
                    continue;
                }
                let mid = 0.5 * (l + h);
                for (at, mult) in kv.breakpoints_from(l).take_while(|&(at, _)| at < h) {
                    if at <= l || at <= lo || at >= hi {
                        continue;
                    }
                    if !self.cuts_at(kv.degree(), mult) {
                        continue;
                    }
                    let off = (at - mid).abs() / (h - l);
                    if best.is_none_or(|(o, _)| off < o) {
                        best = Some((off, (k, axis, at)));
                    }
                }
            }
        }
        best.map(|(_, x)| x)
    }

    /// Whether `v` lies exactly on a knot line of either surface that [`Self::straddle`]
    /// cuts at (strictly inside the domain, [`Self::cuts_at`]).
    fn on_a_line(&self, v: &Vert) -> bool {
        self.lines_on(v).next().is_some()
    }

    /// Whether two knot lines of one family that [`Self::straddle`] cuts at pass `v` within the
    /// resolution, and the net's speed across one of them doubles there or more.
    ///
    /// The change of speed is what the short spans cannot take up when a vertex is put between two
    /// lines: seen from 2.5-fold up; without one (a knot of a smooth label, a small kink) they can. A
    /// change of less than [`sampled::LEAST`] over the wider cell is rounding: beside a pole every line
    /// of the one family passes `v`, and the speed across them is next to none.
    ///
    /// The knots walked on the way to those lines are paid for ([`sampled::Reads`]).
    // perf: read only for a vertex on a line that a solved cut lands beside.
    fn crowded(&mut self, v: &Vert) -> Result<bool, SsiError> {
        let mut reads = sampled::Reads::default();
        for k in 0..2 {
            let Some(n) = self.side(k).n.clone() else {
                continue;
            };
            for (axis, pa) in [(0, ParamAxis::U), (1, ParamAxis::V)] {
                let (d, kv) = (n.domain(), n.knot_vector(pa));
                let (lo, hi) = if axis == 0 {
                    (d.x_min(), d.x_max())
                } else {
                    (d.y_min(), d.y_max())
                };
                // the nearest two before the vertex, and from it on
                let x = coord(&v.uv, k, axis);
                let mut before = kv.breakpoints_down_from(x).filter(|b| b.0 < x);
                let mut on = kv.breakpoints_from(x);
                let ways: [&mut dyn Iterator<Item = (f64, usize)>; 2] = [&mut before, &mut on];
                let mut near: Vec<f64> = Vec::new();
                for way in ways {
                    let mut lines = 0;
                    for (at, mult) in way {
                        reads.pay(mult as u64, self.budget, self.stop)?;
                        if !(lo < at && at < hi && self.cuts_at(kv.degree(), mult)) {
                            continue;
                        }
                        if self.moved(v, k, axis, at).is_some_and(|d| d <= self.res) {
                            near.push(at);
                        }
                        lines += 1;
                        if lines == 2 {
                            break;
                        }
                    }
                }
                let leaps = |x: f64| {
                    let mut uv = v.uv;
                    set_coord(&mut uv, k, axis, x);
                    self.across(k, axis, uv).is_some_and(|[a, b]| {
                        let speed = |e: &Eval| if axis == 0 { e.su } else { e.sv }.length();
                        let (a, b) = (speed(&a), speed(&b));
                        a.max(b) >= 2.0 * a.min(b)
                            && (a - b).abs() * sampled::wider_cell(kv, x) > sampled::LEAST
                    })
                };
                if near.len() > 1 && near.iter().any(|&x| leaps(x)) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// `v`, on one knot line, solved on along it until its two surfaces' points meet to rounding;
    /// `None` where it lies there already, where it is on no line or two, and where the corrector
    /// finds no such point.
    fn finest(&self, v: &Vert) -> Option<Vert> {
        let mut lines = self.lines_on(v);
        let (k, axis) = lines.next()?;
        if lines.next().is_some() {
            return None;
        }
        let at = coord(&v.uv, k, axis);
        let Corr::Done(st) = self.correct_to(v.uv, Fix::Edge { k, axis, at }, self.tol, 0.0) else {
            return None;
        };
        if st.uv == v.uv {
            return None;
        }
        let fr = frame(&st)?;
        let sign = if fr.t.dot(v.t) >= 0.0 { 1.0 } else { -1.0 };
        Some(Self::vert(&st, &fr, sign))
    }

    /// The knot lines `(surface, axis)` that `v` lies exactly on, as [`Self::on_a_line`].
    fn lines_on<'s>(&'s self, v: &'s Vert) -> impl Iterator<Item = (usize, usize)> + 's {
        (0..2).flat_map(move |k| {
            let n = self.side(k).n.as_deref();
            [(0, ParamAxis::U), (1, ParamAxis::V)]
                .into_iter()
                .filter(move |&(axis, pa)| {
                    let Some(n) = n else {
                        return false;
                    };
                    let d = n.domain();
                    let kv = n.knot_vector(pa);
                    let (lo, hi) = if axis == 0 {
                        (d.x_min(), d.x_max())
                    } else {
                        (d.y_min(), d.y_max())
                    };
                    let x = coord(&v.uv, k, axis);
                    let mult = kv.multiplicity(x);
                    x > lo && x < hi && mult > 0 && self.cuts_at(kv.degree(), mult)
                })
                .map(move |(axis, _)| (k, axis))
        })
    }

    /// Vertex `v`, on exactly one knot line, re-solved onto the knot line `at` of surface `k`
    /// across `axis` as well (PF2521): its parameters on both lines, the two free ones (one
    /// along each line) solved by Gauss-Newton to the nearest points of the two surfaces
    /// there, its point their middle, from `v`'s own parameters with the cut's coordinate
    /// put on its line. Only a step that brings the points nearer is taken, so the gap ends
    /// no wider than the plain move ([`Self::moved`]); the steps stop as the corrector's do
    /// (a correction at the rounding of the parameters, or one past half the last).
    ///
    /// [`Join::Both`] where the gap left meets the corrector's own bar for a solved vertex
    /// (the caller's aim at the surfaces' angle, [`March::correct`]). [`Join::Apart`] only
    /// where no vertex on both lines exists, decided: `v` is on the cut's own line family
    /// (two lines of one family never meet) or already on two lines (a third leaves one
    /// free coordinate for three equations), or the solve converged (a step at the rounding
    /// of the parameters, or the gap's gradient along both free coordinates within its
    /// rounding: the nearest points of the two lines) with the gap past the bar, so no point
    /// on both lines is a solved point of the intersection; the caller then keeps slice 1's
    /// handling (PF2507's `beside` bar). Any other end refuses `Uncertified` at `v`: a solve
    /// that stopped short (a singular or diverging step, a step off the surfaces, or no
    /// frame at the vertex) decides nothing.
    fn on_both_lines(&self, v: &Vert, k: usize, axis: usize, at: f64) -> Result<Join, SsiError> {
        let refuse = SsiError::Uncertified { at: v.p };
        let mut lines = self.lines_on(v);
        let Some((k1, a1)) = lines.next() else {
            return Err(refuse);
        };
        if lines.next().is_some() || (k1, a1) == (k, axis) {
            return Ok(Join::Apart);
        }
        let fixed = [2 * k1 + a1, 2 * k + axis];
        let free: Vec<usize> = (0..4).filter(|i| !fixed.contains(i)).collect();
        let &[f0, f1] = free.as_slice() else {
            return Ok(Join::Apart);
        };
        let mut uv = v.uv;
        set_coord(&mut uv, k, axis, at);
        let Some(mut st) = self.state(uv) else {
            return Err(refuse);
        };
        // The column of free coordinate `i` in d(S_A - S_B).
        let column = |st: &State, i: usize| -> Vec3 {
            let [ja, jb] = &st.j;
            match i {
                0 => ja.su,
                1 => ja.sv,
                2 => -jb.su,
                _ => -jb.sv,
            }
        };
        // The gap's rounding at `st` (the corrector's floor) and whether its gradient along
        // both free coordinates is within it: the nearest points of the two lines.
        let floor = |st: &State| {
            let [ja, jb] = st.j;
            16.0 * f64::EPSILON * ja.p.max_dimension().max(jb.p.max_dimension())
        };
        let nearest = |st: &State| {
            let [ja, jb] = st.j;
            let d = ja.p - jb.p;
            let f = floor(st);
            [f0, f1].iter().all(|&i| {
                let c = column(st, i);
                c.dot(d).abs() <= c.length() * f
            })
        };
        let mut last = f64::INFINITY;
        let mut iter = 0_usize;
        let mut settled = false;
        loop {
            let [ja, jb] = st.j;
            let d = ja.p - jb.p;
            let (c0, c1) = (column(&st, f0), column(&st, f1));
            let (m00, m01, m11) = (c0.dot(c0), c0.dot(c1), c1.dot(c1));
            let (r0, r1) = (-c0.dot(d), -c1.dot(d));
            let det = m00 * m11 - m01 * m01;
            if !(det.is_finite() && det > 0.0) {
                break;
            }
            let (x0, x1) = ((r0 * m11 - r1 * m01) / det, (r1 * m00 - r0 * m01) / det);
            let size = x0.abs().max(x1.abs());
            if !size.is_finite() || (iter >= 2 && size > 0.5 * last) {
                break;
            }
            let mut next = st.uv;
            let add = |uv: &mut [Point2; 2], i: usize, dx: f64| {
                let (kk, ax) = (i / 2, i % 2);
                set_coord(uv, kk, ax, coord(uv, kk, ax) + dx);
            };
            add(&mut next, f0, x0);
            add(&mut next, f1, x1);
            let next = self.clamp(next);
            let Some(n) = self.state(next) else {
                break;
            };
            if n.gap >= st.gap {
                // PF3658: a step the gap did not shorten, whose first-order shortening of the
                // gap lies within the gap's rounding, is converged: the lines meet nearest
                // here, to rounding. Where the two lines run nearly parallel their columns
                // are nearly so too, and the step to clear a residual gradient within a few
                // roundings is long along the lines while it moves the gap by nothing:
                // the gradient test (`nearest`) does not close, though no step can do better.
                let shorter = (c0.dot(d) * x0 + c1.dot(d) * x1) / st.gap;
                settled = st.gap > 0.0 && shorter.abs() <= floor(&st);
                break;
            }
            let scale = next
                .iter()
                .map(|w| w.x.abs().max(w.y.abs()))
                .fold(0.0_f64, f64::max)
                + 1.0;
            st = n;
            if size <= 4.0 * f64::EPSILON * scale {
                settled = true;
                break;
            }
            last = size;
            iter += 1;
        }
        // The corrector's bar for a solved vertex (`correct_to`'s `gtol`).
        let [ja, jb] = st.j;
        let (Some(na), Some(nb)) = (ja.normal(), jb.normal()) else {
            return Err(refuse);
        };
        let sin = na.cross(nb).length();
        let gap_tol = self.aim.map_or(self.tol, |aim| aim.min(self.tol));
        if st.gap <= (0.25 * gap_tol * sin).max(floor(&st)) {
            let Some(fr) = frame(&st) else {
                return Err(refuse);
            };
            let sign = if fr.t.dot(v.t) >= 0.0 { 1.0 } else { -1.0 };
            return Ok(Join::Both(Self::vert(&st, &fr, sign)));
        }
        if settled || nearest(&st) {
            return Ok(Join::Apart);
        }
        Err(refuse)
    }

    /// The vertex where the span from `a` to `b` crosses the knot line `at` of surface `k`
    /// across `axis`; `None` when the corrector finds none between them.
    fn knot_vert(
        &mut self,
        a: &Vert,
        b: &Vert,
        k: usize,
        axis: usize,
        at: f64,
    ) -> Result<Option<Vert>, SsiError> {
        let (x0, x1) = (coord(&a.uv, k, axis), coord(&b.uv, k, axis));
        let f = ((at - x0) / (x1 - x0)).clamp(0.0, 1.0);
        let mut uv = Self::guess(a, b, f);
        set_coord(&mut uv, k, axis, at);
        self.solved(a, b, uv, Fix::Edge { k, axis, at })
    }

    /// Whether vertex `v` moved onto surface `k`'s knot line `at` across `axis` stays
    /// within the rounding of its point (the march's own allowance, `1024 eps` of the
    /// point's size): the vertex is on the line, its parameter a rounding off it. Only the
    /// one surface's parameter moves, so a wider move (up to the resolution) would leave the
    /// vertex off the intersection and its spans unproved. The move is read on surface `k`
    /// itself, from the vertex's own point there: a node vertex stands between the two
    /// surfaces' points, which may lie the resolution apart (a touch, row PF1102).
    fn on_line(&self, v: &Vert, k: usize, axis: usize, at: f64) -> bool {
        let rounding = 64.0 * 16.0 * f64::EPSILON * v.p.max_dimension();
        self.moved(v, k, axis, at).is_some_and(|d| d <= rounding)
    }

    /// How far vertex `v`'s point on surface `k` moves when its parameter is put on the knot
    /// line `at` across `axis`, read from its own point there (as [`Self::on_line`]); `None`
    /// where the surface has no point at either parameter.
    fn moved(&self, v: &Vert, k: usize, axis: usize, at: f64) -> Option<f64> {
        let mut uv = v.uv;
        set_coord(&mut uv, k, axis, at);
        let side = self.side(k);
        let point = |uv: &[Point2; 2]| uv.get(k).and_then(|&w| side.eval(w)).map(|e| e.p);
        point(&uv)
            .zip(point(&v.uv))
            .map(|(moved, own)| (moved - own).length())
    }

    /// Whether the span from `a` to `b` is proved against the walls (row PF3006, rulings 12-12
    /// "march into a crossing strip" and "PF3006 slice 2 (wedge-open-7 question)"): both ends
    /// lie in a crossing curve's coincidence strip ([`March::strip_of`]), a node end (the
    /// touch the section runs up into) included. The own wall of `a`'s strip.
    /// With the bound the caller needs of the span there: the tighter of the march's aim and
    /// the strips' ([`super::Along::aim`]).
    fn walls_span(&mut self, a: &Vert, b: &Vert) -> Option<(usize, Option<f64>)> {
        let (own, at_a) = self.strip_at(&a.uv)?;
        let (_, at_b) = self.strip_at(&b.uv)?;
        let aim = [self.aim, at_a, at_b]
            .into_iter()
            .flatten()
            .reduce(f64::min);
        Some((own, aim))
    }

    /// The vertex a span proved against the walls ([`Self::walls_span`], own wall `own`) is
    /// split at (ruling 12-12 "PF3006 slice 2 (wedge-open-7 question)"): the middle of a point
    /// of the own wall on the plane across the middle of the span's chord and its foot on the
    /// other wall, found from the middle of the ends' uv. The chord's plane, not the plane
    /// across the cubic's middle: at a touch node the span leaves along the node's null
    /// direction, which the section bends off within the strip, so the cubic's middle can lie
    /// past the own patch's side (the micron-moved rod: its plane met the wall only outside
    /// the patch); the chord's middle lies between the ends, which are in the strip.
    /// Inside the strip the walls stand within the coincidence across its width, so their
    /// crossing, the corrector's root, is ill-conditioned there (no finer than `tol / rate`)
    /// and the corrector may find none; a point within the coincidence of both walls is what
    /// the tolerance model asks of a vertex, and the span's walls proof asks no more. The
    /// distance between the two points (the state's gap) bounds the own point's distance to
    /// the other wall from above whatever the foot's accuracy, and is proved within the
    /// coincidence, rounding included; the vertex lies within half of it of each wall. The
    /// route is chosen up front from where the span's ends lie, never after the corrector
    /// fails. `None` where the plane meets the own wall nowhere near the guess, the foot is
    /// not found, the vertex leaves an extent or the strip, the gap is past the coincidence
    /// or the vertex is not strictly between `a` and `b`.
    fn wall_vert(&mut self, a: &Vert, b: &Vert, own: usize) -> Result<Option<Vert>, SsiError> {
        self.budget.charge(1)?;
        self.stop.check()?;
        let x0 = a.p.midpoint(b.p);
        let Some(n) = (b.p - a.p).normalized().map(Vec3::from) else {
            return Ok(None);
        };
        let [ua, ub] = a.uv;
        let [wa, wb] = b.uv;
        let mut uv = [ua.midpoint(wa), ub.midpoint(wb)];
        let other = usize::from(own == 0);
        let (Some(&u0), Some(&w0)) = (uv.get(own), uv.get(other)) else {
            return Ok(None);
        };
        let Some((u, p)) = self.onto_plane(own, u0, x0, n) else {
            return Ok(None);
        };
        let Some(w) = self.foot_from(other, w0, p) else {
            return Ok(None);
        };
        if let Some(x) = uv.get_mut(own) {
            *x = u;
        }
        if let Some(x) = uv.get_mut(other) {
            *x = w;
        }
        if self.left(&uv).is_some() || self.strip_of(&uv).is_none() {
            return Ok(None);
        }
        let Some(st) = self.state(uv) else {
            return Ok(None);
        };
        let [ja, jb] = &st.j;
        let reach = ja.p.max_dimension().max(jb.p.max_dimension());
        if up(st.gap + up(gamma(64) * reach)) > self.tol {
            return Ok(None);
        }
        let Some(fr) = frame(&st) else {
            return Ok(None);
        };
        let chord = b.p - a.p;
        let along = (st.p - a.p).dot(chord);
        if !(along > 0.0 && along < chord.dot(chord)) {
            return Ok(None);
        }
        let sign = if fr.t.dot(a.t + b.t) >= 0.0 {
            1.0
        } else {
            -1.0
        };
        Ok(Some(Self::vert(&st, &fr, sign)))
    }

    /// The point of surface `k` on the plane through `x0` across the unit `n`, by Newton from
    /// `u` on `(S(u) - x0) . n`, each step the least one in uv; met to a quarter of the
    /// coincidence as the corrector's plane is, and stopping as the corrector does (a step at
    /// the rounding of the parameters, or one past half the last). Its parameter and point.
    fn onto_plane(&self, k: usize, mut u: Point2, x0: Point3, n: Vec3) -> Option<(Point2, Point3)> {
        let side = self.side(k);
        let mut last = f64::INFINITY;
        let mut iter = 0_usize;
        loop {
            let e = side.eval(u)?;
            let f = (e.p - x0).dot(n);
            if f.abs() <= 0.25 * self.tol {
                return Some((u, e.p));
            }
            let (gu, gv) = (e.su.dot(n), e.sv.dot(n));
            let gg = gu * gu + gv * gv;
            if !(gg > 0.0 && gg.is_finite()) {
                return None;
            }
            let (du, dv) = (-f * gu / gg, -f * gv / gg);
            let size = du.abs().max(dv.abs());
            let scale = u.x.abs().max(u.y.abs()) + 1.0;
            if (iter >= 2 && size > 0.5 * last) || size <= 4.0 * f64::EPSILON * scale {
                return None;
            }
            u = Point2::new(u.x + du, u.y + dv);
            last = size;
            iter += 1;
        }
    }

    /// A foot of `p` on surface `k`, by Gauss-Newton from `w` (each step the least squares
    /// move of `[S_u S_v]` towards `p`, [`super::Eval::velocity`]), stopping as
    /// [`Self::onto_plane`] does, done at a step at the rounding of the parameters or of the
    /// points' size. Not the nearest point: any point of the surface bounds `p`'s distance to
    /// it from above, which is all [`Self::wall_vert`] reads.
    fn foot_from(&self, k: usize, mut w: Point2, p: Point3) -> Option<Point2> {
        let side = self.side(k);
        let mut last = f64::INFINITY;
        let mut iter = 0_usize;
        loop {
            let e = side.eval(w)?;
            let d = e.velocity(p - e.p)?;
            let size = d.x.abs().max(d.y.abs());
            let scale = w.x.abs().max(w.y.abs()) + 1.0;
            let floor = 16.0 * f64::EPSILON * p.max_dimension().max(e.p.max_dimension());
            if size <= 4.0 * f64::EPSILON * scale || (e.su * d.x + e.sv * d.y).length() <= floor {
                return Some(w);
            }
            if iter >= 2 && size > 0.5 * last {
                return None;
            }
            w = Point2::new(w.x + d.x, w.y + d.y);
            last = size;
            iter += 1;
        }
    }

    /// The vertex the corrector finds on the plane across the span's middle; `None` when
    /// it finds none between `a` and `b`.
    pub(super) fn mid_vert(&mut self, a: &Vert, b: &Vert) -> Result<Option<Vert>, SsiError> {
        // In the pin's zone of a torus/cylinder tacnode the middle is the branch's point by
        // its closed form halfway along the cylinder's axis (`Owed::TacnodeSpan`'s site, row
        // PF5124), where the corrector, from a guess between two branches lying within the
        // coincidence of each other, may land on either.
        if let Some(t) = self.tacnode
            && t.holds(a.p, 0.0)
            && t.holds(b.p, 0.0)
        {
            return self.tacnode_vert(&t, a, b);
        }
        self.plane_vert(a, b, 0.5)
    }

    /// The vertex halfway along the cylinder's axis between `a` and `b` on the tacnode's
    /// branch through the one farther from its contact, as the pin's step places it
    /// (`step_on_torus_cylinder_tacnode`): the closed form's point and tangent, with the
    /// point's feet on both surfaces, each within the pin's rounding of it. No corrector: near
    /// the contact the surfaces lie within far less than the coincidence of each other across
    /// the branch, so a solve on both from the point may stop well off the branch (row
    /// PF5124: 4.7e-6 across it 2e-3 from the contact, with residuals of 1e-11), where the
    /// closed form's point is on it.
    fn tacnode_vert(
        &mut self,
        t: &super::super::tacnode::Tacnode,
        a: &Vert,
        b: &Vert,
    ) -> Result<Option<Vert>, SsiError> {
        self.budget.charge(1)?;
        self.stop.check()?;
        let (xa, xb) = (t.along(a.p), t.along(b.p));
        let off = if xa.abs() >= xb.abs() { a.p } else { b.p };
        let Some((q, tangent)) = t.branch_point(off, 0.5 * (xa + xb)) else {
            return Ok(None);
        };
        let mut uv = Self::guess(a, b, 0.5);
        for (k, out) in uv.iter_mut().enumerate() {
            let [sa, sb] = &self.sides;
            let (s, e) = if k == 0 { (sa.s, sa.e) } else { (sb.s, sb.e) };
            match s.invert(q, Some(*out), Some(&e), self.budget, self.stop) {
                Ok(f) => *out = f.into_foot().at,
                Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(SsiError::Budget(x)),
                Err(scx_surface::SurfaceError::Stopped) => return Err(SsiError::Stopped),
                Err(_) => return Ok(None),
            }
            if (s.point(*out) - q).length() > t.rounding() {
                return Ok(None);
            }
        }
        let (Some(st), Some(d)) = (self.state(uv), tangent.normalized().map(Vec3::from)) else {
            return Ok(None);
        };
        let chord = b.p - a.p;
        let along = (st.p - a.p).dot(chord);
        if !(along > 0.0 && along < chord.dot(chord)) {
            return Ok(None);
        }
        let d = if d.dot(a.t + b.t) >= 0.0 { d } else { -d };
        let [ja, jb] = st.j;
        let (Some(va), Some(vb)) = (ja.velocity(d), jb.velocity(d)) else {
            return Ok(None);
        };
        Ok(Some(Vert {
            p: st.p,
            uv,
            t: d,
            vel: [va, vb],
            node: None,
            arrive: None,
            sided: false,
            limited: None,
        }))
    }

    /// Whether the inner vertex `v` is to give way to the cut `m` a knot line makes beside it, the
    /// span beyond `v` running to `z` (row PF8847).
    ///
    /// The corrector leaves a vertex off the curve by up to `d`, a quarter of the coincidence. Off
    /// by `d`, it bends a span of length `l` by about `6 d / l^2`, whatever the certificate bounds:
    /// 1.5e-8 over 6.6e-5 gave a curvature of 21 where the curve has 0.35, and a chamfer along
    /// the edge a kink. So `v` gives way where that could be more than the curve's own bend, and
    /// where `l` is at most a quarter of the span beyond. Run on to the cut that span is up to 1.25
    /// times as long, and on an arc of one curvature its cubic deviates by about `1.25^4` = 2.5
    /// times what it did (module docs, "The step", asks an eighth of the coincidence of it). That is
    /// an estimate, no bound: a stretch that was straight can pick up bend. So the span is tested
    /// again under the march's own rule, and split where it does not pass.
    /// Two vertices a cut never drops can still stand as near: a run's end, a node, and one
    /// already on a knot line.
    /// perf: one evaluation of both surfaces for a cut beside a much longer span.
    fn sliver(&self, z: &Vert, v: &Vert, m: &Vert) -> bool {
        let l = (m.p - v.p).length();
        if l > 0.25 * (v.p - z.p).length() {
            return false;
        }
        let d = 0.25 * self.aim.map_or(self.tol, |aim| aim.min(self.tol));
        self.state(v.uv)
            .and_then(|st| frame(&st))
            .is_some_and(|fr| l * l * fr.kappa <= 6.0 * d)
    }

    /// The vertex the corrector finds on the plane across the span at its parameter `s`;
    /// `None` when it finds none between `a` and `b`.
    fn plane_vert(&mut self, a: &Vert, b: &Vert, s: f64) -> Result<Option<Vert>, SsiError> {
        let c = Hermite::new(a.p, a.t, b.p, b.t);
        let x0 = c.point(s);
        let Some(n) = c.derivs(s).0.normalized().map(Vec3::from) else {
            return Ok(None);
        };
        let uv = Self::guess(a, b, s);
        self.solved(a, b, uv, Fix::Plane { x0, n })
    }

    /// Both pcurves' points at `s` of the span.
    fn guess(a: &Vert, b: &Vert, s: f64) -> [Point2; 2] {
        let delta = span_length(a.p, a.t, b.p, b.t);
        let [ua, ub] = a.uv;
        let [wa, wb] = b.uv;
        let [va, vb] = a.vel;
        let [xa, xb] = b.vel;
        [
            eval2(&bez2(ua, va, wa, xa, delta), s),
            eval2(&bez2(ub, vb, wb, xb, delta), s),
        ]
    }

    /// The corrector's vertex from `uv` with `fix`, oriented as the span, if strictly
    /// between `a` and `b` along its chord.
    fn solved(
        &mut self,
        a: &Vert,
        b: &Vert,
        uv: [Point2; 2],
        fix: Fix,
    ) -> Result<Option<Vert>, SsiError> {
        self.budget.charge(1)?;
        self.stop.check()?;
        let Corr::Done(st) = self.correct(uv, fix) else {
            return Ok(None);
        };
        let Some(fr) = frame(&st) else {
            return Ok(None);
        };
        let chord = b.p - a.p;
        let along = (st.p - a.p).dot(chord);
        if !(along > 0.0 && along < chord.dot(chord)) {
            return Ok(None);
        }
        let sign = if fr.t.dot(a.t + b.t) >= 0.0 {
            1.0
        } else {
            -1.0
        };
        Ok(Some(Self::vert(&st, &fr, sign)))
    }

    /// A vertex's terms of the span residual on surface `k` (the surface's point and tangent
    /// defect there): a function of the vertex alone, kept because a vertex ends the spans
    /// either side of it at every depth they are split to.
    fn end_terms(
        &mut self,
        k: usize,
        n: &NurbsSurface<3>,
        v: &Vert,
        other: &Vert,
        on: Option<[usize; 2]>,
    ) -> Option<(f64, f64)> {
        let uv = *v.uv.get(k)?;
        let piece = on.or_else(|| self.end_piece(k, n, v, other));
        let vel = *v.vel.get(k)?;
        let key = [
            k as u64,
            uv.x.to_bits(),
            uv.y.to_bits(),
            vel.x.to_bits(),
            vel.y.to_bits(),
            v.p.x.to_bits(),
            v.p.y.to_bits(),
            v.p.z.to_bits(),
            v.t.x.to_bits(),
            v.t.y.to_bits(),
            v.t.z.to_bits(),
            piece.map_or(0, |[a, b]| 1 + ((a as u64) << 32) + b as u64),
        ];
        if let Some(&hit) = self.ends.get(&key) {
            return Some(hit);
        }
        let pt = [iv(uv.x), iv(uv.y)];
        let j = match piece {
            Some(pc) => n.partials_over_piece::<1>(pc, pt, About::Middle).ok()?,
            None => jets::<1>(n, pt, 0)?,
        };
        let s = part(&j, 0, 0)?;
        let e = s - iv3(v.p - Point3::new(0.0, 0.0, 0.0));
        let d = part(&j, 1, 0)? * iv(vel.x) + part(&j, 0, 1)? * iv(vel.y) - iv3(v.t);
        let out = (mag3(e), mag3(d));
        self.ends.insert(key, out);
        Some(out)
    }

    /// The pieces of surface `k` the span from `v` toward `other` reads at `v`, where `v`
    /// lies on a knot line across which the first partials jump ([`Self::jumps`]): the
    /// piece on `other`'s side there (on its own side elsewhere); `None` off such lines,
    /// where the point's enclosure holds every piece meeting there.
    fn end_piece(
        &self,
        k: usize,
        n: &NurbsSurface<3>,
        v: &Vert,
        other: &Vert,
    ) -> Option<[usize; 2]> {
        let mut on = false;
        let mut pieces = [0usize; 2];
        for (axis, pa) in [(0, ParamAxis::U), (1, ParamAxis::V)] {
            let kv = n.knot_vector(pa);
            let d = kv.domain();
            let x = coord(&v.uv, k, axis);
            let y = coord(&other.uv, k, axis);
            let line = x > d.min()
                && x < d.max()
                && y != x
                && kv.multiplicity(x) >= kv.degree()
                && self.jumps(k, axis, v.uv);
            let side = if line {
                on = true;
                if y > x {
                    Approach::Above
                } else {
                    Approach::Below
                }
            } else if x >= d.max() {
                Approach::Below
            } else {
                Approach::Above
            };
            *pieces.get_mut(axis)? = kv.span(x, side).ok()?;
        }
        on.then_some(pieces)
    }

    /// The residual `|S_k(p(t)) - c(t)|` of the span on surface `k`, bounded (module
    /// docs): the Hermite interpolant of its ends' values and derivatives plus the
    /// interpolation error, of order four where the surface is three times differentiable
    /// over the span's box, else of order two.
    ///
    /// Where the span's box crosses a knot line of the surface that is not twice
    /// differentiable (row PF2601: a branch running along the line, its pcurve on both sides
    /// of it within rounding), no enclosure over the box serves the interpolation error.
    /// The surface there is, at each point, one of the pieces meeting in the box: each
    /// piece's polynomial, continued over the whole box, is smooth, so the residual of the
    /// span against each piece is bounded as above, its ends read on that piece, and the
    /// largest of these bounds holds against the surface. The route is chosen from the knot
    /// lines the box crosses, before any bound is tried: those across which the surface is not `smooth`
    /// times differentiable, two for a span the march splits. A span to a stated end is not split
    /// ([`Self::tied_bound`]), and the order-two form is no use to one that turns: its error is about
    /// the span's length times its turn, 2e-3 of a span of 3e-3 (row PF13366). It asks for three.
    fn residual(
        &mut self,
        k: usize,
        a: &Vert,
        b: &Vert,
        pc: &[Point2; 4],
        c: &Hermite,
        delta: f64,
        smooth: usize,
    ) -> Option<f64> {
        let n = self.side(k).n.clone()?;
        let bx = box2(pc);
        let gap = self.side(k).gap_over(bx);
        let on = match rough_pieces(&n, bx, smooth) {
            None => self.residual_on(k, &n, None, a, b, pc, c, delta),
            // Never empty: each axis lists the piece its range starts in.
            Some(pieces) => pieces.into_iter().try_fold(0.0_f64, |m, piece| {
                Some(m.max(self.residual_on(k, &n, Some(piece), a, b, pc, c, delta)?))
            }),
        };
        // How near the span is to the surface itself, a joined net's gap counted. That it holds a
        // crossing asks more ([`Self::krawczyk_by`]).
        on.map(|r| if gap > 0.0 { up(r + gap) } else { r })
            .filter(|r| r.is_finite())
    }

    /// [`Self::residual`] against the surface `n` (side `k`), or against its piece `piece`
    /// continued over the span's box.
    #[expect(clippy::too_many_arguments, reason = "the span's terms, one surface")]
    fn residual_on(
        &mut self,
        k: usize,
        n: &NurbsSurface<3>,
        piece: Option<[usize; 2]>,
        a: &Vert,
        b: &Vert,
        pc: &[Point2; 4],
        c: &Hermite,
        delta: f64,
    ) -> Option<f64> {
        let (e0, d0) = self.end_terms(k, n, a, b, piece)?;
        let (e1, d1) = self.end_terms(k, n, b, a, piece)?;
        let ends = up(e0.max(e1) + up(4.0 / 27.0 * delta * (d0 + d1)));
        let bx = box2(pc);
        let dl = iv(delta);
        let p = pc.map(|q| Vec2::new(iv(q.x), iv(q.y)));
        let [b0, b1, b2, b3] = p;
        let d1v = hull2(&[b1 - b0, b2 - b1, b3 - b2].map(|d| d * (iv(3.0) / dl)))?;
        let d2v =
            hull2(&[b2 - b1 - (b1 - b0), b3 - b2 - (b2 - b1)].map(|d| d * (iv(6.0) / (dl * dl))))?;
        let (pa, pb) = (d1v.x, d1v.y);
        let (pcx, pcy) = (d2v.x, d2v.y);
        let four = match piece {
            Some(pc) => n.partials_over_piece::<4>(pc, bx, About::Middle).ok(),
            None => jets::<4>(n, bx, 3),
        };
        if let Some(j) = four {
            let s = |i, m| part(&j, i, m);
            let w = fourth_weights(&p, dl)?;
            let e4 = s(4, 0)? * w.s40
                + s(3, 1)? * w.s31
                + s(2, 2)? * w.s22
                + s(1, 3)? * w.s13
                + s(0, 4)? * w.s04
                + s(3, 0)? * w.s30
                + s(2, 1)? * w.s21
                + s(1, 2)? * w.s12
                + s(0, 3)? * w.s03
                + s(2, 0)? * w.s20
                + s(1, 1)? * w.s11
                + s(0, 2)? * w.s02;
            let m4 = mag3(e4);
            if !m4.is_finite() {
                return None;
            }
            let d2 = delta * delta;
            return Some(up(ends + up(d2 * d2 / 384.0 * m4)));
        }
        let j = match piece {
            Some(pc) => n.partials_over_piece::<2>(pc, bx, About::Middle).ok()?,
            None => jets::<2>(n, bx, 2)?,
        };
        let s = |i, m| part(&j, i, m);
        let sq = |x: Ivl| x * x;
        let cb = c.b.map(|q| iv3(q - Point3::new(0.0, 0.0, 0.0)));
        let [c0, c1, c2, c3] = cb;
        let cdd =
            hull3(&[c2 - c1 - (c1 - c0), c3 - c2 - (c2 - c1)].map(|d| d * (iv(6.0) / (dl * dl))))?;
        let e2 = s(2, 0)? * sq(pa)
            + s(1, 1)? * (iv(2.0) * pa * pb)
            + s(0, 2)? * sq(pb)
            + s(1, 0)? * pcx
            + s(0, 1)? * pcy
            - cdd;
        let m2 = mag3(e2);
        let h2 = up((6.0 * (e0 + e1) + 4.0 * delta * (d0 + d1)) / (delta * delta));
        if !(m2.is_finite() && h2.is_finite()) {
            return None;
        }
        Some(up(ends + up(delta * delta / 8.0 * up(m2 + h2))))
    }

    /// The parametric Krawczyk test of the span (module docs): the distance from the span
    /// to a unique intersection point on the plane across it at each parameter, or `None`
    /// when the test fails.
    fn krawczyk(
        &self,
        c: &Hermite,
        pc: &[[Point2; 4]; 2],
        on: [f64; 2],
        along: Vec3,
        ends: [&Vert; 2],
    ) -> Option<f64> {
        self.krawczyk_by(c, pc, on, along, ends, None)
    }

    /// [`Self::krawczyk`], and with `gaps` (row PF2656) the same test for the surfaces the
    /// sides' reads stand for, each within its gap of its read at the same uv: each side's
    /// residual widened by its gap. The contraction then holds for the surfaces stood for:
    /// `x - Y F(x)` with their residual lies within `|Y| G` of the nets' (`G` the gaps'
    /// part of the residual), so by Brouwer's fixed-point theorem a crossing of theirs lies
    /// in the box. The Jacobian is still the nets', so the point is proved to exist, not to
    /// be unique. The residual's first three rows are one vector, `S_A - S_B`, whose length
    /// is at most the sum of the widened residuals, so each row of `Y` takes it by its own
    /// length (Cauchy-Schwarz: `|Y_i . F| <= |Y_i| |F|`), up to `sqrt 3` below the sum of
    /// the row's magnitudes the box form takes; the fourth row, the plane's, is at most half
    /// of it. The widened boxes must lie inside the nets' knots' boxes, where the gaps hold
    /// (no proof where one does not).
    ///
    /// Brouwer's theorem wants a continuous map, and where a widened box, as last made, meets a cut
    /// whose rows are apart ([`Torn`]) the surface is none. The test then speaks of the span's own
    /// side, carried on past the cut, and is a proof for a span that ends there across it
    /// ([`Self::up_to_torn`]); else, and with `gaps`, there is none.
    fn krawczyk_by(
        &self,
        c: &Hermite,
        pc: &[[Point2; 4]; 2],
        on: [f64; 2],
        along: Vec3,
        ends: [&Vert; 2],
        gaps: Option<[f64; 2]>,
    ) -> Option<f64> {
        let on = match gaps {
            Some([ga, gb]) => [up(on[0] + ga), up(on[1] + gb)],
            None => on,
        };
        let [b0, .., b3] = c.b;
        // Across the chord; across `along` (the ends' tangents) where the chord is too short
        // to have a direction.
        let nrm = Vec3::from((b3 - b0).normalized().or_else(|| along.normalized())?);
        let [na, nb] = [self.side(0).n.as_deref()?, self.side(1).n.as_deref()?];
        let [pa, pb] = pc;
        let (xa, xb) = (box2(pa), box2(pb));
        // The mid Jacobian from the boxes' first partials.
        // A span ending on a line its surface turns across reads its own piece there.
        let [ea, eb] = ends;
        let own = |k: usize, n: &NurbsSurface<3>| {
            self.end_piece(k, n, ea, eb).is_some() || self.end_piece(k, n, eb, ea).is_some()
        };
        let (fa, fb) = (
            Firsts::new(na, xa, own(0, na)),
            Firsts::new(nb, xb, own(1, nb)),
        );
        let ja = fa.over(xa)?;
        let jb = fb.over(xb)?;
        let mid = |v: Vec3<Ivl>| v.map(Ivl::mid);
        let cols = [
            mid(part(&ja, 1, 0)?),
            mid(part(&ja, 0, 1)?),
            -mid(part(&jb, 1, 0)?),
            -mid(part(&jb, 0, 1)?),
        ];
        let m = inv4(&jacobian(cols, nrm))?;
        let widen = |b: [Ivl; 2], r0: f64, r1: f64| {
            let [u, v] = b;
            [
                Ivl::checked(u.lo - r0, u.hi + r0),
                Ivl::checked(v.lo - r1, v.hi + r1),
            ]
        };
        let boxes = |on: [f64; 2]| {
            let fsum = up(on[0] + on[1]);
            let z: [f64; 4] = match gaps {
                None => spread(&m, [fsum, fsum, fsum, up(0.5 * fsum)]),
                Some(_) => m.map(|[r0, r1, r2, r3]| {
                    let len = up(up(r0 * r0 + r1 * r1 + r2 * r2).sqrt());
                    up(up(len * fsum) + up(r3.abs() * up(0.5 * fsum)))
                }),
            };
            let r = radius(z, [xa, xb]);
            let [r0, r1, r2, r3] = r;
            (z, r, widen(xa, r0, r1), widen(xb, r2, r3))
        };
        // The residuals count a joined net's gap from the surface where the span's own boxes reach
        // it ([`Apart`]). Where only the widened ones do, the crossing may lie there: it counts too.
        let (mut on, (mut z, mut r, mut wa, mut wb)) = (on, boxes(on));
        let [sa, sb] = [self.side(0), self.side(1)];
        if sa.gap_over(wa) > sa.gap_over(xa) || sb.gap_over(wb) > sb.gap_over(xb) {
            // Boxes wider yet may reach the other side's too, or further past an open end: no proof
            // where they reach more than is counted.
            let [ga, gb] = [sa.gap_counted(wa), sb.gap_counted(wb)];
            on = [up(on[0] + ga), up(on[1] + gb)];
            (z, r, wa, wb) = boxes(on);
            if !(sa.gap_over(wa) <= ga && sb.gap_over(wb) <= gb) {
                return None;
            }
        }
        let mut torn = [(0, sa, wa), (1, sb, wb)]
            .into_iter()
            .flat_map(|(k, sd, w)| {
                sd.torn
                    .iter()
                    .filter(move |t| t.meets(w))
                    .map(move |t| (k, t))
            });
        let cut = torn.next();
        if cut.is_some() && (torn.next().is_some() || gaps.is_some()) {
            return None;
        }
        // The bound with the offsets it was proved within: up to a cut, by its own test there.
        let proved = |(d, r): (f64, [f64; 4])| match cut {
            None => Some(d),
            Some((k, t)) => Some(d.max(self.up_to_torn(k, t, c, pc, ends, r)?)),
        };
        // With gaps, the widened boxes must lie inside each net's knots' box, where a read's
        // gap holds (row PF2656): past it, `jets` reads the end pieces continued.
        if gaps.is_some() && !(inside(na, wa) && inside(nb, wb)) {
            return None;
        }
        let ja = fa.over(wa)?;
        let jb = fb.over(wb)?;
        let first = |j: &SurfaceJet<[Ivl; 3], 1>| Some([part(j, 1, 0)?, part(j, 0, 1)?]);
        let (pa, pb) = (first(&ja)?, first(&jb)?);
        let test = Contraction { m, z, r, on, nrm };
        if let Some(found) = test.closes(pa, pb) {
            return proved(found);
        }
        // Not closed: before the span is split, the same test with a rational side's partials
        // enclosed the narrower way, which a split does not have to buy. A straight crossing
        // thins to one span however long it is, and at a small angle the wider form closes
        // only on pieces of that span under a length the angle sets: 17 mm of a cylinder's
        // net 1e-3 short of tangent took 256 of them, 1,700 mm took 65,536.
        // perf: the second partials of each rational side, over the box and at its middle, for
        // a span the first form leaves open; a span it closes pays nothing.
        let (ca, cb) = (fa.centred(wa, &ja), fb.centred(wb, &jb));
        if ca.is_none() && cb.is_none() {
            return None;
        }
        test.closes(ca.unwrap_or(pa), cb.unwrap_or(pb))
            .and_then(proved)
    }

    /// The distance from the last of a span that ends on the cut `t` of surface `k` to a crossing
    /// at the cut, where the span's own test proved its crossings within the offsets `r` of it on
    /// that surface's side of the cut carried on past it ([`Self::krawczyk_by`]).
    ///
    /// Where the span is further than its offset from the cut, that crossing is on the side the
    /// span is on, and is the surface's. Nearer, it may be past the cut, where that side is no more
    /// the surface. There the span is near its end, and the end near a crossing of the other
    /// surface with the side's own last row ([`Self::crossing_on`]). `None` where the span does not
    /// come to the cut at a speed that says how near its end: one along the cut may run beside it,
    /// or through the step, without a crossing.
    fn up_to_torn(
        &self,
        k: usize,
        t: &Torn,
        c: &Hermite,
        pc: &[[Point2; 4]; 2],
        ends: [&Vert; 2],
        r: [f64; 4],
    ) -> Option<f64> {
        let x = pc.get(k)?.map(|p| if t.axis == 0 { p.x } else { p.y });
        let [x0, x1, x2, x3] = x;
        let [first, last] = ends;
        let end = if x3 == t.at {
            last
        } else if x0 == t.at {
            first
        } else {
            return None;
        };
        // The cubic's own speeds lie between its control points' (three times their steps).
        let steps = [(x0, x1), (x1, x2), (x2, x3)].map(|(a, b)| iv(b) - iv(a));
        let one_way = steps.iter().all(|d| d.lo > 0.0) || steps.iter().all(|d| d.hi < 0.0);
        if !one_way {
            return None;
        }
        let slowest = steps.iter().fold(f64::INFINITY, |m, d| m.min(d.mig()));
        let within = up(r.get(2 * k + t.axis)? + beside(iv(t.at)));
        // The part of the span that may be so near, and how far it goes.
        let part = (iv(within) / (iv(3.0) * iv(slowest))).hi.min(1.0);
        let [b0, b1, b2, b3] = c.b;
        let from = Point3::new(0.0, 0.0, 0.0);
        let longest = [(b0, b1), (b1, b2), (b2, b3)]
            .into_iter()
            .fold(0.0_f64, |m, (a, b)| {
                m.max(mag3(iv3(b - from) - iv3(a - from)))
            });
        let way = up(part * up(3.0 * longest));
        let d = up(way + self.crossing_on(k, t, end)?);
        d.is_finite().then_some(d)
    }

    /// How far the vertex `v`, on the cut `t` of surface `k`, is at most from a crossing of the
    /// other surface with either row of the cut: Krawczyk's test for the row's parameter and the
    /// other surface's two, the values widened by how far the surfaces may be from their nets.
    /// Along a row, and in a box that meets no other cut, both surfaces are continuous, so a
    /// crossing of theirs is proved (Brouwer), not that it is the only one.
    fn crossing_on(&self, k: usize, t: &Torn, v: &Vert) -> Option<f64> {
        let (own, other) = (self.side(k), self.side(1 - k));
        let (n, m) = (own.n.as_deref()?, other.n.as_deref()?);
        let across = |w: Ivl| {
            if t.axis == 0 {
                [iv(t.at), w]
            } else {
                [w, iv(t.at)]
            }
        };
        let read = |[w, x, y]: [Ivl; 3]| {
            let (a, b) = (jets::<1>(n, across(w), 0)?, jets::<1>(m, [x, y], 0)?);
            Some((
                part(&a, 0, 0)?,
                part(&b, 0, 0)?,
                [
                    part(&a, t.axis, 1 - t.axis)?,
                    part(&b, 1, 0)?,
                    part(&b, 0, 1)?,
                ],
            ))
        };
        let columns = |y: [Ivl; 3]| {
            let (_, _, [w, x, y]) = read(y)?;
            let minus = |v: Vec3<Ivl>| v.map(|x| Ivl::new(-x.hi, -x.lo));
            Some([w, minus(x), minus(y)].map(|v| [v.x, v.y, v.z]))
        };
        let at = [
            coord(&v.uv, k, 1 - t.axis),
            coord(&v.uv, 1 - k, 0),
            coord(&v.uv, 1 - k, 1),
        ];
        // A little past an open end too, where the end is at one; the box found is held to it.
        let near = |x: f64| Ivl::new(x, x) + Ivl::new(-beside(iv(x)), beside(iv(x)));
        let [w, x, y] = at.map(near);
        let [g, h] = [own.gap_counted(across(w)), other.gap_counted([x, y])];
        let gap = up(g + h);
        let c = columns(at.map(iv))?
            .map(|v| v.map(Ivl::mid))
            .inverse_of_columns()?;
        let value = |y: [Ivl; 3]| -> Result<_, Infallible> {
            Ok(read(y).map(|(a, b, _)| {
                let f = (a - b).map(|x| x + Ivl::new(-gap, gap));
                [f.x, f.y, f.z]
            }))
        };
        let found = krawczyk_region(at, c, value, |y| -> Result<_, Infallible> {
            Ok(columns(y))
        })
        .ok()
        .flatten()?;
        let [w, x, y] = found.region;
        let elsewhere = |s: &Torn| s.axis != t.axis && s.meets(across(w));
        let held = own.gap_over(across(w)) <= g && other.gap_over([x, y]) <= h;
        if !held || own.torn.iter().any(elsewhere) || other.jumps_in([x, y]) {
            return None;
        }
        let (a, ..) = read(found.root)?;
        let off = up(mag3(a - iv3(v.p - Point3::new(0.0, 0.0, 0.0))) + gap);
        off.is_finite().then_some(off)
    }
}

/// The Krawczyk test's numbers that do not change with how the partials are enclosed: the
/// mid Jacobian's inverse `m`, the residual's image `z`, the offsets' radius `r`, the
/// residuals `on` and the normal `nrm` of the plane across the curve.
struct Contraction {
    m: [[f64; 4]; 4],
    z: [f64; 4],
    r: [f64; 4],
    on: [f64; 2],
    nrm: Vec3,
}

impl Contraction {
    /// The distance to the intersection proved with the first partials `[S_u, S_v]` of each
    /// side enclosed over the widened boxes, and the offsets in the parameters it was proved
    /// within; `None` where the test does not close.
    fn closes(
        &self,
        [au, av]: [Vec3<Ivl>; 2],
        [bu, bv]: [Vec3<Ivl>; 2],
    ) -> Option<(f64, [f64; 4])> {
        let Self { m, z, r, on, nrm } = self;
        let neg = |v: Vec3<Ivl>| v.map(|x| Ivl::new(-x.hi, -x.lo));
        let jc = [au, av, neg(bu), neg(bv)];
        let n3 = iv3(*nrm);
        let hj = |v: Vec3<Ivl>| iv(0.5) * n3.dot(v);
        let jrows: [[Ivl; 4]; 4] = [
            jc.map(|v| v.x),
            jc.map(|v| v.y),
            jc.map(|v| v.z),
            [hj(au), hj(av), hj(bu), hj(bv)],
        ];
        let mut kr = [0.0_f64; 4];
        for (i, (mi, ki)) in m.iter().zip(kr.iter_mut()).enumerate() {
            let mut s = z.get(i).copied().unwrap_or(f64::INFINITY);
            for (j, rj) in r.iter().enumerate() {
                let mut cij = iv(if i == j { 1.0 } else { 0.0 });
                for (l, ml) in mi.iter().enumerate() {
                    let jl = jrows.get(l).and_then(|row| row.get(j)).copied()?;
                    cij = cij - iv(*ml) * jl;
                }
                s = up(s + up(cij.mag() * rj));
            }
            // Not strictly inside, or NaN: no proof.
            if s.partial_cmp(&r.get(i).copied().unwrap_or(0.0)) != Some(std::cmp::Ordering::Less) {
                return None;
            }
            *ki = s;
        }
        let [k0, k1, k2, k3] = kr;
        let da = up(on[0] + reach(au, av, k0, k1));
        let db = up(on[1] + reach(bu, bv, k2, k3));
        let d = da.min(db);
        d.is_finite().then_some((d, kr))
    }
}

/// The mid Jacobian of the Krawczyk test's four equations (module docs) in the offsets of
/// the pcurves' points, from the columns `cols` (the first partials of `S_A`, then those of
/// `S_B` negated) and the normal `nrm` of the plane across the curve.
pub(in crate::general) fn jacobian(cols: [Vec3; 4], nrm: Vec3) -> [[f64; 4]; 4] {
    let row = |r: usize| {
        cols.map(|v| match r {
            0 => v.x,
            1 => v.y,
            _ => v.z,
        })
    };
    // The fourth row: n . (S_A + S_B) / 2, so the B columns with `+`.
    let [a0, a1, a2, a3] = cols.map(|v| 0.5 * nrm.dot(v));
    [row(0), row(1), row(2), [a0, a1, -a2, -a3]]
}

/// The box form of `m f`: each row's magnitudes against the residual's `f`, rounded up.
fn spread(m: &[[f64; 4]; 4], f: [f64; 4]) -> [f64; 4] {
    m.map(|r| up(r.iter().zip(f).map(|(x, y)| x.abs() * y).sum::<f64>()))
}

/// The Krawczyk test's radius in the offsets (module docs): twice `z`, the box form of the
/// residual's image, plus the rounding of the uv boxes `uv` (`A`'s, then `B`'s) at their size.
/// A test that closes proves each offset under it.
pub(in crate::general) fn radius(z: [f64; 4], uv: [[Ivl; 2]; 2]) -> [f64; 4] {
    let scale = |b: &[Ivl; 2]| b.iter().fold(0.0_f64, |s, x| s.max(x.mag())) + 1.0;
    let [xa, xb] = uv;
    let (sa, sb) = (scale(&xa), scale(&xb));
    let floor = [sa, sa, sb, sb].map(|s| 4.0 * f64::EPSILON * s);
    core::array::from_fn(|i| {
        up(2.0 * z.get(i).copied().unwrap_or(0.0) + floor.get(i).copied().unwrap_or(0.0))
    })
}

/// An upper bound of the length of `x S_u + y S_v`, the partials enclosed as `u` and `v`.
pub(in crate::general) fn reach(u: Vec3<Ivl>, v: Vec3<Ivl>, x: f64, y: f64) -> f64 {
    let c = |a: Ivl, b: Ivl| up(a.mag() * x + b.mag() * y);
    let (cx, cy, cz) = (c(u.x, v.x), c(u.y, v.y), c(u.z, v.z));
    up((cx * cx + cy * cy + cz * cz).sqrt())
}

/// The rounding floor of the Krawczyk test at the traced point `uv` (on `n[0]`, then `n[1]`)
/// of a crossing (row PF5303): the distance to the intersection the test may claim where its
/// residuals are rounding alone. Each residual is its surface's enclosure at the point (that
/// enclosure's radius: the rounding at the point's size), the plane is across the curve's
/// tangent `n_A x n_B`, and the offsets are the test's radius ([`radius`]), the most a test
/// that closes proves: `z` is the residual's image by the inverse Jacobian, which carries one
/// over the sine of the angle between the surfaces, so this is the rounding at the point's
/// size over the crossing angle, as the test reads it. A span whose residuals are rounding
/// alone proves no tighter bound at any split, and one it proves stays under this; a bound
/// past it carries more than rounding. `None` where a point's partials are not enclosed or
/// the surfaces are tangent there.
fn point_floor(n: [&NurbsSurface<3>; 2], uv: [Point2; 2]) -> Option<f64> {
    let jet = |k: usize| {
        let (s, q) = (n.get(k)?, uv.get(k)?);
        jets::<1>(s, [iv(q.x), iv(q.y)], 0)
    };
    let (ja, jb) = (jet(0)?, jet(1)?);
    let rounding = |s: Vec3<Ivl>| mag3(s - iv3(s.map(Ivl::mid)));
    let (ea, eb) = (rounding(part(&ja, 0, 0)?), rounding(part(&jb, 0, 0)?));
    let (au, av) = (part(&ja, 1, 0)?, part(&ja, 0, 1)?);
    let (bu, bv) = (part(&jb, 1, 0)?, part(&jb, 0, 1)?);
    let mid = |v: Vec3<Ivl>| v.map(Ivl::mid);
    let tangent = mid(au).cross(mid(av)).cross(mid(bu).cross(mid(bv)));
    let nrm = Vec3::from(tangent.normalized()?);
    let cols = [mid(au), mid(av), -mid(bu), -mid(bv)];
    let m = inv4(&jacobian(cols, nrm))?;
    let fsum = up(ea + eb);
    let z = spread(&m, [fsum, fsum, fsum, up(0.5 * fsum)]);
    let pt = |q: Point2| [iv(q.x), iv(q.y)];
    let [r0, r1, r2, r3] = radius(z, [pt(*uv.first()?), pt(*uv.get(1)?)]);
    let da = up(ea + reach(au, av, r0, r1));
    let db = up(eb + reach(bu, bv, r2, r3));
    let d = da.min(db);
    d.is_finite().then_some(d)
}

/// The greatest [`point_floor`] over the traced points `pts` of a crossing run on
/// `surfaces` (row PF5303), read before any march: the distance bound below which the
/// rounding at the points' size over the crossing angle keeps every proof of the run. 0
/// where a surface has no NURBS form or no point gives a floor.
pub(in crate::general) fn rounding_floor(
    surfaces: [&scx_surface::Surface; 2],
    extents: [&scx_num::extent2d::Extent2d; 2],
    pts: &[([Point2; 2], Point3)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, SsiError> {
    let [sa, sb] = surfaces;
    let [ea, eb] = extents;
    let (na, nb) = (nurbs(sa, ea, budget, stop)?, nurbs(sb, eb, budget, stop)?);
    let (Some(na), Some(nb)) = (na, nb) else {
        return Ok(0.0);
    };
    Ok(pts
        .iter()
        .filter_map(|(uv, _)| point_floor([&na.n, &nb.n], *uv))
        .fold(0.0, f64::max))
}

/// What multiplies each partial `S^(i,m)` of a surface, `2 <= i + m <= 4`, in the fourth
/// derivative of `S(p(s))` along a span whose uv curve `p` is the cubic Bezier `b` over the
/// arc length `delta` (Faa di Bruno; `p'''' = 0`):
/// `S4[p', p', p', p'] + 6 S3[p', p', p''] + 3 S2[p'', p''] + 4 S2[p', p''']`, each an
/// enclosure over the span.
struct FourthWeights {
    s40: Ivl,
    s31: Ivl,
    s22: Ivl,
    s13: Ivl,
    s04: Ivl,
    s30: Ivl,
    s21: Ivl,
    s12: Ivl,
    s03: Ivl,
    s20: Ivl,
    s11: Ivl,
    s02: Ivl,
}

/// [`FourthWeights`] of the span: each weight is a polynomial in the span's parameter, a sum
/// of products of `p'` (degree 2), `p''` (degree 1) and `p'''` (a constant), taken in
/// Bernstein form with its rounding counted ([`Bounded`]) and enclosed by the coefficients of
/// its two halves. The coefficients of a product are convex combinations of its factors', so
/// each weight lies inside the product of its factors' hulls, the enclosure taken before:
/// never wider, but for rounding. It is much narrower where `p` is far from its arc length's
/// (PF2726): on a net whose first partials are near parallel (the forms fit of #21215's flare
/// round offset, sine 0.018 between them), the last span into a crossing node whose point
/// lies off its arms turns along the net's near-null direction, so `p'` runs from 0.27 up to
/// 24 and back to 1.7 while its middle coefficient is 47.6, and the hulls held the bound at
/// 6.6e-6 where the composition is 1.3e-6 off its curve (sampled); the fourth derivative grows
/// as one over the span's length to the fourth there, so no split of the span lowered it. The
/// halves' weights hold it at 2.9e-6; more splits move it by under 0.1%. `None` where a
/// weight is not finite.
fn fourth_weights(b: &[Vec2<Ivl>; 4], dl: Ivl) -> Option<FourthWeights> {
    let [b0, b1, b2, b3] = *b;
    let d1 = [b1 - b0, b2 - b1, b3 - b2].map(|d| d * (iv(3.0) / dl));
    let d2 = [b2 - b1 - (b1 - b0), b3 - b2 - (b2 - b1)].map(|d| d * (iv(6.0) / (dl * dl)));
    let d3 = [(b3 - b0 - (b2 - b1) * iv(3.0)) * (iv(6.0) / (dl * dl * dl))];
    // A polynomial in Bernstein form whose coefficients are the intervals' middles, its
    // error their half widths.
    let form = |cs: &[Ivl]| -> Option<Bounded> {
        let mid: Vec<f64> = cs.iter().map(|x| x.mid()).collect();
        let err = cs
            .iter()
            .zip(&mid)
            .fold(0.0_f64, |e, (x, m)| e.max(up(x.hi - m)).max(up(m - x.lo)));
        let f = Bernstein2::new(cs.len().checked_sub(1)?, 0, mid).ok()?;
        err.is_finite().then_some(Bounded { f, err })
    };
    let (a, bb) = (form(&d1.map(|d| d.x))?, form(&d1.map(|d| d.y))?);
    let (c, d) = (form(&d2.map(|d| d.x))?, form(&d2.map(|d| d.y))?);
    let (g, h) = (form(&d3.map(|d| d.x))?, form(&d3.map(|d| d.y))?);
    let mul = |x: &Bounded, y: &Bounded| x.mul(y).ok();
    // x + k y.
    let plus = |x: &Bounded, y: &Bounded, k: f64| x.add_scaled(y, k).ok();
    let times = |x: &Bounded, k: f64| plus(&Bounded::exact(Bernstein2::constant(0.0)), x, k);
    // The hull of the two halves' coefficients (one de Casteljau split, its rounding
    // counted): a quadratic's middle coefficient, the one above its range, gives way to its
    // value at the middle and two coefficients a quarter as far above (PF2726: 6.6e-6 to
    // 2.9e-6, and no closer for more splits).
    let range = |x: &Bounded| {
        x.halves_u()
            .iter()
            .try_fold(None, |out: Option<Ivl>, q| {
                let r = Ivl::new(q.f.min_coefficient(), q.f.max_coefficient())
                    + Ivl::new(-q.err, q.err);
                (q.is_finite() && r.is_finite()).then(|| Some(out.map_or(r, |o| o.hull(r))))
            })
            .flatten()
    };
    let (a2, b2, ab) = (mul(&a, &a)?, mul(&bb, &bb)?, mul(&a, &bb)?);
    let w = FourthWeights {
        s40: range(&mul(&a2, &a2)?)?,
        s31: range(&times(&mul(&a2, &ab)?, 4.0)?)?,
        s22: range(&times(&mul(&a2, &b2)?, 6.0)?)?,
        s13: range(&times(&mul(&ab, &b2)?, 4.0)?)?,
        s04: range(&mul(&b2, &b2)?)?,
        s30: range(&times(&mul(&c, &a2)?, 6.0)?)?,
        s21: range(&times(&plus(&mul(&c, &ab)?, &mul(&d, &a2)?, 0.5)?, 12.0)?)?,
        s12: range(&times(&plus(&mul(&c, &b2)?, &mul(&d, &ab)?, 2.0)?, 6.0)?)?,
        s03: range(&times(&mul(&d, &b2)?, 6.0)?)?,
        s20: range(&plus(&times(&mul(&c, &c)?, 3.0)?, &mul(&g, &a)?, 4.0)?)?,
        s11: range(&plus(
            &times(&mul(&c, &d)?, 6.0)?,
            &plus(&mul(&g, &bb)?, &mul(&h, &a)?, 1.0)?,
            4.0,
        )?)?,
        s02: range(&plus(&times(&mul(&d, &d)?, 3.0)?, &mul(&h, &bb)?, 4.0)?)?,
    };
    Some(w)
}

/// The inverse of the 4 x 4 matrix `m`, column by column ([`solve4`]).
pub(in crate::general) fn inv4(m: &[[f64; 4]; 4]) -> Option<[[f64; 4]; 4]> {
    let mut out = [[0.0; 4]; 4];
    for c in 0..4 {
        let aug: [[f64; 5]; 4] = core::array::from_fn(|r| {
            let row = m.get(r).copied().unwrap_or([0.0; 4]);
            let [a, b, cc, d] = row;
            [a, b, cc, d, if r == c { 1.0 } else { 0.0 }]
        });
        let x = solve4(aug)?;
        for (r, xr) in x.iter().enumerate() {
            if let Some(o) = out.get_mut(r).and_then(|row| row.get_mut(c)) {
                *o = *xr;
            }
        }
    }
    Some(out)
}

/// The velocities a vertex had before `limit` cut them ([`Vert::limited`]).
#[derive(Clone, Copy, Debug)]
struct Uncut {
    vel: [Vec2; 2],
    /// `arrive`'s velocities, where the vertex had them.
    arrive: Option<[Vec2; 2]>,
}

/// The span `i` (from `vs[i]`, kept as `out_v[ja]`, to `vs[i + 1]`, of a branch `closed` or
/// not) was cut: each end whose velocities `limit` cut gets them back ([`unlimit`]), and the
/// span it ends on its other side is proved again, so the next pass's `limit` decides the
/// cut for the shorter spans (row PF2137).
#[expect(
    clippy::too_many_arguments,
    reason = "the pass's two vertex and span lists"
)]
fn reopen(
    out_v: &mut [Vert],
    out_s: &mut [Span],
    ja: usize,
    vs: &mut [Vert],
    spans: &mut [Span],
    i: usize,
    closed: bool,
    uncut: &[Uncut],
) {
    if out_v.get_mut(ja).is_some_and(|v| unlimit(v, uncut))
        && let Some(s) = ja.checked_sub(1).and_then(|j| out_s.get_mut(j))
    {
        s.proved = None;
    }
    if vs.get_mut(i + 1).is_some_and(|v| unlimit(v, uncut))
        && let Some(s) = spans.get_mut(i + 1)
    {
        s.proved = None;
    }
    // a closed branch's first vertex is its last: both get theirs back
    if closed
        && ja == 0
        && vs.last_mut().is_some_and(|v| unlimit(v, uncut))
        && let Some(s) = spans.last_mut()
    {
        s.proved = None;
    }
    if closed
        && i + 2 == vs.len()
        && out_v.first_mut().is_some_and(|v| unlimit(v, uncut))
        && let Some(s) = out_s.first_mut()
    {
        s.proved = None;
    }
}

/// Where `limit` cut `v`'s velocities: gives back the ones it had before (`uncut`) and leaves
/// it to be `sided` again (a vertex on a knot line re-takes its velocities from the sides of
/// its spans). Whether it changed `v`.
fn unlimit(v: &mut Vert, uncut: &[Uncut]) -> bool {
    let Some(u) = v
        .limited
        .take()
        .and_then(CutAt::index)
        .and_then(|j| uncut.get(j))
    else {
        return false;
    };
    v.vel = u.vel;
    if let (Some((_, vel)), Some(a)) = (v.arrive.as_mut(), u.arrive) {
        *vel = a;
    }
    v.sided = false;
    true
}

#[cfg(test)]
mod tests {
    use scx_curve::Curve2;
    use scx_num::extent2d::Extent2d;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::Surface;

    use super::super::super::traced::Branch;

    use super::*;

    /// A tube of period 4 along `u`, straight between the corners of its section, whose first row
    /// is at `x = d` and whose last, the same corner a turn on, is at `x = -d`.
    fn stepped(d: f64) -> NurbsSurface<3> {
        let ring = [
            [d, 0.0],
            [1.0 + d, 0.0],
            [0.0, 1.0],
            [-1.0 - d, 0.0],
            [-d, 0.0],
        ];
        let pts = (ring.iter()).flat_map(|&[x, y]| [[x, y, -1.0], [x, y, 1.0]]);
        let round = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let up = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(round, up, Net::new(5, 2, pts.collect()).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap()
    }

    fn apart_at(a: &NurbsSurface<3>, b: &NurbsSurface<3>, u: f64) -> f64 {
        let [p, q] = [a, b].map(|n| Surface::Nurbs(Arc::new(n.clone())).point(Point2::new(u, 0.0)));
        (p - q).length()
    }

    /// Row `PF9189`: beside a cut whose rows are apart, each join is the surface to within the gap
    /// it counts there, from the cut's first neighbour on; and no crossing is proved, nor an arc
    /// held, in a box that meets the cut.
    #[test]
    fn a_join_counts_its_gap_from_the_cut_on() {
        for d in [1e-10, -1e-10, 0.0] {
            let n = Arc::new(stepped(d));
            for turn in [0.0, 4.0, -8.0] {
                let cut = 4.0 + turn;
                let e = Extent2d::from_bounds(cut - 0.25, -0.5, cut + 0.25, 0.5).unwrap();
                let f = over_copies(&n, &e, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .unwrap();
                assert_eq!(f.torn.len(), usize::from(d != 0.0));
                assert_eq!(f.above.is_some(), d != 0.0);
                let joins = [
                    Some((&f.n, f.apart)),
                    f.above.as_ref().map(|a| (&a.n, Some(a.apart))),
                ];
                for (join, apart) in joins.into_iter().flatten() {
                    for u in [cut - 0.2, cut.next_down(), cut, cut.next_up(), cut + 0.2] {
                        let at = [iv(u), iv(0.0)];
                        let counted = match apart {
                            Some(a) if !a.meets(at) => 0.0,
                            _ => f.gap,
                        };
                        let off = apart_at(join, &n, u);
                        assert!(off <= counted + 1e-15, "{d} {u}: {off} past {counted}");
                    }
                }
                let s = Surface::Nurbs(Arc::clone(&n));
                let sd =
                    super::super::Side::new(&s, &e, 1e-6, &mut Budget::unlimited(), &Stop::new())
                        .unwrap();
                for (lo, hi) in [(-0.1, 0.0), (0.0, 0.1), (-0.1, 0.1)] {
                    let on = [Ivl::new(cut + lo, cut + hi), Ivl::new(-0.1, 0.1)];
                    assert_eq!(sd.jumps_in(on), d != 0.0, "{d} {lo} {hi}");
                    assert_eq!(sd.net_over(on).is_none(), d != 0.0, "{d} {lo} {hi}");
                }
            }
        }
    }

    /// Row `PF9189`: a strip past a crease at either end of an extent is read as the surface has
    /// it, however far out the extent lies: beside `2^30` it is a rounding of the parameter wide.
    #[test]
    fn a_strip_past_a_crease_far_out_is_kept() {
        let n = Arc::new(stepped(0.0));
        let strip = 1.0 / 2048.0;
        for h in [0.0, 1024.0, two_to_30()] {
            // about a crease, then about the cut
            for (lo, hi) in [
                (h + 1.0 - strip, h + 1.5),
                (h + 1.5, h + 2.0 + strip),
                (h - strip, h + 0.5),
                (h + 3.5, h + 4.0 + strip),
            ] {
                let e = Extent2d::from_bounds(lo, -0.5, hi, 0.5).unwrap();
                let f = over_copies(&n, &e, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .unwrap();
                assert_eq!(f.gap, 0.0);
                for u in [lo, 0.5 * (lo + hi), hi] {
                    let off = apart_at(&f.n, &n, u);
                    assert!(off <= 1e-15, "{lo} {hi} {u}: {off}");
                }
            }
        }
    }

    /// Row `PF9993`: what a strip counts holds as far across it as it was read, the net's domain, the
    /// extent and a little past an open end. On a net that opens out along its rulings the surface and the
    /// piece carried on part further past that, and nothing is told there.
    #[test]
    fn a_strip_counts_as_far_past_an_open_end_as_it_was_read() {
        let round = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [0.0, 1.0, 0.0, 1.0, 0.0].iter();
        let points = points
            .flat_map(|x| [[*x, 0.0, 0.0], [2.0 * x, 0.0, 1.0]])
            .collect();
        let n = NurbsSurface::new(round, along, Net::new(5, 2, points).unwrap(), None).unwrap();
        let s = Surface::Nurbs(Arc::new(n.with_period(ParamAxis::U).unwrap()));
        let to = two_to_30() + 6.0;
        let e = Extent2d::from_bounds(to - 1.0, 0.0, to.next_up(), 1.0).unwrap();
        let sd =
            super::super::Side::new(&s, &e, 1e-6, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let form = Surface::Nurbs(Arc::clone(sd.n.as_ref().unwrap()));
        for (v, told) in [(0.0, true), (1.0, true), (1.0 + 1e-9, true), (4.0, false)] {
            let at = Point2::new(to.next_up(), v);
            let off = (form.point(at) - s.point(at)).length();
            let counted = sd.gap_over([iv(at.x), iv(at.y)]);
            assert!(off > 0.0 && off <= counted, "{v}: {off:e} past {counted:e}");
            assert_eq!(counted.is_finite(), told, "{v}");
        }
    }

    /// Row `PF9189`: an extent that passes a crease by the rounding of its loops is cut there, and
    /// how far the piece carried on is from the surface is counted past the crease alone.
    #[test]
    fn a_strip_a_rounding_wide_is_carried_over_and_counted() {
        let n = Arc::new(stepped(0.0));
        for h in [0.0, 8.0, two_to_30()] {
            let (from, to) = (h + 5.0, h + 6.0);
            let (lo, hi) = (from.next_down(), to.next_up());
            let e = Extent2d::from_bounds(lo, -0.5, hi, 0.5).unwrap();
            let s = Surface::Nurbs(Arc::clone(&n));
            let sd = super::super::Side::new(&s, &e, 1e-6, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            let join = sd.n.as_deref().unwrap();
            assert_eq!(join.knot_vector(ParamAxis::U).ends(), (from, to));
            for u in [lo, from, 0.5 * (from + to), to, hi] {
                let off = apart_at(join, &n, u);
                let on = [Ivl::new(u.min(from + 0.1), u.max(from + 0.1)), iv(0.0)];
                let counted = sd.gap_over(on);
                assert!(off <= counted + 1e-15, "{u}: {off} past {counted}");
                assert_eq!(counted > 0.0, u == lo || u == hi, "{u}: {counted}");
                assert!(counted <= 8.0 * (hi - to), "{u}: {counted}");
                assert_eq!(sd.net_over(on).is_some(), counted == 0.0, "{u}");
                // The point alone, the extent's very end among them.
                let on = [iv(u), Ivl::new(-0.2, 0.2)];
                let counted = sd.gap_over(on);
                assert!(off <= counted + 1e-15, "{u}: {off} past {counted}");
                assert_eq!(counted > 0.0, u == lo || u == hi, "{u}: {counted}");
                assert_eq!(sd.net_over(on).is_some(), counted == 0.0, "{u}");
            }
        }
    }

    fn two_to_30() -> f64 {
        f64::from(1_u32 << 30)
    }

    /// A rational bicubic-by-quadratic patch with an interior knot each way.
    fn surface() -> NurbsSurface<3> {
        let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0]).unwrap();
        let (rows, cols) = (5_u32, 4_u32);
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for i in 0..rows {
            for j in 0..cols {
                let (x, y) = (f64::from(i), f64::from(j));
                points.push([x, y, 0.3 * x * y - 0.2 * x * x + f64::from((i + 2 * j) % 3)]);
                weights.push(1.0 + 0.25 * f64::from((i + j) % 3));
            }
        }
        let net = Net::new(5, 4, points).unwrap();
        let w = Net::new(5, 4, weights).unwrap();
        NurbsSurface::new(u, v, net, Some(w)).unwrap()
    }

    #[test]
    fn firsts_share_a_piece_and_enclose_as_jets_do() {
        let n = surface();
        let r = Ivl::new;
        let x = [r(0.2, 0.3), r(0.1, 0.2)];
        let f = Firsts::new(&n, x, false);
        assert!(f.near.is_some());
        // Over the box: `jets`'s bits.
        assert_eq!(f.over(x), jets::<1>(&n, x, 0));
        // Over the box widened inside its piece: an enclosure of the partials at its corners,
        // and off its middle too.
        let wide = [r(0.15, 0.35), r(0.05, 0.25)];
        let j = f.over(wide).unwrap();
        for (cu, cv) in [
            (0.15, 0.05),
            (0.35, 0.05),
            (0.15, 0.25),
            (0.35, 0.25),
            (0.2, 0.2),
        ] {
            let at = jets::<1>(&n, [Ivl::from(cu), Ivl::from(cv)], 0).unwrap();
            for (a, b) in [(0, 0), (1, 0), (0, 1)] {
                let (w, p) = (j.get(a, b).unwrap(), at.get(a, b).unwrap());
                for (w, p) in w.iter().zip(p) {
                    assert!(w.lo <= p.mid() && p.mid() <= w.hi, "{w:?} misses {p:?}");
                }
            }
        }
        let off = [r(0.1, 0.33), r(0.05, 0.3)];
        let k = f.over(off).unwrap();
        for (cu, cv) in [(0.1, 0.05), (0.33, 0.3), (0.1, 0.3), (0.33, 0.05)] {
            let at = jets::<1>(&n, [Ivl::from(cu), Ivl::from(cv)], 0).unwrap();
            for (a, b) in [(0, 0), (1, 0), (0, 1)] {
                let (w, p) = (k.get(a, b).unwrap(), at.get(a, b).unwrap());
                for (w, p) in w.iter().zip(p) {
                    assert!(w.lo <= p.mid() && p.mid() <= w.hi, "{w:?} misses {p:?}");
                }
            }
        }
        // Across a knot line, or a point wide: `jets`'s own enclosure.
        for uv in [[r(0.45, 0.55), r(0.1, 0.2)], [r(0.2, 0.3), r(0.35, 0.45)]] {
            assert_eq!(f.over(uv), jets::<1>(&n, uv, 0));
        }
        let line = [r(0.2, 0.3), Ivl::from(0.15)];
        assert!(Firsts::new(&n, line, false).near.is_none());
    }

    /// The partials about the middle hold the partials at the box's points, inside a piece and
    /// past the domain's edge, and are no wider than the quotient's. Along a cylinder's
    /// ruling they do not widen with the box, where the quotient's do. A box across an inner
    /// knot line has none.
    #[test]
    fn centred_partials_hold_the_partials_and_do_not_widen_along_a_ruling() {
        let r = Ivl::new;
        let n = surface();
        for x in [
            [r(0.2, 0.3), r(0.1, 0.2)],
            [r(-0.01, 0.3), r(0.1, 0.39)],
            [r(0.6, 1.01), r(0.5, 1.02)],
        ] {
            let f = Firsts::new(&n, x, false);
            let wide = f.over(x).unwrap();
            let [su, sv] = f.centred(x, &wide).unwrap();
            for (cu, cv) in [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0), (0.3, 0.6)] {
                let q = [
                    x[0].lo + cu * (x[0].hi - x[0].lo),
                    x[1].lo + cv * (x[1].hi - x[1].lo),
                ];
                let at = jets::<1>(&n, q.map(iv), 0).unwrap();
                for (got, was, p) in [
                    (su, part(&wide, 1, 0).unwrap(), part(&at, 1, 0).unwrap()),
                    (sv, part(&wide, 0, 1).unwrap(), part(&at, 0, 1).unwrap()),
                ] {
                    for (g, w, p) in [
                        (got.x, was.x, p.x),
                        (got.y, was.y, p.y),
                        (got.z, was.z, p.z),
                    ] {
                        assert!(g.lo <= p.mid() && p.mid() <= g.hi, "{g:?} misses {p:?}");
                        assert!(w.lo <= g.lo && g.hi <= w.hi, "{g:?} passes {w:?}");
                    }
                }
            }
        }
        let across = [r(0.45, 0.55), r(0.1, 0.2)];
        let f = Firsts::new(&n, across, false);
        assert!(f.centred(across, &f.over(across).unwrap()).is_none());

        // A quarter of a cylinder of radius 11 about z, 1,700 long, as its exact net.
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let mut points = Vec::new();
        for (x, y) in [(11.0, 0.0), (11.0, 11.0), (0.0, 11.0)] {
            points.extend([[x, y, 0.0], [x, y, 1700.0]]);
        }
        let quarter = NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, points).unwrap(),
            Some(Net::new(3, 2, vec![1.0, 1.0, s, s, 1.0, 1.0]).unwrap()),
        )
        .unwrap();
        let thin = [r(0.4, 0.4 + 1e-9), r(0.0, 1.0)];
        let f = Firsts::new(&quarter, thin, false);
        let wide = f.over(thin).unwrap();
        let [su, _] = f.centred(thin, &wide).unwrap();
        let w = |v: Vec3<Ivl>| (v.x.hi - v.x.lo).max(v.y.hi - v.y.lo).max(v.z.hi - v.z.lo);
        assert!(w(part(&wide, 1, 0).unwrap()) > 100.0);
        // The second partials are still quotients, a few lengths wide, times the box's 1e-9 in u.
        assert!(w(su) < 10.0 * 1700.0 * 1e-9, "{:e}", w(su));
    }

    /// PF2601: a box crossing a knot line the surface is not twice differentiable across
    /// lists every piece meeting it, each continued over the box for the residual; one
    /// crossing only smoother lines, or none, is left to the enclosure over the box.
    #[test]
    fn rough_pieces_list_every_piece_a_box_across_a_rough_line_meets() {
        let r = Ivl::new;
        // The roof's ridge, u = 0.5, a degree-1 line: rough. Its pieces are spans 1 and 2 in
        // u, span 1 in v.
        let roof = roof();
        assert_eq!(
            rough_pieces(&roof, [r(0.5 - 1e-10, 0.5 + 1e-10), r(0.2, 0.3)], 2),
            Some(vec![[1, 1], [2, 1]])
        );
        // A box ending on the ridge crosses no line.
        assert_eq!(rough_pieces(&roof, [r(0.4, 0.5), r(0.2, 0.3)], 2), None);
        // The bicubic patch's u = 0.5 is twice differentiable (degree 3, multiplicity 1):
        // left to the enclosure. Its v = 0.4 (degree 2) is not: a box across both lists
        // the four pieces.
        let n = surface();
        assert_eq!(rough_pieces(&n, [r(0.45, 0.55), r(0.1, 0.2)], 2), None);
        // Not three times: a span that is not split is read on both pieces there (row PF13366).
        assert_eq!(
            rough_pieces(&n, [r(0.45, 0.55), r(0.1, 0.2)], 3).map(|p| p.len()),
            Some(2)
        );
        assert_eq!(
            rough_pieces(&n, [r(0.45, 0.55), r(0.35, 0.45)], 2),
            Some(vec![[3, 2], [3, 3], [4, 2], [4, 3]])
        );
    }

    /// A roof: two planes meeting in a ridge along y at x = 0, z = 1, as one bilinear NURBS
    /// patch whose knot line u = 0.5 is the ridge (only continuous there), x and y over
    /// `[-2, 2]`.
    fn roof() -> NurbsSurface<3> {
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut points = Vec::new();
        for (x, z) in [(-2.0, 0.0), (0.0, 1.0), (2.0, 0.0)] {
            for y in [-2.0, 2.0] {
                points.push([x, y, z]);
            }
        }
        NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), None).unwrap()
    }

    /// A NURBS sphere of radius 1.5 about the origin and the roof, each with its extent.
    fn ball_and_roof() -> (Surface, Extent2d, Surface, Extent2d) {
        use scx_num::frame::{Frame, Sense};
        use scx_surface::Sphere;
        let ball = Sphere::new(
            Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(1.5),
            Sense::Forward,
        )
        .unwrap();
        let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let a = Surface::Nurbs(Arc::new(ball.to_nurbs(&se).unwrap()));
        let r = roof();
        let re = r.domain();
        (a, se, Surface::Nurbs(Arc::new(r)), re)
    }

    /// Nine points of the sphere's arc on the roof over angles about z either side of the
    /// ridge (`x = 0`); the middle one is on the ridge, its roof `u` moved by `nudge`.
    fn ridge_points(a: &Surface, se: &Extent2d, nudge: f64) -> Vec<([Point2; 2], Point3)> {
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let at = |th: f64| {
            let c = scx_num::fmath::cos(th).abs();
            let q = 1.0 + 0.25 * c * c;
            let rho = (c + (c * c + 5.0 * q).sqrt()) / (2.0 * q);
            Point3::new(
                rho * scx_num::fmath::cos(th),
                rho * scx_num::fmath::sin(th),
                1.0 - 0.5 * rho * c,
            )
        };
        let mut pts = Vec::new();
        for i in 0..=8 {
            let mut p = at(core::f64::consts::FRAC_PI_2 - 0.5 + 0.125 * f64::from(i));
            let mut ub = Point2::new((p.x + 2.0) / 4.0, (p.y + 2.0) / 4.0);
            if i == 4 {
                ub = Point2::new(0.5 + nudge, ub.y);
                p = Point3::new(4.0 * nudge, p.y, 1.0 - 2.0 * nudge.abs());
            }
            let ua = a
                .invert(p, None, Some(se), &mut budget, &stop)
                .unwrap()
                .into_foot()
                .at;
            pts.push(([ua, ub], p));
        }
        pts
    }

    /// The marched vertices through `pts`, in their order.
    fn verts(m: &March<'_, '_>, pts: &[([Point2; 2], Point3)]) -> Vec<Vert> {
        let mut vs = Vec::new();
        for (k, &(uv, p)) in pts.iter().enumerate() {
            let st = m.state(uv).unwrap();
            let fr = frame(&st).unwrap();
            let next = pts.get(k + 1).map_or_else(|| p - pts[k - 1].1, |q| q.1 - p);
            let sign = if fr.t.dot(next) >= 0.0 { 1.0 } else { -1.0 };
            vs.push(March::vert(&st, &fr, sign));
        }
        vs
    }

    /// The branch through `pts`, from rim to rim.
    fn ridge_branch(m: &mut March<'_, '_>, pts: &[([Point2; 2], Point3)]) -> Branch {
        let run = super::super::Run {
            verts: verts(m, pts),
            start: super::super::Cut::Rim(super::super::Rim::Both),
            end: super::super::Cut::Rim(super::super::Rim::Both),
        };
        m.branch(run, 0, false).unwrap().unwrap()
    }

    /// The roof parameters where `br` turns (its triple knots), each with its point.
    fn turns(br: &Branch) -> Vec<[f64; 3]> {
        let kv = br.curve.knot_vector();
        kv.breakpoints()
            .filter(|&(_, mult)| mult == 3)
            .map(|(t, _)| br.curve.point(t, Approach::Above).unwrap())
            .collect()
    }

    #[test]
    fn a_branch_across_a_crease_turns_there_at_a_triple_knot() {
        // An arc of a circle on each plane, turning where it crosses the ridge at
        // y = sqrt(1.25).
        let (a, se, b, re) = ball_and_roof();
        let tol = 1e-7;
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let pts = ridge_points(&a, &se, 0.0);
        let mut m = March::new(
            [&a, &b],
            [&se, &re],
            &[],
            tol,
            1e-9,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let br = ridge_branch(&mut m, &pts);
        let kv = br.curve.knot_vector();
        let turns = turns(&br);
        assert_eq!(turns.len(), 1, "{kv:?}");
        let q = turns[0];
        assert!(q[0].abs() <= 1e-9 && (q[2] - 1.0).abs() <= 1e-9, "{q:?}");
        assert!((q[1] - 1.25_f64.sqrt()).abs() <= 1e-9, "{q:?}");
        // The arcs' points on both surfaces: the certificate's bound holds.
        let d = kv.domain();
        for i in 0..=200 {
            let t = d.min() + (d.max() - d.min()) * f64::from(i) / 200.0;
            let q = br.curve.point(t, Approach::Above).unwrap();
            let p = Point3::new(q[0], q[1], q[2]);
            let on_ball = ((p - Point3::new(0.0, 0.0, 0.0)).length() - 1.5).abs();
            let on_roof = (p.z - (1.0 - 0.5 * p.x.abs())).abs();
            assert!(on_ball <= 4.0 * tol && on_roof <= 4.0 * tol, "{p:?}");
        }
        // No split piled up at the ridge: every span within a factor of four of the
        // longest (the points are split alike, each to the step the tolerance allows).
        let mut ts: Vec<f64> = kv.breakpoints().map(|(t, _)| t).collect();
        ts.dedup();
        let gaps: Vec<f64> = ts.windows(2).map(|w| w[1] - w[0]).collect();
        let (lo, hi) = gaps
            .iter()
            .fold((f64::MAX, 0.0_f64), |(l, h), &g| (l.min(g), h.max(g)));
        assert!(lo >= 0.25 * hi, "{kv:?}");
    }

    #[test]
    fn a_velocity_limit_cut_is_given_back_when_its_span_is_cut() {
        // PF2137: two vertices of the sphere's arc on one plane of the roof, their velocities
        // made 50 times too long, so `limit` cuts them for the span between. A cut span gives
        // back the velocities each end had before the cut, exactly, for the next pass's
        // `limit` to decide again; a vertex `limit` did not cut is left alone.
        let (a, se, b, re) = ball_and_roof();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let pts = ridge_points(&a, &se, 0.0);
        let m = March::new(
            [&a, &b],
            [&se, &re],
            &[],
            1e-7,
            1e-9,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let mut vs = verts(&m, &pts[..2]);
        for v in &mut vs {
            v.vel = v.vel.map(|w| w * 50.0);
        }
        let long = vs.clone();
        let span = Span {
            depth: 0,
            knots: false,
            turns: false,
            stuck: false,
            snapped: 0,
            proved: None,
            parent: f64::INFINITY,
        };
        let mut uncut = Vec::new();
        let cut = m.limit(&mut vs, &[span], false, &mut uncut);
        assert!(!cut.is_empty());
        for &i in &cut {
            assert!(vs[i].limited.is_some());
            assert_ne!(vs[i].vel, long[i].vel);
        }
        for (v, w) in vs.iter_mut().zip(&long) {
            let was = v.limited.is_some();
            assert_eq!(unlimit(v, &uncut), was);
            assert_eq!(v.vel, w.vel);
            assert!(v.limited.is_none());
            assert!(!unlimit(v, &uncut), "given back once");
        }
    }

    #[test]
    fn a_node_s_velocity_limit_cut_is_kept_when_its_span_is_cut() {
        // PF2137 with PF2568: as above, both ends' velocities made 50 times too long, but the
        // first end a node. `limit` cuts both; only the plain end has its uncut velocities
        // kept to give back, and the node keeps its cut.
        let (a, se, b, re) = ball_and_roof();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let pts = ridge_points(&a, &se, 0.0);
        let m = March::new(
            [&a, &b],
            [&se, &re],
            &[],
            1e-7,
            1e-9,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let mut vs = verts(&m, &pts[..2]);
        for v in &mut vs {
            v.vel = v.vel.map(|w| w * 50.0);
        }
        vs[0].node = Some(1e-7);
        let long = vs.clone();
        let span = Span {
            depth: 0,
            knots: false,
            turns: false,
            stuck: false,
            snapped: 0,
            proved: None,
            parent: f64::INFINITY,
        };
        let mut uncut = Vec::new();
        let cut = m.limit(&mut vs, &[span], false, &mut uncut);
        assert!(cut.contains(&0) && cut.contains(&1), "{cut:?}");
        assert!(vs[0].limited.is_none());
        assert!(vs[1].limited.is_some());
        let node_cut = vs[0].vel;
        assert_ne!(node_cut, long[0].vel);
        assert!(!unlimit(&mut vs[0], &uncut));
        assert_eq!(vs[0].vel, node_cut);
        assert!(unlimit(&mut vs[1], &uncut));
        assert_eq!(vs[1].vel, long[1].vel);
    }

    #[test]
    fn an_end_a_rounding_off_a_knot_line_is_put_on_it() {
        // The middle point sits a little off the ridge, u = 0.5 + d: its point is
        // 2 sqrt(5) d from the ridge's. The rounding of a point of size 1.4 is 3e-13.
        let (a, se, b, re) = ball_and_roof();
        let (tol, res) = (1e-7, 1e-9);
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let near = ridge_points(&a, &se, 1e-14);
        let within_res = ridge_points(&a, &se, 1e-11);
        let far = ridge_points(&a, &se, 1e-6);
        let mut m = March::new(
            [&a, &b],
            [&se, &re],
            &[],
            tol,
            res,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        // Within the rounding of the ridge: on it; within the resolution only, or past
        // it: not (moving one surface's parameter that far leaves the intersection).
        let (v_near, v_far) = (verts(&m, &near)[4], verts(&m, &far)[4]);
        assert!(m.on_line(&v_near, 1, 0, 0.5));
        assert!(!m.on_line(&verts(&m, &within_res)[4], 1, 0, 0.5));
        assert!(!m.on_line(&v_far, 1, 0, 0.5));
        assert!(
            !m.on_line(&v_near, 1, 1, 0.5),
            "the other axis' line is far"
        );
        // The branch through the near point turns once, exactly on the ridge: the end was
        // moved onto the knot line, not given a second vertex beside it.
        let br = ridge_branch(&mut m, &near);
        let turns = turns(&br);
        assert_eq!(turns.len(), 1, "{:?}", br.curve.knot_vector());
        let q = turns[0];
        assert!(q[0].abs() <= res && (q[2] - 1.0).abs() <= res, "{q:?}");
    }

    #[test]
    fn a_turn_off_the_knot_line_a_span_crosses_is_cut_at_its_own_extreme() {
        // PF1843: a span whose pcurve turns and that crosses a knot line is cut at the line
        // first, never limited whole, though its turn is off the line: the half that still
        // turns is cut at its own extreme in the next pass (`Verdict::Turn`), a solved
        // vertex. The plane z = sqrt(1.25), its u along (1, 1, 0) / sqrt 2 (a knot line
        // 0.9 along it), meets the ball of radius 1.5 in the unit circle; the span from
        // 15 to 50 degrees crosses the line (cos 30 deg = 0.866 < 0.9 < cos 5 deg = 0.996)
        // and turns in u at 45 degrees (along it 1), off the line (at 19.2 degrees). The
        // plane ends at 1.01 along u, so the span's Bezier points (to 1.014) leave its cell.
        // Limited whole (as before PF1843), an end's velocity is cut and no vertex is put
        // at the turn.
        let (a, se, _, _) = ball_and_roof();
        let z0 = 1.25_f64.sqrt();
        let (e1, e2) = (
            Vec3::new(1.0, 1.0, 0.0) / 2.0_f64.sqrt(),
            Vec3::new(-1.0, 1.0, 0.0) / 2.0_f64.sqrt(),
        );
        let (lo, line, hi) = (-2.0, 0.9, 1.01);
        let uk = (line - lo) / (hi - lo);
        let u = KnotVector::new(1, vec![0.0, 0.0, uk, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut points = Vec::new();
        for s in [lo, line, hi] {
            for t in [-2.0, 2.0] {
                let q = Point3::new(0.0, 0.0, z0) + e1 * s + e2 * t;
                points.push([q.x, q.y, q.z]);
            }
        }
        let plane = NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), None).unwrap();
        let re = plane.domain();
        let b = Surface::Nurbs(Arc::new(plane));
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let res = 1e-9;
        let pts: Vec<([Point2; 2], Point3)> = [15.0_f64, 50.0]
            .iter()
            .map(|deg| {
                let th = deg.to_radians();
                let p = Point3::new(scx_num::fmath::cos(th), scx_num::fmath::sin(th), z0);
                let ua = a
                    .invert(p, None, Some(&se), &mut budget, &stop)
                    .unwrap()
                    .into_foot()
                    .at;
                let d = p - Point3::new(0.0, 0.0, z0);
                let ub = Point2::new((d.dot(e1) - lo) / (hi - lo), (d.dot(e2) + 2.0) / 4.0);
                ([ua, ub], p)
            })
            .collect();
        let mut m = March::new(
            [&a, &b],
            [&se, &re],
            &[],
            1e-7,
            res,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let vs = verts(&m, &pts);
        let (start, end) = (vs[0], vs[1]);
        // The span crosses the line and turns across it, off it.
        assert_eq!(m.straddle(&start, &end), Some((1, 0, uk)));
        assert!(m.leaves(&start, &end, 1, 0).is_some_and(Leaves::turns));
        let (out, _) = m.certify(vs, false).unwrap();
        // A vertex on the knot line, and one at the extreme (45 degrees), its velocity on
        // the plane's u none there: neither end's velocity limited.
        let at = |deg: f64| {
            let th = deg.to_radians();
            Point3::new(scx_num::fmath::cos(th), scx_num::fmath::sin(th), z0)
        };
        let on_line = out.iter().any(|w| (coord(&w.uv, 1, 0) - uk).abs() <= res);
        let extreme = out
            .iter()
            .find(|w| (w.p - at(45.0)).length() <= 1e-6)
            .copied();
        assert!(on_line, "{:?}", out.iter().map(|w| w.p).collect::<Vec<_>>());
        let x = extreme.expect("a vertex at the turn");
        assert!(comp(&x, 1, 0).abs() <= 1e-6, "{}", comp(&x, 1, 0));
        for (w, v) in [(out[0], start), (out[out.len() - 1], end)] {
            assert_eq!(comp(&w, 1, 0), comp(&v, 1, 0), "an end limited");
        }
    }

    #[test]
    fn a_vertex_beside_two_knot_lines_keeps_its_point_on_both_surfaces() {
        // PF2507: the plane z = sqrt(1.25) as a bilinear patch with a knot line each way, its
        // u line at x = cos 45 deg + d and its v line at y = sin 45 deg, so they cross 1.4 d
        // off the unit circle the ball of radius 1.5 cuts it in, and the circle crosses the
        // two lines within the resolution of each other. The span from 15 to 75 degrees is
        // cut at one line, then the cut at the other lands within the resolution of that
        // vertex. Moving only the vertex's plane parameter onto the second line (its point
        // kept) left it d off the plane, so both its spans held the conceded bound, d, past
        // the caller's aim; a move within the aim is still made (the spans hold it).
        let (a, se, _, _) = ball_and_roof();
        let z0 = 1.25_f64.sqrt();
        let h = core::f64::consts::FRAC_1_SQRT_2;
        // A gap past the caller's aim (inside the resolution), and one within it.
        for d in [3e-8, 1e-11] {
            let (lo, hi) = (-2.0, 2.0);
            let (xu, yv) = (h + d, h);
            let (uk, vk) = ((xu - lo) / (hi - lo), (yv - lo) / (hi - lo));
            let u = KnotVector::new(1, vec![0.0, 0.0, uk, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, vk, 1.0, 1.0]).unwrap();
            let mut points = Vec::new();
            for x in [lo, xu, hi] {
                for y in [lo, yv, hi] {
                    points.push([x, y, z0]);
                }
            }
            let plane = NurbsSurface::new(u, v, Net::new(3, 3, points).unwrap(), None).unwrap();
            let re = plane.domain();
            let b = Surface::Nurbs(Arc::new(plane));
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let (tol, res, aim) = (1e-6, 1e-7, 1e-8);
            let pts: Vec<([Point2; 2], Point3)> = [15.0_f64, 75.0]
                .iter()
                .map(|deg| {
                    let th = deg.to_radians();
                    let p = Point3::new(scx_num::fmath::cos(th), scx_num::fmath::sin(th), z0);
                    let ua = a
                        .invert(p, None, Some(&se), &mut budget, &stop)
                        .unwrap()
                        .into_foot()
                        .at;
                    let ub = Point2::new((p.x - lo) / (hi - lo), (p.y - lo) / (hi - lo));
                    ([ua, ub], p)
                })
                .collect();
            let mut m = March::new(
                [&a, &b],
                [&se, &re],
                &[],
                tol,
                res,
                Some(Length::from_mm(aim)),
                &mut budget,
                &stop,
            )
            .unwrap();
            let vs = verts(&m, &pts);
            let (out, cert) = m.certify(vs, false).unwrap();
            if d > aim {
                // Past the aim: a vertex on each line, its point its plane parameter's to the
                // corrector's convergence, far inside the gap between the lines.
                for axis in [0, 1] {
                    let at = if axis == 0 { uk } else { vk };
                    let w = out
                        .iter()
                        .find(|w| coord(&w.uv, 1, axis) == at)
                        .expect("a vertex on the line");
                    let q = m.side(1).eval(w.uv[1]).unwrap().p;
                    let off = (q - w.p).length();
                    assert!(off <= 1e-3 * d, "{:?} off the plane by {off:e}", w.uv);
                }
            } else {
                // Within the aim: one vertex at the lines' crossing, the move held by its
                // spans' bound (no span shorter than the move beside it).
                assert!(
                    out.iter()
                        .any(|w| coord(&w.uv, 1, 0) == uk && coord(&w.uv, 1, 1) == vk),
                    "no vertex at the crossing"
                );
            }
            // The caller's aim holds on the plane and to the intersection.
            let OnSurface::Within(on) = cert.on_surface[1] else {
                panic!("{:?}", cert.on_surface);
            };
            assert!(on.mm() <= aim, "{on:?}");
            let CurveBound::ToIntersection(to) = cert.curve else {
                panic!("{:?}", cert.curve);
            };
            assert!(to.mm() <= aim, "{to:?}");
        }
    }

    #[test]
    fn a_vertex_within_the_resolution_of_a_second_knot_line_is_one_vertex_on_both() {
        // PF2521: slice 1's ball and plane (a knot line each way on the plane, crossing 1.4 d
        // off the circle), at gaps within the caller's aim. The cut at the second line lands
        // within the resolution of the vertex on the first: one point, re-solved with its plane
        // parameters on both lines and its ball parameters to the nearest point, never two
        // vertices closer than the resolution (their span's direction would be set by their
        // points' accuracy, and its cubic kink: the TrimShape and CurveShape radius readings
        // 3779-chamfer-all-spline-spans#3 and pt-e751d810366c7e39 failed with). Truth: the
        // branch is the unit circle, radius 1 in space and 1/4 on the plane's parameters.
        let (a, se, _, _) = ball_and_roof();
        let z0 = 1.25_f64.sqrt();
        let h = core::f64::consts::FRAC_1_SQRT_2;
        for d in [1e-9, 1e-11] {
            let (lo, hi) = (-2.0, 2.0);
            let (xu, yv) = (h + d, h);
            let (uk, vk) = ((xu - lo) / (hi - lo), (yv - lo) / (hi - lo));
            let u = KnotVector::new(1, vec![0.0, 0.0, uk, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, vk, 1.0, 1.0]).unwrap();
            let mut points = Vec::new();
            for x in [lo, xu, hi] {
                for y in [lo, yv, hi] {
                    points.push([x, y, z0]);
                }
            }
            let plane = NurbsSurface::new(u, v, Net::new(3, 3, points).unwrap(), None).unwrap();
            let re = plane.domain();
            let b = Surface::Nurbs(Arc::new(plane));
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let (tol, res, aim) = (1e-6, 1e-7, 1e-8);
            let pts: Vec<([Point2; 2], Point3)> = [15.0_f64, 75.0]
                .iter()
                .map(|deg| {
                    let th = deg.to_radians();
                    let p = Point3::new(scx_num::fmath::cos(th), scx_num::fmath::sin(th), z0);
                    let ua = a
                        .invert(p, None, Some(&se), &mut budget, &stop)
                        .unwrap()
                        .into_foot()
                        .at;
                    let ub = Point2::new((p.x - lo) / (hi - lo), (p.y - lo) / (hi - lo));
                    ([ua, ub], p)
                })
                .collect();
            let mut m = March::new(
                [&a, &b],
                [&se, &re],
                &[],
                tol,
                res,
                Some(Length::from_mm(aim)),
                &mut budget,
                &stop,
            )
            .unwrap();
            let vs = verts(&m, &pts);
            let (out, _) = m.certify(vs, false).unwrap();
            // One vertex on both lines, its two points within the corrector's bar.
            let on_both: Vec<&Vert> = out
                .iter()
                .filter(|w| coord(&w.uv, 1, 0) == uk && coord(&w.uv, 1, 1) == vk)
                .collect();
            assert_eq!(
                on_both.len(),
                1,
                "d {d:e}: {:?}",
                out.iter().map(|w| w.uv).collect::<Vec<_>>()
            );
            let w = on_both[0];
            let gap =
                (m.side(0).eval(w.uv[0]).unwrap().p - m.side(1).eval(w.uv[1]).unwrap().p).length();
            assert!(gap <= 0.25 * aim, "d {d:e}: gap {gap:e}");
            // No two vertices within the resolution.
            for pair in out.windows(2) {
                let len = (pair[1].p - pair[0].p).length();
                assert!(len > res, "d {d:e}: a span of {len:e}");
            }
            // The curves keep the circle's curvature at every knot and between.
            let run = super::super::Run {
                verts: verts(&m, &pts),
                start: super::super::Cut::Rim(super::super::Rim::Both),
                end: super::super::Cut::Rim(super::super::Rim::Both),
            };
            let br = m.branch(run, 0, false).unwrap().unwrap();
            let kv = br.curve.knot_vector();
            let ks: Vec<f64> = kv.breakpoints().map(|(t, _)| t).collect();
            let Curve2::Nurbs(pb) = &br.pcurves[1] else {
                panic!("a NURBS pcurve");
            };
            for pair in ks.windows(2) {
                for f in [0.0, 0.25, 0.5, 0.75, 1.0] {
                    let t = pair[0] + f * (pair[1] - pair[0]);
                    let side = if f < 1.0 {
                        Approach::Above
                    } else {
                        Approach::Below
                    };
                    let [_, d1, d2] = br.curve.derivs::<3>(t, side).unwrap();
                    let (d1, d2) = (Vec3::from(d1), Vec3::from(d2));
                    let l = d1.length();
                    let r = l * l * l / d1.cross(d2).length();
                    assert!((r - 1.0).abs() <= 0.1, "d {d:e}: radius {r:e} at {t}");
                    let [_, e1, e2] = pb.derivs::<3>(t, side).unwrap();
                    let speed = scx_num::fmath::hypot(e1[0], e1[1]);
                    let ru = speed * speed * speed / (e1[0] * e2[1] - e1[1] * e2[0]).abs();
                    assert!(
                        (ru - 0.25).abs() <= 0.025,
                        "d {d:e}: uv radius {ru:e} at {t}"
                    );
                }
            }
        }
    }

    #[test]
    fn a_second_knot_line_joins_only_on_a_decided_answer() {
        // PF2521 ruling 12-09: the re-solve on a second knot line falls through to slice 1's
        // handling only where no vertex on both lines exists, decided; a solve that decides
        // nothing refuses. The ball and plane of the test above, the plane's u line through
        // x = h + d and its v line through y = h: the lines cross at X = (h + d, h, z0), which
        // is off the ball by |X| - 1.5 = 0.4714 d (to first order; the bar there is
        // 0.25 aim sin = 1.67e-9 at sin 0.667). The vertex is the circle's point on the u line.
        // Past the bar (inside the resolution, as PF2507's `beside` case, and past it) the
        // converged solve decides there is no vertex on both lines.
        let (a, se, _, _) = ball_and_roof();
        let z0 = 1.25_f64.sqrt();
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let (tol, res, aim) = (1e-6, 1e-7, 1e-8);
        // d, and what the re-solve must decide: Some(true) both, Some(false) apart, None
        // refused (a solve that stopped short; not reached by these surfaces).
        for (d, want) in [(1e-9, Some(true)), (1e-7, Some(false)), (1e-5, Some(false))] {
            let (lo, hi) = (-2.0, 2.0);
            let (xu, yv) = (h + d, h);
            let (uk, vk) = ((xu - lo) / (hi - lo), (yv - lo) / (hi - lo));
            let u = KnotVector::new(1, vec![0.0, 0.0, uk, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, vk, 1.0, 1.0]).unwrap();
            let mut points = Vec::new();
            for x in [lo, xu, hi] {
                for y in [lo, yv, hi] {
                    points.push([x, y, z0]);
                }
            }
            let plane = NurbsSurface::new(u, v, Net::new(3, 3, points).unwrap(), None).unwrap();
            let re = plane.domain();
            let b = Surface::Nurbs(Arc::new(plane));
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let p = Point3::new(xu, (1.0 - xu * xu).sqrt(), z0);
            let ua = a
                .invert(p, None, Some(&se), &mut budget, &stop)
                .unwrap()
                .into_foot()
                .at;
            let ub = Point2::new(uk, (p.y - lo) / (hi - lo));
            let xn = p.x - 0.1;
            let nb = Point3::new(xn, (1.0 - xn * xn).sqrt(), z0);
            let ubn = Point2::new((nb.x - lo) / (hi - lo), (nb.y - lo) / (hi - lo));
            let uan = a
                .invert(nb, None, Some(&se), &mut budget, &stop)
                .unwrap()
                .into_foot()
                .at;
            let m = March::new(
                [&a, &b],
                [&se, &re],
                &[],
                tol,
                res,
                Some(Length::from_mm(aim)),
                &mut budget,
                &stop,
            )
            .unwrap();
            let vs = verts(&m, &[([ua, ub], p), ([uan, ubn], nb)]);
            let w = vs[0];
            assert!(m.on_a_line(&w), "d {d:e}: the vertex is on the u line");
            let got = match m.on_both_lines(&w, 1, 1, vk) {
                Ok(Join::Both(j)) => {
                    assert_eq!((coord(&j.uv, 1, 0), coord(&j.uv, 1, 1)), (uk, vk));
                    Some(true)
                }
                Ok(Join::Apart) => Some(false),
                Err(e) => {
                    assert_eq!(e.name(), "ssi_uncertified", "d {d:e}");
                    None
                }
            };
            assert_eq!(got, want, "d {d:e}");
            // The cut's own line family never meets the vertex's line: decided apart.
            assert!(matches!(
                m.on_both_lines(&w, 1, 0, uk + 1e-12),
                Ok(Join::Apart)
            ));
        }
    }

    #[test]
    fn a_second_knot_line_solve_that_stops_short_refuses() {
        // PF2521 ruling 12-09: a re-solve that decides nothing refuses by name, never falls
        // through. Plane A is z = 0 with a u line at x = 0.5; plane B is x = z with a v line
        // at x = z = 1. Both lines run along y, so the two free coordinates (A's v, B's u)
        // move the points the same way: the Gauss-Newton system is singular at the start,
        // where the points also differ along y, so the gap's gradient is not within its
        // rounding. The solve stops short and refuses `Uncertified` at the vertex.
        let a = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 0.625, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(
                3,
                2,
                [-2.0, 0.5, 2.0]
                    .into_iter()
                    .flat_map(|x| [-2.0, 2.0].map(|y| [x, y, 0.0]))
                    .collect(),
            )
            .unwrap(),
            None,
        )
        .unwrap();
        let b = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 0.75, 1.0, 1.0]).unwrap(),
            Net::new(
                2,
                3,
                [0.0, 1.0]
                    .into_iter()
                    .flat_map(|u| {
                        [0.0, 0.75, 1.0].map(|v| [-2.0 + 4.0 * v, -2.0 + 4.0 * u, -2.0 + 4.0 * v])
                    })
                    .collect(),
            )
            .unwrap(),
            None,
        )
        .unwrap();
        let (ea, eb) = (a.domain(), b.domain());
        let (a, b) = (Surface::Nurbs(Arc::new(a)), Surface::Nurbs(Arc::new(b)));
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let m = March::new(
            [&a, &b],
            [&ea, &eb],
            &[],
            1e-6,
            1e-7,
            Some(Length::from_mm(1e-8)),
            &mut budget,
            &stop,
        )
        .unwrap();
        let uv = [Point2::new(0.625, 0.5), Point2::new(0.3, 0.2)];
        let st = m.state(uv).unwrap();
        let w = March::vert(&st, &frame(&st).unwrap(), 1.0);
        assert!(m.on_a_line(&w));
        match m.on_both_lines(&w, 1, 1, 0.75) {
            Err(e) => {
                assert_eq!(e.name(), "ssi_uncertified");
                assert_eq!(e.at(), Some(w.p));
            }
            Ok(j) => panic!("a solve that stopped short decided {j:?}"),
        }
    }

    /// A bilinear patch over `x` in `[size - 2, size + 2]` and `y` in `[-2, 2]`, of height
    /// `z = slope (x - at)`.
    fn tilted(size: f64, slope: f64, at: f64) -> NurbsSurface<3> {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [size - 2.0, size + 2.0]
            .into_iter()
            .flat_map(|x| [-2.0, 2.0].map(|y| [x, y, slope * (x - at)]))
            .collect();
        NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap()
    }

    /// The rounding floor (row PF5303) of two planes crossing at the slope `slope` (the
    /// tangent of their angle) along a line `size` from the origin, at the point of uv
    /// `(0.37, 0.61)` on both, which is on it.
    fn floor_at(size: f64, slope: f64) -> Option<f64> {
        let q = Point2::new(0.37, 0.61);
        let at = size - 2.0 + 4.0 * q.x;
        let (a, b) = (tilted(size, 0.0, at), tilted(size, slope, at));
        point_floor([&a, &b], [q, q])
    }

    /// PF5303: the rounding floor is the rounding at the point's size over the crossing
    /// angle. It grows as one over the angle (the inverse Jacobian's `1 / sin`) and with
    /// the point's size (the enclosures' rounding), so a graze far from the origin floors a
    /// proof where a steep crossing near it does not, whose floor is at the rounding.
    /// Tangent surfaces have no floor (no plane across the curve).
    #[test]
    fn the_rounding_floor_is_the_rounding_over_the_crossing_angle() {
        let f = |size, slope| floor_at(size, slope).unwrap();
        let by_angle = f(1e4, 1e-4) / f(1e4, 1e-2);
        assert!((50.0..=200.0).contains(&by_angle), "{by_angle}");
        let by_size = f(1e4, 1e-4) / f(4.0, 1e-4);
        assert!(by_size >= 1e2, "{by_size}");
        assert!(f(4.0, 0.5) < 1e-12, "{}", f(4.0, 0.5));
        assert!(floor_at(4.0, 0.0).is_none());
    }

    /// Two planes as NURBS patches meeting along the y axis: A is z = 0, B is x = z.
    fn planes_along_y() -> (Surface, Extent2d, Surface, Extent2d) {
        let a = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(
                2,
                2,
                [-2.0, 2.0]
                    .into_iter()
                    .flat_map(|x| [-2.0, 2.0].map(|y| [x, y, 0.0]))
                    .collect(),
            )
            .unwrap(),
            None,
        )
        .unwrap();
        let b = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(
                2,
                2,
                [-2.0, 2.0]
                    .into_iter()
                    .flat_map(|y| [-2.0, 2.0].map(|x| [x, y, x]))
                    .collect(),
            )
            .unwrap(),
            None,
        )
        .unwrap();
        let (ea, eb) = (a.domain(), b.domain());
        (
            Surface::Nurbs(Arc::new(a)),
            ea,
            Surface::Nurbs(Arc::new(b)),
            eb,
        )
    }

    #[test]
    fn a_span_off_the_surfaces_within_a_node_s_gap_keeps_the_node_s_bound() {
        // Row PF2548: a span from a vertex to a crossing node `e` away from the curve, no
        // longer than `2 e`, whose residual fails (here its start's tangent tilts out of
        // both planes), was conceded nothing, so a split that found no middle refused the
        // pair. It now keeps the node's bound, `e` plus its hull's farthest point from the
        // node, which holds every point of the span within that of the curve; a span
        // longer than `2 e` is conceded nothing, as before.
        let (a, ea, b, eb) = planes_along_y();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let mut m = March::new(
            [&a, &b],
            [&ea, &eb],
            &[],
            1e-6,
            1e-7,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let on_y = |y: f64| {
            let w = (y + 2.0) / 4.0;
            let st = m.state([Point2::new(0.5, w), Point2::new(w, 0.5)]).unwrap();
            March::vert(&st, &frame(&st).unwrap(), 1.0)
        };
        let (mut v0, mut v1) = (on_y(0.0), on_y(0.01));
        assert!(v0.t.y > 0.0);
        v0.t = Vec3::new(0.0, 0.8, 0.6);
        let span = Span {
            depth: 0,
            knots: false,
            turns: false,
            stuck: false,
            snapped: 0,
            proved: None,
            parent: f64::INFINITY,
        };
        let len = (v1.p - v0.p).length();
        for (e, conceded) in [(0.6 * len, true), (0.4 * len, false)] {
            v1.node = Some(e);
            let nodes = [(v1.p, e)];
            match m.span(&v0, &v1, &span, &nodes) {
                Verdict::Split {
                    conceded: Some(p), ..
                } => {
                    assert!(conceded, "e {e:e}: conceded {p:?}");
                    let c = Hermite::new(v0.p, v0.t, v1.p, v1.t);
                    let off = (0..=64)
                        .map(|i| {
                            let q = c.point(f64::from(i) / 64.0);
                            scx_num::fmath::hypot(q.x, q.z)
                        })
                        .fold(0.0_f64, f64::max);
                    assert!(off > 1e-5, "the span leaves the planes: {off:e}");
                    assert!(
                        p.dist >= off && p.on.iter().all(|&x| x >= off),
                        "{p:?} {off:e}"
                    );
                    assert!(p.dist <= e + 2.0 * len, "{p:?}");
                }
                Verdict::Split { conceded: None, .. } => assert!(!conceded, "e {e:e}"),
                _ => panic!("e {e:e}: the span's residual fails, so it is split"),
            }
        }
    }

    /// The last span into the crossing node of #21215's rounds section, 6 thick, on the forms
    /// fit of the flare round's offset (PF2726): its uv curve runs along the net's near-null
    /// direction. Every weight of the fourth derivative holds the exact polynomial's values
    /// along the span; the `S^(2,0)` weight, which bounds that span, lies inside the product
    /// of the derivatives' hulls (the enclosure before) but for rounding, at under half its
    /// size.
    #[test]
    fn the_fourth_derivative_s_weights_hold_the_span_and_are_narrower_than_the_hulls() {
        let b = [
            (6.705_282_942_863_676, -7.334_789_732_240_014e-5),
            (6.705_293_784_003_782, -7.341_397_393_851_853e-5),
            (6.707_235_308_735_946, 5.978_904_666_584_007e-6),
            (6.707_305_457_084_617, 8.320_461_568_782_667e-6),
        ];
        let delta = 1.222_444_934_764_059_3e-4;
        let p = b.map(|(x, y)| Vec2::new(iv(x), iv(y)));
        let w = fourth_weights(&p, iv(delta)).unwrap();
        // The derivatives of the Bezier in f64, at t, of one coordinate.
        let at = |t: f64, c: fn(&(f64, f64)) -> f64| {
            let r = 1.0 - t;
            let [q0, q1, q2, q3] = b.map(|q| c(&q));
            let d1 =
                3.0 * (r * r * (q1 - q0) + 2.0 * r * t * (q2 - q1) + t * t * (q3 - q2)) / delta;
            let d2 = 6.0 * (r * (q2 - 2.0 * q1 + q0) + t * (q3 - 2.0 * q2 + q1)) / (delta * delta);
            let d3 = 6.0 * (q3 - 3.0 * q2 + 3.0 * q1 - q0) / (delta * delta * delta);
            (d1, d2, d3)
        };
        // Each sampled weight inside its enclosure, up to the f64 sample's own rounding.
        let inside = |x: f64, e: Ivl| {
            let slack = 1e-9 * e.mag().max(x.abs());
            e.lo - slack <= x && x <= e.hi + slack
        };
        for i in 0..=64 {
            let t = f64::from(i) / 64.0;
            let ((a, c, g), (bb, d, h)) = (at(t, |q| q.0), at(t, |q| q.1));
            for (x, e) in [
                ((a * a) * (a * a), w.s40),
                (4.0 * a * a * a * bb, w.s31),
                (6.0 * a * a * bb * bb, w.s22),
                (4.0 * a * bb * bb * bb, w.s13),
                ((bb * bb) * (bb * bb), w.s04),
                (6.0 * c * a * a, w.s30),
                (6.0 * (2.0 * c * a * bb + d * a * a), w.s21),
                (6.0 * (c * bb * bb + 2.0 * d * a * bb), w.s12),
                (6.0 * d * bb * bb, w.s03),
                (3.0 * c * c + 4.0 * g * a, w.s20),
                (6.0 * c * d + 4.0 * (g * bb + h * a), w.s11),
                (3.0 * d * d + 4.0 * h * bb, w.s02),
            ] {
                assert!(inside(x, e), "t {i}/64: {x:e} outside {e:?}");
            }
        }
        // The enclosure before: the hulls of p' and p'', and p''', multiplied apart.
        let [b0, b1, b2, b3] = p;
        let dl = iv(delta);
        let d1v = hull2(&[b1 - b0, b2 - b1, b3 - b2].map(|q| q * (iv(3.0) / dl))).unwrap();
        let d2v =
            hull2(&[b2 - b1 - (b1 - b0), b3 - b2 - (b2 - b1)].map(|q| q * (iv(6.0) / (dl * dl))))
                .unwrap();
        let g = (b3 - b0 - (b2 - b1) * iv(3.0)).x * (iv(6.0) / (dl * dl * dl));
        let before = iv(3.0) * d2v.x * d2v.x + iv(4.0) * g * d1v.x;
        // Inside it but for the rounding counted.
        let slack = 1e-12 * before.mag();
        assert!(
            before.lo - slack <= w.s20.lo && w.s20.hi <= before.hi + slack,
            "{before:?} {:?}",
            w.s20
        );
        assert!(
            w.s20.mag() < 0.5 * before.mag(),
            "{:?} against {before:?}",
            w.s20
        );
    }

    /// PF3168: a knot cut that puts an end on a line without a vertex of its own (the
    /// snap and both-lines arms) is taken once per end and line family of a span; the next
    /// is a failed cut, so the same span cannot be cut there in every pass. A cut that adds
    /// a vertex makes spans with new ends, which may be snapped again.
    #[test]
    fn a_span_takes_a_cut_without_a_vertex_once_per_end_and_line_family() {
        let s = Span {
            depth: 3,
            knots: true,
            turns: true,
            stuck: false,
            snapped: 0,
            proved: None,
            parent: f64::INFINITY,
        };
        let mut cur = s;
        let mut taken = 0;
        for end in 0..2 {
            for k in 0..2 {
                for axis in 0..2 {
                    let next = cur.snap(end, k, axis);
                    assert!(next.is_some(), "end {end} k {k} axis {axis} taken once");
                    if let Some(n) = next {
                        assert!(n.proved.is_none() && n.knots && n.depth == 3);
                        assert!(n.snap(end, k, axis).is_none(), "and only once");
                        cur = n;
                        taken += 1;
                    }
                }
            }
        }
        assert_eq!(taken, 8);
        assert!((0..2).all(|e| (0..2).all(|k| (0..2).all(|x| cur.snap(e, k, x).is_none()))));
        let fresh = cur.fresh();
        assert!(fresh.snap(0, 1, 0).is_some() && fresh.depth == 3 && fresh.knots);
    }

    /// A square tube along z from 0 to 100, one net with a period of 1 round it, whose last row stands
    /// off its first by 1e-7 one way at the bottom and the other way at the top.
    fn tube_that_steps() -> Surface {
        let round = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let by = 1e-7;
        let mut points: Vec<[f64; 3]> = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 100.0]])
            .collect();
        points.extend([[1.0 - by, 0.0, 0.0], [1.0 + by, 0.0, 100.0]]);
        let net = NurbsSurface::new(round, along, Net::new(5, 2, points).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(net.with_stated_period(ParamAxis::U).unwrap()))
    }

    /// The residual of the chord of the form between `from` and `to` on [`tube_that_steps`], and how far
    /// the chord's ends are from the tube.
    fn chord_on_the_tube(from: Point2, to: Point2) -> (Option<f64>, f64) {
        let tube = tube_that_steps();
        let e = Extent2d::from_bounds(-0.2, 0.2, 0.2, 1.1).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut m = March::new(
            [&tube, &tube],
            [&e, &e],
            &[],
            1e-5,
            1e-5,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let form = Surface::Nurbs(Arc::clone(m.side(0).n.as_ref().unwrap()));
        let [p, q] = [from, to].map(|at| form.point(at));
        let t = (q - p).normalized().unwrap().as_vec();
        let vel = (to - from) * (1.0 / (q - p).length());
        let ends = [(from, p), (to, q)].map(|(uv, p)| ([uv, uv], p, t, [vel, vel]));
        let pc = [0.0, 1.0, 2.0, 3.0].map(|k| from + (to - from) * (k / 3.0));
        let off = (p - tube.point(from))
            .length()
            .max((q - tube.point(to)).length());
        (
            span_residuals(&mut m, ends, &[pc, pc]).map(|r| r[0].min(r[1])),
            off,
        )
    }

    /// Row `PF9993`: past the tube's open end its two end rows part further than on it (t2 1323V), and the copies laid
    /// out are that much further off it. A span that ends at the cut is charged for the step there.
    #[test]
    fn copies_past_an_open_end_are_charged_for_how_far_they_run_off() {
        let at = Point2::new;
        for (from, to, least) in [
            (at(0.001, 1.09), at(0.001, 1.10), 1.19e-7),
            (at(0.001, 1.5), at(0.001, 1.6), 2.19e-7),
            (at(-0.001, 0.865), at(0.0, 0.875), 7.4e-8),
        ] {
            let (r, off) = chord_on_the_tube(from, to);
            assert!(off > least, "{to:?}: {off:e}");
            let r = r.unwrap();
            assert!(off <= r && r <= 8.0 * off, "{to:?}: {r:e} for {off:e}");
        }
        let (r, _) = chord_on_the_tube(at(-0.002, 0.864), at(-0.001, 0.865));
        assert!(r.unwrap() < 1e-12, "{r:?}");
    }

    /// A stretch of [`tube_that_steps`] `turns` long, from half a turn on.
    fn turns_of_the_tube(turns: f64) -> Extent2d {
        Extent2d::from_bounds(0.5, 0.0, 0.5 + turns, 1.0).unwrap()
    }

    /// A square tube of period 1 along z, one ring of its net at each whole z below `long`, its last row
    /// 1e-7 off its first; every other ring of the weight `other`, the rest 1, where one is given.
    fn tube_of_rings(long: u32, other: Option<f64>) -> Arc<NurbsSurface<3>> {
        let mut knots = vec![0.0];
        knots.extend((0..long).map(f64::from));
        knots.push(f64::from(long - 1));
        let along = KnotVector::new(1, knots).unwrap();
        let round = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let ring = [
            [1.0, 0.0],
            [0.0, 1.0],
            [-1.0, 0.0],
            [0.0, -1.0],
            [1.0 - 1e-7, 0.0],
        ];
        let rows = long as usize;
        let points = (ring.iter())
            .flat_map(|&[x, y]| (0..long).map(move |k| [x, y, f64::from(k)]))
            .collect();
        let points = Net::new(5, rows, points).unwrap();
        let weights = other.map(|w| {
            let all = (0..5 * rows).map(|k| if (k % rows).is_multiple_of(2) { 1.0 } else { w });
            Net::new(5, rows, all.collect()).unwrap()
        });
        let n = NurbsSurface::new(round, along, points, weights).unwrap();
        Arc::new(n.with_stated_period(ParamAxis::U).unwrap())
    }

    fn short_at(limit: u64) -> SsiError {
        SsiError::Budget(Budget::new(limit).charge(limit + 1).unwrap_err())
    }

    /// Row `PF9993`: a net's copies are counted, and paid for, before they are laid out (t2 1323V). What
    /// the budget or the stop cuts is said so, where more copies than are ever laid out are no form (t2
    /// 1326N).
    #[test]
    fn copies_are_paid_for_before_they_are_laid_out() {
        let tube = tube_that_steps();
        let (go, halt) = (Stop::new(), Stop::new());
        halt.set();
        let ask = |turns: f64, limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let form = nurbs(&tube, &turns_of_the_tube(turns), &mut budget, stop);
            (form.map(|f| f.is_some()), budget.used())
        };
        assert_eq!(ask(0.25, 0, &go), (Ok(true), 0));
        assert_eq!(ask(99.0, 16, &go), (Ok(true), 16));
        assert_eq!(ask(99.0, 15, &go), (Err(short_at(15)), 16));
        assert_eq!(ask(99.0, 16, &halt), (Err(SsiError::Stopped), 16));
        let (n, e) = (tube_of_rings(64, None), turns_of_the_tube(4000.0));
        let (points, _) = copies_over(&n, &e).unwrap();
        assert!(points > LAID_POINTS);
        let mut none = Budget::new(0);
        assert!(over_copies(&n, &e, &mut none, &go).unwrap().is_none());
        assert_eq!(none.used(), 0);
    }

    /// Row `PF9993`: every call that sets a march up ends with the budget's or the stop's own error where
    /// that cuts a net's copies, also where nothing after it would charge again (t2 1326N).
    #[test]
    fn a_call_whose_copies_are_not_paid_for_says_so() {
        type Call<'a> = &'a dyn Fn(&mut Budget, &Stop) -> Result<(), SsiError>;

        let tube = tube_that_steps();
        let flat = Surface::Nurbs(Arc::new(stepped(0.0)));
        let (long, short) = (
            turns_of_the_tube(99.0),
            Extent2d::from_bounds(0.0, -1.0, 4.0, 1.0).unwrap(),
        );
        let (s, e) = ([&tube, &flat], [&long, &short]);
        let uv = [Point2::new(50.1, 0.5), Point2::new(1.5, 0.1)];
        let p = tube.point(uv[0]);
        let end = super::super::TouchEnd {
            point: p,
            uv,
            err: 0.0,
            by: 0.0,
            held: 1e-4,
            chart: None,
            sheets: None,
            crossed: 0,
            owes: false,
            bend: None,
            along: None,
        };
        let calls: [(&str, u64, Call<'_>); 4] = [
            ("seam_point", 17, &|budget, stop| {
                super::super::seam_point(s, e, uv, p, 1e-5, 1e-5, budget, stop)
                    .map(|on| assert!(on.is_none()))
            }),
            ("reader", 16, &|budget, stop| {
                super::super::reader(s, e, 1e-5, budget, stop).map(|_| ())
            }),
            ("by_each_arm", 16, &|budget, stop| {
                super::super::by_each_arm(s, e, &end, &[], 1e-5, budget, stop).map(|_| ())
            }),
            ("rounding_floor", 16, &|budget, stop| {
                rounding_floor(s, e, &[(uv, p)], budget, stop).map(|_| ())
            }),
        ];
        let (go, halt) = (Stop::new(), Stop::new());
        halt.set();
        for (name, exact, call) in calls {
            assert_eq!(call(&mut Budget::new(exact), &go), Ok(()), "{name}");
            let few = call(&mut Budget::new(exact - 1), &go);
            assert_eq!(few, Err(short_at(exact - 1)), "{name}");
            let stopped = call(&mut Budget::new(exact), &halt);
            assert_eq!(stopped, Err(SsiError::Stopped), "{name}");
        }
    }

    /// Row `PF9993`: the weights that say how a gap grows past an open end are read once for a form, paid
    /// for, and the reading can be stopped (t2 1326N). Here 5 rows of 4096 weights, 1 and 1.25 by turns.
    #[test]
    fn the_weights_of_a_form_are_read_once_and_paid_for() {
        let long = 4096_u32;
        let n = tube_of_rings(long, Some(1.25));
        let e = Extent2d::from_bounds(-0.2, 0.0, 0.2, f64::from(long - 1)).unwrap();
        // Two copies of the net, then its weights.
        let (copies, read) = (640, 320);
        let (go, halt) = (Stop::new(), Stop::new());
        halt.set();
        let s = Surface::Nurbs(Arc::clone(&n));
        let mut budget = Budget::unlimited();
        let sd = super::super::Side::new(&s, &e, 1e-5, &mut budget, &go).unwrap();
        assert_eq!(budget.used(), copies + read);
        for (limit, short) in [(copies + read, None), (copies + read - 1, Some(()))] {
            let form = over_copies(&n, &e, &mut Budget::new(limit), &go);
            assert_eq!(form.err(), short.map(|()| short_at(limit)));
        }
        let mut whole = Budget::unlimited();
        let stopped = PastEnd::each(&n, &mut whole, &halt);
        assert_eq!(stopped.err(), Some(SsiError::Stopped));
        assert_eq!(whole.used(), read);

        // A quarter of the end span out `(y + sqrt(y^2 - 1))` is `1.5 + sqrt(1.25)`; three spans out the
        // weights have no lower bound above 0.
        let top = f64::from(long - 1);
        let past = |by: f64| sd.run_on([iv(0.0), Ivl::new(top - 1.0, top + by)]);
        assert_eq!(past(0.0), Some(1.0));
        let root = 1.5 + 1.25_f64.sqrt();
        let share = 1.25 / (0.5 * (2.25 - 0.25 * root));
        let by_hand = root * root * share * share;
        let grown = past(0.25).unwrap();
        assert!((grown / by_hand - 1.0).abs() < 1e-12, "{grown} {by_hand}");
        assert_eq!(past(3.0), None);
    }

    /// PF3168: two knot lines of one family closer than the resolution, the branch crossing
    /// both. The cut at the first puts a vertex on it; the span after crosses the second
    /// within the resolution of that vertex, so the cut snaps the vertex's parameter onto the
    /// second line (no vertex of its own, and two lines of one family never meet, so it is not
    /// re-solved on both); the span before then crosses the first line again and snaps it
    /// back. Before PF3168 the two spans put the vertex back and forth in every pass and the
    /// refinement never ended (union #94 of the aircraft design, surface b's u knot lines
    /// 0.07235008485 and 0.07235004906). Each such cut is now taken once per span end and
    /// line family, and every pass is charged, so certify ends well within a small budget.
    #[test]
    fn two_knot_lines_of_one_family_within_the_resolution_do_not_ping_pong() {
        let (a, se, _, _) = ball_and_roof();
        let z0 = 1.25_f64.sqrt();
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let (lo, hi) = (-2.0, 2.0);
        for d in [1e-9_f64, 2e-8, 3.6e-8] {
            let (x1, x2) = (h, h + d);
            let (k1, k2) = ((x1 - lo) / (hi - lo), (x2 - lo) / (hi - lo));
            let u = KnotVector::new(1, vec![0.0, 0.0, k1, k2, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let mut points = Vec::new();
            for x in [lo, x1, x2, hi] {
                for y in [lo, hi] {
                    points.push([x, y, z0]);
                }
            }
            let plane = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None).unwrap();
            let re = plane.domain();
            let b = Surface::Nurbs(Arc::new(plane));
            let mut setup = Budget::unlimited();
            let stop = Stop::new();
            let pts: Vec<([Point2; 2], Point3)> = [15.0_f64, 75.0]
                .iter()
                .map(|deg| {
                    let th = deg.to_radians();
                    let p = Point3::new(scx_num::fmath::cos(th), scx_num::fmath::sin(th), z0);
                    let ua = a
                        .invert(p, None, Some(&se), &mut setup, &stop)
                        .unwrap()
                        .into_foot()
                        .at;
                    let ub = Point2::new((p.x - lo) / (hi - lo), (p.y - lo) / (hi - lo));
                    ([ua, ub], p)
                })
                .collect();
            let (tol, res) = (1e-6, 1e-7);
            let mut budget = Budget::new(10_000);
            let mut m = March::new(
                [&a, &b],
                [&se, &re],
                &[],
                tol,
                res,
                None,
                &mut budget,
                &stop,
            )
            .unwrap();
            let vs = verts(&m, &pts);
            // Before PF3168 every gap here spent the whole budget (`Budget(Exhausted)`).
            let got = m.certify(vs, false);
            drop(m);
            let (out, _) = got.unwrap_or_else(|e| panic!("d {d:e}: {e:?}"));
            assert!(budget.used() <= 1_000, "d {d:e}: used {}", budget.used());
            // The branch is the unit circle at z0; no two vertices within the resolution.
            for w in &out {
                let r = scx_num::fmath::hypot(w.p.x, w.p.y);
                assert!(
                    (r - 1.0).abs() <= tol && (w.p.z - z0).abs() <= tol,
                    "d {d:e}: {w:?}"
                );
            }
            for pair in out.windows(2) {
                let len = (pair[1].p - pair[0].p).length();
                assert!(len > res, "d {d:e}: a span of {len:e}");
            }
        }
    }

    /// Row PF3760: under the sampled rule the march cuts spans (and limits velocities) only
    /// at a net's knot lines where its first partials may jump; the Prove arm cuts at every
    /// line where the net is less than three times differentiable. The bicubic's `u = 0.5`
    /// (twice differentiable) and its `v = 0.4` (degree 2, once) bound a span's cell under
    /// Prove only; the roof's ridge (degree 1, only continuous) and a cylinder's quarter
    /// joins (degree 2, double knots: the pieces its own uv is laid out in) under both.
    #[test]
    fn the_sampled_rule_cuts_only_where_a_net_may_crease() {
        use scx_num::frame::{Frame, Sense};
        use scx_surface::Cylinder;
        let (smooth, ridge) = (surface(), roof());
        let (se, re) = (smooth.domain(), ridge.domain());
        let (smooth, ridge) = (
            Surface::Nurbs(Arc::new(smooth)),
            Surface::Nurbs(Arc::new(ridge)),
        );
        let r = 2.0;
        let quarter = 0.5 * core::f64::consts::PI * r;
        let cyl = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap(),
        );
        let ce = Extent2d::from_bounds(0.0, -1.0, 3.0 * quarter, 1.0).unwrap();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        for sampled in [false, true] {
            let mut m = March::new(
                [&smooth, &ridge],
                [&se, &re],
                &[],
                1e-7,
                1e-9,
                None,
                &mut budget,
                &stop,
            )
            .unwrap();
            m.rule = if sampled {
                super::super::Rule::SAMPLED
            } else {
                super::super::Rule::CERTIFIED
            };
            let (u_hi, v_hi) = if sampled { (1.0, 1.0) } else { (0.5, 0.4) };
            assert_eq!(m.cell(0, 0, 0.2, 0.3), (0.0, u_hi), "sampled {sampled}");
            assert_eq!(m.cell(0, 1, 0.1, 0.2), (0.0, v_hi), "sampled {sampled}");
            assert_eq!(m.cell(1, 0, 0.2, 0.3), (0.0, 0.5), "sampled {sampled}");
            drop(m);
            let mut m = March::new(
                [&cyl, &ridge],
                [&ce, &re],
                &[],
                1e-7,
                1e-9,
                None,
                &mut budget,
                &stop,
            )
            .unwrap();
            m.rule = if sampled {
                super::super::Rule::SAMPLED
            } else {
                super::super::Rule::CERTIFIED
            };
            let (lo, hi) = m.cell(0, 0, 1.2 * quarter, 1.5 * quarter);
            assert!(
                (lo - quarter).abs() <= 1e-12 * quarter
                    && (hi - 2.0 * quarter).abs() <= 1e-12 * quarter,
                "sampled {sampled}: {lo} {hi}"
            );
        }
    }

    /// Row PF3760: a branch across the roof's ridge turns there at a triple knot under the
    /// sampled rule as under Prove: the ridge is a line the sampled rule still cuts at.
    #[test]
    fn a_branch_across_a_crease_turns_there_under_the_sampled_rule() {
        let (a, se, b, re) = ball_and_roof();
        let tol = 1e-7;
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let pts = ridge_points(&a, &se, 0.0);
        let mut m = March::new(
            [&a, &b],
            [&se, &re],
            &[],
            tol,
            1e-9,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        m.rule = super::super::Rule::SAMPLED;
        let br = ridge_branch(&mut m, &pts);
        let turns = turns(&br);
        assert_eq!(turns.len(), 1, "{:?}", br.curve.knot_vector());
        let q = turns[0];
        assert!(q[0].abs() <= 1e-9 && (q[2] - 1.0).abs() <= 1e-9, "{q:?}");
        // The samples the sampled rule reads: the curve stays on both surfaces within the
        // span test's bars.
        let d = br.curve.knot_vector().domain();
        for i in 0..=200 {
            let t = d.min() + (d.max() - d.min()) * f64::from(i) / 200.0;
            let q = br.curve.point(t, Approach::Above).unwrap();
            let p = Point3::new(q[0], q[1], q[2]);
            let on_ball = ((p - Point3::new(0.0, 0.0, 0.0)).length() - 1.5).abs();
            let on_roof = (p.z - (1.0 - 0.5 * p.x.abs())).abs();
            assert!(on_ball <= 4.0 * tol && on_roof <= 4.0 * tol, "{p:?}");
        }
    }

    /// Row PF5822: a side whose extent leaves its surface's domain (here a cone's `u` over
    /// more than a turn) has no NURBS form, so no residual encloses a span on it and under
    /// the proved rule no span proves. The branch is refused `Uncertified` from the sides,
    /// before any split: refining the circle's spans to the resolution first spent the
    /// caller's budget (a run-out round's cut on its end cone, 137,437 spans to depth 11).
    #[test]
    fn a_side_with_no_nurbs_form_refuses_before_any_split() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_surface::{Cone, Plane};
        let a = Surface::Plane(Plane::new(Frame::WORLD));
        let b = Surface::Cone(
            Cone::new(Frame::WORLD, Length::from_mm(1.0), 0.3, Sense::Forward).unwrap(),
        );
        let ea = Extent2d::from_bounds(-2.0, -2.0, 2.0, 2.0).unwrap();
        let eb = Extent2d::from_bounds(-0.1, -0.5, 1.2, 0.5).unwrap();
        let form = |s, e| nurbs(s, e, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(form(&b, &eb).is_none());
        assert!(form(&a, &ea).is_some());
        let stop = Stop::new();
        let mut find = Budget::unlimited();
        let pts: Vec<([Point2; 2], Point3)> = (0..5)
            .map(|i| {
                let th = 0.1 * core::f64::consts::TAU * f64::from(i);
                let p = Point3::new(scx_num::fmath::cos(th), scx_num::fmath::sin(th), 0.0);
                let ub = b
                    .invert(p, None, None, &mut find, &stop)
                    .unwrap()
                    .into_foot()
                    .at;
                ([Point2::new(p.x, p.y), ub], p)
            })
            .collect();
        let mut budget = Budget::new(1_000);
        let mut m = March::new(
            [&a, &b],
            [&ea, &eb],
            &[],
            1e-7,
            1e-6,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let vs = verts(&m, &pts);
        assert!(
            matches!(
                m.certify(vs.clone(), false),
                Err(SsiError::Uncertified { .. })
            ),
            "refused from the sides"
        );
        drop(m);
        assert!(budget.used() <= 1, "{}", budget.used());
        // a stop asked for still stops the branch, not refused as uncertifiable
        let stopped = Stop::new();
        stopped.set();
        let mut budget = Budget::new(1_000);
        let mut m = March::new(
            [&a, &b],
            [&ea, &eb],
            &[],
            1e-7,
            1e-6,
            None,
            &mut budget,
            &stopped,
        )
        .unwrap();
        assert!(matches!(m.certify(vs, false), Err(SsiError::Stopped)));
    }

    /// Row PF9234, review 1322R: the x axis between two planes, one of them a net with four knot
    /// lines within 5e-7 of the axis' start. The start keeps its place and the span runs over the
    /// lines, under both rules and in both orders; before, the sampled rule refused it. With the
    /// middle one of those rows raised the axis is no cut there, and both rules say so: a span let
    /// over its lines is still tested on both surfaces.
    #[test]
    fn a_cut_that_starts_beside_knot_lines_keeps_its_ends() {
        let rows = [0.0, 2e-7, 3e-7, 4e-7, 5e-7, 1.0];
        let net = |rows: &[f64], at: &dyn Fn(f64, f64) -> [f64; 3]| {
            let mut u = vec![0.0];
            u.extend_from_slice(rows);
            u.push(1.0);
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let pts = (rows.iter()).flat_map(|&u| [at(u, -0.5), at(u, 0.5)]);
            let pts = Net::new(rows.len(), 2, pts.collect()).unwrap();
            let u = KnotVector::new(1, u).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, pts, None).unwrap()))
        };
        let wall = net(&[0.0, 1.0], &|u, v| [u, 0.0, v]);
        let whole = Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)).unwrap();
        let ends = [0.0, 1.0].map(|x| ([Point2::new(x, 0.5); 2], Point3::new(x, 0.0, 0.0)));
        for raised in [0.0, 1e-3] {
            let floor = net(&rows, &|u, v| {
                [u, v, if u == rows[2] { raised } else { 0.0 }]
            });
            for pair in [[&floor, &wall], [&wall, &floor]] {
                for rule in [super::super::Rule::SAMPLED, super::super::Rule::CERTIFIED] {
                    let mut budget = Budget::unlimited();
                    let stop = Stop::new();
                    let (tol, res) = (1e-7, 1e-6);
                    let mut m = March::new(
                        pair,
                        [&whole, &whole],
                        &[],
                        tol,
                        res,
                        None,
                        &mut budget,
                        &stop,
                    )
                    .unwrap();
                    m.rule = rule;
                    let vs = verts(&m, &ends);
                    let got = m.certify(vs, false);
                    if raised > 0.0 {
                        let refused = matches!(got, Err(SsiError::Uncertified { .. }));
                        assert!(refused, "{rule:?}: a raised row passed");
                        continue;
                    }
                    let (out, _) = got.unwrap_or_else(|e| panic!("{rule:?}: {e:?}"));
                    for (v, (uv, p)) in [out[0], out[out.len() - 1]].iter().zip(ends) {
                        assert_eq!((v.uv, v.p), (uv, p), "{rule:?}");
                    }
                }
            }
        }
    }
}
