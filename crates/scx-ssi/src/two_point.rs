// Written for solidcorex. Apache-2.0.
//! The pin's two-point surface intersection (`sm_TwoPntsIntersection`,
//! `fillet_geom/p1.rs`, over `PointBasedSurfaceIntersect`): the curve where two sides meet,
//! traced from a known point on both to another, as the pin's `TraceCurve` steps it with its
//! `ComputeNextPoint`, `TestSpanAccuracy` and `FlushCurve`.
//!
//! - **Steps.** The first is `100 tol`. A span that fails is shortened by 1.5 until it holds;
//!   an easy span (not clipped, not shortened, its distance under `tol / 8` and its turn under
//!   a quarter of [`TURN`]) is lengthened by 1.5 until a span fails, then steps back one. The
//!   step carries over to the next point, and the last step is clipped to the far end
//!   ([`Pair::clip`]).
//! - **Point.** Each point is the guess `x + rate h`, refined onto both sides in the plane
//!   through the guess across the previous tangent ([`Pair::refine`]).
//! - **Span test.** The tangent's turn within [`TURN`], and at five inner stations the sides'
//!   points at the span's Hermite in their parameters within `tol` of the span's 3D Hermite
//!   ([`Pair::gap`]). Beyond the pin (row PF8590): the Hermite there also lies within `2 tol`
//!   of the line the sides cross in ([`Pair::off`]). Sides that meet at a thin edge hold a
//!   curve to `tol` each while they cross `tol / sin(angle)` away from it, one running
//!   through the other between the two.
//! - **Gap.** Beyond the pin (row PF8787): what a trace states of its distance from the sides is
//!   read on the spans it returns, a merged one's own and not those it replaced, at their ends
//!   too, with the sag between the points read (`general::sampled`'s `record`, as the march
//!   records its spans). A reading, not a bound.
//! - **Parameter.** Each point's parameter is the previous one's plus the 3D chord, and a last
//!   span under a tenth of the one before is merged into it where the merged span holds.
//!
//! Nothing here is proved: a span is taken by its samples. [`trace`] is the stepping over any
//! [`Pair`] (a round's patch and a swept wall, scx-blend's mixed corner); [`between`] traces
//! two [`Surface`]s in the sampled arm of a decision site, whose licence it takes.
//!
//! scx idiom over pin shape: the pin's intersector is one stateful object with overridable
//! steps (`IntersectorVirtuals`) and tsect-point tables; here the stepping is one function
//! over a [`Pair`] trait (the sides' evaluation, refinement and end) and its points are values.
//! The pin's end on a parameter line is the step clipped to it ([`Pair::clip`]); its end on a
//! given point is the pin's `TestPoint` after a step's span holds ([`Pair::lands`]).

use std::sync::Arc;

use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::math::{EFF_ZERO, EFF_ZERO_RAD, EFF_ZERO_SQRT};

use crate::general::{PIN_SPAN_TURN, node_branches, record};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;

mod arcs;
use arcs::{Told, branch_of};

/// The largest turn of the tangent over one traced span: the pin's two-point intersection's
/// angle tolerance, 30 degrees.
pub const TURN: f64 = core::f64::consts::PI / 6.0;

/// The most points a trace takes before it gives up.
const MOST: usize = 5000;

/// One traced point: the sides' parameters `x`, its place, its unit tangent, the rates of the
/// parameters along it (per unit of arc), and its chord-length parameter.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Station<const N: usize> {
    /// The sides' parameters.
    pub x: [f64; N],
    /// The point.
    pub p: Point3,
    /// The unit tangent.
    pub t: Vec3,
    /// The rates of `x` along the tangent, per unit of arc.
    pub rate: [f64; N],
    /// The chord-length parameter.
    pub s: f64,
    /// How far each side's point at `x` lies from `p` ([`Pair::gap`] there).
    pub stands: [f64; 2],
    /// How far the sides miss each other here, where it is a node the trace runs over: a point
    /// where they are parallel, passed on the branch the trace came in on ([`Pair::onward`]).
    /// 0 at any other.
    pub miss: f64,
}

/// The two sides of a trace, as [`trace`] reads them, in parameters `x` of `N` coordinates
/// (both sides' together).
pub trait Pair<const N: usize> {
    /// A failure of the sides' evaluation, handed on as [`TraceError::Pair`].
    type Error;

    /// The point at `x`.
    ///
    /// # Errors
    ///
    /// The sides'.
    fn point(&self, x: [f64; N]) -> Result<Point3, Self::Error>;

    /// The station at `x` with its tangent along `along` (its `s` left 0); `None` where the
    /// sides have no crossing direction there (they touch, or a side has no normal).
    ///
    /// # Errors
    ///
    /// The sides'.
    fn station(&self, x: [f64; N], along: Vec3) -> Result<Option<Station<N>>, Self::Error>;

    /// The station at the trace's far end `x`, reached by a span from `prev`, and whether its
    /// tangent is the sides' own there: where it is not, the span is still to be tested.
    /// `None` as [`station`](Pair::station)'s.
    ///
    /// # Errors
    ///
    /// The sides'.
    #[allow(clippy::type_complexity)]
    fn arrive(
        &self,
        prev: &Station<N>,
        x: [f64; N],
    ) -> Result<Option<(Station<N>, bool)>, Self::Error> {
        Ok(self.station(x, prev.t)?.map(|s| (s, true)))
    }

    /// The point on both sides nearest `guess` in the plane through `q` across `t` (the pin's
    /// local intersection in its trace), within `tol` of both; `None` where none is found.
    ///
    /// # Errors
    ///
    /// The sides'.
    fn refine(
        &self,
        guess: [f64; N],
        q: Point3,
        t: Vec3,
        tol: f64,
    ) -> Result<Option<[f64; N]>, Self::Error>;

    /// How far each side's point at `x` lies from `c`.
    ///
    /// # Errors
    ///
    /// The sides'.
    fn gap(&self, x: [f64; N], c: Point3) -> Result<[f64; 2], Self::Error>;

    /// How far `c`, near the sides' points at `x`, lies from the line the sides cross in, to
    /// first order (the line their tangent planes share), less what a gap of `miss` between them
    /// moves that line by, `miss` over the sine of their angle. `None` where they give no such
    /// line (they are parallel there, or close on the touch the trace ends on), or do not say.
    ///
    /// # Errors
    ///
    /// The sides'.
    fn off(&self, x: [f64; N], c: Point3, miss: f64) -> Result<Option<f64>, Self::Error> {
        let _ = (x, c, miss);
        Ok(None)
    }

    /// Where a step of length `h` from `prev` reaches the trace's far end: the step clipped
    /// to it and the end's parameters; `None` where it stops short.
    ///
    /// # Errors
    ///
    /// The sides'.
    fn clip(&self, prev: &Station<N>, h: f64) -> Result<Option<(f64, [f64; N])>, Self::Error>;

    /// Where a span that holds, from `prev` to `next`, has passed the trace's far end point:
    /// the end's parameters, the span then ending on it as it is given (the pin's `TestPoint`
    /// snap onto its end point, asked of a step after its span test). `None` where the span
    /// does not pass it, or the trace's end is not a point (it is then the step's
    /// [`clip`](Pair::clip)).
    ///
    /// # Errors
    ///
    /// The sides'.
    fn lands(&self, prev: &Station<N>, next: &Station<N>) -> Result<Option<[f64; N]>, Self::Error> {
        let _ = (prev, next);
        Ok(None)
    }

    /// Where the sides are parallel beside the step's point `x` from `prev`, taken as the
    /// step's point (the pin's `compute_point_values` step 7); `None` where there is none or
    /// the sides are not near tangent there.
    ///
    /// # Errors
    ///
    /// The sides'.
    fn parallel(&self, prev: &Station<N>, x: [f64; N]) -> Result<Option<[f64; N]>, Self::Error> {
        let _ = (prev, x);
        Ok(None)
    }

    /// The far end where it is a node of the sides ahead of `prev`, within a step of length `h`:
    /// the trace may step onto it before the sides' crossing turns off beside it.
    ///
    /// # Errors
    ///
    /// The sides'.
    fn node_ahead(&self, prev: &Station<N>, h: f64) -> Result<Ahead<N>, Self::Error> {
        let _ = (prev, h);
        Ok(Ahead::No)
    }

    /// The station at `x`, where the sides are parallel ([`parallel`](Pair::parallel)), on the
    /// branch through it that carries on the span from `prev`; `None` where the sides settle no
    /// such branch.
    ///
    /// # Errors
    ///
    /// The sides'.
    fn onward(&self, prev: &Station<N>, x: [f64; N]) -> Result<Option<Station<N>>, Self::Error> {
        let _ = (prev, x);
        Ok(None)
    }
}

/// Why a trace stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TraceError<E> {
    /// The sides' evaluation failed.
    Pair(E),
    /// No step holds: the trace does not reach its far end.
    Miss,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was set.
    Stopped,
}

/// A trace: its stations from the start to the far end, and how far its spans stand off the
/// sides.
#[derive(Debug, Clone, PartialEq)]
pub struct Trace<const N: usize> {
    /// The stations, the first at the start and the last at the far end.
    pub stations: Vec<Station<N>>,
    /// What the spans between the stations are recorded within of either side ([`recorded`]):
    /// a reading, not a bound.
    pub gap: f64,
}

/// How far each side stands from a span at its five inner stations ([`samples`]).
type Reads = [[f64; 5]; 2];

/// The largest of `reads`.
fn largest(reads: &Reads) -> f64 {
    reads.iter().flatten().fold(0.0_f64, |m, &d| m.max(d))
}

/// What the spans of `stations` are recorded within of either side, from their inner readings
/// `reads`, one a span: each side's distance at the span's ends and inner stations, with the
/// sag between them ([`record`], rows PF3824 and PF8787). `None` where one is not a number.
fn recorded<const N: usize>(stations: &[Station<N>], reads: &[Reads]) -> Option<f64> {
    let mut most = 0.0_f64;
    for (w, [a, b]) in stations.windows(2).zip(reads) {
        let [from, to] = w else { continue };
        let ([a0, b0], [a1, b1]) = (from.stands, to.stands);
        for (from, inner, to) in [(a0, a, a1), (b0, b, b1)] {
            let [r1, r2, r3, r4, r5] = *inner;
            let col = [from, r1, r2, r3, r4, r5, to];
            // distances: the sum is finite only where each is
            if !col.iter().sum::<f64>().is_finite() {
                return None;
            }
            most = most.max(record(&col));
        }
    }
    Some(most)
}

/// The cubic Hermite blend of `a`, `da`, `b`, `db` at `w` in `[0, 1]`: weights of the four.
fn hermite(w: f64) -> [f64; 4] {
    let (w2, w3) = (w * w, w * w * w);
    [
        2.0 * w3 - 3.0 * w2 + 1.0,
        w3 - 2.0 * w2 + w,
        -2.0 * w3 + 3.0 * w2,
        w3 - w2,
    ]
}

/// The pin's span test (`TestSpanAccuracy`): the tangent's turn within [`TURN`], and at five
/// inner stations the sides' points at the span's Hermite in their parameters within `tol`
/// of the span's 3D Hermite. Returns whether the span holds, its distances (all read where it
/// holds) and the turn.
fn span<const N: usize, P: Pair<N>>(
    pair: &P,
    a: &Station<N>,
    b: &Station<N>,
    tol: f64,
) -> Result<(bool, Reads, f64), P::Error> {
    let h = b.s - a.s;
    let turn = fmath::acos(a.t.dot(b.t).clamp(-1.0, 1.0));
    if turn > TURN && h > 1e-14 {
        return Ok((false, [[0.0; 5]; 2], turn));
    }
    let (ok, reads) = samples(pair, a, b, tol)?;
    Ok((ok && on_crossing(pair, a, b, tol)?, reads, turn))
}

/// The inner station at `w` in `(0, 1)` of the span from `a` to `b`: its Hermite in the sides'
/// parameters and in 3D.
fn inner<const N: usize>(a: &Station<N>, b: &Station<N>, w: f64) -> ([f64; N], Point3) {
    let h = b.s - a.s;
    let [h0, h1, h2, h3] = hermite(w);
    let mut x = [0.0; N];
    for (k, slot) in x.iter_mut().enumerate() {
        let (ax, bx) = (a.x.get(k).copied(), b.x.get(k).copied());
        let (ar, br) = (a.rate.get(k).copied(), b.rate.get(k).copied());
        let (Some(ax), Some(bx), Some(ar), Some(br)) = (ax, bx, ar, br) else {
            continue;
        };
        *slot = ax * h0 + ar * h * h1 + bx * h2 + br * h * h3;
    }
    let c = a.p + ((b.p - a.p) * h2 + a.t * (h * h1) + b.t * (h * h3));
    (x, c)
}

/// The span test's five inner stations ([`span`]): whether each lies within `tol`, and the
/// distances read (up to the first that does not).
fn samples<const N: usize, P: Pair<N>>(
    pair: &P,
    a: &Station<N>,
    b: &Station<N>,
    tol: f64,
) -> Result<(bool, Reads), P::Error> {
    let mut reads = [[0.0; 5]; 2];
    let [ra, rb] = &mut reads;
    for ((i, ra), rb) in (1..).zip(ra).zip(rb) {
        let (x, c) = inner(a, b, f64::from(i) / 6.0);
        let [da, db] = pair.gap(x, c)?;
        (*ra, *rb) = (da, db);
        if !(da <= tol && db <= tol) && b.s - a.s > 1e-14 {
            return Ok((false, reads));
        }
    }
    Ok((true, reads))
}

/// Whether the span's five inner stations lie within `2 tol` of the line the sides cross in
/// ([`Pair::off`]). An end that is itself off it (a given point, kept as given) moves that
/// out by as much, since no shorter span mends it. Fitted sides that miss each other at a node
/// the trace runs over cross beside it in a line that turns off the branch, or turns back: a
/// span into or out of one is let off the way their recorded miss moves that line at each
/// station ([`Station::miss`]), which falls off with the distance from the node and is nothing
/// where they do cross (row PF6070).
fn on_crossing<const N: usize, P: Pair<N>>(
    pair: &P,
    a: &Station<N>,
    b: &Station<N>,
    tol: f64,
) -> Result<bool, P::Error> {
    if b.s - a.s <= 1e-14 {
        return Ok(true);
    }
    // perf: the sides' normals at both ends and at each inner station, which the pin's test
    // does not read
    let miss = a.miss.max(b.miss);
    let ends = [pair.off(a.x, a.p, miss)?, pair.off(b.x, b.p, miss)?];
    let most = 2.0 * tol + ends.into_iter().flatten().fold(0.0, f64::max);
    for i in 1..=5 {
        let (x, c) = inner(a, b, f64::from(i) / 6.0);
        if pair.off(x, c, miss)?.is_some_and(|off| off > most) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether a trace's far end is a node of the sides close ahead ([`Pair::node_ahead`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Ahead<const N: usize> {
    /// No: it is no node, further than the step, or its branch cannot be told.
    No,
    /// The station there, on the branch the trace is on.
    At(Station<N>),
    /// Its branch is not told from here, and may be from this much nearer.
    Nearer(f64),
}

/// One step's outcome: the point, whether its span holds, the span's distances and turn,
/// and whether the step was clipped at the far end.
type Tried<const N: usize> = Option<(Station<N>, bool, Reads, f64, bool)>;

/// Whether a step has landed on the trace's far end point.
enum Landing<const N: usize> {
    /// It stops short of it.
    Short,
    /// It has passed it: the end's station.
    On(Station<N>),
    /// It has passed it, and the span to it does not hold.
    Fails,
}

/// The trace from `from` (on both sides), headed along `along`, to its far end
/// ([`Pair::clip`]) as the pin's two-point intersection traces it (the module docs): steps
/// from `100 tol`, the last clipped to the far end, each point's parameter the previous one's
/// plus the chord to it, and a last span under a tenth of the one before merged into it where
/// the merged span holds. A far end point is not clipped to: each step whose span holds is
/// then asked whether it passed the point ([`Pair::lands`]), and ends on it if so, its span
/// asked only whether it keeps to the sides' crossing (the pin's `TraceCurve`, `surface_intersector/p4.rs`: `TestPoint` after
/// the step's span test, adds the snapped point as it is), unless the sides leave the end's
/// tangent open ([`Pair::arrive`]): that span is tested, and the step shortened as any other
/// where it does not hold.
///
/// Each step tried (a refined point and its span's samples) charges one unit of `budget`
/// and polls `stop`: up to 5000 points, each after up to about 70 shortenings.
///
/// # Errors
///
/// [`TraceError::Miss`] where no step holds, the trace runs past 5000 points or a distance of
/// one of its spans is not a number; the sides' failures, the budget's and the stop's.
pub fn trace<const N: usize, P: Pair<N>>(
    pair: &P,
    from: [f64; N],
    along: Vec3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace<N>, TraceError<P::Error>> {
    let start = pair
        .station(from, along)
        .map_err(TraceError::Pair)?
        .ok_or(TraceError::Miss)?;
    let mut pts = vec![start];
    // each span's distances from the sides, in the stations' order
    let mut reads: Vec<Reads> = Vec::new();
    let mut h = 100.0 * tol;
    // one step of length `h` from `prev`
    let step_of = |prev: &Station<N>, h: f64| -> Result<Tried<N>, P::Error> {
        let (h, next, clipped) = match pair.clip(prev, h)? {
            Some((h, x)) => (h, Some(x), true),
            None => (h, None, false),
        };
        if h.is_nan() || h <= 0.0 {
            return Ok(None);
        }
        let mut guess = prev.x;
        for (g, r) in guess.iter_mut().zip(prev.rate) {
            *g += r * h;
        }
        let next = if next.is_some() {
            next
        } else {
            let q = pair.point(guess)?.midpoint(prev.p + prev.t * h);
            pair.refine(guess, q, prev.t, tol)?
        };
        let Some(x) = next else {
            return Ok(None);
        };
        // the pin's step 7: beside a near-tangent crossing the point is moved to where the
        // sides are parallel, when there is such a point within the step. The sides' normals
        // give no direction there, so the trace goes on along the branch it came in on (row
        // PF6070); where they settle none, the point is not moved
        let node = if clipped {
            None
        } else {
            match pair.parallel(prev, x)? {
                Some(at) => pair.onward(prev, at)?,
                None => None,
            }
        };
        let n = if clipped {
            pair.arrive(prev, x)?.map(|(n, _)| n)
        } else if node.is_some() {
            node
        } else {
            pair.station(x, prev.t)?
        };
        let Some(mut n) = n else {
            return Ok(None);
        };
        n.s = prev.s + n.p.distance(prev.p);
        let (ok, read, turn) = span(pair, prev, &n, tol)?;
        Ok(Some((n, ok, read, turn, clipped)))
    };
    let attempt = |budget: &mut Budget,
                   prev: &Station<N>,
                   h: f64|
     -> Result<Tried<N>, TraceError<P::Error>> {
        stop.check().map_err(|_| TraceError::Stopped)?;
        budget.charge(1).map_err(TraceError::Exhausted)?;
        step_of(prev, h).map_err(TraceError::Pair)
    };
    // the step from `prev` to `next` landed on the far end point it passed. The pin adds the
    // snapped point as it is, and so is one whose tangent is the sides' own, where its span
    // keeps to their crossing; one whose tangent the sides leave open ends the trace only where
    // its span holds.
    let land = |prev: &Station<N>, next: &Station<N>| -> Result<Landing<N>, TraceError<P::Error>> {
        let Some(x) = pair.lands(prev, next).map_err(TraceError::Pair)? else {
            return Ok(Landing::Short);
        };
        let Some((mut at, own)) = pair.arrive(prev, x).map_err(TraceError::Pair)? else {
            return Ok(Landing::Short);
        };
        at.s = prev.s + at.p.distance(prev.p);
        let holds = if own {
            on_crossing(pair, prev, &at, tol)
        } else {
            span(pair, prev, &at, tol).map(|(ok, ..)| ok)
        };
        if !holds.map_err(TraceError::Pair)? {
            return Ok(Landing::Fails);
        }
        Ok(Landing::On(at))
    };
    let mut done = false;
    while !done {
        if pts.len() > MOST {
            return Err(TraceError::Miss);
        }
        let prev = *pts.last().ok_or(TraceError::Miss)?;
        // a far end that is a node is stepped onto from within a step of it, along the branch
        // the trace is on, where that span holds: fitted sides miss each other there by a
        // little, and their crossing turns off onto the other branch short of it (row PF6070)
        // Where the branch is not told from here, the step ends halfway to the node, and the
        // question is asked from there
        let mut decreased = false;
        match pair.node_ahead(&prev, h).map_err(TraceError::Pair)? {
            Ahead::No => {}
            Ahead::At(mut at) => {
                stop.check().map_err(|_| TraceError::Stopped)?;
                budget.charge(1).map_err(TraceError::Exhausted)?;
                at.s = prev.s + at.p.distance(prev.p);
                let (holds, read, _) = span(pair, &prev, &at, tol).map_err(TraceError::Pair)?;
                if holds {
                    reads.push(read);
                    pts.push(at);
                    break;
                }
            }
            Ahead::Nearer(half) => {
                h = h.min(half);
                decreased = true;
            }
        }
        let mut got = attempt(budget, &prev, h)?;
        while !matches!(got, Some((_, true, ..))) {
            h /= 1.5;
            if h < 1e-13 {
                return Err(TraceError::Miss);
            }
            decreased = true;
            got = attempt(budget, &prev, h)?;
        }
        let Some((mut next, _, mut read, turn, mut clipped)) = got else {
            return Err(TraceError::Miss);
        };
        // the pin's `TestPoint` on each step whose span holds: a step past the far end point
        // ends on it
        let mut landed = if clipped {
            Landing::Short
        } else {
            land(&prev, &next)?
        };
        if matches!(landed, Landing::Short)
            && !clipped
            && !decreased
            && largest(&read) < tol / 8.0
            && turn < TURN / 4.0
        {
            let mut last = next.s;
            let mut good = true;
            loop {
                h *= 1.5;
                match attempt(budget, &prev, h)? {
                    Some((n, true, d, _, c)) if n.s > last + 1e-13 => {
                        last = n.s;
                        (next, read, clipped) = (n, d, c);
                        if c {
                            break;
                        }
                        landed = land(&prev, &next)?;
                        match landed {
                            Landing::Short => {}
                            Landing::On(_) => break,
                            // the step before is the longest that holds
                            Landing::Fails => {
                                good = false;
                                break;
                            }
                        }
                    }
                    _ => {
                        good = false;
                        break;
                    }
                }
            }
            if !good {
                h /= 1.5;
                match attempt(budget, &prev, h)? {
                    Some((n, true, d, _, c)) => (next, read, clipped) = (n, d, c),
                    _ => return Err(TraceError::Miss),
                }
                landed = if clipped {
                    Landing::Short
                } else {
                    land(&prev, &next)?
                };
            }
        }
        if matches!(landed, Landing::Fails) {
            // a landed span that does not hold is a step that does not: a shorter one is
            // taken, and the end is landed on from nearer
            h /= 1.5;
            if h < 1e-13 {
                return Err(TraceError::Miss);
            }
            continue;
        }
        if let Landing::On(at) = landed {
            // the landed span is the trace's, not the longer one that passed the end
            let (_, own) = samples(pair, &prev, &at, f64::INFINITY).map_err(TraceError::Pair)?;
            (next, read, clipped) = (at, own, true);
        }
        reads.push(read);
        done = clipped;
        pts.push(next);
    }
    // a last span under a tenth of the one before merges into it where the merged span
    // holds (flush); its own distances then stand for the two it replaces
    if let [.., p0, p1, p2] = pts.as_slice() {
        let (d, df) = (p1.s - p0.s, p2.s - p1.s);
        if df / d < 0.1 {
            let (holds, read, _) = span(pair, p0, p2, tol).map_err(TraceError::Pair)?;
            if holds {
                pts.remove(pts.len() - 2);
                reads.truncate(reads.len().saturating_sub(2));
                reads.push(read);
            }
        }
    }
    let total = pts.last().ok_or(TraceError::Miss)?.s;
    if total.is_nan() || total <= 0.0 {
        return Err(TraceError::Miss);
    }
    let gap = recorded(&pts, &reads).ok_or(TraceError::Miss)?;
    Ok(Trace { stations: pts, gap })
}

/// A parameter line of one of two surfaces, where [`between`] ends its trace: the line
/// `axis` (0 for `u`, 1 for `v`) `= at` of surface `side` (0 for `a`, 1 for `b`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Row {
    /// The surface the line is on: 0 for `a`, 1 for `b`.
    pub side: usize,
    /// The parameter held: 0 for `u`, 1 for `v`.
    pub axis: usize,
    /// Its value.
    pub at: f64,
}

/// Where a trace of two surfaces ends ([`Surfaces`]).
#[derive(Debug, Clone, Copy)]
enum End {
    /// Where it reaches a parameter line ([`between`]), or lands on a known point of the
    /// curve on it, its parameters `x` on both surfaces and `p` the point there: the pin's
    /// tsect point where the line (a domain edge) meets the other surface, which its trace
    /// ends on by `TestPoint` as on a given end point.
    Row(Row, Option<([f64; 4], Point3)>),
    /// At a given point, its parameters `x` on both surfaces (its feet), `p` the point there
    /// ([`between_points`]); `tangent` where the caller's geometry makes the surfaces
    /// tangent there ([`Surfaces::node_end`]).
    Point {
        x: [f64; 4],
        p: Point3,
        tangent: bool,
    },
}

/// Two surfaces as a [`Pair`] of four parameters (`a`'s `u, v`, then `b`'s), each over its
/// extent (a point may lie past it by a millionth of its width, as the pin's
/// `check_in_domains` allows its domain's tolerance), the trace ending at `end`: where it
/// reaches a parameter line (the step that would pass it clipped to it, the point there
/// solved onto both surfaces on the line to `tol`), or on a given end point, taken as it is
/// given where a step that holds has passed it ([`Pair::lands`], [`on_span`]).
struct Surfaces<'a> {
    s: [&'a Surface; 2],
    d: [&'a Extent2d; 2],
    end: End,
    /// The trace's tolerance, which the point on the end line is solved to.
    tol: f64,
    /// Where the sides touch at the trace's end ([`Surfaces::ending`]): the sign of their
    /// normals' product there, which tells the way they run along each other from the way they
    /// fold back.
    touch: Option<f64>,
}

/// A side's point and first partials at `uv`.
fn partials(s: &Surface, uv: Point2) -> Option<(Point3, Vec3, Vec3)> {
    let j = s.jet::<1>(uv, [Approach::Above; 2]);
    let (p, su, sv) = (j.point().to_point(), j.get(1, 0)?, j.get(0, 1)?);
    (p.is_finite() && su.is_finite() && sv.is_finite()).then_some((p, su, sv))
}

/// The rates of a side's parameters along unit `t` (least squares on its partials).
fn rates(su: Vec3, sv: Vec3, t: Vec3) -> Option<[f64; 2]> {
    let (g11, g12, g22) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = g11 * g22 - g12 * g12;
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    let (r1, r2) = (su.dot(t), sv.dot(t));
    Some([(g22 * r1 - g12 * r2) / det, (g11 * r2 - g12 * r1) / det])
}

impl<'a> Surfaces<'a> {
    /// The pair whose trace ends at `end`, its touch there read: at a tangent node end, or
    /// at a known point on the end line where the sides meet nearly tangent (both rounds of a
    /// mitre touch the face that line lies on).
    fn ending(s: [&'a Surface; 2], d: [&'a Extent2d; 2], end: End, tol: f64) -> Self {
        let mut pair = Self {
            s,
            d,
            end,
            tol,
            touch: None,
        };
        let at = match pair.end {
            End::Point { x, .. } => pair.node_end(x).then_some(x),
            End::Row(_, known) => known
                .map(|(x, _)| x)
                .filter(|&x| pair.normals_angle(x) < NEAR_TANGENT),
        };
        pair.touch = at
            .and_then(|x| pair.normals(x))
            .map(|[na, nb]| na.dot(nb).signum());
        pair
    }

    /// The two sides' unit normals at `x`; `None` where one has none.
    fn normals(&self, x: [f64; 4]) -> Option<[Vec3; 2]> {
        let [a, b] = Self::uv(x);
        let (_, au, av) = partials(self.s[0], a)?;
        let (_, bu, bv) = partials(self.s[1], b)?;
        let (na, nb) = (au.cross(av).normalized()?, bu.cross(bv).normalized()?);
        Some([na.as_vec(), nb.as_vec()])
    }
}

impl Surfaces<'_> {
    /// The station at `x`, where the sides have the points and [`partials`] `j`, with the
    /// unit tangent `t`, its `s` left 0; `None` where a side has no normal.
    fn headed(x: [f64; 4], j: [(Point3, Vec3, Vec3); 2], t: Vec3) -> Option<Station<4>> {
        let [(pa, au, av), (pb, bu, bv)] = j;
        let (ra, rb) = (rates(au, av, t)?, rates(bu, bv, t)?);
        let p = pa.midpoint(pb);
        Some(Station {
            x,
            p,
            t,
            rate: [ra[0], ra[1], rb[0], rb[1]],
            s: 0.0,
            // far out `p` is rounded onto one of the two, and the other is the whole way off
            stands: [p.distance(pa), p.distance(pb)],
            miss: 0.0,
        })
    }

    /// The branch the span from `prev` comes in on at `x` (the sides' point there `p`), where the
    /// sides are parallel: the way it runs into the node, unit ([`branch_of`]). Not told where it
    /// turns more than the pin's span may off the last tangent.
    ///
    /// The trace's own directions are not asked: a branch that bends away and comes back may point
    /// along the other one at any station (row PF6070).
    fn branch_from(&self, prev: &Station<4>, x: [f64; 4], p: Point3) -> Told {
        // each surface from the piece the span comes in over
        let side = |k: usize| match (prev.x.get(k), x.get(k)) {
            (Some(from), Some(to)) if from < to => Approach::Below,
            _ => Approach::Above,
        };
        let sides = [[side(0), side(1)], [side(2), side(3)]];
        let Some(dirs) = node_branches(self.s, Self::uv(x), sides) else {
            return Told::Not;
        };
        let apart = |x: [f64; 4]| {
            let [a, b] = Self::uv(x);
            self.s[0].point(a).distance(self.s[1].point(b))
        };
        let miss = apart(x) + apart(prev.x);
        let told = branch_of(self.s, self.d, Self::uv(x), p, dirs, prev.p, miss, self.tol);
        let least = prev.t.length() * fmath::cos(PIN_SPAN_TURN);
        match told {
            Told::In(t) if t.dot(prev.t) < least => Told::Not,
            told => told,
        }
    }

    fn uv(x: [f64; 4]) -> [Point2; 2] {
        [Point2::new(x[0], x[1]), Point2::new(x[2], x[3])]
    }

    fn inside(&self, x: [f64; 4]) -> bool {
        Self::uv(x).into_iter().zip(self.d).all(|(uv, d)| {
            let (su, sv) = (1e-6 * d.x_length(), 1e-6 * d.y_length());
            uv.x >= d.x_min() - su
                && uv.x <= d.x_max() + su
                && uv.y >= d.y_min() - sv
                && uv.y <= d.y_max() + sv
        })
    }
}

impl Pair<4> for Surfaces<'_> {
    type Error = core::convert::Infallible;

    fn point(&self, x: [f64; 4]) -> Result<Point3, Self::Error> {
        let [a, b] = Self::uv(x);
        Ok(self.s[0].point(a).midpoint(self.s[1].point(b)))
    }

    fn station(&self, x: [f64; 4], along: Vec3) -> Result<Option<Station<4>>, Self::Error> {
        let [a, b] = Self::uv(x);
        let (Some(ja), Some(jb)) = (partials(self.s[0], a), partials(self.s[1], b)) else {
            return Ok(None);
        };
        let ((_, au, av), (_, bu, bv)) = (ja, jb);
        let t = au
            .cross(av)
            .cross(bu.cross(bv))
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec);
        let Some(t) = t else {
            return Ok(None);
        };
        let t = if t.dot(along) < 0.0 { t * -1.0 } else { t };
        Ok(Self::headed(x, [ja, jb], t))
    }

    /// At a tangent node end ([`Surfaces::node_end`]) the normals' line is their rounding, or
    /// their fits' angle, in any direction (row PF6450: up to 14 degrees off the rib on a cube
    /// and ball's nets). The pin makes the end a tangent point and takes its curve's direction
    /// from the two surfaces' shapes there (`compute_singularity_point`,
    /// `adv_surface_intersector.rs`): of the branches the relative second fundamental form gives
    /// ([`node_branches`]), the one the last station is shown to be on ([`Surfaces::branch_from`]),
    /// within the pin's span turn of the last tangent. Where none is shown, the last tangent moved into the
    /// first surface's tangent plane (as `general::sampled` ends a branch at a tangent node,
    /// row `PT13f`), the span then to be tested.
    fn arrive(
        &self,
        prev: &Station<4>,
        x: [f64; 4],
    ) -> Result<Option<(Station<4>, bool)>, Self::Error> {
        if !self.node_end(x) {
            return Ok(self.station(x, prev.t)?.map(|s| (s, true)));
        }
        let [a, b] = Self::uv(x);
        let (Some(ja), Some(jb)) = (partials(self.s[0], a), partials(self.s[1], b)) else {
            return Ok(None);
        };
        if let Told::In(t) = self.branch_from(prev, x, ja.0.midpoint(jb.0)) {
            return Ok(Self::headed(x, [ja, jb], t).map(|s| (s, true)));
        }
        let n = ja.1.cross(ja.2);
        let t = (prev.t - n * (prev.t.dot(n) / n.dot(n))).normalized();
        Ok(t.and_then(|t| Self::headed(x, [ja, jb], t.as_vec()))
            .map(|s| (s, false)))
    }

    fn refine(
        &self,
        guess: [f64; 4],
        q: Point3,
        t: Vec3,
        tol: f64,
    ) -> Result<Option<[f64; 4]>, Self::Error> {
        let mut x = guess;
        let mut best = None;
        for _ in 0..32 {
            if !self.inside(x) {
                return Ok(None);
            }
            let [a, b] = Self::uv(x);
            let (Some((pa, au, av)), Some((pb, bu, bv))) =
                (partials(self.s[0], a), partials(self.s[1], b))
            else {
                return Ok(None);
            };
            let f = pa - pb;
            best = least(
                best,
                f.x.abs() + f.y.abs() + f.z.abs() + (pa - q).dot(t).abs(),
                x,
            );
            let m = [
                [au.x, av.x, -bu.x, -bv.x, f.x],
                [au.y, av.y, -bu.y, -bv.y, f.y],
                [au.z, av.z, -bu.z, -bv.z, f.z],
                [t.dot(au), t.dot(av), 0.0, 0.0, (pa - q).dot(t)],
            ];
            let Some(d) = crate::general::solve4(m) else {
                return Ok(None);
            };
            for (xi, di) in x.iter_mut().zip(d) {
                *xi -= di;
            }
            let moved = (au * d[0] + av * d[1])
                .length()
                .max((bu * d[2] + bv * d[3]).length());
            if moved.is_nan() {
                return Ok(None);
            }
            if moved <= 1e-6 * tol {
                let [a, b] = Self::uv(x);
                let ok = self.inside(x) && self.s[0].point(a).distance(self.s[1].point(b)) <= tol;
                return Ok(ok.then_some(x));
            }
        }
        Ok(self.pin_accepts(best, tol))
    }

    fn gap(&self, x: [f64; 4], c: Point3) -> Result<[f64; 2], Self::Error> {
        let [a, b] = Self::uv(x);
        Ok([
            self.s[0].point(a).distance(c),
            self.s[1].point(b).distance(c),
        ])
    }

    /// Short of a touch the trace ends on, the sides run along each other: they part from it with
    /// the square of the distance, and how far `c` is from both over the sine of their angle is
    /// the distance to no line. The question is left out there, on the touch's side of a right
    /// angle between them; at the right angle it asks no more than the distances to the sides do.
    fn off(&self, x: [f64; 4], c: Point3, miss: f64) -> Result<Option<f64>, Self::Error> {
        let Some([na, nb]) = self.normals(x) else {
            return Ok(None);
        };
        let sin = na.cross(nb).length();
        if sin < EFF_ZERO_RAD || self.touch.is_some_and(|s| s * na.dot(nb) > 0.0) {
            return Ok(None);
        }
        // `c` stands `da` and `db` off the two tangent planes: its distance from their line
        let [a, b] = Self::uv(x);
        let (da, db) = (
            (c - self.s[0].point(a)).dot(na),
            (c - self.s[1].point(b)).dot(nb),
        );
        Ok(Some(((na * db - nb * da).length() - miss).max(0.0) / sin))
    }

    fn clip(&self, prev: &Station<4>, h: f64) -> Result<Option<(f64, [f64; 4])>, Self::Error> {
        let row = match self.end {
            End::Row(row, _) => row,
            // a far end point is not clipped to: a step that passes it lands on it
            End::Point { .. } => return Ok(None),
        };
        let k = 2 * row.side + row.axis;
        let (Some(&x), Some(&r)) = (prev.x.get(k), prev.rate.get(k)) else {
            return Ok(None);
        };
        let to = (row.at - x) / r;
        if !(to > 0.0 && to <= h) {
            return Ok(None);
        }
        let mut guess = prev.x;
        for (g, r) in guess.iter_mut().zip(prev.rate) {
            *g += r * to;
        }
        Ok(self.on_row(row, guess, self.tol).map(|x| (to, x)))
    }

    /// The pin's `TestPoint` against its end point (`test_point_with`,
    /// `surface_intersector/p3.rs`): the end lands where it lies on the span ([`on_span`]),
    /// the tolerance widened by the larger angle between the surfaces' normals at the span's
    /// ends; a first span's end within `tol` of its start is a seam, not passed.
    fn lands(&self, prev: &Station<4>, next: &Station<4>) -> Result<Option<[f64; 4]>, Self::Error> {
        let (End::Point { x, p, .. } | End::Row(_, Some((x, p)))) = self.end else {
            return Ok(None);
        };
        if prev.s <= 0.0 && prev.p.distance(p) < self.tol {
            return Ok(None);
        }
        let ang = self.normals_angle(prev.x).max(self.normals_angle(next.x));
        Ok(on_span(prev, next, x, p, self.tol, ang, !self.node_end(x)).then_some(x))
    }

    /// The pin's step 7 (`SurfaceIntersector::compute_point_values`,
    /// `intersect/surface_intersector/p2.rs`): at a point whose normals are within three
    /// degrees of parallel, the point where the surfaces are parallel
    /// (`surface_local_surface_solve_normalize`, [`normalize`]) in the boxes from the
    /// previous point's parameters to as far again beyond `x`'s, from their middles.
    fn parallel(&self, prev: &Station<4>, x: [f64; 4]) -> Result<Option<[f64; 4]>, Self::Error> {
        if self.normals_angle(x) >= NEAR_TANGENT {
            return Ok(None);
        }
        let (from, at) = (Self::uv(prev.x), Self::uv(x));
        let grown = |from: Point2, at: Point2, d: &Extent2d| {
            Extent2d::spanning(from, d.clamp_point(at + (at - from)))
        };
        let [Some(a), Some(b)] = [
            grown(from[0], at[0], self.d[0]),
            grown(from[1], at[1], self.d[1]),
        ] else {
            return Ok(None);
        };
        Ok(normalize(self.s, [a, b]))
    }

    fn node_ahead(&self, prev: &Station<4>, h: f64) -> Result<Ahead<4>, Self::Error> {
        let (End::Point { x, p, .. } | End::Row(_, Some((x, p)))) = self.end else {
            return Ok(Ahead::No);
        };
        // an end within `tol` of the start is a seam, as in [`Pair::lands`]
        let to = p - prev.p;
        let length = to.length();
        let near = length <= h && length >= self.tol && to.dot(prev.t) > 0.0;
        if !(near && self.node_end(x)) {
            return Ok(Ahead::No);
        }
        let [a, b] = Self::uv(x);
        let (Some(ja), Some(jb)) = (partials(self.s[0], a), partials(self.s[1], b)) else {
            return Ok(Ahead::No);
        };
        Ok(match self.branch_from(prev, x, ja.0.midpoint(jb.0)) {
            Told::In(t) => Self::headed(x, [ja, jb], t).map_or(Ahead::No, Ahead::At),
            Told::Nearer => Ahead::Nearer(0.5 * length),
            Told::Not => Ahead::No,
        })
    }

    /// At any node inside the trace as at its end ([`Pair::arrive`]): `n_A x n_B` there is
    /// rounding, and where fitted sides miss each other by a little the crossing itself bends
    /// away beside the node onto the other branch. The step over the node on the branch it came
    /// in on is held to `tol` by the span's samples, as any other, and to the sides' crossing but
    /// for their miss at the node.
    fn onward(&self, prev: &Station<4>, x: [f64; 4]) -> Result<Option<Station<4>>, Self::Error> {
        let [a, b] = Self::uv(x);
        let (Some(ja), Some(jb)) = (partials(self.s[0], a), partials(self.s[1], b)) else {
            return Ok(None);
        };
        let Told::In(t) = self.branch_from(prev, x, ja.0.midpoint(jb.0)) else {
            return Ok(None);
        };
        // the point kept, midway between the sides' but for its rounding, is within `tol` of
        // each, or no point of the curve (rows PF6070 and PF8787)
        let at = Self::headed(x, [ja, jb], t).filter(|at| at.stands.iter().all(|&d| d <= self.tol));
        Ok(at.map(|at| Station {
            miss: ja.0.distance(jb.0),
            ..at
        }))
    }
}

/// Normals within this of parallel make a crossing near tangent, where the pin seeks a
/// parallel point beside it (`compute_point_values` step 7: three degrees).
const NEAR_TANGENT: f64 = 3.0 * (core::f64::consts::PI / 180.0);

/// The pin's `Surface::local_surface_solve` with `SM_SO_NORMALIZE` (`SsNormalizeEnfo`,
/// `surface/surface/p4.rs`): the parameters in `boxes` where the gap between the two surface
/// points is perpendicular to both tangent planes, so the normals are parallel, by Newton's
/// method from the boxes' middles; the gap, where it is smaller than the equations' own bar
/// (`1000 EFF_ZERO (1 + max |p_A|)`, squared), is the gap with `p_A` moved one unit off its
/// surface. `None` where a step leaves the boxes (the pin's solve must end within them) or
/// it does not settle (`EFF_ZERO_SQRT`, the pin's solve tolerance) in 32 steps. The
/// Jacobian is the derivative of the four equations (the pin's has `S_Bv`'s unit dotted
/// with `S_Bv` where `S_Bu` belongs in its last row: docs/12 `pin-normalize-jacobian`).
fn normalize(s: [&Surface; 2], boxes: [Extent2d; 2]) -> Option<[f64; 4]> {
    let mid = boxes.map(|b| b.mid());
    let mut x = [mid[0].x, mid[0].y, mid[1].x, mid[1].y];
    for _ in 0..32 {
        let [a, b] = Surfaces::uv(x);
        let [ja, jb] = [
            s[0].jet::<2>(a, [Approach::Above; 2]),
            s[1].jet::<2>(b, [Approach::Above; 2]),
        ];
        let (pa, au, av) = (ja.point().to_point(), ja.get(1, 0)?, ja.get(0, 1)?);
        let (auu, auv, avv) = (ja.get(2, 0)?, ja.get(1, 1)?, ja.get(0, 2)?);
        let (pb, bu, bv) = (jb.point().to_point(), jb.get(1, 0)?, jb.get(0, 1)?);
        let (buu, buv, bvv) = (jb.get(2, 0)?, jb.get(1, 1)?, jb.get(0, 2)?);
        let mut gap = pb - pa;
        let bar = EFF_ZERO * 1000.0 * (1.0 + pa.x.abs().max(pa.y.abs()).max(pa.z.abs()));
        if gap.length_squared() < bar {
            let n = Vec3::from(au.cross(av).normalized()?);
            gap = if n.dot(gap) > 0.0 { gap + n } else { gap - n };
        }
        // a unit tangent and its derivatives along the two parameters
        let unit = |d: Vec3, du: Vec3, dv: Vec3| -> Option<(Vec3, Vec3, Vec3)> {
            let len = d.length();
            let t = Vec3::from(d.normalized()?);
            let of = |e: Vec3| (e - t * t.dot(e)) / len;
            Some((t, of(du), of(dv)))
        };
        let (tau, tau_u, tau_v) = unit(au, auu, auv)?;
        let (tav, tav_u, tav_v) = unit(av, auv, avv)?;
        let (tbu, tbu_u, tbu_v) = unit(bu, buu, buv)?;
        let (tbv, tbv_u, tbv_v) = unit(bv, buv, bvv)?;
        let f = [gap.dot(tau), gap.dot(tav), gap.dot(tbu), gap.dot(tbv)];
        let m = [
            [
                tau_u.dot(gap) - tau.dot(au),
                tau_v.dot(gap) - tau.dot(av),
                tau.dot(bu),
                tau.dot(bv),
                f[0],
            ],
            [
                tav_u.dot(gap) - tav.dot(au),
                tav_v.dot(gap) - tav.dot(av),
                tav.dot(bu),
                tav.dot(bv),
                f[1],
            ],
            [
                -tbu.dot(au),
                -tbu.dot(av),
                tbu_u.dot(gap) + tbu.dot(bu),
                tbu_v.dot(gap) + tbu.dot(bv),
                f[2],
            ],
            [
                -tbv.dot(au),
                -tbv.dot(av),
                tbv_u.dot(gap) + tbv.dot(bu),
                tbv_v.dot(gap) + tbv.dot(bv),
                f[3],
            ],
        ];
        if f.iter().all(|v| v.abs() <= EFF_ZERO_SQRT) {
            return Some(x);
        }
        let d = crate::general::solve4(m)?;
        for (xi, di) in x.iter_mut().zip(d) {
            *xi -= di;
        }
        let [a, b] = Surfaces::uv(x);
        if x.iter().any(|v| !v.is_finite())
            || !boxes[0].contains_point(a, 0.0)
            || !boxes[1].contains_point(b, 0.0)
        {
            return None;
        }
    }
    None
}

/// The cubic Hermite from `p0` (derivative `m0`) to `p1` (`m1`) over `[0, 1]`: its value and
/// first and second derivatives at `w`.
fn hermite_jet(p0: f64, m0: f64, p1: f64, m1: f64, w: f64) -> [f64; 3] {
    let [h0, h1, h2, h3] = hermite(w);
    let (w2, d) = (w * w, p1 - p0);
    let d1 =
        (6.0 * w2 - 6.0 * w) * -d + (3.0 * w2 - 4.0 * w + 1.0) * m0 + (3.0 * w2 - 2.0 * w) * m1;
    let d2 = (12.0 * w - 6.0) * -d + (6.0 * w - 4.0) * m0 + (6.0 * w - 2.0) * m1;
    [h0 * p0 + h1 * m0 + h2 * p1 + h3 * m1, d1, d2]
}

/// The range of the cubic Hermite from `p0` (derivative `m0`) to `p1` (`m1`) over `[0, 1]`:
/// its ends and its turning points inside.
fn hermite_range(p0: f64, m0: f64, p1: f64, m1: f64) -> [f64; 2] {
    // the derivative a w^2 + b w + c
    let d = p1 - p0;
    let (a, b, c) = (
        -6.0 * d + 3.0 * m0 + 3.0 * m1,
        6.0 * d - 4.0 * m0 - 2.0 * m1,
        m0,
    );
    let mut r = [p0.min(p1), p0.max(p1)];
    let mut take = |w: f64| {
        if w > 0.0 && w < 1.0 {
            let [v, ..] = hermite_jet(p0, m0, p1, m1, w);
            r = [r[0].min(v), r[1].max(v)];
        }
    };
    if a == 0.0 {
        if b != 0.0 {
            take(-c / b);
        }
    } else {
        let disc = b * b - 4.0 * a * c;
        if disc >= 0.0 {
            let q = disc.sqrt();
            take((-b + q) / (2.0 * a));
            take((-b - q) / (2.0 * a));
        }
    }
    r
}

/// Whether the point `p` (parameters `x` on both surfaces) lies on the traced span from
/// `prev` to `next`, as the pin's `is_point_on_tsect_curve` (`surface_intersector/p1.rs`)
/// reads it: the tolerance `tol` widened over `ang` to `tol / max(tan(ang / 2), 1e-3)` where
/// the angle is not zero; the point within `2 tol` and a quarter of the span's length (its
/// largest coordinate step) of the span's 3D Hermite's box, its parameters on each surface
/// inside the span's parameter Hermite's box grown by its own size each way (at least a
/// hundredth of its diagonal); and its foot on the 3D Hermite (Newton's method from the
/// middle, as the pin's point solve) within the tolerance, or inside the span (past its ends
/// by more than the rounding `EFF_ZERO`) within half its length. The pin's within-tolerance
/// arm also asks the point's own direction to oppose the span's; the point given here is the
/// trace's end, whose direction the pin takes from the surfaces' normals as they are oriented
/// (`ComputePointValues` with no previous point), which scx's surfaces need not share, so
/// that check is not read. Without `params` the parameter boxes are not read: at a tangent
/// node end ([`Surfaces::node_end`]) the surfaces' rounding splits the node into branches
/// that pass it a little apart, so its parameters are those of no traced branch, and the
/// end lands by the 3D tests alone (an scx rule beside the pin's, which ends its trace on the
/// node by its step 7 and tangent point: PF5402).
fn on_span(
    prev: &Station<4>,
    next: &Station<4>,
    x: [f64; 4],
    p: Point3,
    tol: f64,
    ang: f64,
    params: bool,
) -> bool {
    let tol = if ang > 0.0 {
        // the pin's floor on the half angle's tangent
        tol / fmath::tan(ang / 2.0).max(1e-3)
    } else {
        tol
    };
    let dt = next.s - prev.s;
    let xyz = |v: Point3| [v.x, v.y, v.z];
    let (p0, p1, q) = (xyz(prev.p), xyz(next.p), xyz(p));
    let (m0, m1) = (prev.t * dt, next.t * dt);
    let (m0, m1) = ([m0.x, m0.y, m0.z], [m1.x, m1.y, m1.z]);
    let d = next.p - prev.p;
    let length = d.x.abs().max(d.y.abs()).max(d.z.abs());
    let grow = 2.0 * tol + length / 4.0;
    for k in 0..3 {
        let (Some(&a), Some(&ma), Some(&b), Some(&mb), Some(&qk)) =
            (p0.get(k), m0.get(k), p1.get(k), m1.get(k), q.get(k))
        else {
            return false;
        };
        let [lo, hi] = hermite_range(a, ma, b, mb);
        if !(qk >= lo - grow && qk <= hi + grow) {
            return false;
        }
    }
    for side in (0..2).filter(|_| params) {
        let at = |s: &Station<4>, i: usize| -> Option<(f64, f64)> {
            let k = 2 * side + i;
            Some((*s.x.get(k)?, *s.rate.get(k)? * dt))
        };
        let mut boxes = [[0.0; 2]; 2];
        for (i, slot) in boxes.iter_mut().enumerate() {
            let (Some((a, ma)), Some((b, mb))) = (at(prev, i), at(next, i)) else {
                return false;
            };
            *slot = hermite_range(a, ma, b, mb);
        }
        let [[u0, u1], [v0, v1]] = boxes;
        let diag = fmath::hypot(u1 - u0, v1 - v0);
        for (i, [lo, hi]) in boxes.into_iter().enumerate() {
            let len = (hi - lo).max(diag / 100.0);
            let Some(&xi) = x.get(2 * side + i) else {
                return false;
            };
            if !(xi >= lo - len && xi <= hi + len) {
                return false;
            }
        }
    }
    // the foot on the 3D Hermite, from its middle (Newton's method on the distance's
    // derivative, kept on the span)
    let jet = |w: f64| -> [Vec3; 3] {
        let mut j = [[0.0; 3]; 3];
        for (k, (((&a, &ma), &b), &mb)) in p0.iter().zip(&m0).zip(&p1).zip(&m1).enumerate() {
            let [v, d1, d2] = hermite_jet(a, ma, b, mb, w);
            for (row, val) in j.iter_mut().zip([v, d1, d2]) {
                if let Some(slot) = row.get_mut(k) {
                    *slot = val;
                }
            }
        }
        j.map(|[x, y, z]| Vec3::new(x, y, z))
    };
    let q = Vec3::new(p.x, p.y, p.z);
    let mut w = 0.5;
    for _ in 0..64 {
        let [v, d1, d2] = jet(w);
        let off = v - q;
        let (g, dg) = (off.dot(d1), d1.dot(d1) + off.dot(d2));
        if dg.is_nan() || dg <= 0.0 {
            break;
        }
        let to = (w - g / dg).clamp(0.0, 1.0);
        let moved = (to - w).abs();
        w = to;
        if moved.is_nan() || moved <= EFF_ZERO {
            break;
        }
    }
    let [v, ..] = jet(w);
    let dist = (v - q).length();
    if dist <= tol {
        return true;
    }
    // inside the span (the pin's negative tolerance leaves its ends out)
    (EFF_ZERO..=1.0 - EFF_ZERO).contains(&w) && dist <= length / 2.0
}

impl Surfaces<'_> {
    /// Whether `x` is the trace's far end point and a tangent node there: the surfaces'
    /// normals within the pin's `start_parallel_tol_radians` (`EFF_ZERO_RAD`) of parallel,
    /// which the pin makes a tangent point (`compute_point_values`), or an end the caller's
    /// geometry makes tangent ([`between_points`]'s `tangent`: the pin's X of a mitre, on both
    /// rounds' rails, where both are tangent to the shared face). There `n_A x n_B` has no
    /// direction, and where the two surfaces miss each other by their rounding the node
    /// splits into branches whose parameters there are those of neither ([`Pair::lands`]).
    /// Fitted surfaces' normals stand off by their fit's angle at such a node (`4.6e-6` rad
    /// on the flat nut groove's nets at r 3.5, row PF5456), so the measured angle alone does
    /// not find a node the geometry makes.
    fn node_end(&self, x: [f64; 4]) -> bool {
        match self.end {
            End::Point {
                x: end, tangent, ..
            } => end == x && (tangent || self.normals_angle(x) < EFF_ZERO_RAD),
            End::Row(_, Some((end, _))) => end == x && self.normals_angle(x) < EFF_ZERO_RAD,
            End::Row(_, None) => false,
        }
    }

    /// The angle between the two surfaces' normals at `x` (the pin's tsect point's
    /// `tangent_plane_angle_rad`, in `[0, pi/2]`: either orientation); `0` where a normal is
    /// missing.
    fn normals_angle(&self, x: [f64; 4]) -> f64 {
        let [a, b] = Self::uv(x);
        let (Some((_, au, av)), Some((_, bu, bv))) =
            (partials(self.s[0], a), partials(self.s[1], b))
        else {
            return 0.0;
        };
        let (Some(na), Some(nb)) = (au.cross(av).normalized(), bu.cross(bv).normalized()) else {
            return 0.0;
        };
        let (na, nb) = (na.as_vec(), nb.as_vec());
        fmath::atan2(na.cross(nb).length(), na.dot(nb).abs())
    }

    /// The point on both surfaces on the end line nearest `guess` (Newton's method on the
    /// three free parameters, to the rounding of `tol`, as [`Pair::refine`] solves), where it
    /// converges inside the extents with the surfaces within `tol` there.
    fn on_row(&self, row: Row, guess: [f64; 4], tol: f64) -> Option<[f64; 4]> {
        let k = 2 * row.side + row.axis;
        let mut x = guess;
        *x.get_mut(k)? = row.at;
        let free: Vec<usize> = (0..4).filter(|&i| i != k).collect();
        let mut best = None;
        for _ in 0..32 {
            if !self.inside(x) {
                return None;
            }
            let [a, b] = Self::uv(x);
            let (pa, au, av) = partials(self.s[0], a)?;
            let (pb, bu, bv) = partials(self.s[1], b)?;
            let f = pa - pb;
            best = least(best, f.x.abs() + f.y.abs() + f.z.abs(), x);
            let cols = [au, av, bu * -1.0, bv * -1.0];
            let col = |j: usize| free.get(j).and_then(|&i| cols.get(i)).copied();
            let (c0, c1, c2) = (col(0)?, col(1)?, col(2)?);
            // Cramer's rule on [c0 c1 c2] d = f
            let det = c0.dot(c1.cross(c2));
            if !(det.abs() > 0.0 && det.is_finite()) {
                return None;
            }
            let d = [
                f.dot(c1.cross(c2)) / det,
                c0.dot(f.cross(c2)) / det,
                c0.dot(c1.cross(f)) / det,
            ];
            let mut moved: f64 = 0.0;
            for (&i, di) in free.iter().zip(d) {
                *x.get_mut(i)? -= di;
                moved = moved.max((*cols.get(i)? * di).length());
            }
            if moved.is_nan() {
                return None;
            }
            if moved <= 1e-6 * tol {
                let [a, b] = Self::uv(x);
                let ok = self.inside(x) && self.s[0].point(a).distance(self.s[1].point(b)) <= tol;
                return ok.then_some(x);
            }
        }
        self.pin_accepts(best, tol)
    }

    /// The pin's acceptance of a local intersection whose iterations ran out (row PF4724):
    /// its `LocalSolveNd::solve_it` (`geom/local_solve_nd.rs`) takes the best point it read
    /// where the sum of the equations' `|F|` is under the acceptable accuracy, which
    /// `local_surface_intersect` (`surface/surface/p11.rs`) sets at `4 tol`, then keeps it
    /// where the surfaces' points lie within `tol`. On a near tangent crossing (the shallow
    /// creases of a ruled loft's round nets, pt-c74a6bf1) Newton's step only halves along the
    /// nearly shared direction while the points already coincide, so its own stop (a step
    /// under a millionth of `tol`) is not reached in the iterations. `best` is the least sum
    /// read and its parameters, each read inside the domain.
    fn pin_accepts(&self, best: Option<(f64, [f64; 4])>, tol: f64) -> Option<[f64; 4]> {
        let (_, x) = best.filter(|&(sum, _)| sum < 4.0 * tol)?;
        let [a, b] = Self::uv(x);
        (self.s[0].point(a).distance(self.s[1].point(b)) <= tol).then_some(x)
    }
}

/// `best` or `(sum, x)`, whichever has the lesser sum of the equations' `|F|`: the pin's
/// best point read (`LocalSolveNd::solve_it`).
fn least(best: Option<(f64, [f64; 4])>, sum: f64, x: [f64; 4]) -> Option<(f64, [f64; 4])> {
    match best {
        Some((b, _)) if sum.is_nan() || sum >= b => best,
        _ => Some((sum, x)),
    }
}

/// A traced curve between two surfaces ([`between`]): the curve, its pcurves on the two on
/// the same parameter (chord length from the start), and how far it stands off the two.
#[derive(Debug, Clone)]
pub struct Between {
    /// The curve, piecewise cubic, from the start to the end.
    pub curve: Arc<NurbsCurve<3>>,
    /// Its pcurves on `a` and on `b`, on its parameter.
    pub pcurves: [Arc<NurbsCurve<2>>; 2],
    /// What the curve is recorded within of either pcurve's points on its surface
    /// ([`Trace::gap`]): a reading, not a bound.
    pub gap: f64,
}

/// Why [`between`] gave no curve.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BetweenMiss {
    /// No step holds, or a curve could not be written: the trace does not reach the end.
    Miss,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was set.
    Stopped,
}

/// The piecewise cubic Bezier through the stations' values `v` (the Hermite with derivative
/// `d` per unit of the chord parameter), on that parameter.
fn hermite_curve<const D: usize>(
    s: &[f64],
    v: &[[f64; D]],
    d: &[[f64; D]],
) -> Option<NurbsCurve<D>> {
    let n = s.len();
    if n < 2 || v.len() != n || d.len() != n {
        return None;
    }
    let mut knots = vec![*s.first()?; 4];
    let mut points = vec![*v.first()?];
    for i in 1..n {
        let (s0, s1) = (*s.get(i - 1)?, *s.get(i)?);
        let h = s1 - s0;
        let (v0, v1, d0, d1) = (v.get(i - 1)?, v.get(i)?, d.get(i - 1)?, d.get(i)?);
        let mut b1 = [0.0; D];
        let mut b2 = [0.0; D];
        for ((((b1, b2), v0), v1), (d0, d1)) in b1
            .iter_mut()
            .zip(&mut b2)
            .zip(v0)
            .zip(v1)
            .zip(d0.iter().zip(d1))
        {
            *b1 = v0 + d0 * h / 3.0;
            *b2 = v1 - d1 * h / 3.0;
        }
        points.extend([b1, b2, *v1]);
        knots.extend(core::iter::repeat_n(s1, if i + 1 == n { 4 } else { 3 }));
    }
    let kv = KnotVector::new(3, knots).ok()?;
    NurbsCurve::new(kv, points, None).ok()
}

/// The curve where `a` over `ae` meets `b` over `be` from the point at `from` (its parameters
/// on `a` and on `b`, a point on both) toward `toward` to where it reaches the parameter line
/// `end`, traced as the pin's two-point intersection traces it ([`trace`], the module docs) to
/// `tol`, in the sampled arm of the decision site whose licence `lic` is. Where `known` gives
/// the feet of a point on both surfaces on that line (the pin's tsect point where a domain
/// edge meets the other surface), a step that holds and passes it lands on it ([`Pair::lands`],
/// [`on_span`]), as the pin's trace ends on its table's points by `TestPoint`: where the
/// surfaces meet nearly tangent there, the curve may come within the widened tolerance of the
/// point and turn back without reaching the line. Nothing is proved: the spans are taken by
/// their samples, and the gap is what is read of them.
///
/// # Errors
///
/// [`BetweenMiss::Miss`] where the trace neither reaches the line nor lands on `known`; the
/// budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub fn between(
    lic: &Licence<'_>,
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    from: [Point2; 2],
    toward: Point3,
    end: Row,
    known: Option<[Point2; 2]>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Between>, BetweenMiss> {
    let known = known.map(|k| {
        (
            [k[0].x, k[0].y, k[1].x, k[1].y],
            a.point(k[0]).midpoint(b.point(k[1])),
        )
    });
    let pair = Surfaces::ending([a, b], [ae, be], End::Row(end, known), tol);
    let along = toward - a.point(from[0]).midpoint(b.point(from[1]));
    trace_between(lic, &pair, from, along, budget, stop)
}

/// The curve where `a` over `ae` meets `b` over `be` from the point at `from` to the point at
/// `to` (each given by its parameters on `a` and on `b`, its feet: a point the caller holds
/// on both to its own accuracy), traced as the pin's two-point intersection traces it with an
/// end point (`sm_TwoPntsIntersection` given `pEndV`, `fillet_geom/p1.rs`): the trace starts at
/// the start's feet as they are, not solved onto the curve, and ends on the end's feet where a
/// step that holds passes it ([`Pair::lands`], [`on_span`]), so the curve runs from given point to given point
/// (each the middle of its feet), its spans between on both surfaces to `tol`. `tangent`
/// where the caller's geometry makes the surfaces tangent at `to` (a tangent node, landed on
/// by the 3D tests alone: [`Surfaces::node_end`]). `heading` is the way the curve leaves the
/// start, where the caller has it (the pin's `direction`, whose sign alone is read, so any
/// length does); one that takes neither side of the curve's tangent there is a miss. `None`
/// takes the chord to the end, which points the other way along a curve that has turned more
/// than a right angle off it at the start. In the sampled arm of the decision site whose
/// licence `lic` is; nothing is proved.
///
/// # Errors
///
/// [`BetweenMiss::Miss`] where `heading` is square to the curve at the start, zero or not a number,
/// or the trace does not land on the end; the budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub fn between_points(
    lic: &Licence<'_>,
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    from: [Point2; 2],
    to: [Point2; 2],
    tangent: bool,
    heading: Option<Vec3>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Between>, BetweenMiss> {
    let x = [to[0].x, to[0].y, to[1].x, to[1].y];
    let p = a.point(to[0]).midpoint(b.point(to[1]));
    let pair = Surfaces::ending([a, b], [ae, be], End::Point { x, p, tangent }, tol);
    let along = match heading {
        None => p - a.point(from[0]).midpoint(b.point(from[1])),
        Some(t) => {
            let x = [from[0].x, from[0].y, from[1].x, from[1].y];
            let Ok(start) = pair.station(x, t);
            // the tangent is turned along `t`, so only a product that is zero or not a number
            // leaves its sign open
            if !start.is_some_and(|s| s.t.dot(t) > 0.0) {
                return Err(BetweenMiss::Miss);
            }
            t
        }
    };
    trace_between(lic, &pair, from, along, budget, stop)
}

/// [`trace`] of `pair` from `from` along `along`, written as a [`Between`].
fn trace_between(
    lic: &Licence<'_>,
    pair: &Surfaces<'_>,
    from: [Point2; 2],
    along: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Between>, BetweenMiss> {
    let from = [from[0].x, from[0].y, from[1].x, from[1].y];
    let tol = pair.tol;
    let traced = trace(pair, from, along, tol, budget, stop).map_err(|e| match e {
        TraceError::Exhausted(x) => BetweenMiss::Exhausted(x),
        TraceError::Stopped => BetweenMiss::Stopped,
        TraceError::Pair(never) => match never {},
        TraceError::Miss => BetweenMiss::Miss,
    })?;
    let st = &traced.stations;
    let s: Vec<f64> = st.iter().map(|p| p.s).collect();
    let p3: Vec<[f64; 3]> = st.iter().map(|p| [p.p.x, p.p.y, p.p.z]).collect();
    let t3: Vec<[f64; 3]> = st.iter().map(|p| [p.t.x, p.t.y, p.t.z]).collect();
    let on = |k: usize| -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
        st.iter()
            .map(|p| {
                let [a, b, c, d] = p.x;
                let [ra, rb, rc, rd] = p.rate;
                if k == 0 {
                    ([a, b], [ra, rb])
                } else {
                    ([c, d], [rc, rd])
                }
            })
            .unzip()
    };
    let (va, da) = on(0);
    let (vb, db) = on(1);
    let curve = hermite_curve(&s, &p3, &t3).ok_or(BetweenMiss::Miss)?;
    let pa = hermite_curve(&s, &va, &da).ok_or(BetweenMiss::Miss)?;
    let pb = hermite_curve(&s, &vb, &db).ok_or(BetweenMiss::Miss)?;
    Ok(lic.unproved(Between {
        curve: Arc::new(curve),
        pcurves: [Arc::new(pa), Arc::new(pb)],
        gap: traced.gap,
    }))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]
    use super::*;
    use scx_num::cert::{DecisionSite, Proofs};
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// The flat bilinear patch over `[0, 10] x [-5, 5]` with corner `at(u, v)`.
    fn quad(at: impl Fn(f64, f64) -> [f64; 3]) -> (Surface, Extent2d) {
        let kv = |a: f64, b: f64| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let points = vec![at(0.0, -5.0), at(0.0, 5.0), at(10.0, -5.0), at(10.0, 5.0)];
        let n = NurbsSurface::new(
            kv(0.0, 10.0),
            kv(-5.0, 5.0),
            Net::new(2, 2, points).unwrap(),
            None,
        )
        .unwrap();
        (
            Surface::Nurbs(Arc::new(n)),
            Extent2d::from_bounds(0.0, -5.0, 10.0, 5.0).unwrap(),
        )
    }

    /// A floor and a wall leaning `ang` off it, meeting along the x axis: the trace from
    /// `(1, 0, 0)` to `(9, 0, 0)` is the axis, its pcurves on it, under Sample.
    fn traced(ang: f64) -> Result<Between, BetweenMiss> {
        let (s, c) = fmath::sin_cos(ang);
        let (floor, fe) = quad(|u, v| [u, v, 0.0]);
        let (wall, we) = quad(|u, v| [u, v * c, v * s]);
        let from = [Point2::new(1.0, 0.0); 2];
        let end = Row {
            side: 0,
            axis: 0,
            at: 9.0,
        };
        Proofs::Sample
            .fork_decision(
                DecisionSite::MitreTwoPointTrace,
                &mut (),
                (),
                |(), ()| Ok(Err(BetweenMiss::Miss)),
                |(), lic, ()| {
                    Ok::<_, core::convert::Infallible>(
                        match between(
                            lic,
                            &floor,
                            &fe,
                            &wall,
                            &we,
                            from,
                            Point3::new(9.0, 0.0, 0.0),
                            end,
                            None,
                            1e-6,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        ) {
                            Ok(u) => u.map(Ok),
                            Err(e) => lic.unproved(Err(e)),
                        },
                    )
                },
            )
            .unwrap_or_else(|never| match never {})
            .settle_with(|_| ())
    }

    /// The pin's trace steps through surfaces meeting as nearly tangent as a crease's
    /// chamfers (`6e-5` rad), where a march that takes a thousandth of a radian as touching
    /// declines: the curve and its pcurves lie on the axis from end to end.
    #[test]
    fn two_planes_meeting_nearly_tangent_are_traced_between_two_points() {
        for ang in [0.5, 1e-3, 6e-5] {
            let got = traced(ang).unwrap();
            let dom = got.curve.domain();
            for i in 0..=20 {
                let t = dom.min() + dom.length() * f64::from(i) / 20.0;
                let p = got.curve.point(t, Approach::Above).unwrap();
                assert!(p[1].abs() <= 1e-6 && p[2].abs() <= 1e-6, "{ang}: {p:?}");
                for pc in &got.pcurves {
                    let q = pc.point(t, Approach::Above).unwrap();
                    assert!(
                        (q[0] - p[0]).abs() <= 1e-6 && q[1].abs() <= 1e-6,
                        "{ang}: {q:?}"
                    );
                }
            }
            let a = got.curve.point(dom.min(), Approach::Above).unwrap();
            let b = got.curve.point(dom.max(), Approach::Below).unwrap();
            assert!(
                (a[0] - 1.0).abs() <= 1e-9 && (b[0] - 9.0).abs() <= 1e-9,
                "{a:?} {b:?}"
            );
            assert!(got.gap <= 1e-6, "{}", got.gap);
        }
    }

    /// The pin's acceptance of a local intersection point (row PF4724): a floor and the
    /// trough `z = v^2` touching it along the x axis, where Newton only halves its distance
    /// to the touch at each step, so its steps do not shrink below a millionth of the
    /// tolerance within its iterations. The pin takes the best point read whose equations'
    /// sum is within 4 tolerances and whose gap is within the tolerance, as here: near the
    /// axis, on the plane across the trace, and on a row the step is clipped to.
    #[test]
    fn a_touching_pair_is_refined_to_the_pins_acceptance() {
        let kv = |p: usize, a: f64, b: f64| {
            KnotVector::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
        };
        let trough = NurbsSurface::new(
            kv(1, 0.0, 10.0),
            kv(2, -5.0, 5.0),
            Net::new(
                2,
                3,
                vec![
                    [0.0, -5.0, 25.0],
                    [0.0, 0.0, -25.0],
                    [0.0, 5.0, 25.0],
                    [10.0, -5.0, 25.0],
                    [10.0, 0.0, -25.0],
                    [10.0, 5.0, 25.0],
                ],
            )
            .unwrap(),
            None,
        )
        .unwrap();
        let trough = Surface::Nurbs(Arc::new(trough));
        let (floor, fe) = quad(|u, v| [u, v, 0.0]);
        let te = Extent2d::from_bounds(0.0, -5.0, 10.0, 5.0).unwrap();
        let tol = 1e-6;
        let pair = Surfaces::ending(
            [&floor, &trough],
            [&fe, &te],
            End::Row(
                Row {
                    side: 0,
                    axis: 0,
                    at: 9.0,
                },
                None,
            ),
            tol,
        );
        let q = Point3::new(4.0, 0.0, 0.0);
        let t = Vec3::new(1.0, 0.0, 0.0);
        let got = pair
            .refine([4.0, 1e-2, 4.0, 1e-2], q, t, tol)
            .unwrap()
            .unwrap();
        assert!(
            (got[0] - 4.0).abs() <= tol && (got[2] - 4.0).abs() <= tol,
            "{got:?}"
        );
        assert!(got[3].abs() <= 1e-3, "{got:?}");
        assert!(
            pair.gap(got, pair.point(got).unwrap())
                .unwrap()
                .iter()
                .all(|&d| d <= tol),
            "{got:?}"
        );
        // the step clipped to a parameter row is solved onto it by the same acceptance
        // (creased_island's chamfer mitre ends on A's shared row so)
        let row = Row {
            side: 0,
            axis: 0,
            at: 4.0,
        };
        let on = pair.on_row(row, [4.5, 1e-2, 4.5, 1e-2], tol).unwrap();
        assert!(on[0] == 4.0 && (on[2] - 4.0).abs() <= tol, "{on:?}");
        assert!(on[3].abs() <= 1e-3, "{on:?}");
        assert!(
            pair.gap(on, pair.point(on).unwrap())
                .unwrap()
                .iter()
                .all(|&d| d <= tol),
            "{on:?}"
        );
    }

    /// The pin's two-point trace with an end point (row PF4526): a floor and a wall leaning
    /// `0.02` rad off it, the given ends each a point `w` off the axis across it, on the
    /// floor and a little off the wall (`w sin 0.02`, what a sampled rail stands off a wall
    /// it meets at a grazing angle). Solved onto both surfaces such an end moves `w` across
    /// the axis, more than it stands off either; the trace keeps each end as given (its
    /// feet's middle) and runs on the axis between, within the tolerance of both surfaces.
    #[test]
    fn a_trace_between_two_given_points_keeps_both_ends_as_given() {
        let ang: f64 = 0.02;
        let (s, c) = fmath::sin_cos(ang);
        let (floor, fe) = quad(|u, v| [u, v, 0.0]);
        let (wall, we) = quad(|u, v| [u, v * c, v * s]);
        let w = 5e-5;
        let from = [Point2::new(1.0, w), Point2::new(1.0, w)];
        let to = [Point2::new(9.0, -w), Point2::new(9.0, -w)];
        let got = Proofs::Sample
            .fork_decision(
                DecisionSite::SideCutTwoPoint,
                &mut (),
                (),
                |(), ()| Ok(Err(BetweenMiss::Miss)),
                |(), lic, ()| {
                    Ok::<_, core::convert::Infallible>(
                        match between_points(
                            lic,
                            &floor,
                            &fe,
                            &wall,
                            &we,
                            from,
                            to,
                            false,
                            None,
                            1e-5,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        ) {
                            Ok(u) => u.map(Ok),
                            Err(e) => lic.unproved(Err(e)),
                        },
                    )
                },
            )
            .unwrap_or_else(|never| match never {})
            .settle_with(|_| ())
            .unwrap();
        let dom = got.curve.domain();
        let a = got.curve.point(dom.min(), Approach::Above).unwrap();
        let b = got.curve.point(dom.max(), Approach::Below).unwrap();
        let given = |uv: Point2| floor.point(uv).midpoint(wall.point(uv));
        for (end, g) in [(a, given(from[0])), (b, given(to[0]))] {
            let d = Point3::new(end[0], end[1], end[2]).distance(g);
            assert!(d <= 1e-12, "{end:?} {g:?}");
        }
        for i in 0..=20 {
            let t = dom.min() + dom.length() * f64::from(i) / 20.0;
            let p = got.curve.point(t, Approach::Above).unwrap();
            let p = Point3::new(p[0], p[1], p[2]);
            assert!(p.z.abs() <= 1e-5, "{p:?}");
            assert!((p.y * s - p.z * c).abs() <= 1e-5, "{p:?}");
        }
        assert!(got.gap <= 1e-5, "{}", got.gap);
    }

    /// The pin's `is_point_on_tsect_curve` as [`on_span`] ports it, on the straight span from
    /// the origin to `(1, 0, 0)`: a point beside the span's inside lands within half its
    /// length; one past its end only within the tolerance, which the angle between the
    /// surfaces' normals widens (to `tol / 1e-3` at most); one outside the span's box never.
    #[test]
    fn an_end_point_lands_on_a_span_by_the_pins_test() {
        let station = |x: f64, s: f64| Station {
            x: [x, 0.0, x, 0.0],
            p: Point3::new(x, 0.0, 0.0),
            t: Vec3::new(1.0, 0.0, 0.0),
            rate: [1.0, 0.0, 1.0, 0.0],
            s,
            stands: [0.0; 2],
            miss: 0.0,
        };
        let (a, b) = (station(0.0, 0.0), station(1.0, 1.0));
        let on = |p: Point3, ang: f64| on_span(&a, &b, [p.x, 0.0, p.x, 0.0], p, 1e-6, ang, true);
        // inside: within half the span's length
        assert!(on(Point3::new(0.5, 0.2, 0.0), 0.0));
        // outside the span's box grown by a quarter of its length
        assert!(!on(Point3::new(0.5, 0.6, 0.0), 0.0));
        // past the end: only within the tolerance, widened over the normals' angle
        let past = Point3::new(1.0005, 0.0, 0.0);
        assert!(!on(past, 0.0));
        assert!(on(past, 1e-6));
        assert!(!on(Point3::new(1.002, 0.0, 0.0), 1e-6));
    }

    /// The sheets `y = k (z - x^2 / 2)` and `y = -k (z - x^2 / 2)`, `k = 0.03`: they meet at a
    /// knife edge of 3.4 degrees or less all along the parabola `z = x^2 / 2` in the plane `y = 0`.
    /// The trace stays within coincidence (`2 tol`) of it. A curve in that plane is only `k` times
    /// as far from either sheet as it is from the parabola in height, so held to `tol` of each
    /// sheet alone it may run off by many times that, one sheet through the other between
    /// the two (row PF8590: a base round's mitres at a narrow corner).
    #[test]
    fn a_trace_along_a_thin_edge_stays_on_the_line_the_sides_cross_in() {
        const TOL: f64 = 5e-6;
        let sides = [0.03, -0.03].map(|k| {
            // `x` in `[0, 2]` (with `x^2`) by `z` in `[-1, 4]`
            let points = [[0.0, 0.0], [1.0, 0.0], [2.0, 4.0]]
                .into_iter()
                .flat_map(|[x, xx]| [-1.0, 4.0].map(|z| [x, k * (z - 0.5 * xx), z]))
                .collect();
            let n = NurbsSurface::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 2.0, 2.0, 2.0]).unwrap(),
                KnotVector::new(1, vec![-1.0, -1.0, 4.0, 4.0]).unwrap(),
                Net::new(3, 2, points).unwrap(),
                None,
            );
            Surface::Nurbs(Arc::new(n.unwrap()))
        });
        let whole = Extent2d::from_bounds(0.0, -1.0, 2.0, 4.0).unwrap();
        let boxes = [whole, whole];
        let at = |x: f64| [Point2::new(x, 0.5 * x * x); 2];
        let (from, to) = (at(0.2), at(1.8));
        let got = Proofs::Sample
            .fork_decision(
                DecisionSite::MitreTwoPointTrace,
                &mut (),
                (),
                |(), ()| Ok(Err(BetweenMiss::Miss)),
                |(), lic, ()| {
                    Ok::<_, core::convert::Infallible>(
                        match between_points(
                            lic,
                            &sides[0],
                            &boxes[0],
                            &sides[1],
                            &boxes[1],
                            from,
                            to,
                            false,
                            None,
                            TOL,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        ) {
                            Ok(u) => u.map(Ok),
                            Err(e) => lic.unproved(Err(e)),
                        },
                    )
                },
            )
            .unwrap_or_else(|never| match never {})
            .settle_with(|_| ())
            .unwrap();
        let dom = got.curve.domain();
        let mut most = 0.0_f64;
        for i in 0..=1000 {
            let t = dom.min() + dom.length() * f64::from(i) / 1000.0;
            let [x, y, z] = got.curve.point(t, Approach::Above).unwrap();
            let across = (z - 0.5 * x * x) / (1.0 + x * x).sqrt();
            most = most.max(fmath::hypot(across, y));
        }
        // the samples hold `2 tol`; between them a quintic error reads at most a tenth more
        assert!(most <= 2.2 * TOL, "{most}");
    }

    /// A curve that leaves its start more than a right angle off the chord to its end is
    /// traced the way the caller heads it (the torus box's rib at vertex 7, whose start is
    /// 90.6 degrees off): a floor and the upright wall over the parabola with control points
    /// `(3, 0)`, `(6, 0)`, `(2.5, 4)`, which starts along `x` with its end behind it. Headed by
    /// the chord the trace runs off the wall's end. So in the mirror `x = 5` too, where it starts
    /// against `x`. Only the heading's sign is read: one too short to move a point `far` from the
    /// origin heads the trace as a unit one does, whichever surface comes first, and one that has
    /// no sign along the curve is refused.
    #[test]
    fn a_trace_starts_the_way_it_is_headed() {
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        // `x` as it is, and in the mirror
        let at = |way: f64, x: f64| 5.0 + way * (x - 5.0);
        let wall = |way: f64, far: f64| {
            let points = [[3.0, 0.0], [6.0, 0.0], [2.5, 4.0]]
                .iter()
                .flat_map(|&[x, y]| [-1.0, 1.0].map(|z| [far + at(way, x), y, z]))
                .collect();
            let net = Net::new(3, 2, points).unwrap();
            let s = NurbsSurface::new(ku.clone(), kv.clone(), net, None).unwrap();
            Surface::Nurbs(Arc::new(s))
        };
        let we = Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap();
        // the wall is side `on` of the pair, the floor the other
        let run = |way: f64, far: f64, on: usize, heading: Option<Vec3>| {
            let (floor, fe) = quad(|u, v| [far + u, v, 0.0]);
            let wall = wall(way, far);
            let (mut s, mut d) = ([&floor, &wall], [&fe, &we]);
            let mut from = [Point2::new(at(way, 3.0), 0.0), Point2::new(0.0, 0.0)];
            let mut to = [Point2::new(at(way, 2.5), 4.0), Point2::new(1.0, 0.0)];
            if on == 0 {
                s.reverse();
                d.reverse();
                from.reverse();
                to.reverse();
            }
            Proofs::Sample
                .fork_decision(
                    DecisionSite::MitreTrace,
                    &mut (),
                    (),
                    |(), ()| Ok(Err(BetweenMiss::Miss)),
                    |(), lic, ()| {
                        Ok::<_, core::convert::Infallible>(
                            match between_points(
                                lic,
                                s[0],
                                d[0],
                                s[1],
                                d[1],
                                from,
                                to,
                                false,
                                heading,
                                1e-6,
                                &mut Budget::unlimited(),
                                &Stop::new(),
                            ) {
                                Ok(u) => u.map(Ok),
                                Err(e) => lic.unproved(Err(e)),
                            },
                        )
                    },
                )
                .unwrap_or_else(|never| match never {})
                .settle_with(|_| ())
        };
        // the origin's distance and the heading's length, lost in a point that far out
        let far = f64::from(1 << 20);
        assert_eq!(far + 3.0 + 1e-11, far + 3.0);
        for way in [1.0, -1.0] {
            for on in [0, 1] {
                for (far, long) in [(0.0, 1.0), (0.0, 1e-11), (far, 1.0), (far, 1e-11)] {
                    let what = format!("way {way} wall {on} far {far} long {long}");
                    let miss = |h| matches!(run(way, far, on, h), Err(BetweenMiss::Miss));
                    assert!(miss(None), "{what}");
                    for open in [Vec3::ZERO, Vec3::Y * long, Vec3::X * f64::NAN] {
                        assert!(miss(Some(open)), "{what}: {open:?}");
                    }
                    let got = run(way, far, on, Some(Vec3::X * (way * long)));
                    let got = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let dom = got.curve.domain();
                    for i in 0..=100 {
                        let t = dom.min() + dom.length() * f64::from(i) / 100.0;
                        let p = got.curve.point(t, Approach::Above).unwrap();
                        let w = got.pcurves[on].point(t, Approach::Above).unwrap()[0];
                        let (x, y) = (at(way, 3.0 + 6.0 * w - 6.5 * w * w), 4.0 * w * w);
                        let off = fmath::hypot(p[0] - far - x, p[1] - y).max(p[2].abs());
                        assert!(off <= 1e-5, "{what} {i}: {p:?} {off:e}");
                    }
                    let end = got.curve.point(dom.max(), Approach::Below).unwrap();
                    let off = fmath::hypot(end[0] - far - at(way, 2.5), end[1] - 4.0);
                    assert!(off <= 1e-9, "{what}: {end:?}");
                }
            }
        }
    }

    /// The floor `z = 0` and the sheet `z = v (v - k (u - 5)) / 10 + e`, each over
    /// `[0, 10] x [-5, 5]`, and their common point at `u = 0` by `v = 0`.
    fn touching(k: f64, e: f64) -> ([(Surface, Extent2d); 2], Point2) {
        touching_at(0.0, k, e)
    }

    /// [`touching`], moved up by `h`.
    fn touching_at(h: f64, k: f64, e: f64) -> ([(Surface, Extent2d); 2], Point2) {
        let (floor, fe) = quad(|u, v| [u, v, h]);
        // the parabola in `v` at each end of `u`, by its Bezier values
        let points = [0.0, 10.0]
            .into_iter()
            .flat_map(|u| {
                let at = |v: f64| [u, v, h + (v * (v - k * (u - 5.0)) / 10.0 + e)];
                [at(-5.0), [u, 0.0, h + (-2.5 + e)], at(5.0)]
            })
            .collect();
        let sheet = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap(),
            KnotVector::new(2, vec![-5.0, -5.0, -5.0, 5.0, 5.0, 5.0]).unwrap(),
            Net::new(2, 3, points).unwrap(),
            None,
        );
        let (saddle, se) = (Surface::Nurbs(Arc::new(sheet.unwrap())), fe);
        // on both: `v^2 + 5 k v + 10 e = 0`, the root by `v = 0`
        let b = 5.0 * k;
        let start = Point2::new(0.0, -20.0 * e / (b + (b * b - 40.0 * e).sqrt()));
        ([(floor, fe), (saddle, se)], start)
    }

    /// The floor `z = 0` and the sheet `z = v (v - k (u - 5)) / 10 + e`, `k` the tangent of 20
    /// degrees, touch at `(5, 0)` where `e` is 0, their two branches the lines `v = 0` and
    /// `v = k (u - 5)`. A hair `e` apart there, as two fits of touching rounds are, they cross in
    /// a hyperbola: at `e < 0` it comes in along `v = 0` and turns off along the other line, 20
    /// degrees, which the span test allows; at `e > 0` it turns back. Either way the line `v = 0`
    /// is within `tol` of both over the node, and the trace keeps to it to the far row (row
    /// `PF6070`). Off the node it lies on
    /// the hyperbola, at most `sqrt(10 e / k)`, 6.5e-3 at `e` 1.5e-6, from the line. Sides more than `tol` apart
    /// at the node (`e` 1.5e-6) have no point of their own there, and only the point midway is
    /// within `tol` of both.
    #[test]
    fn a_trace_over_a_node_inside_it_keeps_its_branch() {
        let k = fmath::tan(20.0_f64.to_radians());
        for e in [1.5e-6, -1.5e-6, 1e-7, -1e-7, 0.0] {
            let ([(floor, fe), (saddle, se)], start) = touching(k, e);
            let row = Row {
                side: 0,
                axis: 0,
                at: 10.0,
            };
            let got = Proofs::Sample
                .fork_decision(
                    DecisionSite::MitreTwoPointTrace,
                    &mut (),
                    (),
                    |(), ()| Ok(Err(BetweenMiss::Miss)),
                    |(), lic, ()| {
                        Ok::<_, core::convert::Infallible>(
                            match between(
                                lic,
                                &floor,
                                &fe,
                                &saddle,
                                &se,
                                [start; 2],
                                Point3::new(10.0, 0.0, 0.0),
                                row,
                                None,
                                1e-6,
                                &mut Budget::unlimited(),
                                &Stop::new(),
                            ) {
                                Ok(u) => u.map(Ok),
                                Err(e) => lic.unproved(Err(e)),
                            },
                        )
                    },
                )
                .unwrap()
                .settle_with(|_| ())
                .unwrap_or_else(|x| panic!("e {e}: {x:?}"));
            let over = got.curve.domain();
            for i in 0..=1000 {
                let t = over.min() + over.length() * f64::from(i) / 1000.0;
                let [x, y, z] = got.curve.point(t, Approach::Below).unwrap();
                assert!(y.abs() < 1e-2 && z.abs() <= 1e-6, "e {e}: ({x}, {y}, {z})");
            }
            let [x, ..] = got.curve.point(over.max(), Approach::Below).unwrap();
            assert!((x - 10.0).abs() < 1e-9, "e {e}: ends at x {x}");
        }
    }

    /// On the sheets of [`touching`] at the node `(5, 0)` the normals are one line and give no
    /// direction. The trace goes on along the branch it came in on, whichever of the two that is
    /// (row `PF6070`), also where the sheets miss each other there by up to twice `tol`, the point
    /// midway still within `tol` of both; past that it is no point of the curve. As the trace's
    /// end the node is offered from within a step ahead of it alone.
    #[test]
    fn a_node_is_left_along_the_branch_it_was_reached_on() {
        const TOL: f64 = 1e-6;
        let k = fmath::tan(20.0_f64.to_radians());
        let node = [5.0, 0.0, 5.0, 0.0];
        for (e, kept) in [
            (0.0, true),
            (1.5e-6, true),
            (-1.5e-6, true),
            (2.5e-6, false),
        ] {
            let ([(floor, fe), (saddle, se)], _) = touching(k, e);
            let end = End::Point {
                x: node,
                p: Point3::new(5.0, 0.0, 0.5 * e),
                tangent: true,
            };
            let pair = Surfaces::ending([&floor, &saddle], [&fe, &se], end, TOL);
            for branch in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(1.0, k, 0.0)] {
                let t = Vec3::from(branch.normalized().unwrap());
                let p = Point3::new(5.0, 0.0, 0.0) - t * 0.05;
                let prev = Station {
                    x: [p.x, p.y, p.x, p.y],
                    p,
                    t,
                    rate: [t.x, t.y, t.x, t.y],
                    s: 0.0,
                    stands: [0.0; 2],
                    miss: 0.0,
                };
                assert!(pair.station(node, t).unwrap().is_none(), "e {e}");
                let on = pair.onward(&prev, node).unwrap();
                assert_eq!(on.is_some(), kept, "e {e}");
                if let Some(on) = on {
                    assert!((on.t - t).length() < 1e-3, "e {e}: {:?} for {t:?}", on.t);
                }
                let ahead = pair.node_ahead(&prev, 0.1).unwrap();
                assert!(matches!(ahead, Ahead::At(at) if at.x == node), "{ahead:?}");
                assert_eq!(pair.node_ahead(&prev, 0.02).unwrap(), Ahead::No);
                let back = Station {
                    t: t * -1.0,
                    ..prev
                };
                assert_eq!(pair.node_ahead(&back, 0.1).unwrap(), Ahead::No);
            }
        }
    }

    /// Far out the point midway between the sides is rounded onto one of them. Here they are one
    /// step of the numbers there apart, 1.9e-6: half of it is within `tol`, but the point kept is
    /// the whole step off the other side, so it is no point of the curve, on either branch (rows
    /// `PF6070` and `PF8787`). The branch itself is told; at the origin the same sides are passed.
    #[test]
    fn a_node_whose_midway_point_is_rounded_onto_one_side_is_not_passed() {
        const TOL: f64 = 1e-6;
        const FAR: f64 = 8_589_934_592.0;
        let (k, e) = (0.375, FAR.next_up() - FAR);
        assert!(0.5 * e < TOL && e > TOL);
        let node = [5.0, 0.0, 5.0, 0.0];
        for h in [0.0, FAR] {
            let ([(floor, fe), (saddle, se)], _) = touching_at(h, k, e);
            let end = End::Point {
                x: node,
                p: Point3::new(5.0, 0.0, h),
                tangent: true,
            };
            let pair = Surfaces::ending([&floor, &saddle], [&fe, &se], end, TOL);
            for branch in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(1.0, k, 0.0)] {
                let t = Vec3::from(branch.normalized().unwrap());
                let p = Point3::new(5.0, 0.0, h) - t * 0.05;
                let prev = Station {
                    x: [p.x, p.y, p.x, p.y],
                    p,
                    t,
                    rate: [t.x, t.y, t.x, t.y],
                    s: 0.0,
                    stands: [0.0; 2],
                    miss: 0.0,
                };
                let told = pair.branch_from(&prev, node, Point3::new(5.0, 0.0, h));
                assert!(matches!(told, Told::In(_)), "h {h}: {told:?}");
                let on = pair.onward(&prev, node).unwrap();
                assert_eq!(on.is_some(), h == 0.0, "h {h}: {on:?}");
            }
        }
    }

    /// `c`'s polynomial, lowest power first, at `x`, and its derivative there.
    fn poly(c: [f64; 5], x: f64) -> [f64; 2] {
        c.into_iter()
            .rev()
            .fold([0.0, 0.0], |[y, d], c| [y * x + c, d * x + y])
    }

    /// The floor `z = 0` and the sheet `z = (y - f(x)) (y - g(x)) / 8` over `[-2, 2] x [-1, 1]`,
    /// exactly, as they cross along `f` and `g`: polynomials of degree 4 or less, as their product.
    fn close_branches([f, g]: [[f64; 5]; 2]) -> [(Surface, Extent2d); 2] {
        let mut by_y = [[0.0; 5]; 2];
        for (a, f) in f.into_iter().enumerate() {
            by_y[1][a] -= f + g[a];
            for (b, g) in g.into_iter().enumerate() {
                if a + b < 5 {
                    by_y[0][a + b] += f * g;
                } else {
                    assert_eq!(f * g, 0.0);
                }
            }
        }
        // the blossom of a polynomial at `i` ends of 2 and the rest of -2: each power's is the
        // mean of its products
        let blossom = |c: [f64; 5], i: usize| {
            let mut sums = [1.0, 0.0, 0.0, 0.0, 0.0];
            for j in 0..4 {
                let t = if j < i { 2.0 } else { -2.0 };
                for n in (1..5).rev() {
                    sums[n] += t * sums[n - 1];
                }
            }
            let of = [1.0, 4.0, 6.0, 4.0, 1.0];
            (0..5).map(|n| c[n] * sums[n] / of[n]).sum::<f64>()
        };
        let mut points = [Vec::new(), Vec::new()];
        for i in 0..5 {
            let x = blossom([0.0, 1.0, 0.0, 0.0, 0.0], i);
            let [c, b] = by_y.map(|c| blossom(c, i));
            for (y, yy) in [(-1.0, 1.0), (0.0, -1.0), (1.0, 1.0)] {
                points[0].push([x, y, 0.0]);
                points[1].push([x, y, (yy + b * y + c) / 8.0]);
            }
        }
        points.map(|points| {
            let ku = [[-2.0; 5], [2.0; 5]].concat();
            let kv = [[-1.0; 3], [1.0; 3]].concat();
            let net = NurbsSurface::new(
                KnotVector::new(4, ku).unwrap(),
                KnotVector::new(2, kv).unwrap(),
                Net::new(5, 3, points).unwrap(),
                None,
            );
            let whole = Extent2d::from_bounds(-2.0, -1.0, 2.0, 1.0).unwrap();
            (Surface::Nurbs(Arc::new(net.unwrap())), whole)
        })
    }

    /// `1 / 1024`: how far apart the branches of [`fooling`] run at their node.
    const K: f64 = 1.0 / 1024.0;

    /// Pairs of branches ([`close_branches`]) tangent to the floor at the origin, the first bent so
    /// that its directions point along the second from afar: a cubic whose circular arc from
    /// `x = -1` arrives along the line `y = -k x`; one that all but comes back to the line `y = 0` at
    /// `x = -1`, so that both its tangent and its chord run along it; and one whose arcs from
    /// `x = -1` and from `x = -1/2` both arrive along `y = 0`, so that a second reading halfway
    /// agrees with the first.
    fn fooling() -> [[[f64; 5]; 2]; 3] {
        let d = 2.2e-6;
        let flat = [0.0; 5];
        [
            [[0.0, 0.0, 0.0, K, 0.0], [0.0, -K, 0.0, 0.0, 0.0]],
            [[0.0, K, 2.0 * K - d, K, 0.0], flat],
            [[0.0, K, 0.0, 7.0 * K, 3.0 * K], flat],
        ]
    }

    /// A node is never left along another branch than the one it was reached on, however far off the
    /// last station ([`fooling`], both ways round): the branch is taken where the sides are bounded
    /// to show it, as they are close to the node, and else none is (row PF6070). The arc of the third
    /// pair reads the same, wrong, at two stations, one half as far as the other.
    #[test]
    fn a_branch_is_told_by_a_bound_and_not_by_its_directions() {
        const TOL: f64 = 1e-6;
        let arc = |c: [f64; 5], x: f64| 2.0 * poly(c, x)[0] / x - poly(c, x)[1];
        let [_, back, twice] = fooling();
        assert!(arc(back[0], -1.0).abs() < 1e-12);
        assert!(arc(twice[0], -1.0).abs() < 1e-12 && arc(twice[0], -0.5).abs() < 1e-12);
        for (i, pair) in fooling().into_iter().enumerate() {
            let [(floor, fe), (sheet, se)] = close_branches(pair);
            for (c, way, from) in pair.into_iter().flat_map(|c| {
                [1.0, -1.0].into_iter().flat_map(move |way| {
                    [1.0, 0.5, 0.25, 0.1, 0.02].map(move |from| (c, way, from))
                })
            }) {
                let what = format!("pair {i} {c:?} way {way} from {from}");
                let end = End::Row(
                    Row {
                        side: 0,
                        axis: 0,
                        at: 2.0 * way,
                    },
                    None,
                );
                let pair = Surfaces::ending([&floor, &sheet], [&fe, &se], end, TOL);
                let x = -way * from;
                let [y, slope] = poly(c, x);
                let ahead = Vec3::new(way, 0.0, 0.0);
                let prev = pair.station([x, y, x, y], ahead).unwrap().unwrap();
                assert!((prev.t.y / prev.t.x - slope).abs() < 1e-6 * K, "{what}");
                let node = pair.parallel(&prev, [0.0; 4]).unwrap();
                let on = node.and_then(|node| pair.onward(&prev, node).unwrap());
                assert!(on.is_some() || from > 0.02, "{what}: not told");
                if let Some(on) = on {
                    let off = on.t.y / on.t.x - poly(c, 0.0)[1];
                    assert!(on.t.x * way > 0.0 && off.abs() < 1e-6 * K, "{what}: {on:?}");
                }
            }
        }
    }

    /// The floor `z = 0` and the sheet `z = (y^2 - k^2 f(x)) / 8` over `[-1, 1]^2`, `k = 1 / 64`: `f`
    /// is `x^2` but between `x = -39/64` and `-33/64`, where it dips to 0 at `-36/64` over creases, lines
    /// a net's first partial jumps across. Turned about the `y` axis with `turned`; the creases across
    /// the net's `v` with `swapped`.
    fn dipped(turned: bool, swapped: bool) -> [(Surface, Extent2d); 2] {
        const K2: f64 = 1.0 / 4096.0;
        let at = [-64.0, -39.0, -38.0, -34.0, -33.0, 64.0].map(|n| n / 64.0);
        let f = |i: usize| match i {
            2 | 3 => (at[i] + 36.0 / 64.0) * (at[i] + 36.0 / 64.0),
            _ => at[i] * at[i],
        };
        // each piece's second derivative is 2: its middle ordinate by that and its ends'
        let mut along = vec![(at[0], f(0))];
        for i in 0..5 {
            let (a, b) = (at[i], at[i + 1]);
            along.push((0.5 * (a + b), 0.5 * (f(i) + f(i + 1) - (b - a) * (b - a))));
            along.push((b, f(i + 1)));
        }
        let way = if turned { -1.0 } else { 1.0 };
        let mut knots = vec![at[0]];
        knots.extend(at.iter().flat_map(|&x| [x; 2]));
        knots.push(at[5]);
        if turned {
            along.reverse();
            knots.reverse();
            for x in &mut knots {
                *x = -*x;
            }
        }
        let long = KnotVector::new(2, knots).unwrap();
        let across = KnotVector::new(2, [[-1.0; 3], [1.0; 3]].concat()).unwrap();
        let rows = [(-1.0, 1.0), (0.0, -1.0), (1.0, 1.0)];
        [0.0, 1.0].map(|on| {
            let to =
                |(x, f): (f64, f64), (y, yy): (f64, f64)| [way * x, y, on * (yy - K2 * f) / 8.0];
            let (ku, kv, net) = if swapped {
                let points = rows
                    .iter()
                    .flat_map(|&r| along.iter().map(move |&a| to(a, r)));
                let net = Net::new(3, 11, points.collect());
                (across.clone(), long.clone(), net)
            } else {
                let points = along
                    .iter()
                    .flat_map(|&a| rows.iter().map(move |&r| to(a, r)));
                let net = Net::new(11, 3, points.collect());
                (long.clone(), across.clone(), net)
            };
            let whole = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
            let net = NurbsSurface::new(ku, kv, net.unwrap(), None).unwrap();
            (Surface::Nurbs(Arc::new(net)), whole)
        })
    }

    /// Between a node and a station past creases there may be another node, which no second partial
    /// shows: on [`dipped`]'s sheets the branch from `(-1, k)` runs through one and arrives at the origin
    /// along `y = k x`, not straight on along `y = -k x`. None is told from past the creases, and each
    /// branch is from nearer than they are; so on either side of the origin, both ways round, and
    /// with the creases in the other parameter.
    #[test]
    fn a_node_past_a_crease_is_asked_for_from_nearer() {
        const TOL: f64 = 1e-6;
        const K: f64 = 1.0 / 64.0;
        for (turned, swapped) in [(false, false), (true, false), (false, true), (true, true)] {
            let [(floor, fe), (sheet, se)] = dipped(turned, swapped);
            let way = if turned { -1.0 } else { 1.0 };
            let on = |x: f64, y: f64| {
                let [u, v] = if swapped { [y, x] } else { [x, y] };
                [u, v, u, v]
            };
            let end = End::Point {
                x: [0.0; 4],
                p: Point3::new(0.0, 0.0, 0.0),
                tangent: true,
            };
            let pair = Surfaces::ending([&floor, &sheet], [&fe, &se], end, TOL);
            // the sheet does dip to the floor there
            let dip = pair.point(on(-0.5625 * way, 0.0)).unwrap();
            assert!(dip.z.abs() < 1e-15, "{dip:?}");
            for (from, slope, told) in [
                (-1.0, -K, false),
                (-1.0, K, false),
                (-0.125, -K, true),
                (-0.125, K, true),
                (0.125, -K, true),
                (0.125, K, true),
            ] {
                let what = format!("turned {turned} swapped {swapped} {from} {slope}");
                let into = Vec3::new(-from * way, 0.0, 0.0);
                let x = on(from * way, slope * from * way);
                let prev = pair.station(x, into).unwrap().unwrap();
                assert!((prev.t.y / prev.t.x - slope).abs() < 1e-9, "{what}");
                let ahead = pair.node_ahead(&prev, 1.1).unwrap();
                let over = pair.onward(&prev, [0.0; 4]).unwrap();
                if told {
                    let Ahead::At(at) = ahead else {
                        panic!("{what}: {ahead:?}");
                    };
                    for s in [at, over.unwrap()] {
                        assert!((s.t.y / s.t.x - slope).abs() < 1e-9, "{what}: {s:?}");
                        assert!(s.t.dot(into) > 0.0, "{what}: {s:?}");
                    }
                } else {
                    assert!(matches!(ahead, Ahead::Nearer(_)), "{what}: {ahead:?}");
                    assert!(over.is_none(), "{what}: {over:?}");
                }
            }
            // a crease through the node is there from however near
            let dip = on(-0.609_375 * way, 0.0);
            let node = pair.point(dip).unwrap();
            let near = on((-0.609_375 - 0.01) * way, 0.0);
            let none = branch_of(
                [&floor, &sheet],
                [&fe, &se],
                Surfaces::uv(dip),
                node,
                [Vec3::new(1.0, K, 0.0), Vec3::new(1.0, -K, 0.0)],
                pair.point(near).unwrap() + Vec3::new(0.0, 0.5 * K * 0.01, 0.0),
                0.0,
                TOL,
            );
            assert_eq!(none, Told::Not, "turned {turned} swapped {swapped}");
        }
    }

    /// `2^-17`, the step of [`bent`]'s parameter: `f64`'s own at `1.5 * 2^35`.
    const STEP: f64 = 1.0 / 131_072.0;

    /// The floor and the sheet `z = (2 u v - u^2) / 8 + min(u, 0) / 4`, both at `(u - v, v)`, over
    /// `|u| <= 8` and `|v| <= 2`: past the crease `u = 0` no branch leaves the origin but the crease. The
    /// parameter of `u` is `h + 2^-17 u`; it is the net's second with `swapped`.
    fn bent(h: f64, swapped: bool) -> [(Surface, Extent2d); 2] {
        let at = |u: f64| h + STEP * u;
        let long = [vec![at(-8.0); 3], vec![h; 2], vec![at(8.0); 3]].concat();
        let long = KnotVector::new(2, long).unwrap();
        let across = KnotVector::new(1, vec![-2.0, -2.0, 2.0, 2.0]).unwrap();
        let rows = [
            (-8.0, 64.0),
            (-4.0, 0.0),
            (0.0, 0.0),
            (4.0, 0.0),
            (8.0, 64.0),
        ];
        [0.0, 1.0].map(|on| {
            let to = |(u, uu): (f64, f64), v: f64| {
                let z = (2.0 * u * v - uu) / 8.0 + u.min(0.0) / 4.0;
                [u - v, v, on * z]
            };
            let mut points = Vec::new();
            let (ku, kv, [n, m], box_) = if swapped {
                for v in [-2.0, 2.0] {
                    points.extend(rows.map(|r| to(r, v)));
                }
                let whole = Extent2d::from_bounds(-2.0, at(-8.0), 2.0, at(8.0));
                (across.clone(), long.clone(), [2, 5], whole)
            } else {
                for r in rows {
                    points.extend([-2.0, 2.0].map(|v| to(r, v)));
                }
                let whole = Extent2d::from_bounds(at(-8.0), -2.0, at(8.0), 2.0);
                (long.clone(), across.clone(), [5, 2], whole)
            };
            let net = Net::new(n, m, points).unwrap();
            let net = NurbsSurface::new(ku, kv, net, None).unwrap();
            (Surface::Nurbs(Arc::new(net)), box_.unwrap())
        })
    }

    /// A node on a crease is not left along a branch, and not stepped onto, also where the parameter
    /// is so large that the reach asked for is less than its rounding: on [`bent`]'s sheets, whose
    /// parameter's step is one of `f64`'s at `h = 1.5 * 2^35`, either way round.
    #[test]
    fn a_node_on_a_crease_is_told_at_any_parameter() {
        for (h, swapped) in [0.0, 1.5 * 34_359_738_368.0]
            .into_iter()
            .flat_map(|h| [(h, false), (h, true)])
        {
            let what = format!("h {h} swapped {swapped}");
            let [(floor, fe), (sheet, se)] = bent(h, swapped);
            let on = |u: f64, v: f64| {
                let u = h + STEP * u;
                let [u, v] = if swapped { [v, u] } else { [u, v] };
                [u, v, u, v]
            };
            let node = on(0.0, 0.0);
            let end = End::Point {
                x: node,
                p: Point3::new(0.0, 0.0, 0.0),
                tangent: true,
            };
            let pair = Surfaces::ending([&floor, &sheet], [&fe, &se], end, 1e-6);
            let into = Vec3::new(-1.0, -1.0, 0.0);
            let prev = pair.station(on(1.0, 0.5), into).unwrap().unwrap();
            let off = prev.p.distance(Point3::new(0.5, 0.5, 0.0));
            assert!(off < 1e-12, "{what}: {prev:?}");
            assert!(prev.t.cross(into).length() < 1e-9, "{what}: {prev:?}");
            let told = pair.branch_from(&prev, node, Point3::new(0.0, 0.0, 0.0));
            assert_eq!(told, Told::Not, "{what}");
            assert!(pair.onward(&prev, node).unwrap().is_none(), "{what}");
            assert_eq!(pair.node_ahead(&prev, 1.1).unwrap(), Ahead::No, "{what}");
        }
    }

    /// A span that turns onto the other branch at a node, though within the tolerance of both sides,
    /// is not on their crossing and does not hold: from `x = -1` on [`fooling`]'s first cubic to
    /// the origin along the line.
    #[test]
    fn a_span_onto_the_other_branch_is_off_the_crossing() {
        const TOL: f64 = 1e-6;
        let [branches, ..] = fooling();
        let [(floor, fe), (sheet, se)] = close_branches(branches);
        let row = Row {
            side: 0,
            axis: 0,
            at: 2.0,
        };
        let pair = Surfaces::ending([&floor, &sheet], [&fe, &se], End::Row(row, None), TOL);
        let ahead = Vec3::new(1.0, 0.0, 0.0);
        let prev = pair.station([-1.0, -K, -1.0, -K], ahead).unwrap().unwrap();
        let j = [&floor, &sheet].map(|s| partials(s, Point2::new(0.0, 0.0)).unwrap());
        for (slope, held) in [(0.0, true), (-K, false)] {
            let t = Vec3::new(1.0, slope, 0.0).normalized().unwrap();
            let mut on = Surfaces::headed([0.0; 4], j, t.as_vec()).unwrap();
            on.s = on.p.distance(prev.p);
            assert!(samples(&pair, &prev, &on, TOL).unwrap().0, "{slope}");
            assert_eq!(
                on_crossing(&pair, &prev, &on, TOL).unwrap(),
                held,
                "{slope}"
            );
        }
    }

    /// Traced over their node, each of [`fooling`]'s branches is followed to the far end, both ways,
    /// within what a span is held to of the sides' crossing. The ends are where the two branches of
    /// each pair are well apart.
    #[test]
    fn close_branches_are_each_traced_over_their_node() {
        const TOL: f64 = 1e-6;
        for (i, pair) in fooling().into_iter().enumerate() {
            let [(floor, fe), (sheet, se)] = close_branches(pair);
            for (c, [from, to]) in pair
                .into_iter()
                .flat_map(|c| [[-0.5, 1.0], [1.0, -0.5]].map(|ends| (c, ends)))
            {
                let end = |x: f64| [Point2::new(x, poly(c, x)[0]); 2];
                let got = Proofs::Sample
                    .fork_decision(
                        DecisionSite::MitreTwoPointTrace,
                        &mut (),
                        (),
                        |(), ()| Ok(Err(BetweenMiss::Miss)),
                        |(), lic, ()| {
                            Ok::<_, core::convert::Infallible>(
                                match between_points(
                                    lic,
                                    &floor,
                                    &fe,
                                    &sheet,
                                    &se,
                                    end(from),
                                    end(to),
                                    false,
                                    None,
                                    TOL,
                                    &mut Budget::unlimited(),
                                    &Stop::new(),
                                ) {
                                    Ok(u) => u.map(Ok),
                                    Err(e) => lic.unproved(Err(e)),
                                },
                            )
                        },
                    )
                    .unwrap_or_else(|never| match never {})
                    .settle_with(|_| ())
                    .unwrap_or_else(|e| panic!("pair {i} {c:?} from {from}: {e:?}"));
                let dom = got.curve.domain();
                let mut most = 0.0_f64;
                for n in 0..=1000 {
                    let t = dom.min() + dom.length() * f64::from(n) / 1000.0;
                    let [x, y, z] = got.curve.point(t, Approach::Above).unwrap();
                    most = most.max(fmath::hypot(y - poly(c, x)[0], z));
                }
                // as in the thin edge's test: a tenth more between the samples
                assert!(most <= 2.2 * TOL, "pair {i} {c:?} from {from}: {most}");
            }
        }
    }

    /// A trace that ends on a tangent node of the two surfaces ends along the branch their
    /// shapes give there, not along their normals' line (row PF6450, two round nets at the
    /// corner of a cube and ball): a floor and the saddle `z = (u - 5) v / 10` cross along the
    /// x axis and along `u = 5`, tangent at `(5, 0, 0)`; the saddle tilted by `1e-7`, a fit's
    /// angle, about a line 10 degrees off the axis, the normals' line at the node.
    #[test]
    fn a_trace_into_a_tangent_node_ends_along_its_branch() {
        let (s, c) = fmath::sin_cos(10.0_f64.to_radians());
        let (floor, fe) = quad(|u, v| [u, v, 0.0]);
        let (saddle, se) =
            quad(|u, v| [u, v, (u - 5.0) * v / 10.0 + 1e-7 * (v * c - (u - 5.0) * s)]);
        let got = Proofs::Sample
            .fork_decision(
                DecisionSite::MitreTwoPointTrace,
                &mut (),
                (),
                |(), ()| Ok(Err(BetweenMiss::Miss)),
                |(), lic, ()| {
                    Ok::<_, core::convert::Infallible>(
                        match between_points(
                            lic,
                            &floor,
                            &fe,
                            &saddle,
                            &se,
                            [Point2::new(1.0, 0.0); 2],
                            [Point2::new(5.0, 0.0); 2],
                            true,
                            None,
                            1e-6,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        ) {
                            Ok(u) => u.map(Ok),
                            Err(e) => lic.unproved(Err(e)),
                        },
                    )
                },
            )
            .unwrap_or_else(|never| match never {})
            .settle_with(|_| ())
            .unwrap();
        // the branch lies within 2e-6 of the axis up to a tenth of a millimetre from the node
        let dom = got.curve.domain();
        for i in 0..=200 {
            let t = dom.min() + dom.length() * f64::from(i) / 200.0;
            let p = got.curve.point(t, Approach::Above).unwrap();
            assert!(p[1].abs() <= 1e-5 && p[2].abs() <= 1e-6, "{p:?}");
        }
    }

    /// `z = y^2 - f(x)` over `[-1, 1]^2`, `f = tan^2(before) x^2` for `x < 0` and
    /// `tan^2(after) x^2` past it (angles in degrees): it meets the floor along lines at those
    /// angles to each side of the x axis, tangent to it at the origin, on a knot line across
    /// which only the first derivative is continuous.
    fn creased(before: f64, after: f64) -> Surface {
        let sq = |deg: f64| {
            let t = fmath::tan(deg.to_radians());
            t * t
        };
        let ku = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
        // the blossoms of f over the knots: at (-1, -1), (-1, 0), (0, 1) and (1, 1)
        let f = [
            (-1.0, sq(before)),
            (-0.5, 0.0),
            (0.5, 0.0),
            (1.0, sq(after)),
        ];
        let g = [(-1.0, 1.0), (0.0, -1.0), (1.0, 1.0)];
        let points = f
            .iter()
            .flat_map(|&(x, fx)| g.map(|(y, gy)| [x, y, gy - fx]))
            .collect();
        let net = Net::new(4, 3, points).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()))
    }

    /// The end at the origin of a span straight along `deg` degrees off the x axis, from a
    /// tenth before it, between the floor and `s`, both ways round: its tangent's angle, and
    /// whether the surfaces settled it.
    fn arrival(s: &Surface, deg: f64) -> [(f64, bool); 2] {
        let (floor, _) = quad(|u, v| [u, v, 0.0]);
        let (sin, cos) = fmath::sin_cos(deg.to_radians());
        let wide = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        let from = [-0.1 * cos, -0.1 * sin];
        [[&floor, s], [s, &floor]].map(|s| {
            let end = End::Point {
                x: [0.0; 4],
                p: Point3::new(0.0, 0.0, 0.0),
                tangent: true,
            };
            let pair = Surfaces::ending(s, [&wide, &wide], end, 1e-6);
            let prev = Station {
                x: [from[0], from[1], from[0], from[1]],
                p: Point3::new(from[0], from[1], 0.0),
                t: Vec3::new(cos, sin, 0.0),
                rate: [cos, sin, cos, sin],
                s: 0.0,
                stands: [0.0; 2],
                miss: 0.0,
            };
            let (at, own) = pair.arrive(&prev, [0.0; 4]).unwrap().unwrap();
            assert!(at.t.z == 0.0, "{at:?}");
            (fmath::atan2(at.t.y, at.t.x).to_degrees(), own)
        })
    }

    /// A span into a node on a knot line takes its direction from the piece it comes in over
    /// (row PF6450): the branches there lie 25 degrees off the axis before the knot and 10
    /// past it, and the span comes in 20 degrees off.
    #[test]
    fn a_span_into_a_node_on_a_knot_line_reads_the_piece_it_crosses() {
        for (got, own) in arrival(&creased(25.0, 10.0), 20.0) {
            assert!(own && (got - 25.0).abs() < 1e-9, "{got} {own}");
        }
    }

    /// A span that comes in midway between the two branches keeps its own direction, to be
    /// tested; one a degree to a side takes the branch on that side, either way round.
    #[test]
    fn a_span_midway_between_two_branches_takes_neither() {
        let s = creased(10.0, 10.0);
        for (deg, want, settled) in [
            (0.0, 0.0, false),
            (1.0, 10.0, true),
            (-1.0, -10.0, true),
            // both branches further off than the pin's span turn
            (45.0, 45.0, false),
        ] {
            for (got, own) in arrival(&s, deg) {
                assert!(
                    own == settled && (got - want).abs() < 1e-9,
                    "{deg}: {got} {own}"
                );
            }
        }
    }

    /// The parabola `y = x^2` from `(-1, 1)` to the origin, whose end the sides leave without
    /// a tangent: the last span's is the station before's.
    struct Parabola;

    impl Pair<1> for Parabola {
        type Error = core::convert::Infallible;

        fn point(&self, [x]: [f64; 1]) -> Result<Point3, Self::Error> {
            Ok(Point3::new(x, x * x, 0.0))
        }

        fn station(&self, x: [f64; 1], _: Vec3) -> Result<Option<Station<1>>, Self::Error> {
            let w = fmath::hypot(1.0, 2.0 * x[0]);
            Ok(Some(Station {
                x,
                p: self.point(x)?,
                t: Vec3::new(1.0 / w, 2.0 * x[0] / w, 0.0),
                rate: [1.0 / w],
                s: 0.0,
                stands: [0.0; 2],
                miss: 0.0,
            }))
        }

        fn arrive(
            &self,
            prev: &Station<1>,
            x: [f64; 1],
        ) -> Result<Option<(Station<1>, bool)>, Self::Error> {
            Ok(Some((
                Station {
                    x,
                    p: self.point(x)?,
                    ..*prev
                },
                false,
            )))
        }

        fn refine(
            &self,
            guess: [f64; 1],
            _: Point3,
            _: Vec3,
            _: f64,
        ) -> Result<Option<[f64; 1]>, Self::Error> {
            Ok(Some(guess))
        }

        fn gap(&self, x: [f64; 1], c: Point3) -> Result<[f64; 2], Self::Error> {
            Ok([self.point(x)?.distance(c); 2])
        }

        fn clip(&self, _: &Station<1>, _: f64) -> Result<Option<(f64, [f64; 1])>, Self::Error> {
            Ok(None)
        }

        fn lands(
            &self,
            _: &Station<1>,
            next: &Station<1>,
        ) -> Result<Option<[f64; 1]>, Self::Error> {
            Ok((next.x[0] >= 0.0).then_some([0.0]))
        }
    }

    /// A trace whose end has no tangent of the sides' own ends there on a span that holds: one
    /// that does not is stepped shorter, and the end landed on from nearer (row PF6450).
    #[test]
    fn a_landed_span_without_its_own_tangent_is_tested() {
        let tol = 1e-4;
        let got = trace(
            &Parabola,
            [-1.0],
            Vec3::new(1.0, -1.0, 0.0),
            tol,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(got.gap <= tol, "{}", got.gap);
        assert!(got.stations.last().unwrap().x == [0.0], "{got:?}");
    }

    /// A trace whose curve comes to its known point and turns back short of its end row (row
    /// PF4724, 16936 r5: two rounds both tangent to their shared face meet nearly tangent at
    /// their rails' crossing on A's domain edge, and the traced branch passes within the
    /// widened tolerance of it and turns back short of the edge): a floor and the wall
    /// `z = v - g(u)`, `g(u) = -1 + d + (1 - d) (u - 5)^2 / 25`, meet on `v = g(u)`, nearest
    /// the floor's row `v = -1` at `(5, -1 + d, 0)`, `d = 1e-3`. Without that point the trace
    /// from `u = 1` never crosses the row and misses; given it, as the pin's trace is given
    /// its tsect point, the trace lands on it, ending there.
    #[test]
    fn a_curve_touching_its_end_row_lands_on_the_known_point_there() {
        let kv = |p: usize, a: f64, b: f64| {
            KnotVector::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
        };
        // g's Bezier ordinates over u in [0, 10]: 0, 2 g(5), 0 (g(0) = g(10) = 0)
        let d = 1e-3;
        let g = |u: f64| -1.0 + d + (1.0 - d) * (u - 5.0) * (u - 5.0) / 25.0;
        let mid = 2.0 * g(5.0);
        let at = |x: f64, g: f64, v: f64| [x, v, v - g];
        let wall = NurbsSurface::new(
            kv(2, 0.0, 10.0),
            kv(1, -5.0, 5.0),
            Net::new(
                3,
                2,
                vec![
                    at(0.0, 0.0, -5.0),
                    at(0.0, 0.0, 5.0),
                    at(5.0, mid, -5.0),
                    at(5.0, mid, 5.0),
                    at(10.0, 0.0, -5.0),
                    at(10.0, 0.0, 5.0),
                ],
            )
            .unwrap(),
            None,
        )
        .unwrap();
        let wall = Surface::Nurbs(Arc::new(wall));
        let we = Extent2d::from_bounds(0.0, -5.0, 10.0, 5.0).unwrap();
        let (floor, fe) = quad(|u, v| [u, v, 0.0]);
        let g1 = g(1.0);
        let from = [Point2::new(1.0, g1); 2];
        let touch = [Point2::new(5.0, g(5.0)); 2];
        let row = Row {
            side: 0,
            axis: 1,
            at: -1.0,
        };
        let run = |known: Option<[Point2; 2]>| {
            Proofs::Sample
                .fork_decision(
                    DecisionSite::MitreTwoPointTrace,
                    &mut (),
                    (),
                    |(), ()| Ok(Err(BetweenMiss::Miss)),
                    |(), lic, ()| {
                        Ok::<_, core::convert::Infallible>(
                            match between(
                                lic,
                                &floor,
                                &fe,
                                &wall,
                                &we,
                                from,
                                Point3::new(5.0, g(5.0), 0.0),
                                row,
                                known,
                                1e-6,
                                &mut Budget::unlimited(),
                                &Stop::new(),
                            ) {
                                Ok(u) => u.map(Ok),
                                Err(e) => lic.unproved(Err(e)),
                            },
                        )
                    },
                )
                .unwrap_or_else(|never| match never {})
                .settle_with(|_| ())
        };
        assert!(matches!(run(None), Err(BetweenMiss::Miss)));
        let got = run(Some(touch)).unwrap();
        let dom = got.curve.domain();
        let a = got.curve.point(dom.min(), Approach::Above).unwrap();
        let b = got.curve.point(dom.max(), Approach::Below).unwrap();
        assert!(
            (a[0] - 1.0).abs() <= 1e-9 && (a[1] - g1).abs() <= 1e-9,
            "{a:?}"
        );
        assert!(
            (b[0] - 5.0).abs() <= 1e-9 && (b[1] - g(5.0)).abs() <= 1e-9 && b[2].abs() <= 1e-9,
            "{b:?}"
        );
        for i in 0..=20 {
            let t = dom.min() + dom.length() * f64::from(i) / 20.0;
            let p = got.curve.point(t, Approach::Above).unwrap();
            assert!(
                (p[1] - g(p[0])).abs() <= 1e-5 && p[2].abs() <= 1e-5,
                "{p:?}"
            );
        }
        assert!(got.gap <= 1e-6, "{}", got.gap);
    }

    /// The largest distance of `got`'s curve from its pcurves' points on `sides`, at 200 points
    /// of each of its spans, both ends of it among them.
    fn stands_off(got: &Between, sides: [&Surface; 2]) -> f64 {
        let breaks: Vec<f64> = (got.curve.knot_vector().breakpoints())
            .map(|(k, _)| k)
            .collect();
        let mut most = 0.0_f64;
        for w in breaks.windows(2) {
            for i in 0..=200 {
                let t = (w[0] + (w[1] - w[0]) * f64::from(i) / 200.0).min(w[1]);
                most = most.max(off_at(got, sides, t));
            }
        }
        most
    }

    /// The larger distance of `got`'s curve at `t` from its pcurves' points there on `sides`.
    fn off_at(got: &Between, sides: [&Surface; 2], t: f64) -> f64 {
        let p = got.curve.point(t, Approach::Below).unwrap();
        let p = Point3::new(p[0], p[1], p[2]);
        let mut most = 0.0_f64;
        for (s, pc) in sides.iter().zip(&got.pcurves) {
            let q = pc.point(t, Approach::Below).unwrap();
            most = most.max(s.point(Point2::new(q[0], q[1])).distance(p));
        }
        most
    }

    /// The trace between two crossing cylinders, radii `r` and `big`, the axes square and `off`
    /// apart, from the angle `from` about the smaller to `to`, and the two.
    fn cylinders_traced(
        [r, big, off]: [f64; 3],
        [from, to]: [f64; 2],
        tol: f64,
    ) -> (Result<Between, BetweenMiss>, [Surface; 2]) {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_surface::{Closest, Cylinder};
        let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z];
        let small = Frame::new(Point3::ORIGIN, z, x).unwrap();
        // its top a quarter turn from its seam
        let large = Frame::new(Point3::new(off, 0.0, 0.0), y * -1.0, x).unwrap();
        let [small, large] = [(small, r), (large, big)]
            .map(|(f, r)| Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap());
        let foot = |c: &Cylinder, p: Point3| match c.closest(p) {
            Closest::One(i) => i.at,
            other => panic!("{other:?}"),
        };
        // the point of the crossing at the angle `a` about the smaller, above, on the two
        let feet = |a: f64| {
            let (sin, cos) = fmath::sin_cos(a);
            let across = r * cos - off;
            let p = Point3::new(r * cos, r * sin, (big * big - across * across).sqrt());
            [foot(&small, p), foot(&large, p)]
        };
        let (from, to) = (feet(from), feet(to));
        let [small, large] = [small, large].map(Surface::Cylinder);
        // `u` is the arc's length: half a turn of each from its seam
        let half = |r: f64| Extent2d::from_bounds(0.0, -2.0 * big, 3.0 * r, 2.0 * big).unwrap();
        let (se, le) = (half(r), half(big));
        let end = Row {
            side: 0,
            axis: 0,
            at: to[0].x,
        };
        let got = Proofs::Sample
            .fork_decision(
                DecisionSite::MitreTwoPointTrace,
                &mut (),
                (),
                |(), ()| Ok(Err(BetweenMiss::Miss)),
                |(), lic, ()| {
                    Ok::<_, core::convert::Infallible>(
                        match between(
                            lic,
                            &small,
                            &se,
                            &large,
                            &le,
                            from,
                            small.point(to[0]),
                            end,
                            None,
                            tol,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        ) {
                            Ok(u) => u.map(Ok),
                            Err(e) => lic.unproved(Err(e)),
                        },
                    )
                },
            )
            .unwrap_or_else(|never| match never {})
            .settle_with(|_| ());
        (got, [small, large])
    }

    /// Row PF8787: what a trace states is no less than how far the curve it returns stands off its
    /// images. Read by the inner stations of the spans as they were stepped, the first four
    /// stated 0.73 to 0.88 of it: a last span merged into the one before stands off by up to
    /// `1.1^4` times as much, and a span's peak lies between its stations. The others are where
    /// the statement is nearest.
    #[test]
    fn what_a_trace_states_covers_the_curve_it_returns() {
        for (off, tol, to) in [
            (0.0, 1e-3, 1.3285),
            (0.0, 1e-5, 0.856),
            (1.5, 1e-3, 1.01875),
            (1.5, 1e-5, 1.26025),
            (0.0, 1e-3, 0.989),
            (1.5, 1e-3, 1.27075),
            (1.5, 1e-5, 1.276),
        ] {
            let (got, [a, b]) = cylinders_traced([5.0, 8.0, off], [0.3, to], tol);
            let got = got.unwrap();
            let most = stands_off(&got, [&a, &b]);
            assert!(
                0.5 * got.gap <= most && most <= got.gap,
                "{off} {tol} {to}: {most} off, {} stated",
                got.gap
            );
        }
    }

    /// Row PF8787: a given end that stands off both sides is kept as given, and the trace states
    /// no less than how far it stands off them there, where no inner station reads it.
    #[test]
    fn what_a_trace_states_covers_its_given_ends() {
        let (sin, cos) = fmath::sin_cos(0.02);
        let (floor, fe) = quad(|u, v| [u, v, 0.0]);
        let (wall, we) = quad(|u, v| [u, v * cos, v * sin]);
        let ends = [(1.0, 5e-5), (9.0, -5e-5)].map(|(u, w)| [Point2::new(u, w); 2]);
        let [from, to] = ends;
        let got = Proofs::Sample
            .fork_decision(
                DecisionSite::SideCutTwoPoint,
                &mut (),
                (),
                |(), ()| Ok(Err(BetweenMiss::Miss)),
                |(), lic, ()| {
                    let (mut all, stop) = (Budget::unlimited(), Stop::new());
                    Ok::<_, core::convert::Infallible>(
                        match between_points(
                            lic, &floor, &fe, &wall, &we, from, to, false, None, 1e-5, &mut all,
                            &stop,
                        ) {
                            Ok(u) => u.map(Ok),
                            Err(e) => lic.unproved(Err(e)),
                        },
                    )
                },
            )
            .unwrap_or_else(|never| match never {})
            .settle_with(|_| ())
            .unwrap();
        // the curve ends halfway between the end's two feet
        let half = 0.5 * floor.point(from[0]).distance(wall.point(from[1]));
        assert!(half > 4e-7 && got.gap >= half, "{} under {half}", got.gap);
        let most = stands_off(&got, [&floor, &wall]);
        assert!(most <= got.gap, "{most} off, {} stated", got.gap);
    }

    /// Row PF8787: far out the middle of an end's two feet is rounded onto one of them, and the
    /// other stands the whole way off, not half of it. A level plane and an upright one meet at
    /// the height `H`; the first end's foot on the upright one is given one step of `H` higher.
    #[test]
    fn what_a_trace_states_covers_an_end_rounded_onto_one_side() {
        use scx_num::frame::Frame;
        use scx_surface::Plane;
        let ext = Extent2d::from_bounds(-1.0, -1.0, 2.0, 1.0).unwrap();
        for power in [30, 33, 35] {
            let height = fmath::powi(2.0, power);
            let step = height * f64::EPSILON;
            let at = Point3::new(0.0, 0.0, height);
            let level = Plane::new(Frame::new(at, Vec3::Z, Vec3::X).unwrap());
            let upright = Plane::new(Frame::new(at, Vec3::Y * -1.0, Vec3::X).unwrap());
            let sides = [level, upright].map(Surface::Plane);
            let from = [Point2::new(0.0, 0.0), Point2::new(0.0, 0.51 * step)];
            let to = [Point2::new(1.0, 0.0); 2];
            for [i, j] in [[0, 1], [1, 0]] {
                let [a, b] = [&sides[i], &sides[j]];
                let from = [from[i], from[j]];
                assert_eq!(a.point(from[0]).distance(b.point(from[1])), step);
                let got = Proofs::Sample
                    .fork_decision(
                        DecisionSite::SideCutTwoPoint,
                        &mut (),
                        (),
                        |(), ()| Ok(Err(BetweenMiss::Miss)),
                        |(), lic, ()| {
                            let (mut all, stop) = (Budget::unlimited(), Stop::new());
                            Ok::<_, core::convert::Infallible>(
                                match between_points(
                                    lic, a, &ext, b, &ext, from, to, false, None, 1e-5, &mut all,
                                    &stop,
                                ) {
                                    Ok(u) => u.map(Ok),
                                    Err(e) => lic.unproved(Err(e)),
                                },
                            )
                        },
                    )
                    .unwrap_or_else(|never| match never {})
                    .settle_with(|_| ())
                    .unwrap();
                let breaks = got.curve.knot_vector().breakpoints();
                let most = breaks.fold(0.0_f64, |m, (t, _)| m.max(off_at(&got, [a, b], t)));
                assert!(
                    most == step && most <= got.gap && got.gap <= 1.5 * step,
                    "2^{power} {i}: {most} off, {} stated",
                    got.gap
                );
            }
        }
    }
}
