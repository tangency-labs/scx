// Written for solidcorex. Apache-2.0.
//! A NURBS curve against a plane, cylinder, cone, sphere or torus (research 77 §6.3, RY1).
//!
//! **The equation.** Each Bézier span of the curve, in homogeneous form `(X, Y, Z, H)` in the
//! surface's axes, is substituted into the kind's implicit form, as the analytic arms do
//! ([`Target::equation`](super::Target)): a polynomial `g(u)` of degree `d p` on the span's
//! `[0, 1]` (`d` 1 for the plane, 2 for the quadrics, 4 for the torus), `t` affine in `u`.
//! Every coefficient carries a running error bound ([`Bounded`]) from the curve's own data
//! through the blossoms of its spans and the frame change. The two spans at a knot share
//! that knot's point to the bit, so `g` is the same number at the knot from both sides and
//! a crossing there is seen by one span, or reported once at the knot by both.
//!
//! **The roots.** As the analytic arms: the sign changes of `g` and of the turning-point
//! polynomial (`g'`, or `H g' - d H' g` on a rational span) are isolated by
//! [`bernstein_roots`] and read as events, with the interior knots (which stand for
//! nothing in a run, as a closed conic's probe), the extent's ends, and a knot where the
//! one-sided slopes of `g / H^d` have opposite signs (a turning point no derivative's root
//! shows). Runs of near events are read by the analytic arms' [`classify`]: one tangent at
//! the nearest turning point, else a crossing at the one root, else a crossing at a lone end.
//! A run placed at an end also crosses at its roots where they lie farther than `tol` from the
//! end (grazing crossings, PF1085, PF9899).
//! On a plane, a span whose Bézier points all lie beyond twice `tol` on one side is far
//! throughout (the hull): its equation is not built, and a knot between two such spans
//! gives no probe, as every event there would be far and part nothing (74 §55g).
//!
//! **Overlaps.** A span whose `g` is zero within its coefficients' bound lies on the surface
//! to rounding; on a cylinder or sphere the coefficients themselves prove it within `tol`
//! ([`flat_within`]), else the certified gap ([`curve_surface_gap`]) does, before it is read
//! so. A run of near events holding such a span is one
//! [`CurveSurfaceHit::Overlap`] from its first event to its last (a NURBS curve can lie on a
//! surface over some spans and leave it over others). On a plane a span is in it as well where
//! its Bézier heights are within the rounding of the coordinates ([`in_plane`]): the error
//! bound is of the curve's own points, and a plane and a curve moved together part by the
//! rounding of both. Every event near is the whole extent,
//! as the analytic arms. An overlap is clipped by `se` where the curve meets the planes that
//! hold `se`'s sides (each a degree-`p` polynomial per span, isolated the same way).
//!
//! **Certified, or typed.** Between two far events of a span `g` has one sign: its
//! coefficients restricted there are all beyond their bound (halved a fixed few times if
//! not). Where they are not, or where the isolation ran out on a piece whose ends are far
//! from the surface, a root may hide that rounding cannot place: the answer is
//! [`SurfaceError::Undecided`] at that place, never a lost hit or an empty answer.
//!
//! **Open curves.** The parameter is not periodic. On a closed curve (its ends the same
//! point) over its whole domain, a hit at each end of the extent is the same place, kept
//! once at the low end; an overlap is not joined across the ends.

use scx_algo::bernstein::{Bernstein2, Bounded, RootLimits, bernstein_roots};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::strays::{Bends, Motion, Strip, part_strays};
use super::{
    Beside, Contact, CurveSurfaceHit, Event, Kind, Map, OffSide, OnSurface, ROUNDING, Shape,
    SidePlane, Target, Turned, Unresolved, classify, in_order, pole_first,
};
use crate::certificate::{
    curve_spans, curve_spans_at, curve_spans_sharp, level, max_ratio, ordinary,
};
use crate::error::SurfaceError;
use crate::gap::{Aim, GapError, Short, curve_surface_gap};
use crate::nurbs_invert::{Hb, up};
use crate::parting::{Heights, rounding};
use crate::surface::Surface;

const EPS: f64 = f64::EPSILON;
const DEFECT: &str = "a NURBS curve's span equation could not be built";
/// The halvings that may certify the sign of `g` between two far events.
const FAR_DEPTH: u32 = 4;

/// One span of the curve over its part of the extent: `t = (1 - u) lo + u hi`, and the
/// homogeneous Bézier points over it in the target's axes.
pub(super) struct Span {
    lo: f64,
    hi: f64,
    net: Vec<Hb>,
}

impl Span {
    fn t(&self, u: f64) -> f64 {
        match u {
            0.0 => self.lo,
            1.0 => self.hi,
            _ => (1.0 - u) * self.lo + u * self.hi,
        }
    }

    /// How the curve moves over the span: a point `X / H` lies in its Bezier points' hull, and
    /// its derivatives are bounded by those of `X` and `H`, whose Bezier points are differences.
    /// Infinite where a weight is not positive.
    fn bends(&self, target: &Target) -> Bends {
        #[expect(clippy::cast_precision_loss, reason = "a degree")]
        let n = self.net.len().saturating_sub(1) as f64;
        let long = self.hi - self.lo;
        let norm = |v: [f64; 4]| fmath::hypot(fmath::hypot(v[0], v[1]), v[2]);
        let less = |[a, b, c, d]: [f64; 4], [p, q, r, s]: [f64; 4]| [p - a, q - b, r - c, s - d];
        let (mut least, mut place) = (f64::INFINITY, 0.0_f64);
        for (p, e) in &self.net {
            least = least.min(p[3] - e[3]);
            place = place.max(norm(*p) / (p[3] - e[3]));
        }
        if least.is_nan() || least <= 0.0 {
            place = f64::INFINITY;
        }
        let steps = self.net.windows(2).filter_map(|w| match w {
            [a, b] => Some(less(a.0, b.0)),
            _ => None,
        });
        let turns = self.net.windows(3).filter_map(|w| match w {
            [a, b, c] => Some(less(less(a.0, b.0), less(b.0, c.0))),
            _ => None,
        });
        // The largest of `X`'s and of `H`'s, by `m` for each unit of `t`.
        let largest = |each: &mut dyn Iterator<Item = [f64; 4]>, m: f64| {
            each.fold([0.0_f64; 2], |[x, h], d| {
                [x.max(m * norm(d)), h.max(m * d[3].abs())]
            })
        };
        let [x1, h1] = largest(&mut { steps }, n / long);
        let [x2, h2] = largest(&mut { turns }, n * (n - 1.0) / (long * long));
        let speed = (x1 + place * h1) / least;
        Bends {
            place,
            speed,
            turn: (x2 + 2.0 * speed * h1 + place * h2) / least,
            rounding: rounding_of(target, place),
        }
    }
}

/// The curve's events in order, and where it lies on the surface.
pub(super) struct Read {
    spans: Vec<Span>,
    /// The roots, the turning points, the interior knots and the extent's ends.
    pub(super) events: Vec<Event>,
    /// The spans proved to lie on the surface.
    flats: Vec<(f64, f64)>,
}

/// Reads the curve's [`Event`]s, every stretch between two far ones certified.
#[expect(
    clippy::too_many_arguments,
    reason = "intersect_curve's arguments, taken"
)]
pub(super) fn read(
    n: &NurbsCurve<3>,
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    target: &Target,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Read, SurfaceError> {
    let mut spans = spans_over(n, ce, target);
    let rational = n.weights().is_some();
    // The products of the forms below are of weights near 1.
    if rational {
        for span in &mut spans {
            level(&mut span.net);
        }
    }
    let d = match target.shape {
        Shape::Plane => 1.0,
        Shape::Torus { .. } => 4.0,
        _ => 2.0,
    };
    let mut events: Vec<Event> = Vec::with_capacity(8 * spans.len() + 2);
    // Per span: whether it lies on the surface, and the end signs of its slope polynomial.
    let mut flat = Vec::with_capacity(spans.len());
    let mut slopes: Vec<(f64, f64)> = Vec::with_capacity(spans.len());
    // Per span: whether it lies wholly beyond `tol` of a plane (and was not read).
    let mut beyond = Vec::with_capacity(spans.len());
    // Weights so small that the curve's own points, times them, have lost figures.
    let faint = n.weights().is_some_and(|w| w.iter().any(|w| *w < FAINT));
    // On a plane, how far the curve's heights may be off by rounding, within the tolerance.
    let off = matches!(target.shape, Shape::Plane)
        .then(|| rounding(target.axes.z, target.axes.o, n.points()).min(tol));
    for span in &spans {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(2).map_err(SurfaceError::Exhausted)?;
        if rational && (faint || !even(&span.net)) {
            return Err(SurfaceError::Undecided {
                t: 0.5 * (span.lo + span.hi),
            });
        }
        if matches!(target.shape, Shape::Plane) && beyond_plane(&span.net, 2.0 * tol) {
            flat.push(false);
            slopes.push((0.0, 0.0));
            beyond.push(true);
            continue;
        }
        beyond.push(false);
        let [x, y, z, h] = forms(&span.net)?;
        let g = equation(target.shape, &x, &y, &z, &h)?;
        if zero_within(&g) || in_plane(&span.net, off) {
            if !flat_within(target.shape, &g, &h, &span.net, tol)? {
                prove_flat(c, span, s, tol, budget, stop)?;
            }
            flat.push(true);
            slopes.push((0.0, 0.0));
            continue;
        }
        flat.push(false);
        let dg = if rational {
            defect(
                h.mul(&g.deriv_u())
                    .and_then(|a| h.deriv_u().mul(&g).and_then(|b| a.add_scaled(&b, -d))),
            )?
        } else {
            g.deriv_u()
        };
        let k = dg.f.coefficients();
        slopes.push((
            k.first().copied().unwrap_or(0.0),
            k.last().copied().unwrap_or(0.0),
        ));
        let mut mine: Vec<(f64, Event)> = Vec::new();
        let roots = bernstein_roots(g.f.coefficients(), 0.0, 1.0, RootLimits::DEFAULT);
        for &u in &roots.places {
            let t = polish(c, target, span, span.t(u));
            let e = Event::new(c, target, t, Kind::Root, tol);
            if !roots.isolated && e.distance > tol {
                // An undecided piece's end, off the surface: it holds roots rounding
                // cannot place.
                return Err(SurfaceError::Undecided { t });
            }
            mine.push((u, e));
        }
        if !zero_within(&dg) {
            let turns = bernstein_roots(dg.f.coefficients(), 0.0, 1.0, RootLimits::DEFAULT);
            for &u in &turns.places {
                mine.push((u, Event::new(c, target, span.t(u), Kind::Turn, tol)));
            }
        }
        certify_far(c, target, span, &g, &mut mine, tol)?;
        events.extend(mine.into_iter().map(|(_, e)| e));
    }
    // Past a span in the plane, a root or turn is no place of the curve where all of it from the
    // knot to there is within the rounding of the plane: only where it leaves the plane slowly.
    // The run on the plane ends at the knot (PF7486). Any other event stays.
    if let Some(off) = off {
        let lies = |k: Option<usize>| k.and_then(|k| flat.get(k)).copied().unwrap_or(false);
        for (i, span) in spans.iter().enumerate().filter(|&(i, _)| !lies(Some(i))) {
            for (beside, back) in [(i.checked_sub(1), false), (i.checked_add(1), true)] {
                if !lies(beside) {
                    continue;
                }
                let Some(heights) = Heights::new(&span.net, back) else {
                    continue;
                };
                let knot = if back { span.hi } else { span.lo };
                // `t` is read to its rounding, a part of the span
                let slack = 4.0 * EPS * span.lo.abs().max(span.hi.abs());
                events.retain(|e| {
                    let past = ((e.t - knot).abs() + slack) / (span.hi - span.lo);
                    let inside = span.lo < e.t && e.t < span.hi;
                    !(inside && heights.within(past.min(1.0), off))
                });
            }
        }
    }
    // The interior knots, and those where the curve turns at a kink: the one-sided slopes
    // of `g / H^d` (the slope polynomial's end coefficients) of opposite signs.
    for i in 1..spans.len() {
        let (Some(left), Some(&(_, a)), Some(&(b, _))) =
            (spans.get(i - 1), slopes.get(i - 1), slopes.get(i))
        else {
            continue;
        };
        let t = left.hi;
        let skipped = |k: usize| beyond.get(k).copied().unwrap_or(false);
        if skipped(i - 1) && skipped(i) {
            // Far, between two far spans: it would only part runs that are already parted.
            continue;
        }
        events.push(Event::new(c, target, t, Kind::Probe, tol));
        let curved = |k: usize| !flat.get(k).copied().unwrap_or(true);
        if curved(i - 1) && curved(i) && a * b < 0.0 {
            events.push(Event::new(c, target, t, Kind::Turn, tol));
        }
    }
    for t in [ce.min(), ce.max()] {
        events.push(Event::new(c, target, t, Kind::End, tol));
    }
    // A flat span's ends are on the surface: its gap is proved within `tol`.
    for (span, &f) in spans.iter().zip(&flat) {
        if f {
            for e in events
                .iter_mut()
                .filter(|e| e.t == span.lo || e.t == span.hi)
            {
                e.near = true;
            }
        }
    }
    in_order(&mut events);
    let strips = || {
        let strip = |(span, &near): (&Span, &bool)| {
            let map = Map::Segment {
                lo: span.lo,
                hi: span.hi,
            };
            forms(&span.net).map(|forms| Strip { forms, map, near })
        };
        let ax = &target.axes;
        let mut sharp = cut_to(curve_spans_sharp(n, ax.o, [ax.x, ax.y, ax.z]), ce);
        // As the spans above were, after they were cut to `ce`.
        for span in &mut sharp {
            level(&mut span.net);
        }
        sharp.iter().zip(&flat).map(strip).collect()
    };
    if !target.by_distance() {
        // The interior knots are events (all but those between two spans far off a plane):
        // no stretch runs over one.
        let bends = |t: f64| {
            let span = spans.partition_point(|span| span.hi <= t);
            spans
                .get(span)
                .or_else(|| spans.last())
                .map(|span| span.bends(target))
        };
        let motion = Motion {
            over: [ce.min(), ce.max()],
            pace: &|| None,
            bends: &bends,
        };
        part_strays(
            c,
            target,
            &mut events,
            None,
            &motion,
            strips,
            tol,
            budget,
            stop,
        )?;
    }
    let flats: Vec<(f64, f64)> = spans
        .iter()
        .zip(&flat)
        .filter(|(_, f)| **f)
        .map(|(s, _)| (s.lo, s.hi))
        .collect();
    Ok(Read {
        spans,
        events,
        flats,
    })
}

/// [`super::intersect_curve`]'s reading for a NURBS curve: [`OnSurface::Isolated`] when every
/// event is near, else [`OnSurface::Leaves`] with the points and the overlaps.
#[expect(
    clippy::too_many_arguments,
    reason = "intersect_curve's arguments, taken"
)]
pub(super) fn isolate(
    n: &NurbsCurve<3>,
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    target: &Target,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OnSurface, SurfaceError> {
    let tol = res.zone().mm();
    let Read {
        spans,
        events,
        flats,
    } = read(n, c, ce, s, target, tol, budget, stop)?;
    if events.iter().all(|e| e.near) {
        return Ok(OnSurface::Isolated(clip(
            c,
            &spans,
            target,
            se,
            (ce.min(), ce.max()),
            tol,
        )?));
    }
    let mut hits = Vec::new();
    for run in events.split(|e| !e.near) {
        let (Some(first), Some(last)) = (run.first(), run.last()) else {
            continue;
        };
        if flats.iter().any(|&(a, b)| first.t <= a && b <= last.t) {
            for t in clip(c, &spans, target, se, (first.t, last.t), tol)? {
                hits.push(CurveSurfaceHit::Overlap { t });
            }
        } else if let Some((t, contact)) = classify(run, false) {
            let pole = target.pole_beside(
                c,
                run,
                (t, contact),
                &Beside {
                    placed: &|t| placed(target, &spans, c.point(t), t),
                    place: &|t| (ce.min()..=ce.max()).contains(&t).then_some(t),
                    period: None,
                    stays: &|a, b| {
                        let over = (a.min(b), a.max(b));
                        hull(&spans, over, |_, p| {
                            p.is_some_and(|p| target.at_pole(p, 0.0, tol))
                        })
                    },
                },
                tol,
            );
            let read = pole_first(pole, t, |t| uv_near(target, &spans, c.point(t), t, se, tol))?;
            if let Some((t, uv)) = read {
                hits.push(CurveSurfaceHit::Point {
                    t,
                    uv,
                    point: c.point(t),
                    contact,
                });
            }
            // The run's sign changes, where the end stood for them but they lie farther than `tol`
            // from it: grazing crossings of their own (PF1085, PF9899).
            for r in passed_crossings(c, target, run, t, tol) {
                let at = c.point(r);
                if let Some(uv) = uv_near(target, &spans, at, r, se, tol)? {
                    hits.push(CurveSurfaceHit::Point {
                        t: r,
                        uv,
                        point: at,
                        contact: Contact::Crossing,
                    });
                }
            }
        }
    }
    if closed(n, ce) {
        merge_ends(&mut hits, ce);
    }
    hits.sort_by(|a, b| {
        let key = |h: &CurveSurfaceHit| match h {
            CurveSurfaceHit::Point { uv, .. } => (uv.x, uv.y),
            CurveSurfaceHit::Overlap { .. } => (f64::NEG_INFINITY, f64::NEG_INFINITY),
        };
        let (ka, kb) = (key(a), key(b));
        a.order_t()
            .total_cmp(&b.order_t())
            .then(ka.0.total_cmp(&kb.0))
            .then(ka.1.total_cmp(&kb.1))
    });
    Ok(OnSurface::Leaves(hits))
}

/// The roots of a run whose hit [`classify`] placed at the end `t` of the extent, where they lie
/// farther than `tol` from it: `g` changes sign at each, so the curve passes through the surface
/// there. The end stands for the run no farther than the tolerance (an arc that starts a hair
/// inside a circle meets it at its start); past that the curve crosses the surface at a place of
/// its own, and the caller keeps both (PF1085: a rim edge that starts within reach of a face it
/// grazes and crosses it 3.5e-3 on). So too where the curve turns farther on and comes back, all
/// within the tolerance (PF9899: a crease of two rounds that ends 8e-10 off a third, crosses it
/// 3.5e-5 on, dips 2.2e-9 and leaves it 4e-4 on): the touch is at the end, which says nothing of
/// the crossings.
///
/// Each root is asked beside its neighbours along the curve alone:
/// - a neighbour root within the tolerance makes the two one place, a touch, which the run's own hit
///   stands for; a root farther along is another place, and stays;
/// - an end or a turn next to it no farther from the surface than the rounding of an event's distance
///   ([`distance_rounding`]) says nothing of the side the curve is on there. Elsewhere `g` is monotone
///   from it to the root, so the curve between keeps to one side. Two roots with no turn between them
///   are rounding too.
///
/// The way from the end to the nearest root holds no turn. An end where the curve turns, or a turn
/// between, is a touch of its own, which the end stands for with the root past it: the foot of a rim
/// tangent to a wall 9e-7 off it crosses the wall 3e-3 on, and a cylinder's side edge 7e-11 off its
/// touch 2.8e-5 on (PF1731).
///
/// An end `t` on the surface to rounding is where the curve meets it, and a root farther on is that
/// rounding, not a crossing (PF3516: a round's rim tangent to a plane at its start vertex, 1e5 from the
/// origin, read a root 1.17e-5 on, a hair past the reach, where the rim's height above the plane,
/// 1.1e-11, meets the rounding of its coordinates).
// perf: one point of the curve per root and one per turn or end beside it, in the run's order
fn passed_crossings(c: &Curve, target: &Target, run: &[Event], t: f64, tol: f64) -> Vec<f64> {
    let told = |e: &Event| e.distance > distance_rounding(c, target, e.t);
    if !run
        .iter()
        .any(|e| e.kind == Kind::End && e.t == t && told(e))
    {
        return Vec::new();
    }
    let way = |e: &Event| (e.t - t).abs();
    let nearest = |kind: Kind| {
        let of = run.iter().filter(|e| e.kind == kind).map(way);
        of.fold(f64::INFINITY, f64::min)
    };
    if nearest(Kind::Turn) <= nearest(Kind::Root) {
        return Vec::new();
    }
    let start = c.point(t);
    // a knot's probe says nothing of where the curve turns or crosses
    let run: Vec<&Event> = run.iter().filter(|e| e.kind != Kind::Probe).collect();
    let roots: Vec<(usize, f64, Point3)> = run
        .iter()
        .enumerate()
        .filter(|(_, e)| e.kind == Kind::Root && e.t != t)
        .map(|(i, e)| (i, e.t, c.point(e.t)))
        .collect();
    let mut own = Vec::new();
    for (k, &(i, r, at)) in roots.iter().enumerate() {
        let beside = [k.checked_sub(1), k.checked_add(1)];
        let mut beside = beside.into_iter().flatten().filter_map(|k| roots.get(k));
        let alone = beside.all(|n| n.2.distance(at) > tol);
        let events = [i.checked_sub(1), i.checked_add(1)];
        let mut events = events.into_iter().flatten().filter_map(|i| run.get(i));
        if alone && at.distance(start) > tol && events.all(|e| e.kind != Kind::Root && told(e)) {
            own.push(r);
        }
    }
    own
}

/// On a plane, a bound on the curve's height above it over `ce` and the rounding of an
/// event's distance (as [`super::curve_on_surface`] reads them): the largest height of the
/// spans' Bézier points over `ce` in the plane's axes, each `|Z| + err` over `H - err` (the
/// curve lies in their hull while every `H` is positive; infinite when one is not), and
/// `64 eps` of the largest coordinate. `None` on any other surface.
pub(super) fn plane_height(
    n: &NurbsCurve<3>,
    ce: &Extent1d,
    target: &Target,
) -> Option<(f64, f64)> {
    if !matches!(target.shape, Shape::Plane) {
        return None;
    }
    let mut height = 0.0_f64;
    let mut big = 0.0_f64;
    for span in spans_over(n, ce, target) {
        for &([x, y, z, h], [ex, ey, ez, eh]) in &span.net {
            let w = (h - eh) * (1.0 - 2.0 * EPS);
            if w.is_nan() || w <= 0.0 {
                return Some((f64::INFINITY, 0.0));
            }
            height = height.max(up((z.abs() + ez) / w));
            big = big.max(up((x.abs() + ex) / w)).max(up((y.abs() + ey) / w));
        }
    }
    big = big.max(height);
    Some((height, rounding_of(target, big)))
}

/// The rounding of an event's distance from the surface at a point whose largest coordinate
/// in the target's axes is `big`: `64 eps` of it and of the axes' origin's largest coordinate
/// (the point is rounded in world coordinates before the change of axes).
fn rounding_of(target: &Target, big: f64) -> f64 {
    let o = target.axes.o;
    let o = o.x.abs().max(o.y.abs()).max(o.z.abs());
    64.0 * EPS * (big + o)
}

/// [`rounding_of`] at the curve's point at `t`.
fn distance_rounding(c: &Curve, target: &Target, t: f64) -> f64 {
    let (x, y, z) = target.axes.local(c.point(t));
    rounding_of(target, x.abs().max(y.abs()).max(z.abs()))
}

/// The clip of the whole of `ce` by `se`, as an overlap over every span reads it.
pub(super) fn clip_whole(
    c: &Curve,
    n: &NurbsCurve<3>,
    ce: &Extent1d,
    target: &Target,
    se: &Extent2d,
    tol: f64,
) -> Result<Vec<Extent1d>, SurfaceError> {
    clip(
        c,
        &spans_over(n, ce, target),
        target,
        se,
        (ce.min(), ce.max()),
        tol,
    )
}

/// The spans of `n` over `ce` in the target's axes, each cut to its part of `ce` (the
/// extent may run past the domain, where the end spans continue). Neighbouring spans
/// tell of one geometric point at their knot, within the errors they carry: the later span takes the
/// earlier one's, with the larger error of the two plus their difference. The numbers need not be
/// the same bits, as each span stands on a scale of its own ([`on_scale_of`]).
fn spans_over(n: &NurbsCurve<3>, ce: &Extent1d, target: &Target) -> Vec<Span> {
    let ax = &target.axes;
    cut_to(curve_spans(n, ax.o, [ax.x, ax.y, ax.z]), ce)
}

/// Neighbouring spans of a curve in the target's axes, over `ce`: [`spans_over`].
fn cut_to(mut all: Vec<(f64, f64, Vec<Hb>)>, ce: &Extent1d) -> Vec<Span> {
    for i in 1..all.len() {
        let prev = all.get(i - 1).and_then(|(_, _, net)| net.last().copied());
        if let (Some(p), Some((_, _, net))) = (prev, all.get_mut(i))
            && let Some(first) = net.first_mut()
        {
            let p = on_scale_of(p, first);
            let mut e = [0.0; 4];
            for (k, slot) in e.iter_mut().enumerate() {
                let (a, b) = (p.0.get(k).copied(), first.0.get(k).copied());
                let (ea, eb) = (p.1.get(k).copied(), first.1.get(k).copied());
                if let (Some(a), Some(b), Some(ea), Some(eb)) = (a, b, ea, eb) {
                    *slot = up(ea.max(eb) + (a - b).abs());
                }
            }
            *first = (p.0, e);
        }
    }
    let count = all.len();
    let (lo, hi) = (ce.min(), ce.max());
    let mut out = Vec::with_capacity(count);
    for (i, (a, b, net)) in all.into_iter().enumerate() {
        let from = if i == 0 { lo } else { lo.max(a) };
        let to = if i + 1 == count { hi } else { hi.min(b) };
        if from >= to && count > 1 {
            continue;
        }
        let (s0, s1) = ((from - a) / (b - a), (to - a) / (b - a));
        let net = if s0 == 0.0 && s1 == 1.0 {
            net
        } else {
            restrict(&net, s0, s1)
        };
        out.push(Span {
            lo: from,
            hi: to,
            net,
        });
    }
    out
}

/// The homogeneous point `p`, the same as `q` but for rounding and the power of two each one's span
/// was scaled by, on the scale of `q`.
fn on_scale_of(p: Hb, q: &Hb) -> Hb {
    // The ratio is a power of two but for rounding, both scales being one: the exponent of half as
    // much again is that power's. Not the nearest power of any ratio.
    let ratio = 1.5 * (q.0[3] / p.0[3]);
    let by = f64::from_bits(ratio.to_bits() & (0x7ff << 52));
    if by == 1.0 || !(ratio.is_normal() && ratio > 0.0) {
        return p;
    }
    (p.0.map(|x| x * by), p.1.map(|e| up(e * by)))
}

/// The Bézier points of the same polynomial over `[s0, s1]` (anywhere on the line): each
/// the blossom at `s0` repeated `p - k` times and `s1` `k` times. A step `(1 - x) a + x b`
/// grows the carried error by `|1 - x| + |x|` (one inside `[0, 1]`) and adds three roundings
/// of the size it reaches.
pub(super) fn restrict(net: &[Hb], s0: f64, s1: f64) -> Vec<Hb> {
    let p = net.len().saturating_sub(1);
    (0..=p)
        .map(|k| blossom(net, |r| if r <= p - k { s0 } else { s1 }))
        .collect()
}

/// The blossom of a net at the parameters `at(1), .., at(p)`, its rounding carried.
pub(super) fn blossom(net: &[Hb], at: impl Fn(usize) -> f64) -> Hb {
    let p = net.len().saturating_sub(1);
    let mut d = net.to_vec();
    for r in 1..=p {
        let x = at(r);
        let grow = (1.0 - x).abs() + x.abs();
        for i in 0..=p - r {
            let (Some(a), Some(b)) = (d.get(i).copied(), d.get(i + 1).copied()) else {
                continue;
            };
            let mut out = ([0.0; 4], [0.0; 4]);
            for j in 0..4 {
                let (va, vb) = (a.0.get(j).copied(), b.0.get(j).copied());
                let (ea, eb) = (a.1.get(j).copied(), b.1.get(j).copied());
                if let (Some(va), Some(vb), Some(ea), Some(eb)) = (va, vb, ea, eb)
                    && let (Some(v), Some(e)) = (out.0.get_mut(j), out.1.get_mut(j))
                {
                    *v = (1.0 - x) * va + x * vb;
                    let size = grow * va.abs().max(vb.abs());
                    *e = up(grow * ea.max(eb) + 3.0 * EPS * size);
                }
            }
            if let Some(slot) = d.get_mut(i) {
                *slot = out;
            }
        }
    }
    d.first().copied().unwrap_or(([f64::NAN; 4], [f64::NAN; 4]))
}

/// A span's Bézier points, each with its weight.
pub(super) type Poles = Vec<(Point3, f64)>;

/// The Bézier points of the span on the `side` of `t`, each with its weight, and the knots the
/// span runs between.
pub(super) fn poles_beside(n: &NurbsCurve<3>, t: f64, side: Approach) -> Option<(f64, f64, Poles)> {
    let i = n.knot_vector().span(t, side).ok()?;
    let p = n.degree();
    let first = i.checked_sub(p)?;
    let knots = n.knots();
    let (a, b) = (*knots.get(i)?, *knots.get(i + 1)?);
    // perf: a span that shares no knot has its own poles, the curve's.
    let own = knots.get(first + 1..=i)?.iter().all(|k| *k == a)
        && knots.get(i + 1..=i + p)?.iter().all(|k| *k == b);
    let poles = if own {
        let weights = n.weights().and_then(|w| w.get(first..=i));
        let weight = |k: usize| weights.and_then(|w| w.get(k)).copied().unwrap_or(1.0);
        let points = n.points().get(first..=i)?.iter().enumerate();
        points
            .map(|(k, &[x, y, z])| (Point3::new(x, y, z), weight(k)))
            .collect()
    } else {
        let world = [Vec3::X, Vec3::Y, Vec3::Z];
        let (_, _, net) = curve_spans_at(n, i..=i, Point3::new(0.0, 0.0, 0.0), world).pop()?;
        net.iter()
            .map(|([x, y, z, h], _)| (Point3::new(x / h, y / h, z / h), *h))
            .collect()
    };
    Some((a, b, poles))
}

/// The largest coordinates of what gives a span's point `c`: the ends of its chord, each by its
/// share, so that a line says the same at any degree; and how far its poles stand off the chord.
pub(super) fn size_of(poles: &[(Point3, f64)], c: Point3) -> Vec3 {
    let abs = |v: Vec3| Vec3::new(v.x.abs(), v.y.abs(), v.z.abs());
    let place = |p: Point3| Vec3::new(p.x, p.y, p.z);
    let (Some(&(a, _)), Some(&(b, _))) = (poles.first(), poles.last()) else {
        return Vec3::default();
    };
    let chord = b - a;
    let share = |p: Point3| {
        let u = (p - a).dot(chord) / chord.length_squared();
        if u.is_finite() { u } else { 0.0 }
    };
    let u = share(c);
    let mut bend: Vec3 = Vec3::default();
    for &(p, _) in poles {
        let off = abs(p - a - chord * share(p));
        bend = Vec3::new(bend.x.max(off.x), bend.y.max(off.y), bend.z.max(off.z));
    }
    abs(place(a)) * (1.0 - u).abs() + abs(place(b)) * u.abs() + bend
}

/// [`size_of`] the curve's point `c` at `t` of `ce`, of the spans beside it, and what the rounding
/// of `t` itself moves the point by.
pub(super) fn size_at(n: &NurbsCurve<3>, ce: &Extent1d, t: f64, c: Point3) -> Vec3 {
    let sides = if t <= ce.min() {
        [Some(Approach::Above), None]
    } else if t >= ce.max() {
        [Some(Approach::Below), None]
    } else {
        [Some(Approach::Below), Some(Approach::Above)]
    };
    let mut size: Vec3 = Vec3::default();
    for side in sides.into_iter().flatten() {
        let Some((a, b, poles)) = poles_beside(n, t, side) else {
            continue;
        };
        // The derivative at `c` is `p / w(t)` times the sum of `w (P - c)`'s steps, each by its
        // share; a step's size for each keeps a cancellation in it from hiding its rounding.
        let u = ((t - a) / (b - a)).clamp(0.0, 1.0);
        let shares = |mut d: Vec<Vec3>| {
            while d.len() > 1 {
                d = d
                    .iter()
                    .zip(d.iter().skip(1))
                    .map(|(p, q)| *p * (1.0 - u) + *q * u)
                    .collect();
            }
            d.first().copied().unwrap_or_default()
        };
        let steps = poles
            .iter()
            .zip(poles.iter().skip(1))
            .map(|(&(p, v), &(q, w))| {
                let d = (q - c) * w - (p - c) * v;
                Vec3::new(d.x.abs(), d.y.abs(), d.z.abs())
            })
            .collect();
        let weight = shares(poles.iter().map(|&(_, w)| Vec3::new(w, 0.0, 0.0)).collect()).x;
        let speed = shares(steps) * (n.degree() as f64 / (weight * (b - a)));
        let here = size_of(&poles, c) + speed * t.abs();
        size = Vec3::new(size.x.max(here.x), size.y.max(here.y), size.z.max(here.z));
    }
    size
}

/// The four forms `(X, Y, Z, H)` of a span, each its largest coefficient error.
fn forms(net: &[Hb]) -> Result<[Bounded; 4], SurfaceError> {
    let p = net.len().saturating_sub(1);
    let form = |k: usize| -> Result<Bounded, SurfaceError> {
        let c = net
            .iter()
            .map(|(h, _)| h.get(k).copied().unwrap_or(f64::NAN))
            .collect();
        let err = net.iter().fold(0.0_f64, |m, (_, e)| {
            m.max(e.get(k).copied().unwrap_or(f64::NAN))
        });
        defect(Bernstein2::new(p, 0, c)).map(|f| Bounded { f, err })
    };
    Ok([form(0)?, form(1)?, form(2)?, form(3)?])
}

/// The kind's implicit form on the span, homogeneous (as [`Target::equation`]).
fn equation(
    shape: Shape,
    x: &Bounded,
    y: &Bounded,
    z: &Bounded,
    h: &Bounded,
) -> Result<Bounded, SurfaceError> {
    let sq = |a: &Bounded| defect(a.mul(a));
    if matches!(shape, Shape::Plane) {
        return Ok(z.clone());
    }
    let rad2 = defect(sq(x)?.add(&sq(y)?))?;
    let h2 = sq(h)?;
    match shape {
        Shape::Plane => Ok(z.clone()),
        Shape::Cylinder { r, .. } => defect(rad2.add_scaled(&h2, -(r * r))),
        Shape::Cone { r, k, .. } => {
            let w = defect(h.scale(r).add(&z.scale(k)))?;
            defect(rad2.sub(&sq(&w)?))
        }
        Shape::Sphere { r } => defect(defect(rad2.add(&sq(z)?))?.add_scaled(&h2, -(r * r))),
        Shape::Torus { big, small } => {
            let q = (big - small) * (big + small);
            let s = defect(defect(rad2.add(&sq(z)?))?.add_scaled(&h2, q))?;
            let b = defect(h2.mul(&rad2))?;
            defect(sq(&s)?.add_scaled(&b, -(4.0 * big * big)))
        }
        Shape::Hyperboloid { r, c, .. } => {
            defect(defect(rad2.add_scaled(&h2, -(r * r)))?.add_scaled(&sq(z)?, -(c * c)))
        }
        Shape::Oblique { r, a, b, .. } => {
            let sx = defect(x.add_scaled(z, -a))?;
            let sy = defect(y.add_scaled(z, -b))?;
            defect(defect(sq(&sx)?.add(&sq(&sy)?))?.add_scaled(&h2, -(r * r)))
        }
    }
}

/// The least weight a curve is read with, `2^-900`: a product with it keeps every figure.
const FAINT: f64 = f64::from_bits(123 << 52);

/// Whether the weights of a span, scaled by [`level`], are in range and near enough to each other that
/// no product of them in the forms underflows: the largest [`ordinary`], none under `2^-200` or less than
/// `2^-200` of it. A weight of zero or less is left to the forms.
fn even(net: &[Hb]) -> bool {
    const LEAST: f64 = f64::from_bits(823 << 52);
    let most = net.iter().fold(0.0_f64, |m, (p, _)| m.max(p[3]));
    let least = LEAST * most.max(1.0);
    ordinary(most) && net.iter().all(|(p, _)| !(p[3] > 0.0 && p[3] < least))
}

/// Whether a span lies wholly beyond `m` of the plane `Z = 0`, on one side: every Bézier
/// point's `Z` beyond `m H` by its error bound, with every `H` positive. The curve is then in
/// their hull (on a rational span, its point is `sum B_i Z_i / sum B_i H_i`, every term past
/// `m`), so the span holds no root, no near event and no overlap, and every event it would
/// give is far: [`isolate`] reads it as one far stretch without building its equation. `m`
/// is twice the tolerance, so the curve's own point at the span's ends (rounded apart from
/// the Bézier ends by far less) is far too.
fn beyond_plane(net: &[Hb], m: f64) -> bool {
    let side = |sign: f64| {
        net.iter()
            .all(|&([_, _, z, h], [_, _, ez, eh])| h - eh > 0.0 && sign * z - ez > m * (h + eh))
    };
    side(1.0) || side(-1.0)
}

/// Whether a span lies in the target plane to `off`, the rounding of the two: every Bézier
/// height within it. No for any other surface (no `off`).
///
/// PF7486: a spline wall flush over a span and turned with the plane stood 2e-15 to each side of
/// it there, was read as crossing it once inside the span, and the pieces took two answers.
fn in_plane(net: &[Hb], off: Option<f64>) -> bool {
    off.is_some_and(|off| Heights::new(net, false).is_some_and(|h| h.within(1.0, off)))
}

/// Whether every coefficient of `f` is within its error bound of zero: the exact form may
/// be zero.
fn zero_within(f: &Bounded) -> bool {
    f.f.coefficients().iter().all(|c| c.abs() <= f.err)
}

/// Whether the equation's own coefficients prove a span within `tol` of a cylinder or sphere
/// of radius `r`, with no search (88 PF761).
///
/// At a point at distance `d` from the axis line or the centre, `g / H^2 = d^2 - r^2 =
/// (d - r)(d + r)`. A Bernstein form lies in the hull of its coefficients on `[0, 1]`, so
/// `|g| <= m H^2` there when it holds coefficient by coefficient, each with its error
/// outward and every one of `H^2` positive ([`max_ratio`]; no bound otherwise). Then
/// `d^2 >= r^2 - m` and `|d - r| <= m / (r + sqrt(r^2 - m))`. Added to it: the rounding of
/// `r^2` and of the frame's axes, `16 eps` of the span's reach and `r`. A span cut by the
/// extent has the net of the part it is read over ([`restrict`], its error carried), so its
/// `[0, 1]` is that part; its ends' rounding moves them by a few `eps` of the span, within
/// the factor on `m`.
///
/// `false` decides nothing: the certified gap does ([`prove_flat`]), by halving the span
/// until an interval's width is under `tol`, which on a large radius is very many pieces.
fn flat_within(
    shape: Shape,
    g: &Bounded,
    h: &Bounded,
    net: &[Hb],
    tol: f64,
) -> Result<bool, SurfaceError> {
    let (Shape::Cylinder { r, .. } | Shape::Sphere { r }) = shape else {
        return Ok(false);
    };
    let Some(m) = max_ratio(g, &defect(h.mul(h))?) else {
        return Ok(false);
    };
    let m = up(m * (1.0 + 64.0 * EPS));
    let mut reach = 0.0_f64;
    for ([x, y, z, h], e) in net {
        let low = (h - e[3]) * (1.0 - 2.0 * EPS);
        if low.is_nan() || low <= 0.0 {
            return Ok(false);
        }
        reach = reach.max(up((x.abs() + y.abs() + z.abs() + e[0] + e[1] + e[2]) / low));
    }
    let foot = (r * r * (1.0 - 4.0 * EPS) - m).max(0.0).sqrt() * (1.0 - 2.0 * EPS);
    let gap = up(m / (r + foot) * (1.0 + 4.0 * EPS)) + 16.0 * EPS * (reach + r);
    Ok(up(gap) <= tol)
}

/// A span whose equation is zero within its bound: lies on the surface within `tol` by the
/// certified gap, or is undecided at its middle.
fn prove_flat(
    c: &Curve,
    span: &Span,
    s: &Surface,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), SurfaceError> {
    let mid = 0.5 * (span.lo + span.hi);
    let Some(over) = Extent1d::new(span.lo, span.hi) else {
        return Ok(());
    };
    match curve_surface_gap(c, &over, s, Aim::Against(tol), budget, stop) {
        Ok(b) if b.exceeds(tol) == Some(false) => Ok(()),
        Err(GapError::Undecided {
            why: Short::Exhausted(x),
            ..
        }) => Err(SurfaceError::Exhausted(x)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(SurfaceError::Stopped),
        Ok(_) | Err(_) => Err(SurfaceError::Undecided { t: mid }),
    }
}

/// Certifies that `g` keeps one sign between each two neighbouring far events of the span
/// that are not roots (a root of the cone's far nappe is one): its coefficients there all
/// beyond their bound, the piece halved up to [`FAR_DEPTH`] times. Sorts `mine` by `u`.
fn certify_far(
    c: &Curve,
    target: &Target,
    span: &Span,
    g: &Bounded,
    mine: &mut [(f64, Event)],
    tol: f64,
) -> Result<(), SurfaceError> {
    if signed(g) {
        mine.sort_by(|a, b| a.0.total_cmp(&b.0));
        return Ok(());
    }
    let end = |u: f64| (u, Event::new(c, target, span.t(u), Kind::Probe, tol));
    mine.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut marks: Vec<(f64, bool)> = Vec::with_capacity(mine.len() + 2);
    let far = |e: &Event| !e.near && e.kind != Kind::Root;
    let (u0, e0) = end(0.0);
    marks.push((u0, far(&e0)));
    marks.extend(mine.iter().map(|(u, e)| (*u, far(e))));
    let (u1, e1) = end(1.0);
    marks.push((u1, far(&e1)));
    for w in marks.windows(2) {
        let &[(a, fa), (b, fb)] = w else { continue };
        if fa && fb && b > a && !signed_on(g, a, b, FAR_DEPTH) {
            return Err(SurfaceError::Undecided {
                t: span.t(0.5 * (a + b)),
            });
        }
    }
    Ok(())
}

/// Whether `f`'s coefficients all lie beyond its bound on one side of zero: `f` has that
/// sign throughout.
fn signed(f: &Bounded) -> bool {
    let k = f.f.coefficients();
    k.iter().all(|c| *c > f.err) || k.iter().all(|c| *c < -f.err)
}

/// [`signed`] on `[a, b]` of `f`'s `[0, 1]`, halving up to `depth` times: the restriction's
/// rounding is two de Casteljau splits within `gamma(2n + 4)` of the largest coefficient.
fn signed_on(f: &Bounded, a: f64, b: f64, depth: u32) -> bool {
    let n = f.f.degrees().0;
    let add = 2.0 * gamma(2 * n + 4) * (f.f.max_abs_coefficient() + f.err);
    let piece = Bounded {
        f: f.f.restrict(a, b, 0.0, 1.0),
        err: up(f.err + add),
    };
    if signed(&piece) {
        return true;
    }
    if depth == 0 {
        return false;
    }
    let m = 0.5 * (a + b);
    signed_on(f, a, m, depth - 1) && signed_on(f, m, b, depth - 1)
}

/// A root `t` refined on the surface's own equation at the curve's point, as the analytic
/// arms' polish: Newton steps kept only while each lowers `|f|`, moves `t` by less than a
/// millionth of the span and stays in it.
fn polish(c: &Curve, target: &Target, span: &Span, mut t: f64) -> f64 {
    let reach = 1e-6 * (span.hi - span.lo);
    let local = |t: f64| {
        let j = c.jet::<1>(t, Approach::Above);
        let ax = &target.axes;
        let d = j.d.first().copied().unwrap_or_default();
        let (x, y, z) = ax.local(j.point);
        ([x, y, z], [d.dot(ax.x), d.dot(ax.y), d.dot(ax.z)])
    };
    let (l, mut d) = local(t);
    let (mut f, mut grad) = target.implicit(l);
    for _ in 0..3 {
        let slope = grad[0] * d[0] + grad[1] * d[1] + grad[2] * d[2];
        let step = f / slope;
        if !step.is_finite() || step.abs() > reach || step == 0.0 {
            break;
        }
        let next = t - step;
        if !(span.lo..=span.hi).contains(&next) {
            break;
        }
        let (l, d2) = local(next);
        let (g, grad2) = target.implicit(l);
        if g.abs() >= f.abs() {
            break;
        }
        (t, f, grad, d) = (next, g, grad2, d2);
    }
    t
}

/// Whether the curve is closed over `ce`: its ends the same point and `ce` its domain.
fn closed(n: &NurbsCurve<3>, ce: &Extent1d) -> bool {
    let dom = n.domain();
    if ce.min() != dom.min() || ce.max() != dom.max() {
        return false;
    }
    let (Some(a), Some(b)) = (n.points().first(), n.points().last()) else {
        return false;
    };
    a == b
}

/// On a closed curve, a point hit at each end of the extent is one place: the low one is
/// kept, tangent when either is.
fn merge_ends(hits: &mut Vec<CurveSurfaceHit>, ce: &Extent1d) {
    let at =
        |h: &CurveSurfaceHit, t0: f64| matches!(h, CurveSurfaceHit::Point { t, .. } if *t == t0);
    let lo = hits.iter().position(|h| at(h, ce.min()));
    let hi = hits.iter().position(|h| at(h, ce.max()));
    if let (Some(i), Some(j)) = (lo, hi)
        && i != j
    {
        let tangent = hits.get(j).is_some_and(|h| {
            matches!(
                h,
                CurveSurfaceHit::Point {
                    contact: Contact::Tangent,
                    ..
                }
            )
        });
        if tangent && let Some(CurveSurfaceHit::Point { contact, .. }) = hits.get_mut(i) {
            *contact = Contact::Tangent;
        }
        hits.remove(j);
    }
}

/// The curve's point `p` at `t` in the target's axes, each coordinate with a bound of its error:
/// its own rounding goes with its place in the model, the size of its span's Bezier points and how
/// finely `t` is told on it.
fn placed(target: &Target, spans: &[Span], p: Point3, t: f64) -> ([f64; 3], [f64; 3]) {
    let (l, err) = target.axes.local_within(p);
    let span = spans.partition_point(|span| span.hi < t);
    let reach = spans.get(span).map_or(0.0, |span| {
        let points =
            || (span.net.iter()).map(|([x, y, z, h], _)| (Vec3::new(x / h, y / h, z / h), *h));
        let first = points().next().map_or(Vec3::new(0.0, 0.0, 0.0), |(p, _)| p);
        let (mut most, mut spread) = (0.0_f64, 0.0_f64);
        let (mut light, mut heavy) = (f64::INFINITY, 0.0_f64);
        for (p, h) in points() {
            most = most.max(p.length());
            spread = spread.max((p - first).length());
            (light, heavy) = (light.min(h), heavy.max(h));
        }
        // No less than the speed in the span's own parameter, which `t` tells within two ulps of
        // the larger end.
        let weights = heavy / light;
        #[expect(clippy::cast_precision_loss, reason = "a degree")]
        let speed = 2.0 * span.net.len() as f64 * weights * weights * spread;
        let told = 2.0 * EPS * span.lo.abs().max(span.hi.abs()) / (span.hi - span.lo);
        8.0 * EPS * most + speed * told
    });
    let own = ROUNDING * (p.x.abs() + p.y.abs() + p.z.abs()) + reach;
    (l, err.map(|e| e + own))
}

/// [`Target::uv_near`] of the curve's point `p` at `t`.
fn uv_near(
    target: &Target,
    spans: &[Span],
    p: Point3,
    t: f64,
    se: &Extent2d,
    tol: f64,
) -> Result<Option<Point2>, SurfaceError> {
    let placed = || placed(target, spans, p, t);
    target
        .uv_near(p, &placed, se, tol, tol)
        .map_err(|Unresolved| SurfaceError::Undecided { t })
}

/// The pieces of `[a, b]` whose uv lies in `se`, sorted by `t` (as the analytic clip): cut
/// where the curve meets the planes that hold `se`'s sides, each piece kept when its
/// middle's uv is in `se`, neighbours inside merged, a piece of no length dropped. A side
/// whose plane the curve's spans over `[a, b]` stay within `tol` of (every control point's
/// height, which bounds the span's) is not a cut, as in the analytic clip: the curve runs
/// along it, and is in `se` across it ([`Target::in_along`]).
fn clip(
    c: &Curve,
    spans: &[Span],
    target: &Target,
    se: &Extent2d,
    (a, b): (f64, f64),
    tol: f64,
) -> Result<Vec<Extent1d>, SurfaceError> {
    let mut cuts = vec![a, b];
    let over: Vec<&Span> = spans.iter().filter(|s| s.hi > a && s.lo < b).collect();
    let height = |h: &[f64; 4], side: &SidePlane| {
        let n = side.normal;
        n[0] * h[0] + n[1] * h[1] + n[2] * h[2] - side.offset * h[3]
    };
    let mut along: Vec<SidePlane> = Vec::new();
    for side in target.sides(se) {
        let runs_along = side.inward.is_some()
            && !over.is_empty()
            && over.iter().all(|span| {
                span.net
                    .iter()
                    .all(|(h, _)| h[3] > 0.0 && (height(h, &side) / h[3]).abs() <= tol)
            });
        if runs_along {
            along.push(side);
            continue;
        }
        for span in &over {
            let k: Vec<f64> = span.net.iter().map(|(h, _)| height(h, &side)).collect();
            for u in bernstein_roots(&k, 0.0, 1.0, RootLimits::DEFAULT).places {
                let t = span.t(u);
                if t > a && t < b {
                    cuts.push(t);
                }
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut pieces: Vec<(f64, f64)> = Vec::new();
    for w in cuts.windows(2) {
        let &[x, y] = w else { continue };
        let t = 0.5 * (x + y);
        let mid = c.point(t);
        let inside = if !along.is_empty() {
            target.in_along(mid, se, &along, tol)
        } else if matches!(target.shape, Shape::Hyperboloid { .. }) && target.has_angle_side(se) {
            let placed = || placed(target, spans, mid, t);
            let over = |side: &OffSide| off_ruling(&over, target, se, (x, y), side);
            target
                .uv_near_over(mid, &placed, &over, se, 0.0, tol)
                .map_err(|Unresolved| SurfaceError::Undecided { t })?
                .is_some()
        } else {
            target.uv_in(mid, se).is_some()
        };
        if !inside {
            continue;
        }
        match pieces.last_mut() {
            Some(last) if last.1 == x => last.1 = y,
            _ => pieces.push((x, y)),
        }
    }
    Ok(pieces
        .into_iter()
        .filter_map(|(x, y)| Extent1d::new(x, y))
        .collect())
}

/// The least and the most distance from a hyperboloid's angle side over the curve's piece `[x, y]`,
/// whose middle is past that side. The side is a stretch of a line, so no point is farther from it
/// than the farthest of the Bezier points over the piece. Infinite where an end is past the side by
/// more than the rounding, as [`super::Path::off_side`] has it.
fn off_ruling(
    spans: &[&Span],
    target: &Target,
    se: &Extent2d,
    (x, y): (f64, f64),
    side: &OffSide,
) -> [f64; 2] {
    let (mut far, mut past) = (side.at, false);
    let within = hull(spans.iter().copied(), (x, y), |end, p| {
        let Some((l, err)) = p else {
            return false;
        };
        let rounding = side.rounding.max(target.place_error(l, err));
        if end && matches!(target.angle_side(l, se, rounding), Some(Turned::Past)) {
            past = true;
            return false;
        }
        let (at, error) = target.away((l, err), target.on_side(l, side.to, se));
        far = far.max(at + error);
        true
    });
    match (within, past) {
        (true, _) => [0.0, far],
        (false, true) => [f64::INFINITY, f64::INFINITY],
        (false, false) => [0.0, f64::INFINITY],
    }
}

/// Whether `each` holds for every Bezier point of the curve's piece `[x, y]`, in the order of the
/// spans: the curve lies in their hull. It is given whether the point is an end of the piece and the
/// point in the axes with its errors, `None` where its weight may be nothing.
fn hull<'a>(
    spans: impl IntoIterator<Item = &'a Span>,
    (x, y): (f64, f64),
    mut each: impl FnMut(bool, Option<([f64; 3], [f64; 3])>) -> bool,
) -> bool {
    let over = |span: &&Span| span.hi > x && span.lo < y;
    spans.into_iter().filter(over).all(|span| {
        let u = |t: f64| ((t - span.lo) / (span.hi - span.lo)).clamp(0.0, 1.0);
        let (from, to) = (u(x), u(y));
        let last = span.net.len().saturating_sub(1);
        (0..=last).all(|i| {
            let (h, e) = blossom(&span.net, |r| if r <= i { to } else { from });
            let [px, py, pz, w] = h;
            let [ex, ey, ez, ew] = e;
            let end = (i == 0 && span.lo <= x) || (i == last && span.hi >= y);
            if w <= ew {
                return each(end, None);
            }
            let (l, sure) = ([px / w, py / w, pz / w], w - ew);
            let err = [(px, ex), (py, ey), (pz, ez)]
                .map(|(p, e)| (e + ew * (p / w).abs()) / sure + EPS * (p / w).abs());
            each(end, Some((l, err)))
        })
    })
}

fn defect<T, E>(r: Result<T, E>) -> Result<T, SurfaceError> {
    r.map_err(|_| SurfaceError::Defect { reason: DEFECT })
}

#[cfg(test)]
mod tests;
