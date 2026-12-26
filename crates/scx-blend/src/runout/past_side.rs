// Written for solidcorex. Apache-2.0.
//! The pin's End refused where its rail runs past its side edge (`end.rs`'s
//! `radius_reaching_side_edge_end`, `ball_touching_on`, `max_ball_over_side_edge`).
//!
//! At a run-out vertex `v`, rail `k` on support `F` that crosses no point of its support's
//! edge `e_k = F ∩ end face` ([`super::Missed::NoCrossing`], or a crossing past the edge's
//! far end) runs past `e_k`'s far end `P` onto the faces beyond. The pin refuses that End
//! naming the radius whose rail still reaches `P`: the ball touching `F` at `P` and the
//! other support `G` (`G`'s surface continued as itself), the root of
//! `dist(P + ρ m_F, G) − ρ` on `(0, r]`, `m_F` `F`'s normal toward the ball and `r` the
//! round's radius at the vertex. Where `P` lies on `G` (the side edge starts and ends on
//! `G`), that ball is 0 at both ends of `e_k` and rises between: the rail misses `e_k`
//! altogether where every ball along it stays below `r`, and the largest of them, less the
//! fit margin, is the radius whose rail still reaches it.
//!
//! A chamfer held from the edge at every station (row `PF1992`, rulings D59, D70 = B)
//! rolls no ball. The distance on `F` of the one whose rail passes through a point `P` of `F` is the length
//! along `F`'s section from the edge to `P` ([`scx_surface::Blend::held_to`]), so each search
//! here reads that length in the ball's place ([`HeldPair`]), against the distance asked, and
//! names a distance; of two distances the larger, both kept in their ratio. The pin names the ball's radius scaled at the edge's middle, its own law's.

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Side;

use super::Missed;
use crate::PlanError;
use crate::plan::Character;
use crate::{Bend, Run};

/// Samples along a side edge whose far end lies back on `G` in the search for the largest
/// ball over it (the pin's `SIDE_EDGE_BALL_SAMPLES`).
const SIDE_EDGE_BALL_SAMPLES: u32 = 48;

/// Golden-section steps for that largest ball (the pin's bound in
/// `max_ball_over_side_edge`).
const BALL_STEPS: usize = 200;

/// Bisection steps for one ball's radius (the pin's bound in `ball_touching_on`).
const RADIUS_STEPS: usize = 100;

/// How many of the blended edge's tolerances the largest ball over a side edge keeps short
/// of its bound (the pin's `FitMargin` in `max_ball_over_side_edge`).
const FIT_MARGIN: f64 = 1000.0;

/// What a fit keeps short of its bound: the pin's margin ([`FIT_MARGIN`] of the blended edge's
/// tolerance `tol`) for a ball, ten of the body's zone for a held chamfer, whose distance is the
/// length to the bound itself. At the bound an edge of the end face or a side runs out; one zone
/// short of it that edge can be shorter than a zone, which no body may hold (6.3e-6 mm was
/// left of a plate's arc), and the size named would not build.
pub(super) fn fit_margin(held: bool, tol: f64, zone: f64) -> f64 {
    if held { 10.0 * zone } else { FIT_MARGIN * tol }
}

/// The ball touching support `F` at a point and the other support `G`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Ball {
    /// The point lies on `G` (the ball is empty).
    pub(super) on_g: bool,
    /// The ball is smaller than the round's.
    pub(super) within: bool,
    /// Its radius: 0 on `G`, the round's where not within.
    pub(super) rho: f64,
}

/// The chamfer held from the edge a search reads its distances for, in the ball's place.
#[derive(Clone, Copy)]
pub(super) struct HeldPair<'a> {
    run: &'a Run,
    /// Which of its rails lies on `F`.
    rail: usize,
    /// The distance asked on `F`.
    pub(super) asked: f64,
    /// The size's scale, the larger distance.
    scale: f64,
}

impl<'a> HeldPair<'a> {
    /// `run`'s, rail `rail` on `F`; `None` for a run that rolls a ball.
    pub(super) fn of(run: &'a Run, rail: usize) -> Option<Self> {
        let at = run.held_at()?;
        let asked = *at.distances.get(rail)?;
        Some(Self {
            run,
            rail,
            asked,
            scale: at.scale,
        })
    }

    /// The size whose distance on `F` is `d`, its distances kept in their ratio.
    pub(super) fn named(self, d: f64) -> f64 {
        d * (self.scale / self.asked)
    }
}

/// The surfaces of the ball search: `F`'s (with the side the ball lies on), `G`'s and
/// the round's radius, a held chamfer's distance ([`Pair::held`]).
pub(super) struct Pair<'a> {
    pub(super) f: &'a Surface,
    pub(super) side: Side,
    pub(super) g: &'a Surface,
    pub(super) radius: f64,
    pub(super) on_g_tol: f64,
    /// Where the blend is a chamfer held from the edge: its sizes are its distances on `F`.
    pub(super) held: Option<HeldPair<'a>>,
}

impl Pair<'_> {
    /// The pin's `ball_touching_on`: the ball touching `F` at `p` and `G`; of a held chamfer
    /// the distance whose foot on `F` is `p`.
    pub(super) fn ball(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Ball>, Missed> {
        let foot = foot_on(self.f, p, budget, stop)?;
        if let Some(HeldPair { run, rail, .. }) = self.held {
            let (_, q) = foot_on(self.g, p, budget, stop)?;
            if (p - q).length() <= self.on_g_tol {
                return Ok(Some(Ball {
                    on_g: true,
                    within: false,
                    rho: 0.0,
                }));
            }
            let length = run
                .blend()
                .held_to(rail, p, foot.0, run.reach(), on_to(run, p));
            return Ok(length.map(|d| Ball {
                on_g: false,
                within: d < self.radius,
                rho: d.min(self.radius),
            }));
        }
        let Some(n) = self.f.normal(foot.0, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let m = Vec3::from(n) * self.side.sign();
        let gap = |rho: f64, budget: &mut Budget| -> Result<Option<f64>, Missed> {
            let c = p + m * rho;
            let (_, q) = foot_on(self.g, c, budget, stop)?;
            Ok(Some((c - q).length() - rho))
        };
        let (Some(at_lo), Some(at_hi)) = (gap(0.0, budget)?, gap(self.radius, budget)?) else {
            return Ok(None);
        };
        let on_g = at_lo <= self.on_g_tol;
        let within = at_hi < 0.0;
        if on_g || !within {
            let rho = if on_g { 0.0 } else { self.radius };
            return Ok(Some(Ball { on_g, within, rho }));
        }
        let (mut lo, mut hi) = (0.0, self.radius);
        for _ in 0..RADIUS_STEPS {
            if hi - lo <= EFF_ZERO * (1.0 + self.radius) {
                break;
            }
            let mid = 0.5 * (lo + hi);
            let Some(x) = gap(mid, budget)? else {
                return Ok(None);
            };
            if x > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        // the end found short of `G`: this radius is named as one that fits, so it is not to lie
        // past the reach by half the last step, as the middle may
        Ok(Some(Ball {
            on_g,
            within,
            rho: lo,
        }))
    }
}

/// How far before and after the run's own reach the station of the chamfer that ends at `p` may be, in
/// the spine's parameter: past each end as far as `p` is from it. A chamfer runs on past its edge's end to the end face, a
/// slot's wall 48 degrees round a boss's rim (case 1.001 of `a_sloped_boss_chamfer_..`). The station
/// nearest `p` is no farther from `p` than the end is, so its chord from the end is at most twice that
/// distance, and the arc over it, of half a turn at most, pi times it.
fn on_to(run: &Run, p: Point3) -> [f64; 2] {
    let spine = run.blend().spine();
    let past = |t: f64| {
        let j = spine.jet::<1>(t, Approach::Above);
        let [speed] = j.d;
        let room = std::f64::consts::PI * (p - j.point).length() / speed.length();
        if room.is_finite() { room } else { 0.0 }
    };
    run.reach().map(past)
}

/// The foot of `p` on `s` continued as itself (no domain), with its point. An inversion
/// that fails is [`Missed::Unread`], never a point off the surface.
pub(super) fn foot_on(
    s: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(scx_num::vector2d::Point2, Point3), Missed> {
    match s.invert(p, None, None, budget, stop) {
        Ok(i) => {
            let foot = i.into_foot();
            Ok((foot.at, foot.point))
        }
        Err(scx_surface::SurfaceError::Exhausted(x)) => Err(Missed::Exhausted(x)),
        Err(scx_surface::SurfaceError::Stopped) => Err(Missed::Stopped),
        Err(_) => Err(Missed::Unread),
    }
}

/// The pin's `radius_reaching_side_edge_end`: where rail `k` of `run` at run-out vertex
/// `v` (spine parameter `tv`) runs past the far end `P` of its support's edge on end face
/// `f`, the radius whose rail reaches `P` (module docs); `None` where it does not run past
/// `P`, or the edge, its far end or the round's section there cannot be read (the End
/// then refuses as before). `margin_tol` is the blended edge's tolerance.
#[allow(clippy::too_many_arguments)]
pub(crate) fn fit(
    body: &Brep,
    run: &Run,
    k: usize,
    f: FaceId,
    v: VertexId,
    tv: f64,
    margin_tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    budget.charge(1).map_err(Missed::Exhausted)?;
    let (Some(&support), Some(&g)) = (run.faces().get(k), run.faces().get(1 - k)) else {
        return Ok(None);
    };
    let supports = run.blend().supports();
    let (Some(sf), Some(sg)) = (supports.get(k), supports.get(1 - k)) else {
        return Ok(None);
    };
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let Some(ek) = vertex.edges().find(|x| {
        let fs: Vec<FaceId> = x.fins().map(|u| u.face).collect();
        fs.contains(&support) && fs.contains(&f)
    }) else {
        return Ok(None);
    };
    let held = HeldPair::of(run, k);
    let radius = || {
        if let Some(h) = held {
            return Some(h.asked);
        }
        run.blend()
            .station_from(tv, supports.each_ref().map(|s| s.rail().point(tv)))
            .ok()
            .map(|st| st.radius())
    };
    let sides = Sides {
        f: (sf.surface(), sf.side()),
        g: (g, sg.surface()),
        held,
    };
    let fits = reaching(body, ek, v, &sides, radius, margin_tol, budget, stop)?;
    Ok(fits.map(|x| held.map_or(x, |h| h.named(x))))
}

/// The two supports of a ball search: `F`'s surface with the side the ball lies on, and
/// `G`'s face with its surface.
struct Sides<'a> {
    f: (&'a Surface, Side),
    g: (FaceId, &'a Surface),
    held: Option<HeldPair<'a>>,
}

/// [`fit`]'s search past side edge `ek` of `F` at vertex `v` (the pin's
/// `radius_reaching_side_edge_end`), the round's radius read only once the far end is known
/// (`None`: unread). The side edge is `ek` continued across seams' vertices
/// ([`crate::chain::side_chain`], as [`overflow`] reads it): a seam is the surface's
/// parameterisation, so its vertex on the side edge is no far end (row `PF5460`: a shaft's
/// flat whose bottom rim the wall's seam splits behind it names the fit of the rim whole,
/// wherever the seam is; the pin there names 0, the seam's vertex read as the far end).
#[allow(clippy::too_many_arguments)]
fn reaching(
    body: &Brep,
    ek: Edge<'_>,
    v: VertexId,
    sides: &Sides<'_>,
    radius: impl FnOnce() -> Option<f64>,
    margin_tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    let far = if ek.start().id() == v {
        ek.end().id()
    } else {
        ek.start().id()
    };
    // a closed side edge has no separate far end
    if far == v {
        return Ok(None);
    }
    // each piece's curve with its parameters from its end nearer `v` to its far end
    let steps = crate::chain::side_chain(body, ek.id(), v).unwrap_or_default();
    let mut pieces = Vec::with_capacity(steps.len() + 1);
    let mut from = v;
    for x in core::iter::once(ek.id()).chain(steps.iter().map(|s| s.next)) {
        let Some(edge) = body.edge(x) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let (near, to) = if edge.start().id() == from {
            ([interval.min(), interval.max()], edge.end().id())
        } else {
            ([interval.max(), interval.min()], edge.start().id())
        };
        pieces.push((curve, near));
        from = to;
    }
    // the chain's far end
    let far = from;
    if far == v {
        return Ok(None);
    }
    let Some(far_v) = body.vertex(far) else {
        return Ok(None);
    };
    let Some(radius) = radius() else {
        return Ok(None);
    };
    let (g, g_surface) = sides.g;
    let zone = body.resolution().zone().mm();
    let pair = Pair {
        f: sides.f.0,
        side: sides.f.1,
        g: g_surface,
        held: sides.held,
        radius,
        on_g_tol: body
            .face(g)
            .and_then(scx_brep::Face::accuracy)
            .map_or(zone, |a| a.length().mm().max(zone)),
    };
    let far_on_g = far_v.edges().any(|x| x.fins().any(|u| u.face == g));
    let ball = if far_on_g {
        Ball {
            on_g: true,
            within: false,
            rho: 0.0,
        }
    } else {
        let Some(b) = pair.ball(far_v.point(), budget, stop)? else {
            return Ok(None);
        };
        b
    };
    if ball.on_g {
        let ball_at = |p: Point3, budget: &mut Budget| -> Result<Option<f64>, Missed> {
            Ok(pair
                .ball(p, budget, stop)?
                .and_then(|b| (b.on_g || b.within).then_some(b.rho)))
        };
        let most = if let [(curve, [s, t])] = pieces.as_slice() {
            most_over(
                |t, budget| ball_at(curve.point(t), budget),
                [s.min(*t), s.max(*t)],
                budget,
            )?
        } else {
            // the pieces as one span, each as wide as its own parameter run, so the samples
            // fall along the chain as along the edge unsplit, wherever a seam parts it (a
            // piece of 2.8e-5 takes 2.8e-5 of the span, not half of it)
            let widths: Vec<f64> = pieces.iter().map(|(_, [s, t])| (t - s).abs()).collect();
            let total: f64 = widths.iter().sum();
            if total.is_nan() || total <= 0.0 {
                return Ok(None);
            }
            let point = |u: f64| {
                let (k, w) = joined_at(&widths, u);
                pieces
                    .get(k)
                    .map(|(curve, [s, t])| curve.point(s + w * (t - s)))
            };
            most_over(
                |u, budget| point(u).map_or(Ok(None), |p| ball_at(p, budget)),
                [0.0, total],
                budget,
            )?
        };
        let margin = fit_margin(sides.held.is_some(), margin_tol, zone);
        return Ok(most.map(|m| (m - margin).max(0.0)));
    }
    Ok(ball.within.then_some(ball.rho))
}

/// The pin's `fit_of_end_past_side_edges` asked before any run is traced: its
/// `refuse_irregular_balls` names it beside a ball refusal (its second cause, row `PF1691`).
/// At open vertex `v` of the blended edge `e`, a vertex of three edges whose two side edges
/// (one on each of `faces`, the ball's supports, with `surfaces` and the ball's `sides`)
/// share one end face and bend the same way as `e`, the least radius of a ball of `radius`
/// whose rail reaches a side edge's far end, over the side edges it runs past ([`fit`] at
/// that radius). `None` where the vertex is not such an End or no rail runs past.
#[allow(clippy::too_many_arguments)]
pub(crate) fn fit_before_trace(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    faces: [FaceId; 2],
    surfaces: [&Surface; 2],
    sides: [Side; 2],
    radius: f64,
    margin_tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    budget.charge(1).map_err(Missed::Exhausted)?;
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let others: Vec<Edge<'_>> = vertex.edges().filter(|x| x.id() != e).collect();
    // the pin's ring at an End: the blended edge and one side edge on each support, both
    // sharp and of the blended edge's convexity (the pin's `same_convexity_edges`, and not
    // `check_tangential_edgeuse_at_vertex`)
    let [a, b] = others.as_slice() else {
        return Ok(None);
    };
    let bend = |x: EdgeId, budget: &mut Budget| match crate::plan::character(
        body, x, radius, budget, stop,
    ) {
        Ok(Character::Sharp(b)) => Ok(Some(b)),
        Ok(Character::Smooth) => Ok(None),
        Err(PlanError::Exhausted(x)) => Err(Missed::Exhausted(x)),
        Err(PlanError::Stopped) => Err(Missed::Stopped),
        Err(_) => Err(Missed::Unread),
    };
    let own = bend(e, budget)?;
    if own.is_none() || bend(a.id(), budget)? != own || bend(b.id(), budget)? != own {
        return Ok(None);
    }
    let on = |x: &Edge<'_>, face: FaceId| x.fins().any(|u| u.face == face);
    let mut least: Option<f64> = None;
    for k in 0..2 {
        let (Some(&support), Some(&g), Some(&fs), Some(&gs), Some(&side)) = (
            faces.get(k),
            faces.get(1 - k),
            surfaces.get(k),
            surfaces.get(1 - k),
            sides.get(k),
        ) else {
            return Ok(None);
        };
        let Some(ek) = [a, b].into_iter().find(|x| on(x, support) && !on(x, g)) else {
            return Ok(None);
        };
        let s = Sides {
            f: (fs, side),
            g: (g, gs),
            // no run yet: the ball the refusal beside it judged
            held: None,
        };
        if let Some(fits) = reaching(body, *ek, v, &s, || Some(radius), margin_tol, budget, stop)?
            && least.is_none_or(|l| fits < l)
        {
            least = Some(fits);
        }
    }
    Ok(least)
}

/// The pin's `refuse_end_overflowing_side_edge` (with `ball_touching_at`): where the round
/// of `run` is concave and rail `k` at run-out vertex `v` misses its support's edge `e_k`
/// on end face `f`, an edge of the other convexity (convex), the rail passes over `e_k`
/// and the round would run on past the end face, adding material over it. The radius
/// whose rail still ends on `e_k` is the largest ball touching `F` on `e_k` and the other
/// support `G` ([`Pair::ball`], the round's radius where a ball reaches it), the most over
/// `e_k` and the edges continuing it across seams' vertices
/// ([`crate::chain::across_seam_vertex`]), each by golden section over its interval
/// ([`most_along`]), less the
/// part's own resolution (the pin's `target.tolerance()`: the bound is open). `None` where
/// the End is not that one (a convex round, a side edge of the same convexity), or the
/// edge, its convexity or a ball cannot be read (the End then refuses as before).
#[allow(clippy::too_many_arguments)]
pub(crate) fn overflow(
    body: &Brep,
    run: &Run,
    k: usize,
    f: FaceId,
    v: VertexId,
    tv: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    budget.charge(1).map_err(Missed::Exhausted)?;
    let (Some(&support), Some(&g)) = (run.faces().get(k), run.faces().get(1 - k)) else {
        return Ok(None);
    };
    let supports = run.blend().supports();
    let (Some(sf), Some(sg)) = (supports.get(k), supports.get(1 - k)) else {
        return Ok(None);
    };
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let Some(ek) = vertex.edges().find(|x| {
        let fs: Vec<FaceId> = x.fins().map(|u| u.face).collect();
        fs.contains(&support) && fs.contains(&f)
    }) else {
        return Ok(None);
    };
    let Ok(st) = run
        .blend()
        .station_from(tv, supports.each_ref().map(|s| s.rail().point(tv)))
    else {
        return Ok(None);
    };
    let radius = st.radius();
    // a concave round's End whose side edge is convex: the pin's `same_convexity_edges`
    // false for a concave blended edge
    let bend = |x: EdgeId, budget: &mut Budget| -> Result<Option<Bend>, Missed> {
        match crate::plan::character(body, x, radius, budget, stop) {
            Ok(Character::Sharp(b)) => Ok(Some(b)),
            Err(PlanError::Exhausted(x)) => Err(Missed::Exhausted(x)),
            Err(PlanError::Stopped) => Err(Missed::Stopped),
            // a smooth edge: no convexity; a bend not read is refused, as the pin's
            // `same_convexity_edges` fails
            Ok(Character::Smooth) => Ok(None),
            Err(_) => Err(Missed::Unread),
        }
    };
    if bend(run.lead(), budget)? != Some(Bend::Concave)
        || bend(ek.id(), budget)? != Some(Bend::Convex)
    {
        return Ok(None);
    }
    let zone = body.resolution().zone().mm();
    let held = HeldPair::of(run, k);
    let pair = Pair {
        f: sf.surface(),
        side: sf.side(),
        g: sg.surface(),
        held,
        radius: held.map_or(radius, |h| h.asked),
        on_g_tol: body
            .face(g)
            .and_then(scx_brep::Face::accuracy)
            .map_or(zone, |a| a.length().mm().max(zone)),
    };
    // `e_k` from the vertex on, continued across seams' vertices (the pin's
    // `side_edge_chain_to`, [`crate::chain::side_chain`])
    let steps = crate::chain::side_chain(body, ek.id(), v).unwrap_or_default();
    let chain = core::iter::once(ek.id()).chain(steps.iter().map(|s| s.next));
    let mut most: f64 = 0.0;
    for x in chain {
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(x).map(Edge::shape) else {
            return Ok(None);
        };
        let rho = |t: f64, budget: &mut Budget| -> Result<Option<f64>, Missed> {
            Ok(pair.ball(curve.point(t), budget, stop)?.map(|b| b.rho))
        };
        let Some(piece) = most_along(rho, [interval.min(), interval.max()], budget)? else {
            return Ok(None);
        };
        most = most.max(piece);
    }
    // a held chamfer whose rail does end on `e_k` does not overflow it: its End failed for
    // another cause, which stands (a round's names its own radius less the zone, as the pin)
    if held.is_some_and(|h| most >= h.asked) {
        return Ok(None);
    }
    let fits = (most - zone).max(0.0);
    Ok(Some(held.map_or(fits, |h| h.named(fits))))
}

/// The pin's search in `refuse_end_overflowing_side_edge`: the largest `ball(t)` over
/// `[lo, hi]` by golden section from the whole interval (at most [`BALL_STEPS`] steps), read
/// at the last bracket's middle; `None` where a ball cannot be read.
fn most_along(
    mut ball: impl FnMut(f64, &mut Budget) -> Result<Option<f64>, Missed>,
    [lo, hi]: [f64; 2],
    budget: &mut Budget,
) -> Result<Option<f64>, Missed> {
    let gold = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut a, mut b) = (lo, hi);
    let (mut c, mut d) = (b - gold * (b - a), a + gold * (b - a));
    let (Some(mut at_c), Some(mut at_d)) = (ball(c, budget)?, ball(d, budget)?) else {
        return Ok(None);
    };
    for _ in 0..BALL_STEPS {
        if b - a <= EFF_ZERO * (1.0 + (hi - lo)) {
            break;
        }
        if at_c >= at_d {
            (b, d, at_d) = (d, c, at_c);
            c = b - gold * (b - a);
            let Some(x) = ball(c, budget)? else {
                return Ok(None);
            };
            at_c = x;
        } else {
            (a, c, at_c) = (c, d, at_d);
            d = a + gold * (b - a);
            let Some(x) = ball(d, budget)? else {
                return Ok(None);
            };
            at_d = x;
        }
    }
    ball(0.5 * (a + b), budget)
}

/// Where `u` falls on pieces of parameter runs `widths` laid end to end from 0: the piece and
/// the fraction of it (`u` past the end read at the last piece's end).
fn joined_at(widths: &[f64], u: f64) -> (usize, f64) {
    let mut from = 0.0;
    for (k, &w) in widths.iter().enumerate() {
        if u <= from + w || k + 1 == widths.len() {
            let f = if w > 0.0 {
                ((u - from) / w).clamp(0.0, 1.0)
            } else {
                0.0
            };
            return (k, f);
        }
        from += w;
    }
    (0, 0.0)
}

/// The pin's `max_ball_over_side_edge` search: the largest `ball(t)` over `[a, b]`, from
/// [`SIDE_EDGE_BALL_SAMPLES`] samples refined by golden section around the largest. A
/// measured maximum, not a proved one: a peak narrower than the samples' spacing can be
/// missed, so the fit it names is the pin's reading, not a bound;
/// `None` where any probe reaches the round's radius (`ball` is `None`) or none is
/// positive.
fn most_over(
    mut ball: impl FnMut(f64, &mut Budget) -> Result<Option<f64>, Missed>,
    [lo, hi]: [f64; 2],
    budget: &mut Budget,
) -> Result<Option<f64>, Missed> {
    let at = |i: u32| lo + (hi - lo) * (f64::from(i) / f64::from(SIDE_EDGE_BALL_SAMPLES));
    let (mut best_i, mut best) = (0_u32, 0.0_f64);
    for i in 1..SIDE_EDGE_BALL_SAMPLES {
        let Some(rho) = ball(at(i), budget)? else {
            return Ok(None);
        };
        if rho > best {
            (best_i, best) = (i, rho);
        }
    }
    if best_i == 0 || best <= 0.0 {
        return Ok(None);
    }
    let gold = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut a, mut b) = (at(best_i.saturating_sub(1)), at(best_i + 1));
    let (mut c, mut d) = (b - gold * (b - a), a + gold * (b - a));
    let (Some(mut at_c), Some(mut at_d)) = (ball(c, budget)?, ball(d, budget)?) else {
        return Ok(None);
    };
    let mut most = best.max(at_c).max(at_d);
    for _ in 0..BALL_STEPS {
        if b - a <= EFF_ZERO * (1.0 + (hi - lo).abs()) {
            break;
        }
        if at_c >= at_d {
            (b, d, at_d) = (d, c, at_c);
            c = b - gold * (b - a);
            let Some(rho) = ball(c, budget)? else {
                return Ok(None);
            };
            at_c = rho;
        } else {
            (a, c, at_c) = (c, d, at_d);
            d = a + gold * (b - a);
            let Some(rho) = ball(d, budget)? else {
                return Ok(None);
            };
            at_d = rho;
        }
        most = most.max(at_c).max(at_d);
    }
    let Some(mid) = ball(0.5 * (a + b), budget)? else {
        return Ok(None);
    };
    Ok(Some(most.max(mid)))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An edge parted very unevenly (a seam's vertex 2.8e-5 from one end, row `PF5460`) and
    /// read through [`joined_at`] is sampled where the edge whole is: a narrow peak (0.063
    /// wide on an edge of 6.04, the samples 0.126 apart) is found alike at any split. Read
    /// with a unit of span per piece (the split before) half the samples fall on the short
    /// piece, the long one's 0.252 apart, and the peak between two of them is missed.
    #[test]
    fn a_narrow_peak_past_an_uneven_split_is_found_as_on_the_whole_edge() {
        let len = 6.043_041;
        // at one of the whole edge's samples, halfway between two of the unit split's
        let at31 = 31.0 * len / f64::from(SIDE_EDGE_BALL_SAMPLES);
        let peak = |t: f64| 0.3 - 300.0 * (t - at31) * (t - at31);
        let ball = |t: f64, _: &mut Budget| Ok(Some(peak(t).max(1e-6)));
        let whole = most_over(ball, [0.0, len], &mut Budget::unlimited())
            .ok()
            .flatten()
            .unwrap();
        assert!((whole - 0.3).abs() < 1e-9, "{whole}");
        for cut in [2.8e-5, 0.5, 3.0, len - 2.8e-5] {
            let widths = [cut, len - cut];
            let at = |u: f64| {
                let (k, f) = joined_at(&widths, u);
                if k == 0 {
                    f * cut
                } else {
                    cut + f * (len - cut)
                }
            };
            let joined = most_over(|u, b| ball(at(u), b), [0.0, len], &mut Budget::unlimited())
                .ok()
                .flatten()
                .unwrap();
            assert!(
                (joined - whole).abs() < 1e-12,
                "cut {cut}: {joined} vs {whole}"
            );
        }
        // a unit of span per piece puts half the samples on the 2.8e-5 piece
        let unit = |u: f64| {
            if u <= 1.0 {
                u * 2.8e-5
            } else {
                2.8e-5 + (u - 1.0) * (len - 2.8e-5)
            }
        };
        let missed = most_over(
            |u, b| ball(unit(u), b),
            [0.0, 2.0],
            &mut Budget::unlimited(),
        )
        .ok()
        .flatten()
        .unwrap_or(0.0);
        assert!(missed < 0.29, "{missed}");
    }

    #[test]
    fn the_largest_ball_over_an_edge_is_its_peak() {
        let mut budget = Budget::unlimited();
        // 0 at both ends, rising to 0.3 at t = 0.37
        let ball = |t: f64, _: &mut Budget| Ok(Some(0.3 - 2.0 * (t - 0.37) * (t - 0.37)));
        let most = most_over(ball, [0.0, 1.0], &mut budget).ok().flatten();
        assert!(most.is_some_and(|m| (m - 0.3).abs() < 1e-12), "{most:?}");
    }

    #[test]
    fn a_probe_reaching_the_radius_finds_no_largest_ball() {
        let mut budget = Budget::unlimited();
        let ball = |t: f64, _: &mut Budget| Ok((t < 0.5).then_some(t));
        assert_eq!(most_over(ball, [0.0, 1.0], &mut budget), Ok(None));
    }
}
