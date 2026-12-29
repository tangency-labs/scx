// Written for solidcorex. Apache-2.0.
//! A blend whose rail turns a corner on a smooth face, made on its edge cut there (row `PF9437`;
//! the pin's `ProceduralBlend::rail_creases` and `split_at_rail_creases`).
//!
//! Where a face's curvature jumps inside it (a spline of degree 2 at each knot, a cubic at a
//! double one) the face is smooth and so is the round on it, but a ball that comes to the line at
//! a slant leaves it in another direction: its contact turns ([`Blend::rail_corners`]). One edge
//! holding such a turn is refused by the check as a kink, rightly. So the edge is cut there, and
//! the turn is a vertex of the rail.
//!
//! The two pieces' blends are tangent across the ball's circle there. Where each piece's net is
//! proved by itself they are two faces that meet in that circle; where the pieces are sampled into
//! one net they are one face, with the vertex on its rail.
//!
//! The pin makes the round, asks the check, and splits its face where the check refuses it for
//! kinks alone. Here the edge is cut before, as for a law's corners ([`crate::law_split`]), by the
//! check's own angle: a rail that turns by less stays one edge, as it stays one there.
//!
//! An edge that does not trace alone, or cannot be cut at the place read, is not cut: the blend
//! answers as it would have.
//!
//! [`Blend::rail_corners`]: scx_surface::blend::Blend::rail_corners

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId};
use scx_curve::{COSINE_TOL, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::Spine;
use scx_surface::one_to_one::Halted;

use crate::chain::Chain;
use crate::error::TraceError;
use crate::law_split::Cut;
use crate::narrow_split::cut_at;
use crate::{BlendAsk, Chamfer, InsertError, Size};

/// `asks` on `body` with each edge cut where a rail of its blend turns by more than the check
/// lets one edge turn; `None` where none does. A varying radius is not read: its own cuts are
/// [`crate::law_split`]'s. `budget` is charged all of it, for the caller to carry on.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`]; [`InsertError::Full`] and
/// [`InsertError::Finish`] for the draft.
// perf: PF9437: a read of each edge's faces' knots; an edge with a face that may turn a rail is
// traced alone once more
pub(crate) fn cut<'a>(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    mut planned: impl FnMut(&mut Budget, &Cx<'_>) -> Option<&'a crate::Plan>,
) -> Result<Option<Cut>, InsertError> {
    let mut at = Vec::new();
    for (i, ask) in asks.iter().enumerate() {
        let reach = match ask.size {
            Size::Radius(r) | Size::ChordWidth(r) => r,
            Size::Chamfer(Chamfer::Equal(d)) => d,
            Size::Chamfer(
                Chamfer::Distances { first, second, .. } | Chamfer::Offsets { first, second, .. },
            ) => first.max(second),
            Size::Chamfer(Chamfer::DistanceAngle { distance, .. }) => distance,
            Size::Law(_) => continue,
        };
        for (n, &e) in ask.edges.iter().enumerate() {
            if !may_turn(body, e, reach.mm(), budget, cx.stop)? {
                continue;
            }
            let plan = planned(budget, cx);
            let turns = turns(body, ask, e, plan, budget, cx.stop)?;
            if !turns.is_empty() {
                at.push((i, n, e, turns));
            }
        }
    }
    cut_at(body, asks, at, cx)
}

/// The part of the check's angle a rail's turn is estimated to pass before the edge is traced for
/// it: the estimate ([`may_turn`]) leaves out the angle between the faces and how the rail bends
/// the ball's way.
const PART: f64 = 0.125;

/// The knots of a net walked for one unit of work.
const BATCH: usize = 64;

/// The units a line of a net is charged: the surface read at five places on its two sides.
const READ: u64 = 10;

/// The cosine a rail's turn is held to: the check's own angle, less a thousandth of it for how the
/// rail bends between the two places its direction is read at.
const TURN: f64 = 1.0 - 0.998 * (1.0 - COSINE_TOL);

/// Whether a face beside `e` is a net whose curvature jumps across one of its knot lines by enough
/// to turn a rail `reach` off the edge: by about `reach` times the jump, more where the ball is
/// near as tight as the face. Read at five places along each line of the net, on the face or not.
fn may_turn(
    body: &Brep,
    e: EdgeId,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let least = PART * (1.0 - COSINE_TOL * COSINE_TOL).sqrt();
    let faces = body
        .edge(e)
        .into_iter()
        .flat_map(|g| g.fins().map(|f| f.face));
    for f in faces.filter_map(|f| body.face(f)) {
        let Surface::Nurbs(n) = f.surface() else {
            continue;
        };
        for axis in [ParamAxis::U, ParamAxis::V] {
            let (kv, other) = (n.knot_vector(axis), n.knot_vector(axis.opposite()).domain());
            let inside = kv.domain();
            budget.charge(1)?;
            stop.check()?;
            let mut read = 0;
            for (k, times) in kv.breakpoints() {
                read += times;
                if read >= BATCH {
                    read = 0;
                    budget.charge(1)?;
                    stop.check()?;
                }
                if times + 2 <= kv.degree() || k <= inside.min() || inside.max() <= k {
                    continue;
                }
                budget.charge(READ)?;
                stop.check()?;
                let turns = [0.1, 0.3, 0.5, 0.7, 0.9].into_iter().any(|s| {
                    let w = other.min() + s * other.length();
                    let read = |side: Approach| curvature_across(f.surface(), axis, [k, w], side);
                    let (Some(below), Some(above)) = (read(Approach::Below), read(Approach::Above))
                    else {
                        return false;
                    };
                    let jump = reach * (above - below).abs();
                    let room = 1.0 - reach * below.abs().max(above.abs());
                    // a pole of the net reads as no number, and is no line a rail crosses
                    jump > least * room.max(PART)
                });
                if turns {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// The curvature of `s`'s section square to its line `k` along `axis`, at `w` of the other
/// parameter, on one `side` of the line.
fn curvature_across(s: &Surface, axis: ParamAxis, [k, w]: [f64; 2], side: Approach) -> Option<f64> {
    let above = Approach::Above;
    let (a, b, aa) = match axis {
        ParamAxis::U => {
            let j = s.jet::<2>(Point2::new(k, w), [side, above]);
            (j.get(1, 0)?, j.get(0, 1)?, j.get(2, 0)?)
        }
        ParamAxis::V => {
            let j = s.jet::<2>(Point2::new(w, k), [above, side]);
            (j.get(0, 1)?, j.get(1, 0)?, j.get(0, 2)?)
        }
    };
    let normal = a.cross(b);
    let wide = normal.dot(normal) / b.dot(b);
    Some(aa.dot(normal) / (normal.length() * wide))
}

/// Where on edge `e`, inside it, a rail of `ask`'s blend turns by more than the check's angle;
/// nowhere for an edge that does not trace alone (module docs).
fn turns(
    body: &Brep,
    ask: &BlendAsk,
    e: EdgeId,
    plan: Option<&crate::Plan>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, InsertError> {
    let Ok((curve, [ta, tb])) = crate::chain::curve_of(body, e) else {
        return Ok(Vec::new());
    };
    let tolerance = body.resolution().approx();
    // A closed chain has no free ends. Use its actual rails only for
    // a single complete mapping of this edge, on its own parameter.
    // Extensions beyond either end do not change the spine on
    // the open interval. An interior join still needs a separate trace.
    if let Some(plan) = plan {
        let mut runs = plan
            .chains()
            .iter()
            .filter_map(crate::plan::Planned::trace)
            .flat_map(crate::trace::Trace::runs)
            .filter(|r| r.covers(e));
        if let Some(r) = runs.next()
            && runs.next().is_none()
            && r.pieces().single() == Some(e)
        {
            let blend = r.blend();
            let spine = blend.spine();
            let rails = r.rails();
            if spine.own() == curve
                && spine.before().iter().all(|p| p.joint <= ta)
                && spine.after().iter().all(|p| p.joint >= tb)
                && rails.iter().all(|&[a, b]| a <= ta && b >= tb)
            {
                return Ok(blend
                    .rail_corners([ta, tb], TURN, tolerance.mm(), budget, stop)
                    .map_err(halted)?
                    .into_iter()
                    .filter(|&t| ta < t && t < tb)
                    .collect());
            }
            // On a centre curve the edge parameters are not the rail
            // parameters. A rail bounded on both sides by its support,
            // with the other rail running beyond both limits, gives the
            // entire common interval exactly as for a separate trace.
            // Only reuse a negative result. Locating any turn on the
            // original edge still takes the ordinary inversion below.
            if spine.is_single() && spine.own() != curve {
                use crate::TraceEnd::{Boundary, RunsOut};
                let full = match r.ends() {
                    [
                        [Boundary { .. }, Boundary { .. }],
                        [RunsOut { .. }, RunsOut { .. }],
                    ] => Some(rails),
                    [
                        [RunsOut { .. }, RunsOut { .. }],
                        [Boundary { .. }, Boundary { .. }],
                    ] => Some([rails[1], rails[0]]),
                    _ => None,
                };
                if let Some([span @ [a, b], [lo, hi]]) = full
                    && lo <= a
                    && a < b
                    && b <= hi
                    && blend
                        .rail_corners(span, TURN, tolerance.mm(), budget, stop)
                        .map_err(halted)?
                        .is_empty()
                {
                    return Ok(Vec::new());
                }
            }
        }
    }
    let traced = Chain::new(body, &[e]).and_then(|chain| {
        let (size, section) = (&ask.size, ask.section);
        crate::trace::trace(body, &chain, size, section, tolerance, budget, stop)
    });
    let traced = match traced {
        Ok(traced) => traced,
        Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(Vec::new()),
    };
    let mut out = Vec::new();
    for r in traced.runs() {
        let [a, b] = r.rails();
        let (lo, hi) = (a[0].max(b[0]), a[1].min(b[1]));
        // a run on the ball's centres (row PF1087) has their curve's parameter, not the edge's
        let spine = r.blend().spine();
        let mid = 0.5 * (lo + hi);
        let on_edge = (spine.point(mid) - curve.point(mid)).length() <= tolerance.mm();
        let over = if on_edge {
            [ta.max(lo), tb.min(hi)]
        } else {
            [lo, hi]
        };
        if over[0] >= over[1] {
            continue;
        }
        let corners = r
            .blend()
            .rail_corners(over, TURN, tolerance.mm(), budget, stop);
        for t in corners.map_err(halted)? {
            if on_edge {
                out.push(t);
                continue;
            }
            // the plane square to the edge at its point nearest the centre holds the centre: a
            // piece ending there ends on this ball
            let within = Extent1d::new(ta, tb);
            match curve.invert_within(spine.point(t), within.as_ref(), budget, stop) {
                Ok(at) => {
                    let at = at.foot().at;
                    let along = Spine::from(curve.clone());
                    let on = r.blend().corner_along(t, along, at, budget, stop);
                    out.push(on.map_err(halted)?.unwrap_or(at));
                }
                Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => {}
            }
        }
    }
    out.retain(|&t| ta < t && t < tb);
    out.sort_by(f64::total_cmp);
    Ok(out)
}

/// The corners' search cut short, as the blend's answer.
fn halted(cause: Halted) -> InsertError {
    match cause {
        Halted::Exhausted(x) => InsertError::Exhausted(x),
        Halted::Stopped => InsertError::Stopped,
    }
}
