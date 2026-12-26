// Written for solidcorex. Apache-2.0.

//! Row `PF7410` (the pin's #34223): the section two links share where only a support's own
//! seam parts them, when the plane square to the edge there is no place to cut.
//!
//! A seam's vertex is no feature of the solid: the two links lie on the same two supports
//! and one ball rolls on past it. Any plane square enough to the ball's path parts the one
//! round in two there. Links are cut in the plane square to the edge, but the edge and the
//! path of the ball's centre part company as the ball grows. On a sphere of 25 less a
//! cylinder of 15 across it (the pin's #17224), its seam vertex at `(15, 17.26, 10.1)`:
//!
//! - past 6.275 the ball in that plane lies beyond the next link's end, so the link between
//!   them runs backwards;
//! - past 6.712 the plane holds no ball at all.
//!
//! And a link whose edge's planes fold along it does not run in them at all, but on the path of
//! the balls' centres ([`super::planes_may_fold`]): on the loop above each link that runs over a
//! knife tip, where the wedge is thin and the ball stands past the edge's centre of curvature.
//! An end cut in the edge's plane then turns such a run off its path at its last step, by the
//! angle between the two. Rounds of that loop built or folded there by where that step fell (row
//! `PF8471`: with the sphere's seam at 125 to 173 degrees at 5.75; at 150 at 3 to 4.5), and beside
//! the tip no end ball grows from the edge (the seam at 135 at 7).
//!
//! All of this is read here from the balls themselves before any link is traced ([`cut_seams`]).
//! A joint keeps the edge's plane where both its links hold in their edges' planes ([`folds`]),
//! the plane holds a ball, and each link's end balls follow each other as its edge's ends do, by
//! one step of the march at least (from 6.19 there; at 6.26 to 6.275 the long link folded at its
//! end, the short one's balls 0.1 apart and less). Any other is cut in the plane through its
//! vertex square to the centres' path instead ([`square_to_the_path`]), which both links take, so
//! they end on one ball. Every such plane holds a ball, and the balls follow the vertices along the
//! path.
//!
//! The pin asks in closed form whether a cylinder's seam lies inside the round's band
//! (`seam_inside_band`, solidcore-blend `blend/seam_pieces.rs`) and then turns the seam
//! away. Here the seam stays on the solid (its part under the round goes with the face), and
//! the test reads any support, a net as a cylinder.

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Boundary, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::{Section, Support};

use super::end_ball::{FINEST, GROWN};
use super::radial::{EndPlane, supports_of};
use crate::TraceError;
use crate::chain::{Chain, Measured, seam_continuation};
use crate::closed;
use crate::link_edge::LinkEdge;
use crate::size::Size;
use crate::unroll;

/// The most steps along the path one size takes to come square to the vertex.
const STEPS: usize = 32;

/// The least share of the size the ball of a cut is followed by at once
/// ([`square_to_the_path`]): a choice of method. Near the largest ball that fits, the centres' path
/// shrinks as the root of what is left to it, so a step has to be short against that and not
/// against the size: 0.01 short of it (row `PF8747`, 10.04 of 10.05) [`FINEST`] of the size was a
/// quarter of what was left, and the ball was lost.
const FINEST_CUT: f64 = FINEST / 1024.0;

/// A link end at a seam's vertex.
struct Joint {
    vertex: VertexId,
    /// The link and its end there, and the link across.
    at: [(usize, usize); 2],
}

/// What [`cut_seams`] decided.
#[derive(Default)]
pub(super) struct Cuts {
    /// The links it cut.
    pub(super) links: Vec<usize>,
    /// Each edge of a joint whose ball stands off the seam of a closed net there, and that
    /// net's face (row `PF8037`): one of the joint's two links runs on across the seam to the
    /// ball, so its support is unrolled ([`crate::unroll`]). Which one the seam's lean at the
    /// vertex tells only of a small ball ([`super::seam_at_joint`]).
    pub(super) across: Vec<(EdgeId, FaceId)>,
}

/// A link as this reads it.
struct Read {
    edge: EdgeId,
    faces: [FaceId; 2],
    supports: [Support; 2],
    /// The faces' own surfaces as supports: `supports`, but for a closed net, which `supports`
    /// holds unrolled across its seam ([`across_seams`]), save where a ball's foot is reached
    /// over its pole ([`over_a_pole`]).
    own: [Support; 2],
    offsets: [f64; 2],
    /// Its edge's ends: the point and the edge's direction.
    ends: [(Point3, Vec3); 2],
    /// The ball in the edge's plane at each end, where one is found.
    balls: [Option<Point3>; 2],
    /// Whether its edge's planes fold along it ([`folds`]).
    folds: bool,
    /// One step of the centre march along its edge ([`super::CENTRE_STEPS`]).
    step: f64,
    scale: f64,
}

/// Fills `out` (per link, the section each end takes in place of the edge's plane) at the
/// seam joints of `chain` whose edge planes do not cut the round in order (module docs).
///
/// perf: two centre solves for each link that ends at a seam's vertex, whatever its size;
/// the path's plane is solved only at a joint that takes it.
///
/// Answers the links it cut ([`Cuts`]). Each such ball is grown to its size step by step ([`super::Run::grown`]),
/// so the runs on them owe that.
///
/// # Errors
///
/// The budget's and the stop's, and those of reading the links' topology.
#[allow(clippy::too_many_arguments)]
pub(super) fn cut_seams(
    body: &Brep,
    chain: &Chain,
    measured: &[Measured],
    size_of: &dyn Fn(EdgeId) -> Size,
    section: Section,
    rims: &closed::Rims<'_>,
    aim: f64,
    out: &mut [[Option<EndPlane>; 2]],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cuts, TraceError> {
    let mut done = Cuts::default();
    if section != Section::Circle {
        return Ok(done);
    }
    let joints = seam_joints(body, chain, size_of)?;
    if joints.is_empty() {
        return Ok(done);
    }
    let mut reads = Vec::with_capacity(chain.links().len());
    for (k, link) in chain.links().iter().enumerate() {
        let touched = joints.iter().any(|j| j.at.iter().any(|&(l, _)| l == k));
        let (true, Some(m)) = (touched, measured.get(k)) else {
            reads.push(None);
            continue;
        };
        let e = link.along(body)?;
        reads.push(read(
            body,
            &e,
            m,
            &size_of(link.lead()),
            section,
            rims,
            aim,
            budget,
            stop,
        )?);
    }
    // a link whose end balls do not follow each other as its edge's ends do by more than `step`,
    // one step of the march on either side of the joint: a march running up to the joint is
    // otherwise past the link beyond it
    let crowded = |r: &Read, step: f64| match (r.balls, r.ends) {
        ([Some(a), Some(b)], [(p, _), (q, _)]) => {
            let along = q - p;
            !((b - a).dot(along) > step * along.length())
        }
        _ => false,
    };
    // a cut moves its joint's ball, which can put a neighbour's out of order: the order is read
    // again with the balls the cuts pass, each joint cut once at most
    let ends: Vec<(VertexId, [(usize, usize); 2])> =
        joints.iter().map(|j| (j.vertex, j.at)).collect();
    let mut left = joints;
    loop {
        let mut cuts = Vec::new();
        let mut kept = Vec::with_capacity(left.len());
        for j in left {
            let [(k, end), (kx, xend)] = j.at;
            let read_of = |k: usize| reads.get(k).and_then(Option::as_ref);
            let (Some(r), Some(rx)) = (read_of(k), read_of(kx)) else {
                continue;
            };
            let held = |r: &Read, end: usize| r.balls.get(end).is_some_and(Option::is_some);
            let step = r.step.max(rx.step);
            let holds = |r: &Read, end: usize| held(r, end) && !r.folds && !crowded(r, step);
            if holds(r, end) && holds(rx, xend) {
                kept.push(j);
                continue;
            }
            // an end another rule has cut already keeps its plane
            let taken = |k: usize, end: usize| {
                out.get(k)
                    .and_then(|s| s.get(end))
                    .is_none_or(Option::is_some)
            };
            if taken(k, end) || taken(kx, xend) {
                continue;
            }
            let (Some(&(p, d)), Some(&(_, dx))) = (r.ends.get(end), rx.ends.get(xend)) else {
                continue;
            };
            let Some((c, t)) = square_to_the_path(r, p, d, aim, budget, stop)? else {
                continue;
            };
            // one plane, faced along each link's own edge: `t` runs as `d` does
            cuts.push((k, end, c, t));
            cuts.push((kx, xend, c, if d.dot(dx) < 0.0 { -t } else { t }));
        }
        if cuts.is_empty() {
            break;
        }
        for (k, end, c, n) in cuts {
            if let Some(slot) = out.get_mut(k).and_then(|s| s.get_mut(end)) {
                *slot = Some((c, n));
                done.links.push(k);
            }
            let ball = reads.get_mut(k).and_then(Option::as_mut);
            if let Some(ball) = ball.and_then(|r| r.balls.get_mut(end)) {
                *ball = Some(c);
            }
        }
        left = kept;
    }
    for (v, at) in ends {
        for (k, end) in at {
            let Some(r) = reads.get(k).and_then(Option::as_ref) else {
                continue;
            };
            let Some(c) = r.balls.get(end).copied().flatten() else {
                continue;
            };
            let Some(near) = feet(&r.own, c, budget, stop)? else {
                continue;
            };
            for (((f, s), read), uv) in r.faces.into_iter().zip(&r.own).zip(&r.supports).zip(near) {
                // a net read as it stands has its ball over the pole ([`over_a_pole`])
                if s.surface() != read.surface() && stands_off_seam(body, f, s.surface(), v, uv) {
                    done.across.push((r.edge, f));
                }
            }
        }
    }
    Ok(done)
}

/// Whether face `f`'s net `surface` closes on a seam that ends at `v` and its point at `uv`
/// stands off that seam, by more than the body's zone, measured across to the seam along the net.
fn stands_off_seam(body: &Brep, f: FaceId, surface: &Surface, v: VertexId, uv: Point2) -> bool {
    let Surface::Nurbs(n) = surface else {
        return false;
    };
    let Some((axis, _)) = unroll::closed_axis(n).filter(|&(a, _)| n.period(a).is_none()) else {
        return false;
    };
    let ends_here = body.face(f).is_some_and(|face| {
        face.loops().any(|lp| {
            let twice = |x: EdgeId| lp.uses().filter(|u| u.record().edge == x).count() == 2;
            lp.uses().map(|u| u.record().edge).any(|x| {
                twice(x)
                    && body
                        .edge(x)
                        .is_some_and(|x| x.start().id() == v || x.end().id() == v)
            })
        })
    });
    let on = n.knot_vector(axis).domain().min();
    let seam = match axis {
        ParamAxis::U => Point2::new(on, uv.y),
        ParamAxis::V => Point2::new(uv.x, on),
    };
    ends_here && (surface.point(uv) - surface.point(seam)).length() > body.resolution().zone().mm()
}

/// The joints of `chain` where only a seam parts two links of one size
/// ([`seam_continuation`]: a seam ends there, or did and no longer bounds the face), each once.
fn seam_joints(
    body: &Brep,
    chain: &Chain,
    size_of: &dyn Fn(EdgeId) -> Size,
) -> Result<Vec<Joint>, TraceError> {
    let links = chain.links();
    let mut joints: Vec<Joint> = Vec::new();
    for (k, link) in links.iter().enumerate() {
        let own = link.along(body)?;
        let (joins, beside) = super::link_context(body, chain, k, link)?;
        for (end, (v, x)) in joins.into_iter().zip(beside).enumerate() {
            let (Some(v), Some(x)) = (v, x) else {
                continue;
            };
            let e = own.at_end(end);
            if link.covers(x) || joints.iter().any(|j| j.vertex == v) {
                continue;
            }
            if seam_continuation(body, e, v)? != Some(x) || size_of(e) != size_of(x) {
                continue;
            }
            let Some((kx, next)) = links.iter().enumerate().find(|(_, l)| l.covers(x)) else {
                continue;
            };
            let [start, _] = next.along(body)?.ends(body)?;
            let xend = usize::from(start != v);
            joints.push(Joint {
                vertex: v,
                at: [(k, end), (kx, xend)],
            });
        }
    }
    Ok(joints)
}

/// Link edge `e`'s supports and the balls its edge's planes hold at its two ends; `None`
/// where its size is a law or its supports are not its faces' own ([`supports_of`]).
#[allow(clippy::too_many_arguments)]
fn read(
    body: &Brep,
    link: &LinkEdge<'_>,
    m: &Measured,
    size: &Size,
    section: Section,
    rims: &closed::Rims<'_>,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Read>, TraceError> {
    let (e, _) = link.middle(body)?;
    let Some((reading, supports, offsets)) = supports_of(body, e, m, size, section, Some(rims))
    else {
        return Ok(None);
    };
    let own = supports;
    let mut supports = across_seams(&own);
    let (curve, [ta, tb]) = link.curve(body)?;
    let ends = [(ta, Approach::Above), (tb, Approach::Below)].map(|(t, side)| {
        let jet = curve.jet::<1>(t, side);
        let [d] = jet.d;
        (jet.point, d)
    });
    let scale = size.scale().mm().max(1.0);
    let length = (0..=8).fold(0.0, |l, i| {
        let t = ta + (tb - ta) * f64::from(i) / 8.0;
        l + curve.jet::<1>(t, Approach::Above).d[0].length() * (tb - ta) / 8.0
    });
    let mut balls;
    // at most once more for each net put back
    loop {
        balls = [None; 2];
        let mut over = [false; 2];
        for ((p, d), slot) in ends.into_iter().zip(&mut balls) {
            let Some(from) = feet(&own, p, budget, stop)? else {
                continue;
            };
            let mut uv = from;
            let ball = super::centre_on(
                &supports, &mut uv, offsets, p, p, d, scale, aim, budget, stop,
            );
            spent(budget, stop)?;
            // a net's pieces run on past its poles, where a solve can end on a ball that
            // touches nothing
            let Some((c, _)) = ball else { continue };
            let Some(near) = touching_feet(&own, offsets, c, aim, budget, stop)? else {
                continue;
            };
            *slot = Some(c);
            for (o, (s, (a, b))) in over
                .iter_mut()
                .zip(own.iter().zip(from.into_iter().zip(near)))
            {
                *o |= over_a_pole(s.surface(), a, b);
            }
        }
        let mut put_back = false;
        for ((s, o), over) in supports.iter_mut().zip(&own).zip(over) {
            if over && s.surface() != o.surface() {
                *s = o.clone();
                put_back = true;
            }
        }
        if !put_back {
            break;
        }
    }
    // the ball of the plane at the tightest bend, on the supports the ends settled on
    let folds = folds(curve, [ta, tb], balls, |(p, d)| {
        let Some(mut uv) = feet(&own, p, budget, stop)? else {
            return Ok(None);
        };
        let ball = super::centre_on(
            &supports, &mut uv, offsets, p, p, d, scale, aim, budget, stop,
        );
        spent(budget, stop)?;
        let Some((c, _)) = ball else {
            return Ok(None);
        };
        let touches = touching_feet(&own, offsets, c, aim, budget, stop)?.is_some();
        Ok(touches.then_some(c))
    })?;
    Ok(Some(Read {
        edge: e,
        faces: reading.faces,
        supports,
        own,
        offsets,
        ends,
        balls,
        folds,
        step: length / super::CENTRE_STEPS,
        scale,
    }))
}

/// `own` with each net that closes exactly and has no period unrolled across its seam
/// ([`crate::unroll`]), its middle copy the net itself: a ball past the seam then has its foot
/// on the next copy, where a search on the net stops at the end of its domain. The seam's own
/// place on the solid is not moved.
fn across_seams(own: &[Support; 2]) -> [Support; 2] {
    own.each_ref().map(|s| {
        let Surface::Nurbs(n) = s.surface() else {
            return s.clone();
        };
        let net = unroll::closed_axis(n)
            .filter(|&(axis, _)| n.period(axis).is_none())
            .and_then(|(axis, l)| unroll::unrolled(n, axis, l));
        match net {
            Some(u) => Support::new(
                Arc::new(Surface::Nurbs(Arc::new(u))),
                s.side(),
                s.rail().clone(),
            ),
            None => s.clone(),
        }
    })
}

/// Whether the way from `a` to `b` on a net that closes and has a pole is taken to lead over the
/// pole and not across the seam: they stand more than a quarter of the closed parameter interval
/// apart. A quarter of the interval is a choice, not a fact about the way: where the knots stand
/// decides what angle it is. It only keeps the net as it stands, and the ball is found or not as
/// before row `PF8037`.
fn over_a_pole(surface: &Surface, a: Point2, b: Point2) -> bool {
    let Surface::Nurbs(n) = surface else {
        return false;
    };
    let Some((axis, round)) = unroll::closed_axis(n) else {
        return false;
    };
    let (apart, sides) = match axis {
        ParamAxis::U => (b.x - a.x, [Boundary::VMin, Boundary::VMax]),
        ParamAxis::V => (b.y - a.y, [Boundary::UMin, Boundary::UMax]),
    };
    let apart = apart.abs();
    apart.min(round - apart) > 0.25 * round
        && sides.into_iter().any(|side| surface.collapsed_side(side))
}

/// Whether the planes square to `curve` fold on the balls' path over `[ta, tb]`, read at its ends,
/// whose balls are `balls`, and where it bends the tightest, whose ball `ball` finds: at one of
/// them the ball runs back ([`runs_back`]). Where the tightest bend's plane holds no ball, one as far
/// off as the farther end's stands for it, on the side the edge bends to: a link's outer end, where
/// its faces stop, often holds none, and a gentle bend there does not fold (row `PF5929`'s edges
/// cut in two, whose rounds must stay one face). A line's
/// planes are parallel and a circle's all pass through its axis, on one side of which the path
/// stays: neither folds. The same question [`super::planes_may_fold`] decides a link's route
/// by, asked before any station is solved; like that one a choice of method, not a claim: a fold
/// at a place not read is not seen.
///
/// perf: PF8471: [`super::BEND_READS`] curvatures and one centre solve for a link that
/// ends at a seam's vertex, none on a line or a circle.
fn folds(
    curve: &Curve,
    [ta, tb]: [f64; 2],
    balls: [Option<Point3>; 2],
    ball: impl FnOnce((Point3, Vec3)) -> Result<Option<Point3>, TraceError>,
) -> Result<bool, TraceError> {
    if matches!(curve, Curve::Line(_) | Curve::Circle(_)) {
        return Ok(false);
    }
    let back = |(t, side): (f64, Approach), c: Point3| {
        runs_back(curve.point(t), super::bend(curve, t, side), c)
    };
    // each end read on the link's own side of it: a piece beyond a knot there is not the link's
    let at_end = [(ta, Approach::Above), (tb, Approach::Below)]
        .into_iter()
        .zip(balls);
    if at_end
        .into_iter()
        .any(|(at, c)| c.is_some_and(|c| back(at, c)))
    {
        return Ok(true);
    }
    let Some((t, side)) = super::tightest_bend(curve, [ta, tb]) else {
        return Ok(false);
    };
    let jet = curve.jet::<1>(t, side);
    let [d] = jet.d;
    if let Some(c) = ball((jet.point, d))? {
        return Ok(back((t, side), c));
    }
    let far = [ta, tb]
        .into_iter()
        .zip(balls)
        .filter_map(|(t, c)| Some((c? - curve.point(t)).length()))
        .fold(0.0, f64::max);
    Ok(super::bend(curve, t, side).length() * far >= 1.0)
}

/// Whether the ball centred at `c`, in the plane square to an edge at its point `p`, runs back
/// along its path as that plane goes on along the edge. `bend` is the edge's curvature vector at
/// `p`: the centre's projected velocity, along the edge's tangent, is `1 - bend . (c - p)` times
/// the edge's speed, which turns over where `c` passes the edge's axis of curvature.
fn runs_back(p: Point3, bend: Vec3, c: Point3) -> bool {
    bend.dot(c - p) >= 1.0
}

/// A spent budget or a stop that a solve answered as "none found".
fn spent(budget: &mut Budget, stop: &Stop) -> Result<(), TraceError> {
    if stop.is_set() {
        return Err(TraceError::Stopped);
    }
    Ok(budget.charge(1)?)
}

/// The feet of `p` on both supports.
fn feet(
    supports: &[Support; 2],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, TraceError> {
    let mut uv = [Point2::ORIGIN; 2];
    for (s, slot) in supports.iter().zip(&mut uv) {
        if let Ok(f) = s.surface().invert(p, None, None, budget, stop) {
            *slot = f.foot().at;
        } else {
            spent(budget, stop)?;
            return Ok(None);
        }
    }
    Ok(Some(uv))
}

/// The nearest feet of the centre `c` on both supports, where the ball there touches both: each
/// foot its offset away to `aim`. `None` where it does not (a centre solved from feet searched
/// for near a seed can stand off a farther sheet of a surface).
fn touching_feet(
    supports: &[Support; 2],
    offsets: [f64; 2],
    c: Point3,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, TraceError> {
    let Some(near) = feet(supports, c, budget, stop)? else {
        return Ok(None);
    };
    let touches = supports
        .iter()
        .zip(near)
        .zip(offsets)
        .all(|((s, at), o)| ((s.surface().point(at) - c).length() - o.abs()).abs() <= aim);
    Ok(touches.then_some(near))
}

/// The ball whose centre `c` has `p` in the plane through it square to the centres' path: `c`
/// and the path's unit tangent there, facing as `d` does at `p`. It is followed from the
/// vertex, where it has no size, up to the asked size ([`squared`] at each); a step to a size
/// whose ball is not found from the last one is halved, down to [`FINEST_CUT`] of the size, and
/// grows again after (step control of the one continuation: near the largest ball that fits,
/// the centres' path shrinks to a point ever faster). `None` where it cannot be followed.
fn square_to_the_path(
    r: &Read,
    p: Point3,
    d: Vec3,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Vec3)>, TraceError> {
    let Some(uv) = feet(&r.own, p, budget, stop)? else {
        return Ok(None);
    };
    let Some(d) = d.normalized() else {
        return Ok(None);
    };
    let mut at = Ball {
        centre: p,
        along: d.as_vec(),
        sense: None,
        uv,
    };
    let (mut share, mut step) = (0.0, GROWN);
    while share < 1.0 {
        let next = f64::min(share + step, 1.0);
        match squared(r, p, &at, next, aim, budget, stop)? {
            Some(ball) => {
                at = ball;
                share = next;
                step = f64::min(2.0 * step, GROWN);
            }
            None if step > FINEST_CUT => step *= 0.5,
            None => return Ok(None),
        }
    }
    Ok(Some((at.centre, at.along)))
}

/// A ball on its size's path: its centre, the path's unit tangent there and its feet.
struct Ball {
    centre: Point3,
    along: Vec3,
    /// The path's direction against `m0 x m1` ([`super::centre_on`]'s tangent), once a ball is
    /// found.
    sense: Option<f64>,
    uv: [Point2; 2],
}

/// The ball of `share` of the size with `p` in the plane square to its path, from the ball
/// `from` of a smaller share: first in the plane through `p` square to `from`'s path, then a
/// step along its own path at a time until `(c - p) . t` is within `aim`, by the secant rule.
/// `None` where a ball is not found or its path has turned past square from `from`'s.
fn squared(
    r: &Read,
    p: Point3,
    from: &Ball,
    share: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Ball>, TraceError> {
    let offsets = r.offsets.map(|o| o * share);
    let (mut c, mut t, mut uv) = (from.centre, from.along, from.uv);
    let mut sense = from.sense;
    // a point of the plane the next ball stands in, and the last step with how far off square
    // the ball before it was
    let mut on = p;
    let mut before: Option<(f64, f64)> = None;
    for _ in 0..STEPS {
        let found = super::centre_on(
            &r.supports,
            &mut uv,
            offsets,
            if before.is_none() { c } else { on },
            on,
            t,
            r.scale,
            aim,
            budget,
            stop,
        );
        spent(budget, stop)?;
        let Some((x, tan)) = found else {
            return Ok(None);
        };
        // the path's tangent is the supports' normals crossed, of one sense all round a loop:
        // the edge gives it at the first ball
        let s = *sense.get_or_insert_with(|| if tan.dot(t) < 0.0 { -1.0 } else { 1.0 });
        t = tan * s;
        c = x;
        let off = (c - p).dot(t);
        if off.abs() <= aim {
            // the ball read again from its nearest feet: a foot searched for near the last one
            // can stop on a closed net's own edge, where the ball it gives touches nothing
            let Some(near) = touching_feet(&r.own, offsets, c, aim, budget, stop)? else {
                return Ok(None);
            };
            let ball = Ball {
                centre: c,
                along: t,
                sense,
                uv: near,
            };
            // a ball that turned further round is the path's other side, not the next ball
            return Ok((t.dot(from.along) >= super::CENTRE_TURN).then_some(ball));
        }
        let step = match before {
            Some((s, o)) if (off - o).abs() > 0.0 => -off * s / (off - o),
            _ => -off,
        };
        before = Some((step, off));
        on = c + t * step;
    }
    Ok(None)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// The planes square to a circle of radius 10 all pass through its axis: a ball short of the
    /// axis runs on with them, one past it runs back, however far to the side it stands.
    #[test]
    fn a_ball_past_the_edge_s_axis_of_curvature_runs_back() {
        let (p, bend) = (Point3::new(10.0, 0.0, 0.0), Vec3::new(-0.1, 0.0, 0.0));
        for z in [0.0, 25.0] {
            assert!(!runs_back(p, bend, Point3::new(30.0, 0.0, z)));
            assert!(!runs_back(p, bend, Point3::new(0.5, 0.0, z)));
            assert!(runs_back(p, bend, Point3::new(-0.5, 0.0, z)));
        }
    }

    /// An ellipse's quarter bends the tightest at its long axis' end (radius 4 there, 32 at the
    /// other): balls 3 inside the edge run on with its planes, balls 5 inside run back there alone.
    #[test]
    fn planes_fold_where_the_edge_bends_the_tightest() {
        let mm = scx_num::units::Length::from_mm;
        let frame = scx_num::frame::Frame::WORLD;
        let ellipse =
            scx_curve::Ellipse::new(frame, mm(16.0), mm(8.0), scx_num::frame::Sense::Forward)
                .unwrap();
        let (curve, over) = (Curve::Ellipse(ellipse), [-0.5, 1.5]);
        let inside = |by: f64| {
            let at = |p: Point3, d: Vec3| {
                let square = Vec3::new(-d.y, d.x, 0.0);
                p + square * (by / square.length())
            };
            let ends = over.map(|t| {
                let jet = curve.jet::<1>(t, Approach::Above);
                Some(at(jet.point, jet.d[0]))
            });
            folds(&curve, over, ends, |(p, d)| Ok(Some(at(p, d)))).unwrap()
        };
        assert!(!inside(3.0));
        assert!(inside(5.0));
        // no ball at the tightest bend: the farther end's stands for it
        let none_there = |by: f64| {
            let ends = over.map(|t| Some(curve.point(t) + Vec3::new(0.0, 0.0, by)));
            folds(&curve, over, ends, |_| Ok(None)).unwrap()
        };
        assert!(!none_there(3.0));
        assert!(none_there(5.0));
    }

    /// A link that ends at a knot past which its curve bends twenty times as tight (0.02 and 0.4
    /// a mm) is read on its own side of it: as a stretch of the whole curve, split off from it and
    /// with its parameter three times as fast. The whole curve folds.
    #[test]
    fn a_bend_past_the_link_s_end_is_not_the_link_s() {
        let points = vec![
            [-15.0, 1.0, 0.0],
            [-5.0, 0.0, 0.0],
            [5.0, 0.0, 0.0],
            [15.0, 20.0, 0.0],
        ];
        let over = |by: f64| {
            let knots = [0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0].map(|k| k * by);
            let knots = scx_nurbs::KnotVector::new(2, knots.to_vec()).unwrap();
            scx_nurbs::NurbsCurve::new(knots, points.clone(), None).unwrap()
        };
        let folds_on = |n: scx_nurbs::NurbsCurve<3>, [a, b]: [f64; 2]| {
            let curve = Curve::Nurbs(n.into());
            let at = |p: Point3, d: Vec3| p + Vec3::new(-d.y, d.x, 0.0) * (10.0 / d.length());
            let ends = [(a, Approach::Above), (b, Approach::Below)].map(|(t, side)| {
                let jet = curve.jet::<1>(t, side);
                Some(at(jet.point, jet.d[0]))
            });
            folds(&curve, [a, b], ends, |(p, d)| Ok(Some(at(p, d)))).unwrap()
        };
        assert!(!folds_on(over(1.0), [0.0, 1.0]));
        assert!(!folds_on(over(3.0), [0.0, 3.0]));
        assert!(!folds_on(over(1.0).split(1.0).unwrap().0, [0.0, 1.0]));
        assert!(folds_on(over(1.0), [0.0, 2.0]));
    }
}
