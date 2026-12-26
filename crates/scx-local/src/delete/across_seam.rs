// Written for solidcorex. Apache-2.0.
//! Gaps that lie inside one neighbour each, where the neighbour's own seam or a pole meets
//! them: a flat on a ball or a blind hole in a shaft, wherever the seam stands.
//!
//! A gap clear of the seam is a loop of its own on its neighbour, and [`super::close`] closes
//! it by taking that loop off. Where the seam crosses the gap, or a pole lies on its rim, the
//! gap's edges are part of the loop that runs along the seam, and taking them out leaves that
//! loop open. The pin extends the neighbour's surface, takes the face out of it and keeps the
//! piece on the gap's edges (`ext_surface_rebuild`, `trim_patches`), which its stitching joins
//! back to the face: the surface over the gap, its seam running through. So here each stretch of
//! the loop on the gap gives way to the seam over it:
//!
//! - **Between two points of the seam** ([`Ends::Along`]): the seam run on from one to the
//!   other, once each way, for the stretches on its two sides. The far point may be a pole.
//! - **Round the corner where two seams cross** ([`Ends::Corner`]: a ring torus's, its hole
//!   bored at the outermost point of its seam): both run on to the corner.
//! - **From a point back to itself** ([`Ends::Closed`]: the rim touches the seam, or goes
//!   through a pole the seam ends on): nothing; two parts of one pole become one.
//! - **From pole to pole** ([`Ends::Poles`]: half a ball, cut through its axis): one stretch
//!   stays as the seam, used once each way.
//!
//! A ball cut past its middle keeps a cap that holds no seam, or only a pole of one
//! ([`rest_of_ball`]): the whole sphere again, its seam put in the gap.
//!
//! All of it is read from the topology and exact: the seams run on along their own curves, and
//! every face stays on its surface. As for a loop taken off, no reach is asked of a gap inside
//! a face; the rest of a ball asks its new seam's, as a ball run on to its pole does
//! ([`super::extended::pole`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, EdgeUse, FaceId, LoopRecord, UseGeom, VertexId};
use scx_curve::Curve;
use scx_make::Bound as Trim;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::{
    Bound, DeleteUnsupported, Ins, Plan, Reach, edges_box, loop_cover, nth, out_reversed,
    outer_loop, pcurve_box, planned_reach, ruled, whole_loop,
};
use crate::error::{LocalCause, LocalDefect, LocalError};
use crate::replace::{Work, absent};

/// A stretch of a loop on the gap: its uses' places in order, and the uses before and after it.
pub(super) struct Stretch {
    pub(super) at: Vec<usize>,
    pub(super) before: EdgeUse,
    pub(super) after: EdgeUse,
    pub(super) from: VertexId,
    pub(super) to: VertexId,
}

/// How a cycle's stretches close (module docs).
pub(super) enum Ends {
    Along,
    Corner,
    Closed,
    Poles,
}

/// A cycle on one loop of one face that the face's seam or a pole meets.
pub(super) struct Met {
    pub(super) face: FaceId,
    pub(super) lp: usize,
    pub(super) stretches: Vec<Stretch>,
    pub(super) ends: Ends,
}

/// Plans the closure of `cycles`, each a loop of its own inside its neighbour or [`Met`]; `None`
/// where one is neither, or none is met (a loop alone is [`super::close`]'s).
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    let mut met = Vec::with_capacity(cycles.len());
    for c in cycles {
        met.push(if whole_loop(body, c) {
            if outer_loop(body, *nth(c, 0)?)? {
                return Ok(None);
            }
            None
        } else if let Some(m) = read(body, c)? {
            Some(m)
        } else {
            return Ok(None);
        });
    }
    if met.iter().all(Option::is_none) {
        return Ok(None);
    }
    // The seams' runs first: nothing is written where one does not reach.
    let mut runs = Vec::with_capacity(met.len());
    for m in &met {
        runs.push(match m {
            Some(m) => {
                let Some(r) = seam_runs(work, m)? else {
                    return Ok(None);
                };
                r
            }
            None => Runs::default(),
        });
    }
    let mut patch: Option<Extent3d> = None;
    for ((c, m), runs) in cycles.iter().zip(&met).zip(runs) {
        let cover = if let Some(m) = m {
            let cover = cover(work, m, c)?;
            write(body, m, runs, plan)?;
            cover
        } else {
            let b = *nth(c, 0)?;
            let rec = body
                .face(b.face)
                .ok_or_else(|| absent(b.face.into()))?
                .record();
            if !plan.drops.entry(b.face).or_default().insert(b.lp) {
                return Err(DeleteUnsupported::Interacting {
                    face: *nth(faces, 0)?,
                }
                .into());
            }
            plan.filled.insert((b.face, b.lp));
            loop_cover(body, work.held, &rec.surface, nth(&rec.loops, b.lp)?)?
        };
        patch = Some(patch.map_or(cover, |p| p.union(cover)));
    }
    Ok(patch.map(Reach::whole))
}

/// Whether `u` is a use of its face's own seam, or a collapsed one at a pole.
fn seam_or_pole(body: &Brep, u: &EdgeUse) -> Option<bool> {
    let e = body.edge(u.edge)?;
    if matches!(e.shape(), EdgeShape::Collapsed) {
        return Some(false);
    }
    let mut fins = e.fins();
    let (a, b) = (fins.next()?, fins.next()?);
    (a.face == b.face && fins.next().is_none()).then_some(true)
}

/// The cycle `c` read as [`Met`]: on one loop, each stretch between uses of the face's own seam
/// or of a pole, and closing in one of the four ways. `None` for any other.
fn read(body: &Brep, c: &[Bound]) -> Result<Option<Met>, LocalError> {
    let first = *nth(c, 0)?;
    if c.iter().any(|b| b.face != first.face || b.lp != first.lp) {
        return Ok(None);
    }
    let rec = body
        .face(first.face)
        .ok_or_else(|| absent(first.face.into()))?
        .record();
    let uses = &nth(&rec.loops, first.lp)?.uses;
    let n = uses.len();
    let gap: BTreeSet<usize> = c.iter().map(|b| b.pos).collect();
    let end = |u: &EdgeUse, sense: Sense| -> Result<VertexId, LocalError> {
        let e = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        Ok(e.geometry().end(sense))
    };
    let mut stretches = Vec::new();
    for &s in gap.iter().filter(|&&s| !gap.contains(&((s + n - 1) % n))) {
        let mut at = vec![s];
        let mut k = (s + 1) % n;
        while gap.contains(&k) {
            at.push(k);
            k = (k + 1) % n;
        }
        let before = nth(uses, (s + n - 1) % n)?.clone();
        let after = nth(uses, k)?.clone();
        if seam_or_pole(body, &before).is_none() || seam_or_pole(body, &after).is_none() {
            return Ok(None);
        }
        let from = end(&before, before.sense)?;
        let to = end(&after, after.sense.reversed())?;
        stretches.push(Stretch {
            at,
            before,
            after,
            from,
            to,
        });
    }
    let seam = |u: &EdgeUse| seam_or_pole(body, u) == Some(true);
    let ends = match &stretches[..] {
        // The rim touches the seam, or a pole on it: the uses either side are not the same one
        // edge turned back on itself (a rim round the axis, [`super::extended::pole`]).
        [s] if s.from == s.to && s.before.edge != s.after.edge => Ends::Closed,
        [s, t] if s.from == t.to && s.to == t.from && s.from != s.to => {
            let sides = [&s.before, &s.after, &t.before, &t.after];
            if !sides.into_iter().any(seam) {
                if !matches!(rec.surface, Surface::Sphere(_)) {
                    return Ok(None);
                }
                Ends::Poles
            } else if turns(body, s, t) {
                return Ok(None);
            } else {
                Ends::Along
            }
        }
        [a, b, _, _]
            if stretches
                .iter()
                .all(|s| seam(&s.before) && seam(&s.after) && s.from != s.to)
                && corner(a).is_some()
                && corner(b).is_some() =>
        {
            Ends::Corner
        }
        _ => return Ok(None),
    };
    Ok(Some(Met {
        face: first.face,
        lp: first.lp,
        stretches,
        ends,
    }))
}

/// The uv of a use's start and end.
fn uv_ends(u: &EdgeUse) -> [Point2; 2] {
    match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            match u.sense {
                Sense::Forward => [a, b],
                Sense::Reversed => [b, a],
            }
        }
        UseGeom::Point(p) => [*p; 2],
    }
}

/// Which way a seam's use runs in uv: along `v` (`u` held).
fn holds_u(u: &EdgeUse) -> bool {
    let [a, b] = uv_ends(u);
    (a.x - b.x).abs() < (a.y - b.y).abs()
}

/// Whether stretch `s` goes round the seam's turn, `t` being the one back: its two ends stand
/// nearer the seam's other side than each other. A pole's end stands on both.
fn turns(body: &Brep, s: &Stretch, t: &Stretch) -> bool {
    let seams = [&s.before, &s.after, &t.before];
    if seams.iter().any(|u| seam_or_pole(body, u) != Some(true)) {
        return false;
    }
    let across = holds_u(&s.before);
    if holds_u(&s.after) != across || holds_u(&t.before) != across {
        return true;
    }
    let held = |p: Point2| if across { p.x } else { p.y };
    let from = held(uv_ends(&s.before)[1]);
    let to = held(uv_ends(&s.after)[0]);
    let far = held(uv_ends(&t.before)[1]);
    (from - to).abs() >= (from - far).abs()
}

/// Where the seams either side of `s` cross, in uv, `s` going from one to the other: `None`
/// where both run the same way.
fn corner(s: &Stretch) -> Option<Point2> {
    let (a, b) = (uv_ends(&s.before)[1], uv_ends(&s.after)[0]);
    match (holds_u(&s.before), holds_u(&s.after)) {
        (true, false) => Some(Point2::new(a.x, b.y)),
        (false, true) => Some(Point2::new(b.x, a.y)),
        _ => None,
    }
}

/// A seam run on over the gap: its curve and interval, whether the run goes along the curve, and
/// where it goes from and to (`None` the corner).
pub(super) struct Run {
    pub(super) curve: Curve,
    pub(super) ivl: Extent1d,
    pub(super) sense: Sense,
    pub(super) from: VertexId,
    pub(super) to: Option<VertexId>,
}

impl Run {
    /// The run as a new edge of a [`Plan`]; an end at the corner stands at `from` until its
    /// vertex is made.
    pub(super) fn edge(self) -> (Curve, Extent1d, [VertexId; 2]) {
        let to = self.to.unwrap_or(self.from);
        let ends = match self.sense {
            Sense::Forward => [self.from, to],
            Sense::Reversed => [to, self.from],
        };
        (self.curve, self.ivl, ends)
    }
}

/// The new edges of a cycle, the corner they meet in, and what each stretch gives way to: new
/// edges by their place, each with its sense.
#[derive(Default)]
struct Runs {
    edges: Vec<Run>,
    corner: Option<Point3>,
    uses: Vec<Vec<(usize, Sense)>>,
}

/// Edge `e` run on past its end at `from` to `to`, along its own curve. `None` where the curve
/// does not reach there from that end, off the edge.
pub(super) fn run_on(
    work: &mut Work<'_, '_>,
    e: EdgeId,
    from: VertexId,
    (to, at): (Option<VertexId>, Point3),
) -> Result<Option<Run>, LocalError> {
    let edge = work.body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let (curve, old) = (curve.clone(), *interval);
    let [v0, v1] = edge.geometry().ends;
    // Another piece of the seam on the same curve states its own parameter there: taken as it
    // is, the pieces and the run join end to end.
    let stated = to.and_then(|v| {
        work.body.vertex(v)?.edges().find_map(|x| match x.shape() {
            EdgeShape::Curve {
                curve: c,
                interval: i,
            } if x.id() != e && *c == curve => {
                let [w0, w1] = x.geometry().ends;
                (w0 != w1).then_some(if w0 == v { i.min() } else { i.max() })
            }
            _ => None,
        })
    });
    let t = if let Some(t) = stated {
        t
    } else {
        let inv = work.foot_on(&curve, at)?;
        let foot = inv.foot();
        if foot.distance > work.tol {
            return Ok(None);
        }
        foot.at
    };
    let period = curve.domain().period();
    let (ivl, sense) = if from == v1 && from != v0 {
        let t = period.map_or(t, |p| old.max() + (t - old.max()).rem_euclid(p));
        (Extent1d::new(old.max(), t), Sense::Forward)
    } else if from == v0 && from != v1 {
        let t = period.map_or(t, |p| old.min() - (old.min() - t).rem_euclid(p));
        (Extent1d::new(t, old.min()), Sense::Reversed)
    } else {
        return Ok(None);
    };
    // A point on the edge itself is a turn on, past its other end.
    let free = period.map_or(f64::INFINITY, |p| p - old.length());
    let near = free * (1.0 + 4.0 * f64::EPSILON) + 4.0 * f64::EPSILON;
    Ok(ivl
        .filter(|i| i.length() > 0.0 && i.length() <= near)
        .map(|ivl| Run {
            curve,
            ivl,
            sense,
            from,
            to,
        }))
}

/// The new edges that close `m`'s stretches; `None` where a seam does not reach.
fn seam_runs(work: &mut Work<'_, '_>, m: &Met) -> Result<Option<Runs>, LocalError> {
    let body = work.body;
    let place = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let mut runs = Runs::default();
    match m.ends {
        Ends::Closed | Ends::Poles => runs.uses = vec![Vec::new(); m.stretches.len()],
        Ends::Along => {
            let s = nth(&m.stretches, 0)?;
            // The seam on at one end at least; the other may be a pole.
            let run = if seam_or_pole(body, &s.before) == Some(true) {
                run_on(work, s.before.edge, s.from, (Some(s.to), place(s.to)?))?
            } else {
                run_on(work, s.after.edge, s.to, (Some(s.from), place(s.from)?))?
            };
            let Some(run) = run else {
                return Ok(None);
            };
            let there = if run.from == s.from {
                run.sense
            } else {
                run.sense.reversed()
            };
            runs.edges.push(run);
            runs.uses = vec![vec![(0, there)], vec![(0, there.reversed())]];
        }
        Ends::Corner => {
            let surface = body
                .face(m.face)
                .ok_or_else(|| absent(m.face.into()))?
                .surface()
                .clone();
            let mut meet: Option<Point3> = None;
            for s in &m.stretches {
                let Some(uv) = corner(s) else {
                    return Ok(None);
                };
                let p = surface.point(uv);
                if meet.is_some_and(|q| q.distance(p) > work.tol) {
                    return Ok(None);
                }
                let o = *meet.get_or_insert(p);
                let Some(run) = run_on(work, s.before.edge, s.from, (None, o))? else {
                    return Ok(None);
                };
                runs.edges.push(run);
            }
            for s in &m.stretches {
                let at = |v: VertexId| runs.edges.iter().position(|r| r.from == v);
                let (Some(i), Some(j)) = (at(s.from), at(s.to)) else {
                    return Ok(None);
                };
                let (a, b) = (nth(&runs.edges, i)?.sense, nth(&runs.edges, j)?.sense);
                runs.uses.push(vec![(i, a), (j, b.reversed())]);
            }
            runs.corner = meet;
        }
    }
    Ok(Some(runs))
}

/// `m`'s loop edited in `plan`: `runs` in place of its stretches.
fn write(body: &Brep, m: &Met, runs: Runs, plan: &mut Plan) -> Result<(), LocalError> {
    let rec = body
        .face(m.face)
        .ok_or_else(|| absent(m.face.into()))?
        .record();
    let uses = &nth(&rec.loops, m.lp)?.uses;
    let base = plan.edges.len();
    let mut slots = Vec::new();
    for (k, r) in runs.edges.into_iter().enumerate() {
        if r.to.is_none() {
            let far = match r.sense {
                Sense::Forward => 1,
                Sense::Reversed => 0,
            };
            slots.push((base + k, far));
        }
        plan.seams.insert(r.from);
        plan.seams.extend(r.to);
        plan.edges.push(r.edge());
    }
    if let Some(p) = runs.corner {
        plan.fresh.push((p, slots));
    }
    let flip = out_reversed(body, m.face)?;
    let ed = plan.edits.entry((m.face, m.lp)).or_default();
    for (i, s) in m.stretches.iter().enumerate() {
        let mut list: Vec<(Ins, Sense)> = nth(&runs.uses, i)?
            .iter()
            .map(|&(k, sense)| (Ins::New(base + k), sense))
            .collect();
        if matches!(m.ends, Ends::Poles) {
            // The first stretch stays, and stands for the seam on its other side too.
            let kept = nth(&m.stretches, 0)?;
            if i == 0 {
                continue;
            }
            for &k in kept.at.iter().rev() {
                let u = nth(uses, k)?;
                list.push((Ins::Old(u.edge), u.sense.reversed()));
            }
            for &k in &kept.at {
                plan.kept.insert(nth(uses, k)?.edge);
            }
        }
        ed.out.extend(s.at.iter().copied());
        // The edits are read the way out ([`super::apply`]).
        if flip {
            list.reverse();
            for (_, sense) in &mut list {
                *sense = sense.reversed();
            }
        }
        ed.new.entry(*nth(&s.at, 0)?).or_default().extend(list);
        // Two parts of a pole side by side are one.
        if matches!(m.ends, Ends::Closed)
            && [&s.before, &s.after]
                .iter()
                .all(|u| seam_or_pole(body, u) == Some(false))
        {
            let n = uses.len();
            let last = *s.at.last().ok_or(LocalDefect::Boundary)?;
            ed.out.insert((last + 1) % n);
            plan.unused.insert(s.after.edge);
        }
        for u in [&s.before, &s.after] {
            if seam_or_pole(body, u) == Some(true) {
                plan.open.insert(u.edge);
            }
        }
    }
    plan.touched.insert(m.face);
    Ok(())
}

/// A box over the part of `m`'s surface inside cycle `c`, as [`loop_cover`] gives it for a loop.
pub(super) fn cover(work: &Work<'_, '_>, m: &Met, c: &[Bound]) -> Result<Extent3d, LocalError> {
    let body = work.body;
    let rec = body
        .face(m.face)
        .ok_or_else(|| absent(m.face.into()))?
        .record();
    let uses = &nth(&rec.loops, m.lp)?.uses;
    if ruled(&rec.surface) {
        let on: Vec<EdgeUse> = c
            .iter()
            .map(|b| nth(uses, b.pos).cloned())
            .collect::<Result<_, _>>()?;
        return edges_box(body, work.held, &on);
    }
    let domain = rec.surface.domain();
    let boxed = |uv: Extent2d| {
        work.held
            .surface(&rec.surface, uv)
            .ok_or_else(|| LocalError::from(LocalDefect::NoBox))
    };
    if matches!(m.ends, Ends::Poles) {
        let lp = nth(&rec.loops, m.lp)?;
        return boxed(between_poles(&rec.surface, lp, &m.stretches)?);
    }
    // The rim's uv in one window: each edge moved by whole turns onto the end of the one before
    // it, from past the pole on, where the rim's two ends stand apart.
    let pole = |v: VertexId| {
        body.vertex(v)
            .is_some_and(|x| x.edges().any(|e| matches!(e.shape(), EdgeShape::Collapsed)))
    };
    let start = c.iter().position(|b| pole(b.from)).unwrap_or(0);
    let turn = |gap: f64, p: Option<f64>| p.map_or(0.0, |p| (gap / p).round() * p);
    let mut last: Option<Point2> = None;
    let mut over: Option<Extent2d> = None;
    for k in 0..c.len() {
        let b = nth(c, (start + k) % c.len())?;
        let u = nth(uses, b.pos)?;
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            return Err(LocalDefect::NoBox.into());
        };
        let [p, q] = {
            let [p, q] = uv_ends(u);
            if b.sense == u.sense { [p, q] } else { [q, p] }
        };
        let (dx, dy) = last.map_or((0.0, 0.0), |l| {
            (
                turn(l.x - p.x, domain.u.period()),
                turn(l.y - p.y, domain.v.period()),
            )
        });
        let e = pcurve_box(curve, *interval, &rec.surface)?;
        let moved = Extent2d::from_corners(
            Point2::new(e.x_min() + dx, e.y_min() + dy),
            Point2::new(e.x_max() + dx, e.y_max() + dy),
        )
        .ok_or(LocalDefect::NoBox)?;
        over = Some(over.map_or(moved, |o| o.union(moved)));
        last = Some(Point2::new(q.x + dx, q.y + dy));
    }
    boxed(over.ok_or(LocalDefect::NoBox)?)
}

/// The uv box over all that a sphere's face leaves open between its two stretches from pole to
/// pole. The stretches need not be meridians: the gap reaches, at one height or another, from the
/// least `u` of the face's far side to the greatest of its near side a turn on. The outer loop
/// runs counter-clockwise in uv, so the far side is the stretch that runs up. The two sides are
/// read in the one lift the loop closes in, which a side over a whole turn no longer states
/// ([`pcurve_box`]). The whole sphere where one is that wide, where the loop is not proved to run
/// so, or where the stretches do not run one up and one down.
fn between_poles(
    surface: &Surface,
    lp: &LoopRecord,
    stretches: &[Stretch],
) -> Result<Extent2d, LocalError> {
    let domain = surface.domain();
    let ParamDomain::Periodic {
        period: turn, base, ..
    } = domain.u
    else {
        return Err(LocalDefect::NoBox.into());
    };
    let ParamDomain::Bounded(high) = domain.v else {
        return Err(LocalDefect::NoBox.into());
    };
    let (mut far, mut near) = (None, None);
    for s in stretches {
        let mut over: Option<Extent2d> = None;
        for &k in &s.at {
            let UseGeom::Pcurve { curve, interval } = &nth(&lp.uses, k)?.geom else {
                return Err(LocalDefect::NoBox.into());
            };
            let b = pcurve_box(curve, *interval, surface)?;
            over = Some(over.map_or(b, |o| o.union(b)));
        }
        let first = nth(&lp.uses, *nth(&s.at, 0)?)?;
        let last = nth(&lp.uses, *s.at.last().ok_or(LocalDefect::Boundary)?)?;
        let side = if uv_ends(first)[0].y < uv_ends(last)[1].y {
            &mut far
        } else {
            &mut near
        };
        *side = over;
    }
    let gap = match (far, near) {
        (Some(far), Some(near)) if lp.is_outer(surface) == Some(true) => {
            if far.x_length() < turn && near.x_length() < turn {
                let end = (Ivl::from(near.x_max()) + Ivl::from(turn)).hi;
                Extent1d::new(far.x_min(), end).filter(|g| g.length() < turn)
            } else {
                None
            }
        }
        _ => None,
    };
    let u = gap
        .or_else(|| Extent1d::new(base, base + turn))
        .ok_or(LocalDefect::NoBox)?;
    Ok(Extent2d::from_intervals(u, high))
}

/// Plans the closure of a gap `c` round a ball's cap that holds no seam: the whole rim of a
/// sphere's face, its outer loop, or that loop but for the part of a pole the rim goes through.
/// The gap holds the rest of the sphere, so the face closes over it as the whole sphere's does:
/// its seam from pole to pole, both poles, and back, the seam on the sphere's own where the
/// gap holds that and else in the middle of the turn the cap leaves. `None` for any other cycle.
/// The pin's extended sphere less the cap is the same (`analytic_extended_sides` leaves the
/// closed turn and runs the meridians to the poles).
pub(super) fn rest_of_ball(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    limits: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    let first = *nth(c, 0)?;
    if c.iter().any(|b| b.face != first.face || b.lp != first.lp) {
        return Ok(None);
    }
    let rec = body
        .face(first.face)
        .ok_or_else(|| absent(first.face.into()))?
        .record();
    let Surface::Sphere(ball) = &rec.surface else {
        return Ok(None);
    };
    let uses = &nth(&rec.loops, first.lp)?.uses;
    let gap: BTreeSet<usize> = c.iter().map(|b| b.pos).collect();
    let rest: Vec<usize> = (0..uses.len()).filter(|k| !gap.contains(k)).collect();
    // The pole's part left, and which pole.
    let [south, north] = ball.poles();
    let left = match rest[..] {
        [] if outer_loop(body, first)? => None,
        [k] if seam_or_pole(body, nth(uses, k)?) == Some(false) => {
            let u = nth(uses, k)?;
            let e = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            let v = e.geometry().ends[0];
            let at = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
            Some((
                v,
                usize::from(at.distance(north.point) < at.distance(south.point)),
            ))
        }
        _ => return Ok(None),
    };
    let (Some(uv), Some(turn)) = (rec.uv_extent(), rec.surface.domain().u.period()) else {
        return Err(LocalDefect::NoBox.into());
    };
    let (lo, hi) = (uv.x_min(), uv.x_max());
    // The sphere's own seam stands at whole turns.
    let own = (hi / turn).ceil() * turn;
    let at = if own <= lo + turn {
        own
    } else {
        0.5 * (hi + lo + turn)
    };
    let whole = Extent2d::from_corners(Point2::new(at, south.v), Point2::new(at + turn, north.v))
        .ok_or(LocalDefect::NoBox)?;
    let made = scx_make::face(&rec.surface, &Trim::Box(whole), cx)
        .map_err(|e| LocalError::from(LocalCause::Boundary(e)))?;
    let seam = made.body.edges().find_map(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
        EdgeShape::Collapsed => None,
    });
    let (curve, ivl) = seam.ok_or(LocalDefect::Boundary)?;
    let up =
        curve.point(ivl.min()).distance(south.point) < curve.point(ivl.max()).distance(south.point);
    // The seam from south to north, and its slot at each pole.
    let (up, slot) = if up {
        (Sense::Forward, [0, 1])
    } else {
        (Sense::Reversed, [1, 0])
    };
    let idx = plan.edges.len();
    let any = first.from;
    let mut ends = [any; 2];
    let mut poles: [Option<Ins>; 2] = [None; 2];
    for (p, pole) in [south, north].into_iter().enumerate() {
        let s = *nth(&slot, p)?;
        if let Some((v, k)) = left
            && k == p
        {
            if let Some(e) = ends.get_mut(s) {
                *e = v;
            }
            continue;
        }
        plan.fresh.push((pole.point, vec![(idx, s)]));
        if let Some(x) = poles.get_mut(p) {
            *x = Some(Ins::Pole(plan.poles.len()));
        }
        plan.poles.push((idx, s));
    }
    plan.edges.push((curve, ivl, ends));
    let grown = [(vec![first.face], vec![idx])];
    planned_reach(work, faces, (&grown, &BTreeSet::new()), limits, plan)?;
    let [s, n] = poles;
    let (up, down) = ((Ins::New(idx), up), (Ins::New(idx), up.reversed()));
    let pole = |p: Option<Ins>| p.map(|p| (p, Sense::Forward));
    // South, up, north, down: from past the pole that stays, where one does. The loop reads the
    // same turned over.
    let list = match left {
        Some((_, 1)) => [Some(down), pole(s), Some(up), None],
        Some(_) => [Some(up), pole(n), Some(down), None],
        None => [pole(s), Some(up), pole(n), Some(down)],
    };
    let flip = out_reversed(body, first.face)?;
    let mut list: Vec<(Ins, Sense)> = list.into_iter().flatten().collect();
    if flip {
        list.reverse();
        for (_, sense) in &mut list {
            *sense = sense.reversed();
        }
    }
    let ed = plan.edits.entry((first.face, first.lp)).or_default();
    ed.out.extend(gap.iter().copied());
    ed.new
        .entry(*gap.first().ok_or(LocalDefect::Boundary)?)
        .or_default()
        .extend(list);
    plan.touched.insert(first.face);
    let reach = work
        .held
        .surface(&rec.surface, whole)
        .ok_or(LocalDefect::NoBox)?;
    Ok(Some(Reach::whole(reach)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use scx_curve::{Curve2, Line2};
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    use scx_surface::Sphere;

    use super::*;

    /// The face of a ball between a side that runs up from `u = up[0]` to `up[1]` and one that runs
    /// down from `down[0]` to `down[1]`, straight in uv, moved by `lift` turns: the uv box of what
    /// it leaves open.
    fn open(ball: &Surface, up: [f64; 2], down: [f64; 2], lift: f64) -> Extent2d {
        let side = |id: u32, from: Point2, to: Point2| {
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(Line2::through(from, to).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            EdgeUse::new(EdgeId::from_raw(id), Sense::Forward, geom)
        };
        let pole = |id: u32, u: f64, v: f64| {
            let geom = UseGeom::Point(Point2::new(u + lift, v));
            EdgeUse::new(EdgeId::from_raw(id), Sense::Forward, geom)
        };
        let at = |u: f64, v: f64| Point2::new(u + lift, v);
        let lp = LoopRecord::new(vec![
            side(0, at(up[0], 0.0), at(up[1], 1.0)),
            pole(1, up[1], 1.0),
            side(2, at(down[0], 1.0), at(down[1], 0.0)),
            pole(3, down[1], 0.0),
        ]);
        assert_eq!(lp.is_outer(ball), Some(true));
        let stretch = |k: usize, before: usize, after: usize| Stretch {
            at: vec![k],
            before: lp.uses.get(before).unwrap().clone(),
            after: lp.uses.get(after).unwrap().clone(),
            from: VertexId::from_raw(0),
            to: VertexId::from_raw(1),
        };
        between_poles(ball, &lp, &[stretch(0, 3, 1), stretch(2, 1, 3)]).unwrap()
    }

    /// A side that goes a whole turn round on its way up: its box says nothing of the lift the
    /// other side is in, so the whole ball is taken, wherever the loop's turns are counted from. A
    /// point left open half way up is held. Beside it a pair of plain meridians, a quarter turn
    /// kept, whose gap is the other three quarters in every lift.
    #[test]
    fn a_side_that_winds_a_whole_turn_leaves_the_whole_ball() {
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let ball = Sphere::new(at, Length::from_mm(10.0), Sense::Forward).unwrap();
        let ball = Surface::Sphere(ball);
        for lift in [-1.0, 0.0, 1.0, 2.0] {
            let uv = open(&ball, [-0.875, 0.125], [-0.75, -0.9375], lift);
            assert!(uv.x_length() >= 1.0, "{lift}: {uv:?}");
            assert_eq!((uv.y_min(), uv.y_max()), (0.0, 1.0));
            let left = ball.point(Point2::new(-0.25, 0.5));
            assert!(ball.box_over(uv).unwrap().contains_point(left, 0.0));

            let uv = open(&ball, [0.25, 0.25], [0.0, 0.0], lift);
            assert!(uv.x_min() <= 0.25 + lift && uv.x_max() >= 1.0 + lift);
            assert!(uv.x_length() < 0.75 + 1e-12, "{lift}: {uv:?}");
        }
    }
}
