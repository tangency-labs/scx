// Written for solidcorex. Apache-2.0.
//! A ring's gap that a seam or a division of its neighbours runs into: the round at the foot of
//! a pipe, taken off a wall whose seam, or the edge between two of whose faces, crosses it.
//!
//! Clear of any such edge the round's two rails are a cycle of their own each, and [`super::ring`]
//! closes them to the edge where the two neighbours meet. Where a seam runs into the round, its
//! wall's rail is part of the loop along the seam, and [`super::band`] closes it only where the
//! other neighbour is met on a loop whole. Here the seam stays where it is and is run on along
//! its own curve over the gap:
//!
//! - **The wall** is the cycle on one or more faces, cut at each vertex a kept edge (a *spoke*)
//!   ends at: the wall's own seam, or the division between two of its faces. The **cap** is the
//!   cycle on one face, with a spoke where its own seam ends.
//! - **A spoke the other neighbour cuts** runs on to its surface, and the new edge has a vertex
//!   there. Two spokes that are one line over the gap (a seam the round runs over) are met on
//!   that line between them alone, each at the crossing nearest it.
//! - **A line the other neighbour does not reach**, or touches in one point (the round's foot
//!   reaches the seam, the pipe does not), runs through whole. The new edge is then a loop of its
//!   own on the face it lies in. A rail that only touches the seam leaves nothing between its two
//!   spokes.
//!
//! The new edge runs along the section of each face of the wall with the cap, from vertex to
//! vertex, one edge each. Every face stays on its surface and no seam is turned. A neighbour on
//! a net is met on the net's own domain: the round lies on it already, and continued past an end it
//! may lie over the face beyond a division, or fold over at a pole.
//!
//! **Not built** (`None`, the gap refused as before): both cycles on several faces, a vertex of a
//! rail with more spokes than these, a wall of which some lines are cut and others not, a spoke
//! that does not reach the other neighbour, a net that ends short of the new edge, and a section
//! that is not one curve from vertex to vertex.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::cert::{Mark, Proofs, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_ssi::analytic::{Contact, IntersectionCurve};
use scx_surface::{Surface, SurfaceError};

use super::across_seam::{Run as SeamRun, run_on};
use super::cut_edges::one_curve;
use super::mouths::closed_from;
use super::{
    Bound, DeleteRefusal, Drawn, Extended, Ins, NewLoop, Plan, Reach, Run, arc_over_seam,
    bound_use, closed_near, extend, face_curves, gap_edge, grown_reach, growth, metered,
    nearest_run, nth, oriented_arc, placed, rail_sense, run_mid, shared_ok, spoke_curve, standing,
    within,
};
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::replace::{NewCurve, Sampled, Taken, Work, absent};

/// A cycle cut into runs at its spokes.
struct Side {
    runs: Vec<Run>,
    ends: Ends,
}

/// The spokes of a [`Side`].
enum Ends {
    /// None: the gap alone meets every vertex of the cycle, which is one run.
    Free,
    /// One at the end of each run.
    Spokes(Vec<EdgeId>),
    /// Two at the one vertex a rail touches a seam in, the seam's two pieces.
    Touch([EdgeId; 2]),
}

/// How a side's spokes close.
enum Closed {
    /// Nothing to run on ([`Ends::Free`]).
    Free,
    /// The spoke at the end of each run, on its curve, to a point of the new edge.
    Cut(Vec<(EdgeId, Curve, Point3)>),
    /// The one line through both spokes, whole over the gap.
    Through(SeamRun, [EdgeId; 2]),
    /// As [`Ends::Touch`].
    Touch([EdgeId; 2]),
}

/// A piece of the new edge, run the way the wall's cycle runs.
struct Piece {
    face: FaceId,
    /// The wall's run it stands for; `None` on a loop of its own.
    run: Option<usize>,
    curve: Curve,
    ivl: Extent1d,
    /// The vertices it goes from and to; `None` a new one.
    ends: [Option<VertexId>; 2],
}

/// The sections of the wall's faces with the cap, with the record of what a sampled trace took.
struct Sections {
    cap: Surface,
    of: BTreeMap<FaceId, Vec<IntersectionCurve>>,
    record: Option<Arc<Recorded>>,
    unbuilt: Vec<Mark>,
}

/// Where the closure's vertices go.
#[derive(Default)]
struct Places {
    at: BTreeMap<VertexId, Point3>,
    merges: BTreeMap<VertexId, VertexId>,
}

/// Plans the closure of a ring's two cycles (module docs), else `old`: the cause the gap had
/// before. A refusal on the way keeps `old`, as a band's does ([`super::banded`]), but for a reach
/// the closure needs more of.
pub(super) fn or(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    reach: &BTreeMap<FaceId, Length>,
    (plan, proofs): (&mut Plan, Proofs),
    old: LocalError,
) -> Result<Reach, LocalError> {
    // ([`take`] takes them away; the closures asked after this one read them)
    let wide = work.wide.clone();
    let made = close(work, faces, cycles, reach, (plan, proofs));
    if !matches!(made, Ok(Some(_))) {
        work.wide = wide;
    }
    match made {
        Ok(Some(r)) => Ok(r),
        Err(
            e @ LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
                ..
            })),
        ) => Err(e),
        // (a meet the intersector does not decide is no defect of the body)
        Ok(None)
        | Err(
            LocalError::Refused(_)
            | LocalError::Unsupported(_)
            | LocalError::Defect(LocalDefect::Surface(
                SurfaceError::NurbsIntersection | SurfaceError::Undecided { .. },
            )),
        ) => Err(old),
        Err(e) => Err(e),
    }
}

/// Plans the closure, or `None` where the cycles are not such a ring.
fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    reach: &BTreeMap<FaceId, Length>,
    (plan, proofs): (&mut Plan, Proofs),
) -> Result<Option<Reach>, LocalError> {
    let [c0, c1] = cycles else { return Ok(None) };
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let Some(a) = read(work, &gone, c0)? else {
        return Ok(None);
    };
    let Some(b) = read(work, &gone, c1)? else {
        return Ok(None);
    };
    let Some((wall, cap)) = wall_and_cap(a, b) else {
        return Ok(None);
    };
    let cap_face = nth(&cap.runs, 0)?.face;
    let on: BTreeSet<FaceId> = wall.runs.iter().map(|r| r.face).collect();
    if !take(work, &on, cap_face)? {
        return Ok(None);
    }
    let cap_surface = work.surface_of(cap_face)?.clone();
    let wall_ends = ends(work, plan, &wall, &mut |work, c, over, old| {
        Ok(reached(work, c, over, old, &cap_surface)?.first().copied())
    })?;
    let Some(wall_ends) = wall_ends else {
        return Ok(None);
    };
    let Some(sections) = sections(work, &wall, cap_face, proofs)? else {
        return Ok(None);
    };
    let ring = match &wall_ends {
        Closed::Cut(at) => pieces(work, &wall, at, &sections)?,
        _ => lone(work, &wall, &wall_ends, &sections, None)?.map(|p| vec![p]),
    };
    let Some(mut ring) = ring else {
        return Ok(None);
    };
    // The cap's spokes, met on the new edge.
    let mut surfaces = Vec::with_capacity(on.len());
    for f in &on {
        surfaces.push((*f, work.surface_of(*f)?.clone()));
    }
    let cap_ends = ends(work, plan, &cap, &mut |work, c, over, old| {
        let mut best: Option<Point3> = None;
        for (f, s) in &surfaces {
            for q in reached(work, c, over, old, s)? {
                let mut held = false;
                for p in ring.iter().filter(|p| p.face == *f) {
                    super::rebuild::pay(work)?;
                    held = held || p.ends_at(work, q) || p.param(work, q)?.is_some();
                }
                if held && best.is_none_or(|p| q.distance(old) < p.distance(old)) {
                    best = Some(q);
                }
            }
        }
        Ok(best)
    })?;
    let Some(cap_ends) = cap_ends else {
        return Ok(None);
    };
    let mut places = Places::default();
    let mut spokes: Vec<(EdgeId, Curve)> = Vec::new();
    if let Closed::Cut(at) = &wall_ends {
        for (r, (e, c, p)) in wall.runs.iter().zip(at) {
            places.at.insert(r.junction, *p);
            spokes.push((*e, c.clone()));
        }
    }
    if let Closed::Cut(at) = &cap_ends {
        for (r, (e, c, q)) in cap.runs.iter().zip(at) {
            spokes.push((*e, c.clone()));
            // A vertex of the wall's there already is the cap's too.
            metered(work.budget, work.stop, places.at.len() as u64)?;
            let held = places.at.iter().find(|(_, p)| p.distance(*q) <= work.tol);
            if let Some((v, _)) = held {
                places.merges.insert(r.junction, *v);
                continue;
            }
            if places.at.is_empty() {
                // A loop of its own starts at the first.
                let root = Some((r.junction, *q));
                let Some(p) = lone(work, &wall, &wall_ends, &sections, root)? else {
                    return Ok(None);
                };
                ring = vec![p];
            } else if !cut(work, &mut ring, r.junction, *q)? {
                return Ok(None);
            }
            places.at.insert(r.junction, *q);
        }
    }
    let mut moved = places.at.clone();
    for (v, w) in &places.merges {
        moved.insert(*v, *places.at.get(w).ok_or(LocalDefect::Boundary)?);
    }
    // An edge that ends on the gap twice is one spoke.
    let mut seen = BTreeSet::new();
    let mut once = spokes;
    once.retain(|(e, _)| seen.insert(*e));
    let Some(extended) = extend(work, &once, &moved, &placed(plan))? else {
        return Ok(None);
    };
    let mut drawn: Vec<Drawn> = places.at.values().map(|p| Drawn::Point(*p)).collect();
    let runs = [&wall_ends, &cap_ends];
    let grown = gained(
        work,
        faces,
        (&on, cap_face),
        &ring,
        (&extended, runs),
        reach,
        plan,
    )?;
    drawn.extend(
        grown
            .into_iter()
            .map(|(_, c, lo, hi)| Drawn::Run(c, lo, hi)),
    );
    let mut parts = Vec::with_capacity(drawn.len());
    for d in &drawn {
        parts.push(match d {
            Drawn::Point(p) => work.held.hull([*p]).ok_or(LocalDefect::NoBox)?,
            Drawn::Run(c, lo, hi) => work.held.curve(c, *lo, *hi)?,
        });
    }
    for f in on.iter().chain([&cap_face]) {
        plan.touched.insert(*f);
        if let Some(w) = work.wide.get(f) {
            plan.wide.insert(*f, w.clone());
        }
    }
    write(
        plan,
        [(&wall, wall_ends), (&cap, cap_ends)],
        ring,
        sections,
        places,
    )?;
    plan.spokes.extend(extended);
    Ok(Some(Reach {
        parts,
        split: true,
        fine: false,
        core: None,
        pieces: Vec::new(),
        band: None,
        tips: Vec::new(),
        drawn,
    }))
}

/// The wall and the cap of two sides: the cap is on one face; of two such, the one with fewer
/// runs.
fn wall_and_cap(a: Side, b: Side) -> Option<(Side, Side)> {
    let one = |s: &Side| {
        s.runs
            .windows(2)
            .all(|w| matches!(w, [p, q] if p.face == q.face))
    };
    let met = |s: &Side| match &s.ends {
        Ends::Free => 0,
        Ends::Spokes(e) => e.len(),
        Ends::Touch(_) => 2,
    };
    match (one(&a), one(&b)) {
        (true, true) if met(&a) < met(&b) => Some((b, a)),
        (true, false) => Some((b, a)),
        (_, true) => Some((a, b)),
        (false, false) => None,
    }
}

/// Whether the faces are ones this closes: the cap not on the wall, every face between the same
/// two shells, on an analytic or a NURBS surface, the net over its own domain (module docs).
fn take(work: &mut Work<'_, '_>, wall: &BTreeSet<FaceId>, cap: FaceId) -> Result<bool, LocalError> {
    let body = work.body;
    let shells = |f: FaceId| -> Result<_, LocalError> {
        Ok(body.face(f).ok_or_else(|| absent(f.into()))?.record().sides)
    };
    let sides = shells(cap)?;
    if wall.contains(&cap) {
        return Ok(false);
    }
    for f in wall.iter().chain([&cap]) {
        let own = shells(*f)?;
        if own != sides && own != [sides[1], sides[0]] {
            return Ok(false);
        }
        let s = work.surface_of(*f)?;
        if matches!(s, Surface::Nurbs(_)) {
            // (what an earlier closure continued)
            work.wide.remove(f);
        } else if !s.is_analytic() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The cycle `c` cut at its spokes; `None` where it is not a [`Side`]. A unit a bound and an edge
/// at its vertices.
fn read(
    work: &mut Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    c: &[Bound],
) -> Result<Option<Side>, LocalError> {
    let body = work.body;
    let mut met: Vec<(usize, Vec<EdgeId>)> = Vec::new();
    for (i, b) in c.iter().enumerate() {
        let vx = body.vertex(b.to).ok_or_else(|| absent(b.to.into()))?;
        metered(work.budget, work.stop, 1)?;
        let mut off: Vec<EdgeId> = Vec::new();
        for e in vx.edges() {
            metered(work.budget, work.stop, 1)?;
            if !e.fins().any(|f| gone.contains(&f.face)) && !off.contains(&e.id()) {
                off.push(e.id());
            }
        }
        if !off.is_empty() {
            met.push((i, off));
        }
    }
    let n = c.len();
    let Some(&(last, _)) = met.last() else {
        let first = *nth(c, 0)?;
        return Ok(c.iter().all(|b| b.face == first.face).then(|| Side {
            runs: vec![Run {
                face: first.face,
                bounds: c.to_vec(),
                junction: first.from,
            }],
            ends: Ends::Free,
        }));
    };
    let mut runs = Vec::with_capacity(met.len());
    let mut start = (last + 1) % n;
    for (i, _) in &met {
        let count = (i + n - start) % n + 1;
        let bounds: Vec<Bound> = (0..count)
            .map(|k| nth(c, (start + k) % n).copied())
            .collect::<Result<_, _>>()?;
        let first = *nth(&bounds, 0)?;
        if bounds.iter().any(|b| b.face != first.face) {
            return Ok(None);
        }
        runs.push(Run {
            face: first.face,
            bounds,
            junction: nth(c, *i)?.to,
        });
        start = (i + 1) % n;
    }
    if let [(_, off)] = &met[..]
        && let [a, b] = off[..]
    {
        return Ok(Some(Side {
            runs,
            ends: Ends::Touch([a, b]),
        }));
    }
    let mut spokes = Vec::with_capacity(met.len());
    for (k, (_, off)) in met.iter().enumerate() {
        let [e] = off[..] else { return Ok(None) };
        let (f, g) = (nth(&runs, k)?.face, nth(&runs, (k + 1) % met.len())?.face);
        let fins: Vec<FaceId> = body
            .edge(e)
            .ok_or_else(|| absent(e.into()))?
            .fins()
            .map(|x| x.face)
            .collect();
        if fins != [f, g] && fins != [g, f] {
            return Ok(None);
        }
        spokes.push(e);
    }
    Ok(Some(Side {
        runs,
        ends: Ends::Spokes(spokes),
    }))
}

/// Where a spoke's curve, over the interval if one is given, first meets the other neighbour.
type Meet<'m> = dyn FnMut(&mut Work<'_, '_>, &Curve, Option<Extent1d>, Point3) -> Result<Option<Point3>, LocalError>
    + 'm;

/// How the spokes of `side` close, `meet` telling where one meets the other neighbour; `None`
/// where they do not.
fn ends(
    work: &mut Work<'_, '_>,
    plan: &Plan,
    side: &Side,
    meet: &mut Meet<'_>,
) -> Result<Option<Closed>, LocalError> {
    let body = work.body;
    let place = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let spokes = match &side.ends {
        Ends::Free => return Ok(Some(Closed::Free)),
        Ends::Touch(pair) => {
            return Ok(one_curve(work, pair[0], pair[1])?.then_some(Closed::Touch(*pair)));
        }
        Ends::Spokes(spokes) => spokes,
    };
    let mut curves = Vec::with_capacity(spokes.len());
    for (r, e) in side.runs.iter().zip(spokes) {
        if !shared_ok(body, plan, *e, r.junction)? {
            return Ok(None);
        }
        let edge = body.edge(*e).ok_or_else(|| absent((*e).into()))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        curves.push(spoke_curve(work, *e, curve, *interval)?);
    }
    // Two spokes on one line meet the other neighbour between them or nowhere.
    let mut line = None;
    if let ([e, f], [r, q]) = (&spokes[..], &side.runs[..])
        && one_curve(work, *e, *f)?
    {
        let to = (Some(q.junction), place(q.junction)?);
        line = run_on(work, *e, r.junction, to)?;
    }
    let over = line.as_ref().map(|l| l.ivl);
    let mut at = Vec::with_capacity(spokes.len());
    for ((r, e), c) in side.runs.iter().zip(spokes).zip(curves) {
        let c = line.as_ref().map_or(c, |l| l.curve.clone());
        if let Some(p) = meet(work, &c, over, place(r.junction)?)? {
            at.push((*e, c, p));
        }
    }
    // (one point for both: the other neighbour only touches the line there)
    if line.is_some()
        && let [(.., p), (.., q)] = &at[..]
        && p.distance(*q) <= work.tol
    {
        at.clear();
    }
    Ok(match line {
        _ if at.len() == spokes.len() => Some(Closed::Cut(at)),
        Some(line) if at.is_empty() => {
            Some(Closed::Through(line, [*nth(spokes, 0)?, *nth(spokes, 1)?]))
        }
        _ => None,
    })
}

/// The points `c` meets `s` in, over `over` if given, the nearest `old` first.
fn reached(
    work: &mut Work<'_, '_>,
    c: &Curve,
    over: Option<Extent1d>,
    old: Point3,
    s: &Surface,
) -> Result<Vec<Point3>, LocalError> {
    let corners = work.work_box(&BTreeSet::new())?;
    let mut out = Vec::new();
    for q in work.hits(c, s, old, &corners)? {
        metered(work.budget, work.stop, 1)?;
        let held = match over {
            None => true,
            Some(over) => {
                let t = within(c, over.min(), work.foot_on(c, q)?.foot().at);
                over.contains_value(t, 0.0)
            }
        };
        if held {
            out.push(q);
        }
    }
    Ok(out)
}

/// The sections of the wall's faces with the cap; `None` where one is none, or touches.
fn sections(
    work: &mut Work<'_, '_>,
    wall: &Side,
    cap: FaceId,
    proofs: Proofs,
) -> Result<Option<Sections>, LocalError> {
    let corners = work.work_box(&BTreeSet::new())?;
    // As a ring's section is traced ([`super::ring`]).
    let outer = work.sampled.replace(Sampled::marching(proofs));
    let mut of: Result<Option<BTreeMap<_, _>>, LocalError> = Ok(Some(BTreeMap::new()));
    for r in &wall.runs {
        let Ok(Some(all)) = &mut of else { break };
        if all.contains_key(&r.face) {
            continue;
        }
        match gap_edge(work.body, r).and_then(|gap| work.section(gap, r.face, cap, &corners)) {
            Ok(NewCurve::Pieces(p, _))
                if !p.is_empty() && p.iter().all(|c| c.contact != Contact::Tangent) =>
            {
                all.insert(r.face, p);
            }
            Ok(_) => of = Ok(None),
            Err(e) => of = Err(e),
        }
    }
    let (taken, unbuilt) =
        std::mem::replace(&mut work.sampled, outer).map_or_default(Sampled::into_taken);
    let record = taken
        .iter()
        .map(|(_, t)| *t)
        .reduce(Taken::join)
        .map(Taken::record);
    let surface = work.surface_of(cap)?.clone();
    Ok(of?.map(|of| Sections {
        cap: surface,
        of,
        record,
        unbuilt,
    }))
}

/// The curve `c` run the way `r`'s rail runs.
fn along(work: &mut Work<'_, '_>, r: &Run, c: Curve) -> Result<Curve, LocalError> {
    let body = work.body;
    let b = nth(&r.bounds, 0)?;
    let from = body.vertex(b.from).ok_or_else(|| absent(b.from.into()))?;
    let at = work.foot_on(&c, from.point())?.foot().at;
    Ok(match rail_sense(body, &bound_use(body, b)?, at, &c)? {
        Sense::Forward => c,
        Sense::Reversed => c.reversed(),
    })
}

/// The new edge's pieces where every spoke of the wall is cut, one for each run; `None` where a
/// run's section is not one curve between its ends.
fn pieces(
    work: &mut Work<'_, '_>,
    wall: &Side,
    at: &[(EdgeId, Curve, Point3)],
    sections: &Sections,
) -> Result<Option<Vec<Piece>>, LocalError> {
    let n = wall.runs.len();
    if n == 1 {
        let r = nth(&wall.runs, 0)?;
        let root = Some((r.junction, nth(at, 0)?.2));
        return Ok(own_ring(work, r, sections, root)?.map(|mut p| {
            p.run = Some(0);
            vec![p]
        }));
    }
    let mut out = Vec::with_capacity(n);
    for (i, r) in wall.runs.iter().enumerate() {
        let before = (i + n - 1) % n;
        let (from, to) = (nth(at, before)?.2, nth(at, i)?.2);
        if from.distance(to) <= work.tol {
            return Ok(None);
        }
        let Some((curve, ivl)) = between(work, r, sections, [from, to])? else {
            return Ok(None);
        };
        out.push(Piece {
            face: r.face,
            run: Some(i),
            curve,
            ivl,
            ends: [Some(nth(&wall.runs, before)?.junction), Some(r.junction)],
        });
    }
    Ok(Some(out))
}

/// The section of `r`'s face from one of `ends` to the other, the way the rail runs: on the
/// closed curve through both, else on the one piece that holds both nearest the rail, or two
/// joined where a seam cuts them.
fn between(
    work: &mut Work<'_, '_>,
    r: &Run,
    sections: &Sections,
    [from, to]: [Point3; 2],
) -> Result<Option<(Curve, Extent1d)>, LocalError> {
    let pieces = sections.of.get(&r.face).ok_or(LocalDefect::Boundary)?;
    let holds = |work: &mut Work<'_, '_>, c: &Curve| -> Result<bool, LocalError> {
        Ok(work.foot_on(c, from)?.foot().distance <= work.tol
            && work.foot_on(c, to)?.foot().distance <= work.tol)
    };
    for p in pieces
        .iter()
        .filter(|p| p.curve.domain().period().is_some())
    {
        if holds(work, &p.curve)? {
            let c = along(work, r, p.curve.clone())?;
            return match oriented_arc(work, c, from, to)? {
                Some(run) => run.build(work),
                None => Ok(None),
            };
        }
    }
    if let Some(c) = closed_from(work, pieces, from)?
        && holds(work, &c)?
    {
        // It starts and ends at the first of the two, run either way.
        let c = along(work, r, c)?;
        let Curve::Nurbs(n) = &c else {
            return Ok(None);
        };
        let start = n.domain().min();
        let stop = work.foot_on(&c, to)?.foot().at;
        return Ok(Extent1d::new(start, stop)
            .filter(|ivl| ivl.length() > 0.0)
            .map(|ivl| (c, ivl)));
    }
    let mid = run_mid(work.body, r)?;
    let mut best: Option<(f64, super::ArcRun)> = None;
    for p in pieces {
        if !holds(work, &p.curve)? {
            continue;
        }
        if let Some((run, _)) = nearest_run(work, &p.curve, from, to, &[mid])? {
            let d = run.mid().distance(mid);
            if best.as_ref().is_none_or(|(b, _)| d < *b) {
                best = Some((d, run));
            }
        }
    }
    if best.is_none() {
        let supports = [work.surface_of(r.face)?.clone(), sections.cap.clone()];
        best = arc_over_seam(work, r, pieces, &supports, [from, to])?.map(|(_, run, _)| (0.0, run));
    }
    match best {
        Some((_, run)) => run.build(work),
        None => Ok(None),
    }
}

/// The new edge as a loop of its own on one face of the wall, from `root` if one is given: where
/// the round alone reaches a division, the face the loop lies in. `None` where that is not told.
fn lone(
    work: &mut Work<'_, '_>,
    wall: &Side,
    ends: &Closed,
    sections: &Sections,
    root: Option<(VertexId, Point3)>,
) -> Result<Option<Piece>, LocalError> {
    let first = nth(&wall.runs, 0)?;
    if wall.runs.iter().all(|r| r.face == first.face) {
        return own_ring(work, first, sections, root);
    }
    let Closed::Through(line, _) = ends else {
        return Ok(None);
    };
    let mut found = None;
    for r in &wall.runs {
        if let Some(p) = own_ring(work, r, sections, root)?
            && inside(work, r, line, &p)?
            && found.replace(p).is_some()
        {
            return Ok(None);
        }
    }
    Ok(found)
}

/// The closed section of `r`'s face, the way its rail runs, from `root` or from the foot of the
/// rail's first vertex.
fn own_ring(
    work: &mut Work<'_, '_>,
    r: &Run,
    sections: &Sections,
    root: Option<(VertexId, Point3)>,
) -> Result<Option<Piece>, LocalError> {
    let pieces = sections.of.get(&r.face).ok_or(LocalDefect::Boundary)?;
    let from = if let Some((_, p)) = root {
        p
    } else {
        let v = nth(&r.bounds, 0)?.from;
        let v = work.body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
        let mut near: Option<(f64, Point3)> = None;
        for p in pieces {
            let inv = work.foot_on(&p.curve, v)?;
            let f = inv.foot();
            if near.is_none_or(|(d, _)| f.distance < d) {
                near = Some((f.distance, p.curve.point(f.at)));
            }
        }
        near.ok_or(LocalDefect::Boundary)?.1
    };
    let closed = match closed_near(pieces, from)? {
        Some(p) if work.foot_on(&p.curve, from)?.foot().distance <= work.tol => {
            Some(p.curve.clone())
        }
        Some(_) => None,
        None => closed_from(work, pieces, from)?,
    };
    let Some(c) = closed else { return Ok(None) };
    let curve = along(work, r, c)?;
    let ivl = match curve.domain().period() {
        Some(per) => {
            let t = work.foot_on(&curve, from)?.foot().at;
            Extent1d::new(t, t + per)
        }
        None => match &curve {
            Curve::Nurbs(n) => Some(n.domain()),
            _ => None,
        },
    };
    Ok(ivl.map(|ivl| Piece {
        face: r.face,
        run: None,
        curve,
        ivl,
        ends: [root.map(|(v, _)| v); 2],
    }))
}

/// How many points stand for an edge where [`inside`] reads a loop.
const SAMPLES: usize = 16;

/// Whether the loop `ring` lies on `r`'s side of the division `line`, which it does not cross:
/// inside the loop of `r` and `line`, by points of each on the face.
fn inside(
    work: &mut Work<'_, '_>,
    r: &Run,
    line: &SeamRun,
    ring: &Piece,
) -> Result<bool, LocalError> {
    let body = work.body;
    let surface = work.surface_of(r.face)?.clone();
    let d = surface.domain();
    let turns = [d.u.period(), d.v.period()];
    let near = |p: Point2, q: Point2| {
        let by =
            |a: f64, b: f64, per: Option<f64>| per.map_or(a, |t| a + ((b - a) / t).round() * t);
        Point2::new(by(p.x, q.x, turns[0]), by(p.y, q.y, turns[1]))
    };
    let mut around: Vec<Point3> = Vec::new();
    let share = |k: usize| k as f64 / SAMPLES as f64;
    for b in &r.bounds {
        let u = bound_use(body, b)?;
        let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(false);
        };
        for k in 0..SAMPLES {
            let s = if u.sense == Sense::Forward {
                share(k)
            } else {
                1.0 - share(k)
            };
            around.push(curve.point(interval.evaluate(s)));
        }
    }
    // The line back from the run's end to its start.
    let back = (line.from == r.junction) == (line.sense == Sense::Forward);
    for k in 0..SAMPLES {
        let s = if back { share(k) } else { 1.0 - share(k) };
        around.push(line.curve.point(line.ivl.evaluate(s)));
    }
    let mut polygon: Vec<Point2> = Vec::with_capacity(around.len());
    for p in around {
        let (uv, _) = work.foot(&surface, p)?;
        polygon.push(polygon.last().map_or(uv, |q| near(uv, *q)));
    }
    let start = *nth(&polygon, 0)?;
    for k in 0..SAMPLES {
        metered(work.budget, work.stop, polygon.len() as u64)?;
        let (uv, _) = work.foot(&surface, ring.curve.point(ring.ivl.evaluate(share(k))))?;
        let p = near(uv, start);
        let mut odd = false;
        for (i, a) in polygon.iter().enumerate() {
            let b = nth(&polygon, (i + 1) % polygon.len())?;
            if (a.y > p.y) != (b.y > p.y) {
                let x = a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x);
                odd ^= p.x < x;
            }
        }
        if !odd {
            return Ok(false);
        }
    }
    Ok(true)
}

impl Piece {
    /// Whether it starts or stops at `q`: where a seam of the cap runs on to the very point a seam of the
    /// wall does (issue 2828), rounding puts the foot of the one a hair past the piece's end.
    fn ends_at(&self, work: &Work<'_, '_>, q: Point3) -> bool {
        [self.ivl.min(), self.ivl.max()]
            .into_iter()
            .any(|t| self.curve.point(t).distance(q) <= work.tol)
    }

    /// The parameter `q` stands at, `None` off the piece.
    fn param(&self, work: &mut Work<'_, '_>, q: Point3) -> Result<Option<f64>, LocalError> {
        let inv = work.foot_on(&self.curve, q)?;
        let f = inv.foot();
        let t = within(&self.curve, self.ivl.min(), f.at);
        Ok((f.distance <= work.tol && self.ivl.contains_value(t, 0.0)).then_some(t))
    }
}

/// The one of `ring` that holds `q` cut there, at the vertex `v`; `false` where none does.
fn cut(
    work: &mut Work<'_, '_>,
    ring: &mut Vec<Piece>,
    v: VertexId,
    q: Point3,
) -> Result<bool, LocalError> {
    for i in 0..ring.len() {
        let p = nth(ring, i)?;
        let Some(t) = p.param(work, q)? else { continue };
        let (Some(low), Some(high)) = (
            Extent1d::new(p.ivl.min(), t).filter(|i| i.length() > 0.0),
            Extent1d::new(t, p.ivl.max()).filter(|i| i.length() > 0.0),
        ) else {
            return Ok(false);
        };
        let half = |ivl: Extent1d, ends: [Option<VertexId>; 2]| Piece {
            face: p.face,
            run: p.run,
            curve: p.curve.clone(),
            ivl,
            ends,
        };
        let halves = [
            half(low, [p.ends[0], Some(v)]),
            half(high, [Some(v), p.ends[1]]),
        ];
        ring.splice(i..=i, halves);
        return Ok(true);
    }
    Ok(false)
}

/// A run of a curve the closure adds, with the faces it is an edge of.
type Gained = (BTreeSet<FaceId>, Curve, f64, f64);

/// The runs of curves the closure adds, each with the edge it is of, measured against `reach`.
fn gained(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    (wall, cap): (&BTreeSet<FaceId>, FaceId),
    ring: &[Piece],
    (spokes, ends): (&Extended, [&Closed; 2]),
    reach: &BTreeMap<FaceId, Length>,
    plan: &Plan,
) -> Result<Vec<Gained>, LocalError> {
    let body = work.body;
    let mut out: Vec<Gained> = Vec::new();
    for (e, (curve, ivl)) in spokes {
        let edge = body.edge(*e).ok_or_else(|| absent((*e).into()))?;
        let EdgeShape::Curve { interval: old, .. } = edge.shape() else {
            return Err(absent((*e).into()));
        };
        let old = standing(plan, *e, curve, *old);
        let of = BTreeSet::from(work.fins(*e)?);
        for (lo, hi, _) in growth(work, curve, *ivl, old)? {
            out.push((of.clone(), curve.clone(), lo, hi));
        }
    }
    for c in ends {
        if let Closed::Through(line, [e, _]) = c {
            let of = BTreeSet::from(work.fins(*e)?);
            out.push((of, line.curve.clone(), line.ivl.min(), line.ivl.max()));
        }
    }
    for p in ring {
        let of = BTreeSet::from([p.face, cap]);
        out.push((of, p.curve.clone(), p.ivl.min(), p.ivl.max()));
    }
    let all: Vec<FaceId> = wall.iter().copied().chain([cap]).collect();
    if all.iter().any(|f| reach.contains_key(f)) {
        let mut each = Vec::with_capacity(all.len());
        for f in all {
            metered(work.budget, work.stop, out.len() as u64)?;
            let own = out.iter().filter(|(of, ..)| of.contains(&f));
            let own = own.map(|(_, c, lo, hi)| (c.clone(), *lo, *hi)).collect();
            each.push((f, face_curves(body, f)?, own));
        }
        grown_reach(work, faces, &each, reach)?;
    }
    Ok(out)
}

/// Writes the closure into `plan`: the new edge's pieces, the lines run through, and both sides'
/// loops, the wall's along the new edge and the cap's against it.
fn write(
    plan: &mut Plan,
    [(wall, wall_ends), (cap, cap_ends)]: [(&Side, Closed); 2],
    ring: Vec<Piece>,
    sections: Sections,
    places: Places,
) -> Result<(), LocalError> {
    let base = plan.edges.len();
    let stand_in = nth(&nth(&cap.runs, 0)?.bounds, 0)?.from;
    let mut slots = Vec::new();
    // Each piece by its index, with its run and the vertices it goes from and to.
    let mut made = Vec::with_capacity(ring.len());
    let mut start = None;
    for (k, p) in ring.into_iter().enumerate() {
        let idx = base + k;
        for (slot, end) in p.ends.iter().enumerate() {
            if end.is_none() {
                slots.push((idx, slot));
            }
        }
        start.get_or_insert_with(|| p.curve.point(p.ivl.min()));
        made.push((idx, p.run, p.face, p.ends));
        plan.edges
            .push((p.curve, p.ivl, p.ends.map(|v| v.unwrap_or(stand_in))));
        if let Some(r) = &sections.record {
            plan.records.insert(idx, Arc::clone(r));
        }
    }
    plan.unbuilt.extend(sections.unbuilt);
    if let Some(p) = start.filter(|_| !slots.is_empty()) {
        plan.fresh.push((p, slots));
    }
    let at = |v: VertexId| places.merges.get(&v).copied().unwrap_or(v);
    let n = made.len();
    for (side, ends, against) in [(wall, wall_ends, false), (cap, cap_ends, true)] {
        let sense = if against {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        // The whole of the new edge, the way this side runs.
        let mut all: Vec<_> = made.clone();
        if against {
            all.reverse();
            for (.., ends) in &mut all {
                ends.reverse();
            }
        }
        // Each piece by the vertex it goes from.
        let from_at: BTreeMap<VertexId, usize> = (all.iter().enumerate())
            .filter_map(|(k, (.., e))| Some((e[0]?, k)))
            .collect();
        let mut lone = None;
        let mut uses: Vec<Vec<(Ins, Sense)>> = Vec::with_capacity(side.runs.len());
        match ends {
            Closed::Free => uses.push(all.iter().map(|m| (Ins::New(m.0), sense)).collect()),
            Closed::Cut(_) => {
                for (k, r) in side.runs.iter().enumerate() {
                    let from =
                        at(nth(&side.runs, (k + side.runs.len() - 1) % side.runs.len())?.junction);
                    let to = at(r.junction);
                    let first = *from_at.get(&from).ok_or(LocalDefect::Boundary)?;
                    let mut list = Vec::new();
                    for j in 0..n {
                        let (idx, .., e) = *nth(&all, (first + j) % n)?;
                        list.push((Ins::New(idx), sense));
                        if e[1] == Some(to) {
                            break;
                        }
                    }
                    uses.push(list);
                }
            }
            Closed::Through(line, pair) => {
                let idx = plan.edges.len();
                for r in &side.runs {
                    // A run ends at its junction, and so does the line one way.
                    let s = if line.to == Some(r.junction) {
                        line.sense
                    } else {
                        line.sense.reversed()
                    };
                    uses.push(vec![(Ins::New(idx), s)]);
                }
                plan.seams.insert(line.from);
                plan.seams.extend(line.to);
                plan.edges.push(line.edge());
                plan.open.extend(pair);
                lone = Some(());
            }
            Closed::Touch(pair) => {
                uses.push(Vec::new());
                plan.seams.insert(nth(&side.runs, 0)?.junction);
                plan.open.extend(pair);
                lone = Some(());
            }
        }
        if lone.is_some() {
            let face = if against {
                nth(&side.runs, 0)?.face
            } else {
                nth(&made, 0)?.2
            };
            plan.loops.push(NewLoop {
                face,
                first: false,
                uses: all.iter().map(|m| (Ins::New(m.0), sense)).collect(),
            });
        }
        for (r, list) in side.runs.iter().zip(uses) {
            let b = *nth(&r.bounds, 0)?;
            let ed = plan.edits.entry((b.face, b.lp)).or_default();
            ed.new.entry(b.pos).or_default().extend(list);
            for x in &r.bounds {
                plan.edits
                    .entry((x.face, x.lp))
                    .or_default()
                    .out
                    .insert(x.pos);
            }
        }
    }
    plan.points.extend(places.at);
    plan.merges.extend(places.merges);
    Ok(())
}
