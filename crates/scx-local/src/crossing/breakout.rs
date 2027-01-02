// Written for solidcorex. Apache-2.0.
//! A plane face two of whose loops cross where the walls standing on them already meet along
//! an edge, rebuilt by cutting all three at the two crossings (row PF12950, public #3688; the
//! pin's `cut_passing_walls` with walls that another face's lens has cut already).
//!
//! A hole through a cone along its axis, open through the wall at the narrow end, and the hole
//! and the wall moved together until the hole breaks out of the wide end too: on the wide end
//! P its mouth `h` crosses the rim `a` twice. The hole's side and the cone's wall meet along
//! an edge `c` they had before the move, which now runs down past P and up again through the
//! same two points. No curve is missing: what the walls' meet over the lens would be is there.
//!
//! 1. **Where.** Two loops of P, a wall across each, and an edge between the two walls: read
//!    from the topology alone, so a body without such a pair pays that reading and no more.
//!    The two loops cross at exactly two points, each on an edge of either loop and on one of
//!    the edges between the walls.
//! 2. **Cut.** The three edges are cut at each point (or end there already) and share one
//!    vertex.
//! 3. **What goes.** P lies left of both its loops, so of the four stretches at a crossing the
//!    one that arrives and the one that leaves with P on the left of the other loop stay. Of
//!    `c` the part past P goes: the one that leaves the crossing along P's outward normal. The
//!    three dropped runs go from one crossing to the other, over as many edges as they have,
//!    and an edge both of whose ends lie inside them (a seam's piece down there) goes too.
//! 4. **Join.** Each face at a dropped edge has its uses joined again: a use goes on to its
//!    follower where that stays, else to the one left without a predecessor at the same
//!    vertex. A seam whose two sides are then in two loops lies inside the face, which no
//!    longer runs round its axis, and goes; one in a single loop stays. A wall that no longer ran
//!    round (another hole has opened it) comes apart, a face for each part.
//!
//! **Not built** (the body is left as it is, for the caller's checks to refuse): loops that
//! cross at another number of points than two, or at an angle that is not read; a crossing the
//! walls' own edge does not pass through; an edge that leaves a dropped run for a kept one; a
//! face that comes apart with a loop elsewhere, or has nothing left.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, Edge, EdgeId, EdgeShape, EdgeUse, Face, FaceId, FaceRecord, Fin, LoopRecord,
    Origin, VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

use super::{
    Crossing, On, Resolved, Stretch, absent, carrier_meets, curve_crossings, is_carrier,
    merge_into, on_edge, pay, units, unwritten, use_tangent,
};
use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError};
use crate::loops::paid_loop_pieces;

/// `body` with each breakout at a plane face among `faces` built (module docs), one at a time;
/// `None` when there is none.
///
/// # Errors
///
/// [`LocalError`]: the stop flag, an exhausted budget and the draft's defects.
pub(crate) fn broken_out(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let mut budget = cx.budget();
    let made = broken_out_within(body, faces, &mut budget, cx);
    match made {
        Ok(Some(done)) => Ok(Some(Done::new(
            done.body,
            done.changes,
            Report::empty(budget.used()),
        ))),
        none => {
            cx.scratch.note_unreported(budget.used());
            none
        }
    }
}

fn broken_out_within(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let mut made: Option<Done<Resolved>> = None;
    for &f in faces {
        // Each breakout built leaves the face a loop less.
        loop {
            let now = made.as_ref().map_or(body, |d| &d.body);
            let mut next = None;
            let mut read = Read::new();
            for (pair, shared) in pairs(now, f, budget, cx.stop)? {
                next = build(now, f, (pair, &mut read), &shared, budget, cx)?;
                if next.is_some() {
                    break;
                }
            }
            let Some(next) = next else {
                break;
            };
            made = Some(match made {
                None => next,
                Some(was) => {
                    let changes = was.changes.then(next.changes, &next.body, |o| o);
                    Done::new(next.body, changes, Report::empty(0))
                }
            });
        }
    }
    Ok(made)
}

/// The pairs of loops of plane face `f` whose walls meet along edges, with those edges.
type Pairs = BTreeMap<[usize; 2], BTreeSet<EdgeId>>;

fn pairs(body: &Brep, f: FaceId, budget: &mut Budget, stop: &Stop) -> Result<Pairs, LocalError> {
    let mut found = Pairs::new();
    let Some(face) = body.face(f).filter(|x| x.loops().len() >= 2) else {
        return Ok(found);
    };
    if !matches!(face.surface(), Surface::Plane(_)) {
        return Ok(found);
    }
    let mut walls: BTreeMap<FaceId, BTreeSet<usize>> = BTreeMap::new();
    for (i, lp) in face.loops().enumerate() {
        for u in lp.uses() {
            for fin in paid_fins(u.edge(), budget, stop)?.filter(|x| x.face != f) {
                walls.entry(fin.face).or_default().insert(i);
            }
        }
    }
    for (&w, at) in &walls {
        let wall = body.face(w).ok_or_else(|| absent(w.into()))?;
        for u in wall.loops().flat_map(scx_brep::Loop::uses) {
            for fin in paid_fins(u.edge(), budget, stop)?.filter(|x| x.face > w) {
                let Some(others) = walls.get(&fin.face) else {
                    continue;
                };
                for (&i, &j) in at.iter().flat_map(|i| others.iter().map(move |j| (i, j))) {
                    // each pair looked at, also one that is none
                    pay(budget, stop, 1)?;
                    if i != j {
                        let pair = [i.min(j), i.max(j)];
                        found.entry(pair).or_default().insert(u.edge().id());
                    }
                }
            }
        }
    }
    Ok(found)
}

/// The fins of `edge`, paid for before they are looked at: a unit for each two, as an edge between two
/// faces has.
fn paid_fins<'a>(
    edge: Edge<'a>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<impl Iterator<Item = Fin> + use<'a>, LocalError> {
    let fins = edge.fins();
    pay(budget, stop, units(fins.len().div_ceil(2)))?;
    Ok(fins)
}

/// The loops of a plane face read so far, each use with its edge: read when first asked for, and kept
/// while the face is as it is. `None` for a loop with an edge of a kind not read.
type Read = BTreeMap<usize, Option<Vec<(EdgeId, Vec<Segment>)>>>;

/// Loop `k` of plane face `face` put in `read`, paid for by its uses and its splines' points and spans.
fn read_loop(
    read: &mut Read,
    face: Face<'_>,
    k: usize,
    fr: &Frame,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LocalError> {
    if read.contains_key(&k) {
        return Ok(());
    }
    // the loops before it are gone past
    pay(budget, stop, units(k / 64 + 1))?;
    let Some(lp) = face.loops().nth(k) else {
        return Ok(());
    };
    let pieces = paid_loop_pieces(lp, fr, &mut |n| pay(budget, stop, units(n)))?;
    let edges = lp.uses().map(|u| u.edge().id());
    read.insert(k, pieces.map(|p| edges.zip(p).collect()));
    Ok(())
}

/// Where the edges of loops `i` and `j` of plane face `f` cross; `None` where that is not read.
fn crossings(
    body: &Brep,
    f: FaceId,
    ([i, j], read): ([usize; 2], &mut Read),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Point3>>, LocalError> {
    let zone = body.resolution().zone().mm();
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    let fr = *plane.frame();
    for k in [i, j] {
        read_loop(read, face, k, &fr, budget, stop)?;
    }
    let (Some(Some(li)), Some(Some(lj))) = (read.get(&i), read.get(&j)) else {
        return Ok(None);
    };
    let mut found: Vec<Point3> = Vec::new();
    for (ea, a) in li {
        for (eb, b) in lj {
            let (ea, eb) = (*ea, *eb);
            pay(budget, stop, 1)?;
            let shape = |e: EdgeId| match body.edge(e)?.shape() {
                EdgeShape::Curve { curve, .. } => Some(curve),
                EdgeShape::Collapsed => None,
            };
            let (Some(ca), Some(cb)) = (shape(ea), shape(eb)) else {
                return Ok(None);
            };
            let meets: Vec<Point3> = match (a.as_slice(), b.as_slice()) {
                ([a], [b]) if is_carrier(a, ca) && is_carrier(b, cb) => {
                    let Some(meets) = carrier_meets((a, ca), (b, cb), zone) else {
                        return Ok(None);
                    };
                    let mut on = Vec::with_capacity(meets.len());
                    for p in meets {
                        let at = fr.origin() + fr.x().as_vec() * p.x + fr.y().as_vec() * p.y;
                        if !matches!(on_edge(body, ea, at, zone, budget, stop)?, On::Off)
                            && !matches!(on_edge(body, eb, at, zone, budget, stop)?, On::Off)
                        {
                            on.push(at);
                        }
                    }
                    on
                }
                _ => match curve_crossings(body, (ea, eb), zone, budget, stop)? {
                    Some(more) => more.into_iter().map(|c: Crossing| c.at).collect(),
                    None => return Ok(None),
                },
            };
            // A crossing at an edge's end is met by both edges there.
            for p in meets {
                if found.iter().all(|q| q.distance(p) > zone) {
                    found.push(p);
                }
                // More than two are not built, however many there are.
                if found.len() > 2 {
                    return Ok(None);
                }
            }
        }
    }
    Ok(Some(found))
}

/// The edges `of` cut at the points `at`: the vertex of each point on them, `None` where a point
/// is on none of them or on two apart from their ends. The pieces a cut makes join `of`.
fn cut(
    body: &Brep,
    draft: &mut Draft,
    of: &mut BTreeSet<EdgeId>,
    at: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[VertexId; 2]>, LocalError> {
    let zone = body.resolution().zone().mm();
    let mut there: [BTreeSet<VertexId>; 2] = Default::default();
    let mut cuts: BTreeMap<EdgeId, Vec<(f64, usize)>> = BTreeMap::new();
    let mut inside = [0_usize; 2];
    for &e in of.iter() {
        for (k, &p) in at.iter().enumerate() {
            pay(budget, stop, 1)?;
            let (Some(there), Some(inside)) = (there.get_mut(k), inside.get_mut(k)) else {
                return Ok(None);
            };
            match on_edge(body, e, p, zone, budget, stop)? {
                On::Inside(t) => {
                    cuts.entry(e).or_default().push((t, k));
                    *inside += 1;
                }
                On::AtEnd => {
                    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
                    let ends = [edge.start(), edge.end()];
                    let near = ends.iter().filter(|v| v.point().distance(p) <= zone);
                    there.extend(near.map(|v| v.id()));
                }
                On::Off => {}
            }
        }
    }
    for (e, mut cuts) in cuts {
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut rest = e;
        for (t, k) in cuts {
            let Ok((v, next)) = draft.split_edge(rest, t) else {
                return Ok(None);
            };
            if let Some(there) = there.get_mut(k) {
                there.insert(v);
            }
            of.insert(next);
            rest = next;
        }
    }
    let one = |k: usize| {
        let at = there.get(k)?;
        at.first().copied().filter(|_| at.len() == 1)
    };
    Ok(match (one(0), one(1), inside) {
        (Some(a), Some(b), [0 | 1, 0 | 1]) if a != b => Some([a, b]),
        _ => None,
    })
}

/// The uses of loop `from` of a face, as stretches.
fn stretches(draft: &Draft, from: usize, uses: &[EdgeUse]) -> Result<Vec<Stretch>, LocalError> {
    let of = |u: &EdgeUse| {
        let g = draft
            .edge(u.edge)
            .ok_or_else(|| absent(u.edge.into()))?
            .geometry();
        Ok(Stretch {
            from,
            edge: u.edge,
            sense: u.sense,
            start: g.start(u.sense),
            end: g.end(u.sense),
        })
    };
    uses.iter().map(of).collect()
}

/// The sign of `x`, a product of lengths `size` at most; `None` where its rounding hides it.
fn sign(x: f64, size: f64) -> Option<bool> {
    (x.abs() > 64.0 * f64::EPSILON * size).then_some(x > 0.0)
}

/// The run of `loop_` from vertex `from` on to vertex `to`: its edges, and the vertices inside it.
fn run(
    lp: &[Stretch],
    [from, to]: [VertexId; 2],
    gone: &mut BTreeSet<EdgeId>,
    inner: &mut BTreeSet<VertexId>,
) -> bool {
    let Some(first) = lp.iter().position(|s| s.start == from) else {
        return false;
    };
    for s in lp.iter().cycle().skip(first).take(lp.len()) {
        gone.insert(s.edge);
        if s.end == to {
            return true;
        }
        inner.insert(s.end);
    }
    false
}

/// The breakout of loops `pair` of plane face `f`, whose walls meet along the edges `shared`;
/// `None` for none, or one of a kind not built (module docs).
fn build(
    body: &Brep,
    f: FaceId,
    (pair, read): ([usize; 2], &mut Read),
    shared: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let stop = cx.stop;
    // 1. The two crossings.
    let Some(at) = crossings(body, f, (pair, read), budget, stop)? else {
        return Ok(None);
    };
    let [p, q] = at[..] else {
        return Ok(None);
    };
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    let front = plane.frame().z().as_vec();
    let Some(out) = out_side(body, f)? else {
        return Ok(None);
    };

    // 2. The three cuts at each.
    let mut draft = body.edit();
    let mut sides = pair.map(|k| {
        let lp = face.loops().nth(k);
        lp.map_or_else(BTreeSet::new, |l| {
            l.uses().map(|u| u.edge().id()).collect::<BTreeSet<_>>()
        })
    });
    let mut between = shared.clone();
    let Some(xs) = cut(body, &mut draft, &mut between, [p, q], budget, stop)? else {
        return Ok(None);
    };
    for side in &mut sides {
        let Some(vs) = cut(body, &mut draft, side, [p, q], budget, stop)? else {
            return Ok(None);
        };
        for (gone, keep) in vs.into_iter().zip(xs) {
            if gone != keep {
                merge_into(&mut draft, [gone, keep], budget, stop)?;
            }
        }
    }
    for (v, at) in xs.into_iter().zip([p, q]) {
        draft.vertex_mut(v).ok_or_else(|| absent(v.into()))?.point = at;
    }

    // 3. What goes. On the face, by which side of each other the loops lie.
    let record = draft
        .face(f)
        .ok_or_else(|| absent(f.into()))?
        .record()
        .clone();
    let mut lps: Vec<Vec<Stretch>> = Vec::with_capacity(2);
    for k in pair {
        let Some(lp) = record.loops.get(k) else {
            return Ok(None);
        };
        pay(budget, stop, units(lp.uses.len()))?;
        lps.push(stretches(&draft, k, &lp.uses)?);
    }
    let [la, lb] = &lps[..] else {
        return Ok(None);
    };
    let leaving = |lp: &[Stretch], v: VertexId| -> Option<Vec3> {
        let mut at = lp.iter().filter(|s| s.start == v);
        let (s, None) = (at.next()?, at.next()) else {
            return None;
        };
        use_tangent(&draft, s.edge, s.sense, true)
    };
    let mut turns = [false; 2];
    for (turn, v) in turns.iter_mut().zip(xs) {
        let (Some(a), Some(b)) = (leaving(la, v), leaving(lb, v)) else {
            return Ok(None);
        };
        let Some(s) = sign(front.dot(a.cross(b)), a.length() * b.length()) else {
            return Ok(None);
        };
        *turn = s;
    }
    // Where loop b goes over to the left of a, a's stretch beyond goes, and b's before.
    let [x, y] = match turns {
        [true, false] => xs,
        [false, true] => [xs[1], xs[0]],
        _ => return Ok(None),
    };
    let mut gone: BTreeSet<EdgeId> = BTreeSet::new();
    let mut inner: BTreeSet<VertexId> = BTreeSet::new();
    if !run(la, [x, y], &mut gone, &mut inner) || !run(lb, [y, x], &mut gone, &mut inner) {
        return Ok(None);
    }
    // Between the walls, the part past the face.
    if !past(
        &draft,
        &between,
        [x, y],
        front * out,
        &mut gone,
        &mut inner,
        (budget, stop),
    )? {
        return Ok(None);
    }
    for &v in &inner {
        let at = draft.vertex(v).ok_or_else(|| absent(v.into()))?;
        for e in at.edges() {
            pay(budget, stop, 1)?;
            if !e.geometry().ends.iter().all(|w| inner.contains(w)) && !gone.contains(&e.id()) {
                return Ok(None);
            }
            gone.insert(e.id());
        }
    }

    // 4. The faces joined again.
    let mut touched: BTreeSet<FaceId> = BTreeSet::new();
    for &e in &gone {
        pay(budget, stop, 1)?;
        let edge = draft.edge(e).ok_or_else(|| absent(e.into()))?;
        touched.extend(edge.fins().map(|x| x.face));
    }
    let mut seams: BTreeSet<EdgeId> = BTreeSet::new();
    let mut parts: Vec<FaceId> = Vec::new();
    for &g in &touched {
        let Some((mut loops, apart)) = joined(&draft, g, &gone, xs, &mut seams, budget, stop)?
        else {
            return Ok(None);
        };
        let other = if apart { loops.pop() } else { None };
        let whole = draft
            .edit_face(g, |rec| {
                rec.loops = loops;
                (rec.surface.clone(), rec.sides)
            })
            .ok_or_else(|| absent(g.into()))?;
        if let Some(other) = other {
            let part = draft.add_face(FaceRecord::new(whole.0, whole.1, vec![other]))?;
            if draft.derive(part, Origin::Face(g)).is_err() {
                return Ok(None);
            }
            parts.push(part);
        }
    }
    touched.extend(parts);
    let mut loose = inner;
    // A closed edge that was cut keeps the point it started at, inside one of its pieces.
    let mut freed: BTreeSet<VertexId> = BTreeSet::new();
    for &e in sides.iter().flatten().chain(&between) {
        pay(budget, stop, 1)?;
        if let Some(edge) = body.edge(e)
            && edge.start().id() == edge.end().id()
        {
            freed.insert(edge.start().id());
        }
    }
    for &e in gone.iter().chain(&seams) {
        pay(budget, stop, 1)?;
        let Some(edge) = draft.edge(e) else {
            continue;
        };
        if !edge.is_wire() {
            return Ok(None);
        }
        let ends = edge.geometry().ends;
        loose.extend(ends);
        if seams.contains(&e) {
            freed.extend(ends);
        }
        draft.remove_edge(e);
    }
    for v in loose {
        pay(budget, stop, 1)?;
        if draft.vertex(v).is_some_and(|x| x.edges().next().is_none()) {
            draft.remove_vertex(v);
        }
    }
    for g in touched {
        draft
            .write_pcurves_fitting(g, cx.doc, cx.settings.proofs, budget, stop)
            .map_err(|e| match stop.check() {
                Err(_) => LocalError::Stopped,
                Ok(()) => LocalDefect::Pcurves(e).into(),
            })?;
    }
    // So does a seam that went leave its ends inside the rims it ran between. The pieces are joined
    // there, the crossings' own vertices left alone.
    for v in xs {
        freed.remove(&v);
    }
    if !freed.is_empty() {
        // perf: a look at every edge of the body, only where a breakout was built.
        draft.join_edges_among_anew(&freed, cx.doc, |n| pay(budget, stop, units(n)))?;
    }
    pay(
        budget,
        stop,
        units(body.face_slots() + body.edge_slots() + body.vertex_slots()),
    )?;
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    Ok(Some(Done::new(made, changes, Report::empty(0))))
}

/// The run of the edges `between` two walls from `x` to `y` that leaves `x` and arrives at `y` on
/// the side `outward` of the face, added to `gone` and `inner`; false where there is no one such run.
fn past(
    draft: &Draft,
    between: &BTreeSet<EdgeId>,
    [x, y]: [VertexId; 2],
    outward: Vec3,
    gone: &mut BTreeSet<EdgeId>,
    inner: &mut BTreeSet<VertexId>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, LocalError> {
    let mut from: BTreeMap<VertexId, Vec<(EdgeId, Sense)>> = BTreeMap::new();
    for &e in between {
        pay(budget, stop, 1)?;
        let g = draft.edge(e).ok_or_else(|| absent(e.into()))?.geometry();
        for sense in [Sense::Forward, Sense::Reversed] {
            from.entry(g.start(sense)).or_default().push((e, sense));
        }
    }
    // Of the edges at a crossing, the one past the face; `None` where a side is not read, or
    // not just one is past it.
    let out_at = |v: VertexId| -> Option<(EdgeId, Sense)> {
        let mut past = None;
        for &(e, sense) in from.get(&v)? {
            let d = use_tangent(draft, e, sense, true)?;
            if sign(d.dot(outward), d.length())? && past.replace((e, sense)).is_some() {
                return None;
            }
        }
        past
    };
    let (Some((mut e, mut sense)), Some((last, _))) = (out_at(x), out_at(y)) else {
        return Ok(false);
    };
    for _ in between {
        pay(budget, stop, 1)?;
        gone.insert(e);
        let v = draft
            .edge(e)
            .ok_or_else(|| absent(e.into()))?
            .geometry()
            .end(sense);
        if v == y {
            return Ok(e == last);
        }
        let on: Vec<_> = from
            .get(&v)
            .into_iter()
            .flatten()
            .filter(|(n, _)| *n != e)
            .collect();
        let [&(next, s)] = on[..] else {
            return Ok(false);
        };
        if v == x || !inner.insert(v) {
            return Ok(false);
        }
        (e, sense) = (next, s);
    }
    Ok(false)
}

/// Face `g`'s loops without the edges `gone`, joined again at the crossings `xs`, with the seams
/// that now lie inside it added to `seams`, and whether each loop is a face of its own; `None` where
/// the crossings' loops are neither one nor the whole of two faces.
fn joined(
    draft: &Draft,
    g: FaceId,
    gone: &BTreeSet<EdgeId>,
    xs: [VertexId; 2],
    seams: &mut BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec<LoopRecord>, bool)>, LocalError> {
    let record = draft.face(g).ok_or_else(|| absent(g.into()))?.record();
    // The uses that stay, each with the next one's place where that stays too.
    let mut st: Vec<Stretch> = Vec::new();
    let mut next: Vec<Option<usize>> = Vec::new();
    for (k, lp) in record.loops.iter().enumerate() {
        pay(budget, stop, units(lp.uses.len()))?;
        let all = stretches(draft, k, &lp.uses)?;
        let first = st.len();
        let mut places = Vec::with_capacity(all.len());
        for s in all {
            let stays = !gone.contains(&s.edge);
            places.push(stays.then_some(st.len()));
            if stays {
                st.push(s);
            }
        }
        let follows = places.iter().cycle().skip(1);
        next.extend(
            places
                .iter()
                .zip(follows)
                .filter(|(s, _)| s.is_some())
                .map(|(_, n)| *n),
        );
        debug_assert_eq!(
            next.len(),
            st.len(),
            "one follower for each use from {first}"
        );
    }
    // The uses left without a predecessor, by where they start.
    let followed: BTreeSet<usize> = next.iter().flatten().copied().collect();
    let mut open: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (i, s) in st.iter().enumerate() {
        if !followed.contains(&i) && open.insert(s.start, i).is_some() {
            return Ok(None);
        }
    }
    for (n, s) in next.iter_mut().zip(&st) {
        if n.is_none() {
            let Some(i) = open.remove(&s.end) else {
                return Ok(None);
            };
            *n = Some(i);
        }
    }
    let Some(mut next) = next.into_iter().collect::<Option<Vec<usize>>>() else {
        return Ok(None);
    };
    // The use of each seam's other side.
    let mut other: Vec<Option<usize>> = vec![None; st.len()];
    let mut sides: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (i, s) in st.iter().enumerate() {
        if let Some(j) = sides.insert(s.edge, i) {
            for (k, of) in [(i, j), (j, i)] {
                if let Some(slot) = other.get_mut(k) {
                    *slot = Some(of);
                }
            }
        }
    }
    // A seam between two chains lies inside the face: it goes, and they are one. Each that goes
    // leaves a chain less.
    let chains = loop {
        pay(budget, stop, units(st.len()))?;
        let Some((chains, of)) = chains(&next) else {
            return Ok(None);
        };
        let parts = |i: usize| -> Option<[usize; 2]> {
            let j = (*other.get(i)?)?;
            (of.get(i)? != of.get(j)?).then_some([i, j])
        };
        let Some([i, j]) = (0..st.len()).find_map(parts) else {
            break chains;
        };
        // What came before either side goes on to what came after the other.
        let (Some(after_i), Some(after_j)) = (next.get(i).copied(), next.get(j).copied()) else {
            return Ok(None);
        };
        if after_i == i || after_j == j {
            return Ok(None);
        }
        for n in &mut next {
            if *n == i {
                *n = after_j;
            } else if *n == j {
                *n = after_i;
            }
        }
        // A side taken out is a chain of its own from here on, left out below.
        for k in [i, j] {
            if let (Some(n), Some(o)) = (next.get_mut(k), other.get_mut(k)) {
                (*n, *o) = (k, None);
            }
            if let Some(s) = st.get(k) {
                seams.insert(s.edge);
            }
        }
    };
    let mut loops: Vec<Vec<Stretch>> = Vec::with_capacity(chains.len());
    for chain in chains {
        let lp: Vec<Stretch> = chain.iter().filter_map(|&i| st.get(i)).cloned().collect();
        if !lp.iter().all(|s| seams.contains(&s.edge)) {
            loops.push(lp);
        }
    }
    // One loop at the crossings, or one at each: the breakout has cut the face in two. With a loop
    // elsewhere it would have to be told which part that is in.
    let at_crossing = |lp: &&Vec<Stretch>| lp.iter().any(|s| xs.contains(&s.start));
    let apart = match (loops.iter().filter(at_crossing).count(), loops.len()) {
        (1, _) => false,
        (2, 2) => true,
        _ => return Ok(None),
    };
    // A loop takes the place of the first it came from: the outer one stays first.
    loops.sort_by_key(|lp| lp.iter().map(|s| s.from).min());
    let record = |lp: Vec<Stretch>| {
        LoopRecord::new(
            lp.into_iter()
                .map(|s| EdgeUse::new(s.edge, s.sense, unwritten()))
                .collect(),
        )
    };
    Ok(Some((loops.into_iter().map(record).collect(), apart)))
}

/// The chains the followers `next` close into, and the chain each use is in; `None` where one does
/// not come back to its first.
fn chains(next: &[usize]) -> Option<(Vec<Vec<usize>>, Vec<usize>)> {
    let mut of: Vec<Option<usize>> = vec![None; next.len()];
    let mut chains: Vec<Vec<usize>> = Vec::new();
    for seed in 0..next.len() {
        if of.get(seed)?.is_some() {
            continue;
        }
        let (mut chain, mut i) = (Vec::new(), seed);
        while let slot @ None = of.get_mut(i)? {
            *slot = Some(chains.len());
            chain.push(i);
            i = *next.get(i)?;
        }
        if i != seed {
            return None;
        }
        chains.push(chain);
    }
    Some((chains, of.into_iter().collect::<Option<_>>()?))
}

#[cfg(test)]
mod tests;
