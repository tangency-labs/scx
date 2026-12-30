// Written for solidcorex. Apache-2.0.
//! A one-sided lens whose walls pass through each other from this face through to another
//! (the pin's `cut_passing_walls`, solidcraft#32075 at pin #32203): a bore's wall moved
//! sideways until it breaks through a side of the block.
//!
//! On the top the moved rim crosses the side's edge twice, but the wall and the side do not
//! meet in a curve from one crossing to the other: they meet along two lines that run from
//! the top's crossings down to the bottom's. [`super::meet`] finds no run joining the lens's
//! ends ([`super::Met::NoRun`]); the pin's walk along the meeting from the first end then
//! leaves both walls at a crossing of another face, and so does the walk from the second end:
//!
//! - **Walk.** From each of the lens's ends, the run of the walls' section leaving the face on
//!   the walls' side and lying on both walls' regions, up to the first point past the end
//!   where it meets an edge of each wall: the far end ([`meet_through`]). Both far edges bound
//!   one face besides the walls, the far face, and the two far ends are apart and away from
//!   the lens's ends. Anything else is not this case (the caller goes on to its other
//!   routes, and a lens none builds is left as it is).
//! - **Cut.** The far edges are cut at the far ends, one vertex each, and each walk is a chain
//!   of new edges ([`cut_through`]). Each wall's uses are then traced as loops in which a use
//!   ending at a walk's end goes on along the walk to its other end: the loops through the
//!   lens are the part beyond the other wall, which goes with the lens, the far face's
//!   stretches between the far ends and any seam inside it; the others are the wall's faces
//!   (a wall whose one loop comes apart, the side cut through by the slot, is that many
//!   faces). The far face keeps its uses that do not go, joined at the far ends: its lens
//!   goes with the walls' parts, as the pin's `walls_cut_through` leaves the far face's region
//!   cut and only rebuilds it.
//!
//! The walk's first exit must be established: every meeting of a stretch it takes with a
//! wall's edge proved to be all of them, and one piece only to go on along where a piece
//! ends, no stretch taken twice by the two walks. Where that is not so the lens is
//! undecided ([`Walked::Undecided`]): it is left as it is, and no other route (the PF1283
//! chain) is chosen in its place, as the pin's walk keeps one used set and refuses a
//! second successor.
//!
//! The pin polishes each crossing onto the two edge curves (`polished_contact`), because it
//! finds crossings in uv within the uv tolerance. scx finds the lens's ends, the crossings
//! of the face's own loops, in closed form on the edges' lines and circles
//! ([`super::carrier_meets`]), so there is nothing to polish there. That is the entrance
//! only: the far ends are the walk's meetings in 3D ([`Curve::meetings`]), whose
//! completeness the walk asks for itself.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, LoopRecord, Origin, VertexId};
use scx_curve::{Curve, CurveError, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::invert::Inversion;
use scx_num::vector3d::{Point3, Vec3};

use super::{Piece, absent, merge_into, on_walls, unwritten};
use crate::error::LocalError;
use crate::replace::{NewCurve, Work};

/// The two walks of a lens cut through to another face ([`meet_through`]).
pub(super) struct Through {
    /// From each of the lens's ends, the meet's pieces to its far end.
    paths: [Vec<Piece>; 2],
    /// Each walk's far end and the edges of the two walls through it.
    far: [(Point3, [EdgeId; 2]); 2],
    /// The face both far edges bound besides the walls.
    other: FaceId,
}

/// What a search of the walks comes to: found; decided to be none (the lens is another
/// case, for the caller's other routes); or undecided, where the evidence is not complete
/// (a meeting not proved to be all, a fork in the section, a stretch walked twice), so that
/// the lens is left as it is and no other route is chosen in its place.
#[derive(Debug)]
pub(super) enum Walked<T> {
    Found(T),
    Not,
    Undecided,
}

/// A walk's end: where it stops, and the walls' edges met there.
#[derive(Debug, PartialEq)]
struct Hit {
    at: Point3,
    edges: [EdgeId; 2],
}

/// A wall's edge a walk may leave by: its id, its wall's index, its curve and interval.
type WallEdge = (EdgeId, usize, Curve, Extent1d);

/// A walk: the stretches it takes (each piece's index, its stretch and whether it runs up
/// the piece) and where it leaves the walls.
#[derive(Debug, PartialEq)]
struct Walk {
    stretches: Vec<(usize, Extent1d, bool)>,
    hit: Hit,
}

/// The walks of a one-sided lens of `f` between `ends`, its walls leaving on `side`, from
/// each end to the far end where the walls' meet leaves both (module docs). [`Walked::Not`]
/// where no walk leaves an end, or the far ends are not as the module docs say;
/// [`Walked::Undecided`] where an end has more than one walk, or a walk is undecided
/// ([`walk`]), or the two walks share a stretch.
#[allow(clippy::too_many_arguments)]
pub(super) fn meet_through(
    work: &mut Work<'_, '_>,
    draft: &Draft,
    f: FaceId,
    walls: [FaceId; 2],
    named: EdgeId,
    ends: [VertexId; 2],
    side: f64,
    outward: Vec3,
    lens: &BTreeSet<EdgeId>,
) -> Result<Walked<Through>, LocalError> {
    let corners = work.work_box(&BTreeSet::new())?;
    let pieces: Vec<(Curve, Extent1d)> = match work.section(named, walls[0], walls[1], &corners) {
        Ok(NewCurve::Pieces(pieces, _)) => pieces.into_iter().map(|p| (p.curve, p.span)).collect(),
        Ok(_) | Err(LocalError::Unsupported(_)) => return Ok(Walked::Not),
        Err(e) => return Err(e),
    };
    // Each wall's edges besides the lens's: where a walk may leave the walls. An edge of both
    // walls is not this case.
    let mut edges: Vec<WallEdge> = Vec::new();
    for (k, &w) in walls.iter().enumerate() {
        let face = draft.face(w).ok_or_else(|| absent(w.into()))?;
        for lp in &face.record().loops {
            for u in &lp.uses {
                if lens.contains(&u.edge) {
                    continue;
                }
                match edges.iter().find(|x| x.0 == u.edge) {
                    Some(x) if x.1 != k => return Ok(Walked::Not),
                    Some(_) => {}
                    None => {
                        let g = draft.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
                        if let EdgeShape::Curve { curve, interval } = &g.geometry().shape {
                            edges.push((u.edge, k, curve.clone(), *interval));
                        }
                    }
                }
            }
        }
    }
    let tol = work.tol;
    let mut paths: Vec<Vec<Piece>> = Vec::with_capacity(2);
    let mut far: Vec<(Point3, [EdgeId; 2])> = Vec::with_capacity(2);
    // The stretches walked so far: a later walk may not take one again.
    let mut used: Vec<(usize, Extent1d)> = Vec::new();
    for &end in &ends {
        let Some(s) = draft.vertex(end).map(|v| v.record().point) else {
            return Ok(Walked::Not);
        };
        let leaves = |c: &Curve, iv: Extent1d| (c.point(iv.mid()) - s).dot(outward) * side > 0.0;
        let mut found: Option<(Vec<Piece>, Walk)> = None;
        for (first, (curve, span)) in pieces.iter().enumerate() {
            let t0 = match work
                .feet
                .invert(curve, s, Some(span), work.budget, work.stop)?
            {
                Inversion::Inside(x) if x.distance <= tol => x.at,
                _ => continue,
            };
            for up in [true, false] {
                let w = match walk(
                    &pieces,
                    &edges,
                    (first, t0, up),
                    s,
                    &used,
                    &leaves,
                    (tol, &mut *work.budget, work.stop),
                ) {
                    Ok(Walked::Found(w)) => w,
                    Ok(Walked::Not) => continue,
                    Err(e @ (CurveError::Stopped | CurveError::Exhausted(_))) => {
                        return Err(e.into());
                    }
                    // A meeting the curves could not read is not established either.
                    Ok(Walked::Undecided) | Err(_) => return Ok(Walked::Undecided),
                };
                let path: Vec<Piece> = w
                    .stretches
                    .iter()
                    .filter_map(|&(i, iv, up)| pieces.get(i).map(|(c, _)| (c.clone(), iv, up)))
                    .collect();
                if !on_walls(work, &walls, &path)? {
                    continue;
                }
                if found.is_some() {
                    return Ok(Walked::Undecided);
                }
                found = Some((path, w));
            }
        }
        let Some((path, w)) = found else {
            return Ok(Walked::Not);
        };
        // The far end: away from the lens's ends.
        let lens_ends = ends
            .iter()
            .filter_map(|&v| draft.vertex(v).map(|x| x.record().point));
        if lens_ends.into_iter().any(|p| p.distance(w.hit.at) <= tol) {
            return Ok(Walked::Not);
        }
        used.extend(w.stretches.iter().map(|&(i, iv, _)| (i, iv)));
        paths.push(path);
        far.push((w.hit.at, w.hit.edges));
    }
    let (Ok(paths), Ok(far)) = (
        <[Vec<Piece>; 2]>::try_from(paths),
        <[(Point3, [EdgeId; 2]); 2]>::try_from(far),
    ) else {
        return Ok(Walked::Not);
    };
    if far[0].0.distance(far[1].0) <= tol {
        return Ok(Walked::Not);
    }
    // The far face: across every far edge from its wall.
    let mut other: Option<FaceId> = None;
    for (_, es) in &far {
        for (k, &e) in es.iter().enumerate() {
            let edge = draft.edge(e).ok_or_else(|| absent(e.into()))?;
            let across: Vec<FaceId> = edge
                .fins()
                .map(|x| x.face)
                .filter(|&g| Some(&g) != walls.get(k))
                .collect();
            let [g] = across[..] else {
                return Ok(Walked::Not);
            };
            if g == f || walls.contains(&g) || other.is_some_and(|o| o != g) {
                return Ok(Walked::Not);
            }
            other = Some(g);
        }
    }
    let Some(other) = other else {
        return Ok(Walked::Not);
    };
    Ok(Walked::Found(Through { paths, far, other }))
}

/// The distance from p + t v to the line (q, d) is
/// |(p - q) x d + t (v x d)| / |d|. One component alone can
/// prove the gap. Cross before enclosing the parameter range
/// so a long edge parallel to the walk stays narrow.
fn clear_of_line(edge: &scx_curve::Line, over: Extent1d, path: &scx_curve::Line, tol: f64) -> bool {
    use scx_num::interval::Ivl;
    let d = path.direction().map(Ivl::from);
    let at = edge.origin().map(Ivl::from) - path.origin().map(Ivl::from);
    let v = edge.direction().map(Ivl::from);
    let x = at.cross(d) + v.cross(d) * Ivl::new(over.min(), over.max());
    let bound = (Ivl::from(tol) * d.dot(d).sqrt()).hi;
    bound.is_finite()
        && [x.x, x.y, x.z]
            .into_iter()
            .any(|a| a.is_finite() && (a.lo > bound || a.hi < -bound))
}

/// Whether the stretch `iv` of piece `j` shares more than an end with one of `used` (the
/// other walk's) or of `mine` (this walk's so far).
fn taken_again(
    used: &[(usize, Extent1d)],
    mine: &[(usize, Extent1d, bool)],
    j: usize,
    iv: Extent1d,
) -> bool {
    let over = |i: usize, u: Extent1d| i == j && u.min() < iv.max() && iv.min() < u.max();
    used.iter().any(|&(i, u)| over(i, u)) || mine.iter().any(|&(i, u, _)| over(i, u))
}

/// The walk from `s`, on piece `start.0` at its parameter `start.1` and running up it or not
/// (`start.2`), over the pieces that join on, to the first point past `s` where it meets the
/// walls' `edges`: the stretches walked and that point, where one edge of each wall passes,
/// inside both (the pin's `cut_passing_walls` walk).
///
/// [`Walked::Not`] where a stretch does not leave on the walls' side (`leaves`), the walk
/// ends with no piece to go on along, or its first meeting is another (an end of an edge, an
/// edge of one wall only, two edges of one wall, an overlap). [`Walked::Undecided`] where the
/// first meeting is not established: a stretch's meetings with an edge not proved to be all
/// of them (`Meetings::proved`, as `crossing`'s general crossings ask), more than one piece
/// to go on along (a fork, read alike whatever the pieces' order), or a stretch taken again,
/// by this walk or by `used` (a closed piece may be walked in two parts that share only an
/// end: its wrap).
fn walk(
    pieces: &[(Curve, Extent1d)],
    edges: &[WallEdge],
    start: (usize, f64, bool),
    s: Point3,
    used: &[(usize, Extent1d)],
    leaves: &dyn Fn(&Curve, Extent1d) -> bool,
    (tol, budget, stop): (f64, &mut Budget, &Stop),
) -> Result<Walked<Walk>, CurveError> {
    let (mut i, mut t, mut up) = start;
    let mut stretches: Vec<(usize, Extent1d, bool)> = Vec::new();
    // Each piece at most twice (a closed one in its two parts); past that a stretch repeats.
    for _ in 0..=2 * pieces.len() {
        let Some((c, span)) = pieces.get(i) else {
            return Ok(Walked::Not);
        };
        let end = if up { span.max() } else { span.min() };
        let Some(iv) = Extent1d::new(t.min(end), t.max(end)) else {
            return Ok(Walked::Not);
        };
        // Every meet of the walls' edges with this stretch, past `s`: all of them, proved.
        let mut hits: Vec<(f64, Point3, EdgeId, usize)> = Vec::new();
        for (e, k, ce, ie) in edges {
            // perf: a side opened by many bores has many straight edges.
            // A whole edge clear of the line of the walk has no hit in
            // either direction. Only ask for meetings of the rest.
            if let (Curve::Line(edge), Curve::Line(path)) = (ce, c)
                && clear_of_line(edge, *ie, path, tol)
            {
                stop.check()?;
                continue;
            }
            let found = ce.meetings(*ie, c, iv, tol, budget, stop)?;
            if !found.proved {
                return Ok(Walked::Undecided);
            }
            for m in &found.meets {
                match *m {
                    Meeting::Point { t: [_, tp], .. } => {
                        let p = c.point(tp);
                        if p.distance(s) <= tol {
                            continue;
                        }
                        hits.push((tp, p, *e, *k));
                    }
                    Meeting::Overlap { .. } => return Ok(Walked::Not),
                }
            }
        }
        let nearest = hits
            .iter()
            .map(|h| h.0)
            .reduce(|a, b| if (b > a) == up { a } else { b });
        if let Some(th) = nearest {
            let at = c.point(th);
            let (mut ea, mut eb) = (None, None);
            for h in hits.iter().filter(|h| h.1.distance(at) <= tol) {
                // Inside the edge, not at one of its ends.
                let Some((_, _, ce, ie)) = edges.iter().find(|x| x.0 == h.2) else {
                    return Ok(Walked::Not);
                };
                if [ie.min(), ie.max()]
                    .iter()
                    .any(|&x| ce.point(x).distance(at) <= tol)
                {
                    return Ok(Walked::Not);
                }
                let slot = if h.3 == 0 { &mut ea } else { &mut eb };
                if slot.is_some_and(|x| x != h.2) {
                    return Ok(Walked::Not);
                }
                *slot = Some(h.2);
            }
            let (Some(ea), Some(eb)) = (ea, eb) else {
                return Ok(Walked::Not);
            };
            let Some(last) = Extent1d::new(t.min(th), t.max(th)) else {
                return Ok(Walked::Not);
            };
            if !leaves(c, last) {
                return Ok(Walked::Not);
            }
            if taken_again(used, &stretches, i, last) {
                return Ok(Walked::Undecided);
            }
            stretches.push((i, last, up));
            return Ok(Walked::Found(Walk {
                stretches,
                hit: Hit {
                    at,
                    edges: [ea, eb],
                },
            }));
        }
        if !leaves(c, iv) {
            return Ok(Walked::Not);
        }
        if taken_again(used, &stretches, i, iv) {
            return Ok(Walked::Undecided);
        }
        stretches.push((i, iv, up));
        // The one piece that begins or ends where this one ends, other than this one back.
        let q = c.point(end);
        let mut next: Vec<(usize, f64, bool)> = Vec::new();
        for (j, (d, dspan)) in pieces.iter().enumerate() {
            let (lo, hi) = (dspan.min(), dspan.max());
            if (j != i || up) && d.point(lo).distance(q) <= tol {
                next.push((j, lo, true));
            }
            if (j != i || !up) && d.point(hi).distance(q) <= tol {
                next.push((j, hi, false));
            }
        }
        match next[..] {
            [] => return Ok(Walked::Not),
            [one] => (i, t, up) = one,
            _ => return Ok(Walked::Undecided),
        }
    }
    Ok(Walked::Undecided)
}

/// The walls of a lens of `ends` (its edges `lens`, its vertices besides its ends `inner`)
/// cut along the walks `through` (module docs): the faces whose loops are now fitted (the
/// walls and the faces they came apart into) and the far face, whose loops are rebuilt and
/// written. `None` where the cut does not close as the module docs say.
pub(super) fn cut_through(
    work: &mut Work<'_, '_>,
    draft: &mut Draft,
    lens: &BTreeSet<EdgeId>,
    inner: &BTreeSet<VertexId>,
    ends: [VertexId; 2],
    walls: [FaceId; 2],
    through: &Through,
) -> Result<Option<(BTreeSet<FaceId>, FaceId)>, LocalError> {
    let tol = work.tol;
    // 1. The far edges cut at the far ends, one vertex each.
    let mut parts: BTreeMap<EdgeId, Vec<EdgeId>> = BTreeMap::new();
    let mut far_v: Vec<VertexId> = Vec::with_capacity(2);
    for (p, es) in &through.far {
        let mut made: Vec<VertexId> = Vec::with_capacity(2);
        for &e in es {
            let now = parts.entry(e).or_insert_with(|| vec![e]).clone();
            let mut cut = None;
            for piece in now {
                let g = draft.edge(piece).ok_or_else(|| absent(piece.into()))?;
                let EdgeShape::Curve { curve, interval } = &g.geometry().shape else {
                    continue;
                };
                let (curve, interval) = (curve.clone(), *interval);
                if [interval.min(), interval.max()]
                    .iter()
                    .any(|&x| curve.point(x).distance(*p) <= tol)
                {
                    return Ok(None);
                }
                let foot =
                    match work
                        .feet
                        .invert(&curve, *p, Some(&interval), work.budget, work.stop)?
                    {
                        Inversion::Inside(x) if x.distance <= tol => x,
                        _ => continue,
                    };
                let Ok((v, rest)) = draft.split_edge(piece, foot.at) else {
                    return Ok(None);
                };
                parts.entry(e).or_default().push(rest);
                cut = Some(v);
                break;
            }
            let Some(v) = cut else {
                return Ok(None);
            };
            made.push(v);
        }
        let [va, vb] = made[..] else {
            return Ok(None);
        };
        merge_into(draft, [vb, va], work.budget, work.stop)?;
        draft.vertex_mut(va).ok_or_else(|| absent(va.into()))?.point = *p;
        far_v.push(va);
    }
    // 2. Each walk a chain of new edges from its lens end to its far end.
    let mut jumps: BTreeMap<VertexId, (VertexId, Vec<EdgeUse>)> = BTreeMap::new();
    let mut made_edges: Vec<EdgeId> = Vec::new();
    for ((path, &from), &to) in through.paths.iter().zip(&ends).zip(&far_v) {
        let mut chain: Vec<VertexId> = vec![from];
        for (curve, interval, forward) in path.iter().take(path.len().saturating_sub(1)) {
            let p = curve.point(if *forward {
                interval.max()
            } else {
                interval.min()
            });
            let j = draft.add_vertex(scx_brep::VertexRecord::new(p))?;
            if draft.derive(j, Origin::Free).is_err() {
                return Ok(None);
            }
            chain.push(j);
        }
        chain.push(to);
        let mut along: Vec<EdgeUse> = Vec::with_capacity(path.len());
        for (k, (curve, interval, forward)) in path.iter().enumerate() {
            let (Some(&a), Some(&b)) = (chain.get(k), chain.get(k + 1)) else {
                return Ok(None);
            };
            let m = draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve.clone(),
                    interval: *interval,
                },
                if *forward { [a, b] } else { [b, a] },
            ))?;
            if draft.derive(m, Origin::Free).is_err() {
                return Ok(None);
            }
            made_edges.push(m);
            let sense = if *forward {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            along.push(EdgeUse::new(m, sense, unwritten()));
        }
        let back: Vec<EdgeUse> = along
            .iter()
            .rev()
            .map(|u| EdgeUse::new(u.edge, u.sense.reversed(), unwritten()))
            .collect();
        jumps.insert(from, (to, along));
        jumps.insert(to, (from, back));
    }
    // 3. Each wall traced along the walks: the loops through the lens go.
    let mut fitted: BTreeSet<FaceId> = BTreeSet::new();
    let mut gone: BTreeSet<EdgeId> = lens.clone();
    let mut by_wall: Option<([scx_brep::ShellId; 2], BTreeMap<EdgeId, Sense>)> = None;
    for wall in walls {
        let record = draft
            .face(wall)
            .ok_or_else(|| absent(wall.into()))?
            .record()
            .clone();
        let Some(cycles) = traced(draft, &record.loops, &jumps, &BTreeSet::new()) else {
            return Ok(None);
        };
        let mut kept: Vec<(usize, Vec<EdgeUse>)> = Vec::new();
        for (first, cycle) in cycles {
            if cycle.iter().any(|u| lens.contains(&u.edge)) {
                gone.extend(
                    cycle
                        .iter()
                        .map(|u| u.edge)
                        .filter(|e| !made_edges.contains(e)),
                );
            } else {
                kept.push((first, cycle));
            }
        }
        // Each walk's edges once in the wall's kept loops, each the other way round from
        // the other wall's use of it as each wall faces the same shell: a loop runs round its
        // surface's normal, and a wall whose shells (`sides`, front then back) are the other's
        // swapped (a bore's wall, its normal into the material, beside a side whose normal is
        // out of it) runs the edge the same way.
        let mut senses: BTreeMap<EdgeId, Sense> = BTreeMap::new();
        for u in kept.iter().flat_map(|(_, c)| c) {
            if made_edges.contains(&u.edge) && senses.insert(u.edge, u.sense).is_some() {
                return Ok(None);
            }
        }
        if senses.len() != made_edges.len() {
            return Ok(None);
        }
        if let Some((sides, before)) = &by_wall {
            let swapped = if record.sides == *sides {
                false
            } else if record.sides == [sides[1], sides[0]] {
                true
            } else {
                return Ok(None);
            };
            let want = |s: &Sense| if swapped { *s } else { s.reversed() };
            if before.iter().any(|(e, s)| senses.get(e) != Some(&want(s))) {
                return Ok(None);
            }
        }
        by_wall = Some((record.sides, senses));
        kept.sort_by_key(|(first, _)| *first);
        if !rewrite(draft, wall, &record, kept, &mut fitted)? {
            return Ok(None);
        }
    }
    // 4. The far face keeps its uses that do not go, joined at the far ends.
    let g = through.other;
    let record = draft
        .face(g)
        .ok_or_else(|| absent(g.into()))?
        .record()
        .clone();
    let at_far: BTreeMap<VertexId, (VertexId, Vec<EdgeUse>)> =
        far_v.iter().map(|&v| (v, (v, Vec::new()))).collect();
    let Some(cycles) = traced(draft, &record.loops, &at_far, &gone) else {
        return Ok(None);
    };
    if cycles.len() > record.loops.len() {
        return Ok(None);
    }
    let mut loops: Vec<(usize, Vec<EdgeUse>)> = cycles;
    loops.sort_by_key(|(first, _)| *first);
    draft
        .edit_face(g, |rec| {
            rec.loops = loops.into_iter().map(|(_, c)| LoopRecord::new(c)).collect();
        })
        .ok_or_else(|| absent(g.into()))?;
    // 5. What goes: the lens, the walls' parts beyond and the vertices they leave alone.
    let mut alone: BTreeSet<VertexId> = inner.clone();
    for e in &gone {
        if let Some(x) = draft.edge(*e) {
            if !x.is_wire() {
                return Ok(None);
            }
            alone.extend(x.geometry().ends);
        }
    }
    for e in &gone {
        draft.remove_edge(*e);
    }
    for v in alone {
        if draft.vertex(v).is_some_and(|x| x.edges().next().is_none()) {
            draft.remove_vertex(v);
        }
    }
    Ok(Some((fitted, g)))
}

/// `wall` with the loops `kept` (each with the least index of the old loops it took uses
/// from, outer first): as many loops as before, or a face of one loop come apart as that many
/// faces. Whether it is so.
fn rewrite(
    draft: &mut Draft,
    wall: FaceId,
    record: &scx_brep::FaceRecord,
    kept: Vec<(usize, Vec<EdgeUse>)>,
    fitted: &mut BTreeSet<FaceId>,
) -> Result<bool, LocalError> {
    if kept.is_empty() {
        return Ok(false);
    }
    if kept.len() == record.loops.len() {
        draft
            .edit_face(wall, |rec| {
                rec.loops = kept.into_iter().map(|(_, c)| LoopRecord::new(c)).collect();
            })
            .ok_or_else(|| absent(wall.into()))?;
        fitted.insert(wall);
        return Ok(true);
    }
    if record.loops.len() != 1 {
        return Ok(false);
    }
    let mut each = kept.into_iter();
    let Some((_, first)) = each.next() else {
        return Ok(false);
    };
    draft
        .edit_face(wall, |rec| rec.loops = vec![LoopRecord::new(first)])
        .ok_or_else(|| absent(wall.into()))?;
    fitted.insert(wall);
    for (_, lp) in each {
        let mut part = record.clone();
        part.loops = vec![LoopRecord::new(lp)];
        let new = draft.add_face(part)?;
        if draft.derive(new, Origin::Face(wall)).is_err() {
            return Ok(false);
        }
        fitted.insert(new);
    }
    Ok(true)
}

/// The loops `loops`' uses fall into, those of `skip` left out, where a use ending at a
/// vertex of `jumps` goes on along its uses to its other vertex and there to the one use
/// starting at it, and any other use to the next of its loop: each with the least index of
/// the loops it took uses from. `None` where a use has no one next (a vertex of `jumps`
/// started from by none or several uses, or a next use left out).
fn traced(
    draft: &Draft,
    loops: &[LoopRecord],
    jumps: &BTreeMap<VertexId, (VertexId, Vec<EdgeUse>)>,
    skip: &BTreeSet<EdgeId>,
) -> Option<Vec<(usize, Vec<EdgeUse>)>> {
    let span = |u: &EdgeUse| -> Option<[VertexId; 2]> {
        let [a, b] = draft.edge(u.edge)?.geometry().ends;
        Some(if u.sense == Sense::Forward {
            [a, b]
        } else {
            [b, a]
        })
    };
    // Every use kept, by (loop, place).
    let mut all: Vec<(usize, usize)> = Vec::new();
    for (l, lp) in loops.iter().enumerate() {
        for (i, u) in lp.uses.iter().enumerate() {
            if !skip.contains(&u.edge) {
                all.push((l, i));
            }
        }
    }
    let use_at = |(l, i): (usize, usize)| loops.get(l).and_then(|lp| lp.uses.get(i));
    let starting = |v: VertexId| -> Option<(usize, usize)> {
        let mut at = all
            .iter()
            .copied()
            .filter(|&k| use_at(k).and_then(span).is_some_and(|s| s[0] == v));
        let k = at.next()?;
        at.next().is_none().then_some(k)
    };
    let mut seen: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut out = Vec::new();
    for &k0 in &all {
        if seen.contains(&k0) {
            continue;
        }
        let mut cycle: Vec<EdgeUse> = Vec::new();
        let mut least = k0.0;
        let mut k = k0;
        loop {
            if !seen.insert(k) {
                return None;
            }
            least = least.min(k.0);
            let u = use_at(k)?;
            cycle.push(u.clone());
            let [_, end] = span(u)?;
            let next = if let Some((to, uses)) = jumps.get(&end) {
                cycle.extend(uses.iter().cloned());
                starting(*to)?
            } else {
                let n = loops.get(k.0)?.uses.len();
                let j = (k.0, (k.1 + 1) % n);
                if skip.contains(&use_at(j)?.edge) {
                    return None;
                }
                j
            };
            if next == k0 {
                break;
            }
            k = next;
        }
        out.push((least, cycle));
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
    use std::sync::Arc;

    use scx_brep::EdgeId;
    use scx_curve::{Circle, Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{Walk, Walked, WallEdge, walk};

    const TOL: f64 = 1e-7;

    fn e(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    /// The line from `a` to `b`, at 0 and 1.
    fn line(a: Point3, b: Point3) -> Curve {
        Curve::Line(Line::new(a, b - a).unwrap())
    }

    /// The circle of radius `r` about `c` in the plane z = `c.z`, from +x.
    fn circle(c: Point3, r: f64) -> Curve {
        let f = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// Two walls' edges crossing transversally at `at`, square to each other's run there:
    /// the far pair, wall 0's edge `EdgeId(0)` and wall 1's `EdgeId(1)`.
    fn far_pair(at: Point3, along: [Vec3; 2]) -> Vec<WallEdge> {
        (0..2)
            .map(|k| {
                let d = along[k];
                (
                    EdgeId::from_raw(u32::try_from(k).unwrap()),
                    k,
                    line(at - d, at + d),
                    e(0.0, 1.0),
                )
            })
            .collect()
    }

    fn go(
        pieces: &[(Curve, Extent1d)],
        edges: &[WallEdge],
        start: (usize, f64, bool),
        used: &[(usize, Extent1d)],
    ) -> Walked<Walk> {
        let s = pieces[start.0].0.point(start.1);
        let leaves = |_: &Curve, _: Extent1d| true;
        walk(
            pieces,
            edges,
            start,
            s,
            used,
            &leaves,
            (TOL, &mut Budget::new(200_000), &Stop::new()),
        )
        .unwrap()
    }

    #[test]
    fn only_a_strict_gap_clears_a_wall_edge_of_the_line_of_the_walk() {
        let path = Line::new(p(1., 2., 3.), Vec3::new(0., 0., -2.)).unwrap();
        let edge = |gap| Line::new(p(1. + gap, 1., 4.), Vec3::Y).unwrap();
        let span = e(0., 2.);
        let tol = 0.125;
        assert!(super::clear_of_line(&edge(0.25), span, &path, tol));
        for gap in [0., tol, -tol] {
            assert!(!super::clear_of_line(&edge(gap), span, &path, tol));
        }
        let skew = Line::new(p(1., 1., 0.), Vec3::new(0., 1., 2.)).unwrap();
        assert!(super::clear_of_line(&skew, e(0., 0.5), &path, tol));
        assert!(!super::clear_of_line(&skew, span, &path, tol));
    }

    /// A circle's top (0, 5, 0) crossed by wall 0's edge up z and wall 1's along x + z.
    fn rim_and_pair() -> (Vec<(Curve, Extent1d)>, Vec<WallEdge>) {
        let pieces = vec![(circle(p(0.0, 0.0, 0.0), 5.0), e(0.0, PI))];
        let edges = far_pair(
            p(0.0, 5.0, 0.0),
            [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 1.0)],
        );
        (pieces, edges)
    }

    #[test]
    fn a_walk_leaves_where_an_edge_of_each_wall_crosses_it() {
        let (pieces, edges) = rim_and_pair();
        let Walked::Found(w) = go(&pieces, &edges, (0, 0.0, true), &[]) else {
            panic!("no walk");
        };
        assert!(w.hit.at.distance(p(0.0, 5.0, 0.0)) <= 1e-9, "{:?}", w.hit);
        assert_eq!(w.hit.edges, [EdgeId::from_raw(0), EdgeId::from_raw(1)]);
        assert_eq!(w.stretches.len(), 1);
        assert!((w.stretches[0].1.max() - FRAC_PI_2).abs() <= 1e-9);
    }

    /// A wall's edge touching the rim before the far pair is not passed as if nothing were
    /// there. Two circles that touch are proved to meet in that one point: the walk's first
    /// meeting is with one wall alone, so there is no walk. An edge of two bowls that touches
    /// the rim twice, with a corner four reaches off it between, is not proved
    /// (`Meetings::proved` false): the walk is undecided.
    #[test]
    fn an_edge_unresolved_ahead_of_a_good_far_pair_leaves_the_walk_undecided() {
        let (pieces, mut edges) = rim_and_pair();
        let r = 1.0;
        let at = p(
            6.0 * fmath::cos(FRAC_PI_4),
            6.0 * fmath::sin(FRAC_PI_4),
            0.0,
        );
        edges.push((EdgeId::from_raw(2), 0, circle(at, r), e(0.0, TAU)));
        assert!(matches!(
            go(&pieces, &edges, (0, 0.0, true), &[]),
            Walked::Not
        ));
        let (out, along) = (
            Vec3::new(fmath::cos(FRAC_PI_4), fmath::sin(FRAC_PI_4), 0.0),
            Vec3::new(-fmath::sin(FRAC_PI_4), fmath::cos(FRAC_PI_4), 0.0),
        );
        let points = [
            (-2.0, 4.0),
            (-1.0, -4.0),
            (0.0, 4.0),
            (1.0, -4.0),
            (2.0, 4.0),
        ]
        .iter()
        .map(|&(x, h)| {
            let q = p(0.0, 0.0, 0.0) + out * (5.0 + h * TOL) + along * (x * 20.0 * TOL);
            [q.x, q.y, q.z]
        })
        .collect();
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let bowls = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        edges.pop();
        edges.push((EdgeId::from_raw(2), 0, bowls, e(0.0, 2.0)));
        assert!(matches!(
            go(&pieces, &edges, (0, 0.0, true), &[]),
            Walked::Undecided
        ));
    }

    /// Where the section forks (a dead end and a piece going on), the walk is undecided
    /// whichever order the pieces come in, not the first piece's.
    #[test]
    fn a_fork_in_the_section_is_undecided_in_either_order() {
        let up = (line(p(0.0, 0.0, 0.0), p(0.0, 0.0, 5.0)), e(0.0, 1.0));
        let on = (line(p(0.0, 0.0, 5.0), p(0.0, 0.0, 10.0)), e(0.0, 1.0));
        let dead = (line(p(0.0, 0.0, 5.0), p(3.0, 0.0, 5.0)), e(0.0, 1.0));
        let edges = far_pair(
            p(0.0, 0.0, 8.0),
            [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)],
        );
        for pieces in [
            vec![up.clone(), on.clone(), dead.clone()],
            vec![up.clone(), dead.clone(), on.clone()],
        ] {
            assert!(matches!(
                go(&pieces, &edges, (0, 0.0, true), &[]),
                Walked::Undecided
            ));
        }
        // Without the dead end the walk goes on to the pair.
        let Walked::Found(w) = go(&[up, on], &edges, (0, 0.0, true), &[]) else {
            panic!("no walk");
        };
        assert_eq!(w.stretches.len(), 2);
    }

    /// A stretch the other walk took is not taken again.
    #[test]
    fn a_stretch_the_other_walk_took_is_undecided() {
        let pieces = vec![(line(p(0.0, 0.0, 0.0), p(0.0, 0.0, 10.0)), e(0.0, 1.0))];
        let edges = far_pair(
            p(0.0, 0.0, 8.0),
            [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)],
        );
        assert!(matches!(
            go(&pieces, &edges, (0, 0.2, true), &[(0, e(0.5, 0.9))]),
            Walked::Undecided
        ));
        // Apart from it (meeting only at an end) the walk is found.
        assert!(matches!(
            go(&pieces, &edges, (0, 0.2, true), &[(0, e(0.0, 0.2))]),
            Walked::Found(_)
        ));
    }

    /// A closed piece walked round past its period's start: two parts that share only an end
    /// (its wrap), from pi up to 2 pi, then from 0 to the pair at pi / 2.
    #[test]
    fn a_walk_wraps_round_a_closed_piece() {
        let pieces = vec![(circle(p(0.0, 0.0, 0.0), 5.0), e(0.0, TAU))];
        let edges = far_pair(
            p(0.0, 5.0, 0.0),
            [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 1.0)],
        );
        let Walked::Found(w) = go(&pieces, &edges, (0, PI, true), &[]) else {
            panic!("no walk");
        };
        assert_eq!(w.stretches.len(), 2, "{:?}", w.stretches);
        assert!((w.stretches[0].1.min() - PI).abs() <= 1e-12);
        assert!((w.stretches[1].1.max() - FRAC_PI_2).abs() <= 1e-9);
    }
}
