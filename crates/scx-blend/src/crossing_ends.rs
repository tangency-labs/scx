// Written for solidcorex. Apache-2.0.
//! Chamfers whose Ends meet across an edge not asked, built in passes (pin #19065, #3184,
//! `blend_corner::crossing_ends`).
//!
//! Two chamfered edges `E_i` and `E_j` on a face `A` end at the two vertices `V_i`, `V_j`
//! of an edge `e` of `A` that is not asked (a box's top edges after its upright edges were
//! chamfered: `e` is the short top edge of an upright chamfer `F`). Each End is the
//! ordinary single-edge End on `F`. Where the two bands reach across `e` past each other,
//! the two End ribs cross on `F` and the two rails cross on `A`: the result needs a vertex
//! on `F` where both chamfer planes meet it, which no per-vertex End makes.
//!
//! A chamfer between two planes keeps, near the corner, the half-space on the material's
//! side of its plane, and the part it leaves is the part's intersection with those
//! half-spaces. Intersections commute, so the edges chamfered in passes, no two edges
//! of one pass meeting this way, build the same solid as the joint chamfer would: each End
//! of the second pass is the single-edge End on the first pass's chamfer. A band may reach
//! past `e`'s far end: the first pass then takes `e` off whole and the second pick's edge
//! ends on the first's chamfer. The half-spaces hold only where each chamfer is cut on its
//! end face's plane, so each pass is told which of its ends meet another pick ([`Passes::meets`],
//! row `PF7628`); a chamfer's other ends are cut as a lone chamfer's. Where the bands
//! cover the whole edge of a pick, no edge is left to chamfer in a later pass, though its
//! chamfer still cuts the part below: the passes are then each built on the part as asked
//! and the solids intersected.
//!
//! **Where a run is broken.** A pick that leaves its run goes in another pass than the pick it
//! shares a corner with, so the two meet at that corner as two picks meet across `e` (row
//! `PF7768`): both ends are told, and the later pick's edge is cut there as far as the earlier
//! one's band reaches along it, `d / sin(turn)`, which counts towards the edge being covered.
//! Unsaid, a turn of less than 10 degrees read as a smooth end, whose cap left a stub, and a
//! wide band left the later pass no edge.
//!
//! **Where the bands meet.** Along `e`, from `V_i` towards `V_j` (length `L`), the band of
//! `E_i` on `A` reaches `d_i / sin(theta_i)`, `theta_i` the angle between `E_i` and `e` at
//! `V_i` and `d_i` the chamfer's setback. The bands overlap across `e` where
//! `d_i / sin(theta_i) + d_j / sin(theta_j) > L` past the body's resolution; at equality the
//! short edge collapses and the joint construction builds it. The pair is taken only where
//! the overlap is local to the corner: each edge runs away from the other's band (its
//! direction has a positive part along the other band's inward normal in `A`) and each
//! rail has left the other's band by its edge's far end, so parallel, converging or slowly
//! parting edges (a thin wall's two top edges, a tapered top, whose bands overlap along
//! their whole length) stay with the joint construction and the band check's refusal.
//!
//! Only equal chamfers of straight convex edges between two planes are planned. A meeting
//! end is a vertex of three edges, with `A`'s corner convex there; `e` is a line not asked,
//! its other face a plane. Asked edges that share a vertex go in one pass, so every corner
//! the joint construction would build between them is built by it in that pass. Where such
//! a run links the two picks of a meeting, the later pick leaves the run and goes alone (the
//! earlier where the later runs straight on into another pick, or keeps a facet's corner);
//! the runs are then coloured over the meetings, two passes where they close no odd ring and
//! a third where they do. Decided from the geometry before anything is
//! built: topology, one tangent per edge end, and each asked edge's convexity.

use std::collections::BTreeSet;

use scx_base::union_find::{join, root};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::plan::{BlendAsk, Character};
use crate::runout::{leaving, outward};
use crate::{Chamfer, PlanError, Size};

/// An asked edge as the plan reads it: a line between two planes, with its setback.
struct Pick {
    edge: EdgeId,
    size: f64,
    ends: [VertexId; 2],
    faces: [FaceId; 2],
}

/// A candidate meeting: picks `i` and `j`, the vertex of each at the edge `e` not asked
/// between them, and the face `A` both lie on along `e`.
struct Candidate {
    picks: [usize; 2],
    at: [VertexId; 2],
    e: EdgeId,
    face: FaceId,
}

fn is_plane(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
}

/// The two distinct faces of `e`, a line; `None` for another curve or a non-manifold edge.
fn line_faces(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let pair: [FaceId; 2] = faces.try_into().ok()?;
    (pair[0] != pair[1]).then_some(pair)
}

fn pick(body: &Brep, edge: EdgeId, size: f64) -> Option<Pick> {
    if !(size.is_finite() && size > 0.0) {
        return None;
    }
    let faces = line_faces(body, edge)?;
    if !faces.iter().all(|&f| is_plane(body, f)) {
        return None;
    }
    let g = body.edge(edge)?;
    let ends = [g.start().id(), g.end().id()];
    (ends[0] != ends[1]).then_some(Pick {
        edge,
        size,
        ends,
        faces,
    })
}

/// How far back from its edge a round of radius `pick.size` touches either plane.
fn round_back(body: &Brep, pick: &Pick) -> Option<f64> {
    let [a, b] = pick.faces;
    let (a, b) = (outward(body, a)?, outward(body, b)?);
    // the outward normals stand as far apart as the edge turns the walls into each other
    let half = 0.5 * scx_num::fmath::atan2(a.cross(b).length(), a.dot(b));
    let back = pick.size * scx_num::fmath::tan(half);
    (back.is_finite() && back > 0.0).then_some(back)
}

/// The pick's face other than `face`.
fn other_face(pick: &Pick, face: FaceId) -> Option<FaceId> {
    match pick.faces {
        [a, z] if a == face => Some(z),
        [a, z] if z == face => Some(a),
        _ => None,
    }
}

fn degree(body: &Brep, v: VertexId) -> usize {
    body.vertex(v).map_or(0, |x| x.edges().count())
}

/// Every candidate meeting of picks `i` and `j`, from topology alone: an end of each joined
/// by a line `e` not asked, each end a vertex of three edges, `e` on a face both picks lie
/// on, its other face a plane. Every such connector is a candidate, since which of them the
/// bands reach across does not follow from topology and must not depend on orientations.
fn candidates_of(body: &Brep, picks: &[Pick], i: usize, j: usize, found: &mut Vec<Candidate>) {
    let (Some(p), Some(q)) = (picks.get(i), picks.get(j)) else {
        return;
    };
    for vi in p.ends {
        for vj in q.ends {
            if vi == vj || degree(body, vi) != 3 || degree(body, vj) != 3 {
                continue;
            }
            let Some(vertex) = body.vertex(vi) else {
                continue;
            };
            for g in vertex.edges() {
                let e = g.id();
                let joins = (g.start().id() == vi && g.end().id() == vj)
                    || (g.start().id() == vj && g.end().id() == vi);
                if !joins || picks.iter().any(|x| x.edge == e) {
                    continue;
                }
                let Some([f, h]) = line_faces(body, e) else {
                    continue;
                };
                for (face, end_face) in [(f, h), (h, f)] {
                    if other_face(p, face).is_some()
                        && other_face(q, face).is_some()
                        && is_plane(body, end_face)
                    {
                        found.push(Candidate {
                            picks: [i, j],
                            at: [vi, vj],
                            e,
                            face,
                        });
                    }
                }
            }
        }
    }
}

/// The meeting end of a pick at `v` towards the edge `e` on `face`: the pick's unit
/// direction away from `v`, its band's inward unit normal on `face`, and the band's reach
/// along `e` from `v`; `None` where the face's corner at `v` is not convex.
fn meeting_end(
    body: &Brep,
    pick: &Pick,
    v: VertexId,
    e: EdgeId,
    face: FaceId,
    roundoff: f64,
) -> Option<(Vec3, Vec3, f64)> {
    let beside = outward(body, other_face(pick, face)?)?;
    let t = leaving(body, pick.edge, v)?;
    let u = leaving(body, e, v)?;
    // u's part square to the edge, in the face: into the face where its corner is convex,
    // which the material's side of the edge's other face confirms
    let across = u - t * u.dot(t);
    let sine = across.length();
    if !(sine.is_finite() && sine > roundoff) {
        return None;
    }
    let inward = across * (1.0 / sine);
    let side = inward.dot(beside);
    if side.is_nan() || side >= -roundoff {
        return None;
    }
    Some((t, inward, pick.size / sine))
}

/// How much of each pick's own edge the other's band takes, from its end at the meeting, where
/// the bands meet across the unpicked edge: each edge runs away from the other's band, and the
/// reaches along the edge add up to more than its length by more than the body's resolution.
fn meeting(body: &Brep, picks: &[Pick], c: &Candidate, roundoff: f64) -> Option<[f64; 2]> {
    let [i, j] = c.picks;
    let [vi, vj] = c.at;
    let (p, q) = (picks.get(i)?, picks.get(j)?);
    let (tp, mp, reach_p) = meeting_end(body, p, vi, c.e, c.face, roundoff)?;
    let (tq, mq, reach_q) = meeting_end(body, q, vj, c.e, c.face, roundoff)?;
    if !(tp.dot(mq) > roundoff && tq.dot(mp) > roundoff) {
        return None;
    }
    let (a, b) = (body.vertex(vi)?, body.vertex(vj)?);
    let length = (b.point() - a.point()).length();
    let overlap = reach_p + reach_q - length;
    if !(overlap.is_finite() && overlap > body.resolution().approx().mm()) {
        return None;
    }
    // local: each rail has left the other's band by its edge's far end (the rails part
    // linearly, so the overlap stays by the corner); a top whose bands overlap along its
    // length (two long edges closer than the setbacks) is the band check's to refuse
    let far = |pick: &Pick, at: VertexId| {
        let w = pick.ends.into_iter().find(|&w| w != at)?;
        body.vertex(w).map(scx_brep::Vertex::point)
    };
    let (fp, fq) = (far(p, vi)?, far(q, vj)?);
    if !((fp + mp * p.size - b.point()).dot(mq) >= q.size
        && (fq + mq * q.size - a.point()).dot(mp) >= p.size)
    {
        return None;
    }
    // where each edge, running away from the other's band, leaves it
    let takes = |from: Point3, t: Vec3, line: Point3, m: Vec3, width: f64| {
        ((width - (from - line).dot(m)) / t.dot(m)).max(0.0)
    };
    Some([
        takes(a.point(), tp, b.point(), mq, q.size),
        takes(b.point(), tq, a.point(), mp, p.size),
    ])
}

/// How much of `q`'s edge the band of `p` takes from their shared corner `v`, on the face both
/// lie on; `None` where they share no face or its corner at `v` is not convex.
fn shared_corner(body: &Brep, p: &Pick, q: &Pick, v: VertexId, roundoff: f64) -> Option<f64> {
    let face = p.faces.into_iter().find(|f| q.faces.contains(f))?;
    meeting_end(body, p, v, q.edge, face, roundoff).map(|(_, _, reach)| reach)
}

/// The passes of [`passes`], and how they are built.
pub(crate) struct Passes {
    /// Each pass's asks.
    pub(crate) turns: Vec<Vec<BlendAsk>>,
    /// The ends of the picks that meet another pick, each the edge asked and its vertex.
    pub(crate) meets: Vec<(EdgeId, VertexId)>,
    /// A pick whose edge the bands it meets cover whole, to within the body's resolution, or one with
    /// a square end beside another that ends on the face across: the passes are then built apart and
    /// intersected, not one on what another left.
    pub(crate) covered: Option<EdgeId>,
}

/// `asks` split into the passes of chamfers whose Ends meet across an edge not asked (the
/// module docs), each pass's asks keeping their sizes and order; `None` where the asks are
/// not all equal chamfers of convex lines between planes, no two meet that way, or a run that
/// links a meeting's two picks has no pick that may go alone. With `facet` (the corner asked
/// as [`ChamferCorner::Facet`](crate::ChamferCorner::Facet)) a pick ending at a corner whose
/// every edge is asked stays in its run, so the joint construction builds that facet.
///
/// `stops` is `None` under the rule before D166 ([`crate::EndStyle::AsBefore`]). Else a pick that `e`
/// goes on from within the fillet tangency ends square at its vertex (row `PF13019`), as it does picked
/// alone, and meets nothing there: two such ends are no meeting. Where only one of the two is square the
/// other ends on the face across, and the two are built apart and intersected, each as if picked alone:
/// the square one is no half-space, so the order of two passes would tell. Rounds are split for that pair
/// alone. The ends listed in `stops` keep the rule before.
///
/// # Errors
///
/// A spent budget or a stop while reading a convexity, and a convexity that cannot be
/// read (the pin's `crossing_ends::plan` propagates `is_concave_edge`'s error; PF1218).
pub(crate) fn passes(
    body: &Brep,
    asks: &[BlendAsk],
    facet: bool,
    stops: Option<&[(EdgeId, VertexId)]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Passes>, PlanError> {
    let mut picks: Vec<Pick> = Vec::new();
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    let mut rounds = false;
    for a in asks {
        // (a round only where its square ends count: two of them ending on the faces across meet as before)
        let (d, round) = match a.size {
            Size::Chamfer(Chamfer::Equal(d)) => (d, false),
            Size::Radius(r) if stops.is_some() && a.section == Section::Circle => (r, true),
            _ => return Ok(None),
        };
        rounds |= round;
        for &e in &a.edges {
            stop.check()?;
            budget.charge(1)?;
            if !seen.insert(e) {
                return Ok(None);
            }
            let Some(mut p) = pick(body, e, d.mm()) else {
                return Ok(None);
            };
            if round {
                let Some(back) = round_back(body, &p) else {
                    return Ok(None);
                };
                p.size = back;
            }
            picks.push(p);
        }
    }
    let count = picks.len();
    if count < 2 {
        return Ok(None);
    }
    let mut candidates = Vec::new();
    for i in 0..count {
        if stops.is_some() {
            stop.check()?;
            budget.charge(i as u64)?;
        }
        for j in 0..i {
            candidates_of(body, &picks, i, j, &mut candidates);
        }
    }
    if candidates.is_empty() {
        return Ok(None);
    }
    for p in &picks {
        match crate::plan::character(body, p.edge, p.size, budget, stop) {
            Ok(Character::Sharp(crate::Bend::Convex)) => {}
            Ok(_) => return Ok(None),
            Err(e) => return Err(e),
        }
    }
    let roundoff = gamma(64);
    let mut meetings: Vec<[usize; 2]> = Vec::new();
    // each end that meets another pick, with the most of its edge a band there takes
    let mut met: Vec<(usize, VertexId, f64)> = Vec::new();
    // a pick with a square end beside another that ends on the face across
    let mut apart = None;
    for c in &candidates {
        let Some(takes) = meeting(body, &picks, c, roundoff) else {
            continue;
        };
        let square = |k: usize, v: VertexId| {
            stops.is_some_and(|old| {
                picks.get(k).is_some_and(|p| {
                    !old.contains(&(p.edge, v)) && crate::plan::continues_at(body, p.edge, c.e, v)
                })
            })
        };
        let [i, j] = c.picks;
        let [vi, vj] = c.at;
        match (square(i, vi), square(j, vj)) {
            (true, true) => continue,
            (false, false) if rounds => continue,
            (false, false) => {}
            (one, _) => {
                // (the least by id, whatever the order of the picks)
                let e = picks.get(if one { i } else { j }).map(|p| p.edge);
                apart = apart.into_iter().chain(e).min();
                if !meetings.contains(&c.picks) {
                    meetings.push(c.picks);
                }
                continue;
            }
        }
        for ((&k, v), took) in c.picks.iter().zip(c.at).zip(takes) {
            match met.iter_mut().find(|(i, w, _)| (*i, *w) == (k, v)) {
                Some((_, _, most)) => *most = most.max(took),
                None => met.push((k, v, took)),
            }
        }
        if !meetings.contains(&c.picks) {
            meetings.push(c.picks);
        }
    }
    if meetings.is_empty() {
        return Ok(None);
    }
    // the pairs of picks that share a vertex, and the picks that run straight on there into
    // another pick (two edges in line: a side split in two)
    let mut adjacent: Vec<[usize; 2]> = Vec::new();
    let mut in_line = vec![false; count];
    for i in 0..count {
        for j in 0..i {
            let (Some(p), Some(q)) = (picks.get(i), picks.get(j)) else {
                continue;
            };
            let mut touch = false;
            for &v in &p.ends {
                if !q.ends.contains(&v) {
                    continue;
                }
                touch = true;
                let across = match (leaving(body, p.edge, v), leaving(body, q.edge, v)) {
                    (Some(a), Some(b)) => a.cross(b).length(),
                    _ => f64::NAN,
                };
                // in line, or no direction to tell (NaN): kept with its run
                if across.is_nan() || across <= roundoff {
                    for x in [i, j] {
                        if let Some(line) = in_line.get_mut(x) {
                            *line = true;
                        }
                    }
                }
            }
            if touch {
                adjacent.push([i, j]);
            }
        }
    }
    // asked for facets, a pick ending at a corner whose every edge is asked stays in its run:
    // built in turns, that corner would be the mitre
    let mut keeps_corner = vec![false; count];
    if facet {
        for (keep, p) in keeps_corner.iter_mut().zip(&picks) {
            *keep = p.ends.iter().any(|&v| {
                let at = degree(body, v);
                at >= 3 && picks.iter().filter(|q| q.ends.contains(&v)).count() == at
            });
        }
    }
    // picks sharing a vertex go together, so the joint construction builds their corner;
    // where such a run links the two picks of a meeting (a box's four top edges after one
    // upright edge was chamfered), the later pick of the meeting goes alone, or the earlier
    // one where the later runs straight on into another pick (built apart, it would split
    // its chamfer in two) or keeps a facet's corner
    let mut detached = vec![false; count];
    let mut component = components(count, &adjacent, &detached);
    while let Some(&[i, j]) = meetings
        .iter()
        .find(|[i, j]| component.get(*i) == component.get(*j))
    {
        let free = |p: usize| {
            in_line.get(p) == Some(&false)
                && keeps_corner.get(p) == Some(&false)
                && detached.get(p) == Some(&false)
        };
        let Some(alone) = [i.max(j), i.min(j)].into_iter().find(|&p| free(p)) else {
            return Ok(None);
        };
        if let Some(slot) = detached.get_mut(alone) {
            *slot = true;
        }
        component = components(count, &adjacent, &detached);
    }
    // colour the runs over the meetings, breadth first from the earliest, each the first
    // pass none of its coloured neighbours takes: two passes where the meetings close no odd
    // ring, a third where they do (a box's top edges after three upright edges were
    // chamfered)
    let mut pass_of: Vec<Option<usize>> = vec![None; count];
    let mut seen = vec![false; count];
    let mut queue = Vec::with_capacity(count);
    let mut taken = Vec::new();
    for start in 0..count {
        if component.get(start) != Some(&start) || seen.get(start) != Some(&false) {
            continue;
        }
        if let Some(s) = seen.get_mut(start) {
            *s = true;
        }
        queue.clear();
        queue.push(start);
        let mut next = 0;
        while let Some(&at) = queue.get(next) {
            next += 1;
            taken.clear();
            for &[a, z] in &meetings {
                let (Some(&ca), Some(&cz)) = (component.get(a), component.get(z)) else {
                    return Ok(None);
                };
                let other = if ca == at {
                    cz
                } else if cz == at {
                    ca
                } else {
                    continue;
                };
                if let Some(pass) = pass_of.get(other).copied().flatten() {
                    taken.push(pass);
                } else if let Some(s) = seen.get_mut(other).filter(|s| !**s) {
                    *s = true;
                    queue.push(other);
                }
            }
            // at most `count` passes are taken, so one of `0..=count` is free
            let (Some(free), Some(slot)) = (
                (0..=count).find(|p| !taken.contains(p)),
                pass_of.get_mut(at),
            ) else {
                return Ok(None);
            };
            *slot = Some(free);
        }
    }
    let mut pass_index = Vec::with_capacity(count);
    for i in 0..count {
        let Some(n) = component
            .get(i)
            .and_then(|&c| pass_of.get(c).copied().flatten())
        else {
            return Ok(None);
        };
        pass_index.push(n);
    }
    let last = pass_index.iter().copied().max().unwrap_or(0);
    if last == 0 {
        return Ok(None);
    }
    let mut turns: Vec<Vec<BlendAsk>> = vec![Vec::new(); last + 1];
    let mut i = 0;
    for a in asks {
        let mut edges: Vec<Vec<EdgeId>> = vec![Vec::new(); last + 1];
        for &e in &a.edges {
            let Some(to) = pass_index.get(i).and_then(|&n| edges.get_mut(n)) else {
                return Ok(None);
            };
            to.push(e);
            i += 1;
        }
        for (turn, edges) in turns.iter_mut().zip(edges) {
            if !edges.is_empty() {
                turn.push(BlendAsk {
                    edges,
                    size: a.size.clone(),
                    section: a.section,
                });
            }
        }
    }
    if turns.iter().any(Vec::is_empty) {
        return Ok(None);
    }
    // two picks that share a corner but not a pass meet there too: the later is cut on the
    // earlier's chamfer, which takes the later's edge as far as its band reaches along it
    // (row PF7768)
    for &[i, j] in &adjacent {
        let (Some(&a), Some(&z)) = (pass_index.get(i), pass_index.get(j)) else {
            continue;
        };
        if a == z {
            continue;
        }
        let (first, then) = if a < z { (i, j) } else { (j, i) };
        let (Some(p), Some(q)) = (picks.get(first), picks.get(then)) else {
            continue;
        };
        for &v in p.ends.iter().filter(|v| q.ends.contains(v)) {
            let took = shared_corner(body, p, q, v, roundoff).unwrap_or(0.0);
            for (k, took) in [(first, 0.0), (then, took)] {
                match met.iter_mut().find(|(x, w, _)| (*x, *w) == (k, v)) {
                    Some((_, _, most)) => *most = most.max(took),
                    None => met.push((k, v, took)),
                }
            }
        }
    }
    let near = body.resolution().approx().mm();
    let covered = picks.iter().enumerate().find_map(|(k, p)| {
        let [a, b] = p.ends.map(|v| body.vertex(v).map(scx_brep::Vertex::point));
        let took: f64 = met.iter().filter(|m| m.0 == k).map(|m| m.2).sum();
        (took >= (b? - a?).length() - near).then_some(p.edge)
    });
    let edge_of = |&(k, v, _): &(usize, VertexId, f64)| Some((picks.get(k)?.edge, v));
    let meets = met.iter().filter_map(edge_of).collect();
    Ok(Some(Passes {
        turns,
        meets,
        covered: covered.or(apart),
    }))
}

/// Each pick's run, named by its first member: picks sharing a vertex (the pairs `adjacent`)
/// go together, except that a detached pick stands alone.
fn components(count: usize, adjacent: &[[usize; 2]], detached: &[bool]) -> Vec<usize> {
    let mut component: Vec<usize> = (0..count).collect();
    for &[i, j] in adjacent {
        if detached.get(i) != Some(&false) || detached.get(j) != Some(&false) {
            continue;
        }
        join(&mut component, i, j);
    }
    (0..count).map(|i| root(&mut component, i)).collect()
}
