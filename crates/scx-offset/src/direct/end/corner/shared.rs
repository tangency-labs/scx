// Written for solidcorex. Apache-2.0.
//! The edge that two sides of a round bar share, read on the body an edit made.
//! A net has no one plane to say beforehand where that edge goes: it can part
//! from the other side at the caps and meet it between them, or the other way
//! about, by less than any measure of how flat the net is. So the edge itself
//! is held against the wall, over all its length and at its two ends.

use super::super::{BTreeSet, Brep, Cx, Done, FaceId, Moved, OffsetError, Surface, scan};
use super::{Flats, Round, Run, bounds, comes_back, rounds, run, wall};
use crate::direct::topology;
use crate::thin::outward_plane;
use scx_brep::{Edge, EdgeId, EdgeShape, Face, Use, Vertex};
use scx_num::budget::Budget;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

/// An edge of a bar that an edit may take out of the wall.
pub(in crate::direct) struct Shared<'a> {
    pair: [FaceId; 2],
    round: Round,
    run: Run<'a>,
    /// The other edges the two sides share.
    others: BTreeSet<EdgeId>,
}

/// The edges between two sides of a bar, planes or nets, that an edit of `faces`
/// can move, as long as they stand in the wall.
pub(in crate::direct) fn of<'a>(
    b: &'a Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Vec<Shared<'a>>, OffsetError> {
    let round = |f: Face<'_>| matches!(f.surface(), Surface::Cylinder(_) | Surface::Nurbs(_));
    if !b.faces().any(round) {
        return Ok(Vec::new());
    }
    Ok(scan(cx, budget, |tick| find(b, faces, tick))?.unwrap_or_default())
}

fn find<'a>(
    b: &'a Brep,
    faces: &[FaceId],
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<Shared<'a>>> {
    let zone = b.resolution().zone().mm();
    let mut near = BTreeSet::new();
    for f in faces.iter().filter_map(|&id| b.face(id)) {
        for u in f.uses() {
            tick()?;
            for v in [u.edge().start(), u.edge().end()] {
                near.extend(v.edges().map(Edge::id));
            }
        }
    }
    let side = |id: FaceId| {
        b.face(id)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_) | Surface::Nurbs(_)))
    };
    let between = |e: Edge<'_>| -> Option<[FaceId; 2]> {
        let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        let &[i, j] = on.as_slice() else { return None };
        (i != j).then_some([i.min(j), i.max(j)])
    };
    let mut flats = None;
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for id in near {
        tick()?;
        let edge = b.edge(id)?;
        let Some(pair) = between(edge).filter(|pair| pair.iter().all(|&f| side(f))) else {
            continue;
        };
        let whole = run(b, edge, tick)?;
        if !seen.insert(whole.id) {
            continue;
        }
        if flats.is_none() {
            flats = Some(Flats::of(b, tick)?);
        }
        for round in rounds(b, pair, flats.as_ref()?, tick)? {
            let (o, z) = (round.at.origin(), round.at.z().as_vec());
            // A side of the bar, not an end. A net may lean as it likes.
            let end = |id: &FaceId| {
                b.face(*id)
                    .and_then(outward_plane)
                    .is_some_and(|(_, n)| !super::beside(n, z))
            };
            if pair.iter().any(|f| round.patches.contains(f) || end(f)) {
                continue;
            }
            let of_the_bar = whole.ends.iter().all(|v| {
                let on = v.edges().flat_map(|e| e.fins().map(|f| f.face));
                let on = on.filter(|f| !pair.contains(f)).collect();
                z.cross(v.point() - o).length() - round.r <= zone && bounds(b, &round, &on)
            });
            if !of_the_bar {
                continue;
            }
            let mut others = BTreeSet::new();
            for e in b.face(pair[0])?.uses().map(Use::edge) {
                if between(e) == Some(pair) && run(b, e, tick)?.id != whole.id {
                    others.insert(e.id());
                }
            }
            let (id, ends) = (whole.id, whole.ends);
            out.push(Shared {
                pair,
                round,
                run: Run { id, ends },
                others,
            });
        }
    }
    Some(out)
}

/// Refuse the body `made` of `b` by an edit of `faces` where an edge of `shared`
/// is not held to stand in the wall, and the wall may come back there. Half the
/// resolution further out it stands on the wall.
pub(in crate::direct) fn stays(
    shared: &[Shared<'_>],
    b: &Brep,
    faces: &[FaceId],
    made: &Done<Moved>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(), OffsetError> {
    for it in shared {
        let clear = scan(cx, budget, |tick| holds(it, b, faces, made, tick))?;
        if clear != Some(true) {
            return Err(topology(&it.pair));
        }
    }
    Ok(())
}

fn holds(
    it: &Shared<'_>,
    b: &Brep,
    faces: &[FaceId],
    made: &Done<Moved>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    let (body, kept) = (&made.body, &made.changes.faces);
    let zone = b.resolution().zone().mm();
    let mut at = (it.round.at, it.round.r);
    // The edit may move the wall too. One that is round no more is no bar.
    if it.round.patches.iter().any(|f| faces.contains(f)) {
        let mut now = it.round.patches.iter().flat_map(|&f| kept.kept(f));
        let Some(to) = now.find_map(|f| wall(body, body.face(f)?, false, zone)) else {
            return Some(true);
        };
        at = to;
    }
    let [mine, next] = it.pair.map(|f| kept.kept(f));
    let others: BTreeSet<EdgeId> = (it.others.iter())
        .flat_map(|&e| made.changes.edges.kept(e))
        .collect();
    let mine = mine.iter().filter_map(|&f| body.face(f));
    for e in mine.flat_map(|f| f.uses().map(Use::edge)) {
        tick()?;
        if others.contains(&e.id()) || !e.fins().any(|f| next.contains(&f.face)) {
            continue;
        }
        if !within(e, at, 0.5 * zone, tick)? {
            let flats = Flats::of(b, tick)?;
            let back = comes_back(b, &it.round, it.pair, &it.run, &flats, tick);
            return Some(back == Some(false));
        }
    }
    Some(true)
}

/// Whether all of `e`, and what it and its ends may be off by, is enclosed in the
/// cylinder about `at` of radius `r` and `spare` more.
fn within(
    e: Edge<'_>,
    (at, r): (Frame, f64),
    spare: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    // An edge that needs more pieces than this runs along the limit itself.
    const PIECES: usize = 4096;
    let (o, x, y) = (at.origin(), at.x().as_vec(), at.y().as_vec());
    // The square of the furthest that something off by `off` may stand out.
    let limit = |off: f64| {
        let l = Ivl::from(r) + Ivl::from(spare) - Ivl::from(off);
        (l.lo > 0.).then(|| (l * l).lo)
    };
    let out = |p: Point3| {
        let [a, b, c] =
            [(p.x, o.x), (p.y, o.y), (p.z, o.z)].map(|(p, o)| Ivl::from(p) - Ivl::from(o));
        let along = |d: Vec3| a * Ivl::from(d.x) + b * Ivl::from(d.y) + c * Ivl::from(d.z);
        let (u, v) = (along(x), along(y));
        (u * u + v * v).hi
    };
    let corner = |v: Vertex<'_>| {
        let off = v.accuracy().map_or(0., |a| a.acc.length().mm());
        limit(off).is_some_and(|most| out(v.point()) <= most)
    };
    if ![e.start(), e.end()].into_iter().all(corner) {
        return Some(false);
    }
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Some(true);
    };
    let Some(most) = limit(e.accuracy().map_or(0., |a| a.acc.length().mm())) else {
        return Some(false);
    };
    // A line stands furthest out at an end of it.
    if curve.as_line().is_some() {
        let mut ends = [interval.min(), interval.max()].into_iter();
        return Some(ends.all(|t| out(curve.point(t)) <= most));
    }
    let Ok(net) = curve.nurbs_over(*interval) else {
        return Some(false);
    };
    let whole = net.domain();
    let mut left = vec![(whole.min(), whole.max())];
    let mut pieces = 0;
    while let Some((a, c)) = left.pop() {
        tick()?;
        pieces += 1;
        let Some(range) = net.radial_sq_range(a, c, o, x, y) else {
            return Some(false);
        };
        if range.hi <= most {
            continue;
        }
        let mid = a + 0.5 * (c - a);
        if range.lo > most || pieces > PIECES || !(a < mid && mid < c) {
            return Some(false);
        }
        left.extend([(mid, c), (a, mid)]);
    }
    Some(true)
}
