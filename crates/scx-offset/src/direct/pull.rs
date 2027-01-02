// Written for solidcorex. Apache-2.0.
//! Planar ends pulled back into the stock past a face they become
//! flush with: the end of a post pushed past the face it stands on.
//!
//! Each end keeps its own footprint through the contact (row PF7643,
//! ruling D129). The prism under the footprint is subtracted, so it takes
//! only the material there and leaves a pocket or a step. The face it met,
//! which nobody picked, stays, and so does the stock behind a hole
//! through the post that ends where the post does. Past the end of any
//! other hole in the end the stock under it would stand as a post: the
//! hole's floor is taken along before this rule ([`crate::planar::past_ends`]
//! on a body of planes, [`super::along`] on any other). An end that is no
//! such floor is refused, read from the sides of the cut that still stand
//! ([`advance_over`]). A pull that ends flush leaves one joined face.
//!
//! The rule is chosen from the input: every wall beside an end is square
//! to it, and one end at least reaches a parallel face across a wall: one
//! that faces as the end does, or the walls' far end, as it is once a
//! first pull has passed the faces beside the end. The cut is the
//! footprint's sweep through the lump the end belongs to, and across its
//! gaps; another lump in the way was not picked and stays, also where the
//! pull uses up the end's whole lump. A pull that uses up the whole body
//! is refused. One that parts the lump, a slot's floor pushed out through
//! the underside, gives both pieces by the face offset; the direct move
//! refuses it, as the local move does, unless the end passes a face that
//! faces as it does on the way ([`parted`]). A round at the foot
//! between the wall and that face is used up with the post. Where
//! the rounds stand on that face inside one closed outline, what is
//! inside it goes down to the end, or to the face past it. Where the foot
//! is open (a post beside the block) the rounds are taken off first and
//! the corner made sharp. A round there that the pull leaves backed by its
//! wall along a part of its run keeps that part, and loses the rest
//! (Brett's D163, row PF8955; solidcore keeps the whole round, a lip with
//! nothing behind it). A slanting riser that moves with the lower end
//! sets that end's footprint first. A side that pulls back along the round
//! takes the stretch it passes. A post whose plane walls lean is left to the
//! winding route, which runs the walls on ([`leans`]). Anything else is
//! left to the local edit and the winding route. The direct move and the
//! face offset both come here, so they agree on all but the parting.
//!
//! perf: a body with a NURBS face among those read is read again as its
//! analytic faces, whole, on every pull of such a face, where the
//! context lets an operation recognise them. A face offset past flush
//! costs a prism and a Boolean, three to four times what its own route
//! took where that built the body.
use super::shoulder::{
    Beside, Piece, Tick, advance, advance_over, cut, level, lumps, neighbours, own_faces, passed,
    pieces, prism,
};
use super::{BTreeSet, Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface};
use crate::bend_holes::paid;
use crate::error::OffsetFacesError;
use crate::join::Offset;
use crate::thin::outward_plane;
use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::op::{Event, Report};
use scx_brep::{EdgeShape, Face, Use};
use scx_curve::{Curve, CurveError, Line};
use scx_local::blend::Recognised;
use scx_local::{LocalError, Meter, NetsRead, TANGENT_ANGLE};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::math::EFF_ZERO;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::{
    budget::{Budget, Exhausted, Stop},
    frame::Frame,
    math::Affine,
};
use scx_surface::same_surface;
use std::collections::BTreeMap;
use std::sync::Arc;

/// A round between a wall beside an end and a face parallel to the end.
struct Round {
    face: FaceId,
    /// How far behind the end it begins, and that face is.
    from: f64,
    to: f64,
}

/// The rounds at the foot of one end that its pull reaches.
pub(super) struct Foot {
    rounds: Vec<Round>,
    /// Their outline on the face they stand on, where it is closed.
    outline: Option<Vec<Piece>>,
}

impl Foot {
    fn from(&self) -> f64 {
        self.rounds
            .iter()
            .map(|r| r.from)
            .fold(f64::INFINITY, f64::min)
    }

    fn to(&self) -> f64 {
        self.rounds.iter().map(|r| r.to).fold(0., f64::max)
    }
}

/// The foot of `end`, `None` where a pull by `travel` reaches no round of
/// it, or stops within the rounds of an open one.
pub(super) fn foot(
    b: &Brep,
    end: FaceId,
    travel: f64,
    beside: &mut Beside,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Foot>, OffsetError> {
    let zone = b.resolution().zone().mm();
    let met = super::end::scan(cx, budget, |tick| {
        curved_beyond(b, end, travel, beside, tick)
    })?;
    let mut rounds = Vec::new();
    let mut treads = BTreeSet::new();
    for (round, tread) in met.unwrap_or_default() {
        let read = cx.metered(budget, |cx| crate::blends::identified(b, round.face, cx))?;
        if let Recognised::Found(_) = read {
            rounds.push(round);
            treads.insert(tread);
        }
    }
    if rounds.is_empty() {
        return Ok(None);
    }
    let outline = super::end::scan(cx, budget, |tick| {
        outline(b, &rounds, &treads, beside, tick)
    })?;
    let made = Foot {
        rounds,
        outline: outline.filter(|o| !o.is_empty()),
    };
    Ok((made.outline.is_some() || travel + zone >= made.to()).then_some(made))
}

/// The faces across the walls of `end` that are no planes and that a pull by `travel` reaches,
/// each with the parallel face behind it.
fn curved_beyond(
    b: &Brep,
    end: FaceId,
    travel: f64,
    beside: &mut Beside,
    tick: &mut Tick<'_>,
) -> Option<Vec<(Round, FaceId)>> {
    let zone = b.resolution().zone().mm();
    let Some((face, (p, out))) = b.face(end).and_then(|f| Some((f, outward_plane(f)?))) else {
        return Some(Vec::new());
    };
    let near = beside.of(face, tick)?;
    let mut beyond = BTreeSet::new();
    for wall in near.iter().filter_map(|&w| b.face(w)) {
        for &g in beside.of(wall, tick)?.iter() {
            tick()?;
            if g != end && !near.contains(&g) {
                beyond.insert(g);
            }
        }
    }
    let mut met = Vec::new();
    for id in beyond {
        tick()?;
        let Some(round) = b.face(id) else { continue };
        if matches!(round.surface(), Surface::Plane(_)) {
            continue;
        }
        let mut from = f64::INFINITY;
        for u in round.uses() {
            tick()?;
            from = from.min((p - u.start().point()).dot(out));
        }
        if travel + zone < from {
            continue;
        }
        let mut tread: Option<(FaceId, f64)> = None;
        for &g in beside.of(round, tick)?.iter() {
            tick()?;
            let Some((q, n)) = b.face(g).and_then(outward_plane) else {
                continue;
            };
            let z = (p - q).dot(out);
            if n.cross(out).length() <= 64. * f64::EPSILON
                && n.dot(out) > 0.
                && z > from + zone
                && tread.is_none_or(|t| z.total_cmp(&t.1).is_lt())
            {
                tread = Some((g, z));
            }
        }
        if let Some((g, to)) = tread {
            met.push((Round { face: id, from, to }, g));
        }
    }
    Some(met)
}

/// The closed outline of `rounds` on the one face they stand on; empty where there is none.
fn outline(
    b: &Brep,
    rounds: &[Round],
    treads: &BTreeSet<FaceId>,
    beside: &mut Beside,
    tick: &mut Tick<'_>,
) -> Option<Vec<Piece>> {
    let own: BTreeSet<FaceId> = rounds.iter().map(|r| r.face).collect();
    let (Some(&tread), 1) = (treads.first(), treads.len()) else {
        return Some(Vec::new());
    };
    let Some(face) = b.face(tread) else {
        return Some(Vec::new());
    };
    'rings: for ring in face.loops() {
        let mut across = BTreeSet::new();
        for u in ring.uses() {
            for f in u.edge().fins() {
                tick()?;
                if f.face != tread {
                    across.insert(f.face);
                }
            }
        }
        if !own.is_subset(&across) {
            continue;
        }
        // The patch where two rounds turn a corner of the post touches no
        // wall, so it is found on the outline.
        for f in across.difference(&own).filter_map(|&f| b.face(f)) {
            let near = beside.of(f, tick)?;
            for _ in near.iter() {
                tick()?;
            }
            if matches!(f.surface(), Surface::Plane(_)) || near.intersection(&own).count() != 2 {
                continue 'rings;
            }
        }
        return Some(pieces(ring.uses()));
    }
    Some(Vec::new())
}

/// How much of a round's run the pull of an end leaves without its wall behind it.
enum Unbacked {
    None,
    Part(Wedge),
    Whole,
}

/// A stretch of a round between two planes: its fill, `long` along `along` from the plane
/// through `at`, over `section`.
struct Wedge {
    /// The round and the wall behind it.
    round: FaceId,
    wall: FaceId,
    section: Vec<Piece>,
    at: Point3,
    along: Vec3,
    long: f64,
    /// Where along the run the wedge begins and ends, and the round does.
    cut: (f64, f64),
    run: (f64, f64),
}

/// What of `round`, at the open foot of `end`, stands on wall that the pulls of `picks` take
/// away. The wall goes over the ends' own edges on it, so along the round's run it goes where
/// those edges are.
///
/// Read for a round on a cylinder between two planes, cut off square. For any other the ends'
/// edges are not matched to its run: where they are all that bounds its walls on the ends' side it
/// goes whole, else it is refused by name.
fn unbacked(
    b: &Brep,
    end: FaceId,
    round: &Round,
    picks: &BTreeSet<FaceId>,
    beside: &mut Beside,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Unbacked, OffsetError> {
    // Every use the reading walks is paid here, the faces beside them with it.
    let walls = super::end::scan(cx, budget, |tick| {
        let (Some(face), Some(end)) = (b.face(round.face), b.face(end)) else {
            return Some(Vec::new());
        };
        let near = beside.of(end, tick)?;
        let mut walls = Vec::new();
        for &w in beside.of(face, tick)?.iter() {
            tick()?;
            walls.extend(b.face(w).filter(|_| near.contains(&w)));
        }
        for u in walls.iter().chain([&face]).flat_map(|f| f.uses()) {
            for _ in u.edge().fins() {
                tick()?;
            }
        }
        Some(walls)
    })?;
    unbacked_on(b, end, round, picks, &walls.unwrap_or_default())
}

/// [`unbacked`], on the `walls` between the end and the round.
fn unbacked_on(
    b: &Brep,
    end: FaceId,
    round: &Round,
    picks: &BTreeSet<FaceId>,
    walls: &[Face<'_>],
) -> Result<Unbacked, OffsetError> {
    let zone = b.resolution().zone().mm();
    let unread = || super::topology(&[end, round.face]);
    let face = b.face(round.face).ok_or_else(unread)?;
    let (_, out) = b.face(end).and_then(outward_plane).ok_or_else(unread)?;
    let is_end = |f: FaceId| {
        picks.contains(&f)
            && b.face(f)
                .and_then(outward_plane)
                .is_some_and(|(_, n)| n.dot(out) > 1. - 64. * f64::EPSILON)
    };
    // Only the ends bound the walls ahead of the round: nothing else holds any of them up.
    let whole = || {
        let (p, _) = b.face(end).and_then(outward_plane)?;
        let ahead = |q: Point3| (p - q).dot(out) < round.from - zone;
        let mut uses = walls.iter().flat_map(|w| w.uses());
        uses.all(|u| {
            let [q, r] = [u.start().point(), u.end().point()];
            let level = ((q - r).dot(out)).abs() <= zone;
            !(level && ahead(q)) || u.edge().fins().any(|f| is_end(f.face))
        })
        .then_some(Unbacked::Whole)
    };
    let (Surface::Cylinder(c), [wall]) = (face.surface(), walls) else {
        return whole().ok_or_else(unread);
    };
    if !matches!(wall.surface(), Surface::Plane(_)) {
        return whole().ok_or_else(unread);
    }
    let along = c.frame().z().as_vec();
    let at = |p: Point3| (p - c.frame().origin()).dot(along);
    let run = |ps: &mut dyn Iterator<Item = Point3>| {
        ps.map(at)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, z), x| {
                (a.min(x), z.max(x))
            })
    };
    let (lo, hi) = run(&mut face.uses().map(|u| u.start().point()));
    let Some(arc) = first_arc(face, at, (lo, hi), zone) else {
        return whole().ok_or_else(unread);
    };
    // where the wall goes, in order along the run
    let mut gone: Vec<(f64, f64)> = wall
        .uses()
        .filter(|u| u.edge().fins().any(|f| is_end(f.face)))
        .map(|u| run(&mut [u.start().point(), u.end().point()].into_iter()))
        .map(|(a, z)| (a.max(lo), z.min(hi)))
        .filter(|(a, z)| z - a > zone)
        .collect();
    gone.sort_by(|x, y| x.0.total_cmp(&y.0));
    // each end cuts away its own stretches only, so two of them never take one twice
    let mut left = lo;
    let mut backed = false;
    for &(a, z) in &gone {
        backed |= a - left > zone;
        left = left.max(z);
    }
    if !(backed || hi - left > zone) {
        return Ok(Unbacked::Whole);
    }
    let mut own = wall
        .uses()
        .filter(|u| u.edge().fins().any(|f| f.face == end))
        .map(|u| run(&mut [u.start().point(), u.end().point()].into_iter()))
        .map(|(a, z)| (a.max(lo), z.min(hi)))
        .filter(|(a, z)| z - a > zone);
    let Some((from, to)) = own.next() else {
        return Ok(Unbacked::None);
    };
    if own.next().is_some() {
        return Err(unread());
    }
    let part = wedge(arc, wall.id(), out, along, (lo, hi), (from, to)).ok_or_else(unread)?;
    Ok(Unbacked::Part(part))
}

/// The first arc along a cylindrical round cut off square at both ends.
fn first_arc(
    face: Face<'_>,
    at: impl Fn(Point3) -> f64,
    (lo, hi): (f64, f64),
    zone: f64,
) -> Option<Use<'_>> {
    let square = face.uses().all(|u| {
        [lo, hi]
            .iter()
            .any(|x| (at(u.start().point()) - x).abs() <= zone)
    });
    if !square || face.uses().count() != 4 {
        return None;
    }
    face.uses().find(|u| {
        let ends = [u.start().point(), u.end().point()];
        ends.into_iter().all(|p| at(p) - lo <= zone)
            && matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
    })
}

/// Sweep the section between a round and the sharp corner of its two planes.
fn wedge(
    arc: Use<'_>,
    wall: FaceId,
    out: Vec3,
    along: Vec3,
    run: (f64, f64),
    (from, to): (f64, f64),
) -> Option<Wedge> {
    let EdgeShape::Curve { curve, interval } = arc.edge().shape() else {
        return None;
    };
    let ends = [arc.start().point(), arc.end().point()];
    let depth = |p: Point3| p.to_vec().dot(out);
    let [foot, tread] = if depth(ends[0]) > depth(ends[1]) {
        ends
    } else {
        [ends[1], ends[0]]
    };
    let corner = foot + out * (tread - foot).dot(out);
    let line = |p: Point3, q: Point3| {
        let unit = Extent1d::new(0., 1.)?;
        Some((Curve::Line(Line::new(p, q - p).ok()?), unit))
    };
    let a = line(foot, corner)?;
    let z = line(corner, tread)?;
    let slide = along * (from - run.0);
    let section = [(curve.clone(), *interval), a, z]
        .into_iter()
        .map(|(c, on)| Some((c.transformed(&Affine::translation(slide)).ok()?.0, on)))
        .collect::<Option<Vec<_>>>()?;
    Some(Wedge {
        round: arc.face().id(),
        wall,
        section,
        at: foot + slide,
        along,
        long: to - from,
        cut: (from, to),
        run,
    })
}

/// A side pulled in along a round on a ledge (#1394). Its footprint takes the wall right
/// up to the rail, but the fill is outside it. Cut only the stretch the side sweeps past,
/// and only where the edge on the wall spans the height of the fill.
fn beside_ledge(
    b: &Brep,
    end: Face<'_>,
    travel: f64,
    beside: &mut Beside,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<Wedge>, OffsetError> {
    let mut parts = Vec::new();
    let Some((_, out)) = outward_plane(end) else {
        return Ok(parts);
    };
    let zone = b.resolution().zone().mm();
    let eps = 64. * f64::EPSILON;
    let found = super::end::scan(cx, budget, |tick| {
        rounds_beside(b, end, travel, beside, tick)
    })?;
    let Some((near, edges, found)) = found else {
        return Ok(parts);
    };
    for l in found {
        let id = l.arc.face().id();
        let read = cx.metered(budget, |cx| crate::blends::identified(b, id, cx))?;
        let Recognised::Found(chain) = read else {
            continue;
        };
        let [supports] = chain.supports() else {
            continue;
        };
        if supports.len() != 2 || !supports.contains(&l.wall) {
            continue;
        }
        let Some(&tread) = supports.iter().find(|&&f| f != l.wall) else {
            continue;
        };
        let Some((base, up)) = b.face(tread).and_then(outward_plane) else {
            continue;
        };
        let tangent = ((l.centre - base).dot(up) - l.radius).abs() <= zone;
        if near.contains(&tread) || up.dot(l.normal).abs() > eps || !tangent {
            continue;
        }
        let height = |r: Point3| (r - base).dot(up);
        let spans = super::end::scan(cx, budget, |tick| {
            for [a, z] in edges.get(&l.wall).into_iter().flatten() {
                tick()?;
                let (a, z) = (height(*a), height(*z));
                if a.min(z) <= zone && a.max(z) >= l.radius - zone {
                    return Some(true);
                }
            }
            Some(false)
        })?;
        if spans == Some(true) {
            let (lo, hi) = l.run;
            let to = if travel + zone >= hi { hi } else { travel };
            let part = wedge(l.arc, l.wall, up, -out, (lo, hi), (lo, to))
                .ok_or_else(|| super::topology(&[end.id(), id]))?;
            parts.push(part);
        }
    }
    Ok(parts)
}

/// A cylinder along the way of a side pulled in, tangent to a wall beside it.
struct Along<'b> {
    wall: FaceId,
    normal: Vec3,
    centre: Point3,
    radius: f64,
    arc: Use<'b>,
    run: (f64, f64),
}

/// The straight edges of a face by the face across each.
type Edges = BTreeMap<FaceId, Vec<[Point3; 2]>>;

/// The faces beside `end`, its straight edges, and what a pull by `travel` may take of a round
/// along it.
fn rounds_beside<'b>(
    b: &'b Brep,
    end: Face<'b>,
    travel: f64,
    beside: &mut Beside,
    tick: &mut Tick<'_>,
) -> Option<(Arc<BTreeSet<FaceId>>, Edges, Vec<Along<'b>>)> {
    let zone = b.resolution().zone().mm();
    let near = beside.of(end, tick)?;
    let (mut edges, mut found) = (Edges::new(), Vec::new());
    let Some((p, out)) = outward_plane(end) else {
        return Some((near, edges, found));
    };
    for u in end.uses() {
        let straight = matches!(
            u.edge().shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        for f in u.edge().fins() {
            tick()?;
            if straight && f.face != end.id() {
                let ends = [u.start().point(), u.end().point()];
                edges.entry(f.face).or_default().push(ends);
            }
        }
    }
    let at = |q: Point3| (p - q).dot(out);
    for wall in near.iter().filter_map(|&f| b.face(f)) {
        let Some((q, normal)) = outward_plane(wall) else {
            continue;
        };
        for id in beside.of(wall, tick)?.iter() {
            tick()?;
            if near.contains(id) {
                continue;
            }
            let Some(face) = b.face(*id) else { continue };
            let Surface::Cylinder(c) = face.surface() else {
                continue;
            };
            // A concave round puts its centre one radius outside both supports.
            let (centre, radius) = (c.frame().origin(), c.radius().mm());
            if c.frame().z().as_vec().cross(out).length() > 64. * f64::EPSILON
                || ((centre - q).dot(normal) - radius).abs() > zone
            {
                continue;
            }
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for u in face.uses() {
                tick()?;
                let x = at(u.start().point());
                (lo, hi) = (lo.min(x), hi.max(x));
            }
            if lo <= zone || travel <= lo + zone {
                continue;
            }
            let Some(arc) = first_arc(face, at, (lo, hi), zone) else {
                continue;
            };
            found.push(Along {
                wall: wall.id(),
                normal,
                centre,
                radius,
                arc,
                run: (lo, hi),
            });
        }
    }
    Some((near, edges, found))
}

/// The order to pull the ends of `asks` in, as places in it, where some leave a round without a
/// part of its wall (`wedges`, each with its end).
///
/// Another end may take away more of that wall along the round's run. One that stands where a wedge
/// ends goes after the wedge's own end: that pull opens the wall under it as deep as the round, and
/// the wedge's cut is part of it from there on, so it takes the round with the wall. Otherwise the
/// order is that of `asks`, and does not matter: each pull cuts what its face is by then.
///
/// # Errors
///
/// The ends concerned, by name: two that each have to go after the other, and one that comes from
/// beyond the round's run to a part of it that is still backed.
fn order(
    b: &Brep,
    asks: &[(FaceId, Length)],
    wedges: &[(FaceId, Wedge)],
) -> Result<Vec<usize>, OffsetError> {
    let zone = b.resolution().zone().mm();
    // (the end to pull first, the one after it)
    let mut after: BTreeSet<(FaceId, FaceId)> = BTreeSet::new();
    for (end, w) in wedges {
        let beside = b.face(w.wall).map_or_default(neighbours);
        for &(id, d) in asks.iter().filter(|a| a.0 != *end && beside.contains(&a.0)) {
            let Some((q, n)) = b.face(id).and_then(outward_plane) else {
                continue;
            };
            let way = n.dot(w.along);
            if way.abs() < 1. - 64. * f64::EPSILON {
                continue;
            }
            let from = w.cut.0 + (q - w.at).dot(w.along);
            let to = from + way * d.mm();
            let edge = if way > 0. { w.cut.0 } else { w.cut.1 };
            if (from - edge).abs() <= zone {
                after.insert((*end, id));
                continue;
            }
            // An end on the run has the round's end or another wedge's in its own face.
            if from > w.run.0 - zone && from < w.run.1 + zone {
                continue;
            }
            let mut taken: Vec<(f64, f64)> = wedges
                .iter()
                .filter(|(_, o)| o.round == w.round)
                .map(|(_, o)| o.cut)
                .collect();
            taken.sort_by(|x, y| x.0.total_cmp(&y.0));
            let (mut at, last) = (from.min(to).max(w.run.0), from.max(to).min(w.run.1));
            for (a, z) in taken {
                if a <= at + zone {
                    at = at.max(z);
                }
            }
            if last - at > zone {
                return Err(super::topology(&[*end, id]));
            }
        }
    }
    let mut left: Vec<usize> = (0..asks.len()).collect();
    let mut order = Vec::with_capacity(asks.len());
    while !left.is_empty() {
        let id = |&i: &usize| asks.get(i).map(|a| a.0);
        let free = left.iter().position(|i| {
            !left
                .iter()
                .any(|j| matches!((id(j), id(i)), (Some(j), Some(i)) if after.contains(&(j, i))))
        });
        let Some(free) = free else {
            let stuck: Vec<FaceId> = left.iter().filter_map(id).collect();
            return Err(super::topology(&stuck));
        };
        order.push(left.remove(free));
    }
    Ok(order)
}

/// `body` with its NURBS faces read as the analytic surfaces they are,
/// where one of them is an end or two faces from it; `None` where none is
/// or none may be.
pub(crate) fn read(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    if !cx.promotes() {
        return Ok(None);
    }
    let (mut budget, stop) = (cx.budget(), cx.stop);
    if !paid(cx, &mut budget, |b| nets_near(body, asks, b, stop))? {
        return Ok(None);
    }
    let before = budget.used();
    let made = scx_boolean::with_analytics(body, cx.doc, cx.settings.proofs, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used() - before);
    made.map_err(|e| match e.kind() {
        ErrorKind::Cancelled => OffsetError::Stopped,
        ErrorKind::Exhausted => OffsetError::Exhausted,
        _ => OffsetError::Boolean(e),
    })
}

/// Whether an end of `asks`, or a face within two of it, is a net. Each outline is walked once, however many
/// ends stand beside it.
///
/// # Errors
///
/// A stop; the budget's exhaustion.
// perf: a unit an ask, and one for each use of those outlines and each face across it.
fn nets_near(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let meter = &mut Meter::new(budget, stop);
    let net = |f| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    let mut front = Vec::new();
    for &(f, _) in asks {
        meter.spend(1).map_err(OffsetError::of_read)?;
        if net(f) {
            return Ok(true);
        }
        front.push(f);
    }
    let mut walked = BTreeSet::new();
    for _ in 0..2 {
        let mut next = Vec::new();
        for f in front {
            if !walked.insert(f) {
                continue;
            }
            for u in body.face(f).into_iter().flat_map(Face::uses) {
                meter.spend(1).map_err(OffsetError::of_read)?;
                for x in u.edge().fins() {
                    meter.spend(1).map_err(OffsetError::of_read)?;
                    if net(x.face) {
                        return Ok(true);
                    }
                    if !walked.contains(&x.face) {
                        next.push(x.face);
                    }
                }
            }
        }
        front = next;
    }
    Ok(false)
}

/// [`read`] with every net read that is proved to be another surface, whether or not it may stay so
/// ([`NetsRead`]): for what a face passes, and for an edit that puts the nets back ([`on_planes`]).
fn read_all(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<NetsRead>, OffsetError> {
    let (mut budget, stop) = (cx.budget(), cx.stop);
    if !paid(cx, &mut budget, |b| nets_near(body, asks, b, stop))? {
        return Ok(None);
    }
    let before = budget.used();
    let nets = NetsRead::of(body, &mut budget, cx);
    cx.scratch.note_charged(budget.used() - before);
    nets.map_err(OffsetError::of_move)
}

/// Who tells what the look for nets took where [`on_planes`] makes nothing.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Look {
    /// The caller, on whose balance it is.
    Caller,
    /// The scratch, as unreported: the caller keeps no balance.
    Noted,
}

/// `make` of `body`, or of it with its nets read ([`read_all`]) and those that are to stay nets put back
/// on what it made. `None` where `make` gives none, and where one of the nets does not go back. All of it is on
/// one balance: a body says what the reading took, and where none is made `look` says who tells it.
///
/// # Errors
///
/// Those of `make` and of the reading.
pub(super) fn on_planes(
    body: &Brep,
    asks: &[(FaceId, Length)],
    look: Look,
    cx: &mut Cx<'_>,
    make: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<Done<Moved>>, OffsetError>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let nets = cx.metered(&mut budget, |cx| read_all(body, asks, cx))?;
    let read = budget.used();
    let on = nets.as_ref().map_or(body, |n| &n.body);
    let Some(mut made) = cx.metered(&mut budget, |cx| make(on, cx))? else {
        if look == Look::Noted {
            cx.scratch.note_unreported(read);
        }
        return Ok(None);
    };
    made.report = made.report.plus_work(read);
    let Some(nets) = nets else {
        return Ok(Some(made));
    };
    let before = budget.used();
    let back = nets.back(made, &mut budget, cx);
    let back_took = budget.used() - before;
    cx.scratch.note_charged(back_took);
    let Some(mut made) = back.map_err(OffsetError::of_move)? else {
        if look == Look::Noted {
            cx.scratch.note_unreported(budget.used());
        }
        return Ok(None);
    };
    made.report = made.report.plus_work(back_took);
    Ok(Some(made))
}

/// [`NetsRead::back`] of `made` on `budget`. The report of what it gives says the work of putting the nets
/// back and the `read` units that were spent before the edit, beside that of the edit.
///
/// # Errors
///
/// As [`NetsRead::back`].
pub(crate) fn put_back<K>(
    nets: &NetsRead,
    made: Done<K>,
    (budget, read): (&mut Budget, u64),
    cx: &mut Cx<'_>,
) -> Result<Option<Done<K>>, LocalError> {
    let before = budget.used();
    let back = nets.back(made, budget, cx);
    let work = budget.used() - before;
    cx.scratch.note_charged(work);
    Ok(back?.map(|mut done| {
        done.report = done.report.plus_work(read.saturating_add(work));
        done
    }))
}

/// [`past_flush`] for the face offset, where an end may have a chamfer that
/// its pull uses up: on a cylinder, with the pull reaching its far end, the
/// chamfer is taken out first (row PF7789), as the direct move does for any
/// pull past it.
pub(crate) fn offset_past_flush(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    // Not all go in, so none does here.
    if asks.first().is_none_or(|a| a.1.mm() >= 0.) {
        return Ok(None);
    }
    let mut budget = cx.budget();
    // Before the request is split: the two distances of a face asked for twice would be two steps,
    // or one of them lost.
    let asked = super::end::scan(cx, &mut budget, |tick| asked_once(body, asks, tick));
    let asked = asked.and_then(|a| a.unwrap_or(Ok(())).map_err(OffsetError::Faces));
    if let Err(e) = asked {
        cx.scratch.note_unreported(budget.used());
        return Err(e);
    }
    let healed = match asks {
        // One distance, which a request can say.
        &[(_, d), ..] if d.mm() < 0. && asks.iter().all(|a| a.1 == d) => {
            let ends: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
            let request = Request::Motion(Motion::Offset(d));
            super::rim::heal(body, &ends, (request, true), cx, &mut budget)?
        }
        _ => None,
    };
    let on = healed.as_ref().map_or(body, |h| &h.body);
    let made = cx.metered(&mut budget, |cx| past_flush(on, asks, cx));
    if !matches!(made, Ok(Some(_))) {
        // Beside what a step that failed noted of its own, which is on no balance.
        cx.scratch.note_unreported(budget.used());
    }
    Ok(made?.map(|made| match healed {
        Some(healed) => healed.then(made),
        None => made,
    }))
}

/// The first of `asks` that the general move refuses as it is asked ([`crate::faces::asked_faces`]),
/// each paid for before it is read.
fn asked_once(
    body: &Brep,
    asks: &[(FaceId, Length)],
    tick: &mut Tick<'_>,
) -> Option<Result<(), OffsetFacesError>> {
    let mut seen = BTreeSet::new();
    for &ask in asks {
        tick()?;
        if let Err(e) = crate::faces::asked_face(body, ask, &mut seen) {
            return Some(Err(e));
        }
    }
    Some(Ok(()))
}

/// The step of the picks that are left, after the slanted risers have moved ([`slanted_risers`]).
const REST: &str = "pull: the rest";

/// A riser square to the low end but slanted across the wall (#1394). Sweeping its
/// footprint along its normal would leave a sliver at the wall. Move the riser by
/// the ordinary plane offset first. The edge of the low end then gives the exact
/// stretch of round to take, even where the riser has passed the whole run.
///
/// Every pick with a wall that is not square to it goes in that one offset, all together, so two
/// such risers have no order. The others follow in one more step, by this rule or not at all: two
/// steps, however many are picked. The picks are taken in the order of their faces, so the order
/// they come in changes neither the body nor what is said of it.
fn slanted_risers(
    b: &Brep,
    asks: &[(FaceId, Length)],
    levels: &[Option<f64>],
    beside: &mut Beside,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let parted = super::end::scan(cx, budget, |tick| {
        let (mut askew, mut lows) = (BTreeMap::new(), BTreeMap::new());
        for (&(f, d), level) in asks.iter().zip(levels) {
            tick()?;
            let to = if level.is_some() {
                &mut lows
            } else {
                &mut askew
            };
            to.insert(f, d);
        }
        let met = meetings(b, &askew, &lows, beside, tick)?;
        Some((askew, lows, met))
    })?;
    let Some((askew, lows, met)) = parted else {
        return Ok(None);
    };
    if met.is_empty() {
        return Ok(None);
    }
    let picks: BTreeSet<FaceId> = askew.keys().chain(lows.keys()).copied().collect();
    let mut bounds = false;
    for (low, risers) in met {
        let Some(&down) = lows.get(&low) else {
            continue;
        };
        let Some(foot) = foot(b, low, -down.mm(), beside, budget, cx)? else {
            continue;
        };
        let (None, [round]) = (&foot.outline, &foot.rounds[..]) else {
            continue;
        };
        let part = match unbacked(b, low, round, &picks, beside, budget, cx) {
            Ok(Unbacked::Part(part)) => part,
            Err(e @ (OffsetError::Exhausted | OffsetError::Stopped)) => return Err(e),
            // A round whose run is not read stays with the local edit.
            Ok(_) | Err(_) => continue,
        };
        let ends = super::end::scan(cx, budget, |tick| {
            for r in risers {
                if ends_the_round(b, (r, low), &part, beside, tick)? {
                    return Some(true);
                }
            }
            Some(false)
        })?;
        if ends == Some(true) {
            bounds = true;
            break;
        }
    }
    if !bounds {
        return Ok(None);
    }
    let first: Vec<(FaceId, Length)> = askew.into_iter().collect();
    let first: Done<Moved> = super::stage(
        cx,
        budget,
        |cx| crate::join::offset_faces_by(b, &first, crate::Join::Extend, cx),
        |d| Some(&d.report),
    )?
    .kind();
    let lost = |faces: BTreeSet<FaceId>| super::topology(&faces.into_iter().collect::<Vec<_>>());
    let left = super::end::scan(cx, budget, |tick| still_to_go(b, &first, &lows, tick))?;
    // Unread only where the scan ended early, which is an error of its own.
    let left = left.unwrap_or(Err(BTreeSet::new())).map_err(lost)?;
    cx.trace.event(Event::Phase(REST));
    let after = cx
        .metered(budget, |cx| flush(&first.body, &left, false, cx))?
        .ok_or_else(|| lost(picks))?;
    let mut made = first.then(after);
    let mut ends: Vec<_> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    ends.sort_by_key(|e| e.0);
    made.report.closed = passed(b, &ends, &made);
    made.report = Report {
        work: budget.used(),
        ..made.report
    };
    Ok(Some(made))
}

/// Faces, each with how far it goes.
type Asks = Vec<(FaceId, Length)>;

/// The faces of `first` that `lows` are now, each once, with how far it still goes; or the faces
/// whose move has no one answer there.
///
/// The first step may use up what stood between two tops, which are one face then. Where all that
/// face came from is picked and goes equally far, it goes that far once. It cannot go two ways, and
/// a part of it that was not picked is not to move: both are refused.
fn still_to_go(
    b: &Brep,
    first: &Done<Moved>,
    lows: &BTreeMap<FaceId, Length>,
    tick: &mut Tick<'_>,
) -> Option<Result<Asks, BTreeSet<FaceId>>> {
    let faces = &first.changes.faces;
    let to = faces
        .kept_index(|n| (0..n).try_for_each(|_| tick()).ok_or(()))
        .ok()?;
    let mut left: BTreeMap<FaceId, (FaceId, Length)> = BTreeMap::new();
    for (&f, &d) in lows {
        tick()?;
        let mut now = to.of(f);
        let (Some(at), None) = (now.next(), now.next()) else {
            return Some(Err([f].into()));
        };
        let &mut (other, way) = left.entry(at).or_insert((f, d));
        if way != d {
            return Some(Err([other, f].into()));
        }
    }
    for f in b.faces().map(Face::id) {
        tick()?;
        if lows.contains_key(&f) {
            continue;
        }
        for at in to.of(f) {
            tick()?;
            if let Some(&(low, _)) = left.get(&at) {
                return Some(Err([low, f].into()));
            }
        }
    }
    Some(Ok(left.into_iter().map(|(at, (_, d))| (at, d)).collect()))
}

/// The slanted picks beside each of `lows`, square to it: read off the faces beside the slanted
/// ones, so a pair that does not touch costs nothing.
fn meetings(
    b: &Brep,
    askew: &BTreeMap<FaceId, Length>,
    lows: &BTreeMap<FaceId, Length>,
    beside: &mut Beside,
    tick: &mut Tick<'_>,
) -> Option<BTreeMap<FaceId, Vec<FaceId>>> {
    let mut met: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    if lows.is_empty() {
        return Some(met);
    }
    for &r in askew.keys() {
        tick()?;
        let Some((riser, (_, n))) = b.face(r).and_then(|f| Some((f, outward_plane(f)?))) else {
            continue;
        };
        for &g in beside.of(riser, tick)?.iter() {
            tick()?;
            let Some((_, up)) = b
                .face(g)
                .filter(|_| lows.contains_key(&g))
                .and_then(outward_plane)
            else {
                continue;
            };
            if up.dot(n).abs() <= 64. * f64::EPSILON {
                met.entry(g).or_default().push(r);
            }
        }
    }
    Some(met)
}

/// Whether `riser` stands on the end `low` and bounds, slanted, the stretch `w` of a round that
/// the pull of that end leaves without its wall.
fn ends_the_round(
    b: &Brep,
    (riser, low): (FaceId, FaceId),
    w: &Wedge,
    beside: &mut Beside,
    tick: &mut Tick<'_>,
) -> Option<bool> {
    let read = |f| b.face(f).and_then(|f| Some((f, outward_plane(f)?)));
    let (Some((riser, (q, n))), Some((_, (p, up)))) = (read(riser), read(low)) else {
        return Some(false);
    };
    let zone = b.resolution().zone().mm();
    let eps = 64. * f64::EPSILON;
    let way = n.dot(w.along);
    let edge = if way > 0. {
        w.at
    } else {
        w.at + w.along * w.long
    };
    if way.abs() <= eps
        || n.cross(w.along).length() <= eps
        || (edge - q).dot(n).abs() > zone
        || !beside.of(riser, tick)?.contains(&w.wall)
    {
        return Some(false);
    }
    for u in riser.uses() {
        tick()?;
        if (u.start().point() - p).dot(up) < -zone {
            return Some(false);
        }
    }
    Some(true)
}

/// `body` with each end of `asks` moved by its distance, all into the
/// stock, by the module's rule; `None` where it does not hold.
///
/// # Errors
///
/// The rounds' removal, the Booleans and the crossing check.
pub(crate) fn past_flush(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    flush(body, asks, true, cx)
}

/// [`past_flush`]; `risers` where slanted risers may still go first ([`slanted_risers`]).
fn flush(
    body: &Brep,
    asks: &[(FaceId, Length)],
    risers: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let zone = body.resolution().zone().mm();
    let inward = |d: Length| d.mm().is_finite() && d.mm() < -zone;
    if asks.is_empty() || !asks.iter().all(|&(_, d)| inward(d)) {
        return Ok(None);
    }
    on_planes(body, asks, Look::Caller, cx, |b, cx| {
        ends_past_flush(b, asks, risers, cx)
    })
}

/// [`flush`] of ends that all go into the stock, on `b` with its nets read.
fn ends_past_flush(
    b: &Brep,
    asks: &[(FaceId, Length)],
    risers: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let zone = b.resolution().zone().mm();
    let picks: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    let mut budget = cx.budget();
    // Asked of every pick before any is followed, so that the order they come in says nothing.
    let mut beside = Beside::default();
    let levels = super::end::scan(cx, &mut budget, |tick| {
        levels_of(b, asks, &mut beside, tick)
    })?;
    let levels = levels.unwrap_or_default();
    if levels.len() < asks.len() {
        return Ok(None);
    }
    let Some(levels) = levels.iter().copied().collect::<Option<Vec<f64>>>() else {
        return if risers {
            slanted_risers(b, asks, &levels, &mut beside, &mut budget, cx)
        } else {
            Ok(None)
        };
    };
    let mut feet: Vec<Option<Foot>> = Vec::new();
    let mut reached = false;
    let (mut together, mut stepped) = (false, false);
    for (&(id, d), next) in asks.iter().zip(levels) {
        let travel = -d.mm();
        let Some(end) = b.face(id) else {
            return Ok(None);
        };
        // An end whose walls lead to another end ahead of it moves with
        // it. Two that part, a slot's, each cut their own way, and so do
        // the pieces of one wall that an opening left (row PF8425).
        let Some((p, out)) = outward_plane(end) else {
            return Ok(None);
        };
        let met = super::end::scan(cx, &mut budget, |tick| {
            moves_with(b, end, (p, out), &picks, &mut beside, tick)
        })?;
        let Some(Company::Of {
            together: with,
            stepped: over,
        }) = met
        else {
            return Ok(None);
        };
        together |= with;
        stepped |= over;
        let foot = foot(b, id, travel, &mut beside, &mut budget, cx)?;
        reached |= foot.is_some() || travel + zone >= next;
        feet.push(foot);
    }
    if !reached {
        return Ok(None);
    }
    let mut open: BTreeSet<FaceId> = BTreeSet::new();
    let mut wedges: Vec<(FaceId, Wedge)> = Vec::new();
    if let &[(id, d)] = asks
        && matches!(feet.as_slice(), [None])
        && let Some(end) = b.face(id)
    {
        let travel = landed(b, id, -d.mm(), None);
        let parts = beside_ledge(b, end, travel, &mut beside, &mut budget, cx)?;
        wedges.extend(parts.into_iter().map(|w| (id, w)));
    }
    for (&(id, _), foot) in asks.iter().zip(&feet) {
        let Some(foot) = foot.as_ref().filter(|f| f.outline.is_none()) else {
            continue;
        };
        for round in &foot.rounds {
            match unbacked(b, id, round, &picks, &mut beside, &mut budget, cx)? {
                Unbacked::Whole => {
                    open.insert(round.face);
                }
                Unbacked::None => {}
                Unbacked::Part(wedge) => wedges.push((id, wedge)),
            }
        }
    }
    // Ends square to each other, or two that face away from each other, are the local edit's, which
    // moves them together, but for a round left without its wall: that edit would keep it. So it
    // would beside a step, where the round is backed as high as the lower end leaves it: refused.
    if together && open.is_empty() && wedges.is_empty() {
        return Ok(None);
    }
    if stepped {
        return Err(super::topology(&picks.into_iter().collect::<Vec<_>>()));
    }
    let order = order(b, asks, &wedges)?;
    let mut made: Option<Done<Moved>> = None;
    if !open.is_empty() {
        let off: Vec<FaceId> = open.into_iter().collect();
        let healed = super::stage(
            cx,
            &mut budget,
            |cx| crate::blends::heal(b, &off, cx),
            |d| Some(&d.report),
        )?;
        made = Some(healed.kind());
    }
    for (id, wedge) in &wedges {
        let stock = b.face(*id).map_or_default(|end| own_faces(b, end));
        made = Some(step(b, made, (*id, &stock), |b, end| {
            let plane = (wedge.at, wedge.along);
            less(b, end, &wedge.section, plane, wedge.long, cx, &mut budget)
        })?);
    }
    let pulls = order.iter().filter_map(|&i| asks.get(i).zip(feet.get(i)));
    for (&(id, d), foot) in pulls {
        let travel = landed(b, id, -d.mm(), foot.as_ref());
        let ring = foot
            .as_ref()
            .and_then(|f| Some((f.outline.as_ref()?, f.from(), f.to())));
        // Within the rounds the end widens to their outline.
        let own = match ring {
            Some((_, from, to)) if travel <= to => from,
            _ => travel,
        };
        let stock = b.face(id).map_or_default(|end| own_faces(b, end));
        made = Some(step(b, made, (id, &stock), |b, end| {
            advance(b, end, -own, cx, &mut budget)
        })?);
        let Some((outline, from, to)) = ring else {
            continue;
        };
        let (p, out) = b
            .face(id)
            .and_then(outward_plane)
            .ok_or_else(|| super::topology(&[id]))?;
        let within = travel <= to;
        let outline = level_with(outline, out, (p, if within { from } else { to }))
            .ok_or_else(|| super::topology(&[id]))?;
        made = Some(if within {
            if travel - from <= zone {
                continue;
            }
            step(b, made, (id, &stock), |b, end| {
                advance_over(b, end, (&outline, &[]), from - travel, cx, &mut budget)
            })?
        } else {
            let Some(before) = made else {
                return Err(super::topology(&[id]));
            };
            let after = less(
                &before.body,
                (id, &carried(&before, &stock)),
                &outline,
                (p - out * to, out),
                to - from,
                cx,
                &mut budget,
            )?;
            before.then(after)
        });
    }
    let Some(mut made) = made else {
        return Ok(None);
    };
    let ends: Vec<_> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    made.report.closed = passed(b, &ends, &made);
    cx.metered(&mut budget, |cx| {
        crate::join::gate_moved(&mut made.body, cx)
    })?;
    made.report = Report {
        work: budget.used(),
        ..made.report
    };
    Ok(Some(made))
}

/// How far each of `asks` has to the next parallel end, `None` for one with a wall that is not
/// square to it. Shorter than `asks` where one names no face.
fn levels_of(
    b: &Brep,
    asks: &[(FaceId, Length)],
    beside: &mut Beside,
    tick: &mut Tick<'_>,
) -> Option<Vec<Option<f64>>> {
    let mut levels = Vec::with_capacity(asks.len());
    for end in asks.iter().map_while(|a| b.face(a.0)) {
        tick()?;
        levels.push(level(end, b, -1., beside, tick)?.square().map(|l| l.next));
    }
    Some(levels)
}

/// The picks across the walls of an end.
enum Company {
    /// One is neither parallel nor square to the end.
    Aslant,
    /// Whether one moves with the end, and whether one of those is an end below it.
    Of { together: bool, stepped: bool },
}

/// Whether another of `picks` across a wall of `end`, on the plane through `p` with the outward
/// normal `out`, moves with it, and how.
fn moves_with(
    b: &Brep,
    end: Face<'_>,
    (p, out): (Point3, Vec3),
    picks: &BTreeSet<FaceId>,
    beside: &mut Beside,
    tick: &mut Tick<'_>,
) -> Option<Company> {
    let zone = b.resolution().zone().mm();
    let eps = 64. * f64::EPSILON;
    let (mut together, mut stepped) = (false, false);
    for wall in beside.of(end, tick)?.iter().filter_map(|&w| b.face(w)) {
        for &g in beside.of(wall, tick)?.iter() {
            tick()?;
            if g == end.id() || !picks.contains(&g) {
                continue;
            }
            let Some((q, n)) = b.face(g).and_then(outward_plane) else {
                return Some(Company::Aslant);
            };
            let parallel = n.cross(out).length() <= eps;
            let ahead = (q - p).dot(out);
            if parallel && (ahead > zone || (ahead.abs() <= zone && n.dot(out) > 0.)) {
                continue;
            }
            if !(parallel || n.dot(out).abs() <= eps) {
                return Some(Company::Aslant);
            }
            together = true;
            stepped |= parallel && n.dot(out) > 0.;
        }
    }
    Some(Company::Of { together, stepped })
}

/// `body` with `faces` moved by `request` to where the nets beside them close them, and past it: the move is
/// made on the planes they are and the nets go back ([`read_all`]). `None` where none is a net, where the
/// faces do not all close, and where a net does not go back.
///
/// # Errors
///
/// Those of the reading and of the move.
// perf: the reading, only where a moved face or one within two of it is a net, and one search of what closes.
pub(super) fn closed(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let Some(asks) = super::levels(body, faces, request, &mut budget, cx)? else {
        return Ok(None);
    };
    let Some(nets) = cx.metered(&mut budget, |cx| read_all(body, &asks, cx))? else {
        return Ok(None);
    };
    let Some(closes) = super::vanish::all(&nets.body, faces, request, cx, &mut budget)? else {
        return Ok(None);
    };
    let read = budget.used();
    let made = cx.metered(&mut budget, |cx| {
        super::construct(&nets.body, faces, request, Some(&closes), cx)
    })?;
    put_back(&nets, made, (&mut budget, read), cx).map_err(OffsetError::of_move)
}

/// Whether `asks` is every face of `body`, and those are pieces of one torus, sphere or net, nets on one ring,
/// or nets that are revolutions about one axis and run on into each other at every edge. One net that closes on itself is too:
/// its own edges are no meets of two faces.
///
/// # Errors
///
/// A stop; the budget's exhaustion.
// perf: only where every face is asked: a unit for each face, and one for each point of the nets compared; for
// nets that are not one, their points up to twice more and the proof along each edge.
pub(super) fn in_pieces(
    body: &Brep,
    asks: &[(FaceId, Length)],
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let count = body.faces().len();
    let Some(first) = body.faces().next().map(Face::surface) else {
        return Ok(false);
    };
    let round = match first {
        Surface::Torus(_) | Surface::Sphere(_) => count > 1,
        Surface::Nurbs(_) => {
            count > 1 || {
                meter.spend(body.edges().len())?;
                closes_on_itself(body)
            }
        }
        _ => false,
    };
    if !round || asks.len() < count {
        return Ok(false);
    }
    meter.spend(asks.len())?;
    let picked: BTreeSet<FaceId> = asks.iter().map(|a| a.0).collect();
    if picked.len() != count {
        return Ok(false);
    }
    let points = |f: Face<'_>| match f.surface() {
        Surface::Nurbs(net) => net.points().points().len(),
        _ => 0,
    };
    let mut one = true;
    for f in body.faces() {
        meter.spend(1 + points(f))?;
        one = f
            .bounding_box()
            .is_some_and(|b| same_surface(first, f.surface(), &b, body.resolution()));
        if !one {
            break;
        }
    }
    if one {
        return Ok(true);
    }
    // Each net may be cut to its own face. Pieces of one ring run on into each other wherever they meet; other
    // nets are read as revolutions, and each of their edges is looked at (`crate::revolved`).
    let ring = meter.walk(|budget, stop| {
        crate::revolved::is_one_ring(body, budget, stop).map_err(|e| match e {
            OffsetError::Exhausted => CurveError::Exhausted(Exhausted {
                limit: budget.limit(),
            }),
            _ => CurveError::Stopped,
        })
    })?;
    if ring {
        return Ok(true);
    }
    for f in body.faces() {
        if !matches!(f.surface(), Surface::Nurbs(_)) {
            return Ok(false);
        }
        meter.spend(1 + points(f))?;
    }
    if !crate::revolved::about_one_axis(body) {
        return Ok(false);
    }
    for e in body.edges() {
        meter.spend(1)?;
        if matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let along = |budget: &mut Budget, stop: &Stop| {
            Ok(convex_along(body, e.id(), TANGENT_ANGLE, budget, stop))
        };
        match meter.walk(along)? {
            Ok(ConvexAlong::Tangent) => {}
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { limit }) => {
                return Err(CurveError::Exhausted(Exhausted { limit }).into());
            }
            Ok(_) | Err(_) => return Ok(false),
        }
    }
    Ok(true)
}

/// Whether every edge of `body` that is a curve has a face on both its sides: a body of one face then closes on
/// itself along its seams.
fn closes_on_itself(body: &Brep) -> bool {
    (body.edges()).all(|e| matches!(e.shape(), EdgeShape::Collapsed) || e.fins().len() == 2)
}

/// `body` with the flat of a round bar moved out to exactly where the round wall beside it ends:
/// the flat is gone and the wall is whole, as the direct move has it. `None` where `asks` is any other move;
/// past that end the wall does not meet it, which `crate::closes` names. All it reads and makes is on
/// `budget`; a refusal has yet to note it.
///
/// # Errors
///
/// Those of the reading and of the move.
// perf: the walls beside a flat that moves alone; the direct move's reading of it only at that end.
pub(crate) fn to_tangency(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let &[(id, d)] = asks else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let beside = |b: &Brep, takes: &dyn Fn(Face<'_>) -> bool| {
        let walls = b.face(id).map_or_default(neighbours);
        walls.iter().any(|w| b.face(*w).is_some_and(takes))
    };
    if !d.mm().is_finite() || d.mm() <= zone {
        return Ok(None);
    }
    // A wall that may be round: a cylinder, or a net that isn't flat.
    let stop = cx.stop;
    let round = paid(cx, budget, |b| {
        may_be_round(body, id, &mut Meter::new(b, stop)).map_err(OffsetError::of_move)
    })?;
    if !round {
        return Ok(None);
    }
    let make = |b: &Brep, cx: &mut Cx<'_>| {
        let Some((p, out)) = b.face(id).and_then(outward_plane) else {
            return Ok(None);
        };
        let ends = |f: Face<'_>| {
            let Surface::Cylinder(c) = f.surface() else {
                return false;
            };
            let (axis, r) = (c.frame(), c.radius().mm());
            let off = (p - axis.origin()).dot(out);
            // Exactly the resolution of the flat left is a flat, and exactly so far past the end is past it.
            let left = r - off - d.mm();
            axis.z().as_vec().dot(out).abs() <= EFF_ZERO
                && off.abs() < r - zone
                && left.abs() < zone
        };
        if !beside(b, &ends) {
            return Ok(None);
        }
        let by = Request::Motion(Motion::Offset(d));
        Ok(super::end::recess(b, id, by, None, cx)?.map(super::own))
    };
    // Where it fails, what a failed step in it noted stays noted beside this balance.
    let step = |cx: &mut Cx<'_>| {
        let since = cx.scratch.unreported();
        let Some(mut made) = on_planes(body, asks, Look::Caller, cx, make)? else {
            return Ok(None);
        };
        made.report = made.report.plus_work(cx.scratch.take_unreported(since));
        Ok(Some(made))
    };
    let made = super::stage(cx, budget, step, |d| d.as_ref().map(|d| &d.report))?;
    made.map(|d| crate::join::settled(d.kind(), budget))
        .transpose()
}

/// Whether a face beside `id` is a cylinder, or a net that is not read as flat.
///
/// # Errors
///
/// A stop; the budget's exhaustion.
fn may_be_round(body: &Brep, id: FaceId, meter: &mut Meter<'_>) -> Result<bool, LocalError> {
    let Some(face) = body.face(id) else {
        return Ok(false);
    };
    for _ in face.uses() {
        meter.spend(1)?;
    }
    for w in neighbours(face) {
        let round = match body.face(w) {
            Some(f) if matches!(f.surface(), Surface::Cylinder(_)) => true,
            Some(f) if matches!(f.surface(), Surface::Nurbs(_)) => meter.flat(f)?.is_none(),
            _ => false,
        };
        if round {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The ends of `asks` whose pull in `made` left their lump of `b` in more
/// than one piece and came past no face that faces as the end does: a
/// slot's floor through the underside, a lid through the roof of a channel
/// under it. One that passes such a face, a shelf beside the lid, is a
/// post's, and gives the pieces; but not where it passes a wall beside it
/// whole and what hung on that wall is left loose, as a rib on a block's
/// side does (row PF11257).
///
/// perf: a net near an end is read again as its plane, only where the lump
/// came apart.
///
/// # Errors
///
/// That reading's.
pub(crate) fn parted<C>(
    body: &Brep,
    asks: &[(FaceId, Length)],
    made: &Done<C>,
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    // An end stands on one lump, and each piece keeps a face of it.
    let apart: Vec<_> = asks
        .iter()
        .copied()
        .filter(|(id, _)| {
            body.face(*id).is_some_and(|end| {
                lumps(&made.body, &carried(made, &own_faces(body, end))).len() > 1
            })
        })
        .collect();
    if apart.is_empty() {
        return Ok(Vec::new());
    }
    let mut budget = cx.budget();
    let nets = cx.metered(&mut budget, |cx| read_all(body, asks, cx))?;
    let b = nets.as_ref().map_or(body, |n| &n.body);
    let read = budget.used();
    let loose = hung(b, asks, made, &mut Meter::new(&mut budget, cx.stop));
    cx.scratch.note_charged(budget.used() - read);
    let loose = loose?;
    let past = past_none(b, &apart, &mut budget, cx)?;
    Ok(apart
        .into_iter()
        .map(|(id, _)| id)
        .filter(|id| loose.contains(id) || past.contains(id))
        .collect())
}

/// Those of `asks`, ends whose lump of `body` their pull left in more than one piece, that came past no face that
/// faces as the end does ([`parted`]).
///
/// # Errors
///
/// That of the reading of the nets.
pub(crate) fn parting(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    let mut budget = cx.budget();
    let nets = cx.metered(&mut budget, |cx| read_all(body, asks, cx))?;
    let b = nets.as_ref().map_or(body, |n| &n.body);
    past_none(b, asks, &mut budget, cx)
}

/// Those of `asks`, on `b`, that come past no face that faces as the end does.
fn past_none(
    b: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    let zone = b.resolution().zone().mm();
    let left = super::end::scan(cx, budget, |tick| {
        let (mut beside, mut left) = (Beside::default(), Vec::new());
        for &(id, d) in asks {
            tick()?;
            let levels = match b.face(id) {
                Some(end) => level(end, b, -1., &mut beside, tick)?.square(),
                None => None,
            };
            if !levels.is_some_and(|l| l.treads.iter().any(|z| *z <= zone - d.mm())) {
                left.push(id);
            }
        }
        Some(left)
    })?;
    Ok(left.unwrap_or_default())
}

/// The ends of `asks` on `b` that pass a wall beside them whole and leave what
/// hung on it loose: the level face behind that wall is, in `made`, on a piece
/// that holds no part of a moved face, and no other end of `asks` comes to it.
/// So these give their pieces: stock between two strips of one pull, which both
/// come to (row PF8425); a post or a rib whose wall goes on beside it (ruling
/// D129); a shelf that stays on the stock under the lid.
fn hung<C>(
    b: &Brep,
    asks: &[(FaceId, Length)],
    made: &Done<C>,
    meter: &mut Meter<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut by: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for &(id, d) in asks {
        let turned = scx_local::walls_turned(b, id, d, meter).map_err(OffsetError::of_move)?;
        let levels: BTreeSet<FaceId> = turned.into_values().flatten().collect();
        for g in levels {
            by.entry(g).or_default().push(id);
        }
    }
    if by.is_empty() {
        return Ok(BTreeSet::new());
    }
    // Where each face went, the records read once.
    let index = made.changes.faces.kept_index(|n| meter.spend(n));
    let index = index.map_err(OffsetError::of_move)?;
    let mut on = |f: FaceId| {
        meter.spend(1).map_err(OffsetError::of_move)?;
        let mut kept = BTreeSet::new();
        for to in index.of(f) {
            meter.spend(1).map_err(OffsetError::of_move)?;
            kept.insert(to);
        }
        Ok::<_, OffsetError>(lumps(&made.body, &kept))
    };
    let mut moved = BTreeSet::new();
    for ask in asks {
        moved.extend(on(ask.0)?);
    }
    let mut loose = BTreeSet::new();
    for (g, ends) in by {
        if let [end] = ends[..]
            && !on(g)?.is_subset(&moved)
        {
            loose.insert(end);
        }
    }
    Ok(loose)
}

/// [`parted`] for the face offset, which gives the pieces of every other pull:
/// only the ends that leave what hung on a wall beside them loose ([`hung`]).
/// What the reading cost, for the caller's report.
///
/// # Errors
///
/// [`MoveRefusal::Separates`] naming them.
pub(crate) fn none_hung_loose(
    body: &Brep,
    asks: &[(FaceId, Length)],
    made: &Done<Moved>,
    cx: &mut Cx<'_>,
) -> Result<u64, OffsetError> {
    if made.body.lumps().count() <= body.lumps().count() {
        return Ok(0);
    }
    let mut budget = cx.budget();
    let nets = cx.metered(&mut budget, |cx| read_all(body, asks, cx))?;
    let b = nets.as_ref().map_or(body, |n| &n.body);
    let loose = hung(b, asks, made, &mut Meter::new(&mut budget, cx.stop));
    if let Ok(loose) = &loose
        && loose.is_empty()
    {
        return Ok(budget.used());
    }
    cx.scratch.note_unreported(budget.used());
    let faces = loose?.into_iter().collect();
    Err(OffsetError::Local(
        scx_local::LocalRefusal::Move(scx_local::MoveRefusal::Separates { faces }).into(),
    ))
}

/// The faces that `made` leaves of `stock`.
pub(super) fn carried<C>(made: &Done<C>, stock: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    let kept = |&f: &FaceId| made.changes.faces.kept(f);
    stock.iter().flat_map(kept).collect()
}

/// `op` on the end `id` of `b` and the faces `stock` of its lump as `made`
/// leaves them, after `made`. They are carried by history, not found again
/// from the end: a cut may leave the lump in pieces, and the end gone.
fn step(
    b: &Brep,
    made: Option<Done<Moved>>,
    (id, stock): (FaceId, &BTreeSet<FaceId>),
    op: impl FnOnce(&Brep, (FaceId, &BTreeSet<FaceId>)) -> Result<Done<Moved>, OffsetError>,
) -> Result<Done<Moved>, OffsetError> {
    let Some(made) = made else {
        return op(b, (id, stock));
    };
    let [at] = made.changes.faces.kept(id)[..] else {
        return Err(super::topology(&[id]));
    };
    let after = op(&made.body, (at, &carried(&made, stock)))?;
    Ok(made.then(after))
}

/// `outline` slid along `out` to the plane `depth` behind `p`.
fn level_with(outline: &[Piece], out: Vec3, (p, depth): (Point3, f64)) -> Option<Vec<Piece>> {
    let at = outline.first()?.0.point(outline.first()?.1.min());
    let slide = Affine::translation(out * ((p - at).dot(out) - depth));
    outline
        .iter()
        .map(|(c, on)| Some((c.transformed(&slide).ok()?.0, *on)))
        .collect()
}

/// `b` less the prism `height` high along the second of `on` over
/// `outline`, in the plane through the first.
fn less(
    b: &Brep,
    (id, own): (FaceId, &BTreeSet<FaceId>),
    outline: &[Piece],
    (at, out): (Point3, Vec3),
    height: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let frame =
        Frame::toward_first(at, out, &[Vec3::X, Vec3::Y]).ok_or_else(|| super::topology(&[id]))?;
    let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(height));
    let tool = prism(b, id, outline, &frame, span, cx, budget)?;
    let (made, _) = cut(b, (id, own), &tool, [&[]], cx, budget)?;
    Ok(super::own(made))
}

/// Whether an end of `asks` passes a parallel face across a plane wall
/// that leans, every wall beside the ends plane or square to them: the
/// winding route runs such walls on into the stock.
pub(super) fn leans(b: &Brep, asks: &[(FaceId, Length)]) -> bool {
    let zone = b.resolution().zone().mm();
    let mut past = false;
    for &(id, d) in asks {
        let Some((end, (p, out))) = b.face(id).and_then(|f| Some((f, outward_plane(f)?))) else {
            return false;
        };
        if d.mm() >= -zone {
            return false;
        }
        let mut leaning = false;
        let mut met = false;
        for wall in neighbours(end).into_iter().filter_map(|w| b.face(w)) {
            match wall.surface() {
                Surface::Plane(s) => {
                    leaning |= s.frame().z().as_vec().dot(out).abs() > 64. * f64::EPSILON;
                }
                Surface::Cylinder(c)
                    if c.frame().z().as_vec().cross(out).length() <= 64. * f64::EPSILON => {}
                _ => return false,
            }
            met |= neighbours(wall)
                .into_iter()
                .filter(|&g| g != id)
                .filter_map(|g| outward_plane(b.face(g)?))
                .any(|(q, n)| {
                    let z = (p - q).dot(out);
                    n.cross(out).length() <= 64. * f64::EPSILON
                        && n.dot(out) > 0.
                        && z > zone
                        && z + zone < -d.mm()
                });
        }
        past |= leaning && met;
    }
    past
}

/// Whether ends of a body of planes, all moved into the stock, run on past the end of a face
/// beside them ([`scx_local::only_a_lip`], row `PF10599`): the slope of a pocket sunk past the
/// floor beside it. Where the end has other ways on, as at a corner of
/// four sloping faces, the move is left as it was. The local edit has no place for the lip it cuts there, and the space it
/// sweeps would leave the stock behind that corner standing. The winding route cuts it.
///
/// perf: every move of flat faces into the stock reads the corners of the faces moved. The rest of the
/// body is read only where one of them has no way on but a lip.
pub(super) fn runs_past(
    b: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let zone = b.resolution().zone().mm();
    let mut budget = cx.budget();
    let mut meter = Meter::new(&mut budget, cx.stop);
    let past = runs_past_on(b, asks, zone, &mut meter);
    cx.scratch.note_charged(budget.used());
    past.map_err(OffsetError::of_read)
}

fn runs_past_on(
    b: &Brep,
    asks: &[(FaceId, Length)],
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let mut goes = Vec::new();
    for &(f, d) in asks {
        meter.spend(1)?;
        if d.mm() >= -zone {
            return Ok(false);
        }
        goes.push((f, scx_local::Goes::Out(d.mm())));
    }
    Ok(scx_local::only_a_lip(b, &goes, meter)? && crate::planar::all_flat(b, meter)?)
}

/// Whether two places that lie `off` apart along `out`, read from `p` and `q`, are a step as the inputs tell them:
/// one exactly the resolution high stays (D190), whichever side of it the rounding puts it ([`scx_local::least_step`]).
pub(super) fn a_step(b: &Brep, (p, q): (Point3, Point3), out: Vec3, off: f64) -> bool {
    let size = [(p.x, q.x), (p.y, q.y), (p.z, q.z)].map(|(a, b)| a.abs().max(b.abs()));
    off.abs() >= scx_local::least_step(b.resolution(), out, size).mm()
}

/// `travel`, or the level within the zone of it that the end lands on: a
/// face it becomes flush with, or the far end of its walls. A face that looks the way the end does and lies
/// [`a_step`] off is not come to.
pub(super) fn landed(b: &Brep, id: FaceId, travel: f64, foot: Option<&Foot>) -> f64 {
    let zone = b.resolution().zone().mm();
    let Some((end, (p, out))) = b.face(id).and_then(|f| Some((f, outward_plane(f)?))) else {
        return travel;
    };
    neighbours(end)
        .into_iter()
        .filter_map(|w| b.face(w))
        .flat_map(neighbours)
        .filter(|&g| g != id)
        .filter_map(|g| outward_plane(b.face(g)?))
        .filter(|(_, n)| n.cross(out).length() <= 64. * f64::EPSILON)
        .map(|(q, n)| ((p - q).dot(out), q, n))
        .filter(|&(z, q, n)| n.dot(out) < 0. || !a_step(b, (p, q), out, z - travel))
        .map(|(z, ..)| z)
        .chain(foot.map(Foot::to))
        .filter(|z| (z - travel).abs() <= zone)
        .min_by(|x, y| (x - travel).abs().total_cmp(&(y - travel).abs()))
        .unwrap_or(travel)
}

#[cfg(test)]
mod tests;
