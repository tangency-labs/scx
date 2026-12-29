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
//! nothing behind it). A post whose plane walls lean is left to the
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
    Levels, Piece, advance, advance_over, cut, level, lumps, neighbours, own_faces, passed, pieces,
    prism,
};
use super::{BTreeSet, Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface};
use crate::thin::outward_plane;
use scx_brep::{EdgeShape, Face};
use scx_curve::{Curve, Line};
use scx_local::Meter;
use scx_local::blend::Recognised;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::{budget::Budget, frame::Frame, math::Affine};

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
    cx: &mut Cx<'_>,
) -> Result<Option<Foot>, OffsetError> {
    let zone = b.resolution().zone().mm();
    let Some((face, (p, out))) = b.face(end).and_then(|f| Some((f, outward_plane(f)?))) else {
        return Ok(None);
    };
    let near = neighbours(face);
    let beyond: BTreeSet<FaceId> = near
        .iter()
        .filter_map(|&w| b.face(w))
        .flat_map(neighbours)
        .filter(|g| *g != end && !near.contains(g))
        .collect();
    let mut rounds = Vec::new();
    let mut treads = BTreeSet::new();
    for id in beyond {
        let Some(round) = b.face(id) else { continue };
        if matches!(round.surface(), Surface::Plane(_)) {
            continue;
        }
        let from = round
            .uses()
            .map(|u| (p - u.start().point()).dot(out))
            .fold(f64::INFINITY, f64::min);
        if travel + zone < from {
            continue;
        }
        let tread = neighbours(round)
            .into_iter()
            .filter_map(|g| Some((g, outward_plane(b.face(g)?)?)))
            .filter(|(_, (_, n))| n.cross(out).length() <= 64. * f64::EPSILON && n.dot(out) > 0.)
            .map(|(g, (q, _))| (g, (p - q).dot(out)))
            .filter(|(_, z)| *z > from + zone)
            .min_by(|x, y| x.1.total_cmp(&y.1));
        let Some((g, to)) = tread else { continue };
        if let Recognised::Found(_) = crate::blends::identified(b, id, cx)? {
            rounds.push(Round { face: id, from, to });
            treads.insert(g);
        }
    }
    if rounds.is_empty() {
        return Ok(None);
    }
    let own: BTreeSet<FaceId> = rounds.iter().map(|r| r.face).collect();
    // The patch where two rounds turn a corner of the post touches no
    // wall, so it is found on the outline.
    let corner = |f: FaceId| {
        b.face(f).is_some_and(|f| {
            !matches!(f.surface(), Surface::Plane(_))
                && neighbours(f).intersection(&own).count() == 2
        })
    };
    let mut outline = None;
    if let (Some(&tread), 1) = (treads.first(), treads.len())
        && let Some(face) = b.face(tread)
    {
        for ring in face.loops() {
            let across: BTreeSet<FaceId> = ring
                .uses()
                .flat_map(|u| u.edge().fins())
                .map(|f| f.face)
                .filter(|&f| f != tread)
                .collect();
            if own.is_subset(&across) && across.difference(&own).all(|&f| corner(f)) {
                outline = Some(pieces(ring.uses()));
                break;
            }
        }
    }
    let made = Foot { rounds, outline };
    Ok((made.outline.is_some() || travel + zone >= made.to()).then_some(made))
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
) -> Result<Unbacked, OffsetError> {
    let zone = b.resolution().zone().mm();
    let unread = || super::topology(&[end, round.face]);
    let face = b.face(round.face).ok_or_else(unread)?;
    let (_, out) = b.face(end).and_then(outward_plane).ok_or_else(unread)?;
    let beside = b.face(end).map_or_default(neighbours);
    let walls: Vec<Face<'_>> = neighbours(face)
        .intersection(&beside)
        .filter_map(|&w| b.face(w))
        .collect();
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
    let (Surface::Cylinder(c), [wall]) = (face.surface(), &walls[..]) else {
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
    // the arc at the low end, from the wall to the other plane
    let arc = face.uses().find(|u| {
        let ends = [u.start().point(), u.end().point()];
        ends.into_iter().all(|p| at(p) - lo <= zone)
            && matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
    });
    let square = face.uses().all(|u| {
        [lo, hi]
            .iter()
            .any(|x| (at(u.start().point()) - x).abs() <= zone)
    });
    let (Some(arc), true) = (arc, square && face.uses().count() == 4) else {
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
    // The fill's section: the arc and the corner of the two planes, the wall square to the end.
    let EdgeShape::Curve { curve, interval } = arc.edge().shape() else {
        return Err(unread());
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
    let (Some(a), Some(z)) = (line(foot, corner), line(corner, tread)) else {
        return Err(unread());
    };
    let slide = along * (from - lo);
    let section = [(curve.clone(), *interval), a, z]
        .into_iter()
        .map(|(c, on)| Some((c.transformed(&Affine::translation(slide)).ok()?.0, on)))
        .collect::<Option<Vec<_>>>()
        .ok_or_else(unread)?;
    Ok(Unbacked::Part(Wedge {
        round: round.face,
        wall: wall.id(),
        section,
        at: foot + slide,
        along,
        long: to - from,
        cut: (from, to),
        run: (lo, hi),
    }))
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
    let net = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    let around = |f: FaceId| body.face(f).map_or_default(neighbours);
    let near = asks.iter().any(|&(f, _)| {
        net(&f)
            || around(f)
                .into_iter()
                .any(|w| net(&w) || around(w).iter().any(net))
    });
    if !near {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let before = budget.used();
    let made = scx_boolean::with_analytics(body, cx.doc, cx.settings.proofs, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used() - before);
    made.map_err(|e| match e.kind() {
        ErrorKind::Cancelled => OffsetError::Stopped,
        ErrorKind::Exhausted => OffsetError::Exhausted,
        _ => OffsetError::Boolean(e),
    })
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
    let mut budget = cx.budget();
    let healed = match asks {
        // One distance, which a request can say.
        &[(_, d), ..] if d.mm() < 0. && asks.iter().all(|a| a.1 == d) => {
            let ends: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
            let request = Request::Motion(Motion::Offset(d));
            super::rim::heal(body, &ends, (request, true), cx, &mut budget)?
        }
        _ => None,
    };
    let Some(healed) = healed else {
        return cx.metered(&mut budget, |cx| past_flush(body, asks, cx));
    };
    let made = cx.metered(&mut budget, |cx| past_flush(&healed.body, asks, cx))?;
    Ok(made.map(|made| healed.then(made)))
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
    let zone = body.resolution().zone().mm();
    let inward = |d: Length| d.mm().is_finite() && d.mm() < -zone;
    if asks.is_empty() || !asks.iter().all(|&(_, d)| inward(d)) {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let analytic = cx.metered(&mut budget, |cx| read(body, asks, cx))?;
    let b = analytic.as_ref().unwrap_or(body);
    let picks: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    let mut feet: Vec<Option<Foot>> = Vec::new();
    let mut reached = false;
    let (mut together, mut stepped) = (false, false);
    for &(id, d) in asks {
        let travel = -d.mm();
        let Some(end) = b.face(id) else {
            return Ok(None);
        };
        let Some(Levels { next, .. }) = level(end, b, -1.) else {
            return Ok(None);
        };
        // An end whose walls lead to another end ahead of it moves with
        // it. Two that part, a slot's, each cut their own way, and so do
        // the pieces of one wall that an opening left (row PF8425).
        let Some((p, out)) = outward_plane(end) else {
            return Ok(None);
        };
        let parts = |g: FaceId| {
            b.face(g).and_then(outward_plane).is_some_and(|(q, n)| {
                let ahead = (q - p).dot(out);
                n.cross(out).length() <= 64. * f64::EPSILON
                    && (ahead > zone || (ahead.abs() <= zone && n.dot(out) > 0.))
            })
        };
        let across = neighbours(end).into_iter().filter_map(|w| b.face(w));
        for g in across.flat_map(neighbours) {
            if g == id || !picks.contains(&g) || parts(g) {
                continue;
            }
            let Some((_, n)) = b.face(g).and_then(outward_plane) else {
                return Ok(None);
            };
            let parallel = n.cross(out).length() <= 64. * f64::EPSILON;
            if !(parallel || n.dot(out).abs() <= 64. * f64::EPSILON) {
                return Ok(None);
            }
            together = true;
            stepped |= parallel && n.dot(out) > 0.;
        }
        let foot = cx.metered(&mut budget, |cx| foot(b, id, travel, cx))?;
        reached |= foot.is_some() || travel + zone >= next;
        feet.push(foot);
    }
    if !reached {
        return Ok(None);
    }
    let mut open: BTreeSet<FaceId> = BTreeSet::new();
    let mut wedges: Vec<(FaceId, Wedge)> = Vec::new();
    for (&(id, _), foot) in asks.iter().zip(&feet) {
        let Some(foot) = foot.as_ref().filter(|f| f.outline.is_none()) else {
            continue;
        };
        for round in &foot.rounds {
            match unbacked(b, id, round, &picks)? {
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
    Ok(Some(made))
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
    let analytic = read(body, asks, cx)?;
    let b = analytic.as_ref().unwrap_or(body);
    let mut budget = cx.budget();
    let loose = hung(b, asks, made, &mut Meter::new(&mut budget, cx.stop));
    cx.scratch.note_charged(budget.used());
    let loose = loose?;
    let past = past_none(b, &apart);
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
    let analytic = read(body, asks, cx)?;
    Ok(past_none(analytic.as_ref().unwrap_or(body), asks))
}

/// Those of `asks`, on `b`, that come past no face that faces as the end does.
fn past_none(b: &Brep, asks: &[(FaceId, Length)]) -> Vec<FaceId> {
    let zone = b.resolution().zone().mm();
    let passes = |&&(id, d): &&(FaceId, Length)| {
        b.face(id)
            .and_then(|end| level(end, b, -1.))
            .is_some_and(|l| l.treads.iter().any(|z| *z <= zone - d.mm()))
    };
    asks.iter()
        .filter(|ask| !passes(ask))
        .map(|&(id, _)| id)
        .collect()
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
    let mut by: std::collections::BTreeMap<FaceId, Vec<FaceId>> = std::collections::BTreeMap::new();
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
    let analytic = read(body, asks, cx)?;
    let b = analytic.as_ref().unwrap_or(body);
    let mut budget = cx.budget();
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
) -> Result<bool, scx_local::LocalError> {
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

/// `travel`, or the level within the zone of it that the end lands on: a
/// face it becomes flush with, or the far end of its walls.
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
        .map(|(q, _)| (p - q).dot(out))
        .chain(foot.map(Foot::to))
        .filter(|z| (z - travel).abs() <= zone)
        .min_by(|x, y| (x - travel).abs().total_cmp(&(y - travel).abs()))
        .unwrap_or(travel)
}

/// A side window has a lip across two of the end's walls, facing
/// against the end. On a wall the lip belongs to an opening, not to
/// the loop that carries the end. Crossing the lip removes material in
/// the swept space, not a post that lands on a shelf.
pub(super) fn through_window(
    body: &Brep,
    id: FaceId,
    travel: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    if travel <= 0.0 {
        return Ok(false);
    }
    let Some(end) = body.face(id) else {
        return Ok(false);
    };
    let Some((origin, n)) = outward_plane(end) else {
        return Ok(false);
    };
    let zone = body.resolution().zone().mm();
    let mut lips = std::collections::BTreeMap::new();
    for wall in neighbours(end) {
        super::tick(cx, budget)?;
        let Some(side) = body.face(wall) else {
            return Ok(false);
        };
        match side.surface() {
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(n).length() == 0. => (),
            Surface::Plane(p) if p.frame().z().as_vec().dot(n) == 0. => (),
            _ => return Ok(false),
        }
        for ring in side.loops() {
            let mut across = BTreeSet::new();
            for u in ring.uses() {
                super::tick(cx, budget)?;
                across.extend(u.edge().fins().map(|fin| fin.face));
            }
            if across.contains(&id) || ring.record().is_outer(side.surface()) != Some(false) {
                continue;
            }
            // A bridge inside a pocket also leaves inner loops on
            // two walls. Its near lip faces the end. Only a void has
            // a near lip facing back into the body.
            let mut first = f64::INFINITY;
            let mut opening = None;
            for f in across {
                let Some((q, m)) = body.face(f).and_then(outward_plane) else {
                    continue;
                };
                let depth = (origin - q).dot(n);
                if (m == n || m == -n) && depth < first {
                    first = depth;
                    opening = (m == -n).then_some(f);
                }
            }
            if let Some(f) = opening
                && first > zone
                && first <= travel + zone
            {
                lips.entry(f).or_insert_with(BTreeSet::new).insert(wall);
            }
        }
    }
    Ok(lips.values().any(|walls| walls.len() >= 2))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::{Budget, Stop};
    use scx_num::error::ErrorKind;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};

    use super::*;

    /// A block's underside in past the rib along its side, and the rib cut in 21 at once: its pieces hang on
    /// nothing. Each piece is paid for as it is taken, so a grant of any size ends the read at the unit after it.
    #[test]
    fn the_pieces_of_a_split_are_paid_for_one_by_one() {
        let doc = Document::default();
        let mut own = PlainCx::new();
        let mut block = |at: [f64; 3], size: [f64; 3]| {
            let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&f, size.map(Length::from_mm), &mut own.cx(&doc))
                .unwrap()
                .body
        };
        let stock = block([0.0; 3], [42.0, 18.0, 12.0]);
        let rib = block([0.0, 18.0, 5.0], [42.0, 6.0, 4.0]);
        let mut cut = block([-1.0, -1.0, -1.0], [44.0, 19.0, 11.0]);
        let slots: Vec<Brep> = (1..21)
            .map(|i| block([2.0 * f64::from(i) - 0.5, 17.0, 4.0], [0.5, 8.0, 6.0]))
            .collect();
        let mut run = |a: &Brep, b: &Brep, op| boolean(a, b, op, &mut own.cx(&doc)).unwrap();
        for slot in &slots {
            cut = run(&cut, slot, BooleanOp::Union).body;
        }
        let body = run(&stock, &rib, BooleanOp::Union).body;
        let under = |f: &Face<'_>| f.uses().all(|u| u.start().point().z < 1e-9);
        let under = body.faces().find(under).unwrap().id();
        let split = run(&body, &cut, BooleanOp::Subtract);
        assert_eq!(split.body.lumps().count(), 22);
        let made: Done<Moved> = Done::new(split.body, split.changes, split.report.kind());
        let asks = [(under, Length::from_mm(-10.0))];
        let read = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let loose = hung(&body, &asks, &made, &mut Meter::new(&mut budget, stop));
            (budget.used(), loose)
        };
        let stop = Stop::new();
        let (all, loose) = read(u64::MAX, &stop);
        assert_eq!(loose.unwrap(), BTreeSet::from([under]));
        assert!(all > 21, "{all}");
        for grant in 0..all {
            let (used, loose) = read(grant, &stop);
            assert!(loose.is_err_and(|e| e.kind() == ErrorKind::Exhausted));
            assert_eq!(used, grant + 1);
        }
        stop.set();
        let (used, loose) = read(u64::MAX, &stop);
        assert!(used == 0 && loose.is_err_and(|e| e.kind() == ErrorKind::Cancelled));
    }
}
