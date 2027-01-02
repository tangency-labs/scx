// Written for solidcorex. Apache-2.0.
//! The faces beside a moved flat face that end before it gets where it goes (rows `PF12145` and `PF13035`,
//! Brett's D211 and D212), read off the body as given, before anything is built.
//!
//! A moved face draws back along some of the faces beside it: those it meets in an outside edge as it goes into the
//! material, and in an inside edge as it goes out. Of such a face, the *neighbour*, it takes a strip, from the
//! edge they share to where the moved plane cuts the neighbour's. The strip's sides lie on the planes of the
//! faces before and after it along the moved face's outline. Where the neighbour ends inside that strip, at a *fold*
//! with another face, the moved face goes on past its neighbour's end.
//!
//! **What is left there.** Going in, stock stays where the part comes forward of the neighbour's plane past the end:
//! the roof that rises past a valley over a wall that goes in. Going out, a gap stays where it falls back: the floor
//! that falls past a ridge under a post that gets wider. On the other side of the plane nothing is left: the space that
//! the moved face sweeps ends in the open there, or in the stock. But the part may come back over the plane
//! farther on, as a roof does that falls past the neighbour's end and then rises. So the faces are followed from
//! there, over the strip, to those that cross the plane.
//!
//! **The end is passed whole.** Where the neighbour is used up, with every piece in its plane, and has ended all at once at a
//! face that lies no farther on, the next face takes over: [`Takes::Next`]. The neighbour's plane run on from there would
//! only flare, a fin over a face that the moved one has passed: a plate's front past the whole of the slanted wall beside it, a
//! pocket's floor past its chamfers and its rim. But a face that runs level with the moved one never meets it and takes
//! nothing over: the riser of a step runs on in its plane where the low flat goes up past the high one. Where it ended bit by bit a lip has formed on the way, and it is followed
//! on: losing the last of the neighbour must not cut it off. So this is told from the whole move, never from steps of it.
//!
//! **An opening is no end.** A notch through the moved face and the bevel beside it has walls that end at its roof, under the
//! bevel. They bound the notch, not the move: the bevel does, on both sides of it ([`End::opens`]).
//!
//! **Faces that move together** go at the same time, each by the same part of its way. Where a neighbour reaches up to one of them,
//! it goes along with that one, and a fold that comes up there as a valley ends nothing ([`End::taken_along`]).
//!
//! **A drawn line is no fold.** Pieces of one plane that meet along an edge are one neighbour, and so are the edges
//! of the moved face with them. What they end at is one place, however many pieces it is in.
//!
//! **Not decided** ([`MoveReach::undecided`]): a moved face that is neither flat nor round, or that turns by a right angle or more, or that nobody
//! tells the way of; a neighbour of a round one or of one that turns, one that is not flat, or one that has a face that is not flat or lies level with it before or after it along the outline, unless each of its
//! own edges is out of reach ([`Sweep::clears`]). A neighbour that moves too is left out, and so is a fold that is not straight. The rim of a hole through the neighbour
//! is no end of it, but where the moved face is a wall of that hole. And a face whose hole is the foot of the walls
//! beside the moved one is not past them: a boss pushed down into its plate leaves a pocket there, and a pocket's floor
//! raised out of its mouth leaves a boss. A hole in the moved face, or a boss on it, is no exception: passed whole, the stock under its floor or the
//! gap over its top stays, and the walls' surfaces bound the move ([`Sweep::passes_rims`]; as before there was a choice it went along,
//! rows `PF8476` and `PF8492`). Nothing stays past a dimple that closes by itself ([`Sweep::holds`]). A chamfered or rounded rim passed whole is decided too. Where a wall of it ends on the way and other
//! parts go on, that is not decided here.

mod sweep;

use std::collections::{BTreeMap, BTreeSet, btree_map::Entry};

use super::{
    Cx, Done, Edge, End, FaceId, Goes, LocalError, Meter, Point3, Vec3, Went, straight,
    with_warnings,
};
use crate::{Motion, MoveRefusal, PastEnd};
use scx_bodyq::BodyqError;
use scx_brep::op::{LeftAtEnd, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, Entity, VertexId};
use scx_num::error::ErrorKind;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_surface::Surface;
use sweep::{Ledge, Ring, Sweep, Way, told, travel};

/// A place where a moved face goes past the end of a face beside it, and leaves something under
/// [`PastEnd::Stop`]. All ids are of the body given. [`EntityChanges::kept`](scx_brep::EntityChanges::kept) of the
/// move's `changes.faces` tells what each face is in the result.
#[derive(Debug, Clone, PartialEq)]
pub struct EndPassed {
    /// The moved face.
    pub face: FaceId,
    /// The neighbour that ends.
    pub beside: FaceId,
    /// The face on which what is left stands: past the neighbour's end, or farther on, where the part comes back
    /// over the neighbour's plane.
    pub past: FaceId,
    /// The folds at which `past` begins there, in id order.
    pub edges: Vec<EdgeId>,
    /// What stays.
    pub left: LeftAtEnd,
    /// How far the moved face has gone when it gets there: along its own normal out of the material, so less than
    /// none into it, as an offset is asked. From there on this applies.
    pub from: Length,
    /// The faces that would have to go with the moved one for nothing to stay, in id order.
    pub along: Vec<Along>,
}

/// A face that would have to go with a moved one ([`EndPassed::along`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Along {
    /// The face, an id of the body given.
    pub face: FaceId,
    /// How far.
    pub by: AlongBy,
}

/// How far a face would have to go along ([`Along`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AlongBy {
    /// By this offset along the face's own normal out of the material, less than none into it.
    Offset(Length),
    /// It leans to the moved face: no one distance brings it there.
    NoSingleDistance,
    /// Not decided: the face is not flat.
    NotDecided,
}

/// What a move goes past ([`move_reach`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct MoveReach {
    /// One for each place found.
    pub ends: Vec<EndPassed>,
    /// The faces at which it was not decided whether there is such a place: neighbours of the moved faces, and
    /// moved faces that are not flat. While there is one, an empty [`Self::ends`] does not say that nothing stays.
    pub undecided: BTreeSet<FaceId>,
}

impl MoveReach {
    /// Whether every place was decided.
    #[must_use]
    pub fn decided(&self) -> bool {
        self.undecided.is_empty()
    }
}

impl EndPassed {
    /// The warning that names what stays.
    #[must_use]
    pub const fn warning(&self) -> Warning {
        Warning {
            entity: Entity::Face(self.face),
            kind: WarningKind::StoppedAtEnd {
                beside: self.beside,
                past: self.past,
                left: self.left,
            },
        }
    }
}

/// The places where the flat ones of `faces`, moved by `by`, go past the end of a face beside them and leave
/// something under [`PastEnd::Stop`] ([`EndPassed`]), without making the move. For a preview: the application can show
/// them, and which faces would have to go along.
///
/// It is the reading that the moves themselves decide by, on the settings' budget, and what it costs is noted in the
/// scratch. [`MoveReach::undecided`] names the faces at which it could not tell. That nothing was found is no word on
/// whether the move can be made.
///
/// # Errors
///
/// [`LocalRefusal::NoFace`](crate::LocalRefusal::NoFace); [`ReplaceRefusal::Repeated`](crate::ReplaceRefusal::Repeated) for a
/// face named twice, as the move has it; [`LocalError::Stopped`]; the budget's exhaustion, of that kind.
pub fn move_reach(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<MoveReach, LocalError> {
    let stop = cx.stop;
    cx.own_budget(|budget, cx| {
        let meter = &mut Meter::new(budget, stop);
        let ask = |i| {
            let id = *faces.get(i)?;
            let goes = |f| Goes::of(f, by);
            Some((id, body.face(id).map_or(Goes::Somewhere, goes)))
        };
        let Asked { asks, picks, reads } = Asked::of(body, (faces.len(), ask), meter)?;
        let found = match reads {
            Reads::Still => Found::default(),
            Reads::Ends => read(body, (&asks, &picks), PastEnd::Stop, meter)?,
            Reads::Not => {
                // Which of them is no request is asked in the order of the picks, as the move asks it.
                let mut known = BTreeSet::new();
                for &face in faces {
                    meter.spend(1)?;
                    if body.face(face).is_none() {
                        return Err(crate::LocalRefusal::NoFace(face).into());
                    }
                    if !known.insert(face) {
                        return Err(crate::ReplaceRefusal::Repeated { face }.into());
                    }
                }
                Found {
                    undecided: picks,
                    ..Found::default()
                }
            }
        };
        cx.scratch.note_charged(budget.used());
        let tells = found.places.into_iter().filter(|x| x.tells);
        Ok(MoveReach {
            ends: tells.map(|x| x.end).collect(),
            undecided: found.undecided,
        })
    })
}

/// A plane: a point of it and its normal out of the material.
type Flat = (Point3, Vec3);

/// A run of edges of the moved face along one plane.
struct Run {
    /// `None` where a face across is not flat.
    plane: Option<Flat>,
    /// The faces across its edges.
    faces: BTreeSet<FaceId>,
    from: Point3,
    to: Point3,
    /// One of its edges, by its place in the outline.
    edge: usize,
    /// Whether it moves too.
    moves: bool,
}

/// The strip that a moved face takes of a neighbour.
struct Strip {
    outline: Vec<Point3>,
    /// The ends of its far side, on the moved plane. `None` where it closes before.
    line: Option<[Point3; 2]>,
    /// The neighbour's plane.
    own: Flat,
    /// The moved plane where it gets to.
    to: Flat,
    /// The moved plane where it is.
    from: Flat,
    /// The least length and depth that counts.
    zone: f64,
}

/// The planes of the moved faces, where they are and where they get to.
type Others<'a> = (&'a BTreeMap<FaceId, Flat>, &'a BTreeMap<FaceId, Flat>);

/// Which face the moved one ends on past the end of its neighbour, under [`PastEnd::Stop`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Takes {
    /// The neighbour's plane, run on.
    Own,
    /// The next face, or none: the moved face goes on over its own footprint there. What stands past it stays.
    Next,
    /// Both are one: the moved face goes over the open past the end. To cut through is another thing where a face stands over
    /// against it there ([`End::faced`]).
    Either,
    /// The neighbour goes on, along with another moved face: no end ([`End::taken_along`]).
    Along,
}

/// An end passed that leaves something.
#[derive(Debug)]
struct Passed {
    end: EndPassed,
    /// A point of what stays there, `None` where none was found.
    at: Option<Point3>,
    /// A point next to it on the other side of the neighbour's plane, which the move takes under [`Takes::Own`] alone.
    clear: Option<Point3>,
    /// All the faces past the end there, and those that touch one in an edge.
    past: BTreeSet<FaceId>,
    around: BTreeSet<FaceId>,
    takes: Takes,
    /// Whether something stays that is to be said.
    tells: bool,
    /// `None` where the moved face has passed all that ends the neighbour, which stands along the way: what stays is on its
    /// own footprint, and what lies over that is no part of it.
    reach: Option<Reach>,
}

/// Where the moved plane meets the neighbour's: how far the moved face may reach.
#[derive(Debug, Clone, Copy)]
struct Reach {
    /// The neighbour's plane, its normal turned to the side on which what is left lies.
    past: Flat,
    /// The ends of the line in which the two meet over the strip. `None` where the strip closes before.
    line: Option<[Point3; 2]>,
}

impl Reach {
    /// Whether the outline of a face that has got to the moved plane goes on past the neighbour's, beside the strip.
    fn passed(
        &self,
        face: scx_brep::Face<'_>,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let Some([a, b]) = self.line else {
            return Ok(false);
        };
        let (along, long) = (b - a, (b - a).length());
        for u in face.uses() {
            meter.spend(1)?;
            let p = u.start().point();
            let at = (p - a).dot(along) / long;
            if (p - self.past.0).dot(self.past.1) > zone && at >= -zone && at <= long + zone {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// A place found: the pieces of the neighbour and of the face past it there.
#[derive(Default)]
struct Place {
    beside: BTreeSet<FaceId>,
    past: BTreeSet<FaceId>,
    edges: BTreeSet<EdgeId>,
    plane: Option<Flat>,
    /// Where what stays begins inside the strip: on the folds, or where the face past them crosses the plane.
    foot: Vec<[Point3; 2]>,
    /// Whether a fold is of the neighbour itself, and none farther on.
    near: bool,
}

/// What there is to read of a request.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Reads {
    /// Nothing: no face goes anywhere.
    Still,
    /// Nothing that is told: it is no move.
    Not,
    Ends,
}

/// A request, gone through once before anything is made.
struct Asked {
    asks: Vec<(FaceId, Goes)>,
    picks: BTreeSet<FaceId>,
    reads: Reads,
}

impl Asked {
    /// The `n` faces that `ask` gives, a unit for each before it is asked for.
    fn of(
        body: &Brep,
        (n, ask): (usize, impl Fn(usize) -> Option<(FaceId, Goes)>),
        meter: &mut Meter<'_>,
    ) -> Result<Self, LocalError> {
        let mut asked = Self {
            asks: Vec::new(),
            picks: BTreeSet::new(),
            reads: Reads::Still,
        };
        meter.spend(0)?;
        for i in 0..n {
            meter.spend(1)?;
            let Some((id, goes)) = ask(i) else { continue };
            let new = asked.picks.insert(id);
            let Some(face) = body.face(id).filter(|_| new && goes.is_told()) else {
                asked.reads = Reads::Not;
                return Ok(asked);
            };
            if !goes.stays(face) {
                asked.reads = Reads::Ends;
            }
            asked.asks.push((id, goes));
        }
        Ok(asked)
    }
}

/// What was read of a move.
#[derive(Default)]
struct Found {
    places: Vec<Passed>,
    /// The pieces at the moved faces of each neighbour that ends and is run on.
    held: BTreeSet<FaceId>,
    /// Whether there is an end at which the neighbour's plane run on would give another body than the one chosen.
    apart: bool,
    undecided: BTreeSet<FaceId>,
    /// The moved faces at which [`Self::undecided`] was met, one for all the pieces of a plane.
    unread_at: BTreeSet<FaceId>,
}

/// The ends that `asks` goes past, `picks` its faces, each named once.
fn read(
    body: &Brep,
    (asks, picks): (&[(FaceId, Goes)], &BTreeSet<FaceId>),
    past: PastEnd,
    meter: &mut Meter<'_>,
) -> Result<Found, LocalError> {
    let mut found = Found::default();
    // With every face asked for there is none that stays to go past.
    if picks.len() >= body.faces().len() {
        return Ok(found);
    }
    let zone = body.resolution().zone().mm();
    let mut targets = BTreeMap::new();
    let mut flats = BTreeMap::new();
    let mut travels = BTreeMap::new();
    let mut others: Vec<(FaceId, Way)> = Vec::new();
    for (id, goes) in asks {
        let Some(face) = body.face(*id) else { continue };
        let goes = told(body, face, goes, zone, meter)?;
        let goes = goes.as_ref();
        let flat = meter.flat(face)?.map(|(at, out, _)| (at, out));
        let to = flat.and_then(|f| goes.plane(f));
        travels.insert(*id, travel(goes, flat));
        match (flat, to) {
            (Some(flat), Some(to)) if flat.1.cross(to.1).length() <= EFF_ZERO_RAD => {
                flats.insert(*id, flat);
                targets.insert(*id, to);
            }
            _ => {
                let way = match flat {
                    Some(flat) => Way::turned(body, face, flat, goes, zone, meter)?,
                    None => Way::round(body, face, goes, zone, meter)?,
                };
                if let Some(way) = way {
                    // It passes nothing.
                    if way.stays(zone) {
                        continue;
                    }
                    others.push((*id, way));
                } else {
                    found.undecided.insert(*id);
                    found.unread_at.insert(*id);
                }
            }
        }
    }
    beside_others(body, others, picks, &travels, &mut found, meter)?;
    let mut done: BTreeSet<FaceId> = BTreeSet::new();
    for (id, _) in asks {
        let (Some(face), Some(&(at, out)), Some(&to)) =
            (body.face(*id), flats.get(id), targets.get(id))
        else {
            continue;
        };
        if done.contains(id) {
            continue;
        }
        let pieces = Pieces::of(body, *id, &flats, &targets, zone, meter)?;
        done.extend(&pieces.faces);
        let mut end = End {
            body,
            face,
            at,
            way: if (to.0 - at).dot(out) < 0. { -1. } else { 1. },
            ahead: out,
            travel: (to.0 - at).dot(out).abs(),
            zone,
            sides: BTreeMap::new(),
            flats: BTreeMap::new(),
            around: BTreeSet::new(),
        };
        let Some(way) = Way::flat((at, out), to) else {
            continue;
        };
        let swept = |meter: &mut Meter<'_>| Sweep::of(body, way, &pieces.faces, &travels, meter);
        let mut sweep = None;
        for (outer, uses) in pieces.outlines(meter)? {
            let runs = end.runs(&pieces, &uses, &targets, picks, meter)?;
            let n = runs.len();
            if !outer {
                let beside = runs.iter().filter(|r| !r.moves).flat_map(|r| &r.faces);
                if sweep.is_none() {
                    sweep = Some(swept(meter)?);
                }
                let Some(sweep) = &sweep else { continue };
                let mut near = Found::default();
                near.near(*id, beside.clone(), sweep, body, meter)?;
                if near.undecided.is_empty() || sweep.holds(body, beside.copied(), meter)? {
                    continue;
                }
                let side = Ring {
                    outer: false,
                    into: end.way < 0.,
                };
                if let Some(ledges) = sweep.passes_rims(body, &near.undecided, side, meter)? {
                    end.ledges(ledges, to, &near.undecided, &mut found, meter)?;
                } else {
                    found.undecided.append(&mut near.undecided);
                    found.unread_at.append(&mut near.unread_at);
                }
                continue;
            }
            meter.spend(n)?;
            let inside = turns_in(&runs, out);
            let mut near = Found::default();
            let ends = (found.places.len(), found.held.len(), found.apart);
            for (i, run) in runs.iter().enumerate() {
                meter.spend(1)?;
                let (Some(before), Some(after), false) =
                    (runs.get((i + n - 1) % n), runs.get((i + 1) % n), run.moves)
                else {
                    continue;
                };
                let corners = match (run.plane, before.plane, after.plane) {
                    (Some(own), Some(a), Some(b)) if n > 2 => {
                        let corners = (meet([to, own, a]), meet([to, own, b]));
                        corners.0.zip(corners.1).map(|(a, b)| (own, a, b))
                    }
                    _ => None,
                };
                let sides = [
                    side_of(&runs, (i, true), to, zone, meter)?,
                    side_of(&runs, (i, false), to, zone, meter)?,
                ];
                let Some((own, a, b)) = corners else {
                    if sweep.is_none() {
                        sweep = Some(swept(meter)?);
                    }
                    let Some(sweep) = &sweep else { continue };
                    near.near(*id, &run.faces, sweep, body, meter)?;
                    continue;
                };
                let ways = [(a - run.from).dot(out), (b - run.to).dot(out)];
                if ways.iter().any(|w| *w * end.way <= zone) {
                    continue;
                }
                let Some(u) = uses.get(run.edge) else {
                    continue;
                };
                if end.bends_away(u.edge(), meter)? != Some(false) {
                    continue;
                }
                // The sides of the strip that lie along a face that moves too, all the way.
                let [begins, ends] = &sides;
                let along = [(before, run.from, begins), (after, run.to, ends)];
                let along = along.map(|(beside, corner, turned)| {
                    (beside.moves && turned.is_none()).then_some((beside, corner))
                });
                let (outline, line) = outline([run.from, run.to, b, a], sides);
                let strip = Strip {
                    from: (at, out),
                    outline,
                    line,
                    own,
                    to,
                    zone,
                };
                let (places, support) = end.places(&strip, &pieces, &run.faces, picks, meter)?;
                // The end of the run at which the outline goes out while it turns in at the other.
                let far = match (inside.get(i), inside.get((i + 1) % n)) {
                    (Some(true), Some(false)) => Some((run.to, run.to - run.from, after)),
                    (Some(false), Some(true)) => Some((run.from, run.from - run.to, before)),
                    _ => None,
                };
                for place in places {
                    if let Some(with) = end.taken_along(&place, along, meter)? {
                        found
                            .places
                            .extend(end.as_gone_along(&strip, place, with, meter)?);
                        continue;
                    }
                    if end.taken_by_others(&place, &pieces, &flats, &targets, meter)?
                        || end.taken_by_a_piece(
                            &place,
                            u.edge(),
                            (*id, &pieces),
                            (&flats, &targets),
                            meter,
                        )?
                    {
                        continue;
                    }
                    let opens = match far {
                        Some(far) => end.opens(&place, far, &support, meter)?,
                        None => false,
                    };
                    if opens {
                        found.apart = true;
                        continue;
                    }
                    let mut takes = end.takes(&strip, &place, &support, meter)?;
                    // The gap that stays there under `Stop` is said as left standing.
                    if takes == Takes::Either
                        && past == PastEnd::CutThrough
                        && end.faced(&strip, &place, &pieces, &support, meter)?
                    {
                        takes = Takes::Own;
                    }
                    match takes {
                        Takes::Own | Takes::Either => found.held.extend(&run.faces),
                        Takes::Next => found.apart = true,
                        Takes::Along => {}
                    }
                    if takes != Takes::Either {
                        let passed = end.passed_at(
                            &strip,
                            place,
                            takes,
                            &support,
                            (&pieces, picks, &(&flats, &targets)),
                            meter,
                        )?;
                        // With no point to ask there is no word on what stays.
                        if passed.as_ref().is_some_and(|p| p.at.is_none()) {
                            found.undecided.extend(&run.faces);
                            found.unread_at.insert(*id);
                        }
                        found.places.extend(passed);
                    }
                }
            }
            // Beside an end that is read, the move is made another way.
            let alone = ends == (found.places.len(), found.held.len(), found.apart);
            let side = Ring {
                outer: true,
                into: end.way < 0.,
            };
            let settled = match &sweep {
                Some(sweep) if alone && !near.undecided.is_empty() => {
                    sweep.passes_rims(body, &near.undecided, side, meter)?
                }
                _ => None,
            };
            if let Some(ledges) = settled {
                end.ledges(ledges, to, &near.undecided, &mut found, meter)?;
            } else {
                found.undecided.append(&mut near.undecided);
                found.unread_at.append(&mut near.unread_at);
            }
        }
    }
    Ok(found)
}

impl Found {
    /// Notes those `beside` the moved face `id` that may end in what it sweeps.
    fn near<'f>(
        &mut self,
        id: FaceId,
        beside: impl IntoIterator<Item = &'f FaceId>,
        sweep: &Sweep<'_>,
        body: &Brep,
        meter: &mut Meter<'_>,
    ) -> Result<(), LocalError> {
        for &f in beside {
            if !sweep.stays() && !sweep.clears(body, f, meter)? {
                self.undecided.insert(f);
                self.unread_at.insert(id);
            }
        }
        Ok(())
    }
}

/// Reads the faces beside each moved face that is round, or turns, all pieces of one together.
fn beside_others(
    body: &Brep,
    others: Vec<(FaceId, Way)>,
    picks: &BTreeSet<FaceId>,
    travels: &BTreeMap<FaceId, Option<f64>>,
    found: &mut Found,
    meter: &mut Meter<'_>,
) -> Result<(), LocalError> {
    let zone = body.resolution().zone().mm();
    let mut left: BTreeMap<FaceId, Way> = others.into_iter().collect();
    while let Some((id, way)) = left.pop_first() {
        // The pieces that touch one another.
        let mut pieces = BTreeSet::from([id]);
        let mut todo = vec![id];
        let mut beside = BTreeSet::new();
        while let Some(f) = todo.pop() {
            for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                meter.spend(1)?;
                for g in u.edge().fins().map(|x| x.face) {
                    if left.get(&g).is_some_and(|w| way.one_with(w, zone)) {
                        left.remove(&g);
                        pieces.insert(g);
                        todo.push(g);
                    } else if !picks.contains(&g) {
                        beside.insert(g);
                    }
                }
            }
        }
        let sweep = Sweep::of(body, way, &pieces, travels, meter)?;
        found.near(id, &beside, &sweep, body, meter)?;
    }
    Ok(())
}

/// The pieces of one plane, touching one another in edges, that move onto one plane: one moved face, however many lines are
/// drawn on it.
struct Pieces<'a> {
    body: &'a Brep,
    /// Its normal out of the material.
    out: Vec3,
    faces: BTreeSet<FaceId>,
}

/// An outline of moved pieces, and whether it goes round them.
type Outline<'a> = (bool, Vec<scx_brep::Use<'a>>);

impl<'a> Pieces<'a> {
    fn of(
        body: &'a Brep,
        id: FaceId,
        flats: &BTreeMap<FaceId, Flat>,
        targets: &BTreeMap<FaceId, Flat>,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Self, LocalError> {
        let (from, to) = (flats.get(&id), targets.get(&id));
        let mut faces = BTreeSet::from([id]);
        let mut todo = vec![id];
        while let Some(f) = todo.pop() {
            // perf: a face that moves by itself has no piece beside it.
            if targets.len() < 2 {
                break;
            }
            for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                meter.spend(1)?;
                let Some(g) = End::across(u.edge(), f).filter(|g| !faces.contains(g)) else {
                    continue;
                };
                let one = |a: Option<&Flat>, b: Option<&Flat>| matches!((a, b), (Some(&a), Some(&b)) if one_plane(a, b, zone));
                if one(from, flats.get(&g)) && one(to, targets.get(&g)) {
                    faces.insert(g);
                    todo.push(g);
                }
            }
        }
        let out = from.map_or(Vec3::ZERO, |f| f.1);
        Ok(Self { body, out, faces })
    }

    /// Whether `e` lies on one of them.
    fn on(&self, e: Edge<'_>) -> bool {
        e.fins().any(|x| self.faces.contains(&x.face))
    }

    /// The outlines of all of them together. Where more than two of their edges come to one corner, the first in the order of
    /// the faces goes on with the first.
    fn outlines(&self, meter: &mut Meter<'_>) -> Result<Vec<Outline<'a>>, LocalError> {
        let mut all = Vec::new();
        let faces = || self.faces.iter().filter_map(|&f| self.body.face(f));
        if self.faces.len() < 2 {
            for (ring, lp) in faces().flat_map(|f| f.loops().enumerate()) {
                let mut uses = Vec::new();
                for u in lp.uses() {
                    meter.spend(1)?;
                    uses.push(u);
                }
                all.push((ring == 0, uses));
            }
            return Ok(all);
        }
        let mut from: BTreeMap<VertexId, Vec<scx_brep::Use<'a>>> = BTreeMap::new();
        // Which way round the outer loops go.
        let mut round = 0.;
        for f in faces() {
            for (ring, lp) in f.loops().enumerate() {
                let mut own = Vec::new();
                for u in lp.uses() {
                    meter.spend(1)?;
                    own.push(u);
                    if End::across(u.edge(), f.id()).is_none_or(|g| !self.faces.contains(&g)) {
                        from.entry(u.start().id()).or_default().push(u);
                    }
                }
                if ring == 0 {
                    round += area(&own, self.out);
                }
            }
        }
        // Each corner is come back to until nothing begins there, so none is looked at twice for nothing.
        let corners: Vec<_> = from.keys().copied().collect();
        for corner in corners {
            meter.spend(1)?;
            while let Some(first) = from.get_mut(&corner).and_then(Vec::pop) {
                let mut uses = vec![first];
                let mut at = first;
                while let Some(next) = from.get_mut(&at.end().id()).and_then(Vec::pop) {
                    meter.spend(1)?;
                    uses.push(next);
                    at = next;
                }
                all.push((area(&uses, self.out) * round > 0., uses));
            }
        }
        Ok(all)
    }
}

/// Twice the area that the corners of `uses` go round, seen against `out`.
fn area(uses: &[scx_brep::Use<'_>], out: Vec3) -> f64 {
    let Some(o) = uses.first().map(|u| u.start().point()) else {
        return 0.;
    };
    let sum = uses.iter().fold(Vec3::ZERO, |sum, u| {
        sum + (u.start().point() - o).cross(u.end().point() - o)
    });
    sum.dot(out)
}

/// For each of `runs`, whether the outline of a face with the normal `out` turns into the face where the run begins.
fn turns_in(runs: &[Run], out: Vec3) -> Vec<bool> {
    let Some(o) = runs.first().map(|r| r.from) else {
        return Vec::new();
    };
    let area = |r: &Run| (r.from - o).cross(r.to - o).dot(out);
    let round = if runs.iter().map(area).sum::<f64>() < 0. {
        -1.
    } else {
        1.
    };
    let last = runs.iter().cycle().skip(runs.len() - 1);
    last.zip(runs)
        .map(|(a, b)| {
            let (a, b) = (a.to - a.from, b.to - b.from);
            a.cross(b).dot(out) * round < -EFF_ZERO_RAD * a.length() * b.length()
        })
        .collect()
}

/// A side of a strip: where the faces beside it change on the way, and where it ends on the moved plane.
type Side = (Vec<Point3>, Point3);

/// The side of the strip of the run `at`, at its beginning (`true`) or its end, where an edge of the moved face beside the
/// strip closes on the way: from there on the face past that edge bounds the strip, and so on. `None` where none does.
fn side_of(
    runs: &[Run],
    (at, begins): (usize, bool),
    to: Flat,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Side>, LocalError> {
    let n = runs.len();
    let go = |k: usize| if begins { (k + n - 1) % n } else { (k + 1) % n };
    let own = runs.get(at).and_then(|r| r.plane);
    let mut turns = Vec::new();
    let mut end = None;
    let mut k = go(at);
    while turns.len() + 3 < n {
        meter.spend(1)?;
        let next = go(k);
        let (Some(own), Some(run), Some(Some(past))) =
            (own, runs.get(k), runs.get(next).map(|r| r.plane))
        else {
            break;
        };
        let Some(plane) = run.plane else { break };
        let (Some(near), Some(far)) = (meet([to, own, plane]), meet([to, plane, past])) else {
            break;
        };
        // From the strip on, along the edge.
        let was = (run.to - run.from) * if begins { -1. } else { 1. };
        if (far - near).dot(was) > zone * was.length() {
            break;
        }
        let (Some(turn), Some(on)) = (meet([own, plane, past]), meet([to, own, past])) else {
            break;
        };
        turns.push(turn);
        end = Some(on);
        k = next;
    }
    Ok(end.map(|end| (turns, end)))
}

/// Where the edge from the first corner to the second gets to, and what it goes over on the way; and the ends of the line
/// in which it gets there. Where the sides cross before the end, the edge has closed there. `sides` are those that change on the
/// way.
fn outline(
    [a, b, b1, a1]: [Point3; 4],
    [at_a, at_b]: [Option<Side>; 2],
) -> (Vec<Point3>, Option<[Point3; 2]>) {
    let was = b - a;
    let (past_a, a2) = at_a.unwrap_or((Vec::new(), a1));
    let (past_b, b2) = at_b.unwrap_or((Vec::new(), b1));
    if was.dot(b2 - a2) > 0. {
        let mut all = vec![a, b];
        all.extend(past_b);
        all.extend([b2, a2]);
        all.extend(past_a.into_iter().rev());
        return (all, Some([a2, b2]));
    }
    let is = b1 - a1;
    if was.dot(is) > 0. {
        return (vec![a, b, b1, a1], Some([a1, b1]));
    }
    // The two edges are along one direction, so the way to the crossing goes by their lengths.
    let part = was.length() / (was.length() + is.length());
    (vec![a, b, a + (a1 - a) * part], None)
}

/// The point on the three planes, `None` where they have no sure one.
fn meet(planes: [Flat; 3]) -> Option<Point3> {
    let [(p, l), (q, m), (r, n)] = planes;
    let det = l.dot(m.cross(n));
    if det.abs() <= EFF_ZERO_RAD {
        return None;
    }
    // Measured from a point of the first plane.
    let (cm, cn) = ((q - p).dot(m), (r - p).dot(n));
    let at = p + (n.cross(l) * cm + l.cross(m) * cn) / det;
    at.is_finite().then_some(at)
}

/// Whether two planes are one within `zone`, looking one way.
fn one_plane((p, m): Flat, (q, n): Flat, zone: f64) -> bool {
    m.dot(n) > 0. && m.cross(n).length() <= EFF_ZERO_RAD && (q - p).dot(m).abs() <= zone
}

impl Strip {
    /// How far `p` stands over the neighbour's plane, out of the material.
    fn over(&self, p: Point3) -> f64 {
        (p - self.own.0).dot(self.own.1)
    }

    /// How far `p` lies along the way, from the moved plane where it is.
    fn depth(&self, p: Point3) -> f64 {
        let (at, out) = self.from;
        let way = (self.to.0 - at).dot(out).signum();
        (p - at).dot(out) * way
    }

    /// Whether the moved plane goes over `p` on its way.
    fn swept(&self, p: Point3) -> bool {
        let at = self.depth(p);
        at > self.zone && at < self.depth(self.to.0) - self.zone
    }

    /// Whether `p`, put square on the neighbour's plane, lies in the strip or within the zone of it.
    fn covers(&self, p: Point3) -> bool {
        let n = self.own.1;
        let p = p - n * self.over(p);
        let turn = self.turn();
        let next = self.outline.iter().cycle().skip(1);
        self.outline.iter().zip(next).all(|(&a, &b)| {
            let side = b - a;
            side.length() <= self.zone
                || (p - a).dot(n.cross(side)) * turn >= -self.zone * side.length()
        })
    }

    /// Which way round the outline goes: 1 with the neighbour's normal, -1 against it.
    fn turn(&self) -> f64 {
        let n = self.own.1;
        let Some(&o) = self.outline.first() else {
            return 1.;
        };
        let next = self.outline.iter().cycle().skip(1);
        let area = (self.outline.iter().zip(next))
            .fold(Vec3::ZERO, |sum, (&a, &b)| sum + (a - o).cross(b - o));
        if area.dot(n) > 0. { 1. } else { -1. }
    }

    /// The part of the segment, put square on the neighbour's plane, that lies inside the strip; `None` where no more
    /// than the zone of it lies farther than `least` from the strip's sides.
    fn holds(&self, [p, q]: [Point3; 2], least: f64) -> Option<[Point3; 2]> {
        let n = self.own.1;
        let [p, q] = [p, q].map(|x| x - n * self.over(x));
        let next = || self.outline.iter().cycle().skip(1);
        let turn = self.turn();
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for (&a, &b) in self.outline.iter().zip(next()) {
            let side = b - a;
            if side.length() <= self.zone {
                continue;
            }
            let inward = n.cross(side) * (turn / side.length());
            let (at_p, at_q) = ((p - a).dot(inward) - least, (q - a).dot(inward) - least);
            if at_p <= 0. && at_q <= 0. {
                return None;
            }
            if at_p < 0. {
                lo = lo.max(at_p / (at_p - at_q));
            } else if at_q < 0. {
                hi = hi.min(at_p / (at_p - at_q));
            }
        }
        ((hi - lo) * (q - p).length() > self.zone).then(|| {
            if least > 0. {
                // All of it that lies inside.
                return self.holds([p, q], 0.).unwrap_or([p, q]);
            }
            [p + (q - p) * lo, p + (q - p) * hi]
        })
    }

    /// A point next to `foot`, a stretch of the line of `plane` with the neighbour's: `part` of the way from its middle
    /// into the strip on one `side` of it, and half as high as the face at `plane` stands there over the neighbour's
    /// plane, or as the point is far from the line if that is less. Over that plane as the end goes in, under it as it
    /// goes out: past a fold with something left it lies in what stays. `None` with no strip on that side.
    fn witness(
        &self,
        [p, q]: [Point3; 2],
        plane: Flat,
        way: f64,
        (side, part): (f64, f64),
    ) -> Option<Point3> {
        let n = self.own.1;
        let middle = p + (q - p) * 0.5;
        let ahead = (n.cross(q - p) * side).normalized()?.as_vec();
        let (mut far, mut count) = (0.0_f64, 0.0_f64);
        for &c in &self.outline {
            if (c - middle).dot(ahead) > self.zone {
                far += (c - middle).dot(ahead);
                count += 1.;
            }
        }
        if count == 0. {
            return None;
        }
        // Square to the foot, which may be short: a step aslant would leave the strip beside it.
        let step = ahead * (far * part / count);
        let rise = (step.dot(plane.1) / n.dot(plane.1)).abs();
        let mut high = 0.5 * rise.min(step.dot(ahead));
        // Never out of the space the move goes over.
        let up = -n * way;
        let (whole, at) = (self.depth(self.to.0), self.depth(middle + step));
        let gains = self.depth(middle + step + up) - at;
        if gains > 0. {
            high = high.min(0.5 * (whole - at) / gains);
        } else if gains < 0. {
            high = high.min(0.5 * at / -gains);
        }
        Some(middle + step + up * high)
    }
}

impl Goes {
    /// Whether it is a way: no number in it is infinite or none.
    fn is_told(&self) -> bool {
        match self {
            Self::Out(d) => d.is_finite(),
            Self::By(v) => v.is_finite(),
            Self::Onto(_) | Self::Somewhere => true,
        }
    }

    /// Whether `face` stays where it is.
    fn stays(&self, face: scx_brep::Face<'_>) -> bool {
        match (self, face.surface()) {
            (Self::Out(d), _) => *d == 0.,
            (Self::By(v), _) => v.length() == 0.,
            (Self::Onto(Surface::Plane(to)), Surface::Plane(p)) => {
                let (n, m) = (p.frame().z().as_vec(), to.frame().z().as_vec());
                n.cross(m).length() == 0. && (to.frame().origin() - p.frame().origin()).dot(n) == 0.
            }
            _ => false,
        }
    }

    /// The plane that `face` of `body`, on one, goes onto; `None` for another face, or where it isn't told.
    pub(crate) fn onto(&self, body: &Brep, face: scx_brep::Face<'_>) -> Option<Surface> {
        let Surface::Plane(p) = face.surface() else {
            return None;
        };
        let by = match self {
            Self::Out(d) => {
                let out = crate::draft::out_side(body, face.id()).ok()??;
                p.frame().z().as_vec() * (out * *d)
            }
            Self::By(v) => *v,
            Self::Onto(to @ Surface::Plane(_)) => return Some(to.clone()),
            Self::Onto(_) | Self::Somewhere => return None,
        };
        let by = scx_num::math::Affine::translation(by);
        Some(Surface::Plane(*p).transformed(&by).ok()?.0)
    }

    /// Where that takes the plane; `None` where it isn't told, or for no plane.
    pub(crate) fn plane(&self, (at, out): Flat) -> Option<Flat> {
        match self {
            Self::Out(d) => Some((at + out * *d, out)),
            Self::By(v) => Some((at + *v, out)),
            Self::Onto(Surface::Plane(p)) => {
                let n = p.frame().z().as_vec();
                let n = if n.dot(out) < 0. { -n } else { n };
                Some((p.frame().origin(), n))
            }
            Self::Onto(_) | Self::Somewhere => None,
        }
    }
}

impl<'a> End<'a> {
    /// The outline as runs along one plane each, the first beginning where a plane does. A face that moves too is
    /// taken where it gets to.
    fn runs(
        &mut self,
        pieces: &Pieces<'_>,
        uses: &[scx_brep::Use<'a>],
        targets: &BTreeMap<FaceId, Flat>,
        picks: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<Vec<Run>, LocalError> {
        let zone = self.zone;
        let one = |a: &Run, b: &Run| {
            a.moves == b.moves
                && matches!((a.plane, b.plane), (Some(p), Some(q)) if one_plane(p, q, zone))
        };
        let mut runs: Vec<Run> = Vec::new();
        for (edge, u) in uses.iter().enumerate() {
            meter.spend(1)?;
            let mut across = u
                .edge()
                .fins()
                .map(|x| x.face)
                .filter(|f| !pieces.faces.contains(f));
            let next = across.next();
            let moves = next.is_some_and(|f| picks.contains(&f));
            let plane = match (next, across.next()) {
                (Some(f), None) if moves => targets.get(&f).copied(),
                (Some(f), None) if straight(u.edge()) => self.flat(f, meter)?,
                _ => None,
            };
            let run = Run {
                plane,
                faces: next.into_iter().collect(),
                from: u.start().point(),
                to: u.end().point(),
                edge,
                moves,
            };
            match runs.last_mut() {
                Some(last) if one(last, &run) => {
                    last.to = run.to;
                    last.faces.extend(run.faces);
                }
                _ => runs.push(run),
            }
        }
        // The outline may begin in the middle of a run.
        if runs.len() > 1
            && matches!((runs.first(), runs.last()), (Some(a), Some(b)) if one(a, b))
            && let Some(last) = runs.pop()
            && let Some(first) = runs.first_mut()
        {
            first.from = last.from;
            first.faces.extend(last.faces);
        }
        Ok(runs)
    }

    /// The face across `e` from `f`, and only that.
    fn across(e: Edge<'_>, f: FaceId) -> Option<FaceId> {
        let mut across = e.fins().map(|x| x.face).filter(|&g| g != f);
        match (across.next(), across.next()) {
            (Some(g), None) => Some(g),
            _ => None,
        }
    }

    /// Whether `e` is of a hole in the face `past`.
    fn stands_in(
        &self,
        past: FaceId,
        e: EdgeId,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let holes = self.body.face(past).into_iter();
        for lp in holes.flat_map(|f| f.loops().skip(1)) {
            for u in lp.uses() {
                meter.spend(1)?;
                if u.edge().id() == e {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// The places at which the neighbour `faces`, with all that goes on in its plane, ends inside `strip` with
    /// something left past it; and all of the neighbour.
    fn places(
        &mut self,
        strip: &Strip,
        moved: &Pieces<'_>,
        faces: &BTreeSet<FaceId>,
        picks: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<(Vec<Place>, BTreeSet<FaceId>), LocalError> {
        let body = self.body;
        let mut places: Vec<Place> = Vec::new();
        let mut known = faces.clone();
        let mut todo: Vec<FaceId> = faces.iter().copied().collect();
        // Those past an end where nothing is left, with the piece of the neighbour that ends there.
        let mut on_from: Vec<(FaceId, FaceId)> = Vec::new();
        while let Some(beside) = todo.pop() {
            for (i, lp) in (body.face(beside).into_iter())
                .flat_map(scx_brep::Face::loops)
                .enumerate()
            {
                let mut folds = Vec::new();
                let mut around = i == 0;
                for u in lp.uses() {
                    meter.spend(1)?;
                    let e = u.edge();
                    if moved.on(e) {
                        around = true;
                        continue;
                    }
                    let Some(past) = Self::across(e, beside) else {
                        continue;
                    };
                    if known.contains(&past) || picks.contains(&past) {
                        continue;
                    }
                    let plane = self.flat(past, meter)?;
                    if plane.is_some_and(|p| one_plane(strip.own, p, self.zone)) {
                        // Its own folds count wherever the line between lies: the strip tells.
                        known.insert(past);
                        todo.push(past);
                    } else if straight(e)
                        && let Some(foot) =
                            strip.holds([e.start().point(), e.end().point()], self.zone)
                    {
                        folds.push((e, past, foot));
                    }
                }
                if !around {
                    continue;
                }
                for (e, past, foot) in folds {
                    if self.stands_in(past, e.id(), meter)? {
                        continue;
                    }
                    match self.bends_away(e, meter)? {
                        Some(true) => {
                            let plane = self.flat(past, meter)?;
                            let at = (beside, past, e.id(), true);
                            note(&mut places, at, (plane, foot), self.zone, meter)?;
                        }
                        Some(false) => on_from.push((beside, past)),
                        None => {}
                    }
                }
            }
        }
        // perf: only past an end where the part goes away from the neighbour's plane, and over the strip alone.
        let mut seen = known.clone();
        seen.extend(on_from.iter().map(|x| x.1));
        while let Some((beside, at)) = on_from.pop() {
            for u in body.face(at).into_iter().flat_map(scx_brep::Face::uses) {
                meter.spend(1)?;
                let e = u.edge();
                let Some(next) = Self::across(e, at) else {
                    continue;
                };
                if moved.faces.contains(&next) || seen.contains(&next) || picks.contains(&next) {
                    continue;
                }
                let ends = [e.start().point(), e.end().point()];
                if !straight(e) || strip.holds(ends, self.zone).is_none() {
                    continue;
                }
                seen.insert(next);
                if let Some(foot) = self.comes_back(strip, next, meter)? {
                    let plane = self.flat(next, meter)?;
                    let at = (beside, next, e.id(), false);
                    note(&mut places, at, (plane, foot), self.zone, meter)?;
                } else {
                    on_from.push((beside, next));
                }
            }
        }
        Ok((places, known))
    }

    /// Whether every corner of the outlines of `faces` is as `holds` says. An edge that is not straight counts with
    /// its box.
    fn corners(
        &self,
        faces: &BTreeSet<FaceId>,
        holds: impl Fn(Point3) -> bool,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        for f in faces.iter().filter_map(|&f| self.body.face(f)) {
            for u in f.loops().next().into_iter().flat_map(scx_brep::Loop::uses) {
                meter.spend(1)?;
                let e = u.edge();
                let held = if straight(e) {
                    holds(u.start().point())
                } else {
                    let all = e.bounding_box().map(|b| b.corners());
                    all.is_some_and(|c| c.iter().all(|&p| holds(p)))
                };
                if !held {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Which face takes over at `place`, the end of the neighbour whose pieces are `support`: of its plane run on and the next
    /// face the one that changes less.
    ///
    /// Where the faces past the end go on ahead, they would take or cover more than the neighbour's plane run on, so that
    /// one holds. Where they lie no farther on than the nearest of the end, the moved face has passed them: they bound it
    /// no more, and the neighbour ended all at once, so no lip had formed there. Then the plane run on is the footprint
    /// where it goes the way of the move. Where it leans, it would flare, and it holds only for a neighbour of which
    /// something is left. A place farther on is reached over the next face: that one takes over where the neighbour was
    /// used up before it, for at such a fold it lies on the side that the move goes over.
    ///
    /// A face that runs level with the moved one takes nothing over: the two never meet. So the low floor of a step that
    /// goes up past the high one ends on the riser's plane there too (row `PF14458`).
    fn takes(
        &self,
        strip: &Strip,
        place: &Place,
        support: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<Takes, LocalError> {
        let least = feet_least(strip, place);
        let passed = |p: Point3| strip.depth(p) <= least + self.zone;
        let used_up = |p: Point3| passed(p) && strip.covers(p);
        if !place.near {
            let gone = self.corners(support, used_up, meter)?;
            return Ok(if gone { Takes::Next } else { Takes::Own });
        }
        if !self.corners(&place.past, passed, meter)? {
            return Ok(Takes::Own);
        }
        let flares = self.travel * strip.own.1.dot(strip.from.1);
        if flares < -self.zone {
            // The plane run on draws in.
            return Ok(Takes::Own);
        }
        if flares <= self.zone {
            // A gap is no more than the open there. Stock stays where it is, and the next wall may cut it off.
            return Ok(if self.way > 0. {
                Takes::Either
            } else {
                Takes::Own
            });
        }
        if !self.corners(support, used_up, meter)? {
            return Ok(Takes::Own);
        }
        // (a cut past a level face is asked where its place is read)
        if self.way > 0.
            && self.runs_level(strip, &place.past, meter)?
            && self.over_past_alone(strip, place, support, meter)?
        {
            return Ok(Takes::Own);
        }
        Ok(Takes::Next)
    }

    /// Whether the moved face, its neighbour's plane run on, comes to lie over the level faces past the end and over
    /// nothing else: each side of the strip that it adds goes along a wall that has not ended yet, and nothing that
    /// stands on those faces reaches into it. Else the neighbour's plane would come out through another wall. What is not
    /// flat counts with the box of its edges.
    ///
    /// **Cost.** A unit an edge of the faces past the end, and of each face beside them.
    fn over_past_alone(
        &self,
        strip: &Strip,
        place: &Place,
        support: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let (Some(line), zone) = (strip.line, self.zone) else {
            return Ok(false);
        };
        let (up, own) = (strip.to.1, strip.own.1);
        let back = up * own.dot(up) - own;
        let Some(&[at, _]) = place.foot.first() else {
            return Ok(false);
        };
        if back.length() <= EFF_ZERO_RAD {
            return Ok(false);
        }
        let back = back / back.length();
        let along = up.cross(back);
        let (far, side) = (
            |p: Point3| (p - at).dot(back),
            |p: Point3| (p - at).dot(along),
        );
        let feet = || place.foot.iter().flatten().copied();
        let [Some(first), Some(last)] = [
            feet().min_by(|p, q| side(*p).total_cmp(&side(*q))),
            feet().max_by(|p, q| side(*p).total_cmp(&side(*q))),
        ] else {
            return Ok(false);
        };
        let [a, b] = line;
        let to = if side(a) <= side(b) { [a, b] } else { [b, a] };
        let most = far(a).max(far(b));
        // the edges round the faces past the end, each with the face across it. Pieces of their plane are one with them.
        let mut round: Vec<(Edge<'_>, FaceId)> = Vec::new();
        let mut planes: BTreeMap<FaceId, Option<Flat>> = BTreeMap::new();
        let mut seen = place.past.clone();
        let mut todo: Vec<FaceId> = seen.iter().copied().collect();
        while let Some(f) = todo.pop() {
            for u in self.body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                meter.spend(1)?;
                let e = u.edge();
                let Some(other) = e.fins().map(|x| x.face).find(|&g| g != f) else {
                    return Ok(false);
                };
                if seen.contains(&other) || support.contains(&other) {
                    continue;
                }
                if let Entry::Vacant(v) = planes.entry(other) {
                    let Some(face) = self.body.face(other) else {
                        return Ok(false);
                    };
                    v.insert(meter.flat(face)?.map(|(p, n, _)| (p, n)));
                }
                let plane = planes.get(&other).copied().flatten();
                if plane.is_some_and(|q| one_plane((at, up), q, zone)) {
                    seen.insert(other);
                    todo.push(other);
                } else {
                    round.push((e, other));
                }
            }
        }
        // the two walls along which the strip goes on, each as far as it goes
        let mut walls: Vec<Flat> = Vec::with_capacity(2);
        for (from, to) in [(first, to[0]), (last, to[1])] {
            meter.spend(round.len())?;
            let ends = |e: Edge<'_>| [e.start().point(), e.end().point()];
            let touches =
                |e: Edge<'_>, p: Point3| ends(e).iter().any(|q| (*q - p).length() <= zone);
            let goes = |e: Edge<'_>| ends(e).into_iter().any(|q| far(q) > zone);
            let wall = round
                .iter()
                .find(|(e, _)| straight(*e) && touches(*e, from) && goes(*e));
            let Some(&(_, wall)) = wall else {
                return Ok(false);
            };
            let Some((p, n)) = planes.get(&wall).copied().flatten() else {
                return Ok(false);
            };
            if (to - p).dot(n).abs() > zone {
                return Ok(false);
            }
            walls.push((p, n));
        }
        let middle = a + (b - a) * 0.5;
        // where either wall ends, and whether each other face keeps out of the strip
        let mut reached = [(0.0_f64, None::<VertexId>); 2];
        // (of a point: how far along the strip from the foot, and how far off each wall to the side that the strip is on)
        let wall_side: Vec<(Flat, f64)> = (walls.iter())
            .map(|&(q, n)| ((q, n), (middle - q).dot(n)))
            .collect();
        let read = |p: Point3| {
            let mut to = [far(p), 0.0, 0.0];
            for (to, &((q, n), on)) in to.iter_mut().skip(1).zip(&wall_side) {
                *to = (p - q).dot(n) * on.signum();
            }
            to
        };
        // (a face that many of the edges lead to is read once)
        let mut above: BTreeMap<FaceId, Extent> = BTreeMap::new();
        for &(e, f) in &round {
            let plane = planes.get(&f).copied().flatten();
            let of = plane.and_then(|q| walls.iter().position(|&w| one_plane(w, q, zone)));
            if let Some(reached) = of.and_then(|i| reached.get_mut(i)) {
                for v in [e.start(), e.end()] {
                    if far(v.point()) > reached.0 {
                        *reached = (far(v.point()), Some(v.id()));
                    }
                }
                continue;
            }
            let mut over = match above.entry(f) {
                Entry::Occupied(o) => *o.get(),
                Entry::Vacant(v) => {
                    // (what of the face stands above those it stands on)
                    let mut over = Extent::NONE;
                    for u in self.body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                        meter.spend(1)?;
                        for p in ends_or_box(u.edge()) {
                            if (p - at).dot(up) > zone {
                                over.add(read(p));
                            }
                        }
                    }
                    *v.insert(over)
                }
            };
            for p in ends_or_box(e) {
                over.add(read(p));
            }
            let Extent { least, most: top } = over;
            // (what the strip would only touch keeps clear of nothing)
            let clear = least[0] > most + zone
                || top[0] <= zone
                || (wall_side.iter().zip(&top[1..]))
                    // (past a wall, on the other side of it than the strip)
                    .any(|(&(_, on), &top)| on.abs() > zone && top <= zone);
            if !clear {
                return Ok(false);
            }
        }
        // Each wall has to go on up to the moved plane as well: the fold it ends at may lean.
        let rise = (strip.to.0 - at).dot(up).abs();
        for ((ended, wall), to) in reached.into_iter().zip(&walls).zip(to) {
            let (mut least, Some(end)) = ended else {
                return Ok(false);
            };
            meter.spend(round.len())?;
            for (e, f) in &round {
                let next = planes.get(f).copied().flatten();
                if ![e.start().id(), e.end().id()].contains(&end)
                    || next.is_some_and(|q| one_plane(*wall, q, zone))
                {
                    continue;
                }
                let above = next.and_then(|q| meet([*wall, q, strip.to]));
                least = least.min(above.map_or(ended.0 - rise, far));
            }
            if least < far(to) - zone {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether each of `faces` runs level with the moved plane of `strip`: flat, looking its way, and at one depth
    /// within the zone over the whole of its box. Such a face never meets the moved one, so it bounds it nowhere.
    fn runs_level(
        &self,
        strip: &Strip,
        faces: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let out = strip.to.1;
        for &f in faces {
            let Some(face) = self.body.face(f) else {
                return Ok(false);
            };
            let Some((_, n, _)) = meter.flat(face)? else {
                return Ok(false);
            };
            // (its box is read off its edges)
            for _ in face.uses() {
                meter.spend(1)?;
            }
            let Some(over) = face.bounding_box() else {
                return Ok(false);
            };
            // how far apart the two planes come over the box, from where they are one
            let apart = n.cross(out).length() * (over.max() - over.min()).length();
            if n.dot(out) <= 0. || apart > self.zone {
                return Ok(false);
            }
        }
        Ok(!faces.is_empty())
    }

    /// Whether the neighbour, whose pieces are `support`, is a wall of an opening in the moved face and in the face `next`
    /// beside it: at its other end the outline turns into the moved face, and `place` lies past the corner `at`, all of it, the way `on` along the
    /// outline, where the opening's far side is under `next` again, or under the face behind that.
    fn opens(
        &self,
        place: &Place,
        (at, on, next): (Point3, Vec3, &Run),
        support: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let least = -self.zone * on.length();
        if place
            .foot
            .iter()
            .flatten()
            .any(|&p| (p - at).dot(on) < least)
        {
            return Ok(false);
        }
        for f in place.past.iter().filter_map(|&f| self.body.face(f)) {
            for u in f.uses() {
                meter.spend(1)?;
                let Some(g) = Self::across(u.edge(), f.id()).filter(|g| !support.contains(g))
                else {
                    continue;
                };
                if next.faces.contains(&g) {
                    return Ok(true);
                }
                for v in self.body.face(g).into_iter().flat_map(scx_brep::Face::uses) {
                    meter.spend(1)?;
                    if Self::across(v.edge(), g).is_some_and(|h| next.faces.contains(&h)) {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }

    /// Where the flat face `f` crosses the neighbour's plane inside the strip, so that what is left stands
    /// on it: stock over the plane as the end goes in, a gap under it as it goes out.
    fn comes_back(
        &mut self,
        strip: &Strip,
        f: FaceId,
        meter: &mut Meter<'_>,
    ) -> Result<Option<[Point3; 2]>, LocalError> {
        let Some((_, n)) = self.flat(f, meter)? else {
            return Ok(None);
        };
        let line = n.cross(strip.own.1);
        if line.length() <= EFF_ZERO_RAD {
            return Ok(None);
        }
        let mut at = Vec::new();
        for u in self.body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            meter.spend(1)?;
            let (p, q) = (u.start().point(), u.end().point());
            let (a, b) = (strip.over(p), strip.over(q));
            // Each corner on the plane counts with the side over it.
            if (a > 0.) != (b > 0.) {
                at.push(p + (q - p) * (a / (a - b)));
            }
        }
        at.sort_by(|p, q| p.to_vec().dot(line).total_cmp(&q.to_vec().dot(line)));
        Ok(at
            .as_chunks()
            .0
            .iter()
            .find_map(|&x: &[Point3; 2]| strip.holds(x, self.zone)))
    }

    /// Whether the gap past `place`, over the strip, has another face over against the neighbour's plane: the lower floor under an
    /// overhang, or the higher ceiling over one. Such a face has an edge over the strip, or all of the strip lies on it.
    /// One that is not flat counts where its box comes near.
    fn faced(
        &mut self,
        strip: &Strip,
        place: &Place,
        pieces: &Pieces<'_>,
        support: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let n = strip.own.1;
        let count = strip.outline.len().max(1) as f64;
        let sum = (strip.outline.iter()).fold(Vec3::ZERO, |sum, p| sum + p.to_vec());
        let middle = Point3::ORIGIN + sum / count;
        let (way, zone) = (self.way, self.zone);
        let beyond = |p: Point3| strip.over(p) * way < -zone;
        for f in self.body.faces() {
            meter.spend(1)?;
            let id = f.id();
            if pieces.faces.contains(&id) || support.contains(&id) || place.past.contains(&id) {
                continue;
            }
            let Some((at, out)) = self.flat(id, meter)? else {
                let corners = f.bounding_box().map(|b| b.corners());
                if corners.is_none_or(|c| c.iter().any(|&p| beyond(p))) {
                    return Ok(true);
                }
                continue;
            };
            if out.dot(n) <= EFF_ZERO_RAD {
                continue;
            }
            for u in f.uses() {
                meter.spend(1)?;
                let ends = [u.start().point(), u.end().point()];
                if strip
                    .holds(ends, self.zone)
                    .is_some_and(|_| ends.into_iter().any(beyond))
                {
                    return Ok(true);
                }
            }
            let under = middle + n * ((at - middle).dot(out) / n.dot(out));
            if beyond(under) && over_footprint(self.body, &BTreeSet::from([id]), n, under, meter)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether another moved face goes over `p` on its own way. It widens on the way along the faces beside it that lean out.
    fn by_another(
        &mut self,
        p: Point3,
        pieces: &Pieces<'_>,
        (flats, targets): &Others<'_>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        for (f, from) in flats.iter().filter(|x| !pieces.faces.contains(x.0)) {
            meter.spend(1)?;
            let Some(to) = targets.get(f) else { continue };
            let way = (to.0 - from.0).dot(from.1);
            let at = (p - from.0).dot(from.1) * way.signum();
            if at <= 0. || at >= way.abs() {
                continue;
            }
            if over_footprint(self.body, &BTreeSet::from([*f]), from.1, p, meter)? {
                return Ok(true);
            }
            let uses = self
                .body
                .face(*f)
                .into_iter()
                .flat_map(scx_brep::Face::uses);
            let mut beside = BTreeSet::new();
            for u in uses {
                meter.spend(1)?;
                beside.extend(Self::across(u.edge(), *f).filter(|g| !flats.contains_key(g)));
            }
            for g in beside {
                let leans = self.flat(g, meter)?;
                if leans.is_some_and(|(_, n)| n.dot(from.1) * way < -EFF_ZERO_RAD * way.abs())
                    && over_footprint(self.body, &BTreeSet::from([g]), from.1, p, meter)?
                {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// `place` with the faces that would have to go along: those on which what is left stands and those next to
    /// them over the strip, as far as they look the way the moved face does and lie on the side of its new place
    /// that it leaves.
    fn passed_at(
        &mut self,
        strip: &Strip,
        place: Place,
        takes: Takes,
        support: &BTreeSet<FaceId>,
        (pieces, picks, others): (&Pieces<'_>, &BTreeSet<FaceId>, &Others<'_>),
        meter: &mut Meter<'_>,
    ) -> Result<Option<Passed>, LocalError> {
        let out = strip.from.1;
        let (Some(&beside), Some(&past)) = (place.beside.first(), place.past.first()) else {
            return Ok(None);
        };
        // A face that has gone out past all of the wall it stood along and past all of the next face, however it leans, stands on
        // its own footprint: over the open that is no gap, as where such a wall ends all at once ([`Takes::Either`]).
        let climbed = self.way > 0.
            && takes == Takes::Own
            && place.near
            && (self.travel * strip.own.1.dot(strip.from.1)).abs() <= self.zone
            && self.corners(
                support,
                |p| strip.depth(p) <= self.travel + self.zone,
                meter,
            )?
            && self.corners(
                &place.past,
                |p| strip.depth(p) <= self.travel + self.zone,
                meter,
            )?
            && !self.faced(strip, &place, pieces, support, meter)?;
        let mut near = place.past.clone();
        let mut around = place.past.clone();
        for &f in &place.past {
            for u in self.body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                meter.spend(1)?;
                let e = u.edge();
                // Its sides count too: the next wall stands on one.
                let next = Self::across(e, f);
                around.extend(next);
                if let Some(g) = next
                    && g != self.face.id()
                    && !place.beside.contains(&g)
                    && !picks.contains(&g)
                    && strip
                        .holds([e.start().point(), e.end().point()], -self.zone)
                        .is_some()
                {
                    near.insert(g);
                }
            }
        }
        let mut along = Vec::new();
        for f in near {
            let Some((at, n)) = self.flat(f, meter)? else {
                let by = AlongBy::NotDecided;
                along.push(Along { face: f, by });
                continue;
            };
            let looks = n.dot(out);
            if looks <= EFF_ZERO_RAD {
                continue;
            }
            let mut left = false;
            for u in self.body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                meter.spend(1)?;
                // How far the corner stands on the side that the moved face leaves.
                let by = (u.start().point() - strip.to.0).dot(strip.to.1) * -self.way;
                left |= by > self.zone;
            }
            if left {
                let level = n.cross(strip.to.1).length() <= EFF_ZERO_RAD;
                let by = if level {
                    AlongBy::Offset(Length::from_mm((strip.to.0 - at).dot(n)))
                } else {
                    AlongBy::NoSingleDistance
                };
                along.push(Along { face: f, by });
            }
        }
        let from = Length::from_mm(self.way * feet_least(strip, &place));
        let least = feet_least(strip, &place);
        let on_its_own = place.near
            && (self.travel * strip.own.1.dot(strip.from.1)).abs() <= self.zone
            && self.corners(&place.past, |p| strip.depth(p) <= least + self.zone, meter)?;
        // Nearer to the fold until a point is found that the body given has as it is said.
        let mut stays = None;
        let mut clear = None;
        let mut part = 0.5;
        while let (Some(plane), Some(&foot), None, true) =
            (place.plane, place.foot.first(), stays, part > 1e-3)
        {
            for side in [1., -1.] {
                if let (None, Some(p)) = (stays, strip.witness(foot, plane, self.way, (side, part)))
                    && strip.swept(p)
                    // Beside a foot cut short by a drawn line the step may lead out past the strip's side.
                    && strip.covers(p)
                    && !self.by_another(p, pieces, others, meter)?
                    && within(self.body, p, meter)? == Some(self.way < 0.)
                {
                    stays = Some(p);
                    let other = strip.witness(foot, plane, -self.way, (side, part));
                    if let Some(q) = other
                        && strip.swept(q)
                        && !self.by_another(q, pieces, others, meter)?
                        && (!on_its_own
                            || over_footprint(self.body, &pieces.faces, self.ahead, q, meter)?)
                        && within(self.body, q, meter)? == Some(self.way < 0.)
                    {
                        clear = Some(q);
                    }
                }
            }
            part *= 0.5;
        }
        // A face level with the moved one bounds it on no side, so a cut may go on along the neighbour's plane there. What
        // stays past that is said.
        if takes == Takes::Next
            && self.way < 0.
            && (place.plane).is_some_and(|(_, n)| n.cross(strip.to.1).length() <= EFF_ZERO_RAD)
        {
            clear = None;
        }
        let end = EndPassed {
            face: self.face.id(),
            beside,
            past,
            edges: place.edges.into_iter().collect(),
            left: if self.way > 0. {
                LeftAtEnd::Gap
            } else {
                LeftAtEnd::Stock
            },
            from,
            along,
        };
        Ok(Some(Passed {
            end,
            at: stays,
            clear,
            past: place.past,
            around,
            tells: stays.is_some() && (self.way < 0. || (takes == Takes::Own && !climbed)),
            takes,
            reach: (!on_its_own).then(|| Reach {
                past: (strip.own.0, strip.own.1 * -self.way),
                line: strip.line,
            }),
        }))
    }

    /// Notes the `ledges` past the walls of an outline of the moved face, which goes to `to`: one for each face that they end at. The walls and
    /// those `beside` the moved face that end are run on.
    fn ledges(
        &mut self,
        ledges: Vec<Ledge>,
        to: Flat,
        beside: &BTreeSet<FaceId>,
        found: &mut Found,
        meter: &mut Meter<'_>,
    ) -> Result<(), LocalError> {
        if ledges.is_empty() {
            return Ok(());
        }
        meter.spend(beside.len())?;
        found.held.extend(beside);
        let mut all: BTreeMap<FaceId, Passed> = BTreeMap::new();
        for l in ledges {
            meter.spend(1)?;
            found.held.insert(l.wall);
            if let Some(p) = all.get_mut(&l.past) {
                p.end.edges.push(l.edge);
                let least = (p.end.from.mm() * self.way).min(l.depth);
                p.end.from = Length::from_mm(self.way * least);
                continue;
            }
            let mut around = BTreeSet::from([l.past]);
            for u in (self.body.face(l.past).into_iter()).flat_map(scx_brep::Face::uses) {
                meter.spend(1)?;
                around.extend(Self::across(u.edge(), l.past));
            }
            let by = match self.flat(l.past, meter)? {
                None => AlongBy::NotDecided,
                Some((at, n)) if n.cross(to.1).length() <= EFF_ZERO_RAD => {
                    AlongBy::Offset(Length::from_mm((to.0 - at).dot(n)))
                }
                Some(_) => AlongBy::NoSingleDistance,
            };
            let end = EndPassed {
                face: self.face.id(),
                beside: l.wall,
                past: l.past,
                edges: vec![l.edge],
                left: if self.way > 0. {
                    LeftAtEnd::Gap
                } else {
                    LeftAtEnd::Stock
                },
                from: Length::from_mm(self.way * l.depth),
                along: vec![Along { face: l.past, by }],
            };
            all.insert(
                l.past,
                Passed {
                    end,
                    at: Some(l.at),
                    clear: l.clear,
                    past: BTreeSet::from([l.past]),
                    around,
                    takes: Takes::Own,
                    tells: true,
                    reach: None,
                },
            );
        }
        for mut p in all.into_values() {
            meter.spend(p.end.edges.len())?;
            p.end.edges.sort_unstable();
            p.end.edges.dedup();
            found.places.push(p);
        }
        Ok(())
    }

    /// Whether the neighbour goes along with a face that moves too, so that `place` is no end of it: the plane that one gets to. `along` are such faces, each with the
    /// corner at which the strip's side along it begins.
    ///
    /// All move at the same time, each by the same part of its way. So the strip's side runs on that face as it
    /// moves, and the neighbour reaches up to it. Where the side begins past the plane of the fold, over it as the moved face goes out and
    /// under it as it goes in, the fold begins at an inside corner of the neighbour. The side can come to it there alone, and has
    /// the neighbour beside it before and after. The fold's line farther on is only crossed where the neighbour has grown
    /// over it. Where the side begins short of that plane, it goes past a ridge, and that is an end.
    fn taken_along(
        &self,
        place: &Place,
        along: [Option<(&Run, Point3)>; 2],
        meter: &mut Meter<'_>,
    ) -> Result<Option<Flat>, LocalError> {
        let Some((at, out)) = place.plane.filter(|_| place.near) else {
            return Ok(None);
        };
        for (beside, corner) in along.into_iter().flatten() {
            if (corner - at).dot(out) * self.way <= self.zone {
                continue;
            }
            let mut joins: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
            for &id in &place.edges {
                meter.spend(1)?;
                for v in self.body.edge(id).into_iter().flat_map(Edge::ends) {
                    joins.entry(v).or_default().push(id);
                }
            }
            // From the corners on that face, along the fold with all its pieces.
            let mut todo = Vec::new();
            for f in beside.faces.iter().filter_map(|&f| self.body.face(f)) {
                for u in f.uses() {
                    meter.spend(1)?;
                    todo.extend(joins.remove(&u.start().id()).into_iter().flatten());
                }
            }
            let mut left = place.edges.clone();
            while let Some(id) = todo.pop() {
                meter.spend(1)?;
                if !left.remove(&id) {
                    continue;
                }
                for v in self.body.edge(id).into_iter().flat_map(Edge::ends) {
                    todo.extend(joins.remove(&v).into_iter().flatten());
                }
            }
            if left.is_empty() {
                return Ok(beside.plane);
            }
        }
        Ok(None)
    }

    /// `place`, which is no end, as one to look at in the move made: whether the moved face has got to its corner with the neighbour, which goes along
    /// `with` another moved plane. That corner lies on this one or, past the valley, on the plane past the fold. Where that face ends before, the look is at
    /// its end, and there is none where even the valley lies farther on: such a move is not taken for right. The point looked at lies next to it, in what the move takes or adds there.
    fn as_gone_along(
        &self,
        strip: &Strip,
        place: Place,
        with: Flat,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Passed>, LocalError> {
        // Far enough from the planes to be told from them.
        let off = self.way * self.zone * 10.;
        let shift = |(at, out): Flat, by: f64| (at + out * by, out);
        let next_to = |to: Flat, past: Flat| meet([to, shift(strip.own, off), shift(past, -off)]);
        let moved = shift(strip.to, -off);
        let at = match (place.plane, meet([strip.to, strip.own, with])) {
            (Some(past), Some(corner)) if (corner - past.0).dot(past.1) * self.way > 0. => {
                next_to(moved, with)
            }
            (Some(past), Some(_)) => {
                // The farthest end of the fold with the neighbour itself: the place may hold more of its line, farther on beside another face.
                let mut far: Option<Point3> = None;
                for e in place.edges.iter().filter_map(|&e| self.body.edge(e)) {
                    meter.spend(1)?;
                    if !e.fins().any(|x| place.beside.contains(&x.face)) {
                        continue;
                    }
                    for v in [e.start().point(), e.end().point()] {
                        if far.is_none_or(|f| strip.depth(v) > strip.depth(f)) {
                            far = Some(v);
                        }
                    }
                }
                let on = strip
                    .own
                    .1
                    .cross(past.1)
                    .normalized()
                    .map(scx_num::math::UnitVec3::as_vec);
                let valley = meet([strip.own, with, past]);
                match (far, on) {
                    // The neighbour is used up before the valley is reached: a point there tells nothing of what comes after.
                    (Some(far), Some(_))
                        if strip.depth(far) < strip.depth(strip.to.0)
                            && valley.is_none_or(|v| strip.depth(v) >= strip.depth(far)) =>
                    {
                        None
                    }
                    (Some(far), Some(on)) if strip.depth(far) < strip.depth(strip.to.0) => {
                        // Short of that end: back against the way.
                        let ahead = strip.depth(far + on) > strip.depth(far);
                        let back = if ahead { -on } else { on };
                        next_to((far + back * (self.zone * 20.), on), past)
                    }
                    _ => next_to(moved, past),
                }
            }
            _ => None,
        };
        let (Some(&beside), Some(&past)) = (place.beside.first(), place.past.first()) else {
            return Ok(None);
        };
        let end = EndPassed {
            face: self.face.id(),
            beside,
            past,
            edges: place.edges.into_iter().collect(),
            left: if self.way > 0. {
                LeftAtEnd::Gap
            } else {
                LeftAtEnd::Stock
            },
            from: Length::ZERO,
            along: Vec::new(),
        };
        Ok(Some(Passed {
            end,
            at,
            clear: None,
            past: BTreeSet::new(),
            around: BTreeSet::new(),
            tells: false,
            takes: Takes::Along,
            reach: None,
        }))
    }

    /// Whether other moved faces take all that would stay at `place`: every corner of the faces past the end that is not
    /// on the end itself is one of a face beside another moved one, which that one goes over whole.
    fn taken_by_others(
        &self,
        place: &Place,
        pieces: &Pieces<'_>,
        flats: &BTreeMap<FaceId, Flat>,
        targets: &BTreeMap<FaceId, Flat>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        if targets.len() < 2 {
            return Ok(false);
        }
        let mut ends = BTreeSet::new();
        for e in place.edges.iter().filter_map(|&e| self.body.edge(e)) {
            meter.spend(1)?;
            ends.extend([e.start().id(), e.end().id()]);
        }
        // The corners of the faces next to those past the end that another moved face goes over whole.
        let mut gone = BTreeSet::new();
        for &past in &place.past {
            for u in self
                .body
                .face(past)
                .into_iter()
                .flat_map(scx_brep::Face::uses)
            {
                meter.spend(1)?;
                let Some(g) = Self::across(u.edge(), past) else {
                    continue;
                };
                if pieces.faces.contains(&g) || place.beside.contains(&g) {
                    continue;
                }
                if self.goes_over(g, pieces, flats, targets, meter)? {
                    gone.extend([u.start().id(), u.end().id()]);
                }
            }
        }
        if gone.is_empty() {
            return Ok(false);
        }
        for &past in &place.past {
            for u in self
                .body
                .face(past)
                .into_iter()
                .flat_map(scx_brep::Face::uses)
            {
                meter.spend(1)?;
                let v = u.start().id();
                if !ends.contains(&v) && !gone.contains(&v) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether another piece of the moved plane takes what would stay at `place`, past the end of the neighbour along `edge`. It is one
    /// that isn't joined to the moved face `id`, lies in its plane, goes onto the same plane, and has the face past the end beside it as this
    /// one has its neighbour: at an edge that bends the same way. Then it lies on the side of that face on which something would stay. Where
    /// it stops itself is read of its own neighbours. So a roof in two pieces that touch at an inside corner goes down whole.
    fn taken_by_a_piece(
        &mut self,
        place: &Place,
        edge: Edge<'a>,
        (id, pieces): (FaceId, &Pieces<'_>),
        (flats, targets): (&BTreeMap<FaceId, Flat>, &BTreeMap<FaceId, Flat>),
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let (Some(&from), Some(&to)) = (flats.get(&id), targets.get(&id)) else {
            return Ok(false);
        };
        if targets.len() < 2 || !place.near || place.plane.is_none() {
            return Ok(false);
        }
        let (body, zone) = (self.body, self.zone);
        let one = |a: Option<&Flat>, b| a.is_some_and(|&a| one_plane(a, b, zone));
        let mut bends = None;
        for &past in &place.past {
            for u in (body.face(past).into_iter()).flat_map(scx_brep::Face::uses) {
                meter.spend(1)?;
                let Some(q) = Self::across(u.edge(), past).filter(|q| !pieces.faces.contains(q))
                else {
                    continue;
                };
                if !one(flats.get(&q), from) || !one(targets.get(&q), to) {
                    continue;
                }
                let own = match bends {
                    Some(own) => own,
                    None => *bends.insert(self.bends_away(edge, meter)?),
                };
                if own.is_some() && self.bends_away(u.edge(), meter)? == own {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Whether `g` lies beside a moved face other than this one, between its old plane and its new one.
    fn goes_over(
        &self,
        g: FaceId,
        pieces: &Pieces<'_>,
        flats: &BTreeMap<FaceId, Flat>,
        targets: &BTreeMap<FaceId, Flat>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let Some(g) = self.body.face(g) else {
            return Ok(false);
        };
        for u in g.uses() {
            meter.spend(1)?;
            let Some(q) = Self::across(u.edge(), g.id()).filter(|q| !pieces.faces.contains(q))
            else {
                continue;
            };
            let (Some(from), Some(to)) = (flats.get(&q), targets.get(&q)) else {
                continue;
            };
            let way = (to.0 - from.0).dot(from.1).signum();
            let mut all = true;
            for c in g.uses() {
                meter.spend(1)?;
                let p = c.start().point();
                all &= straight(c.edge())
                    && (p - from.0).dot(from.1) * way >= -self.zone
                    && (p - to.0).dot(to.1) * way <= self.zone;
            }
            if all {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// Whether `p` lies straight before or behind the moved `faces` where they are, seen along `way`. An edge that is not straight counts as
/// its chord: a point is asked near the end of a neighbour, and one told wrong is not looked at.
fn over_footprint(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    way: Vec3,
    p: Point3,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let Some(x) = [Vec3::X, Vec3::Y, Vec3::Z]
        .into_iter()
        .min_by(|a, b| a.dot(way).abs().total_cmp(&b.dot(way).abs()))
        .map(|a| way.cross(a))
    else {
        return Ok(false);
    };
    let y = way.cross(x);
    let mut inside = false;
    for u in (faces.iter())
        .filter_map(|&f| body.face(f))
        .flat_map(scx_brep::Face::uses)
    {
        meter.spend(1)?;
        let [a, b] = [u.start(), u.end()].map(|v| v.point() - p);
        let (ha, hb) = (a.dot(y), b.dot(y));
        if (ha > 0.) != (hb > 0.) && a.dot(x) + (b - a).dot(x) * (ha / (ha - hb)) > 0. {
            inside = !inside;
        }
    }
    Ok(inside)
}

/// How far along the way the nearest of `place`'s end lies.
fn feet_least(strip: &Strip, place: &Place) -> f64 {
    let feet = place.foot.iter().flatten().map(|&p| strip.depth(p));
    feet.fold(f64::INFINITY, f64::min)
}

/// The ends of `e`, or the corners of its box where it is not straight.
fn ends_or_box(e: Edge<'_>) -> impl Iterator<Item = Point3> {
    let is = straight(e);
    let ends = is.then(|| [e.start().point(), e.end().point()]);
    let corners = if is { None } else { e.bounding_box() };
    (ends.into_iter().flatten()).chain(corners.into_iter().flat_map(|b| b.corners()))
}

/// The least and the most of three readings over some points.
#[derive(Clone, Copy)]
struct Extent {
    least: [f64; 3],
    most: [f64; 3],
}

impl Extent {
    const NONE: Self = Self {
        least: [f64::INFINITY; 3],
        most: [f64::NEG_INFINITY; 3],
    };

    fn add(&mut self, of: [f64; 3]) {
        for ((least, most), of) in self.least.iter_mut().zip(&mut self.most).zip(of) {
            *least = least.min(of);
            *most = most.max(of);
        }
    }
}

/// Whether `p` lies in the material of `body`; `None` on its skin, or where that isn't told.
fn within(body: &Brep, p: Point3, meter: &mut Meter<'_>) -> Result<Option<bool>, LocalError> {
    meter.spend(1)?;
    match scx_bodyq::classify_point(body, p, meter.budget, meter.stop) {
        Ok(scx_bodyq::PointClass::In(r)) => Ok(body.region(r).map(scx_brep::Region::is_solid)),
        Ok(_) | Err(BodyqError::Refused(_)) => Ok(None),
        Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
        Err(e) => Err(crate::LocalDefect::Query(e).into()),
    }
}

/// Puts the fold in the place it belongs to: the one on the same plane past the end, or a new one.
fn note(
    places: &mut Vec<Place>,
    (beside, past, edge, near): (FaceId, FaceId, EdgeId, bool),
    (plane, foot): (Option<Flat>, [Point3; 2]),
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<(), LocalError> {
    meter.spend(places.len())?;
    let same = |p: &Place| {
        p.past.contains(&past)
            || matches!((p.plane, plane), (Some(a), Some(b)) if one_plane(a, b, zone))
    };
    let place = if let Some(i) = places.iter().position(same) {
        places.get_mut(i)
    } else {
        places.push(Place::default());
        places.last_mut()
    };
    if let Some(place) = place {
        place.beside.insert(beside);
        place.past.insert(past);
        place.edges.insert(edge);
        place.plane = plane;
        place.foot.push(foot);
        place.near |= near;
    }
    Ok(())
}

/// The ends that a move goes past, read before it is made for the choice asked ([`PastEnd`]).
#[derive(Debug, Default)]
pub struct EndsPassed {
    past: PastEnd,
    places: Vec<Passed>,
    beside: BTreeSet<FaceId>,
    apart: bool,
    unread: BTreeSet<FaceId>,
    /// The moved faces at which one was met.
    unread_at: BTreeSet<FaceId>,
    asks: Vec<(FaceId, Goes)>,
    /// The places at which the move kept is not told to have gone the way chosen.
    unsure: Vec<usize>,
    /// What the reading cost, the looks at the moves made, and a move made and not kept: charged in the scratch, and told by
    /// the report, or as unreported where there is none.
    work: u64,
    /// The work after which a look finds the stop set.
    #[cfg(test)]
    stop_after: Option<u64>,
}

impl Passed {
    /// The refusal of the way chosen here.
    fn refused(&self, way: PastEnd, cause: Option<Box<LocalError>>) -> Option<LocalError> {
        let &edge = self.end.edges.first()?;
        let refusal = MoveRefusal::PastFold {
            face: self.end.face,
            edge,
            beside: self.end.beside,
            past: self.end.past,
            way,
            cause,
        };
        Some(refusal.into())
    }

    /// Whether the move `done` went the `way` chosen here, `None` where neither that nor the other is told. `went` tells what became of the faces. What stays, and what the plane run on alone takes, are asked at a
    /// point each. That the moved face stops at the plane of its neighbour is read off the whole of its outline.
    fn kept<K>(
        &self,
        done: &Done<K>,
        (way, went): (PastEnd, &Went<'_>),
        meter: &mut Meter<'_>,
    ) -> Result<Option<bool>, LocalError> {
        let mut same = |p: Option<Point3>| -> Result<Option<bool>, LocalError> {
            let Some(p) = p else { return Ok(None) };
            let stock = within(&done.body, p, meter)?;
            Ok(stock.map(|s| s == (self.end.left == LeftAtEnd::Stock)))
        };
        match (way, self.takes) {
            // Where the next face takes over, both choices are one.
            (_, Takes::Next | Takes::Either) => {
                let stays = same(self.at)?;
                if stays == Some(false) || same(self.clear)? == Some(false) {
                    return Ok(Some(false));
                }
                Ok(stays)
            }
            // Where that isn't told the move is not taken for right.
            (_, Takes::Along) => Ok(Some(same(self.at)? == Some(false))),
            (PastEnd::CutThrough, Takes::Own) => {
                let stays = same(self.at)?;
                if stays == Some(true) && same(self.clear)? == Some(true) {
                    // Neither that is taken nor what the neighbour's plane run on would take: the next face may bound the
                    // moved one there, as the roof past a ridge does the wall that comes out under it.
                    return Ok(Some(self.ends_on_the_next(done, went, meter)?));
                }
                Ok(stays.map(|stays| !stays))
            }
            (_, Takes::Own) => {
                let stays = same(self.at)?;
                if stays == Some(false) || same(self.clear)? == Some(true) {
                    return Ok(Some(false));
                }
                let zone = done.body.resolution().zone().mm();
                let Some(reach) = self.reach else {
                    return Ok(stays);
                };
                for f in went.pieces(self.end.face) {
                    meter.spend(1)?;
                    if let Some(f) = done.body.face(f)
                        && reach.passed(f, zone, meter)?
                    {
                        return Ok(Some(false));
                    }
                }
                Ok(stays)
            }
        }
    }
}

impl Passed {
    /// Whether the moved face has an edge with the face past the end in `done`.
    fn ends_on_the_next<K>(
        &self,
        done: &Done<K>,
        went: &Went<'_>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let mut next = BTreeSet::new();
        for &f in &self.past {
            meter.spend(1)?;
            next.extend(went.pieces(f));
        }
        for f in went.pieces(self.end.face) {
            for u in done.body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                meter.spend(1)?;
                if End::across(u.edge(), f).is_some_and(|g| next.contains(&g)) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

impl EndsPassed {
    /// Reads them on the operation's budget; nothing for [`PastEnd::AsBefore`]. The move is that of the `n` faces that `ask`
    /// gives with where each goes, asked for one after another as they are paid for.
    ///
    /// A request that is no move, with a face named twice or not of the body or a way that isn't finite, isn't read: the move
    /// has its own refusal for it, and no body is made in place of that one.
    ///
    /// # Errors
    ///
    /// [`LocalError::Stopped`]; the budget's exhaustion, of that kind.
    pub fn read(
        body: &Brep,
        (n, ask): (usize, impl Fn(usize) -> Option<(FaceId, Goes)>),
        past: PastEnd,
        cx: &mut Cx<'_>,
    ) -> Result<Self, LocalError> {
        let mut ends = Self {
            past,
            ..Self::default()
        };
        if past == PastEnd::AsBefore {
            return Ok(ends);
        }
        let found = ends.on_the_rest(0, cx, |_, meter| {
            let Asked { asks, picks, reads } = Asked::of(body, (n, ask), meter)?;
            let found = match reads {
                Reads::Still => Found::default(),
                Reads::Not => Found {
                    undecided: picks.clone(),
                    unread_at: picks,
                    ..Found::default()
                },
                Reads::Ends => read(body, (&asks, &picks), past, meter)?,
            };
            Ok((asks, found))
        });
        let (asks, found) = found.inspect_err(|_| cx.scratch.note_unreported(ends.work))?;
        if !found.places.is_empty() {
            ends.asks = asks;
        }
        ends.places = found.places;
        ends.beside = found.held;
        ends.apart = found.apart;
        ends.unread = found.undecided;
        ends.unread_at = found.unread_at;
        Ok(ends)
    }

    /// None, for a move of `faces` whose ends are not read. The report names them, but for [`PastEnd::AsBefore`].
    ///
    /// # Errors
    ///
    /// As [`EndsPassed::read`].
    pub fn not_read(
        body: &Brep,
        faces: &[FaceId],
        past: PastEnd,
        cx: &mut Cx<'_>,
    ) -> Result<Self, LocalError> {
        let ask = |i| faces.get(i).map(|&f| (f, Goes::Somewhere));
        Self::read(body, (faces.len(), ask), past, cx)
    }

    /// These for a move that is made in a way the reading does not know, with faces set aside first: where there is an end it is not
    /// decided, and nothing is stopped or refused for it. Where none was read, there is none.
    #[must_use]
    pub fn or_not_read(mut self) -> Self {
        for p in std::mem::take(&mut self.places) {
            self.unread_at.insert(p.end.face);
            self.unread.insert(p.end.beside);
        }
        self.unread.append(&mut self.beside);
        self.apart = false;
        self.asks.clear();
        self
    }

    /// Runs `f` on what the reading and all since, and `more`, leave of the operation's budget. What it spends is charged and
    /// kept to be told.
    fn on_the_rest<T>(
        &mut self,
        more: u64,
        cx: &mut Cx<'_>,
        f: impl FnOnce(&Self, &mut Meter<'_>) -> Result<T, LocalError>,
    ) -> Result<T, LocalError> {
        let mut budget = cx.budget();
        budget.record(self.work.saturating_add(more));
        let before = budget.used();
        let mut meter = Meter::new(&mut budget, cx.stop);
        #[cfg(test)]
        {
            meter.stop_after = self.stop_after;
        }
        let made = f(self, &mut meter);
        let spent = budget.used() - before;
        cx.scratch.note_charged(spent);
        self.work = self.work.saturating_add(spent);
        made
    }

    /// Makes a move on what the reading and all since leave of the operation's budget. Every unit of its work is charged,
    /// noted by its steps or not.
    fn made_on_the_rest<T>(&self, cx: &mut Cx<'_>, make: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        if self.work == 0 {
            return make(cx);
        }
        let mut budget = cx.budget();
        budget.record(self.work);
        cx.metered(&mut budget, make)
    }

    /// Adds the work of a move that isn't kept, `noted` of it charged by its steps.
    fn unkept(&mut self, work: u64, noted: u64, cx: &mut Cx<'_>) {
        cx.scratch.note_charged(work.saturating_sub(noted));
        self.work = self.work.saturating_add(work);
    }

    /// Adds the work of a move that failed or was not made, since the scratch read `charged` and `unreported`: it has no
    /// report to tell it. A search on a budget of its own tells there what it charged nowhere, so the charge is made up to it.
    fn failed(&mut self, (charged, unreported): (u64, u64), cx: &mut Cx<'_>) {
        let told = cx.scratch.take_unreported(unreported);
        let noted = cx.scratch.charged().saturating_sub(charged);
        cx.scratch.note_charged(told.saturating_sub(noted));
        self.work = self.work.saturating_add(told.max(noted));
    }

    /// The faces beside the moved ones that end on the way and are run on, with each piece of theirs at the moved face.
    #[must_use]
    pub const fn beside(&self) -> &BTreeSet<FaceId> {
        &self.beside
    }

    /// The move asked.
    #[must_use]
    pub fn asks(&self) -> &[(FaceId, Goes)] {
        &self.asks
    }

    /// Whether a move that `e` refused may still be made by the spaces swept, and the faces it names past an end
    /// ([`MoveRefusal::PassesEnd`]).
    #[must_use]
    pub fn open(e: &LocalError) -> Option<Vec<FaceId>> {
        if let LocalError::Refused(crate::LocalRefusal::Move(MoveRefusal::PassesEnd { faces })) = e
        {
            return Some(faces.clone());
        }
        // What is wrong with the request itself, no other construction cures.
        if let LocalError::Refused(
            crate::LocalRefusal::NoFaces
            | crate::LocalRefusal::NoFace(_)
            | crate::LocalRefusal::OtherDocument
            | crate::LocalRefusal::Replace(crate::ReplaceRefusal::Repeated { .. })
            | crate::LocalRefusal::Move(MoveRefusal::NotFinite),
        ) = e
        {
            return None;
        }
        matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported).then(Vec::new)
    }

    /// Whether `faces`, named past an end, are of more than one moved plane, or of more than one beside those: the planes run
    /// on there round the part. Where a line is drawn on a moved face, pieces of one plane are one and a neighbour that is run on
    /// is none; elsewhere every face named counts.
    fn round_two(
        &mut self,
        body: &Brep,
        faces: &[FaceId],
        cx: &mut Cx<'_>,
    ) -> Result<bool, LocalError> {
        let zone = body.resolution().zone().mm();
        self.on_the_rest(0, cx, |ends, meter| {
            if faces.len() < 2 {
                return Ok(false);
            }
            let mut drawn = false;
            let mut asked: Vec<Flat> = Vec::new();
            for (f, _) in &ends.asks {
                meter.spend(1 + asked.len())?;
                let flat = body.face(*f).map(|f| meter.flat(f)).transpose()?.flatten();
                if let Some((at, out, _)) = flat {
                    drawn |= asked.iter().any(|&q| one_plane((at, out), q, zone));
                    asked.push((at, out));
                }
            }
            if !drawn {
                return Ok(true);
            }
            // The planes of the moved ones and of the others, and how many are not flat.
            let mut seen: [(Vec<Flat>, usize); 2] = Default::default();
            for &f in faces {
                let [moved, others] = &mut seen;
                meter.spend(1 + ends.asks.len() + moved.0.len() + others.0.len())?;
                if ends.beside.contains(&f) {
                    continue;
                }
                let moves = ends.asks.iter().any(|a| a.0 == f);
                let (planes, curved) = if moves { moved } else { others };
                let flat = body.face(f).map(|f| meter.flat(f)).transpose()?.flatten();
                match flat.map(|(at, out, _)| (at, out)) {
                    Some(p) if planes.iter().any(|&q| one_plane(p, q, zone)) => {}
                    Some(p) => planes.push(p),
                    None => *curved += 1,
                }
            }
            Ok(seen
                .iter()
                .any(|(planes, curved)| planes.len() + curved > 1))
        })
    }

    /// Whether a moved plane comes to an edge at which a face beside it ends as near as the resolution, short of it or past
    /// it, and not onto it. To stop somewhere would leave a wall there that is thinner than a body has, and the next move goes
    /// wrong by it. A move that was refused stays refused there.
    fn a_hair_off(&mut self, body: &Brep, cx: &mut Cx<'_>) -> Result<bool, LocalError> {
        // Allowing for the rounding of the places.
        let zone = body.resolution().zone().mm() * (1. + 1e-8);
        self.on_the_rest(0, cx, |ends, meter| {
            // The edges of one that moves too don't stay where they are.
            meter.spend(ends.asks.len())?;
            let moving: BTreeSet<FaceId> = ends.asks.iter().map(|a| a.0).collect();
            for (id, goes) in &ends.asks {
                meter.spend(1)?;
                let Some(face) = body.face(*id) else { continue };
                let Some((at, out, _)) = meter.flat(face)? else {
                    continue;
                };
                let Some(to) = goes.plane((at, out)) else {
                    continue;
                };
                let way = if (to.0 - at).dot(out) < 0. { -1. } else { 1. };
                let mut beside = BTreeSet::new();
                for u in face.uses() {
                    meter.spend(1)?;
                    beside.extend(End::across(u.edge(), *id).filter(|f| !moving.contains(f)));
                }
                for f in beside.iter().filter_map(|&f| body.face(f)) {
                    for u in f.uses() {
                        meter.spend(1)?;
                        // How far the plane goes past each end of the edge.
                        let [a, b] =
                            [u.start(), u.end()].map(|v| (to.0 - v.point()).dot(to.1) * way);
                        let (far, near) = (a.max(b), a.abs().min(b.abs()));
                        let onto = a.abs().max(b.abs()) <= zone * 1e-3;
                        if straight(u.edge()) && far <= zone && near <= zone && !onto {
                            return Ok(true);
                        }
                    }
                }
            }
            Ok(false)
        })
    }

    /// The first place at which `done` surely did not go the way chosen. Where there is none, those at which it isn't told are kept for
    /// [`EndsPassed::said`]: no word on what stays, and the end is not decided.
    fn missed<K>(&mut self, done: &Done<K>, cx: &mut Cx<'_>) -> Result<Option<usize>, LocalError> {
        self.on_the_rest(done.report.work, cx, |ends, meter| {
            let went = Went::of(&done.changes.faces, meter)?;
            let mut unsure = Vec::new();
            for (i, p) in ends.places.iter().enumerate() {
                match p.kept(done, (ends.past, &went), meter)? {
                    Some(true) => {}
                    Some(false) => return Ok((Some(i), unsure)),
                    None => unsure.push(i),
                }
            }
            Ok((None, unsure))
        })
        .map(|(missed, unsure)| {
            self.unsure = unsure;
            missed
        })
    }

    /// Whether a moved face is left in `done`.
    fn stands<K>(&mut self, done: &Done<K>, cx: &mut Cx<'_>) -> Result<bool, LocalError> {
        self.on_the_rest(done.report.work, cx, |ends, meter| {
            let went = Went::of(&done.changes.faces, meter)?;
            for (f, _) in &ends.asks {
                for g in went.pieces(*f) {
                    meter.spend(1)?;
                    if done.body.face(g).is_some() {
                        return Ok(true);
                    }
                }
            }
            Ok(false)
        })
    }

    /// The move the way chosen. `make` makes it as it was made before there was a choice, and `open` tells of its error
    /// whether the other way is still open ([`EndsPassed::open`]).
    ///
    /// That one goes on to the next face at some places and stops at others, by the kind of the body. It is kept where it
    /// went the way chosen at each end. Elsewhere, for a move that stops, the spaces swept are bounded by the planes
    /// beside the moved faces instead. The one is never given for the other.
    ///
    /// perf: a move that stops where it went on before is made twice.
    ///
    /// # Errors
    ///
    /// [`MoveRefusal::PastFold`] where the way chosen is not built; [`LocalError::Stopped`]; the budget's exhaustion, of
    /// that kind.
    pub fn settle<K, E>(
        &mut self,
        body: &Brep,
        make: impl FnOnce(&mut Cx<'_>) -> Result<Done<K>, E>,
        open: impl Fn(&E) -> Option<Vec<FaceId>>,
        cx: &mut Cx<'_>,
    ) -> Result<Result<Done<K>, E>, LocalError> {
        let settled = self.settled(body, make, open, cx);
        if !matches!(settled, Ok(Ok(_))) {
            cx.scratch.note_unreported(std::mem::take(&mut self.work));
        }
        settled
    }

    fn settled<K, E>(
        &mut self,
        body: &Brep,
        make: impl FnOnce(&mut Cx<'_>) -> Result<Done<K>, E>,
        open: impl Fn(&E) -> Option<Vec<FaceId>>,
        cx: &mut Cx<'_>,
    ) -> Result<Result<Done<K>, E>, LocalError> {
        let since = (cx.scratch.charged(), cx.scratch.unreported());
        let made = self.made_on_the_rest(cx, make);
        if self.places.is_empty() {
            return Ok(made);
        }
        let noted = cx.scratch.charged() - since.0;
        let missed = match &made {
            Ok(done) => match self.missed(done, cx) {
                Ok(None) => return Ok(made),
                Ok(Some(i)) => {
                    self.unkept(done.report.work, noted, cx);
                    Some(i)
                }
                Err(e) => {
                    self.unkept(done.report.work, noted, cx);
                    return Err(e);
                }
            },
            Err(e) => {
                // What it spent comes first: the looks and the move made in its place have what is left.
                self.failed(since, cx);
                let Some(faces) = open(e) else {
                    return Ok(made);
                };
                if self.round_two(body, &faces, cx)? || self.a_hair_off(body, cx)? {
                    return Ok(made);
                }
                None
            }
        };
        // The spaces swept are taken one face after another, so beside a neighbour that goes along with another moved face what comes out
        // would hang on the order of the faces.
        let own = self.places.iter().any(|p| p.takes == Takes::Own)
            && !self.places.iter().any(|p| p.takes == Takes::Along);
        let mut cause = None;
        if self.past == PastEnd::Stop && own && !self.apart {
            let since = (cx.scratch.charged(), cx.scratch.unreported());
            let stopped =
                self.made_on_the_rest(cx, |cx| crate::motion::stopped_at_ends(body, self, cx));
            let noted = cx.scratch.charged() - since.0;
            match stopped {
                Ok(None) => self.failed(since, cx),
                Ok(Some(done)) => {
                    // A face that went out through all of the part stands nowhere: that is refused as it was.
                    let right = match self.missed(&done, cx) {
                        Ok(None) if made.is_err() => self.stands(&done, cx),
                        Ok(missed) => Ok(missed.is_none()),
                        Err(e) => Err(e),
                    };
                    let right = match right {
                        Ok(right) => right,
                        Err(e) => {
                            self.unkept(done.report.work, noted, cx);
                            return Err(e);
                        }
                    };
                    if right {
                        cx.scratch
                            .note_charged(done.report.work.saturating_sub(noted));
                        return Ok(Ok(done.kind()));
                    }
                    self.unkept(done.report.work, noted, cx);
                }
                Err(e) => {
                    self.failed(since, cx);
                    // Where the spaces swept come to a defect the way chosen is not built: the end's refusal says so, or the move's own.
                    let other = matches!(
                        e.kind(),
                        ErrorKind::Refused | ErrorKind::Unsupported | ErrorKind::Defect
                    );
                    if !other {
                        return Err(e);
                    }
                    cause = (e.kind() == ErrorKind::Defect).then(|| Box::new(e));
                }
            }
        }
        let at = match missed {
            Some(i) => self.places.get(i),
            // To cut through is what that move does, so its refusal is the end's.
            None if self.past == PastEnd::CutThrough => {
                self.places.iter().find(|p| p.takes == Takes::Own)
            }
            None => None,
        };
        at.and_then(|p| p.refused(self.past, cause))
            .map_or(Ok(made), Err)
    }

    /// `done`, the move made, with what stays said where it stops, and the faces not read noted. Its work has that of the
    /// reading.
    ///
    /// One remnant has one word: where [`WarningKind::LeftStanding`] names a face of it, that is the word, and of two
    /// ends whose faces touch the first is said.
    #[must_use]
    pub fn said<K>(mut self, mut done: Done<K>) -> Done<K> {
        for i in std::mem::take(&mut self.unsure) {
            if let Some(p) = self.places.get_mut(i) {
                p.tells = false;
                self.unread_at.insert(p.end.face);
                self.unread.insert(p.end.beside);
            }
        }
        done.report = done.report.plus_work(self.work);
        done.report.unread = self.unread.into_iter().collect();
        let open = |&f: &FaceId| Warning {
            entity: Entity::Face(f),
            kind: WarningKind::EndNotDecided,
        };
        let done = with_warnings(done, self.unread_at.iter().map(open).collect());
        if self.past != PastEnd::Stop || self.places.is_empty() {
            return done;
        }
        let standing = |w: &Warning| match w.kind {
            WarningKind::LeftStanding { passed, .. } => Some(passed),
            _ => None,
        };
        let standing: BTreeSet<FaceId> = done.report.warnings.iter().filter_map(standing).collect();
        let mut known: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
        let mut new = Vec::new();
        for p in self.places.iter().filter(|p| p.tells) {
            let known = known.entry(p.end.face).or_default();
            if p.around.is_disjoint(&standing) && p.around.is_disjoint(known) {
                new.push(p.end.warning());
            }
            known.extend(&p.past);
        }
        with_warnings(done, new)
    }
}

#[cfg(test)]
mod tests;
