// Written for solidcorex. Apache-2.0.
//! The faces that a moved flat face runs on past (row `PF10599`, Brett's D188).
//!
//! A slope pushed up beside a step draws back along the step's wall. Where the wall ends, at a
//! corner with the step's top, the slope could go on over the top or stop flush with it. Nothing
//! in the body says which was meant. It goes on: it keeps meeting
//! its neighbours on their continued planes, and a lip stands out past the top. That is said
//! ([`WarningKind::EndRunsOn`]). So it is for the end of a chamfer or of a step pushed out past the
//! side of the block, and for each of them the other way about, as a pocket.
//!
//! **The face behind a corner.** The moved face, the end, draws back along some of its neighbours: the
//! concave ones going out, the convex ones going in. Such a neighbour is held. The others, the walls,
//! run on with the end. Where a held face and a wall share the edge that a corner of the end goes
//! along, that edge's far end is the corner passed, and the face across the next edge of both is
//! the one run on past. Where two held faces end at one corner, it is the face behind the two,
//! and each of them is read as the wall of the other,
//! whichever has the smaller id.
//!
//! **For the route** of a move into the stock ([`only_a_lip`]), read before anything is built. It counts
//! only where
//! - none of these faces was picked, and the whole end stood before its plane;
//! - its edge with the held face bends away from the end's way, so that there is open space (or, going
//!   in, stock) behind the corner. A face that looks back at the end is run into;
//! - that edge does not run level with the end. There the held face goes all at once and is used up;
//! - the end stops short of the far end of the held face, and of a second one that holds it there. Past it
//!   that face is used up too, and what lies behind is a second stop;
//! - it does not lie across the end's whole way, as the level over a riser does for a slope as wide as
//!   the riser. That is climbed, and only while the end is past it at some of its corners is it
//!   run on past.
//!
//! **For the warning**, read once at the public entry of an operation, whatever route built the body
//! ([`say_runs_on`]). The finished body tells, so it does not matter whether the end started short of
//! the corner, at it or past it:
//! - the face is the first one along a wall's outline that turns away, from the end over the held face and
//!   the faces that close the notch with it. A notch's end that leans two ways can leave by the notch's mouth
//!   without coming to the corner of its roof;
//! - the end goes past the corner before that face; or it leaves by the notch's mouth short of it. There a
//!   corner of the end goes along the wall's other edge at it and crosses the plane of that face, on the other
//!   side of the notch's corner than the face lies. A pocket's floor raised between walls of two slopes stands
//!   past the planes of the upper ones, and none of its corners has crossed them there. Nor does this count
//!   where that face lies across the end's whole way, so that the walls at both sides of the held face lead
//!   to it: a tread beside its riser, level or not, is climbing there. Where such a corner's way could not be read (a round wall, four
//!   faces at it) that is said ([`WarningKind::EndRunsOnUnread`]);
//! - it was not picked, and something of it and of a held face is still there;
//! - a corner of the moved face stands further past its plane than any did, and another before it. A lip
//!   that is only carried along is no further past; an end that is past it with all its corners has
//!   climbed the step, or has used the held face up.
//!
//! A hollow's floor past a part of its rim is told by itself, round walls or flat ([`stands_over`]).
//!
//! **For the refusal** ([`MoveRefusal::PassesEnd`], row PF11267), read at the same entries on the operation's
//! own budget: such a lip with nothing left of any of the held faces it followed is a second stop, as the end
//! of a notch moved out through its open mouth leaves a fin along the block's side. It is refused where the end
//! also stands past another face that looks another way, whose corner it went past, with some of its corners or
//! with all. It is not where the end has a lip to be said as well, over whichever face.
//!
//! **With a wall used up**, the finished body is asked which old edges the end has gone round ([`gone_round`],
//! rows PF11338 and PF11339). Round the edge of a wall it runs on past one face, and that is said too. Round the
//! next edge of that face, past another, it is refused, and the three faces are named.
//! - An end past a notch in the bevel beside it (row PF11454) is asked neither: its move is a plain cut through
//!   the body and the bevel cut again, so that nothing of it can stand out past the notch. The move on the body with
//!   the bevel filled is asked instead, for all the end goes past besides ([`no_second_stop`]).
mod gone_round;
mod over_holes;
mod past_fold;
mod stands_over;

pub use past_fold::{Along, AlongBy, EndPassed, EndsPassed, MoveReach, move_reach};

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, outward_normal_near};
use scx_brep::op::{Cx, Done, Warning, WarningKind};
use scx_brep::{
    Brep, Edge, EdgeShape, Entity, EntityChanges, Face, FaceId, FaceSide, Origin, Use, Vertex,
    VertexId,
};
use scx_curve::CurveError;
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{LocalDefect, LocalError};
use crate::left_standing::Goes;
use crate::motion::MoveRefusal;
use gone_round::Sweep;

/// What the reading for the warning may spend: a slope over a level takes some hundred units.
const GRANT: u64 = 20_000;

/// What a search may still spend, and the stop it polls.
#[derive(Debug)]
pub struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The work after which it finds the stop set.
    #[cfg(test)]
    pub(crate) stop_after: Option<u64>,
}

impl<'a> Meter<'a> {
    /// A search on `budget`.
    pub const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            #[cfg(test)]
            stop_after: None,
        }
    }

    /// Pays for `items` more, before they are read.
    ///
    /// # Errors
    ///
    /// [`LocalError::Stopped`]; the budget's exhaustion, of that kind.
    pub fn spend(&mut self, items: usize) -> Result<(), LocalError> {
        self.pay(items as u64)
    }

    /// [`Meter::spend`] of `units` counted already.
    pub(crate) fn pay(&mut self, units: u64) -> Result<(), LocalError> {
        #[cfg(test)]
        if self.stop_after.is_some_and(|k| self.budget.used() >= k) {
            self.stop.set();
        }
        self.stop.check().map_err(|_| LocalError::Stopped)?;
        self.budget
            .charge(units)
            .map_err(|e| CurveError::Exhausted(e).into())
    }

    /// The work paid for so far.
    pub(crate) const fn used(&self) -> u64 {
        self.budget.used()
    }

    /// The budget and the stop, for a search that pays and polls for itself.
    pub(crate) const fn parts(&mut self) -> (&mut Budget, &Stop) {
        (self.budget, self.stop)
    }

    /// The outward plane of `f` and how far it runs on past its net, each part of it paid for before it is read
    /// ([`Face::outward_flat_by`]), and one unit for the ask. A halt is an error, and no word on the face.
    ///
    /// # Errors
    ///
    /// [`LocalError::Stopped`]; the budget's exhaustion, of that kind.
    pub fn flat(&mut self, f: Face<'_>) -> Result<Option<(Point3, Vec3, f64)>, LocalError> {
        self.spend(1)?;
        f.outward_flat_by(|n| self.pay(n))
    }

    /// Runs `walk`, which pays and polls for itself, on what is left.
    ///
    /// # Errors
    ///
    /// [`LocalError::Stopped`]; the budget's exhaustion; the walk's own.
    pub fn walk<T>(
        &mut self,
        walk: impl FnOnce(&mut Budget, &Stop) -> Result<T, CurveError>,
    ) -> Result<T, LocalError> {
        self.stop.check().map_err(|_| LocalError::Stopped)?;
        Ok(walk(self.budget, self.stop)?)
    }

    /// The normal out of the material of `f` at the place on its surface nearest to `p`; none where it has none, or
    /// the query is refused there.
    ///
    /// # Errors
    ///
    /// [`LocalError::Stopped`]; the budget's exhaustion, of that kind.
    pub fn normal(
        &mut self,
        body: &Brep,
        f: FaceId,
        p: Point3,
    ) -> Result<Option<Vec3>, LocalError> {
        self.spend(1)?;
        match outward_normal_near(body, f, p, self.budget, self.stop) {
            Ok(n) => Ok(n),
            Err(BodyqError::Refused(_)) => Ok(None),
            Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
            Err(e) => Err(LocalDefect::Query(e).into()),
        }
    }
}

/// Says on `made` each face of `body` that a flat face of `asks` ran on past
/// ([`WarningKind::EndRunsOn`]), for the public entry of an operation, and refuses `made` where
/// one ran on past a second stop ([`refuse_spent`]).
///
/// The refusal is part of the operation: it is read on what the settings' budget has left after the
/// work of `made`, and its work is reported. The reading for the warning has a small grant of its
/// own, which is not part of the work reported. Where that is spent, what was found before is said
/// all the same, and the face it had come to is named ([`WarningKind::EndRunsOnUnread`]).
///
/// # Errors
///
/// [`MoveRefusal::PassesEnd`] naming a face that ran on so with nothing left of the walls it stood
/// along (row PF11267); [`LocalError::Stopped`]; the budget's exhaustion, of that kind.
pub fn say_runs_on<K>(
    mut made: Done<K>,
    body: &Brep,
    asks: &[(FaceId, Goes)],
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let mut budget = cx.budget();
    budget.record(made.report.work);
    let (before, noted) = (budget.used(), cx.scratch.charged());
    let (proofs, stop) = (cx.settings.proofs, cx.stop);
    let mut plain =
        |meter: &mut Meter<'_>| crate::notched_bevel::plain_cuts(body, asks, meter.budget, cx);
    let read = refuse_spent(
        &made,
        body,
        asks,
        (proofs, &mut plain),
        &mut Meter::new(&mut budget, stop),
    );
    let work = budget.used() - before;
    // The look for the plain cuts has noted its own.
    let noted = cx.scratch.charged() - noted;
    cx.scratch.note_charged(work.saturating_sub(noted));
    let round = read?;
    made.report = made.report.plus_work(work);
    let made = say_within(made, body, asks, GRANT, cx.stop)?;
    Ok(with_warnings(made, round))
}

/// `made`, a step's move of flat faces of `body` that no caller asks on that body, refused past a second stop
/// ([`refuse_spent`]) and with the faces said that an end with a wall used up ran on past. Its work is paid out
/// of `budget`, and in the report.
///
/// # Errors
///
/// As [`say_runs_on`].
pub(crate) fn no_second_stop<K>(
    mut made: Done<K>,
    body: &Brep,
    asks: &[(FaceId, Goes)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let before = budget.used();
    let read = refuse_spent(
        &made,
        body,
        asks,
        (cx.settings.proofs, &mut |_| Ok(BTreeSet::new())),
        &mut Meter::new(budget, cx.stop),
    );
    let work = budget.used() - before;
    cx.scratch.note_charged(work);
    let round = read?;
    made.report = made.report.plus_work(work);
    Ok(with_warnings(made, round))
}

/// `made` with those of `new` that it does not say yet. That a face stopped at an end and what stays past it is on a face
/// (`StoppedAtEnd`) also says that it ran on past that one, so `EndRunsOn` does not say it again.
fn with_warnings<K>(mut made: Done<K>, mut new: Vec<Warning>) -> Done<K> {
    let known: BTreeSet<Warning> = made.report.warnings.iter().copied().collect();
    let stopped = |w: &Warning| match w.kind {
        WarningKind::StoppedAtEnd { past, .. } => Some((w.entity, past)),
        _ => None,
    };
    let stopped: BTreeSet<_> = known.iter().filter_map(stopped).collect();
    let again = |w: &Warning| match w.kind {
        WarningKind::EndRunsOn { beside } => stopped.contains(&(w.entity, beside)),
        _ => false,
    };
    new.retain(|w| !known.contains(w) && !again(w));
    if !new.is_empty() {
        made.report.warnings.extend(new);
        made.report.warnings.sort();
    }
    made
}

/// Reads the ends that are plain cuts through the body.
type PlainCuts<'a> = &'a mut dyn FnMut(&mut Meter<'_>) -> Result<BTreeSet<FaceId>, LocalError>;

/// Refuses `made` where a flat face of `asks` stands in it past a second stop: past a face with
/// nothing left of any wall it followed there, by a lip, and past another face that looks another way,
/// over which it may stand whole. A lip over any face with some of its wall left, or a picked wall, keeps
/// the end: it is said, and not refused. Out through the mouth of its notch alone the end stands over
/// it as it is, and a floor raised over flats that look one way has climbed them.
///
/// Refuses it where the floor of a hollow stands out past the plane of a flat wall that it has used up
/// ([`MoveRefusal::PastRim`], row PF12012).
///
/// Refuses it too where the end has gone round a second edge ([`gone_round`]). Neither is asked of an end that
/// `plain` says is a plain cut through the body. Gives the warnings for each face
/// that one with a wall used up runs on past.
fn refuse_spent<K>(
    made: &Done<K>,
    body: &Brep,
    asks: &[(FaceId, Goes)],
    (proofs, plain): (Proofs, PlainCuts<'_>),
    meter: &mut Meter<'_>,
) -> Result<Vec<Warning>, LocalError> {
    // The entries ask for each face once. With every face asked for there is no wall to run past.
    if asks.len() >= body.faces().len() {
        return Ok(Vec::new());
    }
    let zone = body.resolution().zone().mm();
    let (mut picks, mut went) = (None, None);
    let mut cuts: Option<BTreeSet<FaceId>> = None;
    let mut said = Vec::new();
    for (id, goes) in asks {
        // perf: the face's own surface, no outline and no net: a face that stays, turns or is not flat costs no work.
        meter.spend(0)?;
        if !body
            .face(*id)
            .is_some_and(|f| goes.may_travel(f, 2. * zone))
        {
            continue;
        }
        let Some(mut end) = End::of(body, *id, goes, meter)? else {
            continue;
        };
        let picks = match &picks {
            Some(p) => p,
            None => &*picks.insert(picked(asks, meter)?),
        };
        // perf: the edges of the end and the outlines of the walls it draws back along. Only where one is used
        // up is the rest read.
        if !end.uses_up_a_wall(picks, meter)? {
            continue;
        }
        let cuts = match &cuts {
            Some(c) => c,
            None => &*cuts.insert(plain(meter)?),
        };
        if cuts.contains(id) {
            continue;
        }
        let gone = end.walls_gone(made, &mut went, meter)?;
        if !gone.is_empty() {
            let mut over = None;
            end.stands_over(picks, made, &mut went, Some(&gone), meter, |rim| {
                over = over.or(rim);
            })?;
            if let Some(rim) = over {
                let faces = vec![*id];
                return Err(MoveRefusal::PastRim { faces, rim }.into());
            }
        }
        let (mut spent, mut left) = (Vec::new(), false);
        let out = end.passed(picks, made, &mut went, meter, |post, told| match told {
            Told::Yes => left = true,
            Told::Spent => spent.push(post),
            Told::Unread | Told::No => {}
        })?;
        if left {
            continue;
        }
        let read = match &went {
            Some(w) => w,
            None => &*went.insert(Went::of(&made.changes.faces, meter)?),
        };
        let mut others = Vec::new();
        for (x, to) in asks.iter().filter(|x| x.0 != *id) {
            meter.spend(1)?;
            // A flat face that stays passes nothing. Of a round one it is not read how far it goes.
            let stays = |f: Face<'_>| {
                matches!(f.surface(), scx_surface::Surface::Plane(_))
                    && !to.may_travel(f, 2. * zone)
            };
            if !body.face(*x).is_none_or(stays) {
                let of = End::of(body, *x, to, meter)?;
                others.push(of.map_or(Sweep::Any, |o| Sweep::Flat(*x, o.at, o.ahead, o.travel)));
            }
        }
        let round = end.gone_round(picks, &made.body, read, &others, proofs, meter)?;
        if let Some([first, second]) = round.second {
            let faces = vec![*id, first, second];
            return Err(MoveRefusal::PassesEnd { faces }.into());
        }
        let past = round.first.iter();
        let kinds = past.map(|&beside| WarningKind::EndRunsOn { beside });
        let unread = round.unread.then_some(WarningKind::EndRunsOnUnread);
        said.extend(kinds.chain(unread).map(|kind| Warning {
            entity: Entity::Face(*id),
            kind,
        }));
        let mut ways = Vec::new();
        for post in spent {
            ways.extend(end.flat(post, meter)?.map(|x| x.1));
        }
        if two_ways(&ways, &out, meter)? {
            return Err(MoveRefusal::PassesEnd { faces: vec![*id] }.into());
        }
    }
    Ok(said)
}

/// Whether one of `a` and one of `b` look different ways.
fn two_ways(a: &[Vec3], b: &[Vec3], meter: &mut Meter<'_>) -> Result<bool, LocalError> {
    for &m in a {
        for &n in b {
            meter.spend(1)?;
            if m.dot(n) <= 0. || m.cross(n).length() > EFF_ZERO_RAD {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

fn say_within<K>(
    made: Done<K>,
    body: &Brep,
    asks: &[(FaceId, Goes)],
    grant: u64,
    stop: &Stop,
) -> Result<Done<K>, LocalError> {
    let mut budget = Budget::new(grant);
    let mut meter = Meter::new(&mut budget, stop);
    let (mut said, mut unread) = (BTreeSet::new(), BTreeSet::new());
    // perf: the corners of each picked flat face, and of what it became where one may be passed.
    match passed_by(body, asks, &made, &mut said, &mut unread, &mut meter) {
        Ok(()) => {}
        Err((_, LocalError::Stopped)) => return Err(LocalError::Stopped),
        Err((at, _)) => {
            unread.insert(at);
        }
    }
    let warn = |end: FaceId, kind| Warning {
        entity: Entity::Face(end),
        kind,
    };
    let new = said
        .into_iter()
        .map(|(end, beside)| warn(end, WarningKind::EndRunsOn { beside }))
        .chain(
            unread
                .into_iter()
                .map(|at| warn(at, WarningKind::EndRunsOnUnread)),
        );
    let new = new.collect();
    Ok(with_warnings(made, new))
}

/// Puts in `said` each moved face with each face it ran on past, and in `unread` one of which that could not
/// be told. An error names the face it had come to.
fn passed_by<K>(
    body: &Brep,
    asks: &[(FaceId, Goes)],
    made: &Done<K>,
    said: &mut BTreeSet<(FaceId, FaceId)>,
    unread: &mut BTreeSet<FaceId>,
    meter: &mut Meter<'_>,
) -> Result<(), (FaceId, LocalError)> {
    let Some(first) = asks.first() else {
        return Ok(());
    };
    let picks = picked(asks, meter).map_err(|e| (first.0, e))?;
    let mut went = None;
    for (id, goes) in asks {
        let mut one = || -> Result<(), LocalError> {
            let Some(mut end) = End::of(body, *id, goes, meter)? else {
                return Ok(());
            };
            end.passed(&picks, made, &mut went, meter, |post, told| match told {
                Told::Yes => {
                    said.insert((*id, post));
                }
                Told::Unread => {
                    unread.insert(*id);
                }
                // [`refuse_spent`] has it.
                Told::Spent | Told::No => {}
            })?;
            end.stands_over(&picks, made, &mut went, None, meter, |rim| {
                if let Some(rim) = rim {
                    said.insert((*id, rim));
                } else {
                    unread.insert(*id);
                }
            })
        };
        one().map_err(|e| (*id, e))?;
    }
    Ok(())
}

/// Whether one of the flat faces of `asks` goes past a corner of a face beside it, and a lip is its only
/// way on (module docs): the wall's edge with the face behind runs level with the end, which so never
/// meets it, and the corner is the only one of the held face that the end passes. Where that edge
/// leans to the end, as at a corner of four sloping faces, the end can go on in other ways too.
/// Read off `body` as it stands.
///
/// # Errors
///
/// [`LocalError::Stopped`]; the budget's exhaustion, of that kind.
pub fn only_a_lip(
    body: &Brep,
    asks: &[(FaceId, Goes)],
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let picks = picked(asks, meter)?;
    for (id, goes) in asks {
        if let Some(mut end) = End::of(body, *id, goes, meter)?
            && end.has_only_a_lip(&picks, meter)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

fn picked(asks: &[(FaceId, Goes)], meter: &mut Meter<'_>) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut picks = BTreeSet::new();
    for (id, _) in asks {
        meter.spend(1)?;
        picks.insert(*id);
    }
    Ok(picks)
}

/// What became of each face of the body given, read once off the edit's lists
/// ([`EntityChanges::kept`] walks them whole for each face asked).
struct Went<'a> {
    changes: &'a EntityChanges<FaceId>,
    absorbed: BTreeSet<FaceId>,
    into: BTreeMap<FaceId, BTreeSet<FaceId>>,
    /// [`Went::sources`], once asked for.
    sources: Option<Sources>,
}

/// Where the faces of the finished body come from.
#[derive(Default)]
struct Sources {
    /// The faces of the body given that each is, or is a piece of, in that body's order.
    from: BTreeMap<FaceId, Vec<FaceId>>,
    /// Those that a face picked became.
    moved: BTreeSet<FaceId>,
}

impl<'a> Went<'a> {
    fn of(changes: &'a EntityChanges<FaceId>, meter: &mut Meter<'_>) -> Result<Self, LocalError> {
        let mut absorbed = BTreeSet::new();
        let mut into: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
        for m in &changes.merged {
            meter.spend(1)?;
            for &gone in &m.absorbed {
                meter.spend(1)?;
                absorbed.insert(gone);
                into.entry(gone).or_default().insert(m.survivor);
            }
            for from in &m.taken {
                meter.spend(1)?;
                if let Origin::Face(f) = from {
                    into.entry(*f).or_default().insert(m.survivor);
                }
            }
        }
        for (new, origins) in &changes.created {
            for from in origins {
                meter.spend(1)?;
                if let Origin::Face(f) = from {
                    into.entry(*f).or_default().insert(*new);
                }
            }
        }
        for s in &changes.split {
            for &piece in &s.pieces {
                meter.spend(1)?;
                into.entry(s.from).or_default().insert(piece);
            }
        }
        Ok(Self {
            changes,
            absorbed,
            into,
            sources: None,
        })
    }

    /// Where each face of the finished body comes from, with the faces `picks` of `body` moved. Read once for all the
    /// ends of a call.
    fn sources(
        &mut self,
        body: &Brep,
        picks: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<&Sources, LocalError> {
        if self.sources.is_none() {
            let mut all = Sources::default();
            for f in body.faces() {
                meter.spend(1)?;
                for piece in self.pieces(f.id()) {
                    meter.spend(1)?;
                    all.from.entry(piece).or_default().push(f.id());
                    if picks.contains(&f.id()) {
                        all.moved.insert(piece);
                    }
                }
            }
            self.sources = Some(all);
        }
        Ok(self.sources.get_or_insert_default())
    }

    fn pieces(&self, id: FaceId) -> impl Iterator<Item = FaceId> {
        let live = !self.absorbed.contains(&id) && self.changes.removed.binary_search(&id).is_err();
        let into = self.into.get(&id);
        let own = live && into.is_none_or(|i| !i.contains(&id));
        own.then_some(id)
            .into_iter()
            .chain(into.into_iter().flatten().copied())
    }
}

/// The face behind a corner of an end, for the route.
struct Behind {
    held: FaceId,
    /// The wall, where it holds the end too.
    other: Option<FaceId>,
    post: FaceId,
    /// The corner.
    corner: VertexId,
    at: Point3,
    /// Whether it lies across the end's whole way.
    across: bool,
    /// Whether its edge with the wall runs level with the end.
    lip: bool,
}

/// How the end may come to a face behind a corner.
#[derive(Default)]
struct Beyond {
    /// The held faces it follows on.
    held: BTreeSet<FaceId>,
    /// Whether the end goes past the corner before it.
    passed: bool,
    /// Where the end may leave short of that corner.
    mouths: Vec<Mouth>,
}

/// The mouth of a notch in a wall, short of the corner where the face behind begins.
#[derive(Clone, Copy)]
struct Mouth {
    beside: Beside,
    corner: Point3,
    /// The way the face behind runs from the corner along the wall.
    away: Vec3,
}

/// A corner of the end on a held face. All of the end's edges with that face lie on the line of their two
/// planes, however many there are.
#[derive(Clone, Copy)]
struct Contact {
    /// How far along that line.
    at: f64,
    /// Whether the end goes on up the line from there.
    up: bool,
}

/// How far apart along the line of [`Contact`] the end comes to one face behind the corners of a held
/// face.
#[derive(Clone, Copy)]
struct Reached {
    /// The first corner that the end goes on up from, and the last that it goes on down from.
    first: f64,
    last: f64,
}

impl Default for Reached {
    fn default() -> Self {
        Self {
            first: f64::INFINITY,
            last: f64::NEG_INFINITY,
        }
    }
}

/// Whether the face behind `post`, come to from `c`, or one of `known` that `level` finds level with it is come to
/// from the other side further on. Each of them is asked against `post` itself: two that are level with it need not be
/// level with each other.
fn lies_wide<K: Copy>(
    post: K,
    c: Contact,
    known: &BTreeMap<K, Reached>,
    zone: f64,
    mut level: impl FnMut(K, K) -> Result<bool, LocalError>,
) -> Result<bool, LocalError> {
    for (&other, r) in known {
        if r.beyond(c, zone) && level(other, post)? {
            return Ok(true);
        }
    }
    Ok(false)
}

impl Reached {
    fn note(&mut self, c: Contact) {
        if c.up {
            self.first = self.first.min(c.at);
        } else {
            self.last = self.last.max(c.at);
        }
    }

    /// Whether the end comes to it from the other side too, further on the way that it goes from `c`:
    /// then it lies across the end's way between the two.
    fn beyond(&self, c: Contact, zone: f64) -> bool {
        if c.up {
            self.last > c.at + zone
        } else {
            self.first < c.at - zone
        }
    }
}

/// What the reading tells of an end and a face behind a corner.
#[derive(Clone, Copy)]
enum Told {
    Yes,
    No,
    /// The finished body has the end past the face, and how it came there could not be read.
    Unread,
    /// It ran on past the face, and nothing is left of the faces it stood along.
    Spent,
}

/// A held face and another neighbour of the end, at the corner `from` of the end.
#[derive(Clone, Copy)]
struct Beside {
    held: FaceId,
    wall: FaceId,
    from: VertexId,
}

/// The next corner of a wall's outline: where the edge `next` of the wall with the face `post` meets the
/// edge `over` of `post` with the face before it.
struct Turn<'a> {
    over: Edge<'a>,
    next: Edge<'a>,
    post: FaceId,
}

/// A flat face on its way.
struct End<'a> {
    body: &'a Brep,
    face: Face<'a>,
    at: Point3,
    /// 1 where the end goes out of the material, -1 into it.
    way: f64,
    /// Its normal along the way it goes.
    ahead: Vec3,
    /// How far it goes along `ahead`.
    travel: f64,
    zone: f64,
    /// [`End::side`] and the outward planes of the faces asked for.
    sides: BTreeMap<FaceId, Option<f64>>,
    flats: BTreeMap<FaceId, Option<(Point3, Vec3)>>,
    /// [`End::neighbours`], once asked for.
    around: BTreeSet<FaceId>,
}

impl<'a> End<'a> {
    fn of(
        body: &'a Brep,
        id: FaceId,
        goes: &Goes,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Self>, LocalError> {
        let zone = body.resolution().zone().mm();
        let mut flats = BTreeMap::new();
        let (Some(face), Some((at, out))) = (body.face(id), flat(body, id, &mut flats, meter)?)
        else {
            return Ok(None);
        };
        let far = goes.travel(at, out).filter(|d| d.abs() > 2. * zone);
        Ok(far.map(|d| Self {
            body,
            face,
            at,
            way: d.signum(),
            ahead: out * d.signum(),
            travel: d.abs(),
            zone,
            sides: BTreeMap::new(),
            flats,
            around: BTreeSet::new(),
        }))
    }

    fn flat(
        &mut self,
        f: FaceId,
        meter: &mut Meter<'_>,
    ) -> Result<Option<(Point3, Vec3)>, LocalError> {
        flat(self.body, f, &mut self.flats, meter)
    }

    /// How far `p` stands ahead of the end.
    fn before(&self, p: Point3) -> f64 {
        (p - self.at).dot(self.ahead)
    }

    /// The other faces at the corner `v` of the end, across the edges it has there.
    fn near(
        &self,
        star: &[Edge<'a>],
        picks: Option<&BTreeSet<FaceId>>,
        meter: &mut Meter<'_>,
    ) -> Result<Vec<FaceId>, LocalError> {
        let id = self.face.id();
        let mut near = BTreeSet::new();
        for e in star.iter().filter(|e| on(**e, id)) {
            for f in e.fins().map(|x| x.face).filter(|&f| f != id) {
                meter.spend(1)?;
                if picks.is_some_and(|p| p.contains(&f)) {
                    return Ok(Vec::new());
                }
                near.insert(f);
            }
        }
        Ok(near.into_iter().collect())
    }

    /// Whether the edge between two faces bends away from the end's way, so that there is open space,
    /// or stock going in, behind it. `None` where it does not bend, or is not told.
    fn bends_away(
        &mut self,
        e: Edge<'a>,
        meter: &mut Meter<'_>,
    ) -> Result<Option<bool>, LocalError> {
        let mut fins = e.fins();
        let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
            return Ok(None);
        };
        let planes = (self.flat(a.face, meter)?, self.flat(b.face, meter)?);
        let convex = if let (Some((_, m)), Some((_, n))) = planes
            && straight(e)
            && let Some(face) = self.body.face(a.face)
        {
            // perf: by the edge's sense; the reading below finds the uses in the outlines of both faces.
            let front = if face.shell(FaceSide::Front).region().is_solid() {
                -m
            } else {
                m
            };
            let run = (e.end().point() - e.start().point()) * a.sense.sign();
            let up = front.cross(run).dot(n);
            if up.abs() <= EFF_ZERO_RAD * run.length() {
                return Ok(None);
            }
            up < 0.
        } else {
            for x in [a, b] {
                for _ in self.body.face(x.face).into_iter().flat_map(Face::uses) {
                    meter.spend(1)?;
                }
            }
            match scx_bodyq::convex_mid(self.body, e.id(), EFF_ZERO_RAD) {
                Ok(scx_bodyq::Convexity::Convex) => true,
                Ok(scx_bodyq::Convexity::Concave) => false,
                _ => return Ok(None),
            }
        };
        Ok(Some(convex == (self.way > 0.)))
    }

    /// Whether the end draws back along its neighbour `f`, read off their edge in `star`.
    fn holds(
        &mut self,
        f: FaceId,
        star: &[Edge<'a>],
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let id = self.face.id();
        let Some(e) = star.iter().copied().find(|&e| on(e, id) && on(e, f)) else {
            return Ok(false);
        };
        Ok(self.bends_away(e, meter)? == Some(false))
    }

    /// Where the edge between the faces of `pair` ends that the end goes along from `v`; `v` where they
    /// share none there (four faces at the corner). `None` where the end does not go along it.
    fn corner(
        &mut self,
        pair: Beside,
        v: Vertex<'a>,
        star: &[Edge<'a>],
        meter: &mut Meter<'_>,
    ) -> Result<Option<Vertex<'a>>, LocalError> {
        let shared = star
            .iter()
            .copied()
            .find(|&e| on(e, pair.held) && on(e, pair.wall));
        let Some(e) = shared else {
            return Ok(Some(v));
        };
        // The edge of a round wall is no line.
        if !straight(e) && self.flat(pair.wall, meter)?.is_some() {
            return Ok(None);
        }
        // By its direction and not its length: an edge shorter than the resolution, as a
        // drag that stops beside a corner leaves it, ends too.
        let corner = across(e, v);
        let along = corner.point() - v.point();
        let goes = along.dot(self.ahead) > EFF_ZERO_RAD * along.length();
        Ok(goes.then_some(corner))
    }

    // ----- the route -----

    fn has_only_a_lip(
        &mut self,
        picks: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let found = self.behind(picks, meter)?;
        let passed = |b: &Behind| self.before(b.at) < self.travel - self.zone;
        for b in found.iter().filter(|b| b.lip && passed(b)) {
            let mut climbed = b.across;
            if b.across {
                for c in &found {
                    meter.spend(1)?;
                    climbed &= c.post != b.post || passed(c);
                }
            }
            if climbed {
                continue;
            }
            let mut lip = self.left_but(b.held, Some(b.corner), meter)?;
            if let Some(other) = b.other {
                lip = lip && self.left_but(other, None, meter)?;
            }
            if lip {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether something of the face `held` is left ahead of the end where it goes, for it to run on along.
    /// With a `corner`, whether that is the only one of the face that the end passes, too.
    fn left_but(
        &self,
        held: FaceId,
        corner: Option<VertexId>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let mut left = false;
        for u in self.body.face(held).into_iter().flat_map(Face::uses) {
            meter.spend(1)?;
            let ahead = self.before(u.start().point());
            left |= ahead > self.travel + self.zone;
            match corner {
                None if left => return Ok(true),
                // The corners of the end itself lie on its plane.
                Some(c)
                    if u.start().id() != c
                        && ahead > self.zone
                        && ahead <= self.travel + self.zone =>
                {
                    return Ok(false);
                }
                _ => {}
            }
        }
        Ok(left)
    }

    /// The faces behind the corners of the end, with none of `picks` at the corner, the whole end before
    /// each.
    fn behind(
        &mut self,
        picks: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<Vec<Behind>, LocalError> {
        let mut out = Vec::new();
        for v in self.face.uses().map(Use::start) {
            meter.spend(1)?;
            let star = star(v, meter)?;
            let near = self.near(&star, Some(picks), meter)?;
            for &held in &near {
                if !self.holds(held, &star, meter)? {
                    continue;
                }
                // Of two held faces each is read as the wall of the other. Which edges are level tells
                // them apart, and not their ids.
                for &wall in near.iter().filter(|&&f| f != held) {
                    meter.spend(1)?;
                    let from = v.id();
                    let pair = Beside { held, wall, from };
                    if let Some(b) = self.past_corner(pair, v, &star, meter)?
                        && !picks.contains(&b.post)
                    {
                        out.push(b);
                    }
                }
            }
        }
        Ok(out)
    }

    fn past_corner(
        &mut self,
        pair: Beside,
        v: Vertex<'a>,
        near: &[Edge<'a>],
        meter: &mut Meter<'_>,
    ) -> Result<Option<Behind>, LocalError> {
        let Beside { held, wall, .. } = pair;
        let Some(corner) = self.corner(pair, v, near, meter)? else {
            return Ok(None);
        };
        let Some(turn) = turn(corner, held, wall, self.face.id(), meter)? else {
            return Ok(None);
        };
        let run = turn.over.end().point() - turn.over.start().point();
        let level = run.dot(self.ahead).abs() <= EFF_ZERO_RAD * run.length();
        if level || self.bends_away(turn.over, meter)? != Some(true) {
            return Ok(None);
        }
        // The whole end is on one side of each.
        let (Some(h), Some(w)) = (self.side(held, meter)?, self.side(wall, meter)?) else {
            return Ok(None);
        };
        if h * self.way > 0. || self.side(turn.post, meter)? != Some(self.way) {
            return Ok(None);
        }
        let run = across(turn.next, corner).point() - corner.point();
        Ok(Some(Behind {
            held,
            other: (w * self.way < 0.).then_some(wall),
            post: turn.post,
            corner: corner.id(),
            at: corner.point(),
            across: self.lies_across(pair, turn.post, meter)?,
            lip: straight(turn.next) && run.dot(self.ahead).abs() <= EFF_ZERO_RAD * run.length(),
        }))
    }

    /// Which side of its neighbour `wall` the corners of the end stand on: 1 under it, -1 over
    /// it. `None` where they are on both, or none of them is off it. A round neighbour is read by how
    /// its edge with the end bends at its middle.
    fn side(&mut self, wall: FaceId, meter: &mut Meter<'_>) -> Result<Option<f64>, LocalError> {
        if let Some(&side) = self.sides.get(&wall) {
            return Ok(side);
        }
        let side = if let Some((q, m)) = self.flat(wall, meter)? {
            let (lo, hi) = extent(self.face, q, m, meter)?.unwrap_or_default();
            match (lo < -self.zone, hi > self.zone) {
                (true, false) => Some(1.),
                (false, true) => Some(-1.),
                _ => None,
            }
        } else {
            let mut shared = None;
            for u in self.face.uses() {
                meter.spend(1)?;
                if on(u.edge(), wall) {
                    shared = Some(u.edge());
                    break;
                }
            }
            match shared {
                Some(e) => self
                    .bends_away(e, meter)?
                    .map(|away| if away { self.way } else { -self.way }),
                None => None,
            }
        };
        self.sides.insert(wall, side);
        Ok(side)
    }

    /// The faces across the edges of the end, read once.
    fn neighbours(&mut self, meter: &mut Meter<'_>) -> Result<&BTreeSet<FaceId>, LocalError> {
        if self.around.is_empty() {
            for u in self.face.uses() {
                meter.spend(1 + u.edge().fins().len())?;
                self.around.extend(u.edge().fins().map(|x| x.face));
            }
        }
        Ok(&self.around)
    }

    /// Whether the outline of the held face leads to `post` from the other end of its edge with the
    /// end too, past the end's neighbour there and what goes on in that one's plane.
    fn lies_across(
        &mut self,
        pair: Beside,
        post: FaceId,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let Some(held) = self.body.face(pair.held) else {
            return Ok(false);
        };
        let end = self.face.id();
        for l in held.loops() {
            let mut uses: Vec<Use<'_>> = Vec::new();
            let mut faces: Vec<Option<FaceId>> = Vec::new();
            for u in l.uses() {
                meter.spend(1 + u.edge().fins().len())?;
                faces.push(u.edge().fins().map(|x| x.face).find(|&f| f != held.id()));
                uses.push(u);
            }
            let n = uses.len();
            // Forward from the end's edge where it starts at this corner, backward where it ends there.
            let from = |k: usize| {
                let u = uses.get(k).filter(|_| faces.get(k) == Some(&Some(end)))?;
                let next = |step: usize| faces.get((k + step) % n).copied().flatten() != Some(end);
                if u.start().id() == pair.from && next(n - 1) {
                    Some((k, 1))
                } else if u.end().id() == pair.from && next(1) {
                    Some((k, n - 1))
                } else {
                    None
                }
            };
            let Some((k, step)) = (0..n).find_map(from) else {
                continue;
            };
            let on_from = (1..n).filter_map(|i| faces.get((k + i * step) % n).copied().flatten());
            let mut far = on_from.skip_while(|&f| f == end).peekable();
            if let Some(&beside) = far.peek() {
                let ends = self.neighbours(meter)?.contains(&beside);
                while ends && let Some(&f) = far.peek() {
                    meter.spend(1)?;
                    if !self.level(f, beside, meter)? {
                        break;
                    }
                    far.next();
                }
            }
            return match far.next() {
                Some(f) => self.level(f, post, meter),
                None => Ok(false),
            };
        }
        Ok(false)
    }

    /// Whether two faces are one, or lie on one plane.
    fn level(&mut self, a: FaceId, b: FaceId, meter: &mut Meter<'_>) -> Result<bool, LocalError> {
        let planes = self.flat(a, meter)?.zip(self.flat(b, meter)?);
        Ok(a == b
            || planes.is_some_and(|((p, m), (q, n))| {
                m.cross(n).length() <= EFF_ZERO_RAD && m.dot(q - p).abs() <= self.zone
            }))
    }

    // ----- the warning -----

    /// The faces that the end may come to run on past, each with the held faces it follows on (module
    /// docs).
    fn may_pass(
        &mut self,
        picks: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<BTreeMap<FaceId, Beyond>, LocalError> {
        let mut out: BTreeMap<FaceId, Beyond> = BTreeMap::new();
        let mut reached: BTreeMap<FaceId, BTreeMap<FaceId, Reached>> = BTreeMap::new();
        let mut faces_on: BTreeMap<(FaceId, VertexId), Contact> = BTreeMap::new();
        for v in self.face.uses().map(Use::start) {
            meter.spend(1)?;
            let star = star(v, meter)?;
            let near = self.near(&star, None, meter)?;
            for &held in &near {
                if !self.holds(held, &star, meter)? {
                    continue;
                }
                for &wall in near.iter().filter(|&&f| f != held) {
                    meter.spend(1)?;
                    let from = v.id();
                    let pair = Beside { held, wall, from };
                    if let Some((corner, t)) = self.behind_notch(pair, v, &star, meter)?
                        && !picks.contains(&t.post)
                    {
                        if let Some(at) = self.contact(held, v, &star, meter)? {
                            faces_on.insert((held, from), at);
                            let posts = reached.entry(held).or_default();
                            posts.entry(t.post).or_default().note(at);
                        }
                        let to = out.entry(t.post).or_default();
                        to.held.insert(held);
                        if self.before(corner.point()) < self.travel - self.zone {
                            to.passed = true;
                        } else {
                            to.mouths.push(Mouth {
                                beside: pair,
                                corner: corner.point(),
                                away: across(t.next, corner).point() - corner.point(),
                            });
                        }
                    }
                }
            }
        }
        // A riser of two faces, one over the other, leads to its top by the walls at both its sides, and so does
        // one that stands behind a pillar.
        for (&post, to) in &mut out {
            let mut kept = Vec::new();
            for m in std::mem::take(&mut to.mouths) {
                let (held, from) = (m.beside.held, m.beside.from);
                let mut wide = false;
                if let Some((&at, known)) = faces_on.get(&(held, from)).zip(reached.get(&held)) {
                    let zone = self.zone;
                    // The faces known behind one held face, each asked once for each of its mouths.
                    meter.spend(known.len())?;
                    wide = lies_wide(post, at, known, zone, |a, b| {
                        meter.spend(1)?;
                        self.level(a, b, meter)
                    })?;
                }
                if !wide {
                    kept.push(m);
                }
            }
            to.mouths = kept;
        }
        Ok(out)
    }

    /// Where the corner `v` of the end stands along its line with the flat face `held`, and which way the
    /// end goes on along that face from there.
    fn contact(
        &mut self,
        held: FaceId,
        v: Vertex<'a>,
        near: &[Edge<'a>],
        meter: &mut Meter<'_>,
    ) -> Result<Option<Contact>, LocalError> {
        let Some((_, m)) = self.flat(held, meter)? else {
            return Ok(None);
        };
        let Some(line) = self.ahead.cross(m).normalized() else {
            return Ok(None);
        };
        meter.spend(near.len())?;
        let end = self.face.id();
        let shared = near.iter().find(|&&e| on(e, end) && on(e, held));
        Ok(shared.map(|&e| Contact {
            at: line.as_vec().dot(v.point() - self.at),
            up: line.as_vec().dot(across(e, v).point() - v.point()) > 0.,
        }))
    }

    /// The first turn along the outline of the wall of `pair`, from the end over its held face, where the
    /// edge between the two faces bends away, and its corner. The faces before it close the notch in the wall
    /// that the end is one side of.
    fn behind_notch(
        &mut self,
        pair: Beside,
        v: Vertex<'a>,
        near: &[Edge<'a>],
        meter: &mut Meter<'_>,
    ) -> Result<Option<(Vertex<'a>, Turn<'a>)>, LocalError> {
        let end = self.face.id();
        let Some(mut x) = self.corner(pair, v, near, meter)? else {
            return Ok(None);
        };
        let mut last = pair.held;
        while let Some(t) = turn(x, last, pair.wall, end, meter)? {
            match self.bends_away(t.over, meter)? {
                Some(true) => return Ok(Some((x, t))),
                Some(false) => {}
                None => break,
            }
            (last, x) = (t.post, across(t.next, x));
            if x.id() == v.id() {
                break;
            }
        }
        Ok(None)
    }

    /// Whether a corner of the end leaves by one of `mouths`, short of the corner there, through the plane at
    /// `q`, over which `over` points and `was` is the most any stood. It goes along the wall's other edge at it. Where
    /// that crosses the plane, on the edge itself or on the way the corner goes, it is on the line of the face
    /// behind and the wall; and it is at the mouth where it lies on the other side of the notch's corner than that
    /// face does. A plane that is crossed further off is no end of anything.
    fn leaves_by(
        &mut self,
        mouths: &[Mouth],
        (q, over, was): (Point3, Vec3, f64),
        meter: &mut Meter<'_>,
    ) -> Result<Told, LocalError> {
        let id = self.face.id();
        let mut told = Told::No;
        for v in self.face.uses().map(Use::start) {
            meter.spend(1)?;
            let star = star(v, meter)?;
            for m in mouths {
                meter.spend(star.len())?;
                if !star.iter().any(|&e| on(e, id) && on(e, m.beside.wall)) {
                    continue;
                }
                let mut others = star.iter().copied().filter(|&e| !on(e, id));
                let way = match (others.next(), others.next()) {
                    (Some(e), None)
                        if straight(e) && self.flat(m.beside.wall, meter)?.is_some() =>
                    {
                        let run = across(e, v).point() - v.point();
                        let speed = run.dot(self.ahead);
                        (speed.abs() > EFF_ZERO_RAD * run.length())
                            .then(|| (run, run * (self.travel / speed)))
                    }
                    _ => None,
                };
                let Some((run, goes)) = way else {
                    told = Told::Unread;
                    continue;
                };
                let (stood, rise) = ((v.point() - q).dot(over), goes.dot(over));
                if rise <= 0. || stood + rise <= was + self.zone {
                    continue;
                }
                let to = goes * (-stood / rise);
                let on_way = stood <= self.zone;
                let on_edge = run.dot(goes) < 0. && to.length() <= run.length() + self.zone;
                let mouth =
                    ((v.point() - m.corner) + to).dot(m.away) <= self.zone * m.away.length();
                if (on_way || on_edge) && mouth {
                    return Ok(Told::Yes);
                }
            }
        }
        Ok(told)
    }

    /// Whether nothing is left ahead of the end of a wall that it draws back along and that was not picked:
    /// without one no face is [`Told::Spent`].
    fn uses_up_a_wall(
        &mut self,
        picks: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let id = self.face.id();
        let mut read = BTreeSet::new();
        for u in self.face.uses() {
            let e = u.edge();
            meter.spend(1 + e.fins().len())?;
            for f in e.fins().map(|x| x.face) {
                if f != id
                    && !picks.contains(&f)
                    && self.bends_away(e, meter)? == Some(false)
                    && read.insert(f)
                    && !self.left_but(f, None, meter)?
                {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Tells `each` of every face the end may have come to run on past what the finished body says. Gives
    /// the ways that those look which it went past the corner of and stands further past, whole or not.
    fn passed<'m, K>(
        &mut self,
        picks: &BTreeSet<FaceId>,
        made: &'m Done<K>,
        went: &mut Option<Went<'m>>,
        meter: &mut Meter<'_>,
        mut each: impl FnMut(FaceId, Told),
    ) -> Result<Vec<Vec3>, LocalError> {
        let mut out = Vec::new();
        for (post, beyond) in self.may_pass(picks, meter)? {
            let went = match &mut *went {
                Some(w) => w,
                none => none.insert(Went::of(&made.changes.faces, meter)?),
            };
            each(
                post,
                self.stands_past(post, &beyond, picks, &made.body, went, &mut out, meter)?,
            );
        }
        Ok(out)
    }

    /// Whether the end stands further past `post` in the finished body `made` than it did, and not with
    /// all of it: that has climbed the step. Puts the way `post` looks in `out` where some of it does, or all.
    fn stands_past(
        &mut self,
        post: FaceId,
        beyond: &Beyond,
        picks: &BTreeSet<FaceId>,
        made: &Brep,
        went: &Went<'_>,
        out: &mut Vec<Vec3>,
        meter: &mut Meter<'_>,
    ) -> Result<Told, LocalError> {
        let Some((q, m)) = self.flat(post, meter)? else {
            return Ok(Told::No);
        };
        // A face that is gone may have been used up rightly: whether the lip covered it is not told here.
        if went.pieces(post).next().is_none() {
            return Ok(Told::No);
        }
        let over = m * self.way;
        let was = extent(self.face, q, over, meter)?.map_or(0., |x| x.1.max(0.));
        let (mut under, mut past) = (false, false);
        for piece in went.pieces(self.face.id()).filter_map(|f| made.face(f)) {
            if let Some((lo, hi)) = extent(piece, q, over, meter)? {
                under |= lo < -self.zone;
                past |= hi > was + self.zone;
            }
        }
        if past && beyond.passed {
            out.push(m);
        }
        let told = if !(under && past) {
            return Ok(Told::No);
        } else if beyond.passed {
            Told::Yes
        } else {
            // perf: the outline of each held face, only for a face the end is known to stand past.
            let mut mouths = Vec::new();
            for &m in &beyond.mouths {
                if !self.lies_across(m.beside, post, meter)? {
                    mouths.push(m);
                }
            }
            self.leaves_by(&mouths, (q, over, was), meter)?
        };
        if !matches!(told, Told::Yes) {
            return Ok(told);
        }
        // With the held faces used up whole, what lies behind them is a second stop.
        for &h in &beyond.held {
            if picks.contains(&h) || self.left_but(h, None, meter)? {
                return Ok(Told::Yes);
            }
        }
        Ok(Told::Spent)
    }
}

/// The least and the greatest height of the corners of `f` over the plane through `q` with the normal `m`.
fn extent(
    f: Face<'_>,
    q: Point3,
    m: Vec3,
    meter: &mut Meter<'_>,
) -> Result<Option<(f64, f64)>, LocalError> {
    let mut out: Option<(f64, f64)> = None;
    for u in f.uses() {
        meter.spend(1)?;
        let h = m.dot(u.start().point() - q);
        out = Some(out.map_or((h, h), |(lo, hi)| (lo.min(h), hi.max(h))));
    }
    Ok(out)
}

/// The edges at `v`.
fn star<'a>(v: Vertex<'a>, meter: &mut Meter<'_>) -> Result<Vec<Edge<'a>>, LocalError> {
    let mut out = Vec::new();
    for e in v.edges() {
        meter.spend(1 + e.fins().len())?;
        out.push(e);
    }
    Ok(out)
}

/// The corner `x` in the outline of `wall` where the face `last` ends, unless `end` comes next.
fn turn<'a>(
    x: Vertex<'a>,
    last: FaceId,
    wall: FaceId,
    end: FaceId,
    meter: &mut Meter<'_>,
) -> Result<Option<Turn<'a>>, LocalError> {
    let star = star(x, meter)?;
    for &over in &star {
        if !on(over, last) || on(over, wall) || !straight(over) {
            continue;
        }
        let Some(post) = over.fins().map(|x| x.face).find(|&f| f != last) else {
            continue;
        };
        meter.spend(star.len())?;
        let next = |g: &Edge<'_>| on(*g, post) && on(*g, wall) && !on(*g, last);
        if post != end
            && let Some(next) = star.iter().copied().find(next)
        {
            return Ok(Some(Turn { over, next, post }));
        }
    }
    Ok(None)
}

/// The outward plane of `f` ([`Meter::flat`]), kept in `known` once it is read to the end.
fn flat(
    body: &Brep,
    f: FaceId,
    known: &mut BTreeMap<FaceId, Option<(Point3, Vec3)>>,
    meter: &mut Meter<'_>,
) -> Result<Option<(Point3, Vec3)>, LocalError> {
    if let Some(&plane) = known.get(&f) {
        return Ok(plane);
    }
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let plane = meter.flat(face)?.map(|(at, n, _)| (at, n));
    known.insert(f, plane);
    Ok(plane)
}

fn on(e: Edge<'_>, f: FaceId) -> bool {
    e.fins().any(|x| x.face == f)
}

fn straight(e: Edge<'_>) -> bool {
    match e.shape() {
        EdgeShape::Curve { curve, .. } => curve.as_line().is_some(),
        EdgeShape::Collapsed => false,
    }
}

/// The other end of the edge `e` of `v`.
fn across<'a>(e: Edge<'a>, v: Vertex<'a>) -> Vertex<'a> {
    if e.start().id() == v.id() {
        e.end()
    } else {
        e.start()
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests;
