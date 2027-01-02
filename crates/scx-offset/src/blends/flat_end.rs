// Written for solidcorex. Apache-2.0.
//! The flat ends of the blends that follow a move ([`scx_blend::flat_ends`], row `PF9454`): each
//! comes off with its blend, is made again with it, and tells how the blend's end was made.
//!
//! Each round is asked again with the choice its ends show ([`scx_blend::ends_shown`], row
//! `PF9455`), and where an end can have been made with another that parts from it after the move,
//! the result says so on the round. Where a round's edge had no end that the choice decides and has
//! one after the move (the log it stood on, now cut flush with it), the body tells neither: the
//! end follows the face and the result says so on the round.
//!
//! A blend that stopped square where the part goes on ([`scx_blend::square_ends`], row `PF9234`)
//! has a flat face of its own there too: it comes off and goes back the same way, and where there is
//! none the blend was run on ([`Styles`]).

use super::{
    BTreeMap, BTreeSet, BlendWhy, BodyqError, Brep, Carried, Cx, Done, EdgeId, FaceId, Length,
    NotHonoured, OffsetError, Origin, Section, Surface, Warning, WarningKind, charged,
    made_between, rules, unsupported,
};
use scx_blend::{
    BlendAsk, BlendEnd, Blended, EdgeExtension, EndAt, EndChoice, EndStyle, EndsNow, EndsShown,
    FlatEnd, SquareEnd,
};
use scx_brep::{Changes, Entity, FaceSide, KeptIndex, Origins};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;
use std::collections::btree_map::Entry;

/// The flat ends of the blend `c` of `body`, read on `budget` and noted in the scratch.
pub(super) fn of(
    body: &Brep,
    c: &Carried,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<FlatEnd>, OffsetError> {
    let [a, b] = c.supports;
    // a corner's ball, or a blend that is gone for good with no supports of its own
    if a == b {
        return Ok(Vec::new());
    }
    read(body, c.face, c.supports, budget, cx)
}

fn read(
    body: &Brep,
    blend: FaceId,
    supports: [FaceId; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<FlatEnd>, OffsetError> {
    charged(cx, budget, |budget, stop| {
        scx_blend::flat_ends(body, blend, supports, budget, stop).map_err(spent)
    })
}

/// The square ends of the blend `c` of `body`, read on `budget` and noted in the scratch.
pub(super) fn square(
    body: &Brep,
    c: &Carried,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<SquareEnd>, OffsetError> {
    let [a, b] = c.supports;
    if a == b {
        return Ok(Vec::new());
    }
    charged(cx, budget, |budget, stop| {
        scx_blend::square_ends(body, c.face, c.supports, budget, stop).map_err(spent)
    })
}

/// The curved faces the blended edge goes on along from the square end `end`: the round it stops at.
pub(super) fn rounds_at(body: &Brep, end: &SquareEnd) -> BTreeSet<FaceId> {
    let at = body.vertex(end.tip);
    let edges = at.into_iter().flat_map(scx_brep::Vertex::edges);
    let curved = |f: &FaceId| body.face(*f).is_some_and(|x| x.outward_flat().is_none());
    edges
        .flat_map(|e| e.fins().map(|n| n.face).collect::<Vec<_>>())
        .filter(|f| curved(f) && !end.faces().any(|g| g == *f))
        .collect()
}

/// Refuses a cylinder round that stops square at a round of another radius where `asks` grow both
/// by one distance ([`BlendWhy::StopsAt`]), as a shell outward and the whole body's offset do. Two
/// of one radius meet in a plane, and are built. One radius is the same number to the last bit: read
/// from nets, two rounds of 2 differ in their last bits, and their section is traced as any other's.
pub(super) fn grown_at_round(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let asked: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let round = |f: FaceId| {
        let face = body.face(f)?;
        let (r, sense) = match face.surface() {
            Surface::Cylinder(c) => (c.radius().mm(), c.sense()),
            Surface::Torus(t) => (t.minor().mm(), t.sense()),
            _ => return None,
        };
        let holds = face.shell(FaceSide::Back).region().is_solid() == (sense.sign() > 0.0);
        Some((r, holds))
    };
    let grown: Vec<FaceId> = asked
        .iter()
        .filter(|&(&f, &d)| {
            let cylinder = |f| {
                body.face(f)
                    .is_some_and(|x| matches!(x.surface(), Surface::Cylinder(_)))
            };
            cylinder(f) && round(f).is_some_and(|(_, holds)| holds == (d > 0.0))
        })
        .map(|(&f, _)| f)
        .collect();
    if grown.is_empty() {
        return Ok(());
    }
    let same = body.resolution().zone().mm();
    // perf: the flats at the ends of each cylinder round that grows, read once more than before
    let mut budget = cx.budget();
    for face in grown {
        let before = budget.used();
        let ends = scx_blend::square_ends_of(body, &[face], &mut budget, cx.stop);
        cx.scratch.note_charged(budget.used() - before);
        let ends = ends.map_err(spent)?;
        for at in ends.iter().flat_map(|end| rounds_at(body, end)) {
            let both = asked
                .get(&at)
                .zip(asked.get(&face))
                .is_some_and(|(a, b)| (a - b).abs() <= same);
            if both
                && let Some(((r, _), (other, _))) = round(face).zip(round(at))
                && (r - other).abs() > 0.0
            {
                return Err(unsupported(face, BlendWhy::StopsAt { at }));
            }
        }
    }
    Ok(())
}

/// What a reading of the ends that did not finish says.
pub(super) fn spent(e: BodyqError) -> OffsetError {
    match e {
        BodyqError::Cancelled => OffsetError::Stopped,
        _ => OffsetError::Exhausted,
    }
}

/// The cylinder and torus rounds of `body` with a flat end that goes on from a curved face of
/// `asked`, neither the round nor the flat asked itself.
pub(super) fn leaning(
    body: &Brep,
    asked: &BTreeMap<FaceId, Length>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let across = |f: FaceId, along: Option<bool>| -> BTreeSet<FaceId> {
        let face = body.face(f);
        face.into_iter()
            .flat_map(|x| x.uses().map(move |u| (x, u.edge())))
            .filter(|(x, e)| along.is_none_or(|a| rules(x.surface(), e.shape()) == a))
            .flat_map(|(_, e)| e.fins().map(|n| n.face).collect::<Vec<_>>())
            .filter(|&n| n != f)
            .collect()
    };
    let is =
        |f: FaceId, kind: fn(&Surface) -> bool| body.face(f).is_some_and(|x| kind(x.surface()));
    let flat = |s: &Surface| matches!(s, Surface::Plane(_));
    let round = |s: &Surface| matches!(s, Surface::Cylinder(_) | Surface::Torus(_));
    let mut out = BTreeSet::new();
    for &from in asked.keys().filter(|&&f| !is(f, flat)) {
        for face in across(from, None) {
            if asked.contains_key(&face) || !is(face, flat) {
                continue;
            }
            for c in across(face, None) {
                if asked.contains_key(&c) || out.contains(&c) || !is(c, round) {
                    continue;
                }
                let sides: Vec<FaceId> = across(c, Some(true)).into_iter().collect();
                let &[a, b] = sides.as_slice() else { continue };
                if read(body, c, [a, b], budget, cx)?.contains(&FlatEnd { face, from }) {
                    out.insert(c);
                }
            }
        }
    }
    Ok(out)
}

/// The faces that come off `body` with `carried`: the blends' own and their flat ends.
pub(super) fn with(
    body: &Brep,
    carried: &[Carried],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    let mut gone: Vec<FaceId> = carried.iter().map(|c| c.face).collect();
    include(body, carried, &[], &mut gone, budget, cx)?;
    Ok(gone)
}

/// `gone` with the flat ends of `carried`. One that is `picked` itself is refused: it is made
/// again where its round ends, wherever it was asked to go.
pub(super) fn include(
    body: &Brep,
    carried: &[Carried],
    picked: &[FaceId],
    gone: &mut Vec<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    for c in carried {
        let flat = of(body, c, budget, cx)?.into_iter().map(|e| e.face);
        let ends = square(body, c, budget, cx)?;
        let square = ends.iter().flat_map(SquareEnd::faces);
        for end in flat.chain(square) {
            if picked.contains(&end) {
                return Err(unsupported(c.face, BlendWhy::Supports));
            }
            if !gone.contains(&end) {
                gone.push(end);
            }
        }
    }
    Ok(())
}

/// What a blend that follows showed of its end.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum Shown {
    /// The choices its ends can have been made by.
    Made(EndsShown),
    /// No end the choice decides.
    Nothing,
}

/// What the round `c` of `body` showed, `sharp` the body with the blends off and nothing moved.
/// `None` for a chamfer, whose end is one under either choice.
pub(super) fn shown<K>(
    body: &Brep,
    sharp: &Done<K>,
    c: &Carried,
    carried: &[Carried],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Shown>, OffsetError> {
    if c.section == Section::Chord || c.supports[0] == c.supports[1] {
        return Ok(None);
    }
    let flats: Vec<FaceId> = (of(body, c, budget, cx)?.iter()).map(|x| x.face).collect();
    let [a, b] = c.supports;
    let others: Vec<FaceId> = (carried.iter())
        .filter(|o| o.face != c.face && (o.supports == [a, b] || o.supports == [b, a]))
        .map(|o| o.face)
        .collect();
    let ask = BlendAsk {
        edges: made_between(body, &sharp.body, &sharp.changes, c.supports)
            .into_iter()
            .collect(),
        size: c.size.clone(),
        section: c.section,
    };
    let round = (body, c.face, flats.as_slice());
    let shown = scx_blend::ends_shown(round, &others, (&sharp.body, &ask), cx)
        .map_err(OffsetError::Reblend)?;
    Ok(Some(shown.map_or(Shown::Nothing, Shown::Made)))
}

/// [`scx_blend::ends_by_choice`] of `e`, on `budget`. An end that is not read counts as one there, so
/// a spent budget is asked for after it.
fn by_choice(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let ends = scx_blend::ends_by_choice(body, e, budget, stop).map_err(OffsetError::Reblend)?;
    budget.charge(0).map_err(|_| OffsetError::Exhausted)?;
    Ok(ends)
}

/// The choice the rounds made again are asked with.
pub(super) struct Ends {
    /// [`scx_blend::BlendOptions::edge_extensions`]; an edge not listed follows the face.
    pub(super) listed: Vec<EdgeExtension>,
    /// The warnings of the rounds whose choice is not told and matters now.
    parted: Vec<Warning>,
    /// The edges whose end the choice decides now and did not before, each with the round it is of.
    untold: Vec<(EdgeId, FaceId)>,
}

impl Ends {
    /// The choice for `asks` on `moved`, whose edges are of the rounds `whose` gives, each of
    /// `carried` with what it showed. Whether an end is by choice is read on `budget`, for the caller
    /// to note.
    ///
    /// # Errors
    ///
    /// [`BlendWhy::Supports`] where one edge is of two rounds that no one choice made;
    /// [`OffsetError::Exhausted`] and a stop.
    pub(super) fn of<'a>(
        moved: &Brep,
        asks: &[BlendAsk],
        whose: impl Fn(EdgeId) -> Option<&'a Vec<FaceId>>,
        (carried, shown): (&[Carried], &[Option<Shown>]),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, OffsetError> {
        let (mut listed, mut parted) = (Vec::new(), Vec::new());
        let mut untold = Vec::new();
        for (ask, &e) in asks
            .iter()
            .flat_map(|a| a.edges.iter().map(move |e| (a, e)))
        {
            let mut both: Option<(EndsShown, FaceId)> = None;
            let of = |f: &FaceId| carried.iter().position(|c| c.face == *f);
            for (i, &face) in whose(e)
                .into_iter()
                .flatten()
                .filter_map(|f| Some((of(f)?, f)))
            {
                match shown.get(i) {
                    Some(Some(Shown::Made(x))) => {
                        let one = match &both {
                            None => x.clone(),
                            Some((y, _)) => {
                                (y.and(x)).ok_or_else(|| unsupported(face, BlendWhy::Supports))?
                            }
                        };
                        both = Some((one, face));
                    }
                    Some(Some(Shown::Nothing)) if by_choice(moved, e, budget, cx.stop)? => {
                        untold.push((e, face));
                    }
                    _ => {}
                }
            }
            let Some((ends, face)) = both else { continue };
            let one = BlendAsk {
                edges: vec![e],
                ..ask.clone()
            };
            let kept = ends.on(moved, &one, cx).map_err(OffsetError::Reblend)?;
            listed.extend(kept.listed);
            parted.extend(kept.untold.into_iter().map(|(_, vertex)| Warning {
                entity: Entity::Face(face),
                kind: WarningKind::PickNotHonoured {
                    why: NotHonoured::EndChoiceNotTold { vertex },
                },
            }));
        }
        Ok(Self {
            listed,
            parted,
            untold,
        })
    }

    /// The warnings of the rounds whose ends now follow a face that stops at their wall, by
    /// nobody's choice (module docs).
    pub(super) fn said(
        &self,
        moved: &Brep,
        made: &Blended,
        cx: &Cx<'_>,
    ) -> Result<Vec<Warning>, OffsetError> {
        if self.untold.is_empty() {
            return Ok(self.parted.clone());
        }
        let edges: BTreeSet<EdgeId> = self.untold.iter().map(|&(e, _)| e).collect();
        let found = scx_blend::ends_that_follow(moved, made, &edges, &mut cx.budget(), cx.stop)
            .map_err(OffsetError::Reblend)?;
        Ok(found
            .into_iter()
            .flat_map(|(e, why)| {
                let of = self.untold.iter().filter(move |(x, _)| *x == e);
                of.map(move |&(_, f)| Warning {
                    entity: Entity::Face(f),
                    kind: WarningKind::PickNotHonoured { why },
                })
            })
            .chain(self.parted.iter().copied())
            .collect())
    }
}

/// Names each flat end of `out` for the one it was on `body`: that of a blend made again, on what
/// the same curved face became.
pub(super) fn name<K>(
    body: &Brep,
    carried: &[Carried],
    new: &[(FaceId, Vec<FaceId>)],
    out: &mut Done<K>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    for c in carried {
        let was = of(body, c, budget, cx)?;
        if was.is_empty() {
            continue;
        }
        let [a, b] = c.supports.map(|s| out.changes.faces.kept(s));
        let (&[a], &[b]) = (a.as_slice(), b.as_slice()) else {
            continue;
        };
        let mut now = Vec::new();
        for (f, _) in new.iter().filter(|(_, of)| of.contains(&c.face)) {
            let again = Carried {
                face: *f,
                supports: [a, b],
                ..c.clone()
            };
            now.extend(of(&out.body, &again, budget, cx)?);
        }
        for old in was {
            let from = out.changes.faces.kept(old.from);
            let mut on = now.iter().filter(|n| from.contains(&n.from));
            let (Some(end), None) = (on.next(), on.next()) else {
                continue;
            };
            if let Some((_, origins)) = (out.changes.faces.created)
                .iter_mut()
                .find(|(f, _)| *f == end.face)
            {
                *origins = Origins::new(vec![Origin::Face(old.face)]);
            }
        }
    }
    Ok(())
}

/// How each carried blend ended where the part goes on past its edge: square, or run on
/// ([`scx_blend::EndStyle`]). Read off the body, the blend made again keeps it.
pub(super) struct Styles {
    /// Whether the rule before Brett's D166 ([`EndStyle::AsBefore`]) gives every end as it is: the
    /// blends then go back by that rule, as they did before a style could be asked. A blend asked to
    /// stop where that rule stops too is the same body, and follows it too.
    before: bool,
    /// The ends run on, each the blend it is of and the direction out of it.
    ran: Vec<(FaceId, Vec3)>,
    /// The square ends, so that an edge's other end is not taken for one run on.
    square: Vec<(FaceId, Vec3)>,
}

impl Styles {
    /// The ends of `carried` on `body`, `sharp` the body with the blends off and nothing moved.
    pub(super) fn read<K>(
        body: &Brep,
        sharp: &Done<K>,
        carried: &[Carried],
        cx: &mut Cx<'_>,
    ) -> Result<Self, OffsetError> {
        let (mut ran, mut square) = (Vec::new(), Vec::new());
        let mut before = true;
        // one balance for all of them
        let mut budget = cx.budget();
        for c in carried.iter().filter(|c| c.supports[0] != c.supports[1]) {
            let used = budget.used();
            let caps = scx_blend::square_ends(body, c.face, c.supports, &mut budget, cx.stop);
            cx.scratch.note_charged(budget.used() - used);
            let caps = caps.map_err(spent)?;
            let edges = made_between(body, &sharp.body, &sharp.changes, c.supports);
            if edges.is_empty() {
                continue;
            }
            let asks = [BlendAsk {
                edges,
                size: c.size.clone(),
                section: c.section,
            }];
            let ends = cx
                .metered(&mut budget, |cx| {
                    scx_blend::blend_ends(&sharp.body, &asks, &options(), cx)
                })
                .map_err(OffsetError::Reblend)?;
            let near = body.resolution().zone().mm();
            // an end that could not be read keeps the square end the body shows
            let told = |e: &&BlendEnd| {
                e.default == EndsNow::Square || matches!(e.choice, EndChoice::Unread(_))
            };
            for end in ends.iter().filter(told) {
                let cap = caps.iter().any(|k| (k.at - end.point).length() <= near);
                before &= end.as_before(cap);
                if !cap && end.default != EndsNow::Square {
                    continue;
                }
                let of = if cap { &mut square } else { &mut ran };
                of.push((c.face, end.direction));
            }
        }
        Ok(Self {
            before,
            ran,
            square,
        })
    }

    /// The rule `asks` go back by on `moved`, and the ends of them to run on: those of a blend that ran
    /// on the same way before, `whose` the blends each edge is of. Each end is told by the direction it
    /// leaves the blend in.
    pub(super) fn again<'a>(
        &self,
        moved: &Brep,
        asks: &[BlendAsk],
        whose: impl Fn(EdgeId) -> Option<&'a Vec<FaceId>>,
        cx: &mut Cx<'_>,
    ) -> Result<(EndStyle, Vec<EndAt>), OffsetError> {
        if self.before {
            return Ok((EndStyle::AsBefore, Vec::new()));
        }
        if self.ran.is_empty() {
            return Ok((EndStyle::Square, Vec::new()));
        }
        let ends =
            scx_blend::blend_ends(moved, asks, &options(), cx).map_err(OffsetError::Reblend)?;
        let mut out = Vec::new();
        for end in ends.iter().filter(|e| e.default == EndsNow::Square) {
            let owners = whose(end.edge);
            let best = |of: &[(FaceId, Vec3)]| {
                of.iter()
                    .filter(|(f, _)| owners.is_some_and(|o| o.contains(f)))
                    .map(|(_, way)| way.dot(end.direction))
                    .fold(0.0, f64::max)
            };
            if best(&self.ran) > best(&self.square) {
                out.push(EndAt {
                    edge: end.edge,
                    vertex: end.vertex,
                    style: EndStyle::RunOn,
                });
            }
        }
        Ok((EndStyle::Square, out))
    }
}

/// The options the ends of a blend made again are read under: those it is made with.
fn options() -> scx_blend::BlendOptions {
    scx_blend::BlendOptions {
        edge_overflow: scx_blend::EdgeOverflow::RollPast,
        ..scx_blend::BlendOptions::default()
    }
}

/// The faces at the corners of `end` that are not the blend's own: what it stands on, and what the
/// blend stopped at. One unit an edge and a fin looked at.
fn around(
    body: &Brep,
    end: &SquareEnd,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut out = BTreeSet::new();
    let uses = body.face(end.face).into_iter();
    for u in uses.flat_map(scx_brep::Face::uses) {
        for v in [u.edge().start(), u.edge().end()] {
            for e in v.edges() {
                looked(budget, 1, stop)?;
                for fin in e.fins() {
                    looked(budget, 1, stop)?;
                    if fin.face != end.blend && end.faces().all(|x| x != fin.face) {
                        out.insert(fin.face);
                    }
                }
            }
        }
    }
    Ok(out)
}

/// `work` units of a walk, and the stop.
fn looked(budget: &mut Budget, work: usize, stop: &Stop) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    (budget.charge(work as u64)).map_err(|_| OffsetError::Exhausted)
}

/// `ids` as a set, a unit for each before it is put in.
fn set_of<I: Ord>(
    ids: impl IntoIterator<Item = I>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<BTreeSet<I>, OffsetError> {
    let mut out = BTreeSet::new();
    for id in ids {
        looked(budget, 1, stop)?;
        out.insert(id);
    }
    Ok(out)
}

/// Which old end is which new one, from the new ends each old one may be, with what they share with
/// it: the one that shares the most. None where two share as much, and none for a new end that is the
/// best of two old ones: nothing tells which it is.
fn decided<S: Ord + Copy>(may_be: &[Vec<(usize, S)>]) -> Vec<Option<usize>> {
    let best = |of: &Vec<(usize, S)>| {
        let most = of.iter().map(|&(_, s)| s).max()?;
        let mut at = of.iter().filter(|&&(_, s)| s == most);
        match (at.next(), at.next()) {
            (Some(&(n, _)), None) => Some(n),
            _ => None,
        }
    };
    let chosen: Vec<Option<usize>> = may_be.iter().map(best).collect();
    let mut claims: BTreeMap<usize, usize> = BTreeMap::new();
    for &n in chosen.iter().flatten() {
        *claims.entry(n).or_default() += 1;
    }
    chosen
        .into_iter()
        .map(|n| n.filter(|n| claims.get(n) == Some(&1)))
        .collect()
}

/// Which of the ends, by the blend each is of, are of one made again for each old one, `new` telling whose each made
/// face is. One unit an end, a made face and an owner of it.
fn owned(
    blends: impl Iterator<Item = FaceId>,
    new: &[(FaceId, Vec<FaceId>)],
    (budget, stop): (&mut Budget, &Stop),
) -> Result<BTreeMap<FaceId, BTreeSet<usize>>, OffsetError> {
    let mut of_blend: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (i, blend) in blends.enumerate() {
        looked(budget, 1, stop)?;
        of_blend.entry(blend).or_default().push(i);
    }
    let mut out: BTreeMap<FaceId, BTreeSet<usize>> = BTreeMap::new();
    for (f, owners) in new {
        looked(budget, 1, stop)?;
        let Some(ends) = of_blend.get(f) else {
            continue;
        };
        for &owner in owners {
            looked(budget, ends.len(), stop)?;
            out.entry(owner).or_default().extend(ends);
        }
    }
    Ok(out)
}

/// Which of the old faces asked for each new one came of. Each old face is looked up in the changes
/// once, however many ends ask for it: a support of many blends can be in as many pieces.
struct CameOf<'a> {
    index: &'a KeptIndex<FaceId>,
    read: BTreeSet<FaceId>,
    of: BTreeMap<FaceId, BTreeSet<FaceId>>,
}

impl<'a> CameOf<'a> {
    const fn new(index: &'a KeptIndex<FaceId>) -> Self {
        Self {
            index,
            read: BTreeSet::new(),
            of: BTreeMap::new(),
        }
    }

    /// Reads what became of `olds`: a unit each, and one a new face of those not read before.
    fn read(
        &mut self,
        olds: impl IntoIterator<Item = FaceId>,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<(), OffsetError> {
        for old in olds {
            looked(budget, 1, stop)?;
            if !self.read.insert(old) {
                continue;
            }
            for now in self.index.of(old) {
                looked(budget, 1, stop)?;
                self.of.entry(now).or_default().insert(old);
            }
        }
        Ok(())
    }

    /// The first `most` of `olds`, all of them read, that `now` came of. The shorter of the two lists
    /// is walked and asked of the other, a unit a face, found or not.
    fn among(
        &self,
        now: FaceId,
        olds: &BTreeSet<FaceId>,
        most: usize,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Vec<FaceId>, OffsetError> {
        looked(budget, 1, stop)?;
        let mut out = Vec::new();
        let Some(of) = self.of.get(&now) else {
            return Ok(out);
        };
        let (short, long) = if of.len() < olds.len() {
            (of, olds)
        } else {
            (olds, of)
        };
        for f in short {
            looked(budget, 1, stop)?;
            if long.contains(f) {
                out.push(*f);
                if out.len() == most {
                    break;
                }
            }
        }
        Ok(out)
    }
}

/// How many of the faces `at` a new end, on `supports`, came of those around an old one, `at_old`:
/// first those that are no support of either, then all. The stop tells before the supports, which two
/// ends may share.
fn shared(
    (at, supports): (&BTreeSet<FaceId>, [FaceId; 2]),
    (at_old, on_old): (&BTreeSet<FaceId>, &BTreeSet<FaceId>),
    came: &CameOf<'_>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<(usize, usize), OffsetError> {
    let (mut stops, mut both) = (0, 0);
    for &f in at {
        if came.among(f, at_old, 1, (&mut *budget, stop))?.is_empty() {
            continue;
        }
        both += 1;
        if !supports.contains(&f) && (came.among(f, on_old, 1, (&mut *budget, stop))?).is_empty() {
            stops += 1;
        }
    }
    Ok((stops, both))
}

/// Writes in `changes` that each face and edge of the keys is the old one it leads to, and no piece of
/// another: one reading of what was created and split, a unit each.
fn rename(
    changes: &mut Changes,
    (faces, edges): (&BTreeMap<FaceId, FaceId>, &BTreeMap<EdgeId, EdgeId>),
    (budget, stop): (&mut Budget, &Stop),
) -> Result<(), OffsetError> {
    for (f, origins) in &mut changes.faces.created {
        looked(budget, 1, stop)?;
        if let Some(&from) = faces.get(f) {
            *origins = Origins::new(vec![Origin::Face(from)]);
        }
    }
    for split in &mut changes.faces.split {
        looked(budget, 1 + split.pieces.len(), stop)?;
        let from = split.from;
        (split.pieces).retain(|f| faces.get(f).is_none_or(|&old| old == from));
    }
    changes.faces.split.retain(|split| split.pieces.len() >= 2);
    for (e, origins) in &mut changes.edges.created {
        looked(budget, 1, stop)?;
        if let Some(&from) = edges.get(e) {
            *origins = Origins::new(vec![Origin::Edge(from)]);
        }
    }
    Ok(())
}

/// Names each square end of `out`, and its edges, for the one it was on `body`: that of the same
/// blend made again, facing the same way, and where two do, the one at the same stop, or with the most
/// of its faces around it ([`decided`]). Gives the square ends of the blends made again, which are no
/// blends themselves.
///
/// # Errors
///
/// [`BlendWhy::FoldsBack`] for a blend made again whose new end leaves a face folded back on itself.
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`]: every walk is on the operation's budget,
/// the changes read once.
pub(super) fn name_square<K>(
    body: &Brep,
    carried: &[Carried],
    new: &[(FaceId, Vec<FaceId>)],
    out: &mut Done<K>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut made: Vec<FaceId> = Vec::new();
    for (f, _) in new {
        looked(budget, 1, stop)?;
        made.push(*f);
    }
    let now = scx_blend::square_ends_of(&out.body, &made, budget, stop).map_err(spent)?;
    if now.is_empty() {
        return Ok(BTreeSet::new());
    }
    let index = (out.changes.faces).kept_index(|n| looked(budget, n, stop))?;
    let mut came = CameOf::new(&index);
    let mut beside: BTreeMap<usize, BTreeSet<FaceId>> = BTreeMap::new();
    let owned = owned(now.iter().map(|e| e.blend), new, (budget, stop))?;
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    let mut known: BTreeSet<FaceId> = BTreeSet::new();
    let mut olds: Vec<SquareEnd> = Vec::new();
    let mut may_be: Vec<Vec<(usize, (usize, usize))>> = Vec::new();
    for c in carried {
        looked(budget, 1, stop)?;
        let ours: Vec<(usize, &SquareEnd)> = (owned.get(&c.face).into_iter().flatten())
            .filter_map(|&i| Some((i, now.get(i)?)))
            .collect();
        for &(i, end) in &ours {
            looked(budget, 1, stop)?;
            if seen.insert(i)
                && scx_blend::folds_back(&out.body, end, budget, stop).map_err(spent)?
            {
                return Err(unsupported(c.face, BlendWhy::FoldsBack));
            }
        }
        if c.supports[0] == c.supports[1] {
            continue;
        }
        let was = scx_blend::square_ends(body, c.face, c.supports, budget, stop).map_err(spent)?;
        for old in was {
            if !known.insert(old.face) {
                continue;
            }
            looked(budget, ours.len(), stop)?;
            let on: Vec<(usize, &SquareEnd)> = (ours.iter().copied())
                .filter(|(_, n)| n.away.dot(old.away) > 0.0)
                .collect();
            let mut may = Vec::new();
            if let &[(i, _)] = on.as_slice() {
                may.push((i, (0, 0)));
            } else if !on.is_empty() {
                // both ends of a wide round on a long arc lean the same way, at different walls
                let at_old = around(body, &old, budget, stop)?;
                let on_old = BTreeSet::from(old.supports);
                came.read(at_old.iter().chain(&on_old).copied(), (&mut *budget, stop))?;
                for (i, n) in on {
                    if let Entry::Vacant(at) = beside.entry(i) {
                        at.insert(around(&out.body, n, budget, stop)?);
                    }
                    let Some(at) = beside.get(&i) else { continue };
                    let by = shared(
                        (at, n.supports),
                        (&at_old, &on_old),
                        &came,
                        (&mut *budget, stop),
                    )?;
                    may.push((i, by));
                }
            }
            olds.push(old);
            may_be.push(may);
        }
    }
    // every match before any name is written: the names are read from the changes
    let mut named = Vec::new();
    for (old, to) in olds.iter().zip(decided(&may_be)) {
        if let Some(end) = to.and_then(|i| now.get(i)) {
            let edges = same_edges(
                (body, old),
                (&out.body, end),
                &mut came,
                (&mut *budget, stop),
            )?;
            named.push((old, end, edges));
        }
    }
    // each name the changes are to have, by what has it now
    let mut faces: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    let mut sides: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for (old, end, edges) in named {
        looked(budget, 1 + edges.len(), stop)?;
        faces.insert(end.face, old.face);
        faces.extend(end.over.zip(old.over));
        sides.extend(edges);
    }
    if !faces.is_empty() {
        rename(&mut out.changes, (&faces, &sides), (budget, stop))?;
    }
    Ok(now.iter().flat_map(SquareEnd::faces).collect())
}

/// The edges of the square end `now`, its last piece's among them, each with the edge of `old` it is:
/// with the blend, or with what the same face became (`came`), where one edge alone is.
fn same_edges(
    (body, old): (&Brep, &SquareEnd),
    (after, now): (&Brep, &SquareEnd),
    came: &mut CameOf<'_>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<BTreeMap<EdgeId, EdgeId>, OffsetError> {
    let beside = |b: &Brep, end: FaceId, budget: &mut Budget| {
        let mut out: Vec<(EdgeId, FaceId)> = Vec::new();
        for u in b.face(end).into_iter().flat_map(scx_brep::Face::uses) {
            let e = u.edge();
            looked(budget, 1, stop)?;
            for fin in e.fins() {
                looked(budget, 1, stop)?;
                if fin.face != end {
                    out.push((e.id(), fin.face));
                }
            }
        }
        Ok::<_, OffsetError>(out)
    };
    // the blend's own faces, told by their place in it and not by a name
    let own = |end: &SquareEnd| [Some(end.blend), end.over, Some(end.face)];
    let mut out = BTreeMap::new();
    let last = old.over.zip(now.over);
    for (from, to) in std::iter::once((old.face, now.face)).chain(last) {
        let was = beside(body, from, budget)?;
        let is = beside(after, to, budget)?;
        let same = same_beside(
            (&was, own(old)),
            (&is, own(now)),
            came,
            (&mut *budget, stop),
        )?;
        for (e, o) in same {
            out.entry(e).or_insert(o);
        }
    }
    Ok(out)
}

/// The edges `is` of a new face, each with the one of the old face's `was` whose other face became its
/// own, where one alone did: an edge goes with the face across it. `own` are the blend's own faces on
/// either side, which stand for each other by their places.
///
/// One unit an edge, and what is asked of `came` for each face across, once.
fn same_beside(
    (was, own_old): (&[(EdgeId, FaceId)], [Option<FaceId>; 3]),
    (is, own_now): (&[(EdgeId, FaceId)], [Option<FaceId>; 3]),
    came: &mut CameOf<'_>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<BTreeMap<EdgeId, EdgeId>, OffsetError> {
    let place = |own: &[Option<FaceId>; 3], f: FaceId| own.iter().position(|&x| x == Some(f));
    // the one edge to each face across, none where there are more
    let mut edge_to: BTreeMap<FaceId, Option<EdgeId>> = BTreeMap::new();
    for &(e, f) in was {
        looked(budget, 1, stop)?;
        (edge_to.entry(f).and_modify(|e| *e = None)).or_insert(Some(e));
    }
    let others: BTreeSet<FaceId> = (edge_to.keys().copied())
        .filter(|&f| place(&own_old, f).is_none())
        .collect();
    came.read(others.iter().copied(), (&mut *budget, stop))?;
    let mut known: BTreeMap<FaceId, Option<EdgeId>> = BTreeMap::new();
    let mut out = BTreeMap::new();
    for &(e, f) in is {
        looked(budget, 1, stop)?;
        let edge = match known.entry(f) {
            Entry::Occupied(at) => *at.get(),
            Entry::Vacant(at) => {
                let across = if let Some(k) = place(&own_now, f) {
                    own_old.get(k).copied().flatten()
                } else {
                    match came.among(f, &others, 2, (&mut *budget, stop))?.as_slice() {
                        &[one] => Some(one),
                        _ => None,
                    }
                };
                *at.insert(across.and_then(|g| edge_to.get(&g).copied().flatten()))
            }
        };
        if let Some(o) = edge {
            out.entry(e).or_insert(o);
        }
    }
    Ok(out)
}

/// Whether a blend made again of `asks` passed the face it ought to stop at and took the edge beyond
/// it too: the asked edge, and that one on the body `moved`. The edge beyond is one that no carried
/// face of `body` had; how sharp it is, is not asked.
/// The two follow each other on a support with the stop's edge between them. All of the two is gone
/// from the support then, and the support is still there: a round that takes a whole narrow face
/// passes its far edge, and is meant to.
///
/// `before` leads from `body` to `moved`, and `after` is the blend, `made` its faces.
pub(super) fn onto_next<K>(
    (body, carried): (&Brep, &[Carried]),
    (moved, before): (&Brep, &Changes),
    asks: &[BlendAsk],
    (after, made): (&Done<K>, &[(FaceId, Vec<FaceId>)]),
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<(EdgeId, EdgeId)>, OffsetError> {
    let edges = asks.iter().flat_map(|a| a.edges.iter().copied());
    let asked = set_of(edges, (&mut *budget, stop))?;
    let mut next = Vec::new();
    for e in asked.iter().filter_map(|&e| moved.edge(e)) {
        looked(budget, 1 + e.fins().len(), stop)?;
        let on: BTreeSet<FaceId> = e.fins().map(|n| n.face).collect();
        for v in [e.start(), e.end()] {
            for s in v.edges() {
                looked(budget, 1 + s.fins().len(), stop)?;
                if asked.contains(&s.id()) {
                    continue;
                }
                let far = if s.start().id() == v.id() {
                    s.end()
                } else {
                    s.start()
                };
                for f in s.fins().map(|n| n.face).filter(|f| on.contains(f)) {
                    for n in far.edges() {
                        looked(budget, 1 + 2 * n.fins().len(), stop)?;
                        let beyond = n.id() != s.id()
                            && !asked.contains(&n.id())
                            && n.fins().any(|x| x.face == f)
                            && !n.fins().any(|x| x.face != f && on.contains(&x.face));
                        if beyond {
                            next.push((e.id(), s.id(), n.id(), f));
                        }
                    }
                }
            }
        }
    }
    if next.is_empty() {
        return Ok(None);
    }
    let faces = (after.changes.faces).kept_index(|n| looked(budget, n, stop))?;
    let edges = (after.changes.edges).kept_index(|n| looked(budget, n, stop))?;
    let blends = set_of(made.iter().map(|(f, _)| *f), (&mut *budget, stop))?;
    // what each support is now, read once
    let mut stands: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for &(.., f) in &next {
        looked(budget, 1, stop)?;
        if let Entry::Vacant(at) = stands.entry(f) {
            let mut now = BTreeSet::new();
            for g in faces.of(f) {
                looked(budget, 1, stop)?;
                now.extend(after.body.face(g).map(scx_brep::Face::id));
            }
            at.insert(now);
        }
    }
    // nothing of the edge `x` is left on the support `f`: a rail of the blend is none of it
    let mut told: BTreeMap<(EdgeId, FaceId), bool> = BTreeMap::new();
    let mut gone = |x: EdgeId, f: FaceId, on: &BTreeSet<FaceId>| -> Result<bool, OffsetError> {
        if let Some(&known) = told.get(&(x, f)) {
            return Ok(known);
        }
        let mut all = true;
        for e in edges.of(x) {
            looked(budget, 1, stop)?;
            let Some(e) = after.body.edge(e) else {
                continue;
            };
            looked(budget, 2 * e.fins().len(), stop)?;
            if e.fins().any(|n| on.contains(&n.face)) && !e.fins().any(|n| blends.contains(&n.face))
            {
                all = false;
                break;
            }
        }
        told.insert((x, f), all);
        Ok(all)
    };
    let mut passed = Vec::new();
    for (e, s, n, f) in next {
        let Some(on) = stands.get(&f).filter(|on| !on.is_empty()) else {
            continue;
        };
        if gone(s, f, on)? && gone(n, f, on)? {
            passed.push((e, n));
        }
    }
    if passed.is_empty() {
        return Ok(None);
    }
    // an edge a carried blend had on `body` is that blend's, and no edge it passes onto
    let was = (before.edges).kept_index(|n| looked(budget, n, stop))?;
    let taken = set_of(carried.iter().map(|c| c.face), (&mut *budget, stop))?;
    let mut others = BTreeSet::new();
    for e in body.edges() {
        looked(budget, 1 + e.fins().len(), stop)?;
        if !e.fins().any(|n| taken.contains(&n.face)) {
            for now in was.of(e.id()) {
                looked(budget, 1, stop)?;
                others.insert(now);
            }
        }
    }
    Ok(passed.into_iter().find(|(_, n)| others.contains(n)))
}

#[cfg(test)]
mod tests {
    use super::super::{AskSize, Route};
    use super::*;
    use scx_brep::op::{PlainCx, Report};
    use scx_brep::{Document, Split};
    use scx_num::frame::Frame;
    use scx_num::vector3d::Point3;

    /// `f` at its cost, and what that is: at every lower grant it runs out, and it polls the stop.
    fn paid<T: PartialEq + core::fmt::Debug>(
        f: impl Fn(&mut Budget, &Stop) -> Result<T, OffsetError>,
    ) -> (T, u64) {
        let go = Stop::new();
        let mut all = Budget::new(u64::MAX);
        let made = f(&mut all, &go).unwrap();
        let cost = all.used();
        for grant in 0..cost {
            let short = f(&mut Budget::new(grant), &go);
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{grant}");
        }
        assert_eq!(f(&mut Budget::new(cost), &go).unwrap(), made);
        let halt = Stop::new();
        halt.set();
        let halted = f(&mut Budget::new(cost), &halt);
        assert!(matches!(halted, Err(OffsetError::Stopped)));
        (made, cost)
    }

    /// Whether the choice decides an end of an edge, on a block whose faces are nets: an end left unread
    /// counts as one, but not for want of budget.
    #[test]
    fn an_end_left_unread_for_want_of_budget_is_not_by_choice() {
        let doc = Document::default();
        let size = [40.0, 30.0, 20.0].map(Length::from_mm);
        let made = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc));
        let b = scx_bodyq::nurbs_twin(&made.unwrap().body, &[])
            .unwrap()
            .body;
        let e = b.edges().next().unwrap().id();
        let (_, cost) = paid(|budget, stop| {
            by_choice(&b, e, budget, stop).map_err(|e| OffsetError::of_spent(e.kind()).unwrap_or(e))
        });
        assert!(cost > 0);
    }

    /// Many blends made again that have nothing to do with each other: whose each end is, and the
    /// writing of their names, are read once and not once for every pair of them.
    #[test]
    fn many_unrelated_ends_are_read_once() {
        let id = FaceId::from_raw;
        let cost = |n: u32| {
            let new: Vec<(FaceId, Vec<FaceId>)> =
                (0..n).map(|k| (id(n + k), vec![id(k)])).collect();
            // the ends in the other order, so that the first blend's is the last
            let blends: Vec<FaceId> = (0..n).rev().map(|k| id(n + k)).collect();
            let (owners, read) =
                paid(|budget, stop| owned(blends.iter().copied(), &new, (budget, stop)));
            assert_eq!(owners.len(), n as usize);
            let last = BTreeSet::from([n as usize - 1]);
            assert_eq!(owners.get(&id(0)), Some(&last));
            // a face no blend is made again for has none
            assert_eq!(owners.get(&id(2 * n)), None);

            let mut before = Changes::default();
            before.faces.created = (0..n)
                .map(|k| (id(2 * n + k), Origins::new(Vec::new())))
                .collect();
            before.faces.split = (0..n)
                .map(|k| Split {
                    from: id(k),
                    pieces: vec![id(k), id(3 * n + k), id(2 * n + (k + 1) % n)],
                })
                .collect();
            let names = (0..n).map(|k| (id(2 * n + k), id(4 * n + k))).collect();
            let (after, written) = paid(|budget, stop| {
                let mut changes = before.clone();
                rename(&mut changes, (&names, &BTreeMap::new()), (budget, stop))?;
                Ok(changes)
            });
            for (k, (f, origins)) in (0..n).zip(&after.faces.created) {
                assert_eq!(*f, id(2 * n + k));
                assert_eq!(*origins, Origins::new(vec![Origin::Face(id(4 * n + k))]));
            }
            // the named face is no piece of another any more
            assert!(after.faces.split.iter().all(|s| s.pieces.len() == 2));
            (read, written)
        };
        let ((a, b), (c, d)) = (cost(20), cost(40));
        assert!(c <= 2 * a && d <= 2 * b, "{a} {b} {c} {d}");
    }

    /// The edge past the stop's is gone from the top with it. Without a blend on it before, the blend ran
    /// onto it. With one it is that blend's own: found out last, with every edge of the body read, and
    /// paid for like the rest.
    #[test]
    fn a_late_miss_past_the_stop_is_paid() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let ten = Length::from_mm(10.0);
        let made = scx_make::block(&at, [ten; 3], &mut pc.cx(&doc)).unwrap();
        let body = made.body;
        let top = body
            .faces()
            .find(|f| f.uses().all(|u| u.edge().start().point().z > 5.0))
            .unwrap();
        let rim: Vec<EdgeId> = top.uses().map(|u| u.edge().id()).collect();
        let &[asked, near, far, last] = rim.as_slice() else {
            panic!("{rim:?}")
        };
        let mut changes = Changes::default();
        changes.edges.removed = vec![near, far, last];
        changes.edges.removed.sort_unstable();
        let after = Done::<()>::new(body.clone(), changes, Report::empty(0));
        let asks = [BlendAsk {
            edges: vec![asked],
            size: scx_blend::Size::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        }];
        let wall = (body.edge(far).unwrap().fins())
            .map(|n| n.face)
            .find(|&f| f != top.id())
            .unwrap();
        let on = |carried: &[Carried]| {
            paid(|budget, stop| {
                let was = (&body, &Changes::default());
                onto_next((&body, carried), was, &asks, (&after, &[]), (budget, stop))
            })
        };
        let (hit, _) = on(&[]);
        assert_eq!(hit, Some((asked, far)));
        let before = Carried {
            face: wall,
            supports: [top.id(), wall],
            size: AskSize::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
            route: Route::Reblend,
            linked: false,
            picked: false,
            stretches: None,
        };
        let (miss, cost) = on(&[before]);
        assert_eq!(miss, None);
        let fins: usize = body.edges().map(|e| 1 + e.fins().len()).sum();
        assert!(cost > fins as u64, "{cost} {fins}");
    }

    /// Many rounds on one support that is split at each of them, two ends to a round: what became of the
    /// support is read once, and each end asks it of the few faces around it.
    #[test]
    fn a_support_split_at_every_round_is_read_once() {
        let id = FaceId::from_raw;
        let cost = |n: u32| {
            // the support 0 in the pieces n + k, round k's own wall k + 1 and the stops of its ends as
            // they were
            let mut changes = Changes::default();
            changes.faces.split = vec![Split {
                from: id(0),
                pieces: (0..n).map(|k| id(4 * n + k)).collect(),
            }];
            let made = paid(|budget, stop| {
                let index = (changes.faces).kept_index(|w| looked(budget, w, stop))?;
                let mut came = CameOf::new(&index);
                let mut out = Vec::new();
                for k in 0..n {
                    let on_old = BTreeSet::from([id(0), id(1 + k)]);
                    let stops = [id(n + 1 + k), id(2 * n + 1 + k)];
                    let supports = [id(4 * n + k), id(1 + k)];
                    let at_old = BTreeSet::from([id(0), id(1 + k), stops[0]]);
                    came.read(at_old.iter().chain(&on_old).copied(), (&mut *budget, stop))?;
                    for s in stops {
                        let at = BTreeSet::from([supports[0], supports[1], s]);
                        out.push(shared(
                            (&at, supports),
                            (&at_old, &on_old),
                            &came,
                            (&mut *budget, stop),
                        )?);
                    }
                }
                Ok(out)
            });
            // the end at the same stop has it and both supports, the other the supports alone
            let want = [(1, 3), (0, 2)].repeat(n as usize);
            assert_eq!(made.0, want);
            made.1
        };
        let (a, b) = (cost(12), cost(24));
        assert!(b <= 2 * a, "{a} {b}");
    }

    /// One old edge to a wall that is in many pieces now, a new edge to each: every new edge is the old
    /// one's. None is where the wall across was another, and all of them are paid for to say so. So it
    /// is with many old edges, each to a wall of its own that went into the same one.
    #[test]
    fn an_edge_against_many_pieces_is_asked_once_for_each() {
        let (id, edge) = (FaceId::from_raw, EdgeId::from_raw);
        let own = [Some(id(1)), None, Some(id(2))];
        let cost = |n: u32| {
            let mut changes = Changes::default();
            changes.faces.split = vec![Split {
                from: id(3),
                pieces: (0..n).map(|k| id(10 + k)).collect(),
            }];
            // and the walls past them, all of the one face 5
            changes.faces.created = (0..n)
                .map(|k| (id(10 + n + k), Origins::new(vec![Origin::Face(id(5))])))
                .collect();
            let is: Vec<(EdgeId, FaceId)> = (0..n).map(|k| (edge(100 + k), id(10 + k))).collect();
            let ask = |was: &[(EdgeId, FaceId)], is: &[(EdgeId, FaceId)]| {
                paid(|budget, stop| {
                    let index = (changes.faces).kept_index(|w| looked(budget, w, stop))?;
                    let mut came = CameOf::new(&index);
                    same_beside((was, own), (is, own), &mut came, (budget, stop))
                })
            };
            let (hit, one) = ask(&[(edge(1), id(3))], &is);
            assert_eq!(hit, is.iter().map(|&(e, _)| (e, edge(1))).collect());
            let (miss, late) = ask(&[(edge(1), id(5))], &is);
            assert!(miss.is_empty());
            // two edges to the one wall: neither is told
            let (tie, _) = ask(&[(edge(1), id(3)), (edge(2), id(3))], &is);
            assert!(tie.is_empty());
            // the blend's own face is told by its place
            let (blend, _) = ask(&[(edge(1), id(3)), (edge(2), id(1))], &[(edge(9), id(1))]);
            assert_eq!(blend, BTreeMap::from([(edge(9), edge(2))]));
            // as many old edges as new, no two with a face in common
            let far: Vec<(EdgeId, FaceId)> =
                (0..n).map(|k| (edge(200 + k), id(1000 + k))).collect();
            let (none, wide) = ask(&far, &is);
            assert!(none.is_empty());
            [one, late, wide]
        };
        let (a, b) = (cost(12), cost(24));
        assert!(a.iter().zip(&b).all(|(a, b)| *b <= 2 * a), "{a:?} {b:?}");
    }

    /// A long list is paid for as it is put in a set: out of money or stopped, no more of it is read.
    #[test]
    fn a_list_is_paid_as_it_is_put_in_a_set() {
        let ids: Vec<FaceId> = (0..50).map(FaceId::from_raw).collect();
        let (set, cost) = paid(|budget, stop| set_of(ids.iter().copied(), (budget, stop)));
        assert_eq!((set.len(), cost), (50, 50));
        let halt = Stop::new();
        let mut read = 0;
        let some = ids.iter().copied().inspect(|_| {
            read += 1;
            if read == 20 {
                halt.set();
            }
        });
        let out = set_of(some, (&mut Budget::new(u64::MAX), &halt));
        assert!(matches!(out, Err(OffsetError::Stopped)));
        assert_eq!(read, 20);
    }

    /// Two old ends whose best new end is the same one: neither is named, whichever comes first, and a
    /// third keeps its own. Two that share as much are none either.
    #[test]
    fn a_new_end_two_old_ones_claim_is_left_unnamed() {
        let both = [vec![(0, 3), (1, 1)], vec![(0, 2), (1, 1)], vec![(2, 1)]];
        assert_eq!(decided(&both), [None, None, Some(2)]);
        let turned = [both[2].clone(), both[1].clone(), both[0].clone()];
        assert_eq!(decided(&turned), [Some(2), None, None]);
        let tie = [vec![(0, 2), (1, 2)], vec![(1, 5), (0, 2)]];
        assert_eq!(decided(&tie), [None, Some(1)]);
        assert_eq!(decided::<u8>(&[vec![]]), [None]);
    }
}
