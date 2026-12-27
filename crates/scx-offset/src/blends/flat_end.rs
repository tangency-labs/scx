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
    NotHonoured, OffsetError, Origin, Section, Surface, Warning, WarningKind, made_between, rules,
    unsupported,
};
use scx_blend::{
    BlendAsk, BlendEnd, Blended, EdgeExtension, EndAt, EndChoice, EndStyle, EndsNow, EndsShown,
    FlatEnd, SquareEnd,
};
use scx_brep::{Entity, FaceSide, Origins};
use scx_num::vector3d::Vec3;

/// The flat ends of the blend `c` of `body`.
pub(super) fn of(body: &Brep, c: &Carried, cx: &Cx<'_>) -> Result<Vec<FlatEnd>, OffsetError> {
    let [a, b] = c.supports;
    // a corner's ball, or a blend that is gone for good with no supports of its own
    if a == b {
        return Ok(Vec::new());
    }
    read(body, c.face, c.supports, cx)
}

fn read(
    body: &Brep,
    blend: FaceId,
    supports: [FaceId; 2],
    cx: &Cx<'_>,
) -> Result<Vec<FlatEnd>, OffsetError> {
    scx_blend::flat_ends(body, blend, supports, &mut cx.budget(), cx.stop).map_err(spent)
}

/// The square ends of the blend `c` of `body`.
pub(super) fn square(body: &Brep, c: &Carried, cx: &Cx<'_>) -> Result<Vec<SquareEnd>, OffsetError> {
    let [a, b] = c.supports;
    if a == b {
        return Ok(Vec::new());
    }
    scx_blend::square_ends(body, c.face, c.supports, &mut cx.budget(), cx.stop).map_err(spent)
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
    cx: &Cx<'_>,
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
                if read(body, c, [a, b], cx)?.contains(&FlatEnd { face, from }) {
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
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    let mut gone: Vec<FaceId> = carried.iter().map(|c| c.face).collect();
    include(body, carried, &[], &mut gone, cx)?;
    Ok(gone)
}

/// `gone` with the flat ends of `carried`. One that is `picked` itself is refused: it is made
/// again where its round ends, wherever it was asked to go.
pub(super) fn include(
    body: &Brep,
    carried: &[Carried],
    picked: &[FaceId],
    gone: &mut Vec<FaceId>,
    cx: &Cx<'_>,
) -> Result<(), OffsetError> {
    for c in carried {
        let flat = of(body, c, cx)?.into_iter().map(|e| e.face);
        let ends = square(body, c, cx)?;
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
    cx: &Cx<'_>,
) -> Result<Option<Shown>, OffsetError> {
    if c.section == Section::Chord || c.supports[0] == c.supports[1] {
        return Ok(None);
    }
    let flats: Vec<FaceId> = of(body, c, cx)?.iter().map(|x| x.face).collect();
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

/// [`scx_blend::ends_by_choice`] of `e`.
pub(super) fn by_choice(body: &Brep, e: EdgeId, cx: &Cx<'_>) -> Result<bool, OffsetError> {
    scx_blend::ends_by_choice(body, e, &mut cx.budget(), cx.stop).map_err(OffsetError::Reblend)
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
    /// `carried` with what it showed.
    ///
    /// # Errors
    ///
    /// [`BlendWhy::Supports`] where one edge is of two rounds that no one choice made.
    pub(super) fn of<'a>(
        moved: &Brep,
        asks: &[BlendAsk],
        whose: impl Fn(EdgeId) -> Option<&'a Vec<FaceId>>,
        (carried, shown): (&[Carried], &[Option<Shown>]),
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
                    Some(Some(Shown::Nothing)) if by_choice(moved, e, cx)? => {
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
    cx: &Cx<'_>,
) -> Result<(), OffsetError> {
    for c in carried {
        let was = of(body, c, cx)?;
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
            now.extend(of(&out.body, &again, cx)?);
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

/// Names each square end of `out`, and its edges, for the one it was on `body`: that of the same
/// blend made again, facing the same way. Gives the square ends of the blends made again, which are
/// no blends themselves.
pub(super) fn name_square<K>(
    body: &Brep,
    carried: &[Carried],
    new: &[(FaceId, Vec<FaceId>)],
    out: &mut Done<K>,
    cx: &Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let made: Vec<FaceId> = new.iter().map(|(f, _)| *f).collect();
    let now =
        scx_blend::square_ends_of(&out.body, &made, &mut cx.budget(), cx.stop).map_err(spent)?;
    for c in carried {
        let was = square(body, c, cx)?;
        let ours = |end: &&SquareEnd| {
            new.iter()
                .any(|(f, of)| *f == end.blend && of.contains(&c.face))
        };
        for old in was {
            let mut on = now
                .iter()
                .filter(ours)
                .filter(|n| n.away.dot(old.away) > 0.0);
            let (Some(end), None) = (on.next(), on.next()) else {
                continue;
            };
            let edges = same_edges(body, out, (&old, end));
            let faces = &mut out.changes.faces;
            let last = old.over.zip(end.over);
            for (from, to) in std::iter::once((old.face, end.face)).chain(last) {
                if let Some((_, origins)) = faces.created.iter_mut().find(|(f, _)| *f == to) {
                    *origins = Origins::new(vec![Origin::Face(from)]);
                }
                faces.split.retain_mut(|split| {
                    if split.from != from {
                        split.pieces.retain(|&f| f != to);
                    }
                    split.pieces.len() >= 2
                });
            }
            for (e, origins) in &mut out.changes.edges.created {
                if let Some(&(_, from)) = edges.iter().find(|(x, _)| x == e) {
                    *origins = Origins::new(vec![Origin::Edge(from)]);
                }
            }
        }
    }
    Ok(now.iter().flat_map(SquareEnd::faces).collect())
}

/// The edges of the square end `now` of `out`, its last piece's among them, each with the edge of
/// `old` on `body` it is: with the blend, or with what the same face became, where one edge alone is.
fn same_edges<K>(
    body: &Brep,
    out: &Done<K>,
    (old, now): (&SquareEnd, &SquareEnd),
) -> Vec<(EdgeId, EdgeId)> {
    let beside = |b: &Brep, end: FaceId| -> Vec<(EdgeId, FaceId)> {
        let uses = b.face(end).into_iter().flat_map(scx_brep::Face::uses);
        uses.flat_map(|u| {
            let e = u.edge();
            e.fins().map(|n| (e.id(), n.face)).collect::<Vec<_>>()
        })
        .filter(|&(_, f)| f != end)
        .collect()
    };
    // the blend's own faces, told by their place in it and not by a name
    let own = |end: &SquareEnd, f: FaceId| -> Option<usize> {
        [Some(end.blend), end.over, Some(end.face)]
            .iter()
            .position(|&x| x == Some(f))
    };
    let mut out_of = Vec::new();
    let last = old.over.zip(now.over);
    for (from, to) in std::iter::once((old.face, now.face)).chain(last) {
        let was = beside(body, from);
        for (e, g) in beside(&out.body, to) {
            let mut same = was.iter().filter(|&&(_, h)| {
                own(now, g) == own(old, h)
                    && (own(now, g).is_some() || out.changes.faces.kept(h).contains(&g))
            });
            if let (Some(&(o, _)), None) = (same.next(), same.next())
                && !out_of.iter().any(|&(x, _)| x == e)
            {
                out_of.push((e, o));
            }
        }
    }
    out_of
}
