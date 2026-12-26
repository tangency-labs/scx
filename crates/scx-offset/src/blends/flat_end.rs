// Written for solidcorex. Apache-2.0.
//! The flat ends of the blends that follow a move ([`scx_blend::flat_ends`], row `PF9454`): each
//! comes off with its blend, is made again with it, and tells how the blend's end was made.
//!
//! A round with a flat end is asked again with [`SurfaceExtension::Tangent`], every other with
//! [`SurfaceExtension::Follow`]. Where a round's edge had no end that the choice decides and has
//! one after the move (the log it stood on, now cut flush with it), the body tells neither: the
//! end follows the face and the result says so on the round.

use super::{
    BTreeMap, BTreeSet, BlendWhy, BodyqError, Brep, Carried, Cx, Done, EdgeId, FaceId, Length,
    OffsetError, Origin, Section, Surface, Warning, WarningKind, made_between, rules, unsupported,
};
use scx_blend::{BlendAsk, Blended, FlatEnd, SurfaceExtension};
use scx_brep::{Entity, Origins};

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
    scx_blend::flat_ends(body, blend, supports, &mut cx.budget(), cx.stop).map_err(|e| match e {
        BodyqError::Cancelled => OffsetError::Stopped,
        _ => OffsetError::Exhausted,
    })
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
        for end in of(body, c, cx)? {
            if picked.contains(&end.face) {
                return Err(unsupported(c.face, BlendWhy::Supports));
            }
            if !gone.contains(&end.face) {
                gone.push(end.face);
            }
        }
    }
    Ok(())
}

/// What a blend that follows showed of its end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Shown {
    /// The choice its end was made by.
    Made(SurfaceExtension),
    /// No end the choice decides.
    Nothing,
}

/// What the round `c` of `body` showed, `sharp` the body with the blends off and nothing moved.
/// `None` for a chamfer, whose end is one under either choice.
pub(super) fn shown<K>(
    body: &Brep,
    sharp: &Done<K>,
    c: &Carried,
    cx: &Cx<'_>,
) -> Result<Option<Shown>, OffsetError> {
    if c.section == Section::Chord || c.supports[0] == c.supports[1] {
        return Ok(None);
    }
    if !of(body, c, cx)?.is_empty() {
        return Ok(Some(Shown::Made(SurfaceExtension::Tangent)));
    }
    for e in made_between(body, &sharp.body, &sharp.changes, c.supports) {
        if by_choice(&sharp.body, e, cx)? {
            return Ok(Some(Shown::Made(SurfaceExtension::Follow)));
        }
    }
    Ok(Some(Shown::Nothing))
}

/// [`scx_blend::ends_by_choice`] of `e`.
pub(super) fn by_choice(body: &Brep, e: EdgeId, cx: &Cx<'_>) -> Result<bool, OffsetError> {
    scx_blend::ends_by_choice(body, e, &mut cx.budget(), cx.stop).map_err(OffsetError::Reblend)
}

/// The choice the rounds made again are asked with.
pub(super) struct Ends {
    /// [`scx_blend::BlendOptions::surface_extension`].
    pub(super) extension: SurfaceExtension,
    /// The edges whose end the choice decides now and did not before, each with the round it is of.
    untold: Vec<(EdgeId, FaceId)>,
}

impl Ends {
    /// The choice for `asks` on `moved`, whose edges are of the rounds `whose` gives, each of
    /// `carried` with what it showed.
    ///
    /// # Errors
    ///
    /// [`BlendWhy::Supports`] where rounds made by either choice are asked together: one blend
    /// has one choice.
    pub(super) fn of<'a>(
        moved: &Brep,
        asks: &[BlendAsk],
        whose: impl Fn(EdgeId) -> Option<&'a Vec<FaceId>>,
        (carried, shown): (&[Carried], &[Option<Shown>]),
        cx: &Cx<'_>,
    ) -> Result<Self, OffsetError> {
        let mut choice: Option<SurfaceExtension> = None;
        let mut untold = Vec::new();
        for &e in asks.iter().flat_map(|a| &a.edges) {
            let of = |f: &FaceId| carried.iter().position(|c| c.face == *f);
            for (i, &face) in whose(e)
                .into_iter()
                .flatten()
                .filter_map(|f| Some((of(f)?, f)))
            {
                let one = match shown.get(i) {
                    Some(Some(Shown::Made(x))) => *x,
                    Some(Some(Shown::Nothing)) if by_choice(moved, e, cx)? => {
                        untold.push((e, face));
                        SurfaceExtension::Follow
                    }
                    _ => continue,
                };
                if choice.replace(one).is_some_and(|x| x != one) {
                    return Err(unsupported(face, BlendWhy::Supports));
                }
            }
        }
        Ok(Self {
            extension: choice.unwrap_or(SurfaceExtension::Follow),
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
            return Ok(Vec::new());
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
