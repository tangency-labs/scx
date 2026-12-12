// Written for solidcorex. Apache-2.0.
//! Offset with blends (research 80 §6g, row `OF6`): a blend touched by the offset is carried
//! with its recorded [`Size`] and [`Section`], never pushed to a circle.
//!
//! **Which faces are blends.** A face whose surface is a stored blend definition
//! ([`Definition::Blend`]), its supports the faces across its edges that lie on the
//! definition's two support surfaces; and an analytic round (a cylinder between two faces it is
//! tangent to along its rulings, or a torus between two faces it is tangent to along its
//! circles, `scx_local`'s `LO6` predicate, alone or in a chain of rounds), a circle of the cylinder's
//! radius or the torus's minor radius, when one of its supports is asked (the torus since the
//! pin's #22859, and only when the torus is not asked itself, its offset being a torus: the
//! rounded flat of a ball moves, its round made again on the moved flat and the ball). Every other face is offset as
//! an ordinary face (and a procedural one stays the executive's
//! [`OffsetUnsupported::Kind`]).
//!
//! **The route, by case** (80 Q5). With `d1`, `d2` the supports' distances (zero for an
//! unasked one):
//!
//! - `d1 = d2 = d ≠ 0`: the blend face is offset by `d`. A cylinder round asked itself at
//!   `d` whose offset radius `r'` is above zero is offset in place as an ordinary face, as the
//!   pin's extended offset offsets every face of a shell: its offset is the cylinder at `r'`,
//!   the same round the exact route below makes. Otherwise a constant circle is the exact
//!   route: the ball of the offset radius `r'` rolling on the moved supports with the old
//!   spine has, as its feet, the old feet moved by `d` along the normals, so it *is* the
//!   offset of the round; it is made again on the moved supports at `r'` (zero or less
//!   leaves the edge sharp, the extended join's truth). A stored round's `r'` is the
//!   identity `r - s_0 d` of [`scx_surface::blend::Blend::offset`], read off its definition,
//!   never by offsetting its surface: a round whose net is not rebuilt (a plane and a
//!   cylinder at a slant, the pin's #22985) would offset to a procedural offset whose
//!   certification costs minutes and is no blend. Any other round (a chord's width or a
//!   conic section) is moved in place, its points along its normals, on a fitted net
//!   ([`crate::moved_round`]). A stored chamfer asked itself at `d` is offset as an ordinary
//!   face on its net, as the pin offsets a `ProceduralBlend` as its net (its
//!   `get_create_extended_surface` and `replace_implicit_offsets`; row `PF770`, #24797): the
//!   offset of a chord section is no chord of the moved supports. One not asked, and a smooth
//!   round, are not: [`BlendWhy::NotExact`].
//! - Otherwise (one support moves, or neither and an end face does): the blend is removed
//!   ([`scx_local::delete_faces`], `LO5`), the other faces are offset as without blends, and
//!   the blend is made again on the supports' new edge at its recorded size and section
//!   ([`scx_blend::blend`]): a G2 round stays G2, a conic keeps its `ρ`.
//!
//! A blend face asked with a distance other than both its supports' is
//! [`BlendWhy::Distance`]: its offset alone is no blend of its supports.
//!
//! **Cost.** The scan for stored blends reads each asked face's neighbours' surface kinds; an
//! analytic round adds `LO6`'s tangency proofs only when one of its rulings' (or circles')
//! faces is asked.
//! A body with neither does no more work than before.

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::{BlendAsk, Size as AskSize};
use scx_brep::op::{Cx, Done, Report, record_owed};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, Origin, VertexId};
use scx_brep::{Changes, Entity};
use scx_curve::Curve;
use scx_local::Offsetting;
use scx_local::blend::{Identified, Recognised, RoundKind};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, Section, Size};
use scx_surface::{Definition, Surface, same_surface};

use crate::error::{
    BlendWhy, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported,
};
use crate::faces::{offset_surfaces, offsets_by};
use crate::join::{Offset, extend_resolved, gate};

/// A blend face the offset carries, and how.
#[derive(Debug, Clone)]
struct Carried {
    face: FaceId,
    supports: [FaceId; 2],
    /// The recorded size, as the blend asks it.
    size: AskSize,
    section: Section,
    route: Route,
    /// One of a chain of rounds, made again in one ask with the others.
    linked: bool,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Route {
    /// Made again on the supports' new edge at the recorded size and section.
    Reblend,
    /// A constant circle made again at the offset radius; `None` where it collapses.
    Exact(Option<Length>),
    /// Any other round, moved in place along its normals ([`crate::moved_round`]).
    Moved(Length),
}

/// How the asked faces move, for the blends that follow them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Moves {
    /// Each offset by its distance (module docs' routes).
    Offset,
    /// Each turned onto a new surface (a draft): a blend beside one, rolled on the old surface,
    /// lies off the new one, so every blend that follows is made again.
    Turned,
}

/// The blends `asks` touch, routed (module docs); empty where there are none, so the
/// executive runs as without blends. Under [`Moves::Turned`] the distances are not read and
/// an asked face is never carried.
fn found(
    body: &Brep,
    asks: &[(FaceId, Length)],
    moves: Moves,
    cx: &mut Cx<'_>,
) -> Result<Vec<Carried>, OffsetError> {
    let asked: BTreeMap<FaceId, Length> = asks.iter().copied().collect();
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    for &(id, _) in asks {
        let Some(face) = body.face(id) else { continue };
        near.insert(id);
        for u in face.uses() {
            near.extend(u.edge().fins().map(|f| f.face));
        }
    }
    let mut out: Vec<Carried> = Vec::new();
    // The rounds of chains, carried together.
    let mut linked: BTreeSet<FaceId> = BTreeSet::new();
    // Under a turn a chain's rounds off the asked faces come off with it too (row `PF736`):
    // they are read after the faces near the asks, as they are found.
    // Under an offset a chain's rounds off the asked faces come off with the rounds that
    // follow them (the pin's mitred groups, row `PF1381`): read again once linked.
    let mut todo: Vec<FaceId> = near.into_iter().collect();
    let mut again: BTreeSet<FaceId> = BTreeSet::new();
    let mut next = 0;
    loop {
        for &g in &linked {
            let waiting = todo.get(next..).is_some_and(|t| t.contains(&g));
            let read = out.iter().any(|c| c.face == g);
            if !waiting && !read && (!todo.contains(&g) || again.insert(g)) {
                todo.push(g);
            }
        }
        let Some(&f) = todo.get(next) else { break };
        next += 1;
        let Some(face) = body.face(f) else { continue };
        if moves == Moves::Turned && asked.contains_key(&f) {
            continue;
        }
        match (moves == Moves::Offset)
            .then(|| in_place(body, f, &asked, cx))
            .transpose()?
            .flatten()
        {
            Some(InPlace::Ordinary) => continue,
            Some(InPlace::Moved { supports, size, d }) => {
                out.push(Carried {
                    face: f,
                    supports,
                    size,
                    section: Section::Circle,
                    route: Route::Moved(d),
                    linked: false,
                });
                continue;
            }
            None => {}
        }
        let read = match face.surface() {
            Surface::Procedural(p) => match p.definition() {
                Definition::Blend(b) => stored(body, f, b.base().blend())?,
                _ => None,
            },
            Surface::Cylinder(c) => {
                analytic(body, f, c.radius(), (&asked, moves, &mut linked), cx)?
            }
            // An asked torus is offset as itself (its offset is a torus), as before #22859.
            Surface::Torus(t) if !asked.contains_key(&f) => {
                analytic(body, f, t.minor(), (&asked, moves, &mut linked), cx)?
            }
            // A NURBS round beside a moved face follows it as the pin's offset follows one
            // (row `PF1448`); only under an offset, and never asked itself.
            Surface::Nurbs(_) if moves == Moves::Offset && !asked.contains_key(&f) => {
                sampled(body, f, &asked, cx)?
            }
            _ => None,
        };
        let Some((supports, size, section)) = read else {
            continue;
        };
        let d = |g: FaceId| asked.get(&g).map_or(0.0, |l| l.mm());
        let (d1, d2) = (d(supports[0]), d(supports[1]));
        if let Some(db) = asked.get(&f)
            && (db.mm() != d1 || db.mm() != d2)
        {
            // A cylinder round asked with one support at its distance and the other unasked
            // (a shell's open face) is offset in place as an ordinary face, as the pin's
            // extended offset offsets every face of a shell: where the unasked support is
            // tangent to it along a ruling, the two stay parallel and apart, and the step
            // wall closes them (`scx_local` replace `step`, the pin's WR-530 addendum, PF70).
            // One whose offset radius is zero or less collapses: it is taken off and not
            // made again, the moved support meeting the one that stays at a sharp edge (the
            // extended join's truth, as for `r' <= 0` below).
            let db = db.mm();
            if moves == Moves::Offset
                && let Surface::Cylinder(c) = face.surface()
                && ((d1 == db && d2 == 0.0) || (d1 == 0.0 && d2 == db))
            {
                if c.radius().mm() + c.sense().sign() * db <= 0.0 {
                    out.push(Carried {
                        face: f,
                        supports,
                        size,
                        section,
                        route: Route::Exact(None),
                        linked: linked.contains(&f),
                    });
                }
                continue;
            }
            return Err(unsupported(f, BlendWhy::Distance));
        }
        let route = if moves == Moves::Offset && d1 == d2 && d1 != 0.0 {
            // A chain is made again whole, at one size.
            if linked.contains(&f) {
                return Err(unsupported(f, BlendWhy::Chain));
            }
            let d = Length::from_mm(d1);
            match (section, &size) {
                (Section::Circle, AskSize::Radius(_)) => {
                    Route::Exact(exact_radius(body, f, d, cx)?)
                }
                // asked itself (at `d`, the distance check above): offset on its net, as
                // the pin's (module docs)
                // perf: #24797 at y 45 now reaches the replacement and its later checks and is
                // refused Exhausted after about 450 s, where it was refused NotExact here at
                // once (row PF1677, SD106); at y 40 it builds at 3.1x the pin's op, mostly the
                // offset nets' enclosures (SD110, docs/13)
                // A smooth (Gn) round asked itself likewise: its offset is no Gn round of the
                // moved supports, and the pin offsets its `ProceduralBlend` as its net (PF2002).
                (Section::Chord | Section::Smooth { .. }, _) if asked.contains_key(&f) => {
                    continue;
                }
                (Section::Chord | Section::Smooth { .. }, _) => {
                    return Err(unsupported(f, BlendWhy::NotExact));
                }
                _ => Route::Moved(d),
            }
        } else {
            Route::Reblend
        };
        // An asked analytic round whose offset is a round (`r' > 0`) is offset in place as an
        // ordinary face, as the pin's extended offset offsets it (its offset is the cylinder
        // at `r'`); only a collapsing one is taken off. A stored blend has no offset surface
        // of its own and is made again.
        if let Route::Exact(Some(_)) = route
            && asked.contains_key(&f)
            && matches!(face.surface(), Surface::Cylinder(_))
        {
            continue;
        }
        out.push(Carried {
            face: f,
            supports,
            size,
            section,
            route,
            linked: linked.contains(&f),
        });
    }
    if let Some(&left) = linked.iter().find(|l| out.iter().all(|c| c.face != **l)) {
        return Err(unsupported(left, BlendWhy::Chain));
    }
    // Under an offset, blends that meet each other are carried as one only as a chain of
    // rounds. Under a turn each is made again at its own size on the turned body, the asks in
    // one blend that meets them as it meets rounds asked apart, as the pin's `collect` takes
    // each blend beside a moved face alone and puts each back at its own size (row `PF2807`:
    // #26102's bracket with root rounds of unequal radii, the body turned first and rounded
    // after).
    let faces: BTreeSet<FaceId> = out.iter().map(|c| c.face).collect();
    for c in out.iter().filter(|_| moves == Moves::Offset) {
        let Some(face) = body.face(c.face) else {
            continue;
        };
        for u in face.uses() {
            if u.edge().fins().any(|n| {
                n.face != c.face
                    && faces.contains(&n.face)
                    && !(linked.contains(&c.face) && linked.contains(&n.face))
            }) {
                return Err(unsupported(c.face, BlendWhy::Chain));
            }
        }
    }
    Ok(out)
}

/// How a round moved alike with its supports is offset in place ([`in_place`]).
enum InPlace {
    /// A cylinder or torus: offset as an ordinary face, its offset the same kind at `r'`.
    Ordinary,
    /// A stored constant circle that meets another such round ([`meets_round`]): moved along
    /// its normals onto a fitted net ([`crate::moved_round`]), its rails the moved edges, as a
    /// round with no closed form is. One that meets none is remade exactly at `r'` instead.
    Moved {
        supports: [FaceId; 2],
        size: AskSize,
        d: Length,
    },
}

/// Whether the round `f` is offset in place, and how: it is asked at a distance `d`, its
/// supports (the faces along its sides: across a cylinder's rulings or a torus's circles, or
/// a stored blend's two support faces) are asked at the same `d`, and its offset by `d` is a
/// round of radius above zero (a cylinder or torus at `r'`, a stored constant circle at
/// `r - s_0 d`, [`exact_radius`]). The ball of radius `r'` on the moved supports is the round
/// moved, so nothing is made again: the pin's extended offset offsets every face of a shell
/// as itself (#23070), and a round that meets other rounds so moved (a chain, or a corner's
/// stored blend) is no chain to carry. A face across an end (a shell's opening) is not read.
/// A collapsing round is not offset in place: it is taken off and the edge made again (the
/// routes above). Decided from the asks and the round's own offset radius, before any face
/// is built.
fn in_place(
    body: &Brep,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    cx: &mut Cx<'_>,
) -> Result<Option<InPlace>, OffsetError> {
    let (Some(face), Some(&d)) = (body.face(f), asked.get(&f)) else {
        return Ok(None);
    };
    if d.mm() == 0.0 {
        return Ok(None);
    }
    let at_d = |g: FaceId| asked.get(&g).is_some_and(|e| e.mm() == d.mm());
    let how = match face.surface() {
        Surface::Cylinder(_) | Surface::Torus(_) => {
            let mut sides = face
                .uses()
                .filter(|u| rules(face.surface(), u.edge().shape()))
                .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
                .filter(|&g| g != f)
                .peekable();
            (sides.peek().is_some() && sides.all(at_d)).then_some(InPlace::Ordinary)
        }
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) => {
                let blend = b.base().blend();
                if blend.section() == Section::Circle && matches!(blend.size(), Size::Constant(_)) {
                    // Alone, the exact route remakes it at `r'`; only one that meets
                    // another round (a corner of a chain) is moved in place.
                    stored(body, f, blend)?
                        .filter(|(supports, _, _)| supports.iter().all(|&g| at_d(g)))
                        .filter(|(supports, _, _)| meets_round(body, f, *supports, at_d))
                        .map(|(supports, size, _)| InPlace::Moved { supports, size, d })
                } else {
                    None
                }
            }
            _ => None,
        },
        _ => None,
    };
    let Some(how) = how else { return Ok(None) };
    Ok(exact_radius(body, f, d, cx)?.map(|_| how))
}

/// Whether the round `f` meets, across an edge to a face other than its `supports`, a round
/// asked at the same distance (`at_d`): a cylinder, a torus or a stored blend. Read from the
/// faces' surface kinds and the asks.
fn meets_round(
    body: &Brep,
    f: FaceId,
    supports: [FaceId; 2],
    at_d: impl Fn(FaceId) -> bool,
) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    face.uses()
        .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
        .filter(|g| *g != f && !supports.contains(g) && at_d(*g))
        .any(|g| {
            body.face(g).is_some_and(|n| match n.surface() {
                Surface::Cylinder(_) | Surface::Torus(_) => true,
                Surface::Procedural(p) => matches!(p.definition(), Definition::Blend(_)),
                _ => false,
            })
        })
}

fn unsupported(face: FaceId, why: BlendWhy) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Blend { face, why })
}

pub(crate) type Read = Option<([FaceId; 2], AskSize, Section)>;

/// A stored blend's supports (the faces across its edges on the definition's support
/// surfaces, one face each) and its size as the blend asks it.
pub(crate) fn stored(body: &Brep, f: FaceId, blend: &Blend) -> Result<Read, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let mut on: [BTreeSet<FaceId>; 2] = [BTreeSet::new(), BTreeSet::new()];
    let res = body.resolution();
    let own = face.bounding_box();
    for u in face.uses() {
        for n in u.edge().fins().filter(|n| n.face != f) {
            let Some(g) = body.face(n.face) else { continue };
            // The two faces' reach: where a support's surface must agree with the face's.
            // Without a box only the same record is the same surface.
            let over = g.bounding_box().zip(own).map(|(a, b)| a.union(b));
            for (k, s) in blend.supports().iter().enumerate() {
                // One point set, whatever frame: a support whose face had its seam turned
                // about its axis (the shell's seam step) is the same cylinder on another
                // frame, so its round is still this body's.
                if over.as_ref().map_or_else(
                    || g.surface() == s.surface(),
                    |o| same_surface(g.surface(), s.surface(), o, res),
                ) && let Some(set) = on.get_mut(k)
                {
                    set.insert(n.face);
                }
            }
        }
    }
    let [a, b] = on;
    let (Some(&s1), Some(&s2)) = (a.first(), b.first()) else {
        // Its supports are not beside it: not this body's blend; an ordinary face.
        return Ok(None);
    };
    if a.len() != 1 || b.len() != 1 || s1 == s2 {
        return Err(unsupported(f, BlendWhy::Supports));
    }
    let size = match blend.size() {
        Size::Constant(r) => AskSize::Radius(r),
        Size::ChordWidth(w) => AskSize::ChordWidth(w),
        _ => return Err(unsupported(f, BlendWhy::Size)),
    };
    Ok(Some(([s1, s2], size, blend.section())))
}

/// An analytic round (`LO6`, a chain of this one cylinder or torus) when a face across one of
/// its rulings (a cylinder's lines, a torus's circles) is asked; its supports are those
/// faces, its size the radius of its section. The chain may be of several rounds (put in
/// `linked`), none asked, each on an asked face. Under [`Moves::Turned`] they each lie on one
/// flat that stays instead, and those on no asked face come off and are made again with the
/// rest (row `PF736`): the body turned first and rounded after, its rounds mitred again where
/// a turned side meets one that stays.
fn analytic(
    body: &Brep,
    f: FaceId,
    radius: Length,
    (asked, moves, linked): (&BTreeMap<FaceId, Length>, Moves, &mut BTreeSet<FaceId>),
    cx: &mut Cx<'_>,
) -> Result<Read, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let surface = face.surface();
    let mut across: BTreeSet<FaceId> = BTreeSet::new();
    for u in face.uses().filter(|u| rules(surface, u.edge().shape())) {
        for n in u.edge().fins().filter(|n| n.face != f) {
            if body.face(n.face).is_some_and(|g| g.surface() != surface) {
                across.insert(n.face);
            }
        }
    }
    // A round of a chain read from another of its rounds comes off with it, on an asked face or
    // not (rows `PF736` under a turn, `PF1381` under an offset).
    let carried = linked.contains(&f);
    if !carried && !across.iter().any(|g| asked.contains_key(g)) {
        return Ok(None);
    }
    // A round of a chain read from another of its rounds is proved already.
    if linked.contains(&f) {
        across.retain(|g| !linked.contains(g));
    } else {
        let chain = match scx_local::blend::identify(body, f, cx) {
            // A NURBS round read from samples is not offset as a round (yet): offset it as
            // the face it is, as before NURBS rounds were read.
            Ok(Recognised::Found(chain)) if !matches!(chain.how(), Identified::Sampled) => chain,
            Ok(_) => return Ok(None),
            Err(e) => return Err(OffsetError::Local(e)),
        };
        debug_assert!(matches!(
            chain.how(),
            Identified::ByPredicate | Identified::Certified
        ));
        let rounds = chain
            .kinds()
            .iter()
            .all(|k| matches!(k, RoundKind::Cylinder | RoundKind::Torus));
        // Under a turn a round of the chain that is asked is a drafted face, never carried:
        // the chain that follows is the rest of it (the pin's `collect` reads each blend beside
        // a moved face alone and skips the moved ones; #26102, the gusset's base root round
        // beside its drafted wall root round, row `PF2680`).
        let members: Vec<FaceId> = chain
            .faces()
            .iter()
            .copied()
            .filter(|g| moves == Moves::Offset || !asked.contains_key(g))
            .collect();
        let alone = members == [f];
        // A chain asked whole (a shell's rounds beside the face that stays) is offset round by
        // round, each as itself or dropped, as the pin's extended offset offsets every asked
        // face: its rounds are not carried together.
        let whole = members.iter().all(|g| asked.contains_key(g));
        if !rounds || (!whole && members.iter().any(|g| *g != f && asked.contains_key(g))) {
            return Err(unsupported(f, BlendWhy::Chain));
        }
        if !alone && !whole {
            across.retain(|g| !members.contains(g));
            let stays = across.iter().find(|g| !asked.contains_key(g));
            // Each of the chain's rounds lies on an asked face; under a turn also on the one
            // that stays, which the others lean against. The rounds end on two faces, or on none
            // in a ring: a further one is a hole's or a pocket's in the rounds, which the heal
            // does not close. Nor does it where they end on a round that is none of the chain's,
            // a cut in its contacts. It is not asked to.
            let mut sides: BTreeSet<FaceId> = BTreeSet::new();
            let mut ends: BTreeSet<FaceId> = BTreeSet::new();
            let mut ring = true;
            for g in members.iter().filter_map(|g| body.face(*g)) {
                let mut near: BTreeSet<FaceId> = BTreeSet::new();
                // the faces along its own sides, across its rulings
                let mut own: BTreeSet<FaceId> = BTreeSet::new();
                for u in g.uses() {
                    let ruling = rules(g.surface(), u.edge().shape());
                    let on = if ruling { &mut sides } else { &mut ends };
                    for n in u.edge().fins().filter(|n| n.face != g.id()) {
                        near.insert(n.face);
                        on.insert(n.face);
                        if ruling {
                            own.insert(n.face);
                        }
                    }
                }
                // Under an offset the rounds that follow an asked face take the rest of the
                // chain off with them, and the chain is made again on the moved body, as the
                // pin's mitred group comes off whole (row `PF1381`). Under a turn each leans on
                // the flat that stays, or lies between turned faces only (made again on their
                // new edge, as the pin's `collect` takes a round beside moved faces; #26102's
                // wall root round, row `PF2680`), and the whole chain comes off and is made
                // again on the turned body, as the body turned first and rounded after (row
                // `PF736`).
                let between_turned = !own.is_empty() && own.iter().all(|n| asked.contains_key(n));
                if moves == Moves::Turned
                    && !stays.is_some_and(|s| near.contains(s))
                    && !between_turned
                {
                    return Err(unsupported(f, BlendWhy::Chain));
                }
                ring &= near.iter().filter(|n| members.contains(n)).count() > 1;
            }
            ends.retain(|n| !sides.contains(n) && !members.contains(n));
            let cut = |n: &FaceId| {
                body.face(*n).is_some_and(|g| {
                    g.uses().any(|u| {
                        rules(g.surface(), u.edge().shape())
                            && u.edge().fins().any(|o| asked.contains_key(&o.face))
                    })
                })
            };
            if moves == Moves::Offset
                && (ends.len() > if ring { 0 } else { 2 } || ends.iter().any(cut))
            {
                return Err(unsupported(f, BlendWhy::Chain));
            }
            linked.extend(members.iter().copied());
        }
    }
    let mut it = across.iter().copied();
    let (Some(s1), Some(s2), None) = (it.next(), it.next(), it.next()) else {
        return Err(unsupported(f, BlendWhy::Supports));
    };
    Ok(Some(([s1, s2], AskSize::Radius(radius), Section::Circle)))
}

/// A NURBS face beside an asked face read as a round at samples, the pin's way (its
/// `OffsetFacesExecutive::collect`, through `identify_fillet`; row `PF1448`): a round alone
/// (no other round across its ends), its ribs rational arcs of one radius, between two faces
/// that meet at an angle. It is taken off and made again at that radius on its supports' new
/// edge, as the pin puts it back; the body is recorded owing [`Owed::FilletRibs`] (in
/// [`follow`]), the proof that its ribs between the samples are the round's.
///
/// Every other reading leaves it an ordinary face, as before NURBS rounds were followed: a
/// face that is no round, a chain, a round of another section or of a varying radius, one
/// whose supports are not two, and a half round between parallel faces (the pin's
/// `at_an_angle`, which skips it too). The pin refuses the chains and other sections
/// (`OffsetFacesRefusal::Unsupported`); scx keeps its ordinary offset there, so no case that
/// built before refuses.
///
/// **Cost.** Only a NURBS face across an edge of an asked face is read: `identify`'s sampled
/// test (its rails' tangency proofs and its ribs at the knots), and for a round two
/// inversions onto it.
fn sampled(
    body: &Brep,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    cx: &mut Cx<'_>,
) -> Result<Read, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let beside = face.uses().any(|u| {
        u.edge()
            .fins()
            .any(|n| n.face != f && asked.contains_key(&n.face))
    });
    if !beside {
        return Ok(None);
    }
    let chain = match scx_local::blend::identify(body, f, cx) {
        Ok(Recognised::Found(chain)) => chain,
        Ok(_) => return Ok(None),
        Err(e) => return Err(OffsetError::Local(e)),
    };
    let ([g], [Some(radius)], [on]) = (chain.faces(), chain.circles(), chain.supports()) else {
        return Ok(None);
    };
    let mut on = on.iter().copied();
    let (Some(s1), Some(s2), None) = (on.next(), on.next(), on.next()) else {
        return Ok(None);
    };
    if *g != f || !(asked.contains_key(&s1) || asked.contains_key(&s2)) {
        return Ok(None);
    }
    // The pin's `at_an_angle`: the round's normals at its two rails, within its 2 degree
    // tangency (`TANGENCY_TOL_DEG`) of parallel either way, are a half round's.
    let (n1, n2) = (rail_normal(body, f, s1, cx)?, rail_normal(body, f, s2, cx)?);
    let limit = fmath::cos(PIN_TANGENCY_DEG.to_radians());
    let cos = n1.dot(n2);
    if !(cos > -limit && cos < limit) {
        return Ok(None);
    }
    Ok(Some((
        [s1, s2],
        AskSize::Radius(Length::from_mm(*radius)),
        Section::Circle,
    )))
}

/// The pin's offset rail tangency, degrees (`offset_faces::TANGENCY_TOL_DEG`).
pub(crate) const PIN_TANGENCY_DEG: f64 = 2.0;

/// The normal of the round `f` at the middle of an edge it shares with `support` (one of its
/// rails), as the pin reads it at a rail's middle.
///
/// # Errors
///
/// [`BlendWhy::NoSection`] where the point does not invert onto the round, as the pin refuses
/// (`BlendSectionNotFound`).
pub(crate) fn rail_normal(
    body: &Brep,
    f: FaceId,
    support: FaceId,
    cx: &Cx<'_>,
) -> Result<Vec3, OffsetError> {
    let no_section = || unsupported(f, BlendWhy::NoSection);
    let face = body.face(f).ok_or_else(no_section)?;
    let edge = face
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.fins().any(|n| n.face == support))
        .ok_or_else(no_section)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(no_section());
    };
    let p = curve.point(interval.min() + interval.length() / 2.0);
    let surface = face.surface();
    let foot = surface
        .invert(p, None, None, &mut cx.budget(), cx.stop)
        .map_err(|_| no_section())?;
    surface
        .normal(foot.foot().at, [Approach::Above; 2])
        .map(scx_num::math::UnitVec3::as_vec)
        .ok_or_else(no_section)
}

/// Whether an edge of a round runs along it, as its contacts do: a line of a cylinder, a circle
/// of a torus.
pub(crate) fn rules(round: &Surface, edge: &EdgeShape) -> bool {
    match (round, edge) {
        (Surface::Cylinder(_), EdgeShape::Curve { curve, .. }) => matches!(curve, Curve::Line(_)),
        (Surface::Torus(_), EdgeShape::Curve { curve, .. }) => matches!(curve, Curve::Circle(_)),
        _ => false,
    }
}

/// A constant round's radius offset by `along` along its own normal: `r - s_0 along`, the
/// first support's side `s_0` (module docs); `None` for a round whose size varies.
pub(crate) fn round_radius(blend: &Blend, along: f64) -> Option<f64> {
    let Size::Constant(r) = blend.size() else {
        return None;
    };
    let [s0, _] = blend.supports();
    Some(r.mm() - s0.side().sign() * along)
}

/// The radius of a constant circular round offset by `d` away from the material, `None`
/// where it collapses.
fn exact_radius(
    body: &Brep,
    f: FaceId,
    d: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Length>, OffsetError> {
    // A stored constant circle: `r - s_0 d`, `d` along the round's own normal (module docs).
    if let Some(Surface::Procedural(p)) = body.face(f).map(scx_brep::Face::surface)
        && let Definition::Blend(b) = p.definition()
    {
        let blend = b.base().blend();
        if !matches!(blend.size(), Size::Constant(_)) {
            return Err(unsupported(f, BlendWhy::NotExact));
        }
        let along = offsets_by(body, &[(f, d)], cx.stop, |_, along| Ok(along))
            .map_err(OffsetError::Faces)?
            .first()
            .map_or(d, |m| m.2);
        let r1 = round_radius(blend, along.mm()).unwrap_or(0.0);
        return Ok((r1 > 0.0).then(|| Length::from_mm(r1)));
    }
    let aim = body.resolution().xsect().mm();
    let mut budget = cx.budget();
    let made = match offset_surfaces(body, &[(f, d)], aim, &mut budget, cx.stop) {
        Ok(made) => made,
        Err(OffsetFacesError::Face {
            cause: OffsetSurfaceError::Collapses { .. },
            ..
        }) => return Ok(None),
        Err(e) => return Err(OffsetError::Faces(e)),
    };
    let r = match made.first().map(|m| &m.offset.surface) {
        Some(Surface::Cylinder(c)) => c.radius(),
        Some(Surface::Torus(t)) => t.minor(),
        _ => return Err(unsupported(f, BlendWhy::NotExact)),
    };
    Ok(Some(r))
}

/// The offset of `asks` with the blends they touch carried (module docs), or `None` where
/// they touch none.
pub(crate) fn with_blends(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let carried = found(body, asks, Moves::Offset, cx)?;
    if carried.is_empty() {
        return Ok(None);
    }
    carried_offset(body, asks, carried, offsetting, None, cx)
}

/// A step on the body with its blends off and before the move, given the asks left on it:
/// the body it leaves, its changes and work, or `None` where it declines.
pub(crate) type Prepare<'p> =
    &'p mut dyn FnMut(
        &Brep,
        &[(FaceId, Length)],
        &mut Cx<'_>,
    ) -> Result<Option<(Brep, Changes, u64)>, OffsetError>;

/// The offset of `asks` as [`with_blends`] makes it, with `prepare` run on the body once the
/// blends are off (or on `body` itself where none follows) and the move made on what it
/// leaves; `None` where `prepare` declines.
pub(crate) fn moved_prepared(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    prepare: Prepare<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let carried = found(body, asks, Moves::Offset, cx)?;
    carried_offset(body, asks, carried, offsetting, Some(prepare), cx)
}

/// [`with_blends`] on the blends `carried`, `prepare` (if any) run before the move.
fn carried_offset(
    body: &Brep,
    asks: &[(FaceId, Length)],
    mut carried: Vec<Carried>,
    offsetting: Offsetting<'_>,
    mut prepare: Option<Prepare<'_>>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    // The rounds moved in place are asked with their supports, not taken off.
    let mut rounds: Vec<(FaceId, Length)> = Vec::new();
    carried.retain(|c| match c.route {
        Route::Moved(d) => {
            rounds.push((c.face, d));
            false
        }
        _ => true,
    });
    let gone: Vec<FaceId> = carried.iter().map(|c| c.face).collect();
    let mut rest: Vec<(FaceId, Length)> = asks
        .iter()
        .copied()
        .filter(|(f, _)| !gone.contains(f))
        .collect();
    for &(f, d) in &rounds {
        if asks.iter().all(|&(a, _)| a != f) {
            rest.push((f, d));
        }
    }
    let rounds: Vec<FaceId> = rounds.into_iter().map(|(f, _)| f).collect();
    // The move on `from`, after `prepare`; `None` where it declines.
    let mut step =
        |from: &Brep, cx: &mut Cx<'_>| -> Result<Option<(Brep, Changes, u64)>, OffsetError> {
            let Some(prepare) = prepare.as_mut() else {
                let off = extend_resolved(from, &rest, &rounds, offsetting, cx)?;
                return Ok(Some((off.body, off.changes, off.report.work)));
            };
            let Some((pre, pre_changes, pre_work)) = prepare(from, &rest, cx)? else {
                return Ok(None);
            };
            let off = extend_resolved(&pre, &rest, &rounds, offsetting, cx)?;
            let changes = pre_changes.then(off.changes, &off.body, |o| o);
            Ok(Some((
                off.body,
                changes,
                pre_work.saturating_add(off.report.work),
            )))
        };
    if carried.is_empty() {
        return Ok(
            step(body, cx)?.map(|(b, changes, work)| Done::new(b, changes, Report::empty(work)))
        );
    }
    let mut declined = false;
    let done = follow(body, &carried, cx, |removed, cx| {
        if rest.is_empty() {
            return Ok(None);
        }
        let moved = step(removed, cx)?;
        // A declined step ends the route here, before the blends go back (the error is
        // not passed on).
        declined = moved.is_none();
        moved.map(Some).ok_or(OffsetError::NoFaces)
    });
    if declined {
        return Ok(None);
    }
    done.map(Some)
}

/// `body` with the faces `faces` turned by `turn` (a draft onto new surfaces), the blends on
/// them following as they follow an offset (module docs, [`Moves::Turned`]): taken off, the
/// faces turned, each blend made again on its supports' new edge at its recorded size and
/// section. `None` where the faces carry no blend, so the turn runs alone.
pub(crate) fn turned_with_blends<K>(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
    turn: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<K>, OffsetError>,
) -> Result<Option<Done<K>>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, Length::ZERO)).collect();
    let carried = found(body, &asks, Moves::Turned, cx)?;
    if carried.is_empty() {
        return Ok(None);
    }
    follow(body, &carried, cx, |removed, cx| {
        let t = turn(removed, cx)?;
        Ok(Some((t.body, t.changes, t.report.work)))
    })
    .map(Some)
}

/// The blends that follow `faces` turned by a draft ([`turned_with_blends`]): made again, so
/// never a feature the draft passes (`passed`).
pub(crate) fn turned_blends(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, Length::ZERO)).collect();
    Ok(found(body, &asks, Moves::Turned, cx)?
        .into_iter()
        .map(|c| c.face)
        .collect())
}

/// A blend that follows a draft: its face, its supports and a constant round's radius
/// ([`turned_rounds`]).
pub(crate) type TurnedRound = (FaceId, [FaceId; 2], Option<f64>);

/// The blends that follow `faces` turned by a draft ([`turned_with_blends`]), each with its
/// supports and, for a round of constant radius, that radius (the pin's `reached_features`
/// reads `identify_fillet`'s radius of a constant round, #25310; any other blend's reach is
/// not bounded there).
pub(crate) fn turned_rounds(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Vec<TurnedRound>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, Length::ZERO)).collect();
    Ok(found(body, &asks, Moves::Turned, cx)?
        .into_iter()
        .map(|c| {
            let r = match (&c.section, &c.size) {
                (Section::Circle, AskSize::Radius(r)) => Some(r.mm()),
                _ => None,
            };
            (c.face, c.supports, r)
        })
        .collect())
}

/// The blends `carried` taken off `body`, the rest moved by `step` (`None`: nothing else
/// moves) and the blends made again on their supports' new edges; gated.
fn follow<K>(
    body: &Brep,
    carried: &[Carried],
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<(Brep, Changes, u64)>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let gone: Vec<FaceId> = carried.iter().map(|c| c.face).collect();
    // sampled: a NURBS round is carried only as read at samples ([`sampled`]): its ribs
    // between them are not shown to be the round put back (Owed::FilletRibs; the pin's
    // identify_fillet::test_for_fillet_surface_u_or_v).
    let mark = cx.scratch.owed_mark();
    let ribs = |c: &Carried| {
        matches!(
            body.face(c.face).map(scx_brep::Face::surface),
            Some(Surface::Nurbs(_))
        )
    };
    let removed = scx_local::delete_faces(body, &gone, cx).map_err(OffsetError::Local)?;
    let mut work = removed.report.work;
    let (moved, changes) = match step(&removed.body, cx)? {
        None => (removed.body, removed.changes),
        Some((b, c, w)) => {
            work = work.saturating_add(w);
            let changes = removed.changes.then(c, &b, |o| o);
            (b, changes)
        }
    };
    let mut blend_asks: Vec<BlendAsk> = Vec::with_capacity(carried.len());
    let mut asks_linked: Vec<bool> = Vec::with_capacity(carried.len());
    // the asks that put back a round read at samples
    let mut asks_sampled: Vec<bool> = Vec::with_capacity(carried.len());
    for (i, c) in carried.iter().enumerate() {
        let no_edge = || unsupported(c.face, BlendWhy::NoEdge);
        // Blends between the same two faces left their edges there together: alike, one blend
        // goes on all of them; else each goes on its own piece.
        let mut beside = carried.iter().enumerate().filter(|(_, o)| {
            o.supports == c.supports || o.supports == [c.supports[1], c.supports[0]]
        });
        let alike = beside
            .clone()
            .all(|(_, o)| o.size == c.size && o.section == c.section && o.route == c.route);
        // One piece of a cut round in a chain puts every edge of its ask in the chain.
        let linked = c.linked || (alike && beside.clone().any(|(_, o)| o.linked));
        if alike && beside.next().is_some_and(|(first, _)| first != i) {
            continue;
        }
        let size = match c.route {
            Route::Reblend => c.size.clone(),
            Route::Exact(Some(r)) => AskSize::Radius(r),
            // The round collapses and the edge stays sharp; `with_blends` keeps a round that
            // moves in place out.
            Route::Exact(None) | Route::Moved(_) => continue,
        };
        let mut edges = made_between(body, &moved, &changes, c.supports);
        if !alike {
            let rivals: Vec<FaceId> = carried
                .iter()
                .filter(|o| o.supports.iter().all(|s| c.supports.contains(s)))
                .map(|o| o.face)
                .collect();
            edges = own_piece(body, &moved, (c, &rivals), &gone, &edges).ok_or_else(no_edge)?;
        }
        // A law runs along one edge.
        if edges.is_empty() || (edges.len() > 1 && matches!(size, AskSize::Law(_))) {
            return Err(no_edge());
        }
        // The rounds of a chain are one ask, so that they are mitred where they meet.
        let chained = blend_asks
            .iter_mut()
            .zip(&asks_linked)
            .find(|(a, l)| linked && **l && a.size == size && a.section == c.section);
        if let Some((ask, _)) = chained {
            ask.edges.extend(edges);
            continue;
        }
        asks_linked.push(linked);
        // (alike rounds between the same two faces share this ask)
        let shared =
            |o: &&Carried| o.supports == c.supports || o.supports == [c.supports[1], c.supports[0]];
        asks_sampled.push(ribs(c) || (alike && carried.iter().filter(shared).any(ribs)));
        blend_asks.push(BlendAsk {
            edges,
            size,
            section: c.section,
        });
    }
    let mut out = if blend_asks.is_empty() {
        gate(&moved, cx)?;
        Done::new(moved, changes, Report::empty(work))
    } else {
        let made = scx_blend::blend(&moved, &blend_asks, cx).map_err(OffsetError::Reblend)?;
        for m in &made.made {
            if asks_sampled.get(m.ask()) == Some(&true) {
                cx.scratch
                    .owe(Owed::FilletRibs, Some(Entity::Face(m.face())));
            }
        }
        let done = made.done;
        gate(&done.body, cx)?;
        let work = work.saturating_add(done.report.work);
        let changes = changes.then(done.changes, &done.body, |o| o);
        Done::new(done.body, changes, Report::empty(work))
    };
    if let Some(warnings) = record_owed(&mut out.body, cx.scratch, mark) {
        out.report.warnings.extend(warnings);
    }
    Ok(out)
}

/// The edges of `moved` between the two faces that taking the blends off `body` made: several
/// where a cut or a carried seam leaves the meeting in pieces (#23106 marks each sharp). An edge
/// the faces already met in, or one that came from such an edge, had no blend and is left out.
fn made_between(body: &Brep, moved: &Brep, changes: &Changes, [a, b]: [FaceId; 2]) -> Vec<EdgeId> {
    let was = |e: EdgeId| {
        body.edge(e)
            .is_some_and(|e| e.fins().any(|n| n.face == a) && e.fins().any(|n| n.face == b))
    };
    // A support is itself in `moved`, or the faces made from it where the move built it
    // anew (a contracting draft's sweep, whose inner wall is the drafted face by lineage).
    let now = |f: FaceId| -> Vec<FaceId> {
        if moved.face(f).is_some() {
            return vec![f];
        }
        moved
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&g| {
                changes
                    .faces
                    .origins(g)
                    .is_some_and(|o| o.iter().any(|o| matches!(o, Origin::Face(x) if *x == f)))
            })
            .collect()
    };
    let (a_now, b_now) = (now(a), now(b));
    let mut found = Vec::new();
    for u in a_now
        .iter()
        .filter_map(|&f| moved.face(f))
        .flat_map(scx_brep::Face::uses)
    {
        let e = u.edge();
        let old = was(e.id())
            || changes
                .edges
                .origins(e.id())
                .is_some_and(|o| o.iter().any(|o| matches!(o, Origin::Edge(x) if was(*x))));
        if !old && e.fins().any(|n| b_now.contains(&n.face)) && !found.contains(&e.id()) {
            found.push(e.id());
        }
    }
    found
}

/// Of `edges`, the pieces of a parted edge of `moved` that the rounds `rivals` of `body` left,
/// the one that the round `c` left: the piece ending on the faces that cap `c`, which the heal
/// and the move keep. `None` unless that pairs every round with one piece and every piece with
/// one round.
fn own_piece(
    body: &Brep,
    moved: &Brep,
    (c, rivals): (&Carried, &[FaceId]),
    gone: &[FaceId],
    edges: &[EdgeId],
) -> Option<Vec<EdgeId>> {
    // Edges end to end (a seam of a support parts them) are one piece.
    let mut pieces: Vec<(Vec<EdgeId>, BTreeSet<VertexId>)> = Vec::new();
    for &e in edges {
        let mut piece = (vec![e], BTreeSet::from(moved.edge(e)?.ends()));
        pieces.retain(|(of, ends)| {
            let apart = ends.is_disjoint(&piece.1);
            if !apart {
                piece.0.extend(of);
                piece.1.extend(ends);
            }
            apart
        });
        pieces.push(piece);
    }
    if pieces.len() != rivals.len() {
        return None;
    }
    let ends: Vec<BTreeSet<FaceId>> = pieces
        .iter()
        .map(|(_, ends)| {
            ends.iter()
                .filter_map(|&v| moved.vertex(v))
                .flat_map(|v| v.edges().flat_map(|e| e.fins().map(|f| f.face)))
                .collect()
        })
        .collect();
    let left = |round: FaceId| -> Option<usize> {
        let caps: BTreeSet<FaceId> = body
            .face(round)?
            .uses()
            .flat_map(|u| u.edge().fins().map(|f| f.face))
            .filter(|f| !c.supports.contains(f) && !gone.contains(f))
            .collect();
        let mut on = (0..ends.len()).filter(|&i| {
            !caps.is_empty() && ends.get(i).is_some_and(|faces| caps.is_subset(faces))
        });
        on.next().filter(|_| on.next().is_none())
    };
    let mine = left(c.face)?;
    let paired = rivals
        .iter()
        .all(|&r| left(r).is_some_and(|i| (i == mine) == (r == c.face)));
    paired.then(|| pieces.swap_remove(mine).0)
}
