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
//!   identity `r - s_0 d` of [`scx_surface::blend::Blend::offset`], read off its definition where
//!   the body stands (its radius scaled as its placement scales, row `PF8767`),
//!   never by offsetting its surface: a round whose net is not rebuilt (a plane and a
//!   cylinder at a slant, the pin's #22985) would offset to a procedural offset whose
//!   certification costs minutes and is no blend. A constant circle that runs over a crease of
//!   a wall's offset is not made again but moved in place too (row `PF7687`): the offset of a
//!   net once differentiable at a knot is fitted by a net only continuous there, its two sides'
//!   tangent planes about 1e-6 apart, and the ball rolled on it steps there. Any other round (a chord's width or a
//!   conic section) is moved in place, its points along its normals, on a fitted net
//!   ([`crate::moved_round`]). A stored chamfer asked itself at `d` is offset as an ordinary
//!   face on its net, as the pin offsets a `ProceduralBlend` as its net (its
//!   `get_create_extended_surface` and `replace_implicit_offsets`; row `PF770`, #24797): the
//!   offset of a chord section is no chord of the moved supports. One not asked, and a smooth
//!   round, are not: [`BlendWhy::NotExact`].
//!   Except a constant-radius round not asked itself where faces of a body are offset and
//!   the rest kept (the pin's `OffsetFacesExecutive`): it is followed, as below, and keeps
//!   its radius (the pin's `collect` and `reblend`, row `PF4163`).
//! - Otherwise (one support moves, or neither and an end face does): the blend is removed
//!   ([`scx_local::delete_faces`], `LO5`), the other faces are offset as without blends, and
//!   the blend is made again on the supports' new edge at its recorded size and section
//!   ([`scx_blend::blend`]): a G2 round stays G2, a conic keeps its `ρ`.
//!
//! Rounds that meet each other in mitres, one of them a stored blend, are made again
//! together, at one radius, and not moved in place ([`mitred`]).
//!
//! A blend face asked with a distance other than both its supports' is
//! [`BlendWhy::Distance`]: its offset alone is no blend of its supports. Except, where faces
//! of a body are offset and the rest kept (the pin's `OffsetFacesExecutive`), a clean round
//! asked without both faces it rolls on (each of them asked at its distance or not at all):
//! it is taken off and made again at `r - d` on a convex edge, `r + d` in a concave one,
//! tangent to its faces again (the pin's #25638 picked rounds, row `PF3512`, `picked`).
//!
//! **Cost.** The scan for stored blends reads each asked face's neighbours' surface kinds; an
//! analytic round adds `LO6`'s tangency proofs only when one of its rulings' (or circles')
//! faces is asked.
//! A body with neither does no more work than before.
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use crate::extinct::plane_of;

use scx_blend::{BlendAsk, Chamfer, EdgeLaw, MixedPatch, Size as AskSize};
use scx_bodyq::BodyqError;
use scx_brep::op::{Cx, Done, NotHonoured, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, Origin, UseGeom, VertexId};
use scx_brep::{Changes, Entity};
use scx_curve::{Curve, Curve2};
use scx_local::blend::{FilletChain, Identified, NotAFillet, Recognised, RoundKind};
use scx_local::paid::{self, poles};
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, Offsetting};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{Law, Section, Size};
use scx_surface::{
    BlendSurface, Definition, RecognizeKinds, Surface, SurfaceError, one_sweep, recognize_kinds,
    same_surface,
};

use self::cuts::Meet;
use crate::error::{
    BlendWhy, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported,
};
use crate::faces::{offset_surfaces, offsets_by};
use crate::join::{Gated, Offset, counted, extend_resolved, gate_as, gate_told, settled};
use crate::law_wall::{self, Piece, Stretch};
use crate::read_nets::OwnSurfaces;
use crate::round_left::Left;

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
    /// A round asked itself, made again at its new radius ([`picked`]).
    picked: bool,
    /// A law round's pieces whose law less the wall is above zero on some stretches only
    /// (row `PF4879`): each stretch made again on its own piece of the moved edge, the edge
    /// sharp between them; `None` for every other blend, asked at `size`.
    stretches: Option<Arc<[Stretch]>>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Route {
    /// Made again on the supports' new edge at the recorded size and section.
    Reblend,
    /// A constant circle made again at the offset radius; `None` where it collapses.
    Exact(Option<Length>),
    /// A law round whose own faces stay: its law runs on along its edge, or is cut, to where the
    /// moved face ends the edge now ([`law_run_on`]).
    RunOn,
    /// Any other round, moved in place along its normals ([`crate::moved_round`]).
    Moved(Length),
    /// A round beside a face in pieces, which stays on the body and goes on the round of this radius
    /// between its supports where they come to rest ([`parted`]).
    Stays(Length),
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

/// Whether an asked round is read as a pick ([`picked`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Picks {
    /// Faces of a body offset, the rest kept (the pin's `OffsetFacesExecutive`): a clean round
    /// asked without both faces it rolls on is made again at its new radius.
    Read,
    /// A body offset whole, or faces turned: an asked round is offset as the routes say.
    Not,
    /// Stop at a separately verified end patch of this round.
    Corner { round: FaceId, patch: FaceId },
}

impl Picks {
    /// The picks' reading for `offsetting`.
    const fn of(offsetting: Offsetting<'_>) -> Self {
        if matches!(offsetting, Offsetting::Faces) {
            Self::Read
        } else {
            Self::Not
        }
    }
}

/// The open faces `offsetting` keeps where they are; none where faces of a body move.
fn opened(offsetting: Offsetting<'_>) -> &BTreeSet<FaceId> {
    static NONE: BTreeSet<FaceId> = BTreeSet::new();
    let Offsetting::Body { open, .. } = offsetting else {
        return &NONE;
    };
    open
}

/// The blends `asks` touch, routed (module docs); empty where there are none, so the
/// executive runs as without blends. Under [`Moves::Turned`] the distances are not read and
/// an asked face is never carried, and neither is an open face of a shell's cavity
/// ([`opened`]): it stays where it is, never made again round the moved walls, which would seal
/// the shell where it was asked open (row `PF7356`).
fn found(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    moves: Moves,
    how: (Picks, &BTreeSet<FaceId>),
    cx: &mut Cx<'_>,
) -> Result<Vec<Carried>, OffsetError> {
    let mut out: Vec<Carried> = Vec::new();
    for c in found_each(body, own, asks, moves, how, cx)? {
        // the last piece of a blend before its square end is that blend (row PF9234)
        let c = match aside::piece_of(body, own, &c, cx)? {
            Some(whole) if !c.picked => whole,
            _ => c,
        };
        if !out.iter().any(|o| o.face == c.face) {
            out.push(c);
        }
    }
    Ok(out)
}

/// The faces that come off together with others, and those of them added since the last look.
#[derive(Debug, Default, Clone)]
struct Links {
    all: BTreeSet<FaceId>,
    fresh: Vec<FaceId>,
}

impl core::ops::Deref for Links {
    type Target = BTreeSet<FaceId>;

    fn deref(&self) -> &Self::Target {
        &self.all
    }
}

impl Links {
    fn insert(&mut self, f: FaceId) {
        if self.all.insert(f) {
            self.fresh.push(f);
        }
    }

    fn extend(&mut self, faces: impl IntoIterator<Item = FaceId>) {
        for f in faces {
            self.insert(f);
        }
    }

    /// Takes off what was added since `fresh` was `mark` long.
    fn back_to(&mut self, mark: usize) {
        for f in self.fresh.split_off(mark.min(self.fresh.len())) {
            self.all.remove(&f);
        }
    }
}

/// [`found`], each face read by itself.
fn found_each(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    moves: Moves,
    (picks, open): (Picks, &BTreeSet<FaceId>),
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
    // The one balance of the reading of flat ends, picked rounds and chains, and of the walks over them.
    let mut balance = cx.budget();
    // A round whose flat end goes straight on from an asked face is made again on the plane that
    // face takes it to (row PF9454): it meets the face at that end's corner alone.
    let ending = flat_end::leaning(body, &asked, &mut balance, cx)?;
    near.extend(ending.iter().copied());
    let mut out: Vec<Carried> = Vec::new();
    // Which openings are flat, each read once however many rounds roll on it.
    let mut flats: BTreeMap<FaceId, bool> = BTreeMap::new();
    // The rounds of chains, carried together.
    let mut linked = Links::default();
    // The rounds alone beside a face in pieces.
    let mut split: BTreeSet<FaceId> = BTreeSet::new();
    // Rounds stored as nets and asked themselves, with the rounds they end on (row PF9872).
    // Under a turn those that end on each other beside a turned face come off together as well (row
    // PF13676).
    let whole = picks == Picks::Not && moves == Moves::Turned;
    if picks == Picks::Read && moves == Moves::Offset || whole {
        let before = cx.scratch.overruns();
        let read = nets::picked(body, &asked, cx);
        // A read that ran out of work says "no round" or refuses, as `direct::prepare` has it:
        // neither is an answer about the body.
        if cx.scratch.overruns() > before {
            let spent =
                |e: &OffsetError| matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled);
            return Err(read.err().filter(spent).unwrap_or(OffsetError::Exhausted));
        }
        out = read?;
        near.retain(|f| out.iter().all(|c| c.face != *f));
        linked.extend(out.iter().filter(|c| c.linked).map(|c| c.face));
    }
    // Under a turn a chain's rounds off the asked faces come off with it too (row `PF736`):
    // they are read after the faces near the asks, as they are found.
    // Under an offset a chain's rounds off the asked faces come off with the rounds that
    // follow them (the pin's mitred groups, row `PF1381`): read again once linked.
    let mut todo: Vec<FaceId> = near.into_iter().collect();
    let mut again: BTreeSet<FaceId> = BTreeSet::new();
    let mut reach = corner_turns::Reach::default();
    // A body offset whole: rounds that meet in mitres on a curved wall come off together.
    let mut mitred = if moves == Moves::Offset && picks == Picks::Not {
        mitred::groups(body, own, &asked, &mut reach.stars, &mut balance, cx)?
    } else {
        BTreeMap::new()
    };
    // The faces of `out`, the last place of each face in `todo`, and those whose place in `todo` may
    // have to be told anew: linked, or taken from it, since the last look.
    let mut has: BTreeSet<FaceId> = BTreeSet::new();
    let mut place: BTreeMap<FaceId, usize> = todo.iter().copied().zip(0..).collect();
    let mut look: BTreeSet<FaceId> = BTreeSet::new();
    let mut counted = 0;
    let mut next = 0;
    loop {
        has.extend(out.iter().skip(counted).map(|c| c.face));
        counted = out.len();
        look.extend(linked.fresh.drain(..));
        for g in core::mem::take(&mut look) {
            let at = place.get(&g).copied();
            if linked.contains(&g)
                && at.is_none_or(|i| i < next)
                && !has.contains(&g)
                && (at.is_none() || again.insert(g))
            {
                place.insert(g, todo.len());
                todo.push(g);
            }
        }
        let Some(&f) = todo.get(next) else {
            // the rounds across a corner's patch from these come off with them (row PF12378)
            if moves != Moves::Offset {
                break;
            }
            let read = (&out[..], &has);
            let more = corner_turns::reached(body, &asked, read, &mut reach, &mut balance, cx)?;
            if more.is_empty() {
                break;
            }
            linked.extend(more);
            continue;
        };
        next += 1;
        look.insert(f);
        if open.contains(&f) {
            continue;
        }
        let Some(face) = body.face(f) else { continue };
        if moves == Moves::Turned && asked.contains_key(&f) {
            continue;
        }
        if let Some(c) = mitred.remove(&f) {
            linked.insert(f);
            out.push(c);
            continue;
        }
        // a link's round ends stay where they are when a side of it moves (row PF8061); one asked
        // itself is read as any other round asked, below
        if picks == Picks::Read
            && moves == Moves::Offset
            && !asked.contains_key(&f)
            && (link::end_of_link(body, f) || link::end_of_cut_link(body, f))
        {
            continue;
        }
        // An asked round of a chain that comes off goes back with it, never moved in place
        // (row PF9762).
        let comes_off = picks == Picks::Read && asked.contains_key(&f) && linked.contains(&f);
        if picks == Picks::Read
            && let Some(c) = picked(body, own, f, &asked, &mut linked, &mut balance, cx)?
        {
            out.push(c);
            continue;
        }
        match (moves == Moves::Offset && !comes_off)
            .then(|| in_place(body, own, f, (&asked, open), (&mut flats, &mut balance), cx))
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
                    picked: false,
                    stretches: None,
                });
                continue;
            }
            None => {}
        }
        let read = match face.surface() {
            Surface::Procedural(p) => match p.definition() {
                Definition::Blend(b) if matches!(b.base().blend().size(), Size::Law(_)) => {
                    if out.iter().any(|c| c.face == f) {
                        continue;
                    }
                    if let Some((supports, d)) = law_in_place(body, own, f, b, &asked)? {
                        let (pieces, balls, again) = match d {
                            Some(d) => law_round(body, own, f, supports, d, cx)?,
                            None => law_kept(body, own, f, supports)?,
                        };
                        // the whole run comes off: a piece or a ball of it asked elsewhere
                        // would lose its ask
                        let elsewhere = |g: &&FaceId| asked.get(*g).is_some_and(|x| Some(*x) != d);
                        if let Some(&g) = pieces.iter().chain(&balls).find(elsewhere) {
                            return Err(unsupported(g, BlendWhy::Size));
                        }
                        let (law, route, stretches) = match again {
                            Again::Whole(law) => (law, Route::Reblend, None),
                            Again::Stretches(law, s) => (law, Route::Reblend, Some(s)),
                            Again::Gone(law) => (law, Route::Exact(None), None),
                            Again::RunOn(law) => (law, Route::RunOn, None),
                        };
                        for g in pieces {
                            out.push(Carried {
                                face: g,
                                supports,
                                size: AskSize::Law(Arc::clone(&law)),
                                section: Section::Circle,
                                route,
                                linked: false,
                                picked: false,
                                stretches: stretches.clone(),
                            });
                        }
                        // a corner ball goes with the pieces and is not made again itself:
                        // the reblend makes its own
                        for g in balls {
                            out.push(Carried {
                                face: g,
                                supports: [g, g],
                                size: AskSize::Law(Arc::clone(&law)),
                                section: Section::Circle,
                                route: Route::Exact(None),
                                linked: false,
                                picked: false,
                                stretches: None,
                            });
                        }
                    }
                    continue;
                }
                Definition::Blend(b) => stored(body, own, f, b)?,
                _ => None,
            },
            Surface::Cylinder(c) => {
                if let Picks::Corner { round, patch } = picks
                    && round == f
                {
                    turn::mixed::cylinder(body, f, patch, c.radius(), cx)?
                } else {
                    let read = (ending.contains(&f), picks == Picks::Read);
                    let with = (&asked, moves, (&mut linked, &mut split), read);
                    cx.metered(&mut balance, |cx| analytic(body, f, c.radius(), with, cx))?
                }
            }
            // An asked torus is offset as itself (its offset is a torus), as before #22859.
            Surface::Torus(t) if !asked.contains_key(&f) || comes_off => {
                let read = (ending.contains(&f), picks == Picks::Read);
                let with = (&asked, moves, (&mut linked, &mut split), read);
                cx.metered(&mut balance, |cx| analytic(body, f, t.minor(), with, cx))?
            }
            // the ball of a chain, gone with its rounds
            Surface::Sphere(s) if linked.contains(&f) => {
                let (supports, route) = ball(body, f, &asked, &linked)?;
                out.push(Carried {
                    face: f,
                    supports,
                    size: AskSize::Radius(s.radius()),
                    section: Section::Circle,
                    route,
                    linked: true,
                    picked: asked.contains_key(&f),
                    stretches: None,
                });
                continue;
            }
            // A NURBS round beside a moved face follows it as the pin's offset follows one
            // (row `PF1448`), and as an analytic one follows a turn (row `PF8350`). Which face is a
            // round is read off its shape, so geometry promotion has no say in it (row `PF13676`).
            // One asked itself, or that ends on another, is read by `nets::picked` (row `PF9872`).
            Surface::Nurbs(_) if !asked.contains_key(&f) => {
                let read = sampled(body, f, &asked, cx)?;
                if moves == Moves::Turned
                    && let Some((supports, ..)) = &read
                    && cx.metered(&mut balance, |cx| {
                        let (mut budget, stop) = (cx.budget(), cx.stop);
                        let ends = ends_on_a_blend(body, f, *supports, (&mut budget, stop));
                        cx.scratch.note_charged(budget.used());
                        ends
                    })?
                {
                    return Err(unsupported(f, BlendWhy::Chain));
                }
                read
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
                        route: if split.contains(&f) {
                            parted::route(f, supports, None, &asked)?
                        } else {
                            Route::Exact(None)
                        },
                        linked: linked.contains(&f),
                        picked: false,
                        stretches: None,
                    });
                }
                continue;
            }
            return Err(unsupported(f, BlendWhy::Distance));
        }
        // A constant-radius round not asked itself, where faces of a body are offset and the
        // rest kept, is taken off and put back at its own radius even where both its supports
        // move alike, as the pin's `OffsetFacesExecutive::collect` follows every blend beside
        // a moved face (`reblend`: the round keeps the size the user gave it; row PF4163).
        let followed = picks == Picks::Read
            && !asked.contains_key(&f)
            && section == Section::Circle
            && matches!(size, AskSize::Radius(_));
        // (its read may have been what linked it)
        let comes_off = picks == Picks::Read && asked.contains_key(&f) && linked.contains(&f);
        let route = if moves == Moves::Offset && d1 == d2 && d1 != 0.0 && !followed {
            // A chain is made again whole, at one size, but for its rounds asked themselves.
            if linked.contains(&f) && !comes_off {
                return Err(unsupported(f, BlendWhy::Chain));
            }
            let d = Length::from_mm(d1);
            match (section, &size) {
                (Section::Circle, AskSize::Radius(_)) => match exact_radius(body, f, d, cx)? {
                    None if split.contains(&f) => parted::route(f, supports, None, &asked)?,
                    // two bars the move parts leave the ball no edge to roll along
                    Some(_) if crate::parted_bars::rolls_on_nothing(body, supports, d1, cx)? => {
                        Route::Moved(d)
                    }
                    to => Route::Exact(to),
                },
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
        } else if let (true, AskSize::Radius(r)) = (split.contains(&f), &size) {
            Route::Stays(*r)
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
            && !comes_off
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
            picked: comes_off,
            stretches: None,
        });
    }
    if let Some(&left) = linked.iter().find(|l| !has.contains(l)) {
        return Err(unsupported(left, BlendWhy::Chain));
    }
    // Both rounds of a corner's patch go back in one ask where they are of one size, and it goes with them.
    let mut round_of: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    if !reach.turns.is_empty() {
        for (i, c) in out.iter().enumerate() {
            corner_turns::pay(&mut balance, cx)?;
            round_of.entry(c.face).or_default().push(i);
        }
    }
    for turn in reach.turns.into_values() {
        let mut size = None;
        for &i in turn.rounds.iter().filter_map(|r| round_of.get(r)).flatten() {
            corner_turns::pay(&mut balance, cx)?;
            let Some(c) = out.get_mut(i) else { continue };
            c.linked = true;
            linked.insert(c.face);
            size = Some(c.size.clone());
        }
        if let Some(size) = size {
            linked.insert(turn.face);
            out.push(turn.carried(size));
        }
    }
    // Under an offset, blends that meet each other are carried as one only as a chain of
    // rounds. Under a turn each is made again at its own size on the turned body, the asks in
    // one blend that meets them as it meets rounds asked apart, as the pin's `collect` takes
    // each blend beside a moved face alone and puts each back at its own size (row `PF2807`:
    // #26102's bracket with root rounds of unequal radii, the body turned first and rounded
    // after).
    // A law round's pieces and corner balls meet each other: they come off together and the
    // law is asked again whole (`law_round`).
    let of_law = |c: &Carried| matches!(c.size, AskSize::Law(_));
    let faces: BTreeSet<FaceId> = out.iter().filter(|c| !of_law(c)).map(|c| c.face).collect();
    // Rounds of any sizes that end on each other in a mitre come off together and go back in
    // one blend, each at its own size (the pin's `with_rounds_at_their_ends`, row `PF9762`).
    // `identify` does not take such a mitre of unequal rounds into one chain.
    let round = |c: &Carried| {
        c.section == Section::Circle
            && matches!(c.size, AskSize::Radius(_))
            && !matches!(c.route, Route::Moved(_) | Route::Stays(_))
            && matches!(
                body.face(c.face).map(scx_brep::Face::surface),
                Some(Surface::Cylinder(_) | Surface::Torus(_))
            )
    };
    let stop = cx.stop;
    let mut step = || {
        feet::pay((&mut balance, stop))?;
        cx.scratch.note_charged(1);
        Ok(())
    };
    // (made where two carried blends first meet)
    let mut place: Option<Place> = None;
    let mut together: BTreeSet<FaceId> = BTreeSet::new();
    for c in out.iter().filter(|c| moves == Moves::Offset && !of_law(c)) {
        let Some(face) = body.face(c.face) else {
            continue;
        };
        for n in face.uses().flat_map(|u| u.edge().fins()) {
            if n.face == c.face
                || !faces.contains(&n.face)
                || (linked.contains(&c.face) && linked.contains(&n.face))
            {
                continue;
            }
            // the two rounds of an S, both of which stay on the body
            let stays = |c: &Carried| matches!(c.route, Route::Stays(_));
            if stays(c) && c.supports.contains(&n.face) {
                continue;
            }
            // a round and the round it runs along, each moved in place by the one distance: each goes
            // on its own net, and their edge is the later one's rail (row `PF13824`)
            let moved = |c: &Carried| matches!(c.route, Route::Moved(_));
            if moved(c) {
                step()?;
                let at = match &mut place {
                    Some(at) => at,
                    none => none.insert(placed(&out, &mut step)?),
                };
                let mate = at.get(&n.face).and_then(|i| out.get(*i));
                let along = |o: &Carried| {
                    moved(o) && (c.supports.contains(&o.face) || o.supports.contains(&c.face))
                };
                if mate.is_some_and(along) {
                    continue;
                }
            }
            let mut mitred = false;
            let mitres = picks == Picks::Read && round(c);
            // (or a round in pieces over a division of its wall, whoever asks: issue 2829)
            if (mitres || divided::stored(body, c)) && !c.supports.contains(&n.face) {
                step()?;
                let at = match &mut place {
                    Some(at) => at,
                    none => none.insert(placed(&out, &mut step)?),
                };
                let mate = at.get(&n.face).and_then(|i| out.get(*i));
                if let Some(o) = mate {
                    if divided::run_on(body, c, o, &mut step)? {
                        continue;
                    }
                    mitred = !o.supports.contains(&c.face)
                        && (mitres && round(o) || divided::pieces(body, c, o, &mut step)?);
                }
            }
            if !mitred {
                return Err(unsupported(c.face, BlendWhy::Chain));
            }
            together.extend([c.face, n.face]);
        }
    }
    // One that other faces cut along its rails does not go with them: what holds its cuts to the
    // result ([`cuts::held`]) does not read a linked round (rows `PF9490`, `PF9819`).
    for c in out.iter().filter(|c| together.contains(&c.face)) {
        if cuts::is_cut(body, c, &mut step)? {
            return Err(unsupported(c.face, BlendWhy::Chain));
        }
    }
    for c in &mut out {
        c.linked |= together.contains(&c.face);
    }
    balls_go_along(body, &asked, &mut out, place, &mut step)?;
    Ok(out)
}

/// The rounds of `carried` that end on the ball `f`.
fn rounds_at<'a>(
    body: &'a Brep,
    f: FaceId,
    carried: &'a [Carried],
) -> impl Iterator<Item = &'a Carried> {
    let beside: BTreeSet<FaceId> = body
        .face(f)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
        .collect();
    carried
        .iter()
        .filter(move |c| c.face != f && beside.contains(&c.face))
}

/// How far apart two radii may be and still be one size: the rounding of the sums they come from,
/// against the largest number in them.
const ONE_SIZE: f64 = 64.0 * f64::EPSILON;

/// Where each carried face stands among the carried blends.
type Place = BTreeMap<FaceId, usize>;

/// The [`Place`] of `carried`, a step for each.
fn placed(
    carried: &[Carried],
    step: &mut dyn FnMut() -> Result<(), OffsetError>,
) -> Result<Place, OffsetError> {
    let mut place = Place::new();
    for (i, c) in carried.iter().enumerate() {
        step()?;
        place.entry(c.face).or_insert(i);
    }
    Ok(place)
}

/// What joins linked blends of one planned size into one ask.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Joint {
    /// They are pieces of one round, between these two supports.
    Round([FaceId; 2]),
    /// They end on this carried ball, which nobody picked.
    Ball(usize),
}

/// The size a constant round is made again at; `None` where it isn't, or has no one radius.
fn made_at(c: &Carried) -> Option<Length> {
    match (&c.route, &c.size) {
        (Route::Exact(Some(r)), _) | (Route::Reblend, AskSize::Radius(r)) => Some(*r),
        _ => None,
    }
}

/// Every picked ball of `carried` is there again at its own new radius, or the move is refused:
/// the blend makes a ball only of rounds asked at one size, so all that end on it must go back at
/// the ball's. Equal distances don't say so (a round moved with both its faces grows where the
/// others shrink), and rounds within the zone of one another make none.
///
/// Radii one size but for the rounding of their sums (3.3 - 2.2 is not 1.1) are meant alike
/// ([`ONE_SIZE`]). What each ball asks is read from the radii as planned, before any is changed.
/// Balls that go by one size are settled together, by the one whose radius is known best: the
/// others must have that radius too, within their own rounding. They go by one size where they
/// share a round, or where rounds at them hang together: linked blends planned at the very same
/// radius that meet, that end on one ball nobody picked or that are pieces of one round
/// ([`Joint`]) are in one ask ([`rebuild`]) and stay in it, so where one is given another radius
/// they all are. Each round is given it once, exactly, so [`rebuild`], which groups its asks by
/// exact size, puts them in one. No other round is touched, so no order of the picks and no other
/// corner changes an answer.
///
/// **Cost.** Without a picked ball, nothing. Else linear: a `step` for each fin of the carried
/// faces' edges and each entry of the lists by [`Joint`] as they are made, and in the walk for
/// each neighbour looked at, taken or not, and each entry of a list, which is read once. The
/// place `place` is made where it was not.
///
/// # Errors
///
/// [`BlendWhy::Ball`], naming the ball; those of `step`, the caller's balance and stop.
fn balls_go_along(
    body: &Brep,
    asked: &BTreeMap<FaceId, Length>,
    carried: &mut [Carried],
    place: Option<Place>,
    step: &mut dyn FnMut() -> Result<(), OffsetError>,
) -> Result<(), OffsetError> {
    let sphere = |f: FaceId| match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Sphere(s)) => Some(s),
        _ => None,
    };
    // each picked ball, its new radius and the rounding of that
    let mut balls: BTreeMap<usize, (Length, f64)> = BTreeMap::new();
    for (i, c) in carried.iter().enumerate().filter(|(_, c)| c.picked) {
        if let (Some(face), Some(s), Some(d)) =
            (body.face(c.face), sphere(c.face), asked.get(&c.face))
        {
            step()?;
            // it goes the way its rounds do: smaller where its normals point away from its centre
            let out = s.sense().sign() * crate::margin::outward_sign(face);
            let (r, d) = (s.radius().mm(), out * d.mm());
            balls.insert(i, (Length::from_mm(r - d), ONE_SIZE * r.max(d.abs())));
        }
    }
    if balls.is_empty() {
        return Ok(());
    }
    let planned: Vec<Option<Length>> = carried.iter().map(made_at).collect();
    // the planned size of a linked blend, which its ask is made at
    let size = |j: usize| {
        let linked = carried.get(j).is_some_and(|c| c.linked);
        planned.get(j).copied().flatten().filter(|_| linked)
    };
    let unpicked = |j: usize| {
        !balls.contains_key(&j) && carried.get(j).is_some_and(|c| sphere(c.face).is_some())
    };
    let place = match place {
        Some(place) => place,
        None => placed(carried, step)?,
    };
    let mut meets: Vec<BTreeSet<usize>> = Vec::with_capacity(carried.len());
    let mut alike: BTreeMap<(Joint, u64), Vec<usize>> = BTreeMap::new();
    for (i, c) in carried.iter().enumerate() {
        step()?;
        let mut at = BTreeSet::new();
        let uses = body.face(c.face).into_iter().flat_map(scx_brep::Face::uses);
        for n in uses.flat_map(|u| u.edge().fins()) {
            step()?;
            if n.face != c.face {
                at.extend(place.get(&n.face));
            }
        }
        if let Some(r) = size(i) {
            let mut list = |joint| {
                let of = (joint, r.mm().to_bits());
                alike.entry(of).or_default().push(i);
            };
            list(Joint::Round(sides(c)));
            for &j in &at {
                step()?;
                if unpicked(j) {
                    list(Joint::Ball(j));
                }
            }
        }
        meets.push(at);
    }
    let zone = body.resolution().zone().mm();
    let within = |a: Length, b: Length, by: f64| (a.mm() - b.mm()).abs() <= by;
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    let mut settled: Vec<(usize, Length)> = Vec::new();
    for &start in balls.keys() {
        if !seen.insert(start) {
            continue;
        }
        let mut group = vec![start];
        let mut next = 0;
        while let Some(&i) = group.get(next) {
            next += 1;
            let mut with: Vec<usize> = Vec::new();
            let own = size(i);
            // each list is taken whole the first time and once
            let mut rest = |joint| {
                own.and_then(|r| alike.remove(&(joint, r.mm().to_bits())))
                    .unwrap_or_default()
            };
            for &j in meets.get(i).into_iter().flatten() {
                step()?;
                if balls.contains_key(&i) || balls.contains_key(&j) {
                    with.push(j);
                    continue;
                }
                if own.is_some() && size(j) == own {
                    with.push(j);
                }
                // through a ball nobody picked, to the rounds it joins
                if unpicked(j) {
                    with.extend(rest(Joint::Ball(j)));
                }
            }
            // the pieces of one round go back in one ask
            if let Some(c) = carried.get(i) {
                with.extend(rest(Joint::Round(sides(c))));
            }
            for j in with {
                step()?;
                if seen.insert(j) {
                    group.push(j);
                }
            }
        }
        let best = group
            .iter()
            .filter_map(|i| balls.get(i))
            .min_by(|a, b| a.1.total_cmp(&b.1).then(a.0.mm().total_cmp(&b.0.mm())));
        let Some(&(size, _)) = best else { continue };
        group.sort_unstable();
        for i in &group {
            let Some(&(radius, grain)) = balls.get(i) else {
                settled.push((*i, size));
                continue;
            };
            let mut goes = radius.mm() > zone && within(radius, size, grain);
            let at = meets.get(*i).filter(|at| !at.is_empty());
            goes &= at.is_some();
            for &j in at.into_iter().flatten() {
                step()?;
                let r = planned.get(j).copied().flatten();
                goes &= r.is_some_and(|r| within(r, radius, grain));
            }
            if !goes && let Some(c) = carried.get(*i) {
                return Err(unsupported(c.face, BlendWhy::Ball));
            }
        }
    }
    for (i, size) in settled {
        if let Some(c) = carried.get_mut(i) {
            match &mut c.route {
                Route::Exact(r) => *r = Some(size),
                _ => c.size = AskSize::Radius(size),
            }
        }
    }
    Ok(())
}

/// The two supports of `c`, in one order.
fn sides(c: &Carried) -> [FaceId; 2] {
    let [a, b] = c.supports;
    [a.min(b), a.max(b)]
}

/// The asked face `f` as a picked round (the pin's `OffsetFacesExecutive::picked_rounds`,
/// #25638, row `PF3512`), or `None` where the routes read it as before.
///
/// A clean round is a cylinder or torus round (`LO6`, alone or in a chain of rounds none of
/// whose others is asked) or a stored constant circle, between two faces that meet at an
/// angle (the pin's `at_an_angle`: its normals at its two rails further than the pin's 2
/// degree tangency from parallel either way; a half round between parallel faces blends no
/// edge). Asked by `d` without both faces it rolls on, each of them asked by `d` or not at
/// all, it is not moved onto its offset surface, which keeps its axis and so stops short of
/// one face and passes through the other: it is taken off and made again at the radius
/// `r - d` where its outward normals point away from its section's centre (a round on a
/// convex edge) and `r + d` where they point at it (a fillet in a concave one), tangent to
/// its faces again, its axis moved along the bisector (the face moves the way it is
/// dragged). The rounds of its chain come off with it and go back at their own sizes, mitred
/// to it again (the pin's `with_rounds_at_their_ends`). A new radius under the least a round
/// on its new edge builds at (zero or less included, where the pin refuses `Collapses`; the
/// blend's own floor, [`scx_blend::least_round`]: a round within the edge's accuracy of the
/// edge, or one whose chord is under its narrowest, read in [`follow`] on the moved edge)
/// leaves no round: the edge is left sharp and the pick warned [`NotHonoured::RoundCollapses`] (the owner's 12-12
/// sub-resolution ruling).
///
/// One beside a face in pieces is read the same: the pieces are one support, and it stays on the
/// body ([`parted`], issue 1402).
///
/// `None` (read by the routes, as before picked rounds were read) for a face that is no clean
/// round, as the pin moves such a face as a face: one `identify` or the read refuses (the
/// pin's `recognised(..).ok()`, a classification, not a retry), a chord or smooth section, a
/// NURBS round (read before by [`nets::picked`]), and a round asked with both its faces (moved
/// as a face about its own axis) or with a face at another distance. A read that ran out of
/// budget or was stopped says nothing of the face and is passed up ([`OffsetError::spent`]).
///
/// A cylinder or torus between exactly two faces along its sides, their normals read and at an
/// angle, whose chain can't come off is refused for that ([`BlendWhy::Chain`], row `PF10504`): an
/// upright of 5 with a rim of 3 rolled round it, moved as a face by 2, came out at 7 for 3, clean
/// and without a word. So is a round on more than two supports ([`BlendWhy::Supports`]), and one a
/// cut runs along ([`cuts::picked`]).
///
/// **Cost.** Only an asked cylinder, torus or stored blend is read: `identify`'s tangency
/// proofs, two rail normals and the offset's side. A cylinder or torus asked with every face
/// along its sides, or with one of them at another distance, is no pick, decided from the
/// asks before any read. (A stored blend so asked is read here and again by the routes: its
/// supports are known only from the read, which compares surfaces and proves nothing.) All of it
/// is charged to `balance`, the walk along the sides and the read of the chain alike.
///
/// `linked` takes the faces of the round's chain where it is a pick, and is left as it was otherwise.
fn picked(
    body: &Brep,
    own: &OwnSurfaces,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    linked: &mut Links,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Carried>, OffsetError> {
    let mark = linked.fresh.len();
    let made = picked_with(body, own, f, asked, linked, balance, cx);
    if !matches!(made, Ok(Some(_))) {
        linked.back_to(mark);
    }
    made
}

/// [`picked`], the chain's faces added to `linked` whatever the answer.
fn picked_with(
    body: &Brep,
    own: &OwnSurfaces,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    linked: &mut Links,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Carried>, OffsetError> {
    let (Some(face), Some(&d)) = (body.face(f), asked.get(&f)) else {
        return Ok(None);
    };
    if d.mm() == 0.0 {
        return Ok(None);
    }
    // The faces along a cylinder's or torus's sides (across its rulings, as `analytic` reads
    // them): all asked, or one at another distance, and it is no pick.
    let flanks = if let Surface::Cylinder(_) | Surface::Torus(_) = face.surface() {
        faces_along(body, face, balance, cx)?
    } else {
        BTreeSet::new()
    };
    let mut at = flanks.iter().map(|g| asked.get(g).map(|e| e.mm()));
    if !flanks.is_empty()
        && (at.clone().all(|e| e.is_some()) || at.any(|e| e.is_some_and(|e| e != d.mm())))
    {
        return Ok(None);
    }
    let mut split = BTreeSet::new();
    // `s`: the sign of the new radius's change against the distance along the surface's
    // normal (`r' = r + s along` for a cylinder's or torus's offset, `r - t along` for a
    // stored round's, `Left::of_round`; the pick goes the other way)
    let (read, s) = match face.surface() {
        Surface::Cylinder(c) => (
            cx.metered(balance, |cx| {
                let with = (
                    asked,
                    Moves::Offset,
                    (&mut *linked, &mut split),
                    (true, true),
                );
                analytic(body, f, c.radius(), with, cx)
            }),
            Some(-c.sense().sign()),
        ),
        Surface::Torus(t) => (
            cx.metered(balance, |cx| {
                let with = (
                    asked,
                    Moves::Offset,
                    (&mut *linked, &mut split),
                    (true, true),
                );
                analytic(body, f, t.minor(), with, cx)
            }),
            Some(-t.sense().sign()),
        ),
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) if matches!(b.base().blend().size(), Size::Constant(_)) => {
                (stored(body, own, f, b), None)
            }
            _ => return Ok(None),
        },
        _ => return Ok(None),
    };
    // (a face the read refuses is not proven a round: it is read by the routes)
    let (supports, r) = match read {
        Ok(Some((supports, AskSize::Radius(r), Section::Circle))) => (supports, r),
        // (a round it is, of a chain or on more than two faces: never moved as a mere cylinder)
        Err(e)
            if e.spent()
                || (is_blend(&e, BlendWhy::Supports)
                    && cx.metered(balance, |cx| cuts::meet(body, f, &flanks, cx))?
                        != Meet::Parallel)
                || (is_blend(&e, BlendWhy::Chain)
                    && cx.metered(balance, |cx| rounds_an_edge(body, f, &flanks, cx))?) =>
        {
            return Err(e);
        }
        _ => {
            let size = match face.surface() {
                Surface::Cylinder(c) => c.radius(),
                Surface::Torus(t) => t.minor(),
                _ => return Ok(None),
            };
            // (a cut's wall along it, or a chain that can't come off beside a face in pieces)
            if flanks.len() > 2 {
                cx.metered(balance, |cx| {
                    cuts::picked(body, f, size, (&flanks, asked), cx)
                })?;
            }
            return Ok(None);
        }
    };
    let at = |g: FaceId| asked.get(&g).map(|e| e.mm());
    let [a1, a2] = supports.map(at);
    if (a1.is_some() && a2.is_some()) || [a1, a2].iter().flatten().any(|&e| e != d.mm()) {
        return Ok(None);
    }
    // The pin's `at_an_angle`: a cylinder's or a torus's in one section of it, and that is the answer. The
    // middles of two rails lie anywhere round a torus, and half a turn apart the normals of two cones
    // can agree.
    if s.is_some() {
        let on = if split.contains(&f) {
            flanks
        } else {
            supports.into()
        };
        match cx.metered(balance, |cx| cuts::meet(body, f, &on, cx))? {
            Meet::AtAnAngle => {}
            Meet::Parallel => return Ok(None),
            Meet::Unread => return Err(unsupported(f, BlendWhy::NoSection)),
        }
    } else {
        let mut normals = [Vec3::ZERO; 2];
        for (n, &g) in normals.iter_mut().zip(&supports) {
            *n = match rail_normal(body, f, g, cx) {
                Ok(n) => n,
                Err(e) if e.spent() => return Err(e),
                Err(_) => return Ok(None),
            };
        }
        if !at_an_angle(normals) {
            return Ok(None);
        }
    }
    let along = offsets_by(body, &[(f, d)], cx.stop, |_, along| Ok(along))
        .map_err(OffsetError::Faces)?
        .first()
        .map_or(d, |m| m.2);
    let left = match (s, face.surface()) {
        (Some(s), _) => Some(Left::plain(r.mm(), -s * along.mm())),
        (None, Surface::Procedural(p)) => match p.definition() {
            Definition::Blend(b) => Left::of_round(face.surface(), b, -along.mm()),
            _ => None,
        },
        _ => None,
    };
    let Some(left) = left else {
        return Ok(None);
    };
    let radius = left
        .radius(body.resolution().zone().mm())
        .ok_or_else(|| unsupported(f, BlendWhy::NotExact))?;
    let to = (radius > 0.0).then(|| Length::from_mm(radius));
    let route = if split.contains(&f) {
        parted::route(f, supports, to, asked)?
    } else {
        Route::Exact(to)
    };
    Ok(Some(Carried {
        face: f,
        supports,
        size: AskSize::Radius(r),
        section: Section::Circle,
        route,
        linked: linked.contains(&f),
        picked: true,
        stretches: None,
    }))
}

/// Whether `e` refuses a round for `why`.
fn is_blend(e: &OffsetError, why: BlendWhy) -> bool {
    matches!(e, OffsetError::Unsupported(OffsetUnsupported::Blend { why: w, .. }) if *w == why)
}

/// The faces along the sides of the cylinder or torus `face`, across its rulings, but for those on
/// its own surface.
///
/// **Cost.** A step for each use of its edges, charged and the stop polled as it is taken.
fn faces_along(
    body: &Brep,
    face: scx_brep::Face<'_>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let surface = face.surface();
    let mut along = BTreeSet::new();
    for u in face.uses() {
        feet::pay((&mut *balance, cx.stop))?;
        cx.scratch.note_charged(1);
        if !rules(surface, u.edge().shape()) {
            continue;
        }
        for n in u.edge().fins().filter(|n| n.face != face.id()) {
            if !along.contains(&n.face) && body.face(n.face).is_some_and(|g| g.surface() != surface)
            {
                along.insert(n.face);
            }
        }
    }
    Ok(along)
}

/// Whether the cylinder or torus `f` lies between exactly two faces `along` its sides
/// ([`faces_along`]) that meet at an angle ([`at_an_angle`]): it rounds their edge, and moved as a
/// face, about its own axis, it would leave both (row `PF10504`). The end of a slot, between
/// parallel walls, would not. No normal is read where there are not two; where one can't be read
/// this says yes, as nothing shows that they are parallel.
fn rounds_an_edge(
    body: &Brep,
    f: FaceId,
    along: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    Ok(along.len() == 2 && cuts::meet(body, f, along, cx)? != Meet::Parallel)
}

/// How a round moved alike with its supports is offset in place ([`in_place`]).
enum InPlace {
    /// A cylinder or torus: offset as an ordinary face, its offset the same kind at `r'`.
    Ordinary,
    /// A stored constant circle that meets another such round ([`meets_round`]) or runs over a
    /// crease of a support's offset ([`crosses_crease`]): moved along its normals onto a fitted
    /// net ([`crate::moved_round`]), its rails the moved edges, as a round with no closed form
    /// is. Any other is remade exactly at `r'` instead.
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
///
/// A stored constant circle that rolls on a shell's flat opening ([`flat_opening`]) and on a wall
/// asked at `d`, inward, is moved in place too: the opening stays, so there are no two moved walls to
/// remake it on, and the replacement steps from the opening's edge to the moved round's
/// (`scx_local`'s `replace::step`, row `PF13061`).
fn in_place(
    body: &Brep,
    own: &OwnSurfaces,
    f: FaceId,
    (asked, open): (&BTreeMap<FaceId, Length>, &BTreeSet<FaceId>),
    (flats, balance): (&mut BTreeMap<FaceId, bool>, &mut Budget),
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
                    // Alone on smooth walls, the exact route remakes it at `r'`; one that
                    // meets another round (a corner of a chain), runs over a crease of a
                    // wall's offset, or rolls on more than its wall, is moved in place. So is
                    // one that rolls on a shell's flat opening: that stays, and there are no two
                    // moved walls to remake it on (row `PF13061`).
                    let walls = matched(body, own, f, b)?;
                    let mut rests = false;
                    for (g, _) in walls.into_iter().flatten() {
                        rests |= d.mm() < 0.0
                            && !at_d(g)
                            && open.contains(&g)
                            && !asked.contains_key(&g)
                            && flat_opening(body, g, flats, balance, cx)?;
                    }
                    walls
                        .filter(|walls| match walls.each_ref().map(|&(g, _)| at_d(g)) {
                            [true, true] => {
                                meets_round(body, f, walls.map(|(g, _)| g), at_d)
                                    || (walls.iter())
                                        .any(|&(g, on)| on == On::Kin || crosses_crease(body, f, g))
                            }
                            [false, false] => false,
                            _ => rests,
                        })
                        .map(|walls| stored_on(f, b, walls.map(|(g, _)| g)))
                        .transpose()?
                        .flatten()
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

/// Whether the opening `g` of a shell lies on a plane, a net's own included: a round that rolls on it
/// leaves it as it moves in. Read once for all the rounds on it, from `flats`, and paid from `balance`,
/// the read that ends in an error too.
fn flat_opening(
    body: &Brep,
    g: FaceId,
    flats: &mut BTreeMap<FaceId, bool>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    if let Some(&flat) = flats.get(&g) {
        return Ok(flat);
    }
    let Some(face) = body.face(g) else {
        return Ok(false);
    };
    let before = balance.used();
    let read = crate::between::flat_face(face, body.resolution().zone().mm(), balance, cx.stop);
    cx.scratch.note_charged(balance.used() - before);
    let flat = read?.is_some();
    flats.insert(g, flat);
    Ok(flat)
}

/// Whether the round `f` rolls over a knot line of its support `g` where the net of `g`'s
/// offset will be creased ([`scx_surface::Offset::creased`]; row `PF7687`). The ball rolled again
/// on the offset would step at each crease by the crease's angle times its radius, past what a
/// rail joins across, so the round is moved in place instead. The pin moves a round in place on
/// every wall whose offset is no B-spline (`procedural_offset` gives none, and
/// `replace_implicit_offsets` offsets the round as itself); on a wall whose offset is smooth the
/// round is made again here, with its proof.
///
/// Read over the box of the rail on `g`: an offset keeps its base's uv, so the moved rail
/// crosses the lines the rail does. A net read as a canal, a revolution or a screw offsets by
/// its spine, meridian or profile ([`crate::meets`]), not by a net of its own: it is not creased.
fn crosses_crease(body: &Brep, f: FaceId, g: FaceId) -> bool {
    let Some(wall) = body.face(g) else {
        return false;
    };
    let beside = |u: &scx_brep::Use<'_>| u.edge().fins().any(|n| n.face == f);
    matches!(wall.surface(), Surface::Nurbs(_)) && creased_along(wall, wall.uses().filter(beside))
}

/// [`crosses_crease`] of the round whose rails on `wall` are `rails`.
fn creased_along<'b>(
    wall: scx_brep::Face<'b>,
    rails: impl Iterator<Item = scx_brep::Use<'b>>,
) -> bool {
    let Surface::Nurbs(n) = wall.surface() else {
        return false;
    };
    // perf: hollowing the rounded spline block drafted 3 degrees in, wall 1.5, takes 201G
    // instructions under Sample and 206G under Prove (solidcore 134G), much of it enclosures of
    // the nets. At wall 2.5, which built with the round made again too, it is 181G for 84G then
    // under Sample (solidcore 122G).
    let creased = rails
        .filter_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                let p = curve.enclose_boxed_over(interval.min(), interval.max());
                Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)
            }
            UseGeom::Point(_) => wall.uv_box(),
        })
        .any(|over| scx_surface::Offset::creased(wall.surface(), over));
    creased
        && n.canal().is_none()
        && scx_surface::net_revolution(n).is_none()
        && scx_surface::net_screw(n).is_none()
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

pub(crate) fn unsupported(face: FaceId, why: BlendWhy) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Blend { face, why })
}

pub(crate) type Read = Option<([FaceId; 2], AskSize, Section)>;

/// A law round's pieces (the faces of stored blends of a size law between `supports`, in that
/// order, row `PF4819`), each with its law, in the order of the spine: one law of the round as
/// scx-blend cut it at its breaks (`scx_blend`'s `law_split`). [`BlendWhy::Size`] where they
/// are not one law along one spine: pieces of other kinds or
/// degrees, pieces that do not meet end to end with one value at each meet, or pieces placed at
/// different scales, whose values are not in one length.
///
/// A law asked from the end its edge's curve runs to is stored against the spine (`scale` below
/// zero): it is given the spine's way ([`along_spine`]).
fn law_pieces(
    body: &Brep,
    own: &OwnSurfaces,
    supports: [FaceId; 2],
) -> Result<Vec<(FaceId, Law)>, OffsetError> {
    let mut pieces: Vec<(FaceId, Law)> = Vec::new();
    let mut scale = None;
    for g in body.faces() {
        let Surface::Procedural(p) = g.surface() else {
            continue;
        };
        let Definition::Blend(b) = p.definition() else {
            continue;
        };
        let blend = b.base().blend();
        let Size::Law(law) = blend.size() else {
            continue;
        };
        if blend.section() == Section::Circle
            && supports_of(body, own, g.id(), b)? == Some(supports)
        {
            let bounds = b.scale_bounds();
            if *scale.get_or_insert(bounds) != bounds {
                return Err(unsupported(g.id(), BlendWhy::Size));
            }
            let law = along_spine(law).ok_or_else(|| unsupported(g.id(), BlendWhy::Size))?;
            pieces.push((g.id(), law));
        }
    }
    pieces.sort_by(|a, b| a.1.origin().total_cmp(&b.1.origin()));
    let Some(&(first, ref law0)) = pieces.first() else {
        return Ok(pieces);
    };
    let bad = || unsupported(first, BlendWhy::Size);
    for w in pieces.windows(2) {
        let [(_, a), (_, b)] = w else { continue };
        let end = a.origin() + 1.0 / a.scale();
        let (Some(last), Some(next)) = (a.values().last(), b.values().first()) else {
            return Err(bad());
        };
        // the pieces' ends are the breaks of one parameter, cut there: equal to its rounding
        let span = (1.0 / a.scale()).abs() + (1.0 / b.scale()).abs();
        if (end - b.origin()).abs() > f64::EPSILON * 8.0 * (span + end.abs())
            || last != next
            || a.measure() != b.measure()
            || a.round() != b.round()
            || a.values().len() != b.values().len()
        {
            return Err(bad());
        }
    }
    if pieces.iter().any(|(_, l)| l.scale() <= 0.0) || law0.values().len() < 2 {
        return Err(bad());
    }
    Ok(pieces)
}

/// The same law with its values in the order of the spine. One read along an arc length keeps its
/// order: no caller takes such a law, and its places are lengths.
fn along_spine(law: &Law) -> Option<Law> {
    if law.scale() > 0.0 || law.arc_length().is_some() {
        return Some(law.clone());
    }
    let values: Vec<f64> = law.values().iter().rev().copied().collect();
    let start = law.origin() + 1.0 / law.scale();
    Law::new(law.measure(), law.round(), &values, start, -law.scale()).ok()
}

/// A law round taken off: its pieces, its corner balls and what is asked again ([`law_round`]).
type TakenLaw = (Vec<FaceId>, Vec<FaceId>, Again);

/// What a law round's offset asks again on the moved edge ([`law_round`]).
#[derive(Debug, Clone)]
enum Again {
    /// The law less the wall, above zero all along: asked whole (row `PF4819`).
    Whole(Arc<EdgeLaw>),
    /// Above zero on these stretches only (row `PF4879`): each asked on its own piece of the
    /// moved edge, the edge sharp between them. The first stretch's law stands for the size.
    Stretches(Arc<EdgeLaw>, Arc<[Stretch]>),
    /// Nowhere above zero (row `PF4879`): the round collapses and the moved edge stays sharp,
    /// as a constant round's of `r <= s_0 d`. The recorded law stands for the size.
    Gone(Arc<EdgeLaw>),
    /// As recorded, run on or cut where the moved edge ends (row `PF9350`). The recorded law
    /// stands for the size.
    RunOn(Arc<EdgeLaw>),
}

/// The law round `f` lies in, asked at `d` with both its `supports` (row `PF4819`): its pieces,
/// its corner balls (sphere faces beside a piece other than the supports, which scx-blend's
/// `law_corner` makes where the touch circles of a law's corner lie apart) and what to ask
/// again on the supports' moved edge, the law less the wall.
///
/// A rolling ball's round is the envelope of its balls; the offset of an envelope is the
/// envelope of the balls' offsets, so the moved round is the round of the law `r(t) - s_0 d`
/// about the same centres on the moved supports (as a constant round's offset is the round of
/// `r - s_0 d`, [`scx_surface::blend::Blend::offset`]). Asked again on the moved edge,
/// the law is that round where the moved edge's stations lie on the old spine's (checked in
/// [`follow`], `law_stations_kept`). The law's values are each less `s_0 d` (the basis sums to
/// one), `d` along the round's own normal. Where the law less the wall is zero or less its
/// balls are gone and the moved supports meet at their sharp edge (row `PF4879`,
/// [`crate::law_wall`]): a law nowhere above it collapses ([`Again::Gone`]), one above it on
/// stretches only is asked on each stretch, running to zero at its ends
/// ([`Again::Stretches`]). A cross-section round of a varying law (whose section's normal is
/// not the ball's), a stretch's law scx-blend does not take, and a closed edge whose law
/// touches the wall only at its start (a round running to zero at both its ends on one vertex)
/// are [`BlendWhy::Size`], as before.
fn law_round(
    body: &Brep,
    own: &OwnSurfaces,
    f: FaceId,
    supports: [FaceId; 2],
    d: Length,
    cx: &mut Cx<'_>,
) -> Result<TakenLaw, OffsetError> {
    let bad = || unsupported(f, BlendWhy::Size);
    let pieces = law_pieces(body, own, supports)?;
    let Some((_, first)) = pieces.first() else {
        return Err(bad());
    };
    // a law read along its edge's arc length (row PF5833) is no share of its run affine in
    // the spine's parameter, as the shares and the moved edge's stations below read it
    if first.round() != scx_surface::blend::LawRound::RollingBall
        && pieces.iter().any(|(_, l)| l.varies())
        || first.measure() != scx_surface::blend::Measure::Radius
        || pieces.iter().any(|(_, l)| l.arc_length().is_some())
        || pieces.iter().any(|(g, _)| against_spine(body, *g))
    {
        return Err(bad());
    }
    let balls = balls_of(body, supports, &pieces);
    // `d` along the round's own normal (as for a constant round's `r - s_0 d`)
    let along = offsets_by(body, &[(f, d)], cx.stop, |_, along| Ok(along))
        .map_err(OffsetError::Faces)?
        .first()
        .map_or(d, |m| m.2);
    let face = body.face(f).map(scx_brep::Face::surface).ok_or_else(bad)?;
    let Surface::Procedural(p) = face else {
        return Err(bad());
    };
    let Definition::Blend(b) = p.definition() else {
        return Err(bad());
    };
    let (Some(k), Some(bounds), Some(toward)) =
        (b.scale(), b.scale_bounds(), toward_centre(face, b))
    else {
        return Err(bad());
    };
    let by = toward * along.mm();
    // the pieces over shares of the law's run, each Bernstein value less the wall; none where
    // one's sign is not decided ([`Left::value`])
    let shares = |by: f64| shares_of(&pieces, (k, bounds), by);
    // a stand-in vertex: `follow` puts each law's start on the moved edge
    let from = body
        .face(f)
        .and_then(|x| x.uses().next())
        .map(|u| u.edge().ends()[0])
        .ok_or_else(bad)?;
    let (measure, round) = (first.measure(), first.round());
    let found = law_wall::stretches(&shares(by).ok_or_else(bad)?, true, measure, round, from)
        .ok_or_else(bad)?;
    let again = match found.as_slice() {
        [] => {
            let recorded = law_wall::law_of(&shares(0.0).ok_or_else(bad)?, measure, round, from)
                .ok_or_else(bad)?;
            Again::Gone(Arc::new(recorded))
        }
        [one] if one.from == 0.0 && one.to == 1.0 => {
            if one.law.zero_end() {
                return Err(bad());
            }
            Again::Whole(Arc::new(one.law.clone()))
        }
        [one, ..] => Again::Stretches(Arc::new(one.law.clone()), found.clone().into()),
    };
    Ok((
        pieces.into_iter().map(|(g, _)| g).collect(),
        balls.into_iter().collect(),
        again,
    ))
}

/// The corner balls of the law round `pieces` between `supports` ([`law_round`]).
fn balls_of(body: &Brep, supports: [FaceId; 2], pieces: &[(FaceId, Law)]) -> BTreeSet<FaceId> {
    let ids: BTreeSet<FaceId> = pieces.iter().map(|(g, _)| *g).collect();
    let mut balls: BTreeSet<FaceId> = BTreeSet::new();
    for &g in &ids {
        let Some(face) = body.face(g) else { continue };
        for u in face.uses() {
            for n in u.edge().fins().map(|n| n.face) {
                if !ids.contains(&n)
                    && !supports.contains(&n)
                    && body
                        .face(n)
                        .is_some_and(|x| matches!(x.surface(), Surface::Sphere(_)))
                {
                    balls.insert(n);
                }
            }
        }
    }
    balls
}

/// Whether the law round `f` is stored against its spine. Its offset is not built ([`law_round`]).
fn against_spine(body: &Brep, f: FaceId) -> bool {
    let Some(Surface::Procedural(p)) = body.face(f).map(scx_brep::Face::surface) else {
        return false;
    };
    let Definition::Blend(b) = p.definition() else {
        return false;
    };
    matches!(b.base().blend().size(), Size::Law(l) if l.scale() < 0.0)
}

/// A law round's `pieces` over the shares of its run, each Bernstein value scaled by `scale`
/// (with its bounds) and less the wall `by`; `None` where one's sign is not decided
/// ([`Left::value`]).
fn shares_of(pieces: &[(FaceId, Law)], scale: (f64, [f64; 2]), by: f64) -> Option<Vec<Piece>> {
    let (first, last) = (&pieces.first()?.1, &pieces.last()?.1);
    let (t0, t1) = (first.origin(), last.origin() + 1.0 / last.scale());
    let at = |j: usize| {
        pieces
            .get(j)
            .map_or(1.0, |(_, l)| (l.origin() - t0) / (t1 - t0))
    };
    let share = |(j, (_, law)): (usize, &(FaceId, Law))| {
        let left = |&v: &f64| Left::of(v, scale, by).value();
        Some(Piece {
            a: at(j),
            b: at(j + 1),
            values: law.values().iter().map(left).collect::<Option<_>>()?,
        })
    };
    pieces.iter().enumerate().map(share).collect()
}

/// The law round `f` lies in, neither it nor its `supports` moved but a face it runs into (row
/// `PF9350`, the pin's #39879: an end of the part beside a round whose law has a corner). It
/// comes off and is asked again as recorded, along the edge as the moved face ends it
/// ([`law_run_on`]). The pin keeps the round and extends its net; the ball rolled on by the
/// law is that round between the old ends, and a round of the same definition past them. A law
/// read along its edge's arc length is [`BlendWhy::Size`].
fn law_kept(
    body: &Brep,
    own: &OwnSurfaces,
    f: FaceId,
    supports: [FaceId; 2],
) -> Result<TakenLaw, OffsetError> {
    let bad = || unsupported(f, BlendWhy::Size);
    let pieces = law_pieces(body, own, supports)?;
    if pieces.iter().any(|(_, l)| l.arc_length().is_some()) {
        return Err(bad());
    }
    let (_, first) = pieces.first().ok_or_else(bad)?;
    let from = body
        .face(f)
        .and_then(|x| x.uses().next())
        .map(|u| u.edge().ends()[0])
        .ok_or_else(bad)?;
    let shares = law_scale(body, f)
        .and_then(|k| shares_of(&pieces, k, 0.0))
        .ok_or_else(bad)?;
    let law = law_wall::law_of(&shares, first.measure(), first.round(), from).ok_or_else(bad)?;
    let balls = balls_of(body, supports, &pieces);
    Ok((
        pieces.into_iter().map(|(g, _)| g).collect(),
        balls.into_iter().collect(),
        Again::RunOn(Arc::new(law)),
    ))
}

/// The scale the stored blend on `f` is placed at, with its bounds.
fn law_scale(body: &Brep, f: FaceId) -> Option<(f64, [f64; 2])> {
    let Surface::Procedural(p) = body.face(f)?.surface() else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    Some((b.scale()?, b.scale_bounds()?))
}

/// The law of the round `piece` of `body` lies in, asked along the open edge `e` of `moved`: at
/// every station of `e` the value it had there, its first and last pieces run on where `e` now
/// reaches past them, and cut where it stops short. `None` where the ends of `e` lie at no two
/// stations of the round's spine, where one of nine places evenly along `e` lies off the station
/// at the same share between them by more than the zone, where a control value of the law on
/// `e` is not above zero, or where rounding leaves one unknown by more than the zone
/// ([`law_wall::cut_to`]).
fn law_run_on(
    body: &Brep,
    own: &OwnSurfaces,
    piece: FaceId,
    moved: &Brep,
    e: EdgeId,
) -> Option<EdgeLaw> {
    let Surface::Procedural(p) = body.face(piece)?.surface() else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    let (spine, place) = (b.base().blend().spine(), b.place());
    let supports = supports_of(body, own, piece, b).ok()??;
    let pieces = law_pieces(body, own, supports).ok()?;
    let (first, last) = (&pieces.first()?.1, &pieces.last()?.1);
    let (t0, t1) = (first.origin(), last.origin() + 1.0 / last.scale());
    let edge = moved.edge(e)?;
    let [from, to] = edge.ends();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    if from == to {
        return None;
    }
    let zone = body.resolution().zone().mm();
    // how far past the spine's place at `t` a point lies along it, and the spine's direction there
    let past = |q: Point3, t: f64| {
        let dir = place.apply_vec(Vec3::from(spine.tangent_dir(t, Approach::Above)?));
        let dir = Vec3::from(dir.normalized()?);
        Some(((q - place.apply(spine.point(t))).dot(dir), dir))
    };
    // The spine's lines and circles run at one speed, so a step by it lands on the station of a
    // point beside a line at once, and closes in on one beside a circle.
    let speed = {
        let h = (t1 - t0) / 1024.0;
        let step = place.apply(spine.point(t0 + h)) - place.apply(spine.point(t0));
        step.length() / h
    };
    let station = |q: Point3| {
        let mut t = t0;
        for _ in 0..64 {
            let (off, _) = past(q, t)?;
            t += off / speed;
            if off.abs() <= zone * 1e-6 {
                break;
            }
        }
        (past(q, t)?.0.abs() <= zone).then_some(t)
    };
    let (ta, tz) = (
        station(curve.point(interval.min()))?,
        station(curve.point(interval.max()))?,
    );
    let against = tz < ta;
    let kept = (0..=8).all(|k| {
        let share = f64::from(k) / 8.0;
        let u = interval.min() + share * interval.length();
        let at = past(curve.point(u), ta + share * (tz - ta));
        let (Some((off, dir)), Some(dn)) = (at, curve.tangent_dir(u, Approach::Above)) else {
            return false;
        };
        off.abs() <= zone && (Vec3::from(dn).dot(dir) < 0.0) == against
    });
    if !kept {
        return None;
    }
    // Run on as it is stored and scaled after: a value rounded before would be off by its
    // rounding times the reach's power.
    let shares = shares_of(&pieces, (1.0, [1.0; 2]), 0.0)?;
    let share = |t: f64| (t - t0) / (t1 - t0);
    let scale = law_scale(body, piece)?;
    let ends = [share(ta.min(tz)), share(ta.max(tz))];
    let mut run = law_wall::cut_to(&shares, ends, zone / scale.0)?;
    for v in run.iter_mut().flat_map(|p| &mut p.values) {
        *v = Left::of(*v, scale, 0.0).value().filter(|v| *v > 0.0)?;
    }
    let law = law_wall::law_of(&run, first.measure(), first.round(), from)?;
    let law = if against { law.reversed() } else { law };
    Some(law.starting_at(from))
}

/// Whether the moved edge `e` of `moved` keeps the stations of the law round `piece` of `body`
/// (row `PF4819`): closed, and at each of eight places of its parameter from its vertex, run
/// the old spine's way or against it throughout, in the old spine's normal plane at the same
/// share of the law's run (from the far end where it runs against it), within the body's
/// zone. There the moved round's balls about the old centres are the law's at the same share,
/// so the law asked from the edge's vertex (reversed where the edge runs against the spine)
/// is the law less the wall. Its vertex, where the law starts on it, and whether it runs
/// against the spine; `None` where it does not keep them.
fn law_stations_kept(
    body: &Brep,
    own: &OwnSurfaces,
    piece: FaceId,
    moved: &Brep,
    e: EdgeId,
) -> Option<(VertexId, bool)> {
    let Surface::Procedural(p) = body.face(piece)?.surface() else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    let spine = b.base().blend().spine();
    let place = b.place();
    let supports = supports_of(body, own, piece, b).ok()??;
    let pieces = law_pieces(body, own, supports).ok()?;
    let (first, last) = (&pieces.first()?.1, &pieces.last()?.1);
    let (t0, t1) = (first.origin(), last.origin() + 1.0 / last.scale());
    let edge = moved.edge(e)?;
    let [a, z] = edge.ends();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    if a != z {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let kept = |against: bool| {
        (0..8).all(|k| {
            let share = f64::from(k) / 8.0;
            let u = interval.min() + share * (interval.max() - interval.min());
            let t = if against {
                t1 - share * (t1 - t0)
            } else {
                t0 + share * (t1 - t0)
            };
            let (Some(dn), Some(dt)) = (
                curve.tangent_dir(u, Approach::Above),
                spine.tangent_dir(t, Approach::Above),
            ) else {
                return false;
            };
            // the spine where the round stands
            let Some(dt) = place.apply_vec(Vec3::from(dt)).normalized() else {
                return false;
            };
            let along = Vec3::from(dn).dot(Vec3::from(dt));
            let off = curve.point(u) - place.apply(spine.point(t));
            (if against { along < 0.0 } else { along > 0.0 })
                && off.dot(Vec3::from(dt)).abs() <= zone
        })
    };
    [false, true]
        .into_iter()
        .find(|&against| kept(against))
        .map(|against| (a, against))
}

/// A law round's supports, and the distance it is asked at itself ([`law_in_place`]).
type LawAsk = ([FaceId; 2], Option<Length>);

/// A stored blend of a size law (row `PF4819`), read by [`found`]: its supports and distance
/// where it is asked itself at the distance both its supports are asked at ([`law_round`]
/// takes it off and asks the law again on the moved edge); with no distance where none of the
/// three is asked, only a face the round runs into ([`law_kept`]). Otherwise (a support moved and
/// the round not, or the faces at other distances) a law is no size a reblend
/// is asked at here: [`BlendWhy::Size`], as before. A law round with neither support beside it
/// is an ordinary face (`None`). Decided from the asks before any face is built.
fn law_in_place(
    body: &Brep,
    own: &OwnSurfaces,
    f: FaceId,
    blend: &BlendSurface,
    asked: &BTreeMap<FaceId, Length>,
) -> Result<Option<LawAsk>, OffsetError> {
    let Some([s1, s2]) = supports_of(body, own, f, blend)? else {
        return Ok(None);
    };
    let at = |g: FaceId| asked.get(&g).copied();
    let (d, d1, d2) = (at(f), at(s1), at(s2));
    if let Some(d) = d
        && d1 == Some(d)
        && d2 == Some(d)
    {
        return Ok(Some(([s1, s2], Some(d))));
    }
    if (d, d1, d2) == (None, None, None) {
        return Ok(Some(([s1, s2], None)));
    }
    Err(unsupported(f, BlendWhy::Size))
}

/// A stored blend's supports (the faces across its edges on the definition's support
/// surfaces, one face each) and its size as the blend asks it, in the body's lengths: the
/// definition's scaled as its placement scales (row `PF8767`).
pub(crate) fn stored(
    body: &Brep,
    own: &OwnSurfaces,
    f: FaceId,
    b: &BlendSurface,
) -> Result<Read, OffsetError> {
    match supports_of(body, own, f, b)? {
        Some(on) => stored_on(f, b, on),
        None => Ok(None),
    }
}

/// [`stored`] for a blend whose supports are known to be `on`.
fn stored_on(f: FaceId, b: &BlendSurface, on: [FaceId; 2]) -> Result<Read, OffsetError> {
    let Some(k) = b.scale() else {
        return Ok(None);
    };
    let blend = b.base().blend();
    let placed = |l: Length| Length::from_mm(k * l.mm());
    let size = match *blend.size() {
        Size::Constant(r) => AskSize::Radius(placed(r)),
        Size::ChordWidth(w) => AskSize::ChordWidth(placed(w)),
        // a chamfer held one distance along both faces (row PF1992) is asked again at it; two
        // distances would name a face of the moved body, and are refused as two offsets are
        Size::Chords([a, b]) if a == b => AskSize::Chamfer(Chamfer::Equal(placed(a))),
        _ => return Err(unsupported(f, BlendWhy::Size)),
    };
    Ok(Some((on, size, blend.section())))
}

/// A stored blend's supports: the faces across its edges on the definition's support
/// surfaces, one face each; `None` where they are not beside it (not this body's blend), and
/// for a blend under a map that does not scale all ways alike, which is no blend of its
/// definition's section any more: an ordinary face (row `PF8767`). A face read on its
/// net is taken on its `own` surface, and a swept wall over whatever range the support is
/// recorded on.
fn supports_of(
    body: &Brep,
    own: &OwnSurfaces,
    f: FaceId,
    b: &BlendSurface,
) -> Result<Option<[FaceId; 2]>, OffsetError> {
    Ok(matched(body, own, f, b)?.map(|walls| walls.map(|(g, _)| g)))
}

/// How a wall lies on the support a round stores for it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum On {
    /// They are one surface.
    Same,
    /// The records differ, as three makers write them ([`on_support`]; rows `PF4434`,
    /// `PF8990`): run on past the wall's end, or read on its net. Or a fourth: the round runs over
    /// the seam of a closed net and has the wall gone round more than once
    /// ([`gone_round`], issue 2829). Or a fifth: the round runs along another round, whose net it
    /// keeps ([`rolled_on`], row `PF13824`). The round is moved in place
    /// ([`in_place`]), as the pin offsets a round on a B-spline wall as itself
    /// (`surface::procedural_blend::offset::procedural_offset` gives none there). Rolled again
    /// instead, the ball runs on past the wall's end over the offset of the wall alone, not of
    /// the run-on it was made with, and gives another round there: 0.19 mm3 off on a spline
    /// prism rounded 4, wall 1, with a clean check.
    Kin,
}

/// [`supports_of`] with how each wall lies on its support.
fn matched(
    body: &Brep,
    own: &OwnSurfaces,
    f: FaceId,
    surface: &BlendSurface,
) -> Result<Option<[(FaceId, On); 2]>, OffsetError> {
    // a round held on an edge is tangent to one of them: an ordinary face too
    if !surface.base().blend().two_sided() {
        return Ok(None);
    }
    match beside(body, own, (f, surface), &mut |_| Ok(()))? {
        Some(walls) => one_each(f, &walls),
        None => Ok(None),
    }
}

/// The faces across a stored blend's edges that lie on each of its two supports.
type Walls = [BTreeMap<FaceId, On>; 2];

/// The one wall on each support: `None` where one has none, so that it is not this body's blend but
/// an ordinary face.
fn one_each(f: FaceId, [a, b]: &Walls) -> Result<Option<[(FaceId, On); 2]>, OffsetError> {
    let (Some((&s1, &on1)), Some((&s2, &on2))) = (a.first_key_value(), b.first_key_value()) else {
        return Ok(None);
    };
    if a.len() != 1 || b.len() != 1 || s1 == s2 {
        return Err(unsupported(f, BlendWhy::Supports));
    }
    Ok(Some([(s1, on1), (s2, on2)]))
}

/// What reading a surface's record costs: its control points, or its net's, one for a closed form.
fn record(s: &Surface) -> usize {
    match s {
        Surface::Nurbs(n) => n.points().points().len(),
        Surface::Procedural(p) => p.net().points().points().len(),
        _ => 1,
    }
}

/// The spans of the pcurve that a use's one enclosure reads, a chart's those of its curve in space.
fn spans(u: &UseGeom) -> usize {
    let UseGeom::Pcurve { curve, interval } = u else {
        return 1;
    };
    match curve {
        Curve2::Nurbs(n) => {
            let past = n.knots().partition_point(|&k| k <= interval.min());
            1 + (n.knots().partition_point(|&k| k < interval.max())).saturating_sub(past)
        }
        Curve2::OnChart(c) => c.spans_over(interval.min(), interval.max()),
        _ => 1,
    }
}

/// Asked for the work of each step before it is done; its error ends the read.
type Pay<'a> = dyn FnMut(usize) -> Result<(), OffsetError> + 'a;

/// The [`Walls`] of the stored blend `f`. The one place the records are compared, in the body's
/// frame: what is decided from how they matched reads it here, for a second comparison would have to
/// place the supports again. `pay` is asked before each step for the control points and the uses it
/// reads.
///
/// Each face across is read once, however many edges it has with the blend, and only for what its kind
/// leaves open: its run in uv where the two records can be on each other ([`can_be_on`]), its box where
/// two of one kind are compared.
fn beside(
    body: &Brep,
    own: &OwnSurfaces,
    (f, surface): (FaceId, &BlendSurface),
    pay: &mut Pay<'_>,
) -> Result<Option<Walls>, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    if surface.scale().is_none() {
        return Ok(None);
    }
    let blend = surface.base().blend();
    let mut supports = 0;
    for s in blend.supports() {
        supports += record(s.surface());
        pay(poles(s.rail()))?;
    }
    pay(supports)?;
    // A body moved, turned, mirrored or scaled keeps the blend as it was made and its
    // placement apart: its supports are compared where the body stands, each rail in the
    // parameters its placed support has.
    let placed = if *surface.place() == Affine::IDENTITY {
        None
    } else {
        let [a, b] = blend.supports();
        let image = |s: &Surface| {
            s.transformed(surface.place())
                .map_err(|_| unsupported(f, BlendWhy::Supports))
        };
        Some([image(a.surface())?, image(b.surface())?])
    };
    // where on each support the round's rail runs, over the whole of its net
    let run = surface.base().net().domain().x_interval();
    let mut rails = blend.supports().each_ref().map(|s| {
        let p = s.rail().enclose_boxed_over(run.min(), run.max());
        Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)
    });
    for (rail, (_, map)) in rails.iter_mut().zip(placed.iter().flatten()) {
        *rail = rail.and_then(|r| {
            let (a, b) = (map.apply(r.min()), map.apply(r.max()));
            Extent2d::from_bounds(a.x.min(b.x), a.y.min(b.y), a.x.max(b.x), a.y.max(b.y))
        });
    }
    let mut on: Walls = [BTreeMap::new(), BTreeMap::new()];
    let res = body.resolution();
    let mut reach: Option<Option<Extent3d>> = None;
    let mut seen = BTreeSet::from([f]);
    for u in face.uses() {
        pay(1 + u.edge().fins().len())?;
        for n in u.edge().fins() {
            if !seen.insert(n.face) {
                continue;
            }
            let Some(g) = body.face(n.face) else { continue };
            let wall = own.get(&n.face).unwrap_or_else(|| g.surface());
            pay(2 * record(g.surface()) + record(wall) + supports)?;
            // a round that runs along another round stores that one's net for it (`rolled_on`)
            let earlier = rolled_on(wall);
            let mut ran: Option<Option<Extent2d>> = None;
            let mut over: Option<Option<Extent3d>> = None;
            for (k, s) in blend.supports().iter().enumerate() {
                let surface = placed
                    .as_ref()
                    .and_then(|v| v.get(k))
                    .map_or_else(|| s.surface(), |(placed, _)| placed);
                // a round over the seam of a closed net has the wall gone round more than once
                let mut kin = matches!((wall, surface), (Surface::Nurbs(net), Surface::Nurbs(on))
                    if gone_round(net, on, res));
                if !kin
                    && let Some(rail) = rails.get(k).copied().flatten()
                    && can_be_on(g.surface(), surface)
                {
                    let uv = match ran {
                        Some(uv) => uv,
                        None => *ran.insert(ran_over(g, pay)?),
                    };
                    let read = own.contains_key(&n.face);
                    kin = uv
                        .is_some_and(|uv| on_support((g.surface(), uv, read), surface, rail, res));
                }
                if !kin && let (Some(net), Surface::Nurbs(on)) = (&earlier, surface) {
                    let Surface::Nurbs(own) = net else { continue };
                    kin = gone_round(own, on, res)
                        || apart(own, on).is_some_and(|d| d <= res.zone().mm());
                    if !kin && let Some(rail) = rails.get(k).copied().flatten() {
                        let uv = match ran {
                            Some(uv) => uv,
                            None => *ran.insert(ran_over(g, pay)?),
                        };
                        kin = uv.is_some_and(|uv| on_support((net, uv, false), surface, rail, res));
                    }
                }
                // One point set, whatever frame: a support whose face had its seam turned
                // about its axis (the shell's seam step) is the same cylinder on another
                // frame, so its round is still this body's.
                let same = if kin {
                    false
                } else if core::mem::discriminant(wall) != core::mem::discriminant(surface) {
                    // two kinds are never one record
                    continue;
                } else if let (Surface::Nurbs(net), Surface::Nurbs(on)) = (wall, surface) {
                    // nor are two nets ever one but as records, whatever they are read over: to the
                    // resolution, since a body moved twice has its wall rounded twice and the
                    // support placed once
                    wall == surface || apart(net, on).is_some_and(|d| d <= res.zone().mm())
                } else {
                    // The two faces' reach: where a support's surface must agree with the face's.
                    // Without a box only the same record is the same surface.
                    let over = if let Some(over) = over {
                        over
                    } else {
                        let reach = match reach {
                            Some(reach) => reach,
                            None => *reach.insert(paid::bounding_box(face, pay)?),
                        };
                        let all = match reach {
                            Some(reach) => paid::bounding_box(g, pay)?.map(|b| b.union(reach)),
                            None => None,
                        };
                        *over.insert(all)
                    };
                    over.as_ref().map_or_else(
                        || wall == surface,
                        |o| same_surface(wall, surface, o, res) || one_sweep(wall, surface),
                    )
                };
                let how = match (kin, same) {
                    (true, _) => On::Kin,
                    (false, true) => On::Same,
                    (false, false) => continue,
                };
                if let Some(set) = on.get_mut(k) {
                    set.insert(n.face, how);
                }
            }
        }
    }
    Ok(Some(on))
}

/// Whether the wall `g` lies on `support`, a round's stored support, though the two records
/// differ. Three makers write such a pair:
/// - the round ran past the end of its wall (row `PF1955`): its support is the wall's net run on
///   ruled past its sides ([`NurbsSurface::ruled_around`]), the wall's own net inside them;
/// - the wall was put on its net for the offset ([`crate::read_nets`]): the support is still
///   the procedural surface that net is of, over the same `uv`. Or the support is a net over the
///   wall's own box: a round rolled on a chamfer stores the chamfer's net, and the chamfer was `read`
///   on its net here, made once more. Two nets of one box where none was read are compared as
///   records, within the same zone, by [`beside`] and not here;
/// - the wall was flat on a net when the round was rolled and is on its plane now, or the
///   other way round ([`flat_on`]). This compares the two records; no face changes its kind.
///
/// Read from the records: the run-on (or the net) is made again as its maker makes it, and is
/// the wall's where the two are one net but for rounding ([`apart`]). That bounds them inside
/// the nets' knots. The wall's region (`uv`, the uses as they run, [`ran_over`]) and the
/// round's `rail` on the support may pass a net's end, by a rounding of the parameters or more:
/// how far either surface goes in space over that stretch is bounded ([`travel`]) and counted
/// against the zone with the rest, since beside a far origin a rounding of a parameter is no
/// small step in space. On a flat wall the height past the end is bounded instead
/// ([`flat_on`]), as a round's net runs on well past its face.
///
/// **What it shows is where the surfaces lie, not how they slope**: two nets within the zone at
/// every control point can still turn from each other over a short span. That the round is
/// tangent to its wall comes from its making, and that the two still meet after the move is
/// assumed from it: the moved rail's gap from both faces is measured and the round recorded as
/// owed ([`crate::moved_round`], [`Owed::MovedRound`]).
fn on_support(
    (g, uv, read): (&Surface, Extent2d, bool),
    support: &Surface,
    rail: Extent2d,
    res: Resolution,
) -> bool {
    let wall = match (g, support) {
        (Surface::Plane(p), Surface::Nurbs(n)) => return flat_on(n, support, p, rail, res),
        (Surface::Nurbs(n), Surface::Plane(p)) => return flat_on(n, g, p, uv, res),
        (Surface::Nurbs(wall), _) => wall,
        _ => return false,
    };
    // the two nets' distance inside the knots, and each one's way past them, over the wall's
    // region and over the rail: a run-on starts as the wall goes on, so the wall's bounds its
    // own there
    let one = |a: &NurbsSurface<3>, b: &NurbsSurface<3>| {
        apart(a, b).is_some_and(|d| {
            let past = travel(wall, g, uv) + travel(b, support, rail);
            (Ivl::from(d) + Ivl::from(2.0) * past).hi <= res.zone().mm()
        })
    };
    match support {
        Surface::Nurbs(s) => {
            let (d, to) = (wall.domain(), s.domain());
            if to == d {
                return read && one(wall, s);
            }
            let past = to.min().x <= d.min().x
                && to.min().y <= d.min().y
                && to.max().x >= d.max().x
                && to.max().y >= d.max().y;
            past && wall.ruled_around(to).is_ok_and(|r| one(&r, s))
        }
        Surface::Procedural(p) if !matches!(p.definition(), Definition::Blend(_)) => p
            .net_over(&scx_surface::one_period(support, uv))
            .is_some_and(|(net, _)| one(wall, net)),
        _ => false,
    }
}

/// The net a later round keeps for the round `wall` where it runs along it: the trace rolls the ball
/// on that net, whose points are the round's at the same `uv` (`Procedural::exact_shared_net`). `None` for
/// a wall that is no stored blend. Row `PF13824`.
fn rolled_on(wall: &Surface) -> Option<Surface> {
    let Surface::Procedural(p) = wall else {
        return None;
    };
    p.exact_shared_net().cloned().map(Surface::Nurbs)
}

/// Whether `support` is the closed net `wall` gone round more than once
/// ([`scx_blend::unrolled_like`]), the two nowhere farther apart than the zone: a body moved twice
/// has its wall rounded twice and the support placed once.
fn gone_round(wall: &NurbsSurface<3>, support: &NurbsSurface<3>, res: Resolution) -> bool {
    scx_blend::unrolled_like(wall, support)
        .and_then(|u| apart(&u, support))
        .is_some_and(|d| d <= res.zone().mm())
}

/// Whether [`on_support`] compares two records of these kinds at all: it says no to any other pair.
fn can_be_on(g: &Surface, support: &Surface) -> bool {
    match (g, support) {
        (Surface::Plane(_), Surface::Nurbs(_))
        | (Surface::Nurbs(_), Surface::Plane(_) | Surface::Nurbs(_)) => true,
        (Surface::Nurbs(_), Surface::Procedural(p)) => {
            !matches!(p.definition(), Definition::Blend(_))
        }
        _ => false,
    }
}

/// A box of the parameters the face `g` runs over, as its uses run: [`scx_brep::Face::uv_box`]
/// is cut to the ends of the surface's domain and drops what a use runs past them. `pay` is asked for
/// the box ([`paid::uv_box`]), and for the spans of each use before it is enclosed.
fn ran_over(g: scx_brep::Face<'_>, pay: &mut Pay<'_>) -> Result<Option<Extent2d>, OffsetError> {
    let Some(mut all) = paid::uv_box(g, pay)? else {
        return Ok(None);
    };
    for u in g.uses() {
        pay(spans(u.geom()))?;
        let run = match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                let p = curve.enclose_boxed_over(interval.min(), interval.max());
                Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)
            }
            UseGeom::Point(p) => Extent2d::from_bounds(p.x, p.y, p.x, p.y),
        };
        let Some(run) = run else { return Ok(None) };
        all = all.union(run);
    }
    Ok(Some(all))
}

/// What a sum of the control values of `n` (the net of `s`) can grow to over the box `at` of
/// its parameters, against their largest: 1 inside the knots, where the basis is a mean.
///
/// Past the knots a net is its end piece's polynomial continued. That piece's Bernstein
/// coefficients are means of the control values, and at `x` spans past an end the Bernstein
/// polynomials of degree `n` sum, taken as sizes, to `(1 + 2 x)^n`: the growth, each way. A
/// direction in which `s` repeats is taken back by whole periods, and then nothing passes the
/// knots by more than they fall short of a period.
fn growth(n: &NurbsSurface<3>, s: &Surface, at: Extent2d) -> Ivl {
    let (one, two, none) = (Ivl::from(1.0), Ivl::from(2.0), Ivl::from(0.0));
    let repeats = s.domain();
    let mut grown = one;
    for (axis, at, dom) in [
        (ParamAxis::U, at.x_interval(), repeats.u),
        (ParamAxis::V, at.y_interval(), repeats.v),
    ] {
        let knots = n.knot_vector(axis);
        let (lo, hi) = knots.ends();
        let (from, to) = (Ivl::from(lo), Ivl::from(hi));
        let (mut below, mut above) = (from - Ivl::from(at.min()), Ivl::from(at.max()) - to);
        if let ParamDomain::Periodic { period, .. } = dom
            && period > 0.0
        {
            let turn = Ivl::from(((at.mid() - lo.midpoint(hi)) / period).round()) * period.into();
            let short = (Ivl::from(period) - (to - from)).hi;
            below = Ivl::from((below + turn).hi.min(short));
            above = Ivl::from((above - turn).hi.min(short));
        }
        let inner = || (knots.knots().iter().copied()).filter(|&t| t > lo && t < hi);
        let first = Ivl::from(inner().next().unwrap_or(hi)) - from;
        let last = to - Ivl::from(inner().next_back().unwrap_or(lo));
        let over = |past: Ivl, span: Ivl| {
            if past.hi > 0.0 {
                (one + two * none.hull(Ivl::from(past.hi)) / span).hi
            } else {
                1.0
            }
        };
        let by = over(below, first).max(over(above, last));
        if by > 1.0 {
            grown = (0..knots.degree()).fold(grown, |g, _| g * Ivl::from(by));
        }
    }
    grown
}

/// The control values `value(H, w)` of the net's stored homogeneous points and weights, with
/// the least and the greatest weight.
fn control<T>(n: &NurbsSurface<3>, value: impl Fn(&[f64; 3], f64) -> T) -> (Vec<T>, [f64; 2]) {
    match (n.weighted_points(), n.weights()) {
        (Some(h), Some(w)) => (
            (h.points().iter().zip(w.points()).map(|(h, &w)| value(h, w))).collect(),
            (w.points().iter()).fold([f64::INFINITY, 0.0], |[a, b], &w| [a.min(w), b.max(w)]),
        ),
        _ => (
            n.points().points().iter().map(|h| value(h, 1.0)).collect(),
            [1.0; 2],
        ),
    }
}

/// The least the weights `[least, most]` can come to where the basis has grown to `grown`
/// ([`growth`]): its values sum to one, so those below zero come to `m`, half of what it has grown by, at most,
/// and the rest to `1 + m`. Equal weights stay as they are.
fn least_weight([least, most]: [f64; 2], grown: Ivl) -> f64 {
    let more = (grown - Ivl::from(1.0)) / Ivl::from(2.0);
    (Ivl::from(least) - (Ivl::from(most) - Ivl::from(least)) * more).lo
}

/// How far the net `n` of `s` goes in space, at most, past its knots within the box `at` of its
/// parameters: from the nearest point of the knots' box to any point of `at`. Nothing where
/// `at` lies inside, infinite where a weight may vanish.
///
/// The basis moves by at most `growth - 1` in all, so the net's homogeneous points about one of
/// its own, of size `r` at most, move by `r` times that, and the weights by theirs.
fn travel(n: &NurbsSurface<3>, s: &Surface, at: Extent2d) -> Ivl {
    let grown = growth(n, s, at);
    if grown.hi <= 1.0 {
        return Ivl::from(0.0);
    }
    let Some(o) = n.points().points().first().map(|o| o.map(Ivl::from)) else {
        return Ivl::from(f64::INFINITY);
    };
    let (sizes, weights) = control(n, |h, w| {
        let [x, y, z] = *h;
        let d =
            [(x, o[0]), (y, o[1]), (z, o[2])].map(|(x, o)| (Ivl::from(x) - Ivl::from(w) * o).mag());
        scx_num::interval::norm3_upper(d)
    });
    let r = Ivl::from(sizes.into_iter().fold(0.0, f64::max));
    let moved = r * (Ivl::from(grown.hi) - Ivl::from(1.0));
    let least = least_weight(weights, grown);
    if !(least > 0.0 && moved.is_finite()) {
        return Ivl::from(f64::INFINITY);
    }
    let weighed = if n.is_rational() {
        moved + moved * Ivl::from(weights[1]) / Ivl::from(weights[0])
    } else {
        moved
    };
    Ivl::from((weighed / Ivl::from(least)).hi)
}

/// Whether the net `n` of `s` lies in the plane `p` over the box `at` of its parameters, within
/// the zone, rounding counted.
///
/// Inside the knots every point of the net is a weighted mean of its control points, the
/// weights above zero, so none is higher than the highest of them; past them the heights grow
/// as [`growth`] says. A rational net's are the ratios of its stored homogeneous points and
/// weights, which are what it evaluates.
fn flat_on(
    n: &NurbsSurface<3>,
    s: &Surface,
    p: &scx_surface::Plane,
    at: Extent2d,
    res: Resolution,
) -> bool {
    let o = p.frame().origin().to_array().map(Ivl::from);
    let z = p.frame().z().as_vec().to_array().map(Ivl::from);
    let dot = |a: [Ivl; 3]| a[0] * z[0] + a[1] * z[1] + a[2] * z[2];
    // `z` is a unit vector but for its rounding: the height is over its length
    let zone = Ivl::from(res.zone().mm()) * dot(z).sqrt();
    let (heights, weights) = control(n, |h, w| {
        let [x, y, t] = *h;
        let k = Ivl::from(w);
        let from = [(x, o[0]), (y, o[1]), (t, o[2])].map(|(x, o)| Ivl::from(x) - k * o);
        (dot(from).mag(), w)
    });
    let grown = growth(n, s, at);
    if grown.hi <= 1.0 {
        return heights.iter().all(|&(h, w)| h <= (zone * Ivl::from(w)).lo);
    }
    let least = least_weight(weights, grown);
    let highest = heights.iter().fold(0.0, |m: f64, &(h, _)| m.max(h));
    least > 0.0
        && grown.is_finite()
        && (Ivl::from(highest) * grown).hi <= (zone * Ivl::from(least)).lo
}

/// How far apart two nets of equal knots and weights are, at most, at any parameter inside the
/// knots ([`NurbsSurface::distance`], which reads the stored homogeneous points and counts every
/// rounding); `None` where knots or weights differ.
fn apart(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> Option<f64> {
    let same = [ParamAxis::U, ParamAxis::V]
        .iter()
        .all(|&axis| a.knot_vector(axis) == b.knot_vector(axis))
        && a.weights() == b.weights();
    same.then(|| a.distance(b).ok()).flatten()
}

/// Where [`analytic`] marks the rounds of a chain, and a round beside a face in pieces.
type Marks<'a> = (&'a mut Links, &'a mut BTreeSet<FaceId>);

/// An analytic round (`LO6`, a chain of this one cylinder or torus) when a face across one of
/// its rulings (a cylinder's lines, a torus's circles) is asked; its supports are those
/// faces, its size the radius of its section. The chain may be of several rounds (put in
/// `linked`), none asked, each on an asked face. Under [`Moves::Turned`] they each lie on one
/// flat that stays instead, and those on no asked face come off and are made again with the
/// rest (row `PF736`): the body turned first and rounded after, its rounds mitred again where
/// a turned side meets one that stays.
/// With `picked`, `f` is read as a round though no face across its rulings is asked: it is
/// asked itself ([`picked`]).
///
/// With `each`, where faces of a body are offset and the rest kept, rounds of the chain may be
/// asked too: the chain comes off whole and each asked round goes back at its own new radius,
/// the others at theirs (the pin's `picked_rounds` and `with_rounds_at_their_ends`, row
/// `PF9762`). Only a chain every round of which is asked with both its sides is moved round by
/// round. A round alone whose supports lie in pieces is put in `split`, one piece of each its
/// support ([`parted`]).
fn analytic(
    body: &Brep,
    f: FaceId,
    radius: Length,
    (asked, moves, (linked, split), (picked, each)): (
        &BTreeMap<FaceId, Length>,
        Moves,
        Marks<'_>,
        (bool, bool),
    ),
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
    if !carried && !picked && !across.iter().any(|g| asked.contains_key(g)) {
        return Ok(None);
    }
    // A round of a chain read from another of its rounds is proved already.
    if linked.contains(&f) {
        across.retain(|g| !linked.contains(g));
    } else {
        // the read of the chain and the walk over its balls are on one balance
        let mut balance = cx.budget();
        let chain = match cx.metered(&mut balance, |cx| identified(body, f, cx)) {
            // A NURBS round read from samples is not offset as a round (yet): offset it as
            // the face it is, as before NURBS rounds were read.
            Ok(Recognised::Found(chain)) if !matches!(chain.how(), Identified::Sampled) => chain,
            Ok(Recognised::NotRecognised {
                why: NotAFillet::NotTangent { edge } | NotAFillet::TangencyUndecided { edge },
            }) if !picked
                && !asked.contains_key(&f)
                && nearly_round(body, f, radius, &across, &mut balance, cx)? =>
            {
                return Err(unsupported(f, BlendWhy::NotTangent { edge }));
            }
            // A cut whose wall runs along the round (a bend relief) is no rail of it: it is still
            // the round of its two faces (row PF9490).
            Ok(Recognised::NotRecognised {
                why:
                    NotAFillet::NotTangent { .. }
                    | NotAFillet::TangencyUndecided { .. }
                    | NotAFillet::RailsOffTwoSides,
            }) if !picked && !asked.contains_key(&f) => {
                return Ok(cx
                    .metered(&mut balance, |cx| cuts::read(body, f, radius, asked, cx))?
                    .map(|on| (on, AskSize::Radius(radius), Section::Circle)));
            }
            Ok(_) => return Ok(None),
            Err(e) => return Err(e),
        };
        debug_assert!(matches!(
            chain.how(),
            Identified::ByPredicate | Identified::Certified
        ));
        // A circular round over a tight convex corner may be stored as
        // a revolved blend (the major radius is smaller than the tube).
        // Only follow it as part of a certified, constant circular chain
        // beside the moved plane. Its rails come from the stored supports. A ball where the
        // chain's rounds meet comes off with them, and the blend of their edges makes it again
        // (a block's rim rounded as its upright edges are; row PF7800, pin #33597).
        let rounds = chain.kinds().iter().zip(chain.circles()).all(|(k, r)| {
            matches!(k, RoundKind::Cylinder | RoundKind::Torus)
                || (matches!(k, RoundKind::Blend) && r.is_some())
                || (moves == Moves::Offset && matches!(k, RoundKind::Sphere))
        });
        // Under a turn a round of the chain that is asked is a drafted face, never carried:
        // the chain that follows is the rest of it (the pin's `collect` reads each blend beside
        // a moved face alone and skips the moved ones; #26102, the gusset's base root round
        // beside its drafted wall root round, row `PF2680`).
        let members: Vec<FaceId> = chain
            .faces()
            .iter()
            .copied()
            .filter(|g| moves == Moves::Offset || !asked.contains_key(g))
            .filter(|&g| moves == Moves::Offset || g == f || !stands_on(body, g, chain.faces()))
            .collect();
        // whether `g` meets a face that is `of`, along its sides alone where `ruled`
        let beside = |g: FaceId, ruled: bool, of: &dyn Fn(&FaceId) -> bool| {
            body.face(g).is_some_and(|h| {
                h.uses()
                    .filter(|u| !ruled || rules(h.surface(), u.edge().shape()))
                    .any(|u| u.edge().fins().any(|n| n.face != g && of(&n.face)))
            })
        };
        // Rounds meeting in balls run on as one chain round every edge at the corner. Only
        // those on a moved face come off, with the balls they end on: a rim's rounds, not the
        // upright ones below the balls, which run on to the moved top (row `PF7800`).
        let (members, left) = if moves == Moves::Offset
            && chain.kinds().iter().any(|k| matches!(k, RoundKind::Sphere))
        {
            let ball = |g: &FaceId| {
                body.face(*g)
                    .is_some_and(|h| matches!(h.surface(), Surface::Sphere(_)))
            };
            let mut on: BTreeSet<FaceId> = members
                .iter()
                .copied()
                .filter(|g| {
                    !ball(g)
                        && (*g == f
                            || (each && asked.contains_key(g))
                            || beside(*g, true, &|n| asked.contains_key(n)))
                })
                .collect();
            if each {
                with_whole_balls(body, &members, asked, &mut on, &mut balance, cx)?;
            }
            members.into_iter().partition(|g| {
                on.contains(g) || (ball(g) && beside(*g, false, &|n| on.contains(n)))
            })
        } else {
            (members, Vec::new())
        };
        let alone = members == [f];
        // A chain asked whole (a shell's rounds beside the face that stays) is offset round by
        // round, each as itself or dropped, as the pin's extended offset offsets every asked
        // face: its rounds are not carried together.
        let whole = members.iter().all(|&g| {
            asked.contains_key(&g) && !(each && beside(g, true, &|n| !asked.contains_key(n)))
        });
        if !rounds || (!whole && !each && members.iter().any(|g| *g != f && asked.contains_key(g)))
        {
            return Err(unsupported(f, BlendWhy::Chain));
        }
        if !alone && !whole {
            across.retain(|g| !members.contains(g));
            let stays = across.iter().find(|g| !asked.contains_key(g));
            // The common support can itself turn. Require the same
            // plane on a rail of every member, not just at an end.
            let mut common: BTreeSet<_> = across
                .iter()
                .copied()
                .filter(|g| {
                    asked.contains_key(g)
                        && body
                            .face(*g)
                            .is_some_and(|h| matches!(h.surface(), Surface::Plane(_)))
                })
                .collect();
            let mut needs_common = false;
            // Each of the chain's rounds lies on an asked face; under a turn also on the one
            // that stays, which the others lean against. The rounds end on two faces, or on none
            // in a ring: a further one is a hole's or a pocket's in the rounds, which the heal
            // does not close. Nor does it where they end on a round that is none of the chain's,
            // a cut in its contacts. It is not asked to.
            let mut sides: BTreeSet<FaceId> = BTreeSet::new();
            let mut ends: BTreeSet<FaceId> = BTreeSet::new();
            let mut ring = true;
            for (&id, rails) in chain.faces().iter().zip(chain.supports()) {
                if !members.contains(&id) {
                    continue;
                }
                let Some(g) = body.face(id) else { continue };
                let mut near: BTreeSet<FaceId> = BTreeSet::new();
                // the faces along its own sides, across its rulings
                let mut own: BTreeSet<FaceId> = BTreeSet::new();
                let stored_rails = matches!(g.surface(), Surface::Procedural(_)).then_some(rails);
                for u in g.uses() {
                    let ruling = rules(g.surface(), u.edge().shape());
                    for n in u.edge().fins().filter(|n| n.face != g.id()) {
                        near.insert(n.face);
                        if ruling || stored_rails.is_some_and(|s| s.contains(&n.face)) {
                            sides.insert(n.face);
                            own.insert(n.face);
                        } else {
                            ends.insert(n.face);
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
                if moves == Moves::Turned {
                    common.retain(|s| own.contains(s));
                    needs_common |= !stays.is_some_and(|s| near.contains(s)) && !between_turned;
                }
                ring &= near.iter().filter(|n| members.contains(n)).count() > 1;
            }
            if needs_common && common.is_empty() {
                return Err(unsupported(f, BlendWhy::Chain));
            }
            ends.retain(|n| !sides.contains(n) && !members.contains(n) && !left.contains(n));
            let cut = |n: &FaceId| {
                body.face(*n).is_some_and(|g| {
                    g.uses().any(|u| {
                        rules(g.surface(), u.edge().shape())
                            && u.edge().fins().any(|o| asked.contains_key(&o.face))
                    })
                })
            };
            // Where all the rounds at a ball come off, the third of them has an end of its own.
            let balls = members.iter().filter(|&&g| {
                let is = |s: &Surface| matches!(s, Surface::Sphere(_));
                each && body.face(g).is_some_and(|h| is(h.surface()))
                    && !beside(g, false, &|n| left.contains(n))
            });
            let most = if ring { 0 } else { 2 + balls.count() };
            if moves == Moves::Offset && (ends.len() > most || ends.iter().any(cut)) {
                return Err(unsupported(f, BlendWhy::Chain));
            }
            linked.extend(members.iter().copied());
        }
    }
    let mut it = across.iter().copied();
    let on = match (it.next(), it.next(), it.next()) {
        (Some(s1), Some(s2), None) => Some([s1, s2]),
        (Some(_), Some(_), Some(_)) if each && moves == Moves::Offset && !linked.contains(&f) => {
            split.insert(f);
            parted::supports(body, &across, asked, cx)?
        }
        _ => None,
    };
    // One that runs into the round beside it in an S stays on the body too: with the two smooth into each
    // other there is no edge to take it back to (#3771).
    if let (Some(on), true) = (on, each && moves == Moves::Offset)
        && let Some((_, flat)) = parted::s_of(body, f, on, &mut cx.budget(), cx)?
    {
        // beside a picked round alone it is the one that holds its place
        if !asked.contains_key(&flat) && !asked.contains_key(&f) {
            return Ok(None);
        }
        split.insert(f);
    }
    let on = on.ok_or_else(|| unsupported(f, BlendWhy::Supports))?;
    Ok(Some((on, AskSize::Radius(radius), Section::Circle)))
}

/// `on`, the rounds of the chain `members` that come off, with those that come off for a ball they
/// share. A ball goes back on the edge between one round that stays and the asked face the others
/// roll on, at its size and theirs. At any other, or where one of its rounds is asked, its rounds
/// all come off, and so on along the chain.
///
/// Each ball is decided once, when a round that comes off first reaches it. That is enough: the
/// asked rounds and those on an asked face are in `on` from the start, so a round added later
/// never changes the answer.
///
/// **Cost.** One step for each edge use of the chain's faces and one for each round that ends on
/// a ball a round reached, each charged as it is taken, the stop polled with it.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
fn with_whole_balls(
    body: &Brep,
    members: &[FaceId],
    asked: &BTreeMap<FaceId, Length>,
    on: &mut BTreeSet<FaceId>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let mut step = |cx: &mut Cx<'_>| {
        feet::pay((&mut *balance, cx.stop))?;
        cx.scratch.note_charged(1);
        Ok(())
    };
    let chain: BTreeSet<FaceId> = members.iter().copied().collect();
    // the balls, the balls each round ends on, the rounds that end on each ball, and the rounds
    // that roll on an asked face
    let mut balls: BTreeSet<FaceId> = BTreeSet::new();
    let mut ends: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    let mut rolls: BTreeSet<FaceId> = BTreeSet::new();
    for &g in members {
        let Some(face) = body.face(g) else { continue };
        if matches!(face.surface(), Surface::Sphere(_)) {
            balls.insert(g);
        }
        for u in face.uses() {
            step(cx)?;
            let along = rules(face.surface(), u.edge().shape());
            for n in u.edge().fins().map(|n| n.face).filter(|&n| n != g) {
                if chain.contains(&n) {
                    ends.entry(g).or_default().insert(n);
                }
                if along && asked.contains_key(&n) {
                    rolls.insert(g);
                }
            }
        }
    }
    let mut todo: Vec<FaceId> = on.iter().copied().collect();
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    while let Some(round) = todo.pop() {
        for ball in ends.get(&round).into_iter().flatten() {
            if !balls.contains(ball) || !seen.insert(*ball) {
                continue;
            }
            let (mut gone, mut stay) = (Vec::new(), Vec::new());
            for &n in ends.get(ball).into_iter().flatten() {
                if !balls.contains(&n) {
                    step(cx)?;
                    if on.contains(&n) {
                        &mut gone
                    } else {
                        &mut stay
                    }
                    .push(n);
                }
            }
            let kept = stay.len() <= 1
                && gone.iter().all(|n| !asked.contains_key(n))
                && gone.iter().any(|n| rolls.contains(n));
            if !kept {
                on.extend(stay.iter().copied());
                todo.extend(stay);
            }
        }
    }
    Ok(())
}

/// The ball `f` where rounds of a chain meet, taken off with those that are `linked`: its
/// supports and how it is made again (row `PF7800`). Beside a round that stays it was the blend
/// of the edge between that round and the moved face, and is made again there. Beside none its
/// rounds' blend makes it, at their corner.
fn ball(
    body: &Brep,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    linked: &BTreeSet<FaceId>,
) -> Result<([FaceId; 2], Route), OffsetError> {
    let beside = |g: FaceId| -> BTreeSet<FaceId> {
        body.face(g)
            .into_iter()
            .flat_map(|h| h.uses().flat_map(|u| u.edge().fins().map(|n| n.face)))
            .filter(|n| *n != g)
            .collect()
    };
    let (gone, stay): (BTreeSet<FaceId>, BTreeSet<FaceId>) =
        beside(f).into_iter().partition(|g| linked.contains(g));
    if stay.is_empty() {
        return Ok(([f, f], Route::Exact(None)));
    }
    let moved: BTreeSet<FaceId> = gone
        .iter()
        .flat_map(|g| beside(*g))
        .filter(|g| asked.contains_key(g))
        .collect();
    let (mut stay, mut moved) = (stay.into_iter(), moved.into_iter());
    match (moved.next(), moved.next(), stay.next(), stay.next()) {
        (Some(m), None, Some(s), None) => Ok(([m, s], Route::Reblend)),
        _ => Err(unsupported(f, BlendWhy::Chain)),
    }
}

/// Whether the cylinder or torus `f` of `radius`, not read as a round, is one to the body's
/// resolution (row `PF7932`): it lies between two faces (`across`) that meet at an angle, and
/// each of its rails is proved within `zone / radius` of tangent, so no rail stands further than
/// the resolution from where the ball touches. Such a face is no ordinary one: moved as one, it
/// keeps its place while its support leaves it, and the body comes out wrong without a word.
///
/// **Cost.** Only a face whose tangency was just refused is read: one tangency proof per rail, and the
/// look at how the two faces stand, on `balance`.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] and a stop: neither says that a rail is not tangent.
fn nearly_round(
    body: &Brep,
    f: FaceId,
    radius: Length,
    across: &BTreeSet<FaceId>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    if across.len() != 2 {
        return Ok(false);
    }
    let Some(face) = body.face(f) else {
        return Ok(false);
    };
    let most = body.resolution().zone().mm() / radius.mm();
    // (as wide an angle is no reading of a round this small)
    if most >= PIN_TANGENCY_DEG.to_radians() {
        return Ok(false);
    }
    let surface = face.surface();
    for u in face.uses().filter(|u| rules(surface, u.edge().shape())) {
        let e = u.edge();
        if !e.fins().any(|n| across.contains(&n.face)) {
            continue;
        }
        let tangent = charged(
            cx,
            balance,
            |budget, stop| match scx_bodyq::tangent_all_along(body, e.id(), most, budget, stop) {
                Ok(found) => Ok(matches!(found, scx_bodyq::Tangency::Tangent { .. })),
                Err(BodyqError::Cancelled) => Err(OffsetError::Local(LocalError::Stopped)),
                Err(BodyqError::Exhausted { .. }) => Err(OffsetError::Exhausted),
                Err(_) => Ok(false),
            },
        )?;
        if !tangent {
            return Ok(false);
        }
    }
    Ok(cx.metered(balance, |cx| cuts::meet(body, f, across, cx))? != Meet::Parallel)
}

/// The pin's `at_an_angle`: a round's normals at its two rails, within its 2 degree tangency
/// (`TANGENCY_TOL_DEG`) of parallel either way, are a half round's.
fn at_an_angle([n1, n2]: [Vec3; 2]) -> bool {
    let limit = fmath::cos(PIN_TANGENCY_DEG.to_radians());
    let cos = n1.dot(n2);
    cos > -limit && cos < limit
}

/// [`scx_local::blend::identify`], where a tangency left undecided because the work ran out is no
/// answer about the body (row `PF10409`). Every reader of a round here goes
/// through this or [`identified_as_stored`].
///
/// # Errors
///
/// `identify`'s; [`OffsetError::Exhausted`] where its proof ran out of work before it was decided.
pub(crate) fn identified(
    body: &Brep,
    f: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Recognised<FilletChain>, OffsetError> {
    told(scx_local::blend::identify, body, f, cx)
}

/// [`identified`] by [`scx_local::blend::identify_as_stored`]: of rounds of which nothing would be
/// left alone (row PF10281).
///
/// # Errors
///
/// As [`identified`].
pub(crate) fn identified_as_stored(
    body: &Brep,
    f: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Recognised<FilletChain>, OffsetError> {
    told(scx_local::blend::identify_as_stored, body, f, cx)
}

fn told(
    identify: fn(&Brep, FaceId, &mut Cx<'_>) -> Result<Recognised<FilletChain>, LocalError>,
    body: &Brep,
    f: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Recognised<FilletChain>, OffsetError> {
    let before = cx.scratch.overruns();
    let read = identify(body, f, cx).map_err(OffsetError::Local)?;
    let undecided = matches!(
        read,
        Recognised::NotRecognised {
            why: NotAFillet::TangencyUndecided { .. }
        }
    );
    if undecided && cx.scratch.overruns() > before {
        return Err(OffsetError::Exhausted);
    }
    Ok(read)
}

/// A NURBS face beside an asked face read as a round at samples, the pin's way (its
/// `OffsetFacesExecutive::collect`, through `identify_fillet`; row `PF1448`): a round alone
/// (no other round across its ends), its ribs rational arcs of one radius, between two faces
/// that meet at an angle. It is taken off and made again at that radius on its supports' new
/// edge, as the pin puts it back; the body is recorded owing [`Owed::FilletRibs`] (in
/// [`follow`]), the proof that its ribs between the samples are the round's.
///
/// Every other reading leaves it an ordinary face, as before NURBS rounds were followed: a
/// face that is no round, a chain (followed by [`nets::picked`] in an offset), a round of another
/// section or of a varying radius, one whose supports are not two (read by [`nets::picked`] too,
/// issue 1402), and a half round between parallel faces (the pin's
/// `at_an_angle`, which skips it too). The pin refuses the chains and other sections
/// (`OffsetFacesRefusal::Unsupported`); scx keeps its ordinary offset there, so no case that
/// built before refuses. A direct move refuses it instead where it is
/// smooth with the moved face and another ([`BlendWhy::Unread`], row `PF8350`).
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
    let chain = match identified(body, f, cx) {
        Ok(Recognised::Found(chain)) => chain,
        Ok(_) => return Ok(None),
        Err(e) => return Err(e),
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
    // Two supports that are smooth with each other have no edge to blend: the net and one of
    // them are pieces of one wall (a bar of two nets) that the other all but touches.
    if scx_local::blend::smooth_between(body, s1, s2, cx).map_err(OffsetError::Local)? {
        return Ok(None);
    }
    if !at_an_angle([rail_normal(body, f, s1, cx)?, rail_normal(body, f, s2, cx)?]) {
        return Ok(None);
    }
    Ok(Some((
        [s1, s2],
        AskSize::Radius(Length::from_mm(*radius)),
        Section::Circle,
    )))
}

/// Whether the net round `f` ends on a face that may be a second blend: a stored one, or a cone,
/// a torus or a net, which one can be written as. What stands on a net is not read as a blend
/// (`turn::stop` reads those on a cylinder), and left in place while its round comes off it is
/// joined to the wrong round (row `PF8350`: 4584.275 for 4584.138). A net that is a plane all over is
/// none, as a plane is none: a plate's top on an exact spline copy (issue 3968). Nor is one that is a
/// cylinder: the wall of a hole through the round (row `PF13676`). A net that is neither, an oval
/// hole's wall, can't be told from a blend here, and the move is refused, naming the round.
///
/// perf: the certificate of a plane or a cylinder for each net across the round's ends.
///
/// # Errors
///
/// The budget's end and a stop; a net the certificate can't be built for.
fn ends_on_a_blend(
    body: &Brep,
    f: FaceId,
    supports: [FaceId; 2],
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(false);
    };
    let mut ends: BTreeSet<FaceId> = BTreeSet::new();
    for u in face.uses() {
        for n in u.edge().fins() {
            feet::pay((&mut *budget, stop))?;
            ends.insert(n.face);
        }
    }
    for g in ends {
        if g == f || supports.contains(&g) {
            continue;
        }
        let blend = match body.face(g).map(scx_brep::Face::surface) {
            Some(Surface::Cone(_) | Surface::Torus(_)) => true,
            Some(s @ Surface::Nurbs(n)) => {
                feet::pay((&mut *budget, stop))?;
                !is_a_wall((s, n.domain()), body.resolution(), (&mut *budget, stop))?
            }
            Some(Surface::Procedural(p)) => matches!(p.definition(), Definition::Blend(_)),
            _ => false,
        };
        if blend {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the net `s` is proved a plane or a cylinder over its domain `over`, within the resolution.
///
/// # Errors
///
/// The budget's end and a stop.
fn is_a_wall(
    (s, over): (&Surface, Extent2d),
    res: Resolution,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    let (within, kind) = (res.zone_accuracy(), RecognizeKinds::UpToCylinder);
    match recognize_kinds(s, &over, within, kind, budget, stop) {
        Ok(read) => Ok(read.is_some_and(|r| {
            r.owed.is_empty() && matches!(r.surface, Surface::Plane(_) | Surface::Cylinder(_))
        })),
        Err(SurfaceError::Exhausted(_)) => Err(OffsetError::Exhausted),
        Err(SurfaceError::Stopped) => Err(OffsetError::Stopped),
        Err(e) => Err(OffsetError::Local(e.into())),
    }
}

/// The pin's offset rail tangency, degrees (`offset_faces::TANGENCY_TOL_DEG`).
pub(crate) const PIN_TANGENCY_DEG: f64 = 2.0;

/// The normal of the round `f` at the middle of an edge it shares with `support` (one of its
/// rails), as the pin reads it at a rail's middle ([`rail_middle`]).
///
/// It is the normal at the stored pcurve's place, not at the foot of the edge's own point: off by
/// up to the use's bound over the round's radius. A record wide for its radius (a thirtieth of it)
/// can move an angle asked to two degrees. `thicken`, which holds normals alike to 1e-8, asks the
/// foot.
///
/// # Errors
///
/// Those of [`rail_middle`]; [`BlendWhy::NoSection`] where the surface has no normal there.
pub(crate) fn rail_normal(
    body: &Brep,
    f: FaceId,
    support: FaceId,
    cx: &Cx<'_>,
) -> Result<Vec3, OffsetError> {
    let (at, _) = rail_middle(body, f, support, cx)?;
    body.face(f)
        .and_then(|face| normal_at(face, at))
        .ok_or_else(|| unsupported(f, BlendWhy::NoSection))
}

/// The normal of `face` at the middle of its use `rail` ([`middle_of`]); `None` where that
/// cannot be read or the surface has no normal there.
pub(crate) fn normal_at_middle(face: scx_brep::Face<'_>, rail: scx_brep::Use<'_>) -> Option<Vec3> {
    normal_at(face, middle_of(rail)?.0)
}

fn normal_at(face: scx_brep::Face<'_>, at: Point2) -> Option<Vec3> {
    face.surface()
        .normal(at, [Approach::Above; 2])
        .map(scx_num::math::UnitVec3::as_vec)
}

/// The parameters on the round `f` of the middle of an edge it shares with `support`, and the
/// edge's direction there ([`middle_of`]).
///
/// # Errors
///
/// [`OffsetError::Stopped`]; [`BlendWhy::NoSection`] where the faces share no edge with a curve
/// (the pin's `BlendSectionNotFound`).
fn rail_middle(
    body: &Brep,
    f: FaceId,
    support: FaceId,
    cx: &Cx<'_>,
) -> Result<(Point2, Vec3), OffsetError> {
    cx.stop.check().map_err(|_| OffsetError::Stopped)?;
    body.face(f)
        .and_then(|face| {
            face.uses()
                .find(|u| u.edge().fins().any(|n| n.face == support))
        })
        .and_then(middle_of)
        .ok_or_else(|| unsupported(f, BlendWhy::NoSection))
}

/// The parameters of the middle of the edge of `rail` on that use's face, and the edge's
/// direction there; `None` where either has no curve. They are read from the face's own use of
/// the edge, so they are on the part of the surface the face bounds: a surface that folds back
/// or comes past the rail again has other feet there, as near or nearer. Nothing is projected,
/// and no step budget is spent.
fn middle_of(rail: scx_brep::Use<'_>) -> Option<(Point2, Vec3)> {
    let UseGeom::Pcurve {
        curve: image,
        interval: over,
    } = rail.geom()
    else {
        return None;
    };
    let EdgeShape::Curve { curve, interval } = rail.edge().shape() else {
        return None;
    };
    let along = curve.tangent_dir(interval.mid(), Approach::Above)?;
    Some((image.point(over.mid()), along.as_vec()))
}

/// The normal of `surface` at its foot of `p`, `None` where it has none or is not inverted.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`] from the inversion onto a net.
fn normal_near(
    surface: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, OffsetError> {
    let foot = match surface.invert(p, None, None, budget, stop) {
        Ok(foot) => foot,
        Err(e) => {
            return match e.kind() {
                ErrorKind::Cancelled => Err(OffsetError::Stopped),
                ErrorKind::Exhausted => Err(OffsetError::Exhausted),
                _ => Ok(None),
            };
        }
    };
    Ok(surface
        .normal(foot.foot().at, [Approach::Above; 2])
        .map(scx_num::math::UnitVec3::as_vec))
}

/// Whether the torus `g` is a second round on the end of a cylinder of `chain`: it touches that
/// round along one of its own circles, and none of the chain runs on from its two ends. It is
/// tangent to the round as the next of a chain is, but stands on it. The torus of a rim, rolled
/// on an upright round, has the rim's rounds at its ends and is of their chain.
fn stands_on(body: &Brep, g: FaceId, chain: &[FaceId]) -> bool {
    let Some(torus) = body.face(g) else {
        return false;
    };
    if !matches!(torus.surface(), Surface::Torus(_)) {
        return false;
    }
    let mut on = false;
    for e in torus.uses().map(scx_brep::Use::edge) {
        let mut peers = e
            .fins()
            .filter(|n| n.face != g && chain.contains(&n.face))
            .filter_map(|n| body.face(n.face));
        if !rules(torus.surface(), e.shape()) {
            if peers.next().is_some() {
                return false;
            }
        } else if peers.any(|p| matches!(p.surface(), Surface::Cylinder(_))) {
            on = true;
        }
    }
    on
}

/// Whether an edge of a round runs along it, as its contacts do: a line of a cylinder, a
/// parallel of a torus (a circle about the torus's axis, square to it). A meridian circle of a
/// torus (the tube's section, in a plane through the axis: where a round of a revolved
/// profile's edge ends on the profile's cap) crosses the round as a cylinder's end circle
/// does and is no contact (row PF5384).
pub(crate) fn rules(round: &Surface, edge: &EdgeShape) -> bool {
    match (round, edge) {
        (Surface::Cylinder(_), EdgeShape::Curve { curve, .. }) => matches!(curve, Curve::Line(_)),
        (
            Surface::Torus(t),
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            },
        ) => {
            // the circle's normal along the axis, to the angle a tangent edge is read at
            let (n, axis) = (c.frame().z().as_vec(), t.frame().z().as_vec());
            n.cross(axis).length() <= scx_local::TANGENT_ANGLE
        }
        _ => false,
    }
}

/// Whether the normal of the round `face`, whose blend is `b`, points to the centre of its
/// ball (`1`) or away (`-1`), read once at the middle of its run where it stands: a mirror and a
/// parameter run back turn the normal and leave the definition's sides as they were.
fn toward_centre(face: &Surface, b: &BlendSurface) -> Option<f64> {
    crate::surface::towards_centre(face, b, b.scale()?)
}

/// The radius of a constant circular round offset by `d` away from the material, `None`
/// where it collapses.
fn exact_radius(
    body: &Brep,
    f: FaceId,
    d: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Length>, OffsetError> {
    // A stored constant circle: its placed radius less `d` along the round's own normal
    // (module docs).
    if let Some(face) = body.face(f)
        && let Surface::Procedural(p) = face.surface()
        && let Definition::Blend(b) = p.definition()
    {
        let along = offsets_by(body, &[(f, d)], cx.stop, |_, along| Ok(along))
            .map_err(OffsetError::Faces)?
            .first()
            .map_or(d, |m| m.2);
        let r1 = Left::of_round(face.surface(), b, along.mm())
            .and_then(|left| left.radius(0.0))
            .ok_or_else(|| unsupported(f, BlendWhy::NotExact))?;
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

/// Whether one of the faces `of` is a blend that follows the move of `asks`.
pub(crate) fn follow_asks(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    of: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let with = (Picks::of(offsetting), opened(offsetting));
    let carried = found(body, own, asks, Moves::Offset, with, cx)?;
    Ok(carried.iter().any(|c| of.contains(&c.face)))
}

/// Refuse an offset of `asks` that would leave a round of a moved face where it is, the round not
/// among `carried` ([`turn::left_behind`]), as a direct move does: a bar out of a block's side cuts
/// the round over it, and the lid moved away from it (row `PF9819`). The feature on a round that
/// comes off first ([`crate::standing`]) is off by now.
fn none_left(
    body: &Brep,
    asks: &[(FaceId, Length)],
    carried: &[Carried],
    cx: &mut Cx<'_>,
) -> Result<Vec<Relied>, OffsetError> {
    let asked: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
    let stays = |f: &FaceId| asks.iter().any(|a| a.0 == *f && a.1.mm() == 0.0);
    // those on an edge of a moved face came off before ([`resting::Resting::off`])
    let (mut relied, mut on_edges) = (Vec::new(), Vec::new());
    let left = turn::uncarried(body, &asked, carried, (&mut relied, &mut on_edges), cx)?;
    // the round a picked one rolls along in an S holds its place ([`parted`])
    let mut held: BTreeSet<(FaceId, FaceId)> = BTreeSet::new();
    let mut budget = cx.budget();
    for c in carried.iter().filter(|_| !left.is_empty()) {
        feet::pay((&mut budget, cx.stop))?;
        cx.scratch.note_charged(1);
        if matches!(c.route, Route::Stays(_)) {
            held.extend(c.supports.map(|s| (s, c.face)));
        }
    }
    // the round ends of a link stay where they are ([`link`])
    let moves = |&&(round, side): &&(FaceId, FaceId)| {
        !stays(&side)
            && !held.contains(&(round, side))
            && !link::end_of_link(body, round)
            && !link::end_of_cut_link(body, round)
    };
    match left.iter().find(moves) {
        Some(&(round, _)) => Err(unsupported(round, BlendWhy::Unread)),
        None => Ok(relied),
    }
}

/// The offset of `asks` with the blends they touch carried (module docs), each face extended to its
/// neighbours where they touch none.
///
/// All of [`offset_faces`](crate::offset_faces)'s own is on one balance: what is read of the rounds
/// beside the faces is said with the work, whether or not there are any, and what it leaves is what
/// the plain edit has. Other offsets read no round that rests on an edge.
pub(crate) fn extended(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    extended_noted(body, own, asks, offsetting, &mut Vec::new(), cx)
}

/// [`extended`], with what the walls built were held to left in `noted`.
fn extended_noted(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    noted: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    if !matches!(offsetting, Offsetting::Faces) {
        return match aside_of(body, own, asks, offsetting, cx)? {
            Some(off) => beside_aside(&off, body, own, asks, offsetting, noted, cx),
            None => beside_blends(body, own, asks, offsetting, noted, cx),
        };
    }
    let mut budget = cx.budget();
    let flats = asks.iter().map(|a| a.0);
    let read = read_in_s(body, flats, &mut budget, cx)
        .inspect_err(|_| cx.scratch.note_unreported(budget.used()))?;
    let body = read.as_ref().unwrap_or(body);
    let made = counted(
        &mut budget,
        cx,
        |cx| on_ledges(body, own, asks, noted, cx),
        |g| Some(&g.done.report),
    )
    .and_then(|made| {
        let Gated { done, passed } = made?;
        let done = settled(done, &mut budget)?;
        Ok(Gated { done, passed })
    });
    made.inspect_err(|_| cx.scratch.note_unreported(budget.used()))
}

/// [`extended`] of [`offset_faces`](crate::offset_faces)'s own: what stopped square comes off first,
/// then a round that rests on an edge, whose ledge is there for the other rounds.
fn on_ledges(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    noted: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let offsetting = Offsetting::Faces;
    let mut budget = cx.budget();
    let off = |cx: &mut Cx<'_>| aside_of(body, own, asks, offsetting, cx);
    if let Some(mut off) = counted(&mut budget, cx, off, |off| off.as_ref().map(Aside::report))?? {
        // on the budget by now, and not once more with what is made of it
        off.paid();
        let back = |cx: &mut Cx<'_>| beside_aside(&off, body, own, asks, offsetting, noted, cx);
        return counted(&mut budget, cx, back, |g| Some(&g.done.report))?;
    }
    let Some(off) = resting::Resting::off(body, asks, &mut budget, cx)? else {
        let plain = |cx: &mut Cx<'_>| beside_blends(body, own, asks, offsetting, noted, cx);
        return counted(&mut budget, cx, plain, |g| Some(&g.done.report))?;
    };
    let mut inner = Vec::new();
    let around =
        |cx: &mut Cx<'_>| extended_noted(off.body(), own, asks, offsetting, &mut inner, cx);
    let done = counted(&mut budget, cx, around, |g| Some(&g.done.report))??.done;
    cx.metered(&mut budget, |cx| {
        let done = off.back(body, done, offsetting, cx)?;
        Ok(Gated::unpassed(off.hold(inner, noted, done, cx)?))
    })
}

/// [`extended`] with the blends of `off` made again after it.
fn beside_aside(
    off: &Aside,
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    noted: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let mut inner = Vec::new();
    let done = off.back(body, offsetting, cx, |b, cx| {
        extended_noted(b, own, asks, offsetting, &mut inner, cx).map(|g| Some(g.done))
    })?;
    Ok(Gated::unpassed(off.hold(inner, noted, done, cx)?))
}

/// [`extended`] with every blend that comes off first off.
fn beside_blends(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    noted: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    flat_end::grown_at_round(body, asks, cx)?;
    let carried = found(
        body,
        own,
        asks,
        Moves::Offset,
        (Picks::of(offsetting), opened(offsetting)),
        cx,
    )?;
    let relied = if matches!(offsetting, Offsetting::Faces) {
        none_left(body, asks, &carried, cx)?
    } else {
        Vec::new()
    };
    let made = if carried.is_empty() {
        None
    } else {
        followed(body, own, asks, carried, offsetting, cx)?
    };
    let made = match made {
        Some(made) => made,
        None => extend_resolved(body, asks, &[], offsetting, cx)?,
    };
    Ok(Gated {
        done: Relied::hold_noted(relied, noted, made.done, cx)?,
        ..made
    })
}

/// [`extended`] of the rounds `carried`.
fn followed(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    carried: Vec<Carried>,
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Gated>, OffsetError> {
    let able = cut_rounds(body, asks, &carried, offsetting, cx.stop)?;
    let cut = cuts::first_cut(body, &carried);
    if able.is_empty() {
        return carried_offset(body, own, asks, carried, offsetting, None, cx)
            .map_err(|e| cuts::not_off(cut, e));
    }
    // The pin's own second try (`offset_faces_or_leave_rounds`, #37343, row `PF8061`): a round
    // that cannot follow the side moved in, its faces meeting nowhere near, or that would take a
    // hole of the part with it, is cut by the side instead; that failing too, the first stands.
    // Only that round: one the refusal names, or one that would pass the opening. Every other
    // follows as it does on its own.
    // Never a plate's corner that cannot come off ([`feet::Feet::is_tip`], the pin's #41009, row `PF10346`):
    // left where it was, it is a wrong part with nothing said, so the refusal stands.
    // Only the deletion, run on the body, knows whether the gap a round leaves closes.
    // perf: a second offset, only where the first is refused or loses a hole
    let first = carried_offset(body, own, asks, carried.clone(), offsetting, None, cx);
    let (staying, kept) = match &first {
        Ok(Some(done)) => {
            let kept = openings(&done.done.body);
            if kept >= openings(body) {
                return first;
            }
            let pass = |f: &FaceId| {
                carried
                    .iter()
                    .any(|c| c.face == *f && passes_opening(body, asks, c))
            };
            let staying: BTreeSet<FaceId> = able.into_iter().filter(pass).collect();
            (staying, Some(kept))
        }
        Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Delete(
            DeleteRefusal::GapDoesNotClose { faces, .. },
        )))) => {
            let mut read = feet::Feet::new(body, cx.settings.budget());
            let mut staying = BTreeSet::new();
            let mut each = || {
                for c in carried.iter().filter(|c| faces.contains(&c.face)) {
                    if able.contains(&c.face) && read.is_tip(c, cx)? {
                        staying.insert(c.face);
                    }
                }
                Ok(())
            };
            let told: Result<(), OffsetError> = each();
            read.note(cx);
            told?;
            (staying, None)
        }
        Ok(None) | Err(_) => return first.map_err(|e| cuts::not_off(cut, e)),
    };
    if staying.is_empty() {
        return first.map_err(|e| cuts::not_off(cut, e));
    }
    let rest: Vec<Carried> = carried
        .into_iter()
        .filter(|c| !staying.contains(&c.face))
        .collect();
    let second = if rest.is_empty() {
        extend_resolved(body, asks, &[], offsetting, cx).map(Some)
    } else {
        carried_offset(body, own, asks, rest, offsetting, None, cx)
    };
    match second {
        // A hole the side itself runs into is lost either way: the round follows it then. The
        // pin cuts the round there too, but only one it can tell was no fillet; a cylinder says
        // nothing of how it was made here.
        Ok(Some(done)) if kept.is_none_or(|n| openings(&done.done.body) > n) => {
            cx.scratch.owe(Owed::PinRetry, None);
            Ok(Some(done))
        }
        // a second offset that was stopped or ran out has not said that the first stands
        Err(e) if e.spent() => Err(e),
        Ok(_) | Err(_) => first.map_err(|e| cuts::not_off(cut, e)),
    }
}

/// The blends that stopped square beside the faces `asks` of a body move, off it ([`Aside`]). None
/// where the body is offset whole: every blend goes with it.
fn aside_of(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Aside>, OffsetError> {
    if !matches!(offsetting, Offsetting::Faces) {
        return Ok(None);
    }
    let picks: Vec<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    Aside::off_read(body, own, &picks, &[], cx)
}

/// The followed rounds of `carried` a side moved in can cut instead: lone cylinder rounds on a
/// convex edge, of faces of a body that all move in. Left where it is, any other leaves a step.
///
/// # Errors
///
/// [`OffsetError::Stopped`].
fn cut_rounds(
    body: &Brep,
    asks: &[(FaceId, Length)],
    carried: &[Carried],
    offsetting: Offsetting<'_>,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    if Picks::of(offsetting) != Picks::Read || asks.iter().any(|a| a.1.mm() >= 0.0) {
        return Ok(BTreeSet::new());
    }
    let mut able = BTreeSet::new();
    let alone = |c: &&Carried| c.route == Route::Reblend && !c.linked && !c.picked;
    for c in carried.iter().filter(alone) {
        // one that other faces cut would leave the step it is read to prevent (row PF9490)
        let cut = cuts::is_cut(body, c, || stop.check().map_err(|_| OffsetError::Stopped))?;
        if !cut && body.face(c.face).is_some_and(crate::features::full_round) {
            able.insert(c.face);
        }
    }
    Ok(able)
}

/// The loops of the plane face `f` that open into the part: what stands along them goes down from
/// the face, into it, as a hole's wall does and the outline's; a post's goes up.
fn openings_of(body: &Brep, f: FaceId) -> Vec<Vec<EdgeId>> {
    let Some((face, plane)) = body.face(f).zip(plane_of(body, f)) else {
        return Vec::new();
    };
    let tol = body.resolution().zone().mm();
    let height = |p: Point3| (p - plane.origin).dot(plane.outward);
    let down = |e: &EdgeId| {
        body.edge(*e).is_some_and(|e| {
            e.fins()
                .filter(|n| n.face != f)
                .filter_map(|n| body.face(n.face))
                .all(|w| w.uses().all(|u| height(u.edge().start().point()) <= tol))
        })
    };
    face.loops()
        .map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .filter(|l| !l.is_empty() && l.iter().all(down))
        .collect()
}

/// How many openings the plane faces of `body` have, each face's outline among them. A post is
/// none ([`openings_of`]).
fn openings(body: &Brep) -> usize {
    body.faces().map(|f| openings_of(body, f.id()).len()).sum()
}

/// Whether the round `c`, following its two plane sides as `asks` move them, would pass an opening
/// of a face it ends on: the opening lies whole beyond the round where it comes to rest, within
/// the corner of the moved sides. Read at points along the opening's edges; it only says which
/// round an opening found gone was lost to.
fn passes_opening(body: &Brep, asks: &[(FaceId, Length)], c: &Carried) -> bool {
    const POINTS: u32 = 16;
    let Some(face) = body.face(c.face) else {
        return false;
    };
    let (Surface::Cylinder(round), [Some(a), Some(b)]) =
        (face.surface(), c.supports.map(|s| plane_of(body, s)))
    else {
        return false;
    };
    let moved = |s: FaceId| asks.iter().find(|k| k.0 == s).map_or(0.0, |k| k.1.mm());
    let [d1, d2] = c.supports.map(moved);
    let (n1, n2, axis) = (a.outward, b.outward, round.frame().z().as_vec());
    let g = n1.dot(n2);
    let det = 1.0 - g * g;
    // the vector whose heights along the two normals are `p` and `q`, by its parts along them
    let parts = |p: f64, q: f64| [(p - g * q) / det, (q - g * p) / det];
    let [x, y] = parts(d1, d2);
    let centre = round.frame().origin() + n1 * x + n2 * y;
    let r = round.radius().mm();
    let beyond = |p: Point3| {
        let q = p - centre;
        let (h1, h2) = (q.dot(n1), q.dot(n2));
        let [x, y] = parts(h1, h2);
        let far = (q - axis * axis.dot(q)).length();
        x > 0.0 && y > 0.0 && far > r && h1 < r && h2 < r
    };
    let passed = |e: &EdgeId| {
        body.edge(*e).is_some_and(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=POINTS).all(|i| {
                let t = f64::from(i) / f64::from(POINTS);
                beyond(curve.point(interval.min() + t * interval.length()))
            }),
            EdgeShape::Collapsed => beyond(e.start().point()),
        })
    };
    let ends: BTreeSet<FaceId> = face
        .uses()
        .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
        .filter(|g| *g != c.face && !c.supports.contains(g))
        .collect();
    ends.into_iter()
        .flat_map(|g| openings_of(body, g))
        .any(|l| l.iter().all(passed))
}

/// A step on the body with its blends off and before the move, given the asks left on it:
/// the body it leaves with its changes and report, or `None` where it declines.
pub(crate) type Prepare<'p> = &'p mut dyn FnMut(
    &Brep,
    &[(FaceId, Length)],
    &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError>;

/// The offset of `asks` as [`extended`] makes it, with `prepare` run on the body once the
/// blends are off (or on `body` itself where none follows) and the move made on what it
/// leaves; `None` where `prepare` declines.
pub(crate) fn moved_prepared(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    prepare: Prepare<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let carried = found(
        body,
        own,
        asks,
        Moves::Offset,
        (Picks::of(offsetting), opened(offsetting)),
        cx,
    )?;
    // The pin's move without holes knows no picked rounds (#25638: `offset_faces_editing`
    // skips it with one): it declines.
    if carried.iter().any(|c| c.picked) {
        return Ok(None);
    }
    Ok(carried_offset(body, own, asks, carried, offsetting, Some(prepare), cx)?.map(|g| g.done))
}

/// [`extended`] on the blends `carried`, `prepare` (if any) run before the move. A round behind
/// one of them that its sharp corner passes comes off first and goes back last ([`behind`]), and so
/// does the blend at a post's foot or a hole's mouth that runs out over one ([`over`]).
fn carried_offset(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    carried: Vec<Carried>,
    offsetting: Offsetting<'_>,
    prepare: Option<Prepare<'_>>,
    cx: &mut Cx<'_>,
) -> Result<Option<Gated>, OffsetError> {
    let asked: BTreeMap<FaceId, Length> = asks.iter().copied().collect();
    let open = opened(offsetting);
    let mut last = behind::passed(body, &carried, &asked, open, cx)?;
    let mut foot = None;
    if matches!(offsetting, Offsetting::Faces) {
        let over = over::feet(body, &carried, &asked, open, cx)?;
        foot = over.hangs;
        last.extend(over.blends);
    }
    if last.is_empty() {
        return carried_through(body, own, asks, carried, offsetting, prepare, cx);
    }
    // perf: a second delete and a second reblend, only where the move would cross the round or a
    // foot runs over a carried one
    let mut declined = false;
    let over = Aside::over(body, own, last, foot, cx)?;
    let done = over.back(body, offsetting, cx, |removed, cx| {
        let again = found(
            removed,
            own,
            asks,
            Moves::Offset,
            (Picks::of(offsetting), open),
            cx,
        )?;
        let moved = carried_through(removed, own, asks, again, offsetting, prepare, cx)?;
        declined = moved.is_none();
        moved.map(|g| Some(g.done)).ok_or(OffsetError::NoFaces)
    });
    if declined {
        return Ok(None);
    }
    done.map(Gated::unpassed).map(Some)
}

/// The offset of `asks` with the blends `carried` off, and these put back on it. Where none is
/// taken off (every round moves in place with its supports) the move is the last step, and the
/// body its gate passed is the result's ([`Gated`], row `PF8713`).
fn carried_through(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    mut carried: Vec<Carried>,
    offsetting: Offsetting<'_>,
    mut prepare: Option<Prepare<'_>>,
    cx: &mut Cx<'_>,
) -> Result<Option<Gated>, OffsetError> {
    // The rounds moved in place are asked with their supports, not taken off.
    let mut rounds: Vec<(FaceId, Length)> = Vec::new();
    let mut stays: Vec<parted::Stays> = Vec::new();
    carried.retain(|c| match (c.route, &c.size) {
        (Route::Moved(d), _) => {
            rounds.push((c.face, d));
            false
        }
        (Route::Stays(to), &AskSize::Radius(from)) => {
            let (face, on) = (c.face, c.supports);
            stays.push(parted::Stays { face, on, from, to });
            false
        }
        _ => true,
    });
    // a flat end goes with its round, whatever it was asked with it (row PF9454)
    let mut ends = cx.budget();
    let gone = flat_end::with(body, &carried, &mut ends, cx)?;
    if matches!(offsetting, Offsetting::Faces) {
        let picked: Vec<FaceId> = asks.iter().map(|&(f, _)| f).collect();
        flat_end::include(body, &carried, &picked, &mut Vec::new(), &mut ends, cx)?;
    }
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
    let mut step = |from: &Brep, cx: &mut Cx<'_>| -> Result<Option<Gated>, OffsetError> {
        if !stays.is_empty() {
            if prepare.is_some() {
                return Ok(None);
            }
            let (mut put, left) = parted::put(from, &stays, &rest, cx)?;
            if left.is_empty() {
                gate_told(&mut put, offsetting, cx)?;
                return Ok(Some(Gated::unpassed(put)));
            }
            let off = extend_resolved(&put.body, &left, &rounds, offsetting, cx)?;
            return Ok(Some(off.after(|done| put.then(done))));
        }
        let Some(prepare) = prepare.as_mut() else {
            return extend_resolved(from, &rest, &rounds, offsetting, cx).map(Some);
        };
        let Some(pre) = prepare(from, &rest, cx)? else {
            return Ok(None);
        };
        let off = extend_resolved(&pre.body, &rest, &rounds, offsetting, cx)?;
        Ok(Some(off.after(|done| pre.then(done))))
    };
    if carried.is_empty() {
        return step(body, cx);
    }
    let mut declined = false;
    let done = follow(body, own, &carried, offsetting, cx, |removed, cx| {
        if rest.is_empty() {
            return Ok(None);
        }
        let read = none_turned_over(removed, &rest, &carried, cx)?;
        let moved = match step(removed, cx) {
            Ok(Some(mut moved)) => {
                moved.done.report = moved.done.report.plus_work(read);
                Some(moved)
            }
            // No report carries it.
            other => {
                cx.scratch.note_unreported(read);
                other?
            }
        };
        // A declined step ends the route here, before the blends go back (the error is
        // not passed on).
        declined = moved.is_none();
        moved.map(|g| Some(g.done)).ok_or(OffsetError::NoFaces)
    });
    if declined {
        return Ok(None);
    }
    let mut done = done?;
    done.report = done.report.plus_work(ends.used());
    Ok(Some(Gated::unpassed(done)))
}

/// Refuses, on the body `removed` with the blends `carried` off, a face of `asks` that passes whole the
/// other wall of its blend: the wall turns round, and a hollow round put back on the edge would
/// bulge ([`scx_local::walls_turned`], row PF11257). What the reading cost, for the caller's report.
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] naming the blend, the wall and the face.
fn none_turned_over(
    removed: &Brep,
    asks: &[(FaceId, Length)],
    carried: &[Carried],
    cx: &mut Cx<'_>,
) -> Result<u64, OffsetError> {
    cx.own_budget(|budget, cx| {
        turned_over(
            removed,
            asks,
            carried,
            &mut scx_local::Meter::new(budget, cx.stop),
        )?;
        Ok(budget.used())
    })
}

/// [`none_turned_over`] on `meter`.
fn turned_over(
    removed: &Brep,
    asks: &[(FaceId, Length)],
    carried: &[Carried],
    meter: &mut scx_local::Meter<'_>,
) -> Result<(), OffsetError> {
    // The blends on each support, listed once.
    let mut on: BTreeMap<FaceId, Vec<&Carried>> = BTreeMap::new();
    for c in carried {
        for &s in &BTreeSet::from(c.supports) {
            meter.spend(1).map_err(OffsetError::of_move)?;
            on.entry(s).or_default().push(c);
        }
    }
    for &(f, d) in asks {
        meter.spend(1).map_err(OffsetError::of_move)?;
        let Some(on) = on.get(&f) else {
            continue;
        };
        let turned = scx_local::walls_turned(removed, f, d, meter).map_err(OffsetError::of_move)?;
        for c in on {
            meter
                .spend(c.supports.len())
                .map_err(OffsetError::of_move)?;
            let Some(&wall) = c
                .supports
                .iter()
                .find(|&s| *s != f && turned.contains_key(s))
            else {
                continue;
            };
            return Err(OffsetError::Unsupported(
                OffsetUnsupported::TopologyChanges {
                    faces: BTreeSet::from([c.face, wall, f]).into_iter().collect(),
                    cause: Some(crate::TopologyCause::Gap(scx_local::GapCause::FaceCloses {
                        face: wall,
                    })),
                },
            ));
        }
    }
    Ok(())
}

/// The blends that follow `faces` turned by a draft. A net round
/// beside them that is not read is refused by name, as in a direct move ([`turn::all_read`]):
/// the draft would leave it where it stands, or follow with the read ones alone.
/// So is a cylinder or torus another face cuts along its rails ([`turn::left_behind`]).
fn turned(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<(Vec<Carried>, Vec<Relied>), OffsetError> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, Length::ZERO)).collect();
    let picks = (Picks::Not, &BTreeSet::new());
    let mut budget = cx.budget();
    let carried = cx.metered(&mut budget, |cx| {
        found(body, &OwnSurfaces::new(), &asks, Moves::Turned, picks, cx)
    })?;
    cx.metered(&mut budget, |cx| turn::all_read(body, faces, &carried, cx))?;
    let (mut relied, mut on_edges) = (Vec::new(), Vec::new());
    let left = cx.metered(&mut budget, |cx| {
        turn::uncarried(body, faces, &carried, (&mut relied, &mut on_edges), cx)
    })?;
    if let Some(&(round, _)) = left.first() {
        return Err(unsupported(round, BlendWhy::Unread));
    }
    Ok((carried, relied))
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
    let on = |b: &Brep, carried: &[Carried], cx: &mut Cx<'_>| {
        // nothing else follows: the blends that came off before were all there were, or a wall was
        // only read
        if carried.is_empty() {
            return turn(b, cx);
        }
        follow(
            b,
            &OwnSurfaces::new(),
            carried,
            Offsetting::Faces,
            cx,
            |removed, cx| turn(removed, cx).map(Some),
        )
        .map_err(|e| cuts::not_off(cuts::first_cut(b, carried), e))
    };
    if let Some(off) = Aside::off(body, faces, &[], cx)? {
        let mut noted = Vec::new();
        let done = off.back(body, Offsetting::Faces, cx, |b, cx| {
            let (carried, relied) = turned(b, faces, cx)?;
            let done = on(b, &carried, cx)?;
            Relied::hold_noted(relied, &mut noted, done, cx).map(Some)
        })?;
        return off.hold(noted, &mut Vec::new(), done, cx).map(Some);
    }
    let (carried, relied) = turned(body, faces, cx)?;
    if carried.is_empty() && relied.is_empty() {
        return Ok(None);
    }
    let done = on(body, &carried, cx)?;
    Relied::hold(&relied, done, cx).map(Some)
}

/// [`turned`], with the blends that come off before them ([`Aside`]).
fn turned_all(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Vec<Carried>, OffsetError> {
    let Some(off) = Aside::off(body, faces, &[], cx)? else {
        return Ok(turned(body, faces, cx)?.0);
    };
    let mut all = turned(off.body(), faces, cx)?.0;
    all.extend(off.carried().iter().cloned());
    Ok(all)
}

/// The blends that follow `faces` turned by a draft ([`turned_with_blends`]): made again, so
/// never a feature the draft passes (`passed`).
pub(crate) fn turned_blends(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    Ok(turned_all(body, faces, cx)?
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
    Ok(turned_all(body, faces, cx)?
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
/// moves) and the blends made again on their supports' new edges; gated as `offsetting` says.
fn follow<K>(
    body: &Brep,
    own: &OwnSurfaces,
    carried: &[Carried],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<Done<K>>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    let mut ends = cx.budget();
    let gone = flat_end::with(body, carried, &mut ends, cx)?;
    let removed = scx_local::delete_before_gate(body, &gone, cx).map_err(OffsetError::Local)?;
    let laid = (&[][..], offsetting, MixedPatch::Current);
    let mut done = rebuild(body, own, carried, removed.kind(), laid, cx, step)?;
    done.report = done.report.plus_work(ends.used());
    done.settle(cx.scratch, mark);
    Ok(done)
}

mod aside;
mod behind;
mod corner_turns;
mod cuts;
mod divided;
mod ended;
mod feet;
mod flat_end;
mod hanging;
mod link;
mod mitre;
mod mitred;
mod nets;
mod onward;
mod over;
mod parted;
mod relied;
mod resting;
mod turn;
pub(crate) use aside::Aside;
pub(crate) use hanging::none_left as no_foot_left;
pub(crate) use mitre::Neighbour;
pub(crate) use parted::read_in_s;
pub(crate) use relied::Relied;
pub(crate) use resting::{each_side, lie_on};
pub(crate) use turn::mixed::{named_corner, require_reach, same_patch, same_roll};
pub(crate) use turn::{
    LeftBehind, Recut, Turn, a_round_stops, charged, cut_at_mitre, heal, heal_picked, left_behind,
    prepare_turn, reach_of, rolls_on,
};

// When two old round faces share an edge they meet directly. A swept
// turn would put a new face between them. Recover that choice only at
// the common end of the corresponding new edges. A newly formed turn
// or a turn that already had an intervening patch keeps its own policy.
fn carried_mitres(
    body: &Brep,
    moved: &Brep,
    rounds: &[(EdgeId, FaceId)],
    bridges: &[FaceId],
) -> Vec<scx_blend::EdgeTurn> {
    let mut at = BTreeMap::<VertexId, Vec<(EdgeId, FaceId)>>::new();
    for &(id, face) in rounds {
        if let Some(edge) = moved.edge(id) {
            for vertex in edge.ends() {
                at.entry(vertex).or_default().push((id, face));
            }
        }
    }
    // When healing an upright, two previously separate rim segments
    // now meet across the deleted end patch. Join them with one mitre.
    let adjacent = |a, b| {
        body.face(a)
            .is_some_and(|f| f.uses().any(|u| u.edge().fins().any(|fin| fin.face == b)))
    };
    let mut turns = Vec::new();
    for (vertex, ends) in at {
        let &[(edge, first), (other, second)] = ends.as_slice() else {
            continue;
        };
        if first != second
            && edge != other
            && (adjacent(first, second)
                || bridges
                    .iter()
                    .any(|&patch| adjacent(first, patch) && adjacent(patch, second)))
        {
            turns.push(scx_blend::EdgeTurn {
                edge,
                vertex: Some(vertex),
                turn: scx_blend::TurnChoice::Mitre,
                group: 0,
            });
        }
    }
    turns
}

/// A round of `rounds` at a vertex of `direct` ([`carried_mitres`]) where `made`, the blend's corners, has a fill:
/// where the blend has no mitre of two nets it fills the corner, also where the mitre is asked, and
/// the rounds met there without one (row `PF13677`).
///
/// It checks no more than that. A vertex with more than two rounds' ends, or two ends of one round,
/// is not in `direct`; a patch the blend doesn't report as a fill is not seen; and any fill at the
/// vertex counts, whatever made it.
///
/// **Cost.** A unit each corner, each of `direct` and each of `rounds`, paid before they are read;
/// nothing where `direct` is empty.
///
/// # Errors
///
/// Stopped or exhausted.
fn filled_mitre(
    made: &[scx_blend::MadeCorner],
    direct: &[scx_blend::EdgeTurn],
    rounds: &[(EdgeId, FaceId)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, OffsetError> {
    if direct.is_empty() {
        return Ok(None);
    }
    let units = made.len() + direct.len() + rounds.len();
    crate::between::read(budget, units, stop)?;
    let filled: BTreeSet<VertexId> = made
        .iter()
        .filter(|c| c.is_filled())
        .map(scx_blend::MadeCorner::vertex)
        .collect();
    let turn = direct
        .iter()
        .find(|t| t.vertex.is_some_and(|v| filled.contains(&v)));
    Ok(turn.and_then(|turn| {
        rounds
            .iter()
            .find(|(edge, _)| *edge == turn.edge)
            .map(|&(_, face)| face)
    }))
}

/// [`charged`], the work added to `work` as well, which the report tells: once, however `f` ends.
fn tallied<T>(
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    work: &mut u64,
    f: impl FnOnce(&mut Budget, &Stop) -> Result<T, OffsetError>,
) -> Result<T, OffsetError> {
    let before = budget.used();
    let made = charged(cx, budget, f);
    *work += budget.used() - before;
    made
}

/// `moved` with the walls of the blends `carried` that stayed where they were put back on their own
/// surfaces, `own`, for the blends made again: a revolution or an extrusion is only read on its net
/// for the edit, and the net has knot lines a rail would have to cross. `None` where there is none.
fn on_their_own<K>(
    body: &Brep,
    own: &OwnSurfaces,
    carried: &[Carried],
    moved: &Brep,
    cx: &Cx<'_>,
) -> Result<Option<Done<K>>, OffsetError> {
    if own.is_empty() {
        return Ok(None);
    }
    let mut back: BTreeMap<FaceId, &Surface> = BTreeMap::new();
    for f in carried.iter().flat_map(|c| c.supports) {
        let (Some(was), Some(now), Some(s)) = (body.face(f), moved.face(f), own.get(&f)) else {
            continue;
        };
        let exact = matches!(s, Surface::Procedural(p)
            if matches!(p.definition(), Definition::Revolution(_) | Definition::Extrusion(_)));
        if exact && was.surface() == now.surface() {
            back.insert(f, s);
        }
    }
    if back.is_empty() {
        return Ok(None);
    }
    let mut draft = moved.edit();
    for (f, s) in back {
        draft.edit_face(f, |r| r.surface = s.clone());
    }
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(crate::error::OffsetDefect::Finish(un.cause)))?;
    Ok(Some(Done::new(
        body,
        changes,
        scx_brep::op::Report::empty(0),
    )))
}

fn rebuild<K>(
    body: &Brep,
    own: &OwnSurfaces,
    carried: &[Carried],
    removed: Done<K>,
    (bridges, offsetting, mixed_patch): (&[FaceId], Offsetting<'_>, MixedPatch),
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<Done<K>>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let mut budget = cx.budget();
    let gone = flat_end::with(body, carried, &mut budget, cx)?;
    // how each round's end was made, read before anything moves (row PF9454)
    let shown: Vec<Option<flat_end::Shown>> = carried
        .iter()
        .map(|c| flat_end::shown(body, &removed, c, carried, &mut budget, cx))
        .collect::<Result<_, _>>()?;
    let styles = cx.metered(&mut budget, |cx| {
        flat_end::Styles::read(body, &removed, carried, cx)
    })?;
    let mut styling = budget.used();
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
    let mut was = Stood {
        body,
        carried,
        gone: &gone,
        stretches: carried
            .iter()
            .map(|c| stretches_of(body, &removed, carried, c.supports))
            .collect(),
        ended: ended::Ended::default(),
    };
    let Done {
        body: mut moved,
        mut changes,
        mut report,
    } = match cx.metered(&mut budget, |cx| step(&removed.body, cx))? {
        None => removed,
        Some(done) => removed.then(done),
    };
    if let Some(done) = on_their_own(body, own, carried, &moved, cx)? {
        let done = Done::new(moved, changes, report).then(done);
        (moved, changes, report) = (done.body, done.changes, done.report);
    }
    was.ended = tallied(cx, &mut budget, &mut styling, |budget, stop| {
        ended::Ended::read(body, (&moved, &changes), carried, (budget, stop))
    })?;
    let mut blend_asks: Vec<BlendAsk> = Vec::with_capacity(carried.len());
    let mut rounds = Vec::new();
    // the blends each asked edge is the edge of: several only where alike blends of one edge
    // are not told apart
    let mut owners: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    // as `owners`, of the asks of a law's stretches, whose faces `restore` tells by their supports
    let mut stretched: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    let mut asks_linked: Vec<bool> = Vec::with_capacity(carried.len());
    // the asks that put back a round read at samples
    let mut asks_sampled: Vec<bool> = Vec::with_capacity(carried.len());
    // picked rounds whose new radius is under the least their new edge builds at ([`picked`])
    let mut sharp: Vec<FaceId> = Vec::new();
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
        let size = match (c.route, &c.size) {
            // a law round's law starts at the moved edge's vertex, where it keeps the stations
            (Route::Reblend, AskSize::Law(law)) => {
                let edges = left_by(&was, &moved, &changes, c.supports).ok_or_else(no_edge)?;
                let [e] = edges.as_slice() else {
                    return Err(no_edge());
                };
                let (from, against) = law_stations_kept(body, own, c.face, &moved, *e)
                    .ok_or_else(|| unsupported(c.face, BlendWhy::Size))?;
                // above the wall on stretches only: the moved edge cut where they end, one
                // ask on each, the edge sharp between them (row PF4879)
                if let Some(stretches) = &c.stretches {
                    let (cut, asks) = stretch_asks(&moved, *e, against, stretches, cx)
                        .map_err(OffsetError::Local)?
                        .ok_or_else(|| unsupported(c.face, BlendWhy::Size))?;
                    if let Some(cut) = cut {
                        let done = Done::new(moved, changes, report).then(cut);
                        (moved, changes, report) = (done.body, done.changes, done.report);
                    }
                    for ask in asks {
                        stretched.extend(ask.edges.iter().map(|&e| (e, vec![c.face])));
                        asks_linked.push(false);
                        asks_sampled.push(false);
                        blend_asks.push(ask);
                    }
                    continue;
                }
                let law = if against {
                    (**law).clone().reversed()
                } else {
                    (**law).clone()
                };
                AskSize::Law(Arc::new(law.starting_at(from)))
            }
            (Route::RunOn, _) => {
                let edges = left_by(&was, &moved, &changes, c.supports).ok_or_else(no_edge)?;
                let [e] = edges.as_slice() else {
                    return Err(no_edge());
                };
                let law = law_run_on(body, own, c.face, &moved, *e)
                    .ok_or_else(|| unsupported(c.face, BlendWhy::Size))?;
                AskSize::Law(Arc::new(law))
            }
            (Route::Reblend, _) => c.size.clone(),
            (Route::Exact(Some(r)), _) => AskSize::Radius(r),
            // The round collapses and the edge stays sharp; `extended` keeps a round that
            // moves in place out.
            (Route::Exact(None) | Route::Moved(_) | Route::Stays(_), _) => continue,
        };
        let mut edges = left_by(&was, &moved, &changes, c.supports).ok_or_else(no_edge)?;
        if !alike {
            let rivals: Vec<FaceId> = carried
                .iter()
                .filter(|o| o.supports.iter().all(|s| c.supports.contains(s)))
                .map(|o| o.face)
                .collect();
            edges = tallied(cx, &mut budget, &mut styling, |budget, stop| {
                own_piece(&was, &moved, (c, &rivals), &edges, (budget, stop))
            })?
            .ok_or_else(no_edge)?;
        }
        // An edge the input already had beside neither the blend nor its supports' meet (a
        // sharp edge the move ran a support's edge on into: a tread raised flush with the top
        // beside it, its back edge now one with the top's, rows PF3484, PF3859) would take the
        // round past the stretch it was asked on, onto an edge nobody picked. The new edge is
        // cut where that sharp edge ended, and the round goes on its own stretch alone, ending
        // where its edge runs on into the sharp one (scx-blend's `EndKind::AtSmooth`, a flat
        // end wall): the shape it had. Where that cut is not made exactly, refused, naming it.
        let running: Vec<EdgeId> = edges
            .iter()
            .copied()
            .filter(|&e| !runs_on(body, &changes, c.face, e).is_empty())
            .collect();
        for e in running {
            let olds = runs_on(body, &changes, c.face, e);
            let own = if blend_asks.iter().any(|a| a.edges.contains(&e)) {
                None
            } else {
                own_stretch(body, &moved, e, &olds, cx)?
            };
            let Some((cut, pieces)) = own else {
                return Err(unsupported(c.face, BlendWhy::RunsOn { edge: e }));
            };
            let done = Done::new(moved, changes, report).then(cut);
            (moved, changes, report) = (done.body, done.changes, done.report);
            edges.retain(|&x| x != e);
            edges.extend(pieces);
        }
        // A law runs along one edge.
        if edges.is_empty() || (edges.len() > 1 && matches!(size, AskSize::Law(_))) {
            return Err(no_edge());
        }
        // A picked round under the blend's own floor on its new edge (too close to the edge
        // to change the part, or too narrow to build) is gone, the edge left sharp, as one
        // under the resolution is: decided from the moved edge before the blend is asked.
        if c.picked
            && let AskSize::Radius(r) = size
        {
            let mut under = false;
            for &e in &edges {
                if scx_blend::least_round(&moved, e, r, cx)
                    .map_err(OffsetError::Reblend)?
                    .is_some()
                {
                    under = true;
                    break;
                }
            }
            if under {
                sharp.extend(
                    carried
                        .iter()
                        .filter(|o| {
                            o.face == c.face
                                || (alike
                                    && (o.supports == c.supports
                                        || o.supports == [c.supports[1], c.supports[0]]))
                        })
                        .map(|o| o.face),
                );
                continue;
            }
        }
        // Alike blends between the same two faces share this ask: each goes on by the piece of
        // the edge it left, all of them on every piece where the pieces are not told apart.
        let peers: Vec<&Carried> = carried
            .iter()
            .filter(|o| {
                o.face == c.face || (alike && o.supports.iter().all(|s| c.supports.contains(s)))
            })
            .collect();
        let ids: Vec<FaceId> = peers.iter().map(|o| o.face).collect();
        if ids.len() > 1 {
            for o in peers {
                let own = tallied(cx, &mut budget, &mut styling, |budget, stop| {
                    own_piece(&was, &moved, (o, &ids), &edges, (budget, stop))
                })?;
                for e in own.into_iter().flatten() {
                    owners.insert(e, vec![o.face]);
                }
            }
        }
        for &e in &edges {
            owners.entry(e).or_insert_with(|| ids.clone());
        }
        if matches!(size, AskSize::Radius(_)) && c.section == Section::Circle {
            rounds.extend(edges.iter().map(|&id| (id, c.face)));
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
    // a picked ball at a round left sharp on its moved edge is lost with it
    for c in carried.iter().filter(|c| c.picked) {
        let ball = body
            .face(c.face)
            .is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)));
        if ball && rounds_at(body, c.face, carried).any(|o| sharp.contains(&o.face)) {
            return Err(unsupported(c.face, BlendWhy::Ball));
        }
    }
    let mut out = if blend_asks.is_empty() {
        let spent = budget.used();
        cx.metered(&mut budget, |cx| gate_as(&mut moved, offsetting, cx))?;
        styling += budget.used() - spent;
        Done::new(moved, changes, report)
    } else {
        // the reblend rolls past a face's far edge, as the pin's session nobody asks to keep
        // it does (row PF3892, `EdgeOverflow::RollPast`)
        let whose = |e: EdgeId| owners.get(&e).or_else(|| stretched.get(&e));
        // before the blend: one blend of rounds made one after another is another corner
        let parted = tallied(cx, &mut budget, &mut styling, |budget, stop| {
            link::parted(body, &moved, &blend_asks, whose, budget, stop)
        })?;
        if let Some((f, why)) = parted {
            return Err(unsupported(f, why));
        }
        let spent = budget.used();
        let shown = (carried, shown.as_slice());
        let ends = flat_end::Ends::of(&moved, &blend_asks, whose, shown, &mut budget, cx);
        cx.scratch.note_charged(budget.used() - spent);
        styling += budget.used() - spent;
        let ends = ends?;
        let spent = budget.used();
        let (style, end_at) = cx.metered(&mut budget, |cx| {
            styles.again(&moved, &blend_asks, whose, cx)
        })?;
        styling += budget.used() - spent;
        let direct = carried_mitres(body, &moved, &rounds, bridges);
        let opts = scx_blend::BlendOptions {
            edge_overflow: scx_blend::EdgeOverflow::RollPast,
            // a round moved into a cavity is refused, as the pin's: only a blend asked for
            // opens one (row PF7217)
            voids: scx_blend::Voids::Keep,
            edge_turns: direct.clone(),
            mixed_patch,
            surface_extension: scx_blend::SurfaceExtension::Follow,
            edge_extensions: ends.listed.clone(),
            ends: style,
            end_at,
            ..scx_blend::BlendOptions::default()
        };
        let made = crate::direct::stage(
            cx,
            &mut budget,
            |cx| {
                scx_blend::blend_step(&moved, &blend_asks, &opts, cx)
                    .map_err(|e| cuts::renamed(body, carried, &owners, OffsetError::Reblend(e)))
            },
            |m| Some(&m.done.report),
        )?;
        let filled = tallied(cx, &mut budget, &mut styling, |budget, stop| {
            filled_mitre(&made.corners, &direct, &rounds, budget, stop)
        })?;
        if let Some(face) = filled {
            return Err(unsupported(face, BlendWhy::Chain));
        }
        let unasked = ends.said(&moved, &made, cx)?;
        for m in &made.made {
            if asks_sampled.get(m.ask()) == Some(&true) {
                cx.scratch
                    .owe(Owed::FilletRibs, Some(Entity::Face(m.face())));
            }
        }
        let mut done = made.done;
        let spent = budget.used();
        cx.metered(&mut budget, |cx| gate_as(&mut done.body, offsetting, cx))?;
        styling += budget.used() - spent;
        // Trimming a round at an oblique stop can replace a support
        // as well. Its new face still carries the old support, so only
        // exclude the blend patches themselves when restoring rails.
        // Whose a patch is, its asked edge tells: by the blend's list of the faces it made, or,
        // for one cut again after it was listed (three chamfers at a corner), by its origins.
        let mut new: Vec<(FaceId, Vec<FaceId>)> = Vec::new();
        for (f, origins) in &done.changes.faces.created {
            let listed: Vec<EdgeId> = made
                .made
                .iter()
                .filter(|m| m.face() == *f)
                .map(scx_blend::MadeFace::edge)
                .collect();
            let from = |o: &Origin| match o {
                Origin::Edge(e) => Some(*e),
                _ => None,
            };
            if listed.is_empty() && origins.iter().any(|o| matches!(o, Origin::Face(_))) {
                continue;
            }
            let edges = if listed.is_empty() {
                origins.iter().filter_map(from).collect()
            } else {
                listed
            };
            let of = edges.iter().filter_map(|e| owners.get(e)).flatten();
            new.push((*f, of.copied().collect()));
        }
        let next = tallied(cx, &mut budget, &mut styling, |budget, stop| {
            flat_end::onto_next(
                (body, carried),
                (&moved, &changes),
                &blend_asks,
                (&done, &new),
                (budget, stop),
            )
        })?;
        if let Some((asked, edge)) = next {
            let whose = owners.get(&asked).or_else(|| stretched.get(&asked));
            let whose = whose.and_then(|of| of.first().copied());
            if let Some(face) = whose.or_else(|| carried.first().map(|c| c.face)) {
                return Err(unsupported(face, BlendWhy::RunsOn { edge }));
            }
        }
        let mut out = Done::new(moved, changes, report).then(done.kind());
        // first, so that a flat end stands as its own in the check of the cuts
        let spent = budget.used();
        flat_end::name(body, carried, &new, &mut out, &mut budget, cx)?;
        styling += budget.used() - spent;
        let ends = tallied(cx, &mut budget, &mut styling, |budget, stop| {
            flat_end::name_square(body, carried, &new, &mut out, (budget, stop))
        })?;
        tallied(cx, &mut budget, &mut styling, |budget, stop| {
            let built = (&out.body, &out.changes);
            cuts::held(body, carried, &new, built, (&mut *budget, stop))?;
            hanging::refused(body, carried, &new, built, (budget, stop))
        })?;
        restore(body, carried, (&new, &ends), &mut out);
        out.report.warnings.extend(unasked);
        out
    };
    out.report = out.report.plus_work(styling);
    out.settle(cx.scratch, mark);
    // A picked round whose new radius is under the resolution, or under the least its new
    // edge builds at, is gone, its edge sharp ([`picked`]).
    for c in carried {
        // (a picked ball has no edge of its own: it goes along or the move is refused)
        let ball = c.supports[0] == c.supports[1];
        if c.picked && !ball && (c.route == Route::Exact(None) || sharp.contains(&c.face)) {
            out.report.warnings.push(Warning {
                entity: Entity::Face(c.face),
                kind: WarningKind::PickNotHonoured {
                    why: NotHonoured::RoundCollapses,
                },
            });
        }
    }
    Ok(out)
}

/// The moved closed edge `e` of `moved` (the law's run from its vertex, against the law where
/// `against`) cut where the `stretches` of a law less the wall end, and an ask of each
/// stretch's law on its pieces of the edge (row `PF4879`): a law zero at both its ends, its
/// round closing to a point on the edge there (scx-blend's zero ends), the rest of the edge
/// left sharp. A stretch through the edge's vertex is one ask on the two pieces either side of
/// it, the law placed on each by the edge's parameter. `None` where a stretch has no piece of
/// the edge (cut within the vertex's reach of another cut).
#[allow(clippy::type_complexity)]
fn stretch_asks<K>(
    moved: &Brep,
    e: EdgeId,
    against: bool,
    stretches: &[Stretch],
    cx: &mut Cx<'_>,
) -> Result<Option<(Option<Done<K>>, Vec<BlendAsk>)>, LocalError> {
    let Some(EdgeShape::Curve { interval, .. }) = moved.edge(e).map(|g| g.shape().clone()) else {
        return Ok(None);
    };
    let (u0, length) = (interval.min(), interval.max() - interval.min());
    // each stretch as shares of the edge from its vertex, `from` in [0, 1), and its law the
    // edge's way
    let on_edge: Vec<(f64, f64, EdgeLaw)> = stretches
        .iter()
        .map(|s| {
            let w = s.to - s.from;
            if against {
                let a = 1.0 - s.to;
                let a = if a < 0.0 { a + 1.0 } else { a };
                (a, a + w, s.law.clone().reversed())
            } else {
                (s.from, s.from + w, s.law.clone())
            }
        })
        .collect();
    let mut cuts: Vec<f64> = on_edge
        .iter()
        .flat_map(|&(a, b, _)| [a, if b > 1.0 { b - 1.0 } else { b }])
        .filter(|&x| x > 0.0 && x < 1.0)
        .collect();
    // from the far end back, so `e` keeps the start and each cut makes one new piece
    cuts.sort_by(|a, b| b.total_cmp(a));
    cuts.dedup();
    let mut done: Option<Done<K>> = None;
    let mut pieces = vec![e];
    for t in cuts {
        let at = done.as_ref().map_or(moved, |d| &d.body);
        let split = scx_local::split_edge(at, e, u0 + t * length, cx)?;
        if let scx_local::SplitAt::Made { edge, .. } = split.at {
            pieces.push(edge);
        }
        let next: Done<K> = split.done.kind();
        done = Some(match done {
            None => next,
            Some(d) => d.then(next),
        });
    }
    let body = done.as_ref().map_or(moved, |d| &d.body);
    // each piece: its id, its start vertex and its share of the edge
    let mut shares: Vec<(EdgeId, VertexId, f64, f64)> = Vec::with_capacity(pieces.len());
    for &x in &pieces {
        let Some(g) = body.edge(x) else {
            return Ok(None);
        };
        let EdgeShape::Curve { interval: i, .. } = g.shape() else {
            return Ok(None);
        };
        let share = |u: f64| (u - u0) / length;
        shares.push((x, g.ends()[0], share(i.min()), share(i.max())));
    }
    let mut asks = Vec::with_capacity(on_edge.len());
    for (a, b, law) in on_edge {
        let w = b - a;
        // the pieces whose middle lies on the stretch, each with the turn it is read at
        let mine: Vec<(EdgeId, VertexId, f64, f64)> = shares
            .iter()
            .filter_map(|&(x, v, lo, hi)| {
                let mid = 0.5 * (lo + hi);
                [0.0, 1.0]
                    .into_iter()
                    .find(|&k| mid + k > a && mid + k < b)
                    .map(|k| (x, v, lo + k, hi + k))
            })
            .collect();
        let law = match mine.as_slice() {
            [] => return Ok(None),
            [(_, v, ..)] => law.starting_at(*v),
            _ => {
                // through the edge's vertex: the law placed on each piece, its start at the
                // piece where the stretch starts
                let Some(&(_, v, ..)) = mine.iter().min_by(|x, y| x.2.total_cmp(&y.2)) else {
                    return Ok(None);
                };
                let mut law = law.starting_at(v);
                for &(x, _, lo, _) in &mine {
                    let turn = lo.floor();
                    let place = [u0 + (a - turn) * length, u0 + (a + w - turn) * length];
                    law = law.placed(x, place);
                }
                law
            }
        };
        asks.push(BlendAsk {
            edges: mine.iter().map(|m| m.0).collect(),
            size: AskSize::Law(Arc::new(law)),
            section: Section::Circle,
        });
    }
    Ok(Some((done, asks)))
}

/// The lineage of the blends made again (the pin's `OffsetFacesExecutive::restore`, step 6 of
/// `OffsetFaces`, row PF4601): each face of `new` (the faces the reblend made, in `out`'s body)
/// beside both supports of a blend of `carried` is that blend made again: the one whose edge it was
/// asked on, where that is known, else the only pair it lies beside; alike blends of one edge that
/// are not told apart are each of them, and blends of different edges leave it unnamed, never the
/// first of them. Its edges stand for the blend's old ones: an edge across a support for
/// the blend's rails on that support, one with the face on both sides for its seam, and one
/// across another face for its end edges across that face (or, between two blends made again,
/// for the end edges where those two blends met). `out` is the whole edit from `body`: only the
/// origins of the faces and edges it made are rewritten, so a reference to the old blend or its
/// edges finds the new ones, as the pin's tags carry it. A face beside no carried blend's two
/// supports (a corner patch) keeps what the blend gave it, but for the one that is a ball again
/// ([`balls_again`]).
fn restore<K>(
    body: &Brep,
    carried: &[Carried],
    (new, ends): (&[(FaceId, Vec<FaceId>)], &BTreeSet<FaceId>),
    out: &mut Done<K>,
) {
    let final_body = &out.body;
    let changes = &out.changes;
    // where each face of `body` went, among the faces the reblend did not make
    let now = |f: FaceId| -> Vec<FaceId> {
        changes
            .faces
            .kept(f)
            .into_iter()
            .filter(|g| !new.iter().any(|(id, _)| id == g) && final_body.face(*g).is_some())
            .collect()
    };
    // the faces across edge `e` of `b` from face `f`
    let across = |b: &Brep, e: EdgeId, f: FaceId| -> Vec<FaceId> {
        b.edge(e).map_or_else(Vec::new, |e| {
            e.fins().map(|n| n.face).filter(|&g| g != f).collect()
        })
    };
    // each new face with the carried blend it is
    let mut faces: Vec<(FaceId, &Carried)> = Vec::new();
    for (f, owner) in new.iter().filter(|(f, _)| !ends.contains(f)) {
        let f = *f;
        let Some(face) = final_body.face(f) else {
            continue;
        };
        let beside: BTreeSet<FaceId> = face
            .uses()
            .flat_map(|u| across(final_body, u.edge().id(), f))
            .collect();
        // A mitred round can also end on the support of its neighbour.
        // When both pairs match, prefer the pair meeting along the rails:
        // a circular end on a plane is not a cylinder's line of contact.
        let both = |on: &BTreeSet<FaceId>| -> Vec<&Carried> {
            carried
                .iter()
                .filter(|c| {
                    c.supports
                        .iter()
                        .all(|&s| now(s).iter().any(|g| on.contains(g)))
                })
                .collect()
        };
        let mut found = both(&beside);
        if !owner.is_empty() {
            // The edge it was asked on tells whose it is. At a mitre a patch can also touch
            // both supports of its neighbour, never a reason to take the neighbour's name.
            found.retain(|c| owner.contains(&c.face));
        } else if found.len() > 1 {
            // the pair met along the rails: a circular end on a plane is no line of contact
            let rails: BTreeSet<_> = face
                .uses()
                .filter(|u| rules(face.surface(), u.edge().shape()))
                .flat_map(|u| across(final_body, u.edge().id(), f))
                .collect();
            let along = both(&rails);
            if !along.is_empty() {
                found = along;
            }
            // Pieces of one blend (a law round's): it is each of them. Blends of different
            // edges: not told, it keeps what the blend gave it.
            let pair = |c: &Carried| BTreeSet::from(c.supports);
            if let Some(a) = found.first().map(|c| pair(c))
                && found.iter().any(|c| pair(c) != a)
            {
                continue;
            }
        }
        for c in found {
            if !faces.iter().any(|(g, o)| *g == f && o.face == c.face) {
                faces.push((f, c));
            }
        }
    }
    let again = balls_again((body, final_body), carried, new, &faces, &now);
    faces.extend(again);
    // each of their edges, the face it was read on and the old edges it is
    let mut edges: Vec<(EdgeId, FaceId, Vec<EdgeId>)> = Vec::new();
    for &(f, c) in &faces {
        let Some(old) = body.face(c.face) else {
            continue;
        };
        let Some(face) = final_body.face(f) else {
            continue;
        };
        for u in face.uses() {
            let e = u.edge().id();
            let others = across(final_body, e, f);
            let olds: Vec<EdgeId> = old
                .uses()
                .map(|u| u.edge().id())
                .filter(|&o| {
                    let was = across(body, o, c.face);
                    match (others.as_slice(), was.as_slice()) {
                        // the seam for the seam
                        ([], []) => true,
                        ([g], [h]) => {
                            // the end edge where two blends made again met
                            let mut others = faces.iter().filter(|(n, _)| n == g).peekable();
                            if others.peek().is_some() {
                                others.any(|(_, other)| *h == other.face)
                            } else {
                                // a rail for the rail on the same support, an end edge for
                                // the end edge on the same face, at the same end where both
                                // ends run out on that face
                                now(*h).contains(g)
                                    && !other_end(
                                        rails_round(old, o, |f| {
                                            c.supports.iter().position(|&s| s == f)
                                        }),
                                        rails_round(face, e, |f| {
                                            c.supports.iter().position(|&s| now(s).contains(&f))
                                        }),
                                    )
                            }
                        }
                        _ => false,
                    }
                })
                .collect();
            if olds.is_empty() {
                continue;
            }
            match edges.iter_mut().find(|(x, _, _)| *x == e) {
                None => edges.push((e, f, olds)),
                // a face that is several old ones: its edges are theirs too
                Some((_, on, had)) if *on == f => {
                    for o in olds {
                        if !had.contains(&o) {
                            had.push(o);
                        }
                    }
                }
                Some(_) => {}
            }
        }
    }
    let changes = &mut out.changes;
    for (f, origins) in &mut changes.faces.created {
        let olds: Vec<Origin> = faces
            .iter()
            .filter(|(n, _)| n == f)
            .map(|(_, c)| Origin::Face(c.face))
            .collect();
        if !olds.is_empty() {
            *origins = scx_brep::Origins::new(olds);
        }
    }
    // A reblend may first have been recorded as a piece of a
    // trimmed support. Its new origin supersedes that split too,
    // otherwise selecting the support also selects its own round.
    changes.faces.split.retain_mut(|split| {
        split
            .pieces
            .retain(|id| !faces.iter().any(|(f, c)| f == id && c.face != split.from));
        split.pieces.len() >= 2
    });
    for (e, origins) in &mut changes.edges.created {
        if let Some((_, _, olds)) = edges.iter().find(|(x, _, _)| x == e) {
            *origins = scx_brep::Origins::new(olds.iter().map(|&o| Origin::Edge(o)).collect());
        }
    }
}

/// The balls of `carried` that went off with all their rounds (no supports of their own), each with
/// the one face of `new` that is it again on `after`: the corner every one of its rounds, made again
/// (`rounds`), ends on at the end where it ended on the ball. None where the rounds are gone or no
/// one face joins them.
fn balls_again<'a>(
    (body, after): (&Brep, &Brep),
    carried: &'a [Carried],
    new: &[(FaceId, Vec<FaceId>)],
    rounds: &[(FaceId, &'a Carried)],
    now: &dyn Fn(FaceId) -> Vec<FaceId>,
) -> Vec<(FaceId, &'a Carried)> {
    // the ends of the face `f` of `b`, whose supports `side` tells, on the face `on`
    let ends = |b: &Brep, f: FaceId, on: FaceId, side: &dyn Fn(FaceId) -> Option<usize>| {
        let mut found: Vec<Option<[usize; 2]>> = Vec::new();
        if let Some(face) = b.face(f) {
            for u in face.uses() {
                if u.edge().fins().any(|n| n.face == on) {
                    found.push(rails_round(face, u.edge().id(), side));
                }
            }
        }
        found
    };
    let mut out = Vec::new();
    for ball in carried.iter().filter(|c| {
        c.supports[0] == c.supports[1]
            && body
                .face(c.face)
                .is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)))
    }) {
        let at: Vec<&Carried> = rounds_at(body, ball.face, carried).collect();
        // `c` made again ends on `g` where it ended on the ball
        let joins = |c: &Carried, g: FaceId| {
            let was = ends(body, c.face, ball.face, &|f| {
                c.supports.iter().position(|&s| s == f)
            });
            rounds
                .iter()
                .filter(|(_, o)| o.face == c.face)
                .any(|&(f, _)| {
                    let side = |x: FaceId| c.supports.iter().position(|&s| now(s).contains(&x));
                    ends(after, f, g, &side)
                        .iter()
                        .any(|n| was.iter().any(|w| !other_end(*w, *n)))
                })
        };
        let mut found = new.iter().map(|(g, _)| *g).filter(|&g| {
            !at.is_empty() && !rounds.iter().any(|(f, _)| *f == g) && at.iter().all(|c| joins(c, g))
        });
        if let (Some(g), None) = (found.next(), found.next()) {
            out.push((g, ball));
        }
    }
    out
}

/// What `rail` tells of the faces across the nearest edges before and after edge `e` in its loop
/// of face `f`, edges it tells nothing of passed over: for an end edge of a blend, which support
/// the rail on either side of it runs on. Read with the body on the face's back, so that a face made again with its surface
/// turned over reads as the old one. `None` where `e` is itself told of, is on the face twice, or
/// nothing in its loop is.
fn rails_round<T: Copy>(
    f: scx_brep::Face<'_>,
    e: EdgeId,
    rail: impl Fn(FaceId) -> Option<T>,
) -> Option<[T; 2]> {
    let on = |u: &scx_brep::Use<'_>| {
        u.edge()
            .fins()
            .map(|n| n.face)
            .filter(|&g| g != f.id())
            .find_map(&rail)
    };
    let mut found = None;
    for lp in f.loops() {
        let uses: Vec<_> = lp.uses().collect();
        for (i, u) in uses.iter().enumerate() {
            if u.edge().id() != e {
                continue;
            }
            if found.is_some() || on(u).is_some() {
                return None;
            }
            let (before, from) = uses.split_at(i);
            let after = from.iter().skip(1).chain(before).find_map(on)?;
            let first = before
                .iter()
                .rev()
                .chain(from.iter().skip(1).rev())
                .find_map(on)?;
            found = Some([first, after]);
        }
    }
    let [a, b] = found?;
    let front = f.shell(scx_brep::FaceSide::Front).region().is_solid();
    Some(if front { [b, a] } else { [a, b] })
}

/// Whether two end edges stand at different ends of one blend, as [`rails_round`] reads them: one
/// runs from the first support's rail to the second's, the other from the second's to the first's.
fn other_end(old: Option<[usize; 2]>, new: Option<[usize; 2]>) -> bool {
    matches!((old, new), (Some([a, b]), Some(n)) if a != b && n == [b, a])
}

/// The edges of `moved` between the two faces that taking the blends off `body` made: several
/// where a cut or a carried seam leaves the meeting in pieces (#23106 marks each sharp). An edge
/// the faces already met in, or one that came from such an edge, had no blend and is left out.
fn made_between(body: &Brep, moved: &Brep, changes: &Changes, [a, b]: [FaceId; 2]) -> Vec<EdgeId> {
    let was = |e: EdgeId| {
        body.edge(e)
            .is_some_and(|e| e.fins().any(|n| n.face == a) && e.fins().any(|n| n.face == b))
    };
    let now = |f: FaceId| went_to(moved, changes, f);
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

/// The faces of `moved` that the face `f` of `body` is now: itself, every piece of it where the
/// move cut it (it keeps its id on one alone: a top moved down into a bore, the pin's #38016, row
/// PF7862), or the faces made from it where the move built it anew (a contracting draft's sweep,
/// whose inner wall is the drafted face by lineage), or the face that took it in (a floor raised
/// onto the top beside it, one face there: `passes::joined`, row PF3484).
fn went_to(moved: &Brep, changes: &Changes, f: FaceId) -> Vec<FaceId> {
    let went = if moved.face(f).is_none() {
        changes.faces.kept(f)
    } else if let Some(cut) = changes.faces.split_of(f) {
        cut.pieces.clone()
    } else {
        vec![f]
    };
    went.into_iter()
        .filter(|&g| moved.face(g).is_some())
        .collect()
}

/// Where the blends of `carried` stood on `body`, read before the move.
struct Stood<'a> {
    body: &'a Brep,
    carried: &'a [Carried],
    /// The faces that came off with them.
    gone: &'a [FaceId],
    /// For each blend, the edges its supports met in with the blends off and nothing moved yet
    /// ([`stretches_of`]).
    stretches: Vec<Vec<Run>>,
    /// Where the seams that ended at each of them end after the move.
    ended: ended::Ended,
}

/// A stretch of a line, circle or ellipse, and how near its ends are known (mm).
struct Run {
    curve: Curve,
    from: f64,
    to: f64,
    reach: f64,
}

/// The edge `e` of `b` as a [`Run`]; `None` for any other curve.
fn run_of(b: &Brep, e: EdgeId) -> Option<Run> {
    let edge = b.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    if !matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)) {
        return None;
    }
    let zone = b.resolution().zone().mm();
    let reach = edge
        .ends()
        .into_iter()
        .filter_map(|v| b.vertex(v)?.accuracy())
        .fold(zone, |most, r| most.max(r.acc.length().mm()));
    Some(Run {
        curve: curve.clone(),
        from: interval.min(),
        to: interval.max(),
        reach,
    })
}

/// The edges the `supports` of blends of `carried` met in once those came off (`removed`), before
/// any move. None where that is not one run for each blend at most, or not curves [`run_of`] reads.
fn stretches_of<K>(
    body: &Brep,
    removed: &Done<K>,
    carried: &[Carried],
    supports: [FaceId; 2],
) -> Vec<Run> {
    let edges = made_between(body, &removed.body, &removed.changes, supports);
    let blends = carried
        .iter()
        .filter(|c| c.supports.iter().all(|s| supports.contains(s)))
        .count();
    if end_to_end(&removed.body, &edges).is_none_or(|runs| runs.len() > blends) {
        return Vec::new();
    }
    edges
        .into_iter()
        .map(|e| run_of(&removed.body, e))
        .collect::<Option<_>>()
        .unwrap_or_default()
}

/// The edges [`made_between`] finds that the blends on this pair of supports left, without those
/// at the far end of a support. Two faces can meet at both ends of a third thing (a chamfer
/// along the foot of a flat on a round post runs out on the wall at either end), and a move can
/// make them meet at the end that had no blend: that edge stays sharp (row PF8869). `None` where
/// they meet in several places and an edge's place is not told ([`at_own_end`]): the blend could
/// go where nobody asked for one, or two blends change places.
fn left_by(
    was: &Stood<'_>,
    moved: &Brep,
    changes: &Changes,
    supports: [FaceId; 2],
) -> Option<Vec<EdgeId>> {
    let mut told = true;
    let mut edges = made_between(was.body, moved, changes, supports);
    edges.retain(|&e| {
        let own: Vec<_> = was
            .carried
            .iter()
            .zip(&was.stretches)
            .filter(|(c, _)| c.supports.iter().all(|s| supports.contains(s)))
            .map(|(c, runs)| {
                let by_seam = || was.ended.left(c.face, e);
                at_own_end(was, moved, changes, (c, runs), e).or_else(by_seam)
            })
            .collect();
        if own.contains(&Some(true)) {
            return true;
        }
        let far = own.iter().all(|o| *o == Some(false));
        told &= far;
        !far
    });
    (told || end_to_end(moved, &edges)?.len() <= 1).then_some(edges)
}

/// Whether edge `e` of `moved`, between the supports of the blend `c`, is at the end of them that
/// `c` was at. Round a support's loop `c` stood between two faces: at its own place the new edge
/// comes between them the same way round, at the far end the other way round. Faces that go with
/// the blend or are new to the loop are passed over. Where neither support tells (its loop has
/// one other face, or none), an edge beside `c`'s own stretch is at its end ([`beside_own`]);
/// after that the caller asks the supports' seams ([`ended`]).
/// `None` where that does not tell either, or the supports tell different things.
fn at_own_end(
    was: &Stood<'_>,
    moved: &Brep,
    changes: &Changes,
    (c, runs): (&Carried, &[Run]),
    e: EdgeId,
) -> Option<bool> {
    let own = |s: FaceId| -> Option<bool> {
        let old = was.body.face(s)?;
        let [before, after] = old
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|r| r.fins().any(|n| n.face == c.face))
            .find_map(|r| rails_round(old, r.id(), |f| (!was.gone.contains(&f)).then_some(f)))?;
        if before == after {
            return None;
        }
        let sides = [before, after].map(|f| went_to(moved, changes, f));
        let new = went_to(moved, changes, s).into_iter().find_map(|f| {
            rails_round(moved.face(f)?, e, |g| {
                sides.iter().position(|on| on.contains(&g))
            })
        })?;
        match new {
            [0, 1] => Some(true),
            [1, 0] => Some(false),
            _ => None,
        }
    };
    // A blend that went all the way round (a post's foot) has no far end: every arc of its circle is its
    // own, however many faces the edge runs out over after the move, and in whatever order (PR #3159).
    let round = runs.iter().all(|r| matches!(r.curve, Curve::Circle(_)))
        && runs.iter().map(|r| r.to - r.from).sum::<f64>() >= core::f64::consts::TAU - 1e-9;
    if round && beside_own(moved, runs, e) {
        return Some(true);
    }
    match c.supports.map(own) {
        [Some(a), Some(b)] => (a == b).then_some(a),
        [None, None] => beside_own(moved, runs, e).then_some(true),
        [a, b] => a.or(b),
    }
}

/// Whether edge `e` of `moved` lies beside one of `runs`, the edges its two faces met in before
/// the move: a piece of the edge a blend stood on, cut by an opening the move took it into.
///
/// Read only where the faces' surfaces meet in one curve and no other, so that `e` is on the
/// blend's own: two planes in a line, a plane and a cylinder, cone or ball in a circle or an
/// ellipse. A plane along a cylinder meets it in two lines, and is not told. The old stretch is dropped square
/// onto that curve; on a circle or an ellipse the overlap is shown by points of it
/// ([`overlap_witnessed`]). The two must overlap by more than the reach of both, their ends' recorded
/// accuracies, each at least the zone: stretches that only touch end to end do not count.
fn beside_own(moved: &Brep, runs: &[Run], e: EdgeId) -> bool {
    let (Some(edge), Some(new)) = (moved.edge(e), run_of(moved, e)) else {
        return false;
    };
    let on: Vec<&Surface> = edge
        .fins()
        .filter_map(|n| moved.face(n.face).map(scx_brep::Face::surface))
        .collect();
    let line = matches!(new.curve, Curve::Line(_));
    let one_curve = match on.as_slice() {
        [Surface::Plane(_), Surface::Plane(_)] => line,
        [Surface::Plane(_), other] | [other, Surface::Plane(_)] => {
            !line
                && matches!(
                    other,
                    Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)
                )
        }
        _ => false,
    };
    one_curve
        && runs.iter().any(|old| {
            let reach = old.reach + new.reach;
            match (&old.curve, &new.curve) {
                (Curve::Line(was), Curve::Line(now)) => {
                    let [a, b] = [old.from, old.to].map(|t| now.closest(was.point(t)).at);
                    a.max(b).min(new.to) - a.min(b).max(new.from) > reach
                }
                (Curve::Line(_), _) | (_, Curve::Line(_)) => false,
                _ => overlap_witnessed(old, &new, reach),
            }
        })
}

/// Whether the stretches `old` and `new` of circles or ellipses overlap by more than `reach`,
/// shown by two points of `old`: each has its nearest point of `new`'s whole curve on `new`
/// itself, within half of `reach`, and the two are farther apart than `reach`, as are their
/// feet. Tried are the ends, middle and quarter points of both, those of `new` by the points of
/// `old` square across from them. Nothing is read from the way the feet run between witnesses:
/// along an ellipse they can turn back.
fn overlap_witnessed(old: &Run, new: &Run, reach: f64) -> bool {
    let turn = core::f64::consts::TAU;
    // The point of the stretch `r` itself at the angle `t`, turns apart: taken at a parameter
    // inside its interval and held against `at` in space, since on an interval many turns up
    // the angles round together.
    let on = |r: &Run, t: f64, at: Point3| {
        let up = t + ((r.from - t) / turn).ceil() * turn;
        [up, up - turn]
            .map(|s| r.curve.point(s.clamp(r.from, r.to)))
            .into_iter()
            .find(|q| (*q - at).length() <= 0.5 * reach)
    };
    let foot = |p: Point3| {
        let near = match &new.curve {
            Curve::Circle(c) => c.closest(p),
            Curve::Ellipse(c) => c.closest(p),
            _ => return None,
        };
        match near {
            scx_curve::Closest::One(foot) => Some(foot),
            _ => None,
        }
    };
    let tried = |r: &Run| {
        [0.0, 0.25, 0.5, 0.75, 1.0].map(|k| (r.from + k * (r.to - r.from)).clamp(r.from, r.to))
    };
    // points of `old`, and the feet they have on `new`
    let mut seen: Vec<[Point3; 2]> = Vec::new();
    for t in tried(old) {
        let p = old.curve.point(t);
        if let Some(q) = foot(p).and_then(|f| on(new, f.at, f.point)) {
            seen.push([p, q]);
        }
    }
    for t in tried(new) {
        let b = new.curve.point(t);
        for a in square_across(&old.curve, &new.curve, t)
            .into_iter()
            .flatten()
        {
            let Some(p) = on(old, a, old.curve.point(a)) else {
                continue;
            };
            // the far side of the curve is square across too, and not nearest
            if foot(p).is_some_and(|f| (f.point - b).length() <= 0.5 * reach) {
                seen.push([p, b]);
            }
        }
    }
    // each foot is told to half the reach
    seen.iter().enumerate().any(|(i, [p, b])| {
        seen.iter()
            .skip(i + 1)
            .any(|[q, c]| (*p - *q).length() > 2.0 * reach && (*b - *c).length() > 2.0 * reach)
    })
}

/// Where the circle or ellipse `on` meets the plane square to the circle or ellipse `of` at `t`.
fn square_across(on: &Curve, of: &Curve, t: f64) -> [Option<f64>; 2] {
    let axes = |c: &Curve| {
        let (f, rx, ry, sense) = match c {
            Curve::Circle(c) => (*c.frame(), c.radius(), c.radius(), c.sense()),
            Curve::Ellipse(c) => (*c.frame(), c.semi_x(), c.semi_y(), c.sense()),
            _ => return None,
        };
        let y = f.y().as_vec() * (ry.mm() * sense.sign());
        Some((f.origin(), f.x().as_vec() * rx.mm(), y))
    };
    let (Some((o, x, y)), Some((_, u, v))) = (axes(on), axes(of)) else {
        return [None; 2];
    };
    let along = v * fmath::cos(t) - u * fmath::sin(t);
    let (a, b, c) = (x.dot(along), y.dot(along), (of.point(t) - o).dot(along));
    let most = fmath::hypot(a, b);
    if c.abs() >= most {
        return [None; 2];
    }
    let (mid, half) = (fmath::atan2(b, a), fmath::acos(c / most));
    [Some(mid - half), Some(mid + half)]
}

/// `edges` in runs, each run's edges end to end (a seam of a support parts them) with the
/// vertices they end at.
#[allow(clippy::type_complexity)]
fn end_to_end(moved: &Brep, edges: &[EdgeId]) -> Option<Vec<(Vec<EdgeId>, BTreeSet<VertexId>)>> {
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
    Some(pieces)
}

/// The edges of `body` that the edge `e` of the moved body is or took in and that do not
/// border the blend face `blend` there: sharp edges of the input the blend's new edge runs
/// on into ([`BlendWhy::RunsOn`]). Empty where there are none.
fn runs_on(body: &Brep, changes: &Changes, blend: FaceId, e: EdgeId) -> Vec<EdgeId> {
    let absorbed = changes
        .edges
        .merged
        .iter()
        .filter(|m| m.survivor == e)
        .flat_map(|m| m.absorbed.iter().copied());
    core::iter::once(e)
        .chain(absorbed)
        .filter(|&o| {
            body.edge(o)
                .is_some_and(|old| old.fins().all(|n| n.face != blend))
        })
        .collect()
}

/// The straight edge `e` of `moved` cut at the ends of the straight sharp edges `olds` of
/// `body` that lie inside it ([`scx_local::split_edge`]), and the pieces of it that lie on
/// none of them: the stretch the blend was asked on (row PF3859). A sharp edge's end lies
/// inside `e` where it is within its own reach (its recorded accuracy, at least the zone) of
/// the line, strictly between `e`'s ends; a piece lies on a sharp edge where its middle is
/// within the zone of it. `None` where `e` or a sharp edge is not a line, no end lies inside,
/// or the pieces do not part into some on the sharp edges and some off them: the stretch is
/// not told exactly.
#[allow(clippy::type_complexity)]
fn own_stretch<K>(
    body: &Brep,
    moved: &Brep,
    e: EdgeId,
    olds: &[EdgeId],
    cx: &mut Cx<'_>,
) -> Result<Option<(Done<K>, Vec<EdgeId>)>, OffsetError> {
    let zone = body.resolution().zone().mm();
    let line_of = |b: &Brep, x: EdgeId| match b.edge(x).map(|g| g.geometry().shape.clone()) {
        Some(EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        }) => Some((l, interval)),
        _ => None,
    };
    let Some((line, interval)) = line_of(moved, e) else {
        return Ok(None);
    };
    let mut cuts: Vec<f64> = Vec::new();
    let mut sharp = Vec::with_capacity(olds.len());
    for &o in olds {
        let (Some(old), Some(on)) = (body.edge(o), line_of(body, o)) else {
            return Ok(None);
        };
        sharp.push(on);
        for v in old.ends().into_iter().filter_map(|v| body.vertex(v)) {
            let reach = v.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone));
            let foot = line.closest(v.point());
            if foot.distance <= reach
                && foot.at > interval.min()
                && foot.at < interval.max()
                && cuts
                    .iter()
                    .all(|&t| (line.point(t) - foot.point).length() > reach)
            {
                cuts.push(foot.at);
            }
        }
    }
    if cuts.is_empty() {
        return Ok(None);
    }
    // from the far end back, so `e` keeps the start and each cut makes one new piece
    cuts.sort_by(|a, b| b.total_cmp(a));
    let mut done: Option<Done<K>> = None;
    let mut pieces = vec![e];
    for t in cuts {
        let at = done.as_ref().map_or(moved, |d| &d.body);
        let split = scx_local::split_edge(at, e, t, cx).map_err(OffsetError::Local)?;
        if let scx_local::SplitAt::Made { edge, .. } = split.at {
            pieces.push(edge);
        }
        let next: Done<K> = split.done.kind();
        done = Some(match done {
            None => next,
            Some(d) => d.then(next),
        });
    }
    let Some(done) = done else {
        return Ok(None);
    };
    let on_sharp = |x: EdgeId| {
        let Some((l, i)) = line_of(&done.body, x) else {
            return true;
        };
        let mid = l.point(0.5 * (i.min() + i.max()));
        sharp.iter().any(|(s, si)| {
            let f = s.closest(mid);
            f.distance <= zone && f.at > si.min() && f.at < si.max()
        })
    };
    let own: Vec<EdgeId> = pieces.iter().copied().filter(|&x| !on_sharp(x)).collect();
    if own.is_empty() || own.len() == pieces.len() {
        return Ok(None);
    }
    Ok(Some((done, own)))
}

/// Of `edges`, the pieces of a parted edge of `moved` that the rounds `rivals` of `body` left,
/// the one that the round `c` left: the piece ending on the faces that cap `c`, which the heal
/// and the move keep, or for a round nothing caps the one the seams that ended at it end on
/// ([`ended`]). `None` unless exactly one round, `c`, matches that piece. The other rounds
/// must each match one piece, but two of them may match the same one.
///
/// # Errors
///
/// Stopped or exhausted, in [`ended::Ended::among`].
fn own_piece(
    was: &Stood<'_>,
    moved: &Brep,
    (c, rivals): (&Carried, &[FaceId]),
    edges: &[EdgeId],
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<Vec<EdgeId>>, OffsetError> {
    let Some(mut pieces) = end_to_end(moved, edges) else {
        return Ok(None);
    };
    if pieces.len() != rivals.len() {
        return Ok(None);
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
    let by_seam = was
        .ended
        .among(pieces.iter().map(|(of, _)| of.as_slice()), (budget, stop))?;
    let left = |round: FaceId| -> Option<usize> {
        let caps: BTreeSet<FaceId> = was
            .body
            .face(round)?
            .uses()
            .flat_map(|u| u.edge().fins().map(|f| f.face))
            .filter(|f| !c.supports.contains(f) && !was.gone.contains(f))
            .collect();
        if caps.is_empty() {
            return by_seam.get(&was.ended.piece(round)?).copied().flatten();
        }
        let mut on =
            (0..ends.len()).filter(|&i| ends.get(i).is_some_and(|faces| caps.is_subset(faces)));
        on.next().filter(|_| on.next().is_none())
    };
    let Some(mine) = left(c.face) else {
        return Ok(None);
    };
    let paired = rivals
        .iter()
        .all(|&r| left(r).is_some_and(|i| (i == mine) == (r == c.face)));
    Ok(paired.then(|| pieces.swap_remove(mine).0))
}

#[cfg(test)]
mod links {
    #![allow(clippy::unwrap_used)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;

    use super::*;

    /// Faces added and taken off again: those there before stay, one of them added once more too.
    #[test]
    fn links_go_back_to_a_mark() {
        let doc = Document::default();
        let at = Frame::WORLD;
        let size = [1.0, 2.0, 3.0].map(Length::from_mm);
        let b = scx_make::block(&at, size, &mut PlainCx::new().cx(&doc));
        let f: Vec<FaceId> = b.unwrap().body.faces().map(scx_brep::Face::id).collect();
        let [a, b, c, d] = [0, 1, 2, 3].map(|i| f.get(i).copied().unwrap());
        let mut links = Links::default();
        links.extend([a, b]);
        links.fresh.clear();
        links.insert(c);
        let mark = links.fresh.len();
        links.extend([a, c, d]);
        assert_eq!((links.len(), links.fresh.len()), (4, 2));
        links.back_to(mark);
        assert_eq!(links.all, [a, b, c].into());
        assert_eq!(links.fresh, [c]);
    }
}

#[cfg(test)]
mod pf3482 {
    #![allow(clippy::unwrap_used)]

    use scx_brep::Document;
    use scx_brep::op::{PlainCx, Removal, Report};
    use scx_num::frame::Frame;
    use scx_num::vector3d::Point3;

    use super::*;

    /// Row PF3482: what the turn of the faces under a round says reaches the result once the
    /// round is made again (`follow`). A block's top edge rounded, the top "turned" by a step
    /// that names a feature it removed: the warning stands.
    #[test]
    fn the_turns_warning_survives_the_round_made_again() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let body = scx_make::block(&f, [10.0; 3].map(Length::from_mm), cx)
            .unwrap()
            .body;
        let top_front = body
            .edges()
            .find(|e| {
                e.bounding_box()
                    .is_some_and(|b| b.min().z > 9.9 && b.max().y < 0.1 && b.max().x > 9.9)
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![top_front],
            size: AskSize::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        };
        let body = scx_blend::blend(&body, &[ask], cx).unwrap().done.body;
        let top = body
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && f.bounding_box().is_some_and(|b| b.min().z > 9.9)
            })
            .unwrap()
            .id();
        let named = Warning {
            entity: Entity::Face(FaceId::from_raw(1)),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Collapsed,
            },
        };
        let done = turned_with_blends(&body, &[top], cx, |b, cx| {
            let (body, changes) = b.edit().finish(cx.doc).unwrap();
            let mut report = Report::<Offset>::empty(0);
            report.warnings.push(named);
            Ok(Done::new(body, changes, report))
        })
        .unwrap()
        .unwrap();
        assert!(done.report.warnings.contains(&named), "{:?}", done.report);
    }
}

#[cfg(test)]
mod pf7052 {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Point3;

    use super::*;

    /// Row PF7052: a blend made again beside a face that took the rest of its support in is the
    /// old blend still. A block slotted across at `12..14`; the step swallows the block up to
    /// `x = 6` and fills the slot flush, so all that is left of the bottom `0..12` is part of
    /// the bottom `6..20`. The step's face at `x = 6` stands for the remade blend of the
    /// block's end face: it meets the top and that bottom, and takes the end face's lineage.
    #[test]
    fn a_blend_beside_the_face_that_took_its_support_in_keeps_its_lineage() {
        let doc = Document::default();
        let run = |a: &Brep, b: &Brep, op| boolean(a, b, op, &mut PlainCx::new().cx(&doc)).unwrap();
        // the same shape mirrored in x: whichever piece of the face keeps its id, one of the two
        // buries it
        for mirrored in [false, true] {
            let cuboid = |[x, y, z]: [f64; 3], size: [f64; 3]| {
                let x = if mirrored { 20.0 - x - size[0] } else { x };
                let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
                scx_make::block(&f, size.map(Length::from_mm), &mut PlainCx::new().cx(&doc))
                    .unwrap()
                    .body
            };
            let x = |x: f64| if mirrored { 20.0 - x } else { x };
            // the faces flat across `axis` at `at` that hold `x`
            let flat = |b: &Brep, axis: usize, at: f64, x: f64| -> FaceId {
                b.faces()
                    .find(|f| {
                        f.bounding_box().is_some_and(|e| {
                            let near = |p: Point3| (p.to_array()[axis] - at).abs() < 1e-2;
                            near(e.min())
                                && near(e.max())
                                && e.min().x < x + 0.1
                                && x - 0.1 < e.max().x
                        })
                    })
                    .unwrap()
                    .id()
            };
            let block = cuboid([0.0; 3], [20.0, 4.0, 4.0]);
            let slot = cuboid([12.0, -1.0, -1.0], [2.0, 6.0, 3.0]);
            let body = run(&block, &slot, BooleanOp::Subtract).body;
            let fill = cuboid([12.0, 0.0, 0.0], [2.0, 4.0, 2.0]);
            let link = cuboid([5.0, 1.0, 0.5], [8.0, 2.0, 1.0]);
            let tool = run(&fill, &link, BooleanOp::Union).body;
            let end = cuboid([-1.0, -1.0, -1.0], [7.0, 6.0, 6.0]);
            let tool = run(&tool, &end, BooleanOp::Union).body;
            let supports = [flat(&body, 2, 0.0, x(3.0)), flat(&body, 2, 4.0, x(3.0))];
            let mut out = run(&body, &tool, BooleanOp::Union);
            assert_eq!(
                flat(&out.body, 2, 0.0, x(9.0)),
                flat(&out.body, 2, 0.0, x(17.0))
            );
            let made = flat(&out.body, 0, x(6.0), x(6.0));
            let face = flat(&body, 0, x(0.0), x(0.0));
            let old = Carried {
                face,
                supports,
                size: AskSize::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
                route: Route::Reblend,
                linked: false,
                picked: false,
                stretches: None,
            };
            restore(
                &body,
                &[old],
                (&[(made, Vec::new())], &BTreeSet::new()),
                &mut out,
            );
            let origins = out.changes.faces.origins(made).unwrap();
            let origins: Vec<_> = origins.iter().collect();
            assert_eq!(origins, [&Origin::Face(face)], "{mirrored}");
        }
    }
}

#[cfg(test)]
mod pf8869 {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_curve::{Circle, Ellipse};
    use scx_num::frame::Frame;

    const REACH: f64 = 2e-6;

    fn run(curve: Curve, [from, to]: [f64; 2]) -> Run {
        Run {
            curve,
            from,
            to,
            reach: 0.5 * REACH,
        }
    }

    /// The unit cylinder about z cut by the plane `z = sqrt(3) x + h`.
    fn cut(h: f64, over: [f64; 2]) -> Run {
        let x = Vec3::new(0.5, 0.0, 0.75_f64.sqrt());
        let f = Frame::new(Point3::new(0.0, 0.0, h), x.cross(Vec3::Y), x).unwrap();
        let [a, b] = [2.0, 1.0].map(Length::from_mm);
        run(
            Curve::Ellipse(Ellipse::new(f, a, b, scx_num::frame::Sense::Forward).unwrap()),
            over,
        )
    }

    fn ring(r: f64, z: f64, over: [f64; 2]) -> Run {
        let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let r = Length::from_mm(r);
        run(
            Curve::Circle(Circle::new(f, r, scx_num::frame::Sense::Forward).unwrap()),
            over,
        )
    }

    /// The plane moved up by 6: the feet of the old stretch run to 2.9832 and back, and both its
    /// ends' feet lie on one side of its middle's. No point of it has its foot on the new one.
    #[test]
    fn feet_that_turn_back_along_an_ellipse_show_no_overlap() {
        let old = cut(0.0, [0.7, 1.3]);
        let Curve::Ellipse(now) = &cut(6.0, [0.0, 1.0]).curve else {
            unreachable!()
        };
        let feet = [0.7, 1.0, 1.3].map(|t| match now.closest(old.curve.point(t)) {
            scx_curve::Closest::One(f) => f.at,
            _ => f64::NAN,
        });
        for (got, want) in feet.into_iter().zip([2.995_066, 2.983_217, 2.991_145]) {
            assert!((got - want).abs() < 1e-6, "{feet:?}");
        }
        assert!(!overlap_witnessed(&old, &cut(6.0, [2.977, 2.978]), REACH));
        // where its feet do lie it is seen
        assert!(overlap_witnessed(&old, &cut(6.0, [2.9, 3.1]), REACH));
    }

    /// An arc 2^40 turns up runs from -0.00027 to 0.00071: angles there are 0.001 apart, and
    /// every difference from its start rounds to its length. The old feet lie past its end.
    #[test]
    fn an_arc_many_turns_up_is_read_where_it_runs() {
        let t = fmath::powi(2.0, 40) * core::f64::consts::TAU;
        let new = ring(1.0, 1.0, [t, t + 0.000_976_562_5]);
        let past = ring(1.0, 0.0, [0.001_05, 0.001_25]);
        assert!(!overlap_witnessed(&past, &new, REACH));
        assert!(!overlap_witnessed(&new, &past, REACH));
        // a few turns up nothing is lost
        let up = 3.0 * core::f64::consts::TAU;
        let near = ring(1.0, 1.0, [up + 1.0, up + 1.2]);
        assert!(overlap_witnessed(&ring(1.0, 0.0, [0.9, 1.1]), &near, REACH));
        assert!(overlap_witnessed(&near, &ring(1.0, 0.0, [0.9, 1.1]), REACH));
    }

    #[test]
    fn stretches_overlap_only_where_points_of_the_old_one_show_it() {
        // one inside the other, either way round, and a whole turn
        assert!(overlap_witnessed(
            &ring(3.0, 0.0, [0.0, 3.0]),
            &ring(3.0, 1.0, [1.0, 1.2]),
            REACH
        ));
        assert!(overlap_witnessed(
            &ring(3.0, 0.0, [1.0, 1.2]),
            &ring(4.0, 1.0, [0.0, 3.0]),
            REACH
        ));
        let round = core::f64::consts::TAU;
        assert!(overlap_witnessed(
            &ring(3.0, 0.0, [0.0, round]),
            &ring(3.0, 1.0, [6.0, 6.2]),
            REACH
        ));
        // over the start of the turn
        assert!(overlap_witnessed(
            &ring(3.0, 0.0, [6.0, 6.5]),
            &ring(3.0, 1.0, [0.0, 0.1]),
            REACH
        ));
        // end to end, apart, and across from each other
        for over in [[1.0, 2.0], [1.5, 2.0], [0.5 + 3.1, 3.7]] {
            let new = ring(3.0, 1.0, over);
            assert!(
                !overlap_witnessed(&ring(3.0, 0.0, [0.0, 1.0]), &new, REACH),
                "{over:?}"
            );
        }
        // the same stretch, and two pieces of one ellipse, a small move
        assert!(overlap_witnessed(
            &cut(0.0, [0.5, 2.0]),
            &cut(0.0, [0.5, 2.0]),
            REACH
        ));
        assert!(overlap_witnessed(
            &cut(0.0, [0.5, 2.0]),
            &cut(0.1, [1.0, 1.2]),
            REACH
        ));
        assert!(!overlap_witnessed(
            &cut(0.0, [0.5, 2.0]),
            &cut(0.1, [3.8, 4.9]),
            REACH
        ));
    }
}

#[cfg(test)]
mod pf4434 {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::Plane;

    use super::*;

    /// A bilinear net over `u` and `v` with its corners at `z` over the unit square, `z[0]` at
    /// the start of `u` and `z[1]` at its end.
    fn bilinear(u: [f64; 2], v: [f64; 2], z: [f64; 2]) -> NurbsSurface<3> {
        let kv = |[a, b]: [f64; 2]| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let rows = vec![
            [0.0, 0.0, z[0]],
            [0.0, 1.0, z[0]],
            [1.0, 0.0, z[1]],
            [1.0, 1.0, z[1]],
        ];
        NurbsSurface::new(kv(u), kv(v), Net::new(2, 2, rows).unwrap(), None).unwrap()
    }

    fn span(u: [f64; 2], v: [f64; 2]) -> Extent2d {
        Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap()
    }

    /// Beside a far origin (`2^35`, a span of `2^-8`) a step of the parameter within its rounding is a long way over a
    /// short span. Two nets 8e-6 apart at both ends of `u`, on either side of each other, are
    /// 1.2e-5 apart a quarter of a span past one: a rail that runs there is on neither.
    #[test]
    fn a_rail_a_rounding_past_a_far_net_is_measured_in_space() {
        let (h, l) = (34_359_738_368.0, 0.003_906_25);
        let (u, v, res) = ([h, h + l], [0.0, 1.0], Document::default().resolution());
        let to = span(u, [0.0, 2.0]);
        let wall = Surface::from(bilinear(u, v, [0.0; 2]));
        let tilted = bilinear(u, v, [-8e-6, 8e-6]).ruled_around(to).unwrap();
        let (at, support) = (span(u, v), Surface::from(tilted));
        let on = |rail, at| on_support((&wall, at, false), &support, rail, res);
        assert!(on(span(u, [0.2; 2]), at));
        assert!(!on(span([h, h + 1.25 * l], [0.2; 2]), at));
        // and so for the wall's own region
        assert!(!on(span(u, [0.2; 2]), span([h, h + 1.25 * l], v)));
    }

    /// A support that is a net over the wall's own box is the wall where the wall was read on its net
    /// and the two are within the zone, 1e-5: 9e-6 apart they are one, 1.1e-5 apart they are not.
    /// A wall no read made is not taken for it at either.
    #[test]
    fn a_support_over_the_same_box_is_a_read_wall_within_the_zone() {
        let (u, res) = ([0.0, 1.0], Document::default().resolution());
        let (wall, all) = (Surface::from(bilinear(u, u, [0.0; 2])), span(u, u));
        for (off, one) in [(9e-6, true), (1.1e-5, false)] {
            let support = Surface::from(bilinear(u, u, [off; 2]));
            assert_eq!(
                on_support((&wall, all, true), &support, all, res),
                one,
                "{off}"
            );
            assert!(
                !on_support((&wall, all, false), &support, all, res),
                "{off}"
            );
        }
    }

    /// A wall whose uses run on past its net's open end, as far as a body's check allows (a use
    /// reaches as far as its bound), is read there: over its box, which is cut to the net's
    /// knots, it is flat within the zone, and the net continued over its short last span is not.
    #[test]
    fn a_wall_run_on_past_its_net_is_flat_only_where_it_runs() {
        let doc = Document::default();
        let mut cx = scx_brep::op::PlainCx::new();
        let sides = [Length::from_mm(1.0); 3];
        let block = scx_make::block(&Frame::WORLD, sides, &mut cx.cx(&doc)).unwrap();
        let block = scx_bodyq::nurbs_twin(&block.body, &[]).unwrap().body;
        let top = (block.faces())
            .find(|f| (f.uses()).all(|u| u.edge().start().point().z > 0.5))
            .unwrap();
        let (id, whole) = (top.id(), top.uv_box().unwrap());
        let (u, v) = (whole.x_interval(), whole.y_interval());
        // the same map of the parameters, the net's last span 8e-6 long and its end 4e-6 short
        let (joint, cut) = (u.max() - 1.2e-5, u.max() - 4e-6);
        for (tilt, flat) in [(0.0, true), (5e-6, false)] {
            let at = |u: f64, v: f64, z: f64| {
                let p = top.surface().point(Point2::new(u, v));
                [p.x, p.y, p.z + z]
            };
            let ku = KnotVector::new(1, vec![u.min(), u.min(), joint, cut, cut]).unwrap();
            let kv = KnotVector::new(1, vec![v.min(), v.min(), v.max(), v.max()]).unwrap();
            let rows = vec![
                at(u.min(), v.min(), 0.0),
                at(u.min(), v.max(), 0.0),
                at(joint, v.min(), 0.0),
                at(joint, v.max(), 0.0),
                at(cut, v.min(), tilt),
                at(cut, v.max(), tilt),
            ];
            let net = Net::new(3, 2, rows).unwrap();
            let short = NurbsSurface::new(ku, kv, net, None);
            let mut draft = block.edit();
            draft.face_mut(id).unwrap().surface = Surface::from(short.unwrap());
            let body = draft.finish(&doc).unwrap().0;
            let g = body.face(id).unwrap();
            let ran = ran_over(g, &mut |_| Ok(())).unwrap().unwrap();
            assert!(g.uv_box().unwrap().x_max() <= cut, "the box is cut");
            assert!(ran.x_max() >= u.max(), "the uses run on");
            // 4e-6 under the edges: the net is 9e-6 over it at its end, 1.15e-5 at the edge
            let plane = Plane::new(
                Frame::new(Point3::new(0.0, 0.0, 1.0 - 4e-6), Vec3::Z, Vec3::X).unwrap(),
            );
            let (p, res) = (Surface::Plane(plane), body.resolution());
            let on = |at| on_support((g.surface(), at, false), &p, whole, res);
            assert!(on(g.uv_box().unwrap()));
            assert_eq!(on(ran), flat, "tilt {tilt}");
        }
    }
}

#[cfg(test)]
mod pf8767 {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::math::Affine;
    use scx_num::vector3d::Point3;
    use scx_nurbs_surface::ParamAxis;

    use super::*;

    /// A rolled round of `r` between a cone and the plane through its axis, as made.
    fn rolled(r: f64) -> Surface {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let whole = scx_make::cone(&at(0.0, 0.0, 10.0), [mm(5.0), mm(15.0)], mm(20.0), cx);
        let half = scx_make::block(&at(-40.0, -40.0, -5.0), [80.0, 40.0, 60.0].map(mm), cx);
        let (whole, half) = (whole.unwrap().body, half.unwrap().body);
        let b = boolean(&whole, &half, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let mid = Point3::new(10.0, 0.0, 20.0);
        let edge = b.edges().find(|e| {
            let [p, q] = [e.start().point(), e.end().point()];
            (p + (q - p) * 0.5).distance(mid) < 1e-6
        });
        let ask = BlendAsk {
            edges: vec![edge.unwrap().id()],
            size: AskSize::Radius(mm(r)),
            section: Section::Circle,
        };
        let done = scx_blend::blend(&b, &[ask], cx).unwrap().done.body;
        let mut round = done
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Procedural(_)));
        round.next().unwrap().surface().clone()
    }

    fn radius(s: &Surface, along: f64) -> Option<f64> {
        let Surface::Procedural(p) = s else {
            panic!("another kind")
        };
        let Definition::Blend(b) = p.definition() else {
            panic!("another kind")
        };
        Left::of_round(s, b, along)?.radius(0.0)
    }

    /// The radius a round has after an offset goes by the face's own normal where it stands: the
    /// same step grows it on one side of the face and shrinks it on the other, whichever way its
    /// parameters run, scaled and mirrored. A map that is not the same all ways gives none,
    /// however little it is off.
    #[test]
    fn a_placed_rounds_radius_goes_by_the_normal_it_shows() {
        let made = rolled(1.0);
        let axes = |x: f64, y: f64, z: f64| {
            Affine::from_axes(Vec3::X * x, Vec3::Y * y, Vec3::Z * z, Point3::ORIGIN)
        };
        for k in [1.0, 4.0, -4.0] {
            let s = made.transformed(&axes(k, k, k)).unwrap().0;
            let r = k.abs();
            let run = [
                s.clone(),
                s.reversed(ParamAxis::U).0,
                s.reversed(ParamAxis::V).0,
            ];
            let grown = run.map(|s| {
                assert_eq!(radius(&s, 0.0), Some(r), "{k}");
                let (out, back) = (radius(&s, 0.5).unwrap(), radius(&s, -0.5).unwrap());
                assert_eq!((out - r).abs(), 0.5, "{k}");
                assert_eq!(out + back, 2.0 * r, "{k}");
                out > r
            });
            let [as_it_stands, u_back, v_back] = grown;
            assert!(as_it_stands != u_back && as_it_stands != v_back, "{k}");
        }
        for off in [
            axes(4.0, 4.0, 5.0),
            axes(0.5, 0.5 + 1.0 / 4_294_967_296.0, 0.5),
        ] {
            let s = made.transformed(&off).unwrap().0;
            assert_eq!(radius(&s, 0.5), None);
        }
    }

    /// What a wall leaves of a placed round's radius is read with no rounding of its own (1281Q
    /// on row PF8767): the scale is the length the map states, not a mean of three alike, and
    /// the part of the product its rounding drops is kept. By either rounding the round below
    /// was read as used up, and at `2^36` times its size what is left is over the resolution.
    #[test]
    fn a_hair_left_of_a_placed_round_is_not_nothing() {
        let left = |r: f64, k: f64, by: f64| {
            let map = Affine::from_axes(Vec3::X * k, Vec3::Y * k, Vec3::Z * k, Point3::ORIGIN);
            let s = rolled(r).transformed(&map).unwrap().0;
            let [a, b] = [by, -by].map(|along| radius(&s, along).unwrap());
            a.min(b)
        };
        // the mean of three lengths 1.4 is one unit of the last place under it
        let mean = (1.4 + 1.4 + 1.4) / 3.0;
        assert!(mean < 1.4);
        assert_eq!(left(1.0, 1.4, mean), 1.4 - mean);
        assert_eq!(left(1.0, 1.4, 1.4), 0.0);
        // 1.25 times the double nearest 1.1 is 2^-53 over 1.375, which it rounds to
        assert_eq!(left(1.1, 1.25, 1.375), f64::EPSILON / 2.0);
    }
}

#[cfg(test)]
mod pf9762 {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;

    use super::*;

    /// The block from `at` of `size`.
    fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
        let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        let doc = Document::default();
        scx_make::block(&f, size.map(Length::from_mm), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// `body` with the edges through `at` (their middles and radii) rounded.
    fn rounded(body: &Brep, at: &[([f64; 3], f64)]) -> Brep {
        let edge = |[x, y, z]: [f64; 3]| {
            let on = |e: &scx_brep::Edge<'_>| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - Point3::new(x, y, z)).length() < 1e-9
                }
                EdgeShape::Collapsed => false,
            };
            body.edges().find(on).unwrap().id()
        };
        let asks: Vec<BlendAsk> = at
            .iter()
            .map(|&(q, r)| BlendAsk {
                edges: vec![edge(q)],
                size: AskSize::Radius(Length::from_mm(r)),
                section: Section::Circle,
            })
            .collect();
        let doc = Document::default();
        let done = scx_blend::blend(body, &asks, &mut PlainCx::new().cx(&doc));
        done.unwrap().done.body
    }

    /// `f` with a context whose stop is `stop`.
    fn with_stop<R>(stop: &Stop, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
        let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace))
    }

    /// Whether a face is a round to the resolution is read on the caller's balance: what the read takes
    /// is enough. On any less the budget is spent, which doesn't say that the face is no round, and
    /// neither does a stop.
    #[test]
    fn a_rail_left_unread_for_want_of_budget_is_no_answer() {
        let body = rounded(
            &block([0.0; 3], [40.0, 30.0, 20.0]),
            &[([20.0, 0.0, 20.0], 3.0)],
        );
        let round = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let rails = round
            .uses()
            .filter(|u| rules(round.surface(), u.edge().shape()));
        let across: BTreeSet<FaceId> = rails
            .flat_map(|u| u.edge().fins().map(|n| n.face))
            .filter(|&f| f != round.id())
            .collect();
        let read = |grant: u64, stop: &Stop| {
            let mut balance = Budget::new(grant);
            let r = Length::from_mm(3.0);
            let made = with_stop(stop, |cx| {
                let made = nearly_round(&body, round.id(), r, &across, &mut balance, cx);
                // what it took is noted, for the budget of whoever asks
                assert_eq!(cx.scratch.charged(), balance.used());
                made
            });
            (made, balance.used())
        };
        let go = Stop::new();
        let (made, cost) = read(u64::MAX, &go);
        assert_eq!(made, Ok(true));
        assert_eq!(read(cost, &go), (Ok(true), cost));
        for grant in 0..cost {
            let short = read(grant, &go).0;
            assert_eq!(short, Err(OffsetError::Exhausted), "{grant} of {cost}");
        }
        let halt = Stop::new();
        halt.set();
        let halted = read(cost, &halt).0.map_err(|e| e.kind());
        assert_eq!(halted, Err(ErrorKind::Cancelled));
    }

    /// The flat and the square ends of a round are read on the caller's budget and noted: what the read takes
    /// is enough, and on any less, or at a stop, no end is said to be none.
    #[test]
    fn the_ends_of_a_round_are_read_on_the_callers_budget() {
        // the part goes on past the end of its front's upper edge, and the round stops square there
        let whole = block([-20.0, -5.0, 0.0], [60.0, 35.0, 20.0]);
        let doc = Document::default();
        let off = |b: &Brep, tool: &Brep| {
            let made = boolean(b, tool, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc));
            made.unwrap().body
        };
        let sharp = off(&whole, &block([0.0, -6.0, -1.0], [41.0, 6.0, 22.0]));
        // the side runs on from the front at a slant
        let (at, along) = (Point3::new(0.0, 0.0, -1.0), Vec3::new(-10.0, -1.0, 0.0));
        let at = Frame::new(at, Vec3::Z, along).unwrap();
        let size = [30.0, 20.0, 22.0].map(Length::from_mm);
        let side = scx_make::block(&at, size, &mut PlainCx::new().cx(&doc));
        let sharp = off(&sharp, &side.unwrap().body);
        let edge = sharp.edges().find(|e| {
            let mid = e.middle().unwrap();
            (mid - Point3::new(20.0, 0.0, 20.0)).length() < 1e-9
        });
        let ask = BlendAsk {
            edges: vec![edge.unwrap().id()],
            size: AskSize::Radius(Length::from_mm(3.0)),
            section: Section::Circle,
        };
        let options = scx_blend::BlendOptions {
            ends: scx_blend::EndStyle::Square,
            ..scx_blend::BlendOptions::default()
        };
        let made = scx_blend::blend_with(&sharp, &[ask], &options, &mut PlainCx::new().cx(&doc));
        let body = made.unwrap().done.body;
        let round = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let rails = round
            .uses()
            .filter(|u| rules(round.surface(), u.edge().shape()));
        let supports: Vec<FaceId> = rails
            .flat_map(|u| u.edge().fins().map(|n| n.face))
            .filter(|&f| f != round.id())
            .collect();
        let c = Carried {
            face: round.id(),
            supports: supports.try_into().unwrap(),
            size: AskSize::Radius(Length::from_mm(3.0)),
            section: Section::Circle,
            route: Route::Reblend,
            linked: false,
            picked: false,
            stretches: None,
        };
        let (go, halt) = (Stop::new(), Stop::new());
        halt.set();
        for (square, count) in [(false, 0), (true, 1)] {
            let read = |grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let made = with_stop(stop, |cx| {
                    let made = if square {
                        flat_end::square(&body, &c, &mut budget, cx).map(|e| e.len())
                    } else {
                        flat_end::of(&body, &c, &mut budget, cx).map(|e| e.len())
                    };
                    assert_eq!(cx.scratch.charged(), budget.used());
                    made
                });
                (made, budget.used())
            };
            let (made, cost) = read(u64::MAX, &go);
            assert_eq!(made, Ok(count));
            assert!(cost > 0, "square {square}");
            assert_eq!(read(cost, &go), (Ok(count), cost));
            for grant in 0..cost {
                let short = read(grant, &go).0;
                assert_eq!(short, Err(OffsetError::Exhausted), "{grant} of {cost}");
            }
            assert_eq!(read(cost, &halt).0, Err(OffsetError::Stopped));
        }
    }

    /// An opening held as a net is read for its plane once, however many rounds roll on it, and from
    /// the one balance: that is enough at exactly what the read takes, on any less it runs out with
    /// what it charged told, and a stop ends it before a unit is paid.
    #[test]
    fn a_flat_opening_is_read_once_on_the_balance() {
        let body = block([0.0; 3], [40.0, 30.0, 20.0]);
        let top = body
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().z > 19.0))
            .unwrap();
        let g = top.id();
        let net = top.surface().to_nurbs(&top.uv_box().unwrap()).unwrap();
        let (doc, mut free) = (Document::default(), Budget::unlimited());
        let mut draft = body.edit();
        draft.face_mut(g).unwrap().surface = Surface::Nurbs(Arc::new(net));
        draft
            .write_pcurves_fitting(
                g,
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut free,
                &Stop::new(),
            )
            .unwrap();
        let body = draft.finish(&doc).unwrap().0;
        let on = |limit: u64, stopped: bool| {
            let (stop, mut balance) = (Stop::new(), Budget::new(limit));
            if stopped {
                stop.set();
            }
            let mut flats = BTreeMap::new();
            let made = with_stop(&stop, |cx| {
                let first = flat_opening(&body, g, &mut flats, &mut balance, cx)?;
                let once = balance.used();
                let second = flat_opening(&body, g, &mut flats, &mut balance, cx)?;
                assert_eq!((second, balance.used()), (first, once));
                Ok::<_, OffsetError>(first)
            });
            (made, balance.used())
        };
        let (made, all) = on(u64::MAX, false);
        assert_eq!(made, Ok(true));
        assert!(all > 4);
        assert_eq!(on(all, false), (Ok(true), all));
        for short in 0..all {
            assert_eq!(on(short, false).0, Err(OffsetError::Exhausted), "{short}");
        }
        assert_eq!(on(all, true), (Err(OffsetError::Stopped), 0));
    }

    /// Two balls at the ends of one round, each with two rounds of its own: each ball is found
    /// again on the body as it stands. The end is a veto alone: where the shared round's ends are
    /// read the other way round neither ball is named, where they are not read the balls' own
    /// rounds still tell them apart, and with the shared round alone an end that is read decides
    /// between the two balls and one that is not leaves both unnamed. (The delete refuses all five
    /// rounds, `NeighbourCount`, so no whole move reaches this.)
    #[test]
    fn a_ball_is_told_from_the_one_at_its_rounds_other_end() {
        let body = rounded(
            &block([0.0; 3], [40.0, 30.0, 20.0]),
            &[
                ([20.0, 0.0, 20.0], 3.0),
                ([40.0, 15.0, 20.0], 3.0),
                ([40.0, 0.0, 10.0], 3.0),
                ([0.0, 15.0, 20.0], 3.0),
                ([0.0, 0.0, 10.0], 3.0),
            ],
        );
        let of = |is: fn(&Surface) -> bool| -> Vec<FaceId> {
            let on = body.faces().filter(|f| is(f.surface()));
            on.map(scx_brep::Face::id).collect()
        };
        let balls = of(|s| matches!(s, Surface::Sphere(_)));
        let rounds = of(|s| matches!(s, Surface::Cylinder(_)));
        assert_eq!((balls.len(), rounds.len()), (2, 5));
        let by = |f: &FaceId| (*f, Length::from_mm(1.0));
        let asks: Vec<_> = rounds.iter().chain(&balls).map(by).collect();
        let carried = with_stop(&Stop::new(), |cx| {
            let with = (Picks::Read, &BTreeSet::new());
            found(&body, &OwnSurfaces::new(), &asks, Moves::Offset, with, cx)
        })
        .unwrap();
        assert_eq!(carried.len(), 7);
        let shared = |c: &Carried| {
            let mut at = balls.iter();
            at.all(|&b| {
                rounds_at(&body, b, std::slice::from_ref(c))
                    .next()
                    .is_some()
            })
        };
        let [s0, s1] = carried.iter().find(|c| shared(c)).unwrap().supports;
        let new: Vec<(FaceId, Vec<FaceId>)> = balls.iter().map(|&b| (b, Vec::new())).collect();
        let again = |carried: &[Carried], now: &dyn Fn(FaceId) -> Vec<FaceId>| {
            let made: Vec<(FaceId, &Carried)> = carried
                .iter()
                .filter(|c| rounds.contains(&c.face))
                .map(|c| (c.face, c))
                .collect();
            balls_again((&body, &body), carried, &new, &made, now)
                .into_iter()
                .map(|(g, c)| (c.face, g))
                .collect::<BTreeMap<_, _>>()
        };
        let own: BTreeMap<FaceId, FaceId> = balls.iter().map(|&b| (b, b)).collect();
        let none = BTreeMap::new();
        let (same, unread) = (|f| vec![f], |_| Vec::new());
        let turned = |f| {
            vec![if f == s0 {
                s1
            } else if f == s1 {
                s0
            } else {
                f
            }]
        };
        assert_eq!(again(&carried, &same), own);
        assert_eq!(again(&carried, &turned), none);
        assert_eq!(again(&carried, &unread), own);
        let alone: Vec<Carried> = carried
            .iter()
            .filter(|c| balls.contains(&c.face) || shared(c))
            .cloned()
            .collect();
        assert_eq!(alone.len(), 3);
        assert_eq!(again(&alone, &same), own);
        assert_eq!(again(&alone, &unread), none);
    }

    /// A read of a round that was stopped is passed up, by a pick and by the read of the rounds
    /// behind a carried one: neither takes the round for a face that is none. A sheet 2 thick,
    /// bent, its inside round 2 and the outside one 4: the inner wall moved 1.5 into the sheet
    /// takes the sharp corner past the outside round.
    #[test]
    fn a_stopped_read_is_no_answer() {
        let doc = Document::default();
        let cx = &mut PlainCx::new();
        let sheet = boolean(
            &block([0.0; 3], [20.0, 30.0, 20.0]),
            &block([2.0, -1.0, 2.0], [19.0, 32.0, 19.0]),
            BooleanOp::Subtract,
            &mut cx.cx(&doc),
        )
        .unwrap()
        .body;
        let body = rounded(&sheet, &[([2.0, 15.0, 2.0], 2.0), ([0.0, 15.0, 0.0], 4.0)]);
        let round = |r: f64| {
            let is = |s: &Surface| matches!(s, Surface::Cylinder(c) if c.radius().mm() == r);
            body.faces().find(|f| is(f.surface())).unwrap().id()
        };
        let wall = body
            .faces()
            .find(|f| {
                let b = f.bounding_box().unwrap();
                matches!(f.surface(), Surface::Plane(_))
                    && (b.min().x - 2.0).abs() < 1e-3
                    && (b.max().x - 2.0).abs() < 1e-3
            })
            .unwrap()
            .id();
        let (stop, stopped) = (Stop::new(), Stop::new());
        stopped.set();
        let asks = [(wall, Length::from_mm(-1.5))];
        let asked: BTreeMap<FaceId, Length> = asks.into_iter().collect();
        let open = BTreeSet::new();
        let carried = with_stop(&stop, |cx| {
            let with = (Picks::Read, &open);
            found(&body, &OwnSurfaces::new(), &asks, Moves::Offset, with, cx)
        })
        .unwrap();
        let behind = |stop: &Stop| {
            with_stop(stop, |cx| {
                behind::passed(&body, &carried, &asked, &open, cx)
            })
        };
        let faces = |c: Vec<Carried>| c.iter().map(|c| c.face).collect::<Vec<_>>();
        assert_eq!(faces(behind(&stop).unwrap()), [round(4.0)]);
        assert_eq!(behind(&stopped).unwrap_err().kind(), ErrorKind::Cancelled);

        let alone = BTreeMap::from([(round(4.0), Length::from_mm(1.0))]);
        let pick = |stop: &Stop| {
            with_stop(stop, |cx| {
                let own = OwnSurfaces::new();
                let mut balance = cx.budget();
                picked(
                    &body,
                    &own,
                    round(4.0),
                    &alone,
                    &mut Links::default(),
                    &mut balance,
                    cx,
                )
            })
        };
        assert!(pick(&stop).unwrap().is_some());
        assert_eq!(pick(&stopped).unwrap_err().kind(), ErrorKind::Cancelled);
    }

    /// The faces of `b` that are balls, by the x of their centres, each with its rounds.
    fn corners(b: &Brep) -> Vec<(FaceId, Vec<FaceId>)> {
        let mut found: Vec<(f64, FaceId)> = b
            .faces()
            .filter_map(|f| match f.surface() {
                Surface::Sphere(s) => Some((s.frame().origin().x, f.id())),
                _ => None,
            })
            .collect();
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        let rounds = |ball: FaceId| {
            let uses = b.face(ball).unwrap().uses();
            let at: BTreeSet<FaceId> = uses
                .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
                .filter(|&f| f != ball)
                .collect();
            at.into_iter().collect::<Vec<_>>()
        };
        found.into_iter().map(|(_, f)| (f, rounds(f))).collect()
    }

    /// The radius each blend of `b` is made again at with the faces `asks` moved.
    fn planned(
        b: &Brep,
        asks: &[(FaceId, f64)],
    ) -> Result<BTreeMap<FaceId, Option<f64>>, OffsetError> {
        let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, Length::from_mm(d))).collect();
        let carried = with_stop(&Stop::new(), |cx| {
            let with = (Picks::Read, &BTreeSet::new());
            found(b, &OwnSurfaces::new(), &asks, Moves::Offset, with, cx)
        })?;
        let made = |c: &Carried| (c.face, made_at(c).map(Length::mm));
        Ok(carried.iter().map(made).collect())
    }

    /// Two corners with nothing in common, one moved by 1, the other by a hair less, the last of
    /// its rounds half way between: each is settled by its own ball, whichever comes first (review
    /// 1339U: the ball at 1 took the round half way when it came first, and the other was refused).
    #[test]
    fn a_picked_ball_leaves_the_rounds_of_another_corner() {
        let body = rounded(
            &block([0.0; 3], [40.0, 30.0, 20.0]),
            &[
                ([20.0, 0.0, 20.0], 3.0),
                ([40.0, 15.0, 20.0], 3.0),
                ([40.0, 0.0, 10.0], 3.0),
                ([20.0, 30.0, 0.0], 3.0),
                ([0.0, 15.0, 0.0], 3.0),
                ([0.0, 30.0, 10.0], 3.0),
            ],
        );
        let two = corners(&body);
        assert_eq!(two.len(), 2);
        let (hair, half) = (1.0 - 6e-14, 1.0 - 3e-14);
        let grain = ONE_SIZE * 3.0;
        assert!((3.0 - half) - 2.0 < grain && (3.0 - hair) - (3.0 - half) < grain);
        assert!((3.0 - hair) - 2.0 > grain);
        for (a, b) in [(&two[0], &two[1]), (&two[1], &two[0])] {
            let mut asks: Vec<(FaceId, f64)> = vec![(a.0, 1.0), (b.0, hair)];
            asks.extend(a.1.iter().map(|&f| (f, 1.0)));
            asks.extend(b.1.iter().zip([hair, hair, half]).map(|(&f, d)| (f, d)));
            let made = planned(&body, &asks).unwrap();
            assert!(a.1.iter().all(|f| made[f] == Some(2.0)), "{made:?}");
            assert!(b.1.iter().all(|f| made[f] == Some(3.0 - hair)), "{made:?}");
        }
    }

    /// Two balls at the ends of one round are settled together: alike but for rounding, all five
    /// rounds go back at one radius; further apart than that, the round between them can't be both,
    /// and the move is refused, though it is within the rounding of each.
    #[test]
    fn two_picked_balls_on_one_round_go_by_one_size() {
        let body = rounded(
            &block([0.0; 3], [40.0, 30.0, 20.0]),
            &[
                ([20.0, 0.0, 20.0], 3.0),
                ([40.0, 15.0, 20.0], 3.0),
                ([40.0, 0.0, 10.0], 3.0),
                ([0.0, 15.0, 20.0], 3.0),
                ([0.0, 0.0, 10.0], 3.0),
            ],
        );
        let two = corners(&body);
        let shared = *two[0].1.iter().find(|f| two[1].1.contains(f)).unwrap();
        let sum = 3.3 - 2.2;
        for (a, b) in [(&two[0], &two[1]), (&two[1], &two[0])] {
            let asks = |by_a: f64, by_b: f64, between: f64| {
                let of = |c: &(FaceId, Vec<FaceId>), d: f64| {
                    let own = c.1.iter().copied().filter(|&f| f != shared);
                    own.chain([c.0]).map(|f| (f, d)).collect::<Vec<_>>()
                };
                [of(a, by_a), of(b, by_b), vec![(shared, between)]].concat()
            };
            let made = planned(&body, &asks(1.1, sum, 1.1)).unwrap();
            let rounds: Vec<f64> = a.1.iter().chain(&b.1).map(|f| made[f].unwrap()).collect();
            // (the lesser of the two, whichever ball has it)
            assert_eq!(rounds, [(3.0 - sum).min(3.0 - 1.1); 6]);
            let got = planned(&body, &asks(1.0, 1.0 - 6e-14, 1.0 - 3e-14));
            let ball = |f: FaceId| Err(unsupported(f, BlendWhy::Ball));
            assert_eq!(got, ball(b.0));
        }
    }

    /// A round mitred to one of the corner's, at the very radius of it, is made again at that
    /// radius still where the ball's differs by a rounding. A pair elsewhere on the body, as near
    /// the ball's radius, keeps its own.
    #[test]
    fn a_mitre_of_the_balls_round_stays_a_mitre_of_one_size() {
        let body = rounded(
            &block([0.0; 3], [40.0, 30.0, 20.0]),
            &[
                ([20.0, 0.0, 20.0], 3.0),
                ([40.0, 15.0, 20.0], 3.0),
                ([40.0, 0.0, 10.0], 3.0),
                ([20.0, 30.0, 20.0], 3.0),
                ([20.0, 30.0, 0.0], 3.0),
                ([0.0, 15.0, 0.0], 3.0),
            ],
        );
        let one = corners(&body);
        let (sum, ball) = (3.3 - 2.2, one[0].0);
        let low = |f: &scx_brep::Face<'_>| f.bounding_box().unwrap().max().z < 4.0;
        let mut asks = vec![(ball, sum)];
        let rounds = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
        asks.extend(rounds.map(|f| (f.id(), 1.1)));
        let made = planned(&body, &asks).unwrap();
        assert_ne!(3.0 - sum, 3.0 - 1.1);
        for (f, _) in asks.iter().filter(|a| a.0 != ball) {
            let want = if low(&body.face(*f).unwrap()) {
                1.1
            } else {
                sum
            };
            assert_eq!(made[f], Some(3.0 - want), "{f:?}");
        }
        assert_eq!(asks.len(), 7);
    }

    /// The rounds at a ball nobody picked, at the very radius of the picked ball's round that ends
    /// on it, go along with that round where the picked ball's radius differs by a rounding.
    #[test]
    fn a_ball_nobody_picked_hands_the_size_on() {
        let body = rounded(
            &block([0.0; 3], [40.0, 30.0, 20.0]),
            &[
                ([20.0, 0.0, 20.0], 3.0),
                ([40.0, 15.0, 20.0], 3.0),
                ([40.0, 0.0, 10.0], 3.0),
                ([0.0, 15.0, 20.0], 3.0),
                ([0.0, 0.0, 10.0], 3.0),
            ],
        );
        let (two, sum) = (corners(&body), 3.3 - 2.2);
        for ball in [two[0].0, two[1].0] {
            let mut asks = vec![(ball, sum)];
            let rounds: BTreeSet<FaceId> = two.iter().flat_map(|c| c.1.clone()).collect();
            asks.extend(rounds.iter().map(|&f| (f, 1.1)));
            let made = planned(&body, &asks).unwrap();
            assert_eq!(rounds.len(), 5);
            assert!(
                rounds.iter().all(|f| made[f] == Some(3.0 - sum)),
                "{made:?}"
            );
        }
    }

    /// The corner of a block with its ball picked by `3.3 - 2.2` and its rounds planned for 1.1, one
    /// of them in `n` pieces between the same two faces (the pieces but the first have no face of
    /// their own here: what is read is the lists), and the settling of it, each step given to `pay`.
    fn split_round(
        n: u32,
        pay: &mut dyn FnMut() -> Result<(), OffsetError>,
    ) -> Result<Vec<Option<f64>>, OffsetError> {
        let body = rounded(
            &block([0.0; 3], [40.0, 30.0, 20.0]),
            &[
                ([20.0, 0.0, 20.0], 3.0),
                ([40.0, 15.0, 20.0], 3.0),
                ([40.0, 0.0, 10.0], 3.0),
            ],
        );
        let (ball, rounds) = corners(&body).remove(0);
        let asked = |by: f64| -> BTreeMap<FaceId, Length> {
            let own = (ball, Length::from_mm(by));
            let rounds = rounds.iter().map(|&f| (f, Length::from_mm(1.1)));
            rounds.chain([own]).collect()
        };
        let asks: Vec<_> = asked(1.1).into_iter().collect();
        let mut carried = with_stop(&Stop::new(), |cx| {
            let with = (Picks::Read, &BTreeSet::new());
            found(&body, &OwnSurfaces::new(), &asks, Moves::Offset, with, cx)
        })
        .unwrap();
        assert_eq!(carried.len(), 4);
        let round = carried.iter().find(|c| c.face != ball).unwrap().clone();
        carried.extend((1..n).map(|k| Carried {
            face: FaceId::from_raw(10_000 + k),
            ..round.clone()
        }));
        balls_go_along(&body, &asked(3.3 - 2.2), &mut carried, None, pay)?;
        let made = carried.iter().filter(|c| c.face != ball);
        Ok(made.map(|c| made_at(c).map(Length::mm)).collect())
    }

    /// A round in many pieces is settled in work that grows with their number, not its square
    /// (review 1347N: 16, 64, 256 and 2,048 pieces took 258 to 4,194,306 looks at a list), and every
    /// piece goes along.
    #[test]
    fn a_split_round_is_settled_in_linear_work() {
        let work = |n: u32| {
            let mut steps = 0_u32;
            let made = split_round(n, &mut || {
                steps += 1;
                Ok(())
            });
            let want = vec![Some(3.0 - (3.3 - 2.2)); n as usize + 2];
            assert_eq!(made, Ok(want), "{n}");
            steps
        };
        let least = work(16);
        for n in [64, 256, 2048] {
            assert_eq!(work(n) - least, 3 * (n - 16), "{n}");
        }
    }

    /// The settling runs on the very work it takes, says it ran out on any less, and stops at any
    /// step the caller stops it at.
    #[test]
    fn the_settling_of_balls_keeps_to_its_balance_and_stops() {
        let on = |limit: u64, stop_at: Option<u64>| {
            let (mut balance, stop) = (Budget::new(limit), Stop::new());
            let made = split_round(4, &mut || {
                if stop_at == Some(balance.used()) {
                    stop.set();
                }
                feet::pay((&mut balance, &stop))
            });
            (made.map(|m| m.len()), balance.used())
        };
        let (made, all) = on(u64::MAX, None);
        assert_eq!(made, Ok(6));
        assert_eq!(on(all, None), (Ok(6), all));
        for short in 0..all {
            assert_eq!(on(short, None).0, Err(OffsetError::Exhausted), "{short}");
            assert_eq!(on(all, Some(short)), (Err(OffsetError::Stopped), short));
        }
    }

    /// A round's sides are counted before a normal is read: with three, or one, the answer is no
    /// on a context that is stopped, where a read of two is not.
    #[test]
    fn sides_are_counted_before_their_normals_are_read() {
        let body = rounded(
            &block([0.0; 3], [40.0, 30.0, 20.0]),
            &[([40.0, 0.0, 10.0], 3.0)],
        );
        let is = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        let round = body.faces().find(is).unwrap();
        let (stop, stopped) = (Stop::new(), Stop::new());
        stopped.set();
        let along = with_stop(&stop, |cx| faces_along(&body, round, &mut cx.budget(), cx)).unwrap();
        assert_eq!(along.len(), 2);
        let edge = |along: &BTreeSet<FaceId>, stop: &Stop| {
            with_stop(stop, |cx| rounds_an_edge(&body, round.id(), along, cx))
        };
        assert_eq!(edge(&along, &stop), Ok(true));
        assert_eq!(edge(&along, &stopped), Err(OffsetError::Stopped));
        let mut other = along.clone();
        other.insert(FaceId::from_raw(10_000));
        assert_eq!(edge(&other, &stopped), Ok(false));
        let one = along.iter().take(1).copied().collect();
        assert_eq!(edge(&one, &stopped), Ok(false));
        let read = with_stop(&stopped, |cx| {
            faces_along(&body, round, &mut cx.budget(), cx)
        });
        assert_eq!(read, Err(OffsetError::Stopped));
    }

    /// The rails of a round that a relief cuts, each proved tangent or not, are paid for from one budget:
    /// on the very work it takes it finds the two faces, on any less it says so. Its rail on the top is
    /// in many pieces, and the relief's wall lies past them.
    #[test]
    fn the_rails_of_a_cut_round_are_proved_on_one_budget() {
        let body = rounded(
            &block([0.0; 3], [40.0, 30.0, 20.0]),
            &[([20.0, 0.0, 20.0], 3.0)],
        );
        let doc = Document::default();
        let relief = block([36.0, 3.0, 15.0], [2.0, 10.0, 10.0]);
        let mut cx = PlainCx::new();
        let body = boolean(&body, &relief, BooleanOp::Subtract, &mut cx.cx(&doc))
            .unwrap()
            .body;
        let is = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        let round = body.faces().find(is).unwrap().id();
        let flat = |axis: Vec3, at: f64| {
            let on = |p: Point3| ((p - Point3::ORIGIN).dot(axis) - at).abs() < 1e-9;
            let all = |f: &scx_brep::Face<'_>| f.uses().all(|u| on(u.start().point()));
            body.faces().find(all).unwrap().id()
        };
        let (top, front) = (flat(Vec3::Z, 20.0), flat(Vec3::Y, 0.0));
        let long = |e: &scx_brep::Edge<'_>| {
            let on = |f| e.fins().any(|n| n.face == f);
            on(round) && on(top) && e.start().point().x.min(e.end().point().x) < 1.0
        };
        let rail = body.edges().find(long).unwrap();
        let EdgeShape::Curve { interval, .. } = rail.shape() else {
            panic!("a rail is a line");
        };
        let (rail, from, to) = (rail.id(), interval.min(), interval.max());
        let mut least = 0;
        for n in [2_u32, 200] {
            let mut draft = body.edit();
            for k in (1..n).rev() {
                let at = from + (to - from) * f64::from(k) / f64::from(n);
                draft.split_edge(rail, at).unwrap();
            }
            let b = draft.finish(&doc).map_err(|e| e.cause).unwrap().0;
            let asked = BTreeMap::from([(top, Length::from_mm(1.0))]);
            let read = |grant: u64, stop: &Stop| {
                let settings = Settings::new().with_budget(grant);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let on = cuts::read(&b, round, Length::from_mm(3.0), &asked, &mut cx);
                (on.map(|on| on.map(BTreeSet::from)), scratch.charged())
            };
            let go = Stop::new();
            let two = Ok(Some(BTreeSet::from([top, front])));
            let (on, work) = read(u64::MAX, &go);
            assert_eq!(on, two, "{n}");
            // a look at each piece for its proof and one for its normal
            assert!(work >= least + 2 * u64::from(n - 2), "{n}: {work}");
            least = work;
            assert_eq!(read(work, &go).0, two, "{n}");
            for grant in [0, 1, u64::from(n), work / 2, work - 1] {
                let short = read(grant, &go).0;
                assert_eq!(short, Err(OffsetError::Exhausted), "{n}: {grant} of {work}");
            }
            let set = Stop::new();
            set.set();
            assert_eq!(read(work, &set).0, Err(OffsetError::Stopped));
        }
    }

    /// The rail normals of a stored round are read where its rails run on it, with no search: a
    /// pick of it is read at every budget, and a stopped one is no answer. The rim of a leaning
    /// hole, rounded 1, whose round has no closed form.
    #[test]
    fn a_stored_round_is_read_without_a_search() {
        let doc = Document::default();
        let lean = Vec3::new(0.2, 0.0, 1.0);
        let f = Frame::new(Point3::new(17.0, 15.0, -5.0), lean, Vec3::Y).unwrap();
        let size = [5.0, 40.0].map(Length::from_mm);
        let pin = scx_make::cylinder(&f, size[0], size[1], &mut PlainCx::new().cx(&doc));
        let holed = boolean(
            &block([0.0; 3], [40.0, 30.0, 20.0]),
            &pin.unwrap().body,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let rim = |e: &scx_brep::Edge<'_>| {
            let b = e.bounding_box().unwrap();
            b.min().z > 19.9 && b.max().x < 39.0 && b.min().x > 1.0
        };
        let ask = BlendAsk {
            edges: holed.edges().filter(rim).map(scx_brep::Edge::id).collect(),
            size: AskSize::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        };
        assert_eq!(ask.edges.len(), 1);
        let body = scx_blend::blend(&holed, &[ask], &mut PlainCx::new().cx(&doc));
        let body = body.unwrap().done.body;
        let round = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Procedural(_)));
        let round = round.unwrap().id();
        let asked = BTreeMap::from([(round, Length::from_mm(0.5))]);
        let pick = |budget: u64, stop: &Stop| {
            let settings = Settings::new().with_budget(budget);
            let mut scratch = Scratch::new();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let own = OwnSurfaces::new();
            let mut balance = cx.budget();
            picked(
                &body,
                &own,
                round,
                &asked,
                &mut Links::default(),
                &mut balance,
                cx,
            )
        };
        assert!(pick(u64::MAX, &Stop::new()).unwrap().is_some());
        let stopped = Stop::new();
        stopped.set();
        assert_eq!(pick(u64::MAX, &stopped).unwrap_err(), OffsetError::Stopped);
        for budget in [0, 1, 1000] {
            assert!(pick(budget, &Stop::new()).unwrap().is_some(), "{budget}");
        }
    }
}

#[cfg(test)]
mod turned_over_tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;

    use super::*;

    /// A block whose rib along a side ends 5 over its underside, the underside moved in by 6, with many
    /// blends on that underside and many faces asked with it. Every blend is on a wall that stays: none is
    /// named, and the blends are listed once, not once for each face asked. The last one on the wall that
    /// turns is found. A grant that ends on the way is spent.
    #[test]
    fn the_blends_of_many_faces_are_listed_once() {
        let doc = Document::default();
        let mut own = PlainCx::new();
        let mut block = |at: [f64; 3], size: [f64; 3]| {
            let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&f, size.map(Length::from_mm), &mut own.cx(&doc))
                .unwrap()
                .body
        };
        let stock = block([0.0; 3], [36.0, 18.0, 12.0]);
        let rib = block([0.0, 18.0, 5.0], [36.0, 6.0, 4.0]);
        let body = boolean(&stock, &rib, BooleanOp::Union, &mut own.cx(&doc))
            .unwrap()
            .body;
        // the one flat face whose corners all lie at `at` along `axis`, and under 5.5
        let flat = |axis: usize, at: f64| {
            let on = |f: &scx_brep::Face<'_>| {
                f.uses().all(|u| {
                    let p = u.start().point().to_array();
                    (p[axis] - at).abs() < 1e-9 && p[2] < 5.5
                })
            };
            body.faces().find(on).unwrap().id()
        };
        let front = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().y < 1e-9);
        let (under, turns) = (flat(2, 0.0), flat(1, 18.0));
        let stays = body.faces().find(front).unwrap().id();
        let blend = |i: u32, wall| Carried {
            face: FaceId::from_raw(1000 + i),
            supports: [under, wall],
            size: AskSize::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
            route: Route::Reblend,
            linked: false,
            picked: false,
            stretches: None,
        };
        let stop = Stop::new();
        let read = |n: u32, last, grant: u64| {
            let mut carried: Vec<Carried> = (0..n).map(|i| blend(i, stays)).collect();
            carried.push(blend(n, last));
            let mut asks: Vec<(FaceId, Length)> = (0..n)
                .map(|i| (FaceId::from_raw(5000 + i), Length::from_mm(1.0)))
                .collect();
            asks.push((under, Length::from_mm(-6.0)));
            let mut budget = Budget::new(grant);
            let meter = &mut scx_local::Meter::new(&mut budget, &stop);
            let made = turned_over(&body, &asks, &carried, meter);
            (budget.used(), made)
        };
        let [once, twice, four] = [50, 100, 200].map(|n| {
            let (used, made) = read(n, stays, u64::MAX);
            made.unwrap();
            used
        });
        assert!(four - twice == 2 * (twice - once), "{once} {twice} {four}");
        assert_eq!(twice - once, 50 * 5);
        for grant in 0..once {
            let (_, made) = read(50, stays, grant);
            let spent = |e: &OffsetError| e.kind() == ErrorKind::Exhausted;
            assert!(made.as_ref().is_err_and(spent), "{grant}: {made:?}");
        }
        let (_, named) = read(50, turns, u64::MAX);
        let mut faces = vec![FaceId::from_raw(1050), turns, under];
        faces.sort_unstable();
        assert!(
            matches!(
                &named,
                Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                    faces: f,
                    cause: Some(crate::TopologyCause::Gap(scx_local::GapCause::FaceCloses { face })),
                })) if *f == faces && *face == turns
            ),
            "{named:?}"
        );
    }
}

#[cfg(test)]
mod filled_mitre_tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;

    use super::*;

    /// The look is paid before it is made, all of it or nothing, and ends as what ended it. With no mitre
    /// to look for it is free.
    #[test]
    fn the_look_for_a_filled_mitre_is_paid_first() {
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let doc = Document::default();
        let b = scx_make::block(
            &f,
            [1.0; 3].map(Length::from_mm),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let face = b.faces().next().unwrap().id();
        let rounds: Vec<_> = b.edges().map(|e| (e.id(), face)).collect();
        let direct = [scx_blend::EdgeTurn::new(
            rounds[0].0,
            scx_blend::TurnChoice::Mitre,
            0,
        )];
        let units = (rounds.len() + direct.len()) as u64;
        let look = |direct: &[scx_blend::EdgeTurn], grant, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let found = filled_mitre(&[], direct, &rounds, &mut budget, stop);
            (found, budget.used())
        };
        let go = Stop::new();
        assert!(matches!(look(&direct, units, &go), (Ok(None), used) if used == units));
        let short = look(&direct, units - 1, &go);
        assert!(matches!(short.0, Err(OffsetError::Exhausted)));
        assert!(matches!(look(&[], 0, &go), (Ok(None), 0)));
        go.set();
        assert!(matches!(
            look(&direct, units, &go),
            (Err(OffsetError::Stopped), 0)
        ));
    }
}
