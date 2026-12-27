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
use scx_curve::Curve;
use scx_local::blend::{FilletChain, Identified, NotAFillet, Recognised, RoundKind};
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, Offsetting};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{Law, Section, Size};
use scx_surface::{BlendSurface, Definition, Surface, one_sweep, same_surface};

use crate::error::{
    BlendWhy, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported,
};
use crate::faces::{offset_surfaces, offsets_by};
use crate::join::{Gated, Offset, extend_resolved, gate_as};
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
    // A round whose flat end goes straight on from an asked face is made again on the plane that
    // face takes it to (row PF9454): it meets the face at that end's corner alone.
    let ending = flat_end::leaning(body, &asked, cx)?;
    near.extend(ending.iter().copied());
    let mut out: Vec<Carried> = Vec::new();
    // The rounds of chains, carried together.
    let mut linked: BTreeSet<FaceId> = BTreeSet::new();
    // Rounds stored as nets and asked themselves, with the rounds they end on (row PF9872).
    if picks == Picks::Read && moves == Moves::Offset {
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
    // A body offset whole: rounds that meet in mitres on a curved wall come off together.
    let mut mitred = if moves == Moves::Offset && picks == Picks::Not {
        mitred::groups(body, own, &asked, cx)?
    } else {
        BTreeMap::new()
    };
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
            && link::end_of_link(body, f)
        {
            continue;
        }
        if picks == Picks::Read
            && let Some(c) = picked(body, own, f, &asked, &mut linked, cx)?
        {
            out.push(c);
            continue;
        }
        match (moves == Moves::Offset)
            .then(|| in_place(body, own, f, &asked, cx))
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
                    let of_end = ending.contains(&f);
                    analytic(
                        body,
                        f,
                        c.radius(),
                        (&asked, moves, &mut linked, of_end),
                        cx,
                    )?
                }
            }
            // An asked torus is offset as itself (its offset is a torus), as before #22859.
            Surface::Torus(t) if !asked.contains_key(&f) => {
                let of_end = ending.contains(&f);
                analytic(body, f, t.minor(), (&asked, moves, &mut linked, of_end), cx)?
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
                    picked: false,
                    stretches: None,
                });
                continue;
            }
            // A NURBS round beside a moved face follows it as the pin's offset follows one
            // (row `PF1448`), and as an analytic one follows a turn, unless geometry promotion
            // is off: a turn then moves the net as the plain face it is (row `PF8350`). One asked
            // itself, or that ends on another, is read by `nets::picked` (row `PF9872`).
            Surface::Nurbs(_)
                if !asked.contains_key(&f) && (moves == Moves::Offset || cx.promotes()) =>
            {
                let read = sampled(body, f, &asked, cx)?;
                if moves == Moves::Turned
                    && let Some((supports, ..)) = &read
                    && ends_on_a_blend(body, f, *supports)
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
                        route: Route::Exact(None),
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
        let route = if moves == Moves::Offset && d1 == d2 && d1 != 0.0 && !followed {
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
            picked: false,
            stretches: None,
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
    // A law round's pieces and corner balls meet each other: they come off together and the
    // law is asked again whole (`law_round`).
    let of_law = |c: &Carried| matches!(c.size, AskSize::Law(_));
    let faces: BTreeSet<FaceId> = out.iter().filter(|c| !of_law(c)).map(|c| c.face).collect();
    for c in out.iter().filter(|c| moves == Moves::Offset && !of_law(c)) {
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
/// `None` (read by the routes, as before picked rounds were read) for a face that is no clean
/// round, as the pin moves such a face as a face: one `identify` or the read refuses (the
/// pin's `recognised(..).ok()`, a classification, not a retry), a chord or smooth section, a
/// NURBS round (read before by [`nets::picked`]), and a round asked with both its faces (moved as a face about its own axis)
/// or with a face at another distance.
///
/// **Cost.** Only an asked cylinder, torus or stored blend is read: `identify`'s tangency
/// proofs, two rail normals and the offset's side. A cylinder or torus asked with every face
/// along its sides, or with one of them at another distance, is no pick, decided from the
/// asks before any read. (A stored blend so asked is read here and again by the routes: its
/// supports are known only from the read, which compares surfaces and proves nothing.)
fn picked(
    body: &Brep,
    own: &OwnSurfaces,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    linked: &mut BTreeSet<FaceId>,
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
    if let Surface::Cylinder(_) | Surface::Torus(_) = face.surface() {
        let surface = face.surface();
        let sides: Vec<Option<f64>> = face
            .uses()
            .filter(|u| rules(surface, u.edge().shape()))
            .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
            .filter(|&g| g != f && body.face(g).is_some_and(|n| n.surface() != surface))
            .map(|g| asked.get(&g).map(|e| e.mm()))
            .collect();
        if !sides.is_empty()
            && (sides.iter().all(Option::is_some) || sides.iter().flatten().any(|&e| e != d.mm()))
        {
            return Ok(None);
        }
    }
    // the chain read with this round, kept only where it is a pick
    let mut chain = linked.clone();
    // `s`: the sign of the new radius's change against the distance along the surface's
    // normal (`r' = r + s along` for a cylinder's or torus's offset, `r - t along` for a
    // stored round's, `Left::of_round`; the pick goes the other way)
    let (read, s) = match face.surface() {
        Surface::Cylinder(c) => (
            analytic(
                body,
                f,
                c.radius(),
                (asked, Moves::Offset, &mut chain, true),
                cx,
            ),
            Some(-c.sense().sign()),
        ),
        Surface::Torus(t) => (
            analytic(
                body,
                f,
                t.minor(),
                (asked, Moves::Offset, &mut chain, true),
                cx,
            ),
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
    let Ok(Some((supports, AskSize::Radius(r), Section::Circle))) = read else {
        return Ok(None);
    };
    let at = |g: FaceId| asked.get(&g).map(|e| e.mm());
    let [a1, a2] = supports.map(at);
    if (a1.is_some() && a2.is_some()) || [a1, a2].iter().flatten().any(|&e| e != d.mm()) {
        return Ok(None);
    }
    // The pin's `at_an_angle`, as `sampled` reads it.
    let (n1, n2) = match (
        rail_normal(body, f, supports[0], cx),
        rail_normal(body, f, supports[1], cx),
    ) {
        (Ok(n1), Ok(n2)) => (n1, n2),
        (Err(OffsetError::Stopped), _) | (_, Err(OffsetError::Stopped)) => {
            return Err(OffsetError::Stopped);
        }
        _ => return Ok(None),
    };
    if !at_an_angle([n1, n2]) {
        return Ok(None);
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
    *linked = chain;
    Ok(Some(Carried {
        face: f,
        supports,
        size: AskSize::Radius(r),
        section: Section::Circle,
        route: Route::Exact((radius > 0.0).then(|| Length::from_mm(radius))),
        linked: linked.contains(&f),
        picked: true,
        stretches: None,
    }))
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
fn in_place(
    body: &Brep,
    own: &OwnSurfaces,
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
                    // Alone on smooth walls, the exact route remakes it at `r'`; one that
                    // meets another round (a corner of a chain), runs over a crease of a
                    // wall's offset, or rolls on more than its wall, is moved in place.
                    matched(body, own, f, b)?
                        .filter(|walls| walls.iter().all(|&(g, _)| at_d(g)))
                        .filter(|walls| {
                            meets_round(body, f, walls.map(|(g, _)| g), at_d)
                                || (walls.iter())
                                    .any(|&(g, on)| on == On::Kin || crosses_crease(body, f, g))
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
    let Surface::Nurbs(n) = wall.surface() else {
        return false;
    };
    // perf: hollowing the rounded spline block drafted 3 degrees in, wall 1.5, takes 201G
    // instructions under Sample and 206G under Prove (solidcore 134G), much of it enclosures of
    // the nets. At wall 2.5, which built with the round made again too, it is 181G for 84G then
    // under Sample (solidcore 122G).
    let creased = wall
        .uses()
        .filter(|u| u.edge().fins().any(|n| n.face == f))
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
    /// `PF8990`): run on past the wall's end, or read on its net. The round is moved in place
    /// ([`in_place`]), as the pin offsets a round on a B-spline wall as itself
    /// (`surface::procedural_blend::offset::procedural_offset` gives none there). Rolled again
    /// instead, the ball runs on past the wall's end over the offset of the wall alone, not of
    /// the run-on it was made with, and gives another round there: 0.19 mm3 off on a spline
    /// prism rounded 4, wall 1, with a clean check.
    Kin,
}

/// [`supports_of`] with how each wall lies on its support. The one place the records are
/// compared, in the body's frame: what is decided from how they matched reads it here, for a
/// second comparison would have to place the supports again.
fn matched(
    body: &Brep,
    own: &OwnSurfaces,
    f: FaceId,
    surface: &BlendSurface,
) -> Result<Option<[(FaceId, On); 2]>, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    if surface.scale().is_none() {
        return Ok(None);
    }
    let blend = surface.base().blend();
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
    let mut on: [BTreeMap<FaceId, On>; 2] = [BTreeMap::new(), BTreeMap::new()];
    let res = body.resolution();
    let reach = face.bounding_box();
    for u in face.uses() {
        for n in u.edge().fins().filter(|n| n.face != f) {
            let Some(g) = body.face(n.face) else { continue };
            // The two faces' reach: where a support's surface must agree with the face's.
            // Without a box only the same record is the same surface.
            let over = g.bounding_box().zip(reach).map(|(a, b)| a.union(b));
            let wall = own.get(&n.face).unwrap_or_else(|| g.surface());
            for (k, s) in blend.supports().iter().enumerate() {
                let surface = placed
                    .as_ref()
                    .and_then(|v| v.get(k))
                    .map_or_else(|| s.surface(), |(placed, _)| placed);
                // One point set, whatever frame: a support whose face had its seam turned
                // about its axis (the shell's seam step) is the same cylinder on another
                // frame, so its round is still this body's.
                let how = if (rails.get(k).copied().flatten())
                    .zip(ran_over(g))
                    .is_some_and(|(rail, uv)| on_support((g.surface(), uv), surface, rail, res))
                {
                    On::Kin
                } else if over.as_ref().map_or_else(
                    || wall == surface,
                    |o| same_surface(wall, surface, o, res) || one_sweep(wall, surface),
                ) {
                    On::Same
                } else {
                    continue;
                };
                if let Some(set) = on.get_mut(k) {
                    set.insert(n.face, how);
                }
            }
        }
    }
    let [a, b] = on;
    let (Some((&s1, &on1)), Some((&s2, &on2))) = (a.first_key_value(), b.first_key_value()) else {
        // Its supports are not beside it: not this body's blend; an ordinary face.
        return Ok(None);
    };
    if a.len() != 1 || b.len() != 1 || s1 == s2 {
        return Err(unsupported(f, BlendWhy::Supports));
    }
    Ok(Some([(s1, on1), (s2, on2)]))
}

/// Whether the wall `g` lies on `support`, a round's stored support, though the two records
/// differ. Three makers write such a pair:
/// - the round ran past the end of its wall (row `PF1955`): its support is the wall's net run on
///   ruled past its sides ([`NurbsSurface::ruled_around`]), the wall's own net inside them;
/// - the wall was put on its net for the offset ([`crate::read_nets`]): the support is still
///   the procedural surface that net is of, over the same `uv`;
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
    (g, uv): (&Surface, Extent2d),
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
            let past = to.min().x <= d.min().x
                && to.min().y <= d.min().y
                && to.max().x >= d.max().x
                && to.max().y >= d.max().y;
            past && to != d && wall.ruled_around(to).is_ok_and(|r| one(&r, s))
        }
        Surface::Procedural(p) if !matches!(p.definition(), Definition::Blend(_)) => p
            .net_over(&scx_surface::one_period(support, uv))
            .is_some_and(|(net, _)| one(wall, net)),
        _ => false,
    }
}

/// A box of the parameters the face `g` runs over, as its uses run: [`scx_brep::Face::uv_box`]
/// is cut to the ends of the surface's domain and drops what a use runs past them.
fn ran_over(g: scx_brep::Face<'_>) -> Option<Extent2d> {
    g.uses().try_fold(g.uv_box()?, |all, u| {
        let run = match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                let p = curve.enclose_boxed_over(interval.min(), interval.max());
                Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)?
            }
            UseGeom::Point(p) => Extent2d::from_bounds(p.x, p.y, p.x, p.y)?,
        };
        Some(all.union(run))
    })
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

/// An analytic round (`LO6`, a chain of this one cylinder or torus) when a face across one of
/// its rulings (a cylinder's lines, a torus's circles) is asked; its supports are those
/// faces, its size the radius of its section. The chain may be of several rounds (put in
/// `linked`), none asked, each on an asked face. Under [`Moves::Turned`] they each lie on one
/// flat that stays instead, and those on no asked face come off and are made again with the
/// rest (row `PF736`): the body turned first and rounded after, its rounds mitred again where
/// a turned side meets one that stays.
/// With `picked`, `f` is read as a round though no face across its rulings is asked: it is
/// asked itself ([`picked`]).
fn analytic(
    body: &Brep,
    f: FaceId,
    radius: Length,
    (asked, moves, linked, picked): (
        &BTreeMap<FaceId, Length>,
        Moves,
        &mut BTreeSet<FaceId>,
        bool,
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
        let chain = match identified(body, f, cx) {
            // A NURBS round read from samples is not offset as a round (yet): offset it as
            // the face it is, as before NURBS rounds were read.
            Ok(Recognised::Found(chain)) if !matches!(chain.how(), Identified::Sampled) => chain,
            Ok(Recognised::NotRecognised {
                why: NotAFillet::NotTangent { edge } | NotAFillet::TangencyUndecided { edge },
            }) if !picked
                && !asked.contains_key(&f)
                && nearly_round(body, f, radius, &across, cx)? =>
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
                return Ok(cuts::read(body, f, radius, asked, cx)?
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
        // Rounds meeting in balls run on as one chain round every edge at the corner. Only
        // those on a moved face come off, with the balls they end on: a rim's rounds, not the
        // upright ones below the balls, which run on to the moved top (row `PF7800`).
        let (members, left) = if moves == Moves::Offset
            && chain.kinds().iter().any(|k| matches!(k, RoundKind::Sphere))
        {
            let beside = |g: FaceId, ruled: bool, of: &dyn Fn(&FaceId) -> bool| {
                body.face(g).is_some_and(|h| {
                    h.uses()
                        .filter(|u| !ruled || rules(h.surface(), u.edge().shape()))
                        .any(|u| u.edge().fins().any(|n| n.face != g && of(&n.face)))
                })
            };
            let ball = |g: &FaceId| {
                body.face(*g)
                    .is_some_and(|h| matches!(h.surface(), Surface::Sphere(_)))
            };
            let on: BTreeSet<FaceId> = members
                .iter()
                .copied()
                .filter(|g| !ball(g) && (*g == f || beside(*g, true, &|n| asked.contains_key(n))))
                .collect();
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
        let whole = members.iter().all(|g| asked.contains_key(g));
        if !rounds || (!whole && members.iter().any(|g| *g != f && asked.contains_key(g))) {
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
/// **Cost.** Only a face whose tangency was just refused is read: one tangency proof per rail.
fn nearly_round(
    body: &Brep,
    f: FaceId,
    radius: Length,
    across: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let mut sides = across.iter().copied();
    let (Some(s1), Some(s2), None) = (sides.next(), sides.next(), sides.next()) else {
        return Ok(false);
    };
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
        match scx_bodyq::tangent_all_along(body, e.id(), most, &mut cx.budget(), cx.stop) {
            Ok(scx_bodyq::Tangency::Tangent { .. }) => {}
            Err(BodyqError::Cancelled) => {
                return Err(OffsetError::Local(LocalError::Stopped));
            }
            _ => return Ok(false),
        }
    }
    Ok(at_an_angle([
        rail_normal(body, f, s1, cx)?,
        rail_normal(body, f, s2, cx)?,
    ]))
}

/// The pin's `at_an_angle`: a round's normals at its two rails, within its 2 degree tangency
/// (`TANGENCY_TOL_DEG`) of parallel either way, are a half round's.
fn at_an_angle([n1, n2]: [Vec3; 2]) -> bool {
    let limit = fmath::cos(PIN_TANGENCY_DEG.to_radians());
    let cos = n1.dot(n2);
    cos > -limit && cos < limit
}

/// [`scx_local::blend::identify`], where a tangency left undecided because the work ran out is no
/// answer about the body (row `PF10409`). The crate's one call of it: every reader of a round here
/// goes through this.
///
/// # Errors
///
/// `identify`'s; [`OffsetError::Exhausted`] where its proof ran out of work before it was decided.
pub(crate) fn identified(
    body: &Brep,
    f: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Recognised<FilletChain>, OffsetError> {
    let before = cx.scratch.overruns();
    let read = scx_local::blend::identify(body, f, cx).map_err(OffsetError::Local)?;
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
/// face that is no round, a chain (followed by [`nets::picked`] in an offset), a round of another section or of a varying radius, one
/// whose supports are not two, and a half round between parallel faces (the pin's
/// `at_an_angle`, which skips it too). The pin refuses the chains and other sections
/// (`OffsetFacesRefusal::Unsupported`); scx keeps its ordinary offset there, so no case that
/// built before refuses. A direct move that may promote geometry refuses it instead where it is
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
/// joined to the wrong round (row `PF8350`: 4584.275 for 4584.138).
fn ends_on_a_blend(body: &Brep, f: FaceId, supports: [FaceId; 2]) -> bool {
    body.face(f)
        .into_iter()
        .flat_map(|x| x.uses().flat_map(|u| u.edge().fins()))
        .filter(|n| n.face != f && !supports.contains(&n.face))
        .filter_map(|n| body.face(n.face))
        .any(|g| match g.surface() {
            Surface::Cone(_) | Surface::Torus(_) | Surface::Nurbs(_) => true,
            Surface::Procedural(p) => matches!(p.definition(), Definition::Blend(_)),
            _ => false,
        })
}

/// The pin's offset rail tangency, degrees (`offset_faces::TANGENCY_TOL_DEG`).
pub(crate) const PIN_TANGENCY_DEG: f64 = 2.0;

/// The normal of the round `f` at the middle of an edge it shares with `support` (one of its
/// rails), as the pin reads it at a rail's middle ([`rail_middle`]).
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

/// The offset of `asks` with the blends they touch carried (module docs), or `None` where
/// they touch none.
pub(crate) fn with_blends(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Gated>, OffsetError> {
    if let Some(off) = aside_of(body, own, asks, offsetting, cx)? {
        return off
            .back(body, offsetting, cx, |b, cx| {
                match with_blends(b, own, asks, offsetting, cx)? {
                    Some(gated) => Ok(Some(gated.done)),
                    None => extend_resolved(b, asks, &[], offsetting, cx).map(|g| Some(g.done)),
                }
            })
            .map(Gated::unpassed)
            .map(Some);
    }
    flat_end::grown_at_round(body, asks, cx)?;
    let carried = found(
        body,
        own,
        asks,
        Moves::Offset,
        (Picks::of(offsetting), opened(offsetting)),
        cx,
    )?;
    if carried.is_empty() {
        return Ok(None);
    }
    let able = cut_rounds(body, asks, &carried, offsetting);
    if able.is_empty() {
        return carried_offset(body, own, asks, carried, offsetting, None, cx);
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
        Ok(None) | Err(_) => return first,
    };
    if staying.is_empty() {
        return first;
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
        Ok(_) | Err(_) => first,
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
fn cut_rounds(
    body: &Brep,
    asks: &[(FaceId, Length)],
    carried: &[Carried],
    offsetting: Offsetting<'_>,
) -> BTreeSet<FaceId> {
    if Picks::of(offsetting) != Picks::Read || asks.iter().any(|a| a.1.mm() >= 0.0) {
        return BTreeSet::new();
    }
    carried
        .iter()
        .filter(|c| c.route == Route::Reblend && !c.linked && !c.picked)
        // one that other faces cut would leave the step it is read to prevent (row PF9490)
        .filter(|c| cuts::walls(body, c).is_empty())
        .map(|c| c.face)
        .filter(|&f| body.face(f).is_some_and(crate::features::full_round))
        .collect()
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

/// The offset of `asks` as [`with_blends`] makes it, with `prepare` run on the body once the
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

/// [`with_blends`] on the blends `carried`, `prepare` (if any) run before the move. A round behind
/// one of them that its sharp corner passes comes off first and goes back last ([`behind`]).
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
    let last = behind::passed(body, &carried, &asked, open, cx);
    if last.is_empty() {
        return carried_through(body, own, asks, carried, offsetting, prepare, cx);
    }
    // perf: a second delete and a second reblend, only where the move would cross the round
    let mut declined = false;
    let done = follow(body, own, &last, offsetting, cx, |removed, cx| {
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
    carried.retain(|c| match c.route {
        Route::Moved(d) => {
            rounds.push((c.face, d));
            false
        }
        _ => true,
    });
    // a flat end goes with its round, whatever it was asked with it (row PF9454)
    let gone = flat_end::with(body, &carried, cx)?;
    if matches!(offsetting, Offsetting::Faces) {
        let picked: Vec<FaceId> = asks.iter().map(|&(f, _)| f).collect();
        flat_end::include(body, &carried, &picked, &mut Vec::new(), cx)?;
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
        let moved = step(removed, cx)?;
        // A declined step ends the route here, before the blends go back (the error is
        // not passed on).
        declined = moved.is_none();
        moved.map(|g| Some(g.done)).ok_or(OffsetError::NoFaces)
    });
    if declined {
        return Ok(None);
    }
    done.map(Gated::unpassed).map(Some)
}

/// The blends that follow `faces` turned by a draft. With geometry promotion on, a net round
/// beside them that is not read is refused by name, as in a direct move ([`turn::all_read`]):
/// the draft would leave it where it stands, or follow with the read ones alone.
fn turned(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Vec<Carried>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, Length::ZERO)).collect();
    let picks = (Picks::Not, &BTreeSet::new());
    let mut budget = cx.budget();
    let carried = cx.metered(&mut budget, |cx| {
        found(body, &OwnSurfaces::new(), &asks, Moves::Turned, picks, cx)
    })?;
    if cx.promotes() {
        cx.metered(&mut budget, |cx| turn::all_read(body, faces, &carried, cx))?;
    }
    Ok(carried)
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
        // nothing else follows: the blends that came off before were all there were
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
    };
    if let Some(off) = Aside::off(body, faces, &[], cx)? {
        return off
            .back(body, Offsetting::Faces, cx, |b, cx| {
                let carried = turned(b, faces, cx)?;
                on(b, &carried, cx).map(Some)
            })
            .map(Some);
    }
    let carried = turned(body, faces, cx)?;
    if carried.is_empty() {
        return Ok(None);
    }
    on(body, &carried, cx).map(Some)
}

/// [`turned`], with the blends that come off before them ([`Aside`]).
fn turned_all(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Vec<Carried>, OffsetError> {
    let Some(off) = Aside::off(body, faces, &[], cx)? else {
        return turned(body, faces, cx);
    };
    let mut all = turned(off.body(), faces, cx)?;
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
    let gone = flat_end::with(body, carried, cx)?;
    let removed = scx_local::delete_picks_alone(body, &gone, cx).map_err(OffsetError::Local)?;
    let laid = (&[][..], offsetting, MixedPatch::Current);
    let mut done = rebuild(body, own, carried, removed.kind(), laid, cx, step)?;
    done.settle(cx.scratch, mark);
    Ok(done)
}

mod aside;
mod behind;
mod cuts;
mod feet;
mod flat_end;
mod hanging;
mod link;
mod mitred;
mod nets;
mod turn;
pub(crate) use aside::Aside;
pub(crate) use turn::mixed::{named_corner, require_reach, same_patch, same_roll};
pub(crate) use turn::{Turn, a_round_stops, heal, heal_picked, prepare_turn};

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
    let gone = flat_end::with(body, carried, cx)?;
    // how each round's end was made, read before anything moves (row PF9454)
    let shown: Vec<Option<flat_end::Shown>> = carried
        .iter()
        .map(|c| flat_end::shown(body, &removed, c, carried, cx))
        .collect::<Result<_, _>>()?;
    let spent = budget.used();
    let styles = cx.metered(&mut budget, |cx| {
        flat_end::Styles::read(body, &removed, carried, cx)
    })?;
    let mut styling = budget.used() - spent;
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
    let was = Stood {
        body,
        carried,
        gone: &gone,
        stretches: carried
            .iter()
            .map(|c| stretches_of(body, &removed, carried, c.supports))
            .collect(),
    };
    let Done {
        body: mut moved,
        mut changes,
        mut report,
    } = match cx.metered(&mut budget, |cx| step(&removed.body, cx))? {
        None => removed,
        Some(done) => removed.then(done),
    };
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
            // The round collapses and the edge stays sharp; `with_blends` keeps a round that
            // moves in place out.
            (Route::Exact(None) | Route::Moved(_), _) => continue,
        };
        let mut edges = left_by(&was, &moved, &changes, c.supports).ok_or_else(no_edge)?;
        if !alike {
            let rivals: Vec<FaceId> = carried
                .iter()
                .filter(|o| o.supports.iter().all(|s| c.supports.contains(s)))
                .map(|o| o.face)
                .collect();
            edges = own_piece(body, &moved, (c, &rivals), &gone, &edges).ok_or_else(no_edge)?;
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
                let own = own_piece(body, &moved, (o, &ids), &gone, &edges);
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
    let mut out = if blend_asks.is_empty() {
        cx.metered(&mut budget, |cx| gate_as(&mut moved, offsetting, cx))?;
        Done::new(moved, changes, report)
    } else {
        // the reblend rolls past a face's far edge, as the pin's session nobody asks to keep
        // it does (row PF3892, `EdgeOverflow::RollPast`)
        let whose = |e: EdgeId| owners.get(&e).or_else(|| stretched.get(&e));
        // before the blend: one blend of rounds made one after another is another corner
        let spent = budget.used();
        let parted = link::parted(body, &moved, &blend_asks, whose, &mut budget, cx.stop);
        let read = budget.used() - spent;
        cx.scratch.note_charged(read);
        styling += read;
        if let Some((f, why)) = parted? {
            return Err(unsupported(f, why));
        }
        let ends = flat_end::Ends::of(&moved, &blend_asks, whose, (carried, &shown), cx)?;
        let spent = budget.used();
        let (style, end_at) = cx.metered(&mut budget, |cx| {
            styles.again(&moved, &blend_asks, whose, cx)
        })?;
        styling += budget.used() - spent;
        let opts = scx_blend::BlendOptions {
            edge_overflow: scx_blend::EdgeOverflow::RollPast,
            // a round moved into a cavity is refused, as the pin's: only a blend asked for
            // opens one (row PF7217)
            voids: scx_blend::Voids::Keep,
            edge_turns: carried_mitres(body, &moved, &rounds, bridges),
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
        let unasked = ends.said(&moved, &made, cx)?;
        for m in &made.made {
            if asks_sampled.get(m.ask()) == Some(&true) {
                cx.scratch
                    .owe(Owed::FilletRibs, Some(Entity::Face(m.face())));
            }
        }
        let mut done = made.done;
        cx.metered(&mut budget, |cx| gate_as(&mut done.body, offsetting, cx))?;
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
        let mut out = Done::new(moved, changes, report).then(done.kind());
        // first, so that a flat end stands as its own in the check of the cuts
        flat_end::name(body, carried, &new, &mut out, cx)?;
        let ends = flat_end::name_square(body, carried, &new, &mut out, cx)?;
        let before = budget.used();
        let held = cuts::held(
            body,
            carried,
            &new,
            (&out.body, &out.changes),
            (&mut budget, cx.stop),
        );
        let held = held.and_then(|()| {
            hanging::refused(
                body,
                carried,
                &new,
                (&out.body, &out.changes),
                (&mut budget, cx.stop),
            )
        });
        let work = budget.used() - before;
        cx.scratch.note_charged(work);
        out.report
            .extend(scx_brep::op::Report::empty(work + styling));
        held?;
        restore(body, carried, (&new, &ends), &mut out);
        out.report.warnings.extend(unasked);
        out
    };
    out.settle(cx.scratch, mark);
    // A picked round whose new radius is under the resolution, or under the least its new
    // edge builds at, is gone, its edge sharp ([`picked`]).
    for c in carried {
        if c.picked && (c.route == Route::Exact(None) || sharp.contains(&c.face)) {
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
/// supports (a corner patch) keeps what the blend gave it.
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
            .map(|(c, runs)| at_own_end(was, moved, changes, (c, runs), e))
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
/// one other face, or none), an edge beside `c`'s own stretch is at its end ([`beside_own`]).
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
/// and the move keep. `None` unless exactly one round, `c`, matches that piece. The other rounds
/// must each match one piece, but two of them may match the same one.
fn own_piece(
    body: &Brep,
    moved: &Brep,
    (c, rivals): (&Carried, &[FaceId]),
    gone: &[FaceId],
    edges: &[EdgeId],
) -> Option<Vec<EdgeId>> {
    let mut pieces = end_to_end(moved, edges)?;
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
        let on = |rail, at| on_support((&wall, at), &support, rail, res);
        assert!(on(span(u, [0.2; 2]), at));
        assert!(!on(span([h, h + 1.25 * l], [0.2; 2]), at));
        // and so for the wall's own region
        assert!(!on(span(u, [0.2; 2]), span([h, h + 1.25 * l], v)));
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
            let ran = ran_over(g).unwrap();
            assert!(g.uv_box().unwrap().x_max() <= cut, "the box is cut");
            assert!(ran.x_max() >= u.max(), "the uses run on");
            // 4e-6 under the edges: the net is 9e-6 over it at its end, 1.15e-5 at the edge
            let plane = Plane::new(
                Frame::new(Point3::new(0.0, 0.0, 1.0 - 4e-6), Vec3::Z, Vec3::X).unwrap(),
            );
            let (p, res) = (Surface::Plane(plane), body.resolution());
            let on = |at| on_support((g.surface(), at), &p, whole, res);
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
