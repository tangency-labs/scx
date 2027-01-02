// Written for solidcorex. Apache-2.0.
//! A closed bore or a boss that loses its radius under a face offset ([`closed_wall`])
//! loses its complete wall and the loops at its ends. The other drops below are rounds.
//!
//! The faces an inward shell or solid offset drops: the pin's executive collapsed-face drop
//! (WR-346, WR-464, WR-567: `offset_collapses` of a cylinder, sphere, torus, round or surface of revolution,
//! the face put in `collapsed_faces` and its neighbours mated across it), decided up front
//! from the faces' closed forms, never by catching a failed join.
//!
//! A face is dropped when its offset collapses whole: a cylinder's or sphere's radius, a
//! torus's tube, a constant circular round's radius reaching zero or less
//! ([`Part::Radius`](crate::Part::Radius), [`Part::Tube`](crate::Part::Tube),
//! [`Part::Round`](crate::Part::Round)), or a surface of revolution whose offset passes the
//! radius of curvature of every piece of its meridian
//! ([`Part::Everywhere`](crate::Part::Everywhere), [`scx_surface::collapses_everywhere`]).
//! A cone past its apex and a fold over part of a face are not whole collapses and are not
//! dropped. Every edge of a dropped face to a face that stays must be proved tangent all along
//! (two fins, within [`TANGENT_ANGLE`]), or, where it is not tangent, concave all along (an
//! end of the round where it runs into a face it meets inside the material: a lobe's top round
//! ending on the wall the lobe stands against, the pin's #25686 lobes, which the pin's
//! executive mates across as it mates every edge of a collapsed face), or, at an end of a
//! cylinder or torus round with a tangent rail (not along a ruling), convex all along (a
//! round running out onto a face it meets at an angle, such as a block's top round ending on
//! a slanted or curved wall, row `PF1960`); an edge between two
//! dropped faces (the mitre of two rounds meeting at a corner) goes with both (row `PF1404`).
//! A rail of a round by its stored blend definition (an edge to one of its supports,
//! [`scx_local::blend::stored_supports`], BL19's first route) is tangent by that definition:
//! the rolling ball touches the support all along its foot. It is read, not proved (row
//! `PF3022`): the face carries the blend's certified net, whose own normal is off the
//! definition's by its fit (2.7e-8 rad across the holed block's round 27, past
//! [`TANGENT_ANGLE`]), and the argument below rests on the round the net stands for.
//! The face is then a rolling-ball round of radius at most the wall, whose balls at a concave
//! end lie in the material past the face it ends on, so the body is the opening of the body
//! without it, `delete(body, C)`, and both erode alike: a ball of the wall's radius `t >= r`
//! inside the body is a union of balls of radius `r` inside it.
//! The cavity is the offset of that body, and the shell the body less it (the Boolean). A
//! solid offset inward with every face asked at one distance is that cavity itself
//! ([`offset_dropped`]; the pin's `offset_solid` extended, which drops alike).
//! At a convex end the body is no longer that opening (the opening would round the end's
//! edges too), but it still holds the opening of the body without it, `open_r(B') ⊆ B ⊆ B'`:
//! the round's own material lies in its supports' corner beyond its ball's centre line,
//! which no ball of radius `r` inside `B'` reaches. Eroding by `t >= r` gives one cavity for
//! all three, since the erosion of `open_r(B')` by `t` is that of `B'`. This needs the supports to
//! meet in a corner: a face with fewer than two rails (a thin boss's wall, whose rulings meet
//! no neighbour tangent) or with rails of opposite normals (a flange's half-round end) is not
//! dropped. A cylinder's or torus's rails are its rulings to a face it is tangent to; a stored
//! round's are its edges to its two supports (row `PF9145`: the round of a leaned spline wall,
//! lower on it than the straight rounds beside it, runs out onto the end walls).
//! A set with an edge not proved tangent drops nothing, and a face with no neighbour (a
//! whole ball) is no round and is not dropped.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{
    BodyqError, ConvexAlong, Tangency, convex_along, tangent_all_along, tangent_as_stored,
};
use scx_brep::op::{Closure, Cx, Done, Mm, Report, UsedUp};
use scx_brep::{Brep, EdgeId, EdgeShape, EntityChanges, Face, FaceId, FaceSide, RegionId, UseGeom};
use scx_local::blend::{Recognised, stored_supports};
use scx_local::{LeftFlats, TANGENT_ANGLE};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::blend::Section;
use scx_surface::{
    Definition, OffsetError as SurfaceOffsetError, RevolvedError, Surface, collapses_everywhere,
};

use crate::blends::{PIN_TANGENCY_DEG, normal_at_middle, rules};
use crate::capped::RunOn;
use crate::error::{
    OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported, Part, ShellWhy,
};
use crate::faces::offsets_by;
use crate::join::{Join, Offset, counted, offset_body_by, settled};
use crate::landing::Choose;
use crate::law_end::End;
use crate::round_left::Left;
use crate::shell::{Outer, Shelled, by_boolean, decided, wall};
use crate::surface::offset_over;

/// The faces of `asks` whose offsets collapse whole, each edge of each proved tangent (module
/// docs): empty where none does or an edge is not proved. With them, whether nothing would be
/// left of any round the offset may take off: only then are rails asked to be tangent as far as
/// their coordinates say (row PF10281).
///
/// One rule for the whole set, chosen before a rail is read: where something may be left of one
/// round, dropped here within a tolerance or by [`crate::sharpen`], every rail is asked
/// [`TANGENT_ANGLE`] itself. All of it is read on `budget`, for the caller to note.
///
/// # Errors
///
/// [`OffsetError::Faces`] for an ask the body refuses (no face, repeated, interior);
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn collapsing(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(BTreeSet<FaceId>, bool), OffsetError> {
    let (tol, zone) = (
        body.resolution().xsect().mm(),
        body.resolution().zone().mm(),
    );
    let stop = cx.stop;
    let made = offsets_by(body, asks, stop, |face, along| {
        rest(face.surface(), along, (tol, zone), budget, stop)
    })
    .map_err(|e| match e {
        OffsetFacesError::Stopped => OffsetError::Stopped,
        // the reading of a net or a revolution ran out of work ([`everywhere`]): the call's, not
        // that face's
        OffsetFacesError::Face { cause, .. } if cause.kind() == ErrorKind::Exhausted => {
            OffsetError::Exhausted
        }
        e => OffsetError::Faces(e),
    })?;
    // A face with no neighbour (a whole ball) bridges nothing: it is no round to drop.
    let bridges = |f: FaceId| {
        body.face(f)
            .is_some_and(|face| face.uses().any(|u| u.edge().fins().any(|n| n.face != f)))
    };
    let nothing_left = made
        .iter()
        .all(|(.., rest)| matches!(rest, Rest::Kept | Rest::Nothing));
    let tangent_by = if nothing_left {
        tangent_as_stored
    } else {
        tangent_all_along
    };
    let none = || Ok((BTreeSet::new(), nothing_left));
    let dropped: BTreeSet<FaceId> = made
        .into_iter()
        .filter_map(|(f, _, _, rest)| {
            (matches!(rest, Rest::Within | Rest::Nothing) && bridges(f)).then_some(f)
        })
        .collect();
    // perf: each face's stored-blend read once per call (it re-reads the blend's supports and
    // places them), not once per edge and neighbour.
    let mut tangent: BTreeMap<FaceId, Option<BTreeSet<FaceId>>> = BTreeMap::new();
    let mut lists = |g: FaceId, f: FaceId| {
        tangent
            .entry(g)
            .or_insert_with(|| tangent_supports(body, g))
            .as_ref()
            .is_some_and(|s| s.contains(&f))
    };
    // Whether a rail was read tangent by the definition of a round whose net has no proved bound.
    let mut measured = false;
    for &f in &dropped {
        let Some(face) = body.face(f) else {
            continue;
        };
        // An edge between two dropped faces (a mitre of two rounds) goes with both: only the
        // edges to faces that stay must be tangent.
        let edges: BTreeSet<_> = face
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed))
            .filter(|e| !e.fins().all(|n| dropped.contains(&n.face)))
            .map(|e| (e.id(), e.fins().len()))
            .collect();
        // The faces a rail (a ruling to a face that stays, or a stored round's edge to a
        // support, which may itself go) is tangent to, and whether an end runs out convex onto a face (row PF1960):
        // such an end is taken only on a round of a corner, with two rails whose normals are not
        // opposite, so a small boss's wall (no rulings to its neighbours) and a flange's
        // half-round end (its supports parallel, meeting in no corner) are never dropped.
        let mut rails: Vec<FaceId> = Vec::new();
        let mut convex_end = false;
        // A round by its stored definition, or a face across that is one, is tangent along its
        // rails by that definition (module docs, row PF3022): decided up front, no proof runs.
        // `f` itself is a circular round (`rest`); a face across is read only when its section
        // is tangent to its supports (`tangent_supports`: a chamfer's foot is a crease).
        let own = tangent_supports(body, f);
        // By its definition such a round's rails are its edges to its supports (row PF9145). They
        // are read before the edges shared by dropped faces alone are left out, as `edges` are: a
        // support that is itself dropped still names a rail, where a ruling's face always stays.
        rails.extend(own.iter().flatten().copied());
        for (e, fins) in edges {
            if fins != 2 {
                return none();
            }
            // the round whose definition names the other as a support
            let by_definition = body.edge(e).and_then(|x| {
                x.fins().map(|n| n.face).filter(|&g| g != f).find_map(|g| {
                    let named = own.as_ref().is_some_and(|s| s.contains(&g));
                    (named.then_some(f)).or_else(|| lists(g, f).then_some(g))
                })
            });
            if let Some(round) = by_definition {
                // the rails of a stored round are named above, by its definition
                measured |= only_measured(body, round);
                continue;
            }
            let ruling = body
                .edge(e)
                .is_some_and(|x| rules(face.surface(), x.shape()))
                || rules_net(face, e, tol);
            match tangent_by(body, e, TANGENT_ANGLE, budget, stop) {
                Ok(Tangency::Tangent { .. }) => {
                    let to = body
                        .edge(e)
                        .into_iter()
                        .flat_map(|x| x.fins().map(|n| n.face));
                    for n in to.filter(|&n| ruling && n != f) {
                        if !rails.contains(&n) {
                            rails.push(n);
                        }
                    }
                    continue;
                }
                Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
                Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
                Ok(Tangency::NotTangent { .. }) => {}
                Ok(_) | Err(_) => return none(),
            }
            // An end where the round runs into a face it meets concave all along (a lobe's
            // top round ending on the wall the lobe stands against): the rolling balls there
            // lie in the material past that face too, so the round is still the opening of
            // the body without it (module docs). An end where it runs out convex onto a face
            // (row PF1960; the pin's executive drops it alike): the round's own material lies
            // in its supports' corner, outside every ball of its radius inside the body
            // without it, so the cavity is that body's offset too (module docs).
            match convex_along(body, e, TANGENT_ANGLE, budget, stop) {
                Ok(ConvexAlong::Concave) => {}
                Ok(ConvexAlong::Convex) if !ruling => convex_end = true,
                Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
                Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
                Ok(_) | Err(_) => return none(),
            }
        }
        if convex_end && !in_a_corner(face, face.uses(), &rails, budget, stop)? {
            return none();
        }
    }
    if measured && !dropped.is_empty() {
        cx.scratch.rest_on(Owed::TraceAtSeam);
    }
    Ok((dropped, nothing_left))
}

/// Whether the stored blend `f`'s net was fitted by samples and claims no bound
/// ([`scx_surface::blend::BlendNet::sampled`]): its rails are tangent to its supports only as
/// far as the samples show.
fn only_measured(body: &Brep, f: FaceId) -> bool {
    let Some(Surface::Procedural(p)) = body.face(f).map(Face::surface) else {
        return false;
    };
    matches!(p.definition(), Definition::Blend(b) if !b.bound().is_finite() && b.base().sampled().is_some())
}

/// The supports of `f` when it is a blend by its stored definition
/// ([`scx_local::blend::stored_supports`]) whose section meets them tangent: a circle, conic or
/// smooth section, of any size. `None` for a [`Section::Chord`] (a chamfer, whose foot on its
/// support is a crease, not a tangent edge) and for every face not a stored blend.
fn tangent_supports(body: &Brep, f: FaceId) -> Option<BTreeSet<FaceId>> {
    let Surface::Procedural(p) = body.face(f)?.surface() else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    match b.base().blend().section() {
        Section::Circle | Section::Conic(_) | Section::Smooth { .. } => stored_supports(body, f),
        // a chord, and any section not known tangent: the edge is proved
        _ => None,
    }
}

/// Whether the round `face` has two rails (to the faces `rails`) or more and no two have normals
/// within the pin's rail tangency of opposite: a round of a corner, whose supports meet (a half
/// round's are parallel). `around` is the round's uses of its edges. One normal is read for
/// each distinct face of `rails`, at the middle of the first edge shared with
/// it, also where a trim split that rail. A rail whose normal cannot be read counts as not.
///
/// It chooses the route and proves nothing: the readings do not show the rails nowhere opposite.
/// The deletion that follows must close the supports on one another, and refuses where a round's
/// supports do not meet.
///
/// Charged a unit for each fin looked at and each pair compared.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
fn in_a_corner<'a>(
    face: Face<'a>,
    around: impl Iterator<Item = scx_brep::Use<'a>>,
    rails: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    // perf: one walk round the face for all its rails, however many pieces they are in
    let mut first: BTreeMap<FaceId, Option<scx_brep::Use<'a>>> =
        rails.iter().map(|&g| (g, None)).collect();
    if first.len() < 2 {
        return Ok(false);
    }
    let work = |stop: &Stop, budget: &mut Budget| {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(1).map_err(|_| OffsetError::Exhausted)
    };
    for u in around {
        for n in u.edge().fins() {
            work(stop, budget)?;
            if let Some(rail) = first.get_mut(&n.face) {
                rail.get_or_insert(u);
            }
        }
    }
    let least = -scx_num::fmath::cos(PIN_TANGENCY_DEG.to_radians());
    let mut normals: Vec<Vec3> = Vec::with_capacity(first.len());
    for rail in first.into_values() {
        let Some(rail) = rail else {
            return Ok(false);
        };
        let Some(n) = normal_at_middle(face, rail) else {
            return Ok(false);
        };
        for m in &normals {
            work(stop, budget)?;
            if n.dot(*m) <= least {
                return Ok(false);
            }
        }
        normals.push(n);
    }
    Ok(true)
}

/// [`rules`] for a round held as a net: whether the edge `e` runs along it as a torus's
/// parallel does (row PF7834). A net [`rest`] drops is a revolution turned along `u`
/// ([`collapses_everywhere`]), so its parallels are its rows, and the edge is one where its
/// pcurve holds one ([`holds_row`]).
fn rules_net(face: Face<'_>, e: EdgeId, tol: f64) -> bool {
    let Surface::Nurbs(n) = face.surface() else {
        return false;
    };
    face.uses().filter(|u| u.edge().id() == e).all(|u| {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return false;
        };
        let p = curve.enclose_over(interval.min(), interval.max());
        holds_row(n, [p.x, p.y], tol)
    })
}

/// Whether a curve in the box `[u, v]` of the net `n` is shown to keep to one row of it: its
/// run in `v` a part of the net's range no crossing edge of an ordinary round has, and at most
/// `tol` long on the net. The part alone would take a short edge across a much longer net; the
/// length alone, one round a closed row and back.
///
/// The length is a bound, not a chord: the most `|S_v|` is over the whole box, times the box's
/// height. The box is taken where it lies: past an open end the net runs on its end pieces, as
/// its evaluator continues it. Where no bound is had the curve is not said to hold a row.
fn holds_row(n: &NurbsSurface<3>, [u, v]: [Ivl; 2], tol: f64) -> bool {
    /// How far a net's row may run off one `v`, as a part of the net's own range: the fit of a
    /// pcurve.
    const ROW_SLACK: f64 = 1.0e-6;
    // One row exactly, wherever it lies.
    if v.lo == v.hi {
        return true;
    }
    let d = n.domain();
    let within = |t: Ivl, e: Extent1d| t.lo >= e.min() && t.hi <= e.max();
    let rows = d.y_interval();
    let height = Ivl::from(v.hi) - Ivl::from(v.lo);
    // Past the cut of a period the net is another copy of itself, not its end pieces continued,
    // and it closes there to its closure scale only: no speed bounds a step over the cut.
    let over_cut = n.period(ParamAxis::V).is_some() && !within(v, rows);
    if height.hi > ROW_SLACK * rows.length() || over_cut {
        return false;
    }
    // Round a net with a period every column is one of the domain's.
    let columns = d.x_interval();
    let u = if n.period(ParamAxis::U).is_some() && !within(u, columns) {
        Ivl::new(columns.min(), columns.max())
    } else {
        u
    };
    let Ok(jet) = n.partials_over_continued::<1>([u, v], 0, About::Middle) else {
        return false;
    };
    jet.get(0, 1)
        .is_some_and(|s| (Vec3::new(s[0], s[1], s[2]).norm() * height).hi <= tol)
}

/// What an offset leaves of a face.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Rest {
    /// It stays.
    Kept,
    /// It stays here, a round of less than the smallest radius: a shell may take it off
    /// ([`crate::sharpen`]).
    Hair,
    /// It is dropped, and less than a tolerance of it may be left: any net or revolution dropped,
    /// as it is read within one.
    Within,
    /// It is dropped, used up.
    Nothing,
}

/// What `surface` offset by `along` (along its natural normal) leaves of it: whether it collapses
/// whole, and whether at or past its own radius or only within a tolerance of it.
fn rest(
    surface: &Surface,
    along: Length,
    (tol, zone): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rest, OffsetSurfaceError> {
    match surface {
        Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Torus(_) => {
            // O(1): the box is never read for these kinds.
            match offset_over(surface, along, || None, tol, budget, stop) {
                // zero or less is left of the radius: no tolerance is read
                Err(OffsetSurfaceError::Collapses {
                    part: Part::Radius | Part::Tube,
                    ..
                }) => return Ok(Rest::Nothing),
                Err(OffsetSurfaceError::Stopped) => return Err(OffsetSurfaceError::Stopped),
                Ok(_) | Err(_) => {}
            }
            let (radius, sign) = match surface {
                Surface::Cylinder(c) => (c.radius().mm(), c.sense().sign()),
                Surface::Torus(t) => (t.minor().mm(), t.sense().sign()),
                _ => return Ok(Rest::Kept),
            };
            Ok(if crate::sharpen::hair(radius, -sign * along.mm(), zone) {
                Rest::Hair
            } else {
                Rest::Kept
            })
        }
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) => {
                let blend = b.base().blend();
                // one not decided is kept, and refused by name where it is made again
                let gone = matches!(blend.section(), Section::Circle)
                    && Left::of_round(surface, b, along.mm())
                        .is_some_and(|left| left.radius(0.0) == Some(0.0));
                Ok(if gone { Rest::Nothing } else { Rest::Kept })
            }
            Definition::Revolution(_) => everywhere(surface, along, tol, budget, stop),
            _ => Ok(Rest::Kept),
        },
        Surface::Nurbs(_) => everywhere(surface, along, tol, budget, stop),
        _ => Ok(Rest::Kept),
    }
}

/// [`rest`] of a surface of revolution: one reading, which reaches `tol` past its distance and so
/// tells no radius used up from one a tolerance short of it. A geometry the reading does not decide
/// stays; work run out is no answer.
///
/// # Errors
///
/// [`OffsetSurfaceError::Stopped`], and [`OffsetSurfaceError::Surface`] with
/// [`RevolvedError::Exhausted`] where the budget ran out.
fn everywhere(
    surface: &Surface,
    along: Length,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rest, OffsetSurfaceError> {
    match collapses_everywhere(surface, along.mm(), tol, budget, stop) {
        Ok(Some(_)) => Ok(Rest::Within),
        Err(RevolvedError::Stopped) => Err(OffsetSurfaceError::Stopped),
        Err(e @ RevolvedError::Exhausted) => {
            Err(OffsetSurfaceError::Surface(SurfaceOffsetError::Revolved(e)))
        }
        Ok(None) | Err(_) => Ok(Rest::Kept),
    }
}

/// A complete cylindrical hole closes when its wall moves out into
/// the void by at least the radius, or leaves a radius under the resolution. The same radial
/// limit removes a boss moved in by its wall alone (#650). The plate keeps its outer
/// loops. A blind floor or a boss top belongs to the wall and goes too.
///
/// Past the axis too, and for the wall asked alone (Brett, D128, row `PF9847`): a round wall goes
/// as the flat walls of a square hole or boss do, with a warning that names it. The pin refuses it.
///
/// `budget` is the whole offset's: the look at the shape, the deletion, the planes' own offset and
/// its check run on it one after the other, and a wall declined leaves it to the route taken instead.
pub(crate) fn closed_wall(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let single = asks.len() == 1;
    if (!single && asks.len() != body.faces().len()) || body.resolution() != cx.doc.resolution() {
        return Ok(None);
    }
    // Every walk here ends where the caller stops it, on what it passes over too, and the check
    // after it says so.
    let stop = cx.stop;
    let stopped = |_| OffsetError::Stopped;
    let zone = body.resolution().zone().mm();
    let found = asks.iter().find(|&&(id, by)| {
        if stop.is_set() {
            return true;
        }
        let Some(face) = body.face(id) else {
            return false;
        };
        let Surface::Cylinder(c) = face.surface() else {
            return false;
        };
        let radial = crate::margin::outward_sign(face) * c.sense().sign() * by.mm();
        by.mm().is_finite() && c.radius().mm() + radial < zone
    });
    stop.check().map_err(stopped)?;
    let Some(&(id, by)) = found else {
        return Ok(None);
    };
    if !single {
        // as many as the faces, so every one of them where none is named twice
        let mut named = BTreeSet::new();
        let one = by.mm() > 0.
            && (asks.iter()).all(|&(f, d)| {
                !stop.is_set() && d == by && body.face(f).is_some() && named.insert(f)
            });
        stop.check().map_err(stopped)?;
        if !one {
            return Ok(None);
        }
    }
    let wall = isolated_wall(body, id, by, single, stop);
    stop.check().map_err(stopped)?;
    let Some((faces, event)) = wall else {
        return Ok(None);
    };
    // No pocket, internal shell, wire or other feature can enter the
    // volume that closes. Leave interrupted walls to the normal offset.
    let before = budget.used();
    let checked = crate::features::convex_without(body, &faces, budget, stop);
    cx.scratch.note_charged(budget.used() - before);
    if !checked? {
        return Ok(None);
    }
    let faces: Vec<FaceId> = faces.into_iter().collect();
    let source = counted(
        budget,
        cx,
        |cx| scx_local::delete_picks_alone(body, &faces, cx).map_err(OffsetError::Local),
        |d| Some(&d.report),
    )??;
    let done = if single {
        source.kind()
    } else {
        let mut asks = Vec::new();
        for f in source.body.faces() {
            stop.check().map_err(stopped)?;
            asks.push((f.id(), by));
        }
        // planes alone are left, so no apex to round
        let other = counted(
            budget,
            cx,
            |cx| offset_body_by(&source.body, &asks, Join::Extend, cx),
            |d| Some(&d.report),
        )??;
        let (deleted, other) = after(source, other);
        let changes = deleted.then(other.changes, &other.body, |o| o);
        Done::new(other.body, changes, other.report)
    };
    let mut done = settled(done, budget)?;
    done.report.closed.insert(0, event);
    Ok(Some(done))
}

/// One full wall between two planes square to the axis. Count only
/// inner loops as mouths. A cap must be a disc bounded by its rim alone.
/// `None` too where `stop` is set on the way, which the caller reads.
fn isolated_wall(
    body: &Brep,
    id: FaceId,
    by: Length,
    single: bool,
    stop: &Stop,
) -> Option<(BTreeSet<FaceId>, Closure)> {
    let wall = body.face(id)?;
    let Surface::Cylinder(cylinder) = wall.surface() else {
        return None;
    };
    if wall.loops().len() != 1
        || !body.faces().all(|f| {
            let solid = |side| f.shell(side).region().is_solid();
            !stop.is_set()
                && solid(FaceSide::Front) != solid(FaceSide::Back)
                && (f.id() == id || matches!(f.surface(), Surface::Plane(_)))
        })
    {
        return None;
    }
    let mut gone = BTreeSet::from([id]);
    let mut ends = BTreeSet::new();
    let mut mouths = 0;
    // At closure the wall is the axis segment between the two rim
    // centres. The end planes moved one radius (or all the way, where what is left of it is under
    // the resolution), or stayed put when only the wall was picked.
    let after = cylinder.radius().mm().min(by.mm().abs());
    let mut middle = Vec3::ZERO;
    let used = |face: FaceId, at: Vec3, asked: Option<Mm>| UsedUp {
        face,
        at: [at.x, at.y, at.z].map(Mm::new),
        met: Vec::new(),
        asked,
    };
    let mut caps = Vec::new();
    for u in wall.uses() {
        stop.check().ok()?;
        let edge = u.edge();
        let [a, b] = body.edge_face_pair(edge.id())?;
        if a == b {
            continue;
        }
        let other = if a == id { b } else { a };
        let flat = body.face(other)?;
        let Surface::Plane(p) = flat.surface() else {
            return None;
        };
        let EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(circle),
            interval,
        } = edge.shape()
        else {
            return None;
        };
        let sweep = (interval.max() - interval.min()) / circle.domain().period()?;
        let gap = (sweep - 1.).abs() * core::f64::consts::TAU * circle.radius().mm();
        if edge.start().id() != edge.end().id()
            || gap > body.resolution().xsect().mm()
            || p.frame().z().as_vec().cross(*cylinder.frame().z()).length() != 0.
            || !ends.insert(other)
        {
            return None;
        }
        let mut centre = circle.frame().origin().to_vec();
        if !single {
            centre += flat.outward_flat()?.1 * after;
        }
        middle += centre * 0.5;
        let rim = flat.loops().find(|lp| {
            let mut uses = lp.uses();
            stop.is_set()
                || uses.len() == 1 && uses.next().is_some_and(|x| x.edge().id() == edge.id())
        })?;
        match rim.record().is_outer(flat.surface())? {
            false
                if flat.loops().len() == 2
                    && flat
                        .loops()
                        .any(|lp| lp.record().is_outer(flat.surface()) == Some(true)) =>
            {
                mouths += 1;
            }
            // The cap goes with the wall and not for a distance of its own: `asked` is `None` for
            // it with every face asked too, where it was itself asked to move by `by`.
            true if flat.loops().len() == 1 => {
                gone.insert(other);
                caps.push(used(other, centre, None));
            }
            _ => return None,
        }
    }
    if ends.len() != 2 || !(mouths == 1 || (by.mm() > 0. && mouths == 2)) {
        return None;
    }
    // The wall first, which the warning names.
    let mut faces = vec![used(id, middle, Some(Mm::new(by.mm())))];
    faces.append(&mut caps);
    let event = Closure {
        after: Some(Mm::new(after)),
        faces,
    };
    Some((gone, event))
}

/// The faces an inward [`Join::Extend`] offset drops ([`dropped`]), and those of them deleted
/// in a step of their own before the rest.
#[derive(Clone, Debug, Default)]
pub(crate) struct Dropped {
    /// Every face dropped.
    pub(crate) faces: BTreeSet<FaceId>,
    /// The faces deleted first: the eliminated strips and sectors where a sector goes with its
    /// cylinder (`crate::strip`, "Sectors of a band"), empty otherwise. Without its chamfer
    /// the cylinder is an ordinary corner round meeting the bottom in a sharp edge, which the
    /// second step deletes as any round; all at once, the gap spans the corner's sides, top and
    /// bottom together and is not closed (row `PF4092`). So too the chain of rounds that rides
    /// on another round dropped ([`riding`], a top's rounds over rounded uprights): without it
    /// the uprights end on the top. Decided from the faces up front, not after a refusal.
    pub(crate) first: BTreeSet<FaceId>,
    /// The body with its open domes run on over the open flats that cut them off
    /// (`crate::capped`), where there are any: the cavity's source is made from it, open at the
    /// domes alone.
    pub(crate) run_on: Option<RunOn>,
    /// Those of [`Self::faces`] that are flats beside an opening, with where each closes: a gap
    /// of the deletion that is one's own is refused by its name (`crate::strip::opening`).
    pub(crate) strips: BTreeMap<FaceId, crate::strip::opening::Closes>,
    /// The ends whose moved plane comes to a corner of a round's radius law: left in place by the
    /// offset of the cavity's source, which is cut there after (`crate::law_end`).
    pub(crate) ends: Vec<End>,
    /// What it took to read those ends: its caller's to tell, whether anything drops or not
    /// (`crate::shell::after_reading`).
    pub(crate) read: u64,
}

impl Dropped {
    /// Whether nothing is dropped, and no end is cut.
    pub(crate) fn is_empty(&self) -> bool {
        self.faces.is_empty() && self.run_on.is_none() && self.ends.is_empty()
    }
}

/// The faces an inward [`Join::Extend`] offset of every face of `asks` drops: those whose
/// offsets collapse whole ([`collapsing`]) and the plane strips and band sectors whose inset
/// closes between their rails (the pin's `eliminated_strip`, PF1869, PF4092: `crate::strip`), and
/// the pieces of a round past the corner of its law that the moved end passes whole
/// (`crate::law_end`).
/// The one decision for the shell's cavity and the solid offset alike.
///
/// # Errors
///
/// Those of [`collapsing`]; [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] from a
/// strip's proof.
pub(crate) fn dropped(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Dropped, OffsetError> {
    let mut budget = cx.budget();
    let collapsed = collapsing(body, asks, &mut budget, cx);
    let looked = budget.used();
    cx.scratch.note_charged(looked);
    let (mut faces, nothing_left) = collapsed?;
    let (strips, with_cylinder) = crate::strip::eliminated(body, asks, cx)?;
    // A sector goes with its cylinder only where that cylinder is dropped too.
    let mut first = if with_cylinder.iter().any(|f| faces.contains(f)) {
        strips.clone()
    } else {
        BTreeSet::new()
    };
    first.extend(riding(body, &faces, nothing_left, cx)?);
    faces.extend(strips);
    let ends = crate::law_end::ends(body, asks, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used() - looked);
    let ends = ends?;
    faces.extend(ends.gone);
    Ok(Dropped {
        faces,
        first,
        run_on: None,
        strips: BTreeMap::new(),
        ends: ends.cut,
        read: budget.used(),
    })
}

/// The chains of `dropped` that ride on another round of it: one of their rounds turns about a
/// circle and has a dropped round outside its chain as a support (the pin's
/// `collapsed_round_rim`, #35793: the rounds of a box's top over its rounded uprights). The
/// ball of such a chain rolled on a body whose uprights were rounded already, so the chain
/// comes off first. A chain with a round that is not dropped gives no order.
///
/// Only one step of order is made. Where a chain named also carries another one (two chains each
/// riding on the other, or a third riding on one that rides), none is named and all are deleted
/// at once, as rounds with no order are: a longer line of chains would need a step for each.
///
/// The chains are read by the rule their rails were ([`collapsing`]'s `nothing_left`).
///
/// # Errors
///
/// [`OffsetError::Local`] from the fillet reading; [`OffsetError::Exhausted`] where that ran out of
/// work.
fn riding(
    body: &Brep,
    dropped: &BTreeSet<FaceId>,
    nothing_left: bool,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let identified = if nothing_left {
        crate::blends::identified_as_stored
    } else {
        crate::blends::identified
    };
    let mut first = BTreeSet::new();
    let mut under = BTreeSet::new();
    // A straight round's supports are planes: only one about a circle rides on another.
    let turned = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|x| !matches!(x.surface(), Surface::Cylinder(_) | Surface::Plane(_)))
    };
    if dropped.len() < 2 {
        return Ok(first);
    }
    // perf: one fillet reading for each chain with a round about a circle.
    let mut read = BTreeSet::new();
    for &f in dropped.iter().filter(|f| turned(f)) {
        if read.contains(&f) {
            continue;
        }
        let Recognised::Found(chain) = identified(body, f, cx)? else {
            continue;
        };
        let faces: BTreeSet<FaceId> = chain.faces().iter().copied().collect();
        read.extend(faces.iter().copied());
        let on: BTreeSet<FaceId> = chain
            .supports()
            .iter()
            .flatten()
            .copied()
            .filter(|g| dropped.contains(g) && !faces.contains(g))
            .collect();
        if !on.is_empty() && faces.is_subset(dropped) {
            first.extend(faces);
            under.extend(on);
        }
    }
    if first.is_disjoint(&under) {
        Ok(first)
    } else {
        Ok(BTreeSet::new())
    }
}

/// The [`Join::Extend`] offset of `body` by `distance`, every face asked,
/// with `dropped` deleted first (module docs): the offset of `delete(body, dropped)`, its
/// cone apexes balled as on the direct route. The changes run from `body` through the
/// deletion. A refusal of the deletion or of that offset is the offset's; there is no other
/// route for this geometry.
///
/// # Errors
///
/// [`OffsetError::Local`] where the gap does not close; the offset's.
pub(crate) fn offset_dropped(
    body: &Brep,
    dropped: &Dropped,
    distance: Length,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let (deleted, other) = source_offset(body, &BTreeSet::new(), dropped, distance, cx)?;
    let changes = deleted.then(other.changes, &other.body, |o| o);
    Ok(Done::new(other.body, changes, other.report))
}

/// The offset of `delete(body, dropped)` by `distance`, every face asked but `opened`, apexes
/// balled; with the deletion's changes beside it (the offset's own run from the source, whose
/// kept faces are `body`'s), and the deletion's work added to the offset's.
fn source_offset(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    dropped: &Dropped,
    distance: Length,
    cx: &mut Cx<'_>,
) -> Result<(scx_brep::Changes, Done<Offset>), OffsetError> {
    let (source, left) = delete(body, dropped, cx)?;
    let (deleted, other) = offset_source(source, opened, &dropped.ends, distance, cx)?;
    left.hold(&other.body, &other.changes, cx)
        .map_err(OffsetError::Local)?;
    Ok((deleted, other))
}

/// `delete(body, dropped)`, the cavity's source: from the body with its domes run on
/// ([`Dropped::run_on`]) where it has one, [`Dropped::first`] deleted first where it is not
/// empty, then the rest from that body. The flats beside what went are not read here but on the
/// offset (row `PF13934`): a sharp corner that runs past a flat's outline on the source may be gone
/// once the walls have moved.
fn delete(
    body: &Brep,
    dropped: &Dropped,
    cx: &mut Cx<'_>,
) -> Result<(Done<scx_local::Deleted>, LeftFlats), OffsetError> {
    if let Some(on) = &dropped.run_on {
        let rest = Dropped {
            faces: dropped.faces.clone(),
            first: dropped.first.clone(),
            run_on: None,
            strips: BTreeMap::new(),
            ends: Vec::new(),
            read: 0,
        };
        let ran = Done::new(on.body.clone(), on.changes.clone(), Report::empty(0));
        if rest.is_empty() {
            return Ok((ran, LeftFlats::default()));
        }
        let (next, left) = delete(&on.body, &rest, cx)?;
        return Ok((ran.then(next), left));
    }
    if dropped.faces.is_empty() {
        let same = scx_brep::Changes::default();
        let same = Done::new(body.clone(), same, Report::empty(0));
        return Ok((same, LeftFlats::default()));
    }
    let read = crate::read_nets::beside(body, &dropped.faces, cx)?;
    let body = read.as_ref().unwrap_or(body);
    if dropped.first.is_empty() {
        let faces: Vec<FaceId> = dropped.faces.iter().copied().collect();
        // a round's flat end goes with it (row PF9478)
        let faces = scx_blend::with_flat_ends(body, &faces, cx).map_err(OffsetError::Local)?;
        return scx_local::delete_as_step(body, &faces, cx).map_err(OffsetError::Local);
    }
    let first: Vec<FaceId> = dropped.first.iter().copied().collect();
    let (sharp, left) = scx_local::delete_as_step(body, &first, cx).map_err(OffsetError::Local)?;
    let rest: Vec<FaceId> = dropped.faces.difference(&dropped.first).copied().collect();
    let (next, later) =
        scx_local::delete_as_step(&sharp.body, &rest, cx).map_err(OffsetError::Local)?;
    let left = left
        .through(&next.changes, cx)
        .map_err(OffsetError::Local)?;
    Ok((sharp.then(next), left.and(later)))
}

/// [`source_offset`] past the deletion, the `ends` left in place and cut after: on what the deletion
/// leaves of the grant, whose work no report carries where this fails.
fn offset_source(
    source: Done<scx_local::Deleted>,
    opened: &BTreeSet<FaceId>,
    ends: &[End],
    distance: Length,
    cx: &mut Cx<'_>,
) -> Result<(scx_brep::Changes, Done<Offset>), OffsetError> {
    let report = &source.report;
    let deleted = report.work;
    let other = crate::shell::on_the_rest(deleted, cx, |cx| {
        let asks: Vec<(FaceId, Length)> = source
            .body
            .faces()
            .map(Face::id)
            .filter(|f| !opened.contains(f) && ends.iter().all(|e| !e.faces.contains(f)))
            .map(|f| (f, distance))
            .collect();
        let other = offset_body_by(&source.body, &asks, Join::Extend, cx)?;
        // The source's cone apexes take the ball about them, as on the shell's direct route (the
        // pin's extended offset caps every apex, whichever faces collapse: `crate::apex`).
        let other = crate::apex::capped(&source.body, &asks, Join::Extend, other, cx)?;
        crate::law_end::cut(other, ends, cx)
    })
    .inspect_err(|_| cx.scratch.note_unreported(deleted))?;
    Ok(after(source, other))
}

/// The offset `other` of the deletion's body with the deletion's changes beside it, the
/// deletion's report standing with the offset's (row `PF3482`).
fn after(
    source: Done<scx_local::Deleted>,
    other: Done<Offset>,
) -> (scx_brep::Changes, Done<Offset>) {
    let report = source.report.kind().then(other.report);
    (source.changes, Done::new(other.body, other.changes, report))
}

/// The inward shell of `body` by `thickness` with `dropped` deleted from the cavity's source
/// (module docs): the body less the offset of `delete(body, dropped)`, a slot whose moved floor
/// lands there (as `choose` says) split off it (`crate::landing`); cut from `outer`. A thread's reading there comes out of `look`,
/// for the caller to report. A refusal of the deletion or of that offset is
/// the shell's.
///
/// # Errors
///
/// [`OffsetError::Local`] where the gap does not close; [`ShellWhy::OpeningLost`] where the
/// deletion takes an opening ([`openings`]); the offset's and the Boolean's.
pub(crate) fn hollow_dropped(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    region: RegionId,
    dropped: &Dropped,
    thickness: Length,
    choose: Choose,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let others = dropped.run_on.is_some() || dropped.faces.len() > dropped.strips.len();
    let (source, flats) = delete(body, dropped, cx).map_err(|e| match e {
        OffsetError::Local(e) => {
            crate::strip::opening::of_deletion(e, body, &dropped.strips, others)
        }
        e => wall(e, thickness, body),
    })?;
    // Each opening must still be a face of the cavity's source, or the shell would seal it
    // (the pin's check after `sharpen_inside_rounds`, #33441: a deletion that takes a round
    // can take the ball where rounds meet with it).
    let mut left = opened.clone();
    if let Some(on) = &dropped.run_on {
        left.retain(|f| !on.flats.contains(f));
    }
    let open = openings(&source, &left)?;
    // The cavity is the source's offset, so where the source is a rod or a ball its cavity is
    // decided up front as the body's would be (`cavity_gone`; a rod with rounded ends, PF3417).
    if let Some(answer) = decided(
        &source.body,
        &open,
        outer.body,
        outer.opened,
        region,
        thickness.mm(),
        Join::Extend,
        None,
    ) {
        return answer;
    }
    // A slot whose floor, moved in, lands on the source's bottom moved in, or passes it, is
    // split off up front (row `PF5723`, `crate::landing`), as in [`crate::shell::hollow`].
    let landed = crate::landing::cavity(&source.body, &open, thickness, choose, look, cx)
        .map_err(|e| wall(e, thickness, body))?;
    let (deleted, mut other) = if let Some(other) = landed {
        after(source, other)
    } else {
        let (src, t) = (&source.body, thickness.mm());
        // A hole across a round bar that comes out of its side takes the feature split, before any
        // offset (row `PF14087`). So do bores whose interiors overlap once grown, as the body's may
        // (rows `PF7690`, `PF7865`), and a bore that, grown, breaks out through a sunk wall (row
        // `PF7689`).
        let made = if let Some(cross) = crate::features::CrossHoles::of(src, &open, t, look, cx)? {
            let made = cross.cavity(src, &open, thickness, look, cx);
            Some(made.map_err(|e| wall(e, thickness, body))?)
        } else if crate::features::bores_meet(src, &open, t, look, cx)?
            || crate::features::breaks_out(src, &open, t, look, cx)?
        {
            let made = crate::features::cavity(src, &open, thickness, Join::Extend, look, cx)?;
            let lost = OffsetUnsupported::TopologyChanges {
                faces: Vec::new(),
                cause: None,
            };
            Some(made.ok_or(OffsetError::Unsupported(lost))?)
        } else {
            crate::features::cavity_in_bands(src, &open, thickness, look, cx)
                .map_err(|e| wall(e, thickness, body))?
        };
        match made {
            Some(other) => after(source, other),
            None => offset_source(source, &open, &dropped.ends, thickness, cx)
                .map_err(|e| wall(e, thickness, body))?,
        }
    };
    flats
        .hold(&other.body, &other.changes, cx)
        .map_err(OffsetError::Local)?;
    // The offset's changes run from the cavity's source; composed after the deletion's they
    // run from `body`, so every origin `by_boolean` reads names an entity of the input (as in
    // `offset_dropped`; review 1218zz56).
    other.changes = deleted.then(other.changes, &other.body, |o| o);
    // Whether a dome run on over its flat meets what the cavity keeps of it is the Boolean's to
    // find: the cavity's begins above a low cut.
    let (on_each_other, read) = match (&dropped.run_on, outer.joined) {
        (None, _) => (outer.opened.clone(), 0),
        (Some(on), None) => (outer.opened.difference(&on.domes).copied().collect(), 0),
        (Some(on), Some(joined)) => cx.own_budget(|budget, cx| {
            let work = &mut crate::thread_bands::Work {
                budget,
                stop: cx.stop,
            };
            let off = off_domes(outer.opened, &joined.faces, &on.domes, work)
                .map_err(crate::thread_bands::halted)?;
            Ok::<_, OffsetError>((off, budget.used()))
        })?,
    };
    let outer = Outer {
        opened: &on_each_other,
        ..outer
    };
    by_boolean(outer, &other, thickness.mm(), Report::empty(read), cx)
        .inspect_err(|_| cx.scratch.note_unreported(read))
}

/// The faces of `opened` that are none of `domes` and went into none of them by the changes `joined`.
/// A unit for each record of the changes, each opening and each face one became.
fn off_domes(
    opened: &BTreeSet<FaceId>,
    joined: &EntityChanges<FaceId>,
    domes: &BTreeSet<FaceId>,
    work: &mut crate::thread_bands::Work<'_>,
) -> Result<BTreeSet<FaceId>, scx_surface::one_to_one::Halted> {
    let kept = joined.kept_index(|n| work.pay(n as u64))?;
    let mut off = BTreeSet::new();
    for &face in opened {
        work.pay(1)?;
        let mut clear = !domes.contains(&face);
        for left in kept.of(face) {
            work.pay(1)?;
            clear &= !domes.contains(&left);
        }
        if clear {
            off.insert(face);
        }
    }
    Ok(off)
}

/// The faces of the cavity's source that `opened`, faces of the body, went to through the
/// deletion (its recorded descendants: the face itself where it kept its id, else what it
/// was split into or merged with), so the offset leaves them open.
///
/// # Errors
///
/// [`ShellWhy::OpeningLost`] for the first opening with no face left in the source: the
/// deletion took it (the pin's "sharpening the shell cavity removed a selected opening",
/// `offset_faces::sharpen_inside_rounds`, #33441), so no cavity built from it is open there.
fn openings(
    source: &Done<scx_local::Deleted>,
    opened: &BTreeSet<FaceId>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut open = BTreeSet::new();
    for &f in opened {
        let went: Vec<FaceId> = source
            .changes
            .faces
            .kept(f)
            .into_iter()
            .filter(|&g| source.body.face(g).is_some())
            .collect();
        if went.is_empty() {
            return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                ShellWhy::OpeningLost { face: f },
            )));
        }
        open.extend(went);
    }
    Ok(open)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::collections::BTreeSet;

    use scx_blend::{BlendAsk, Chamfer, Size, blend};
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{
        Cx, Done, Event, NoTrace, PlainCx, Proofs, Report, Scratch, Settings, Trace,
    };
    use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
    use scx_local::blend::stored_supports;
    use scx_make::{Span, Turn};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::Owed;
    use scx_num::error::ErrorKind;
    use scx_num::fmath::{self, powi};
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::Affine;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::Approach;
    use scx_nurbs_surface::ParamAxis;
    use scx_planar::{Region, Segment};
    use scx_surface::blend::Section;
    use scx_surface::{Surface, collapses_everywhere};

    use crate::error::{OffsetError, OffsetSurfaceError};

    fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    /// [`with_cx`] under Sample.
    fn with_sample<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    fn at(o: [f64; 3]) -> Frame {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// The openings that went into a dome are left out, for a unit a record and a face.
    #[test]
    fn the_openings_off_the_domes_are_read_once() {
        let ids =
            |of: core::ops::Range<u32>| -> BTreeSet<FaceId> { of.map(FaceId::from_raw).collect() };
        let (opened, domes) = (
            ids(300..600),
            BTreeSet::from([310, 700].map(FaceId::from_raw)),
        );
        let mut joined = scx_brep::EntityChanges::default();
        joined.removed = ids(0..300).into_iter().collect();
        joined.merged = vec![scx_brep::Merge {
            survivor: FaceId::from_raw(700),
            absorbed: vec![FaceId::from_raw(320)],
            taken: vec![],
        }];
        let read = |grant: Budget| {
            let mut budget = grant;
            let work = &mut crate::thread_bands::Work {
                budget: &mut budget,
                stop: &Stop::new(),
            };
            let off = super::off_domes(&opened, &joined, &domes, work);
            (off, budget.used())
        };
        let (off, took) = read(Budget::unlimited());
        let mut right = opened.clone();
        right.retain(|f| ![310, 320].map(FaceId::from_raw).contains(f));
        assert_eq!(off.ok(), Some(right));
        assert_eq!(took, 300 + 2 + 2 * 300);
        assert!(read(Budget::new(took - 1)).0.is_err());
    }

    /// A net 100,000 long, turned about its length: a parallel holds a row, fitted to 1e-7 too;
    /// an edge 0.05 long across the rows does not, though that is under a millionth of the net.
    #[test]
    fn a_short_run_across_a_long_net_holds_no_row() {
        use scx_num::frame::Sense;
        use scx_num::interval::Ivl;
        let tube = scx_surface::Cylinder::new(at([0.0; 3]), Length::from_mm(1.0), Sense::Forward);
        let over = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, 1.5, 1.0e5).unwrap();
        let net = tube.unwrap().to_nurbs(&over).unwrap();
        let holds = |u: [f64; 2], v: [f64; 2]| {
            let [u, v] = [u, v].map(|[lo, hi]| Ivl { lo, hi });
            super::holds_row(&net, [u, v], 1.0e-5)
        };
        assert!(holds([0.0, 1.5], [5.0, 5.0]));
        assert!(holds([0.0, 1.5], [5.0, 5.0 + 1.0e-7]));
        assert!(!holds([0.7, 0.7], [5.0, 5.05]));
        assert!(!holds([0.7, 0.7], [0.0, 1.0e5]));
        // The same run just outside either end, where the net is continued.
        assert!(!holds([0.7, 0.7], [-0.05, 0.0]));
        assert!(!holds([0.7, 0.7], [1.0e5, 1.0e5 + 0.05]));
        assert!(holds([0.0, 1.5], [-1.0e-7, 0.0]));
    }

    /// A quarter of a torus's tube as a net: a run of 2e-7 in `v` is 1.13e-4 mm long at `u` 0.7 on
    /// either side of an open end, and holds no row there; the end's own row does, all the way
    /// round, exactly and fitted to 1e-10.
    #[test]
    fn a_run_across_the_rows_past_a_net_s_end_holds_no_row() {
        use scx_num::frame::Sense;
        use scx_num::interval::Ivl;
        let mm = Length::from_mm;
        let ring = scx_surface::Torus::new(at([0.0; 3]), mm(500.0), mm(100.0), Sense::Forward);
        let over = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, 1.0, 0.25).unwrap();
        let net = ring.unwrap().to_nurbs(&over).unwrap();
        let holds = |u: [f64; 2], v: [f64; 2]| {
            let [u, v] = [u, v].map(|[lo, hi]| Ivl { lo, hi });
            super::holds_row(&net, [u, v], 1.0e-5)
        };
        let length = |v: [f64; 2]| {
            let [a, b] = v.map(|v| net.point([0.7, v], [Approach::Above; 2]).unwrap());
            a.iter()
                .zip(b)
                .map(|(a, b)| (a - b) * (a - b))
                .sum::<f64>()
                .sqrt()
        };
        for end in [0.0, 0.25] {
            for v in [[end - 2.0e-7, end], [end, end + 2.0e-7]] {
                assert!(length(v) > 1.1e-4, "{v:?}: {}", length(v));
                assert!(!holds([0.7, 0.7], v), "{v:?}");
            }
            assert!(holds([0.0, 1.0], [end, end]));
            assert!(holds([0.0, 1.0], [end - 1.0e-10, end + 1.0e-10]));
        }
    }

    /// A cylinder boss of radius 1 on a plate, every face asked 2 inward: the boss wall's
    /// offset collapses whole, and its top rim is convex, but no ruling of it meets a
    /// neighbour (it is no round), so that rim is no end a round runs out at and nothing is
    /// dropped (row PF1960's guard).
    #[test]
    fn a_thin_boss_wall_is_not_dropped_as_a_round() {
        let mm = Length::from_mm;
        let plate = with_cx(|cx| scx_make::block(&at([0.0; 3]), [20.0, 20.0, 10.0].map(mm), cx))
            .unwrap()
            .body;
        let boss = with_cx(|cx| scx_make::cylinder(&at([10.0, 10.0, 10.0]), mm(1.0), mm(5.0), cx))
            .unwrap()
            .body;
        let b = with_cx(|cx| boolean(&plate, &boss, BooleanOp::Union, cx))
            .unwrap()
            .body;
        let asks: Vec<_> = b.faces().map(|f| (f.id(), mm(-2.0))).collect();
        let dropped = with_cx(|cx| super::collapsing(&b, &asks, &mut cx.budget(), cx))
            .unwrap()
            .0;
        assert!(dropped.is_empty(), "{dropped:?}");
    }

    /// The block 30 x 20 x 10 whose back wall is the cubic from (30, 20) over (20, 26) and
    /// (10, 26) to (0, 20), its back top rim rounded by 1 (a circular round on the top and the
    /// cubic wall), then the round's end on the wall x = 30 and that wall's top edge chamfered
    /// 0.1 (drop-review-1's repro). Returns the body, the round, the wall x = 30 and the
    /// chamfer on the round's end, all read by geometry.
    fn cubic_back_chamfered() -> (Brep, FaceId, FaceId, FaceId) {
        let mm = Length::from_mm;
        let p = |x: f64, y: f64| Point2::new(x, y);
        let doc = Document::default();
        let outer = vec![
            Segment::line(p(0.0, 0.0), p(30.0, 0.0)),
            Segment::line(p(30.0, 0.0), p(30.0, 20.0)),
            Segment::Cubic {
                start: p(30.0, 20.0),
                c1: p(20.0, 26.0),
                c2: p(10.0, 26.0),
                end: p(0.0, 20.0),
            },
            Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
        ];
        let region = Region::new(outer, vec![], doc.resolution()).unwrap();
        let b = with_cx(|cx| {
            scx_make::extrude(&region, &at([0.0; 3]), Span::new(mm(0.0), mm(10.0)), cx)
        })
        .unwrap()
        .body;
        // the cubic's top rim and the wall x = 30's top edge, by their middles
        let rim = edge_at(&b, |m| (m.z - 10.0).abs() < 1e-9 && m.y > 20.5);
        let side_top = edge_at(&b, |m| {
            (m.z - 10.0).abs() < 1e-9 && (m.x - 30.0).abs() < 1e-9
        });
        let top = faces_of(&b, rim)
            .intersection(&faces_of(&b, side_top))
            .copied()
            .next()
            .unwrap();
        let wall = faces_of(&b, side_top)
            .into_iter()
            .find(|&f| f != top)
            .unwrap();
        let round = BlendAsk {
            edges: vec![rim],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let r = with_cx(|cx| blend(&b, &[round], cx)).unwrap().done.body;
        let before: BTreeSet<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        let new: Vec<FaceId> = r
            .faces()
            .map(scx_brep::Face::id)
            .filter(|f| !before.contains(f))
            .collect();
        assert_eq!(new.len(), 1, "{new:?}");
        let round_face = new[0];
        let end = r
            .edges()
            .find(|e| {
                let f = faces_of(&r, e.id());
                f.contains(&round_face) && f.contains(&wall)
            })
            .unwrap()
            .id();
        let chamfer = BlendAsk {
            edges: vec![end, side_top],
            size: Size::Chamfer(Chamfer::Equal(mm(0.1))),
            section: Section::Chord,
        };
        let c = with_cx(|cx| blend(&r, &[chamfer], cx)).unwrap().done.body;
        let before: BTreeSet<FaceId> = r.faces().map(scx_brep::Face::id).collect();
        let on_round: Vec<FaceId> = c
            .faces()
            .map(scx_brep::Face::id)
            .filter(|f| !before.contains(f))
            .filter(|&f| stored_supports(&c, f).is_some_and(|s| s.contains(&round_face)))
            .collect();
        assert_eq!(on_round.len(), 1, "{on_round:?}");
        (c, round_face, wall, on_round[0])
    }

    /// The edge whose middle passes `keep`.
    fn edge_at(b: &Brep, keep: impl Fn(Point3) -> bool) -> EdgeId {
        b.edges()
            .find(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                keep(curve.point(interval.mid()))
            })
            .unwrap()
            .id()
    }

    fn faces_of(b: &Brep, e: EdgeId) -> BTreeSet<FaceId> {
        b.edge(e).unwrap().fins().map(|n| n.face).collect()
    }

    /// Row `PF10409`: a block's uprights rounded 4 and then its top rim 2, both thinner than a wall
    /// of 6 (the pin's #35793): the rim rides on the uprights and comes off first. On eight units of
    /// work it is not read, which is `Exhausted` and never "no order".
    #[test]
    fn an_order_not_read_on_a_short_budget_is_not_none() {
        let mm = Length::from_mm;
        let round = |b: &Brep, r: f64, keep: &dyn Fn(Point3) -> bool| {
            let edges = b
                .edges()
                .filter(|e| e.middle().is_some_and(keep))
                .map(scx_brep::Edge::id)
                .collect();
            let ask = BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            with_cx(|cx| blend(b, &[ask], cx)).unwrap().done.body
        };
        let size = [mm(60.0), mm(40.0), mm(25.0)];
        let block = with_cx(|cx| scx_make::block(&at([0.0; 3]), size, cx)).unwrap();
        let b = round(&block.body, 4.0, &|m| (m.z - 12.5).abs() < 1e-9);
        let b = round(&b, 2.0, &|m| (m.z - 25.0).abs() < 1e-9);
        // all but the bottom, which is open
        let asks: Vec<(FaceId, Length)> = b
            .faces()
            .filter(|f| f.bounding_box().is_some_and(|x| x.max().z > 1.0))
            .map(|f| (f.id(), mm(-6.0)))
            .collect();
        let dropped = with_cx(|cx| super::collapsing(&b, &asks, &mut cx.budget(), cx))
            .unwrap()
            .0;
        let rim: BTreeSet<FaceId> = dropped
            .iter()
            .copied()
            .filter(|&f| {
                let over = b.face(f).unwrap().bounding_box().unwrap();
                over.min().z > 22.0
            })
            .collect();
        assert_eq!((dropped.len(), rim.len()), (12, 8));
        let read = |limit: u64| {
            let doc = Document::default();
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            super::riding(&b, &dropped, true, cx)
        };
        for short in [1, 8] {
            assert_eq!(read(short), Err(OffsetError::Exhausted), "{short}");
        }
        for enough in [16, 1_000_000] {
            assert_eq!(read(enough), Ok(rim.clone()), "{enough}");
        }
    }

    /// A chamfer's foot on its support is a crease, not a tangent edge, so the drop does not
    /// read it tangent by the chamfer's stored definition (drop-review-1): the chamfer lists
    /// the round as a support, but only the round's own (circular) definition is read.
    #[test]
    fn a_chamfer_on_a_collapsing_round_is_not_read_tangent_by_definition() {
        let (b, round, wall, chamfer) = cubic_back_chamfered();
        assert_eq!(
            stored_supports(&b, chamfer),
            Some(BTreeSet::from([wall, round]))
        );
        assert_eq!(super::tangent_supports(&b, chamfer), None);
        assert_eq!(
            super::tangent_supports(&b, round),
            stored_supports(&b, round)
        );
    }

    /// The tower of the acid test 9, a square twisted by 45 degrees up its height, cut to a ball
    /// and its edges on the ball rounded by 1, all under Sample.
    fn rounded_tower() -> Brep {
        let mm = Length::from_mm;
        let square = |turn: f64, z: f64| {
            let p = |k: i32| {
                let a = (45.0 + turn + 90.0 * f64::from(k)).to_radians();
                let h = 800f64.sqrt();
                Point2::new(h * fmath::cos(a), h * fmath::sin(a))
            };
            scx_make::loft::Section::new(
                at([0.0, 0.0, z]),
                (0..4).map(|k| Segment::line(p(k), p(k + 1))).collect(),
            )
        };
        let sections = [square(0.0, 0.0), square(45.0, 100.0)];
        let how = scx_make::loft::Loft::new(scx_make::loft::LoftRules::as_saved());
        let b = with_sample(|cx| scx_make::loft::loft(&sections, &how, cx).unwrap().body);
        let ball = with_sample(|cx| scx_make::sphere(&at([0.0, 0.0, 50.0]), mm(55.0), cx))
            .unwrap()
            .body;
        let b = with_sample(|cx| boolean(&b, &ball, BooleanOp::Intersect, cx))
            .unwrap()
            .body;
        let round = |s: &Surface| matches!(s, Surface::Sphere(_));
        let wall = |s: &Surface| !matches!(s, Surface::Sphere(_) | Surface::Plane(_));
        let edges = b
            .edges()
            .filter(|e| {
                let on = |k: &dyn Fn(&Surface) -> bool| {
                    e.fins().any(|n| k(b.face(n.face).unwrap().surface()))
                };
                on(&round) && on(&wall)
            })
            .map(scx_brep::Edge::id)
            .collect();
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        with_sample(|cx| blend(&b, &[ask], cx)).unwrap().done.body
    }

    /// Rounds made under Sample go by their definition where they stand (1270O on row PF7689, PF8855):
    /// of radius 1, scaled by 4, they are not used up by an offset of 1.5, and are by one of 5.
    /// A drop that takes them owes their nets' debt, and one that takes none owes nothing.
    #[test]
    fn a_scaled_rounds_sampled_net_is_read_where_it_stands() {
        let doc = Document::default();
        let b = rounded_tower();
        let mut d = b.clone().into_draft();
        let by = Affine::uniform_scaling(Point3::ORIGIN, 4.0).unwrap();
        d.transform(&by, &doc).unwrap();
        let scaled = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let dropped = |b: &Brep, inward: f64| {
            let asks: Vec<_> = b
                .faces()
                .map(|f| (f.id(), Length::from_mm(-inward)))
                .collect();
            with_sample(|cx| {
                let mark = cx.scratch.owed_mark();
                let set = super::collapsing(b, &asks, &mut cx.budget(), cx).unwrap().0;
                let owed = cx.scratch.take_owed(mark);
                (set, owed.iter().any(|o| o.owed == Owed::TraceAtSeam))
            })
        };
        let rounds: BTreeSet<FaceId> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert!(rounds.len() >= 16, "{}", rounds.len());
        assert_eq!(dropped(&b, 1.5), (rounds.clone(), true));
        assert_eq!(dropped(&scaled, 1.5), (BTreeSet::new(), false));
        assert_eq!(dropped(&scaled, 5.0), (rounds, true));
    }

    /// A round's radius is read where the face stands (1270O, 1278A on row PF7689): one of 1,
    /// scaled by 4, is used up by an offset of 4 towards its centre and not by 1.5, nor by any
    /// away from it; turned, by 1. The side is the face's own: run the other way along one
    /// parameter, or mirrored, the two signs swap.
    #[test]
    fn a_placed_rounds_radius_is_read_where_it_stands() {
        let (b, round, ..) = cubic_back_chamfered();
        let made = b.face(round).unwrap().surface().clone();
        let used = |s: &Surface, by: f64| {
            [by, -by].map(|along| {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                super::rest(s, Length::from_mm(along), (1e-6, 1e-6), &mut budget, &stop).unwrap()
                    == super::Rest::Nothing
            })
        };
        // The round of a top rim: out of the part is up, and its ball lies in the part, so the
        // way that takes from its radius is down.
        let mid = b.face(round).unwrap().uv_box().unwrap().mid();
        let n = Vec3::from(made.normal(mid, [Approach::Above; 2]).unwrap());
        assert!(n.z.abs() > 0.1, "{n:?}");
        let side = [n.z < 0.0, n.z > 0.0];
        let other = [side[1], side[0]];
        let under = |a: &Affine| made.transformed(a).unwrap().0;
        let four = under(&Affine::uniform_scaling(Point3::new(3.0, 1.0, 2.0), 4.0).unwrap());
        let axis = Vec3::new(1.0, 2.0, 3.0);
        let turned = under(&Affine::rotation(Point3::new(5.0, 0.0, 1.0), axis, 0.7).unwrap());
        let mirrored = under(&Affine::uniform_scaling(Point3::ORIGIN, -4.0).unwrap());
        for (what, s, radius) in [
            ("made", &made, 1.0),
            ("times 4", &four, 4.0),
            ("turned", &turned, 1.0),
            ("mirrored", &mirrored, 4.0),
        ] {
            // A mirror keeps the uv, so the normal by the parameters turns over against the ball.
            let own = if what == "mirrored" { other } else { side };
            let back = [own[1], own[0]];
            let v = s.reversed(ParamAxis::V).0;
            let u = s.reversed(ParamAxis::U).0;
            let both = v.reversed(ParamAxis::U).0;
            for (s, want) in [(s, own), (&v, back), (&u, back), (&both, own)] {
                assert_eq!(used(s, radius * 0.99), [false; 2], "{what}");
                assert_eq!(used(s, radius), want, "{what}");
                assert_eq!(used(s, radius * 1.25), want, "{what}");
            }
        }
    }

    /// Under a map that stretches one direction by 2^-32 more than another the section is no
    /// circle any more, and the round is not read as used up at any distance (1278A, PF7689).
    #[test]
    fn a_round_under_a_stretch_is_not_used_up() {
        let (b, round, ..) = cubic_back_chamfered();
        let made = b.face(round).unwrap().surface().clone();
        let more = 0.5 + powi(2.0, -32);
        for [x, y, z] in [[0.5, more, more], [more, 0.5, more], [1.0, 1.0, 2.0]] {
            let a = Affine::from_axes(Vec3::X * x, Vec3::Y * y, Vec3::Z * z, Point3::ORIGIN);
            let s = made.transformed(&a).unwrap().0;
            for along in [0.5, 5.0, -0.5, -5.0] {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let along = Length::from_mm(along);
                let rest = super::rest(&s, along, (1e-6, 1e-6), &mut budget, &stop).unwrap();
                assert!(rest == super::Rest::Kept);
            }
        }
    }

    /// A cylinder's radius and a torus's tube are told apart alike: used up at the
    /// radius and past it, and a hair short of it something is left. The net of either is read within
    /// a tolerance, so it is dropped a hair early, and is never said to be used up (row PF10281).
    #[test]
    fn a_round_a_hair_short_of_its_radius_is_not_used_up() {
        use super::Rest;
        use scx_surface::{Cylinder, Torus};
        let (r, zone) = (0.02, 5e-6);
        let by = |s: &Surface, wall: f64, tol: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let along = Length::from_mm(-wall);
            super::rest(s, along, (tol, zone), &mut budget, &stop).unwrap()
        };
        let (big, small) = (Length::from_mm(0.08), Length::from_mm(r));
        let tube = Torus::new(Frame::WORLD, big, small, Sense::Forward).unwrap();
        let rod = Cylinder::new(Frame::WORLD, small, Sense::Forward).unwrap();
        for s in [Surface::Cylinder(rod), Surface::Torus(tube)] {
            for (wall, want) in [
                (0.019, Rest::Kept),
                (0.01999, Rest::Hair),
                (r.next_down(), Rest::Hair),
                (r, Rest::Nothing),
                (0.021, Rest::Nothing),
                (-0.021, Rest::Kept),
            ] {
                assert!(by(&s, wall, 1e-6) == want, "{wall} {s:?}");
            }
        }
        // a part of the tube as a net, in a tolerance wider than its curvature is read to
        let turn = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, 0.5, 0.25).unwrap();
        let net = Surface::Nurbs(std::sync::Arc::new(tube.to_nurbs(&turn).unwrap()));
        for (wall, want) in [
            (0.017, Rest::Kept),
            (0.0195, Rest::Within),
            (r, Rest::Within),
            (0.025, Rest::Within),
        ] {
            assert!(by(&net, wall, 2e-3) == want, "{wall}");
        }
        // one reading, and it answers on what it costs and on no less
        let read = |grant: Budget, stop: &Stop| {
            let mut budget = grant;
            let along = Length::from_mm(-0.025);
            let rest = super::rest(&net, along, (2e-3, zone), &mut budget, stop);
            (rest, budget.used())
        };
        let stop = Stop::new();
        let mut first = Budget::unlimited();
        let found = collapses_everywhere(&net, -0.025, 2e-3, &mut first, &stop).unwrap();
        assert!(found.is_some());
        let cost = first.used();
        assert!(cost > 1, "{cost}");
        for grant in [Budget::unlimited(), Budget::new(cost)] {
            let (rest, used) = read(grant, &stop);
            assert!(rest.unwrap() == Rest::Within);
            assert_eq!(used, cost);
        }
        let short = read(Budget::new(cost - 1), &stop).0.err().unwrap();
        assert_eq!(short.kind(), ErrorKind::Exhausted, "{short:?}");
        stop.set();
        let stopped = read(Budget::unlimited(), &stop).0.err();
        assert_eq!(stopped, Some(OffsetSurfaceError::Stopped));
    }

    /// The work of a net's reading is the call's: one unit short of it the drop is not decided and
    /// says so, and no rail rule is chosen on it (row PF10281).
    #[test]
    fn a_net_not_read_for_want_of_work_is_exhaustion_and_no_answer() {
        let ring = with_cx(|cx| {
            let [major, minor] = [3.0, 1.0].map(Length::from_mm);
            scx_make::torus(&Frame::WORLD, major, minor, cx)
        });
        let b = scx_bodyq::nurbs_twin(&ring.unwrap().body, &[])
            .unwrap()
            .body;
        let asks: Vec<_> = b.faces().map(|f| (f.id(), Length::from_mm(-1.5))).collect();
        let doc = Document::default();
        let read = |settings: Settings, stop: &Stop| {
            let mut scratch = Scratch::new();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            super::collapsing(&b, &asks, &mut cx.budget(), cx)
        };
        let stop = Stop::new();
        // nothing but the one net's reading takes work here: with no neighbour it has no rail
        assert_eq!(b.faces().count(), 1);
        let ring = b.faces().next().unwrap();
        let (tol, mut cost) = (b.resolution().xsect().mm(), None);
        for along in [1.5, -1.5] {
            let mut budget = Budget::unlimited();
            let gone = collapses_everywhere(ring.surface(), along, tol, &mut budget, &stop);
            if gone.unwrap().is_some() {
                cost = Some(budget.used());
            }
        }
        let cost = cost.unwrap();
        let (gone, used_up) = read(Settings::new().with_budget(cost), &stop).unwrap();
        assert!(gone.is_empty() && !used_up);
        let short = read(Settings::new().with_budget(cost - 1), &stop);
        assert!(matches!(short, Err(OffsetError::Exhausted)), "{short:?}");
        stop.set();
        let stopped = read(Settings::new(), &stop);
        assert!(matches!(stopped, Err(OffsetError::Stopped)), "{stopped:?}");
    }

    /// Which rounds drop out, their rails proved tangent, is read on the budget that is given: on any less
    /// than it takes that is spent, which doesn't say that none does, and neither does a stop.
    #[test]
    fn what_drops_out_is_read_on_the_budget_given() {
        let size = [20.0, 16.0, 12.0].map(Length::from_mm);
        let block = with_cx(|cx| scx_make::block(&at([0.0; 3]), size, cx)).unwrap();
        let ask = BlendAsk {
            edges: vec![edge_at(&block.body, |p| p.y == 0.0 && p.z == 12.0)],
            size: Size::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        };
        let b = with_cx(|cx| blend(&block.body, &[ask], cx));
        let b = b.unwrap().done.body;
        let asks: Vec<_> = b.faces().map(|f| (f.id(), Length::from_mm(-1.5))).collect();
        let doc = Document::default();
        let (go, halt) = (Stop::new(), Stop::new());
        halt.set();
        let read = |grant: u64, stop: &Stop| {
            let (mut own, mut budget) = (PlainCx::with_budget(0), Budget::new(grant));
            let cx = &mut own.cx_stopping(&doc, stop);
            let found = super::collapsing(&b, &asks, &mut budget, cx);
            (found.map(|(f, _)| f.len()), budget.used())
        };
        let (found, cost) = read(u64::MAX, &go);
        assert_eq!(found, Ok(1));
        assert!(cost > 0);
        assert_eq!(read(cost, &go), (Ok(1), cost));
        for grant in 0..cost {
            assert_eq!(read(grant, &go).0, Err(OffsetError::Exhausted), "{grant}");
        }
        assert_eq!(read(cost, &halt).0, Err(OffsetError::Stopped));
    }

    /// A round used up beside one of which 1e-5 is left: one rule for both, told before any rail is
    /// read. Where both are used up, or enough is left of the second, the rails are asked as far as
    /// their coordinates say (row PF10281).
    #[test]
    fn a_hair_left_of_one_round_keeps_the_plain_rule_for_all() {
        let sides = [0.6, 0.4, 0.25].map(Length::from_mm);
        let mut b = with_cx(|cx| scx_make::block(&Frame::WORLD, sides, cx))
            .unwrap()
            .body;
        for (y, r) in [(0.0, 0.02), (0.4, 0.02091)] {
            let on = |p: Point3| p.z > 0.24 && (p.y - y).abs() < 1e-6;
            let edge = b
                .edges()
                .find(|e| on(e.start().point()) && on(e.end().point()));
            let ask = BlendAsk {
                edges: vec![edge.unwrap().id()],
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            };
            b = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
        }
        for (wall, gone, used_up) in [
            (0.0205, 1, true),
            (0.0209, 1, false),
            (0.02091, 2, true),
            (0.022, 2, true),
        ] {
            let by = Length::from_mm(-wall);
            let asks: Vec<_> = b.faces().map(|f| (f.id(), by)).collect();
            let (faces, told) =
                with_cx(|cx| super::collapsing(&b, &asks, &mut cx.budget(), cx)).unwrap();
            assert_eq!((faces.len(), told), (gone, used_up), "{wall}");
        }
    }

    /// A map along the axes scales by the number written in it, not by the mean of its three
    /// stretches, which for 1.4 is the double below (1280S, PF7689): scaled by 1.4, a round of 1
    /// offset by that double keeps some of its radius, and by 1.4 none.
    #[test]
    fn a_round_scaled_along_the_axes_is_used_up_at_the_number_written() {
        let mean = (1.4 + 1.4 + 1.4) / 3.0;
        assert!(mean < 1.4);
        let (b, round, ..) = cubic_back_chamfered();
        let by = Affine::uniform_scaling(Point3::ORIGIN, 1.4).unwrap();
        let placed = b.face(round).unwrap().surface().transformed(&by).unwrap().0;
        let used = |along: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            super::rest(
                &placed,
                Length::from_mm(along),
                (1e-6, 1e-6),
                &mut budget,
                &stop,
            )
            .unwrap()
                == super::Rest::Nothing
        };
        assert!(![mean, -mean].map(used).contains(&true));
        assert!([1.4, -1.4].map(used).contains(&true));
    }

    /// A disc of radius 10 and height 2 whose rim is rounded, by 1 at the top alone or by 1 at
    /// both ends (a half round). A slot across parts the top in two, and a notch in the rim parts
    /// one half's rail again. Returns the body, the round, the two halves of the top and the
    /// round's other support (the wall, or the bottom).
    fn slotted_disc(half_round: bool) -> (Brep, FaceId, [FaceId; 2], FaceId) {
        let mm = Length::from_mm;
        let p = Point2::new;
        let foot = if half_round { 9.0 } else { 10.0 };
        let mut outer = vec![Segment::line(p(0.0, 0.0), p(foot, 0.0))];
        if !half_round {
            outer.push(Segment::line(p(10.0, 0.0), p(10.0, 1.0)));
        }
        let from = p(foot, if half_round { 0.0 } else { 1.0 });
        outer.extend([
            Segment::arc(p(9.0, 1.0), from, p(9.0, 2.0), Sense::Forward),
            Segment::line(p(9.0, 2.0), p(0.0, 2.0)),
            Segment::line(p(0.0, 2.0), p(0.0, 0.0)),
        ]);
        let region = Region::new(outer, vec![], Document::default().resolution()).unwrap();
        // turned about the frame's y, the world's z
        let (up, seam) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 1.0, 0.0));
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), seam.cross(up), seam).unwrap();
        let mut b = with_cx(|cx| scx_make::revolve(&region, &frame, Turn::Full, cx))
            .unwrap()
            .body;
        let cuts = [
            ([-0.5, -20.0, 1.5], [1.0, 40.0, 5.0]),
            ([8.0, -0.5, 1.5], [5.0, 1.0, 5.0]),
        ];
        for (corner, size) in cuts {
            let tool = with_cx(|cx| scx_make::block(&at(corner), size.map(mm), cx))
                .unwrap()
                .body;
            b = with_cx(|cx| boolean(&b, &tool, BooleanOp::Subtract, cx))
                .unwrap()
                .body;
        }
        // the face with an edge whose middle is there
        let by = |keep: &dyn Fn(Point3) -> bool, not: FaceId| {
            let e = edge_at(&b, keep);
            faces_of(&b, e).into_iter().find(|&f| f != not).unwrap()
        };
        let round = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Torus(_)))
            .unwrap()
            .id();
        let on_top = |m: Point3| (m.z - 2.0).abs() < 1e-9 && fmath::hypot(m.x, m.y) > 8.9;
        let halves = [
            by(&|m| on_top(m) && m.x > 0.0, round),
            by(&|m| on_top(m) && m.x < 0.0, round),
        ];
        let low = if half_round { 0.0 } else { 1.0 };
        let other = by(
            &|m| (m.z - low).abs() < 1e-9 && (fmath::hypot(m.x, m.y) - foot).abs() < 1e-9,
            round,
        );
        (b, round, halves, other)
    }

    /// A round with three supports, one on a rail a notch splits, is one of a corner by all its
    /// pairs of normals, whichever way its edges and its supports are numbered: over the disc's
    /// wall it is, and as a half round it is not, its third support opposite the first two. The
    /// readings are charged, and a budget that ends or a stop is passed on (review 1309H).
    #[test]
    fn a_round_of_three_supports_is_a_corners_by_every_pair() {
        for half_round in [false, true] {
            let (b, round, [t1, t2], other) = slotted_disc(half_round);
            assert_ne!(t1, t2);
            let face = b.face(round).unwrap();
            let split = face
                .uses()
                .filter(|u| u.edge().fins().any(|n| n.face == t1))
                .count();
            assert!(split >= 2, "{split}");
            let around: Vec<_> = face.uses().collect();
            for rails in [[t1, t2, other], [other, t2, t1], [t1, other, t2]] {
                let read = |back: bool, budget: &mut Budget, stop: &Stop| {
                    let mut uses = around.clone();
                    if back {
                        uses.reverse();
                    }
                    super::in_a_corner(face, uses.into_iter(), &rails, budget, stop)
                };
                for back in [false, true] {
                    let mut budget = Budget::unlimited();
                    let got = read(back, &mut budget, &Stop::new()).unwrap();
                    assert_eq!(got, !half_round, "{rails:?}, back {back}");
                    assert!(budget.used() > 0);
                    let short = read(back, &mut Budget::new(budget.used() - 1), &Stop::new());
                    assert!(matches!(short, Err(OffsetError::Exhausted)), "{short:?}");
                }
                let stop = Stop::new();
                stop.set();
                let stopped = read(false, &mut Budget::unlimited(), &stop);
                assert!(matches!(stopped, Err(OffsetError::Stopped)), "{stopped:?}");
            }
        }
    }

    /// Keeps the names of the phases come to.
    #[derive(Default)]
    struct Phases(std::sync::Mutex<Vec<&'static str>>);

    impl Trace for Phases {
        fn event(&self, event: Event) {
            if let Event::Phase(name) = event {
                self.0.lock().unwrap().push(name);
            }
        }
    }

    /// A block 50 x 30 x 20, its edge at x = 0, z = 20 rounded by radius 3 at y = 0, evenly to 3.5 at 0.9,
    /// 3.5 to 28.55 and evenly to 3 at 30: moved in by 1.5 the first piece goes whole, and the hollow is
    /// cut at the far end.
    fn one_piece_gone_and_one_end_cut() -> Brep {
        with_cx(|cx| {
            let size = [50.0, 30.0, 20.0].map(Length::from_mm);
            let b = scx_make::block(&at([0.0; 3]), size, cx).unwrap().body;
            let along = |e: &scx_brep::Edge<'_>| {
                let ends = [e.start(), e.end()].map(scx_brep::Vertex::point);
                ends.iter().all(|p| p.x == 0.0 && p.z == 20.0)
            };
            let e = b.edges().find(along).unwrap();
            let from = [e.start(), e.end()]
                .into_iter()
                .find(|v| v.point().y == 0.0)
                .unwrap();
            let law = scx_blend::EdgeLaw::bspline(
                scx_surface::blend::Measure::Radius,
                scx_surface::blend::LawRound::RollingBall,
                1,
                &[0.0, 0.0, 0.9 / 30.0, 28.55 / 30.0, 1.0, 1.0],
                &[3.0, 3.5, 3.5, 3.0].map(Length::from_mm),
                from.id(),
            );
            let ask = BlendAsk {
                edges: vec![e.id()],
                size: Size::law(law.unwrap()),
                section: Section::Circle,
            };
            blend(&b, &[ask], cx).unwrap().done.body
        })
    }

    /// The offset and the cut run on what the deletion leaves: whatever the deletion took, the cut is
    /// come to, and is made, on a grant larger by that much. Where they run short the deletion's work
    /// is in no report, once.
    #[test]
    fn the_deletion_is_off_the_grant_of_the_offset_and_of_the_cut() {
        let b = one_piece_gone_and_one_end_cut();
        let by = Length::from_mm(-1.5);
        let asks: Vec<_> = b.faces().map(|f| (f.id(), by)).collect();
        let (dropped, source) = with_cx(|cx| {
            let dropped = super::dropped(&b, &asks, cx).unwrap();
            let (source, _) = super::delete(&b, &dropped, cx).unwrap();
            (dropped, source)
        });
        assert_eq!((dropped.faces.len(), dropped.ends.len()), (1, 1));
        let report = &source.report;
        let took = report.work;
        assert!(took > 0);
        let doc = Document::default();
        // what is told or the error's kind, how many phases were come to, and what no report carries
        let run = |deleted: u64, grant: Option<u64>| {
            let source = Done::new(
                source.body.clone(),
                source.changes.clone(),
                Report::empty(deleted),
            );
            let set = Settings::new();
            let set = grant.map_or(set, |g| set.with_budget(g));
            let (mut scratch, stop, phases) = (Scratch::new(), Stop::new(), Phases::default());
            let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &phases);
            let made = super::offset_source(source, &BTreeSet::new(), &dropped.ends, by, &mut cx);
            // counted only: the whole report is the offset's to compose
            let made = made
                .map(|(_, Done { report, .. })| report.work)
                .map_err(|e| e.kind());
            let names = phases.0.into_inner().unwrap();
            (made, names, scratch.unreported())
        };
        let (alone, names, lost) = run(0, None);
        let alone = alone.unwrap();
        assert_eq!((names, lost), (vec!["offset: the cut at a moved end"], 0));
        // the least grant on which the cut is come to, or is made
        let least = |deleted: u64, made: bool| {
            let (mut short, mut enough) = (0, alone + deleted);
            while short + 1 < enough {
                let mid = short.midpoint(enough);
                let (done, names, _) = run(deleted, Some(mid));
                let there = if made {
                    done.is_ok()
                } else {
                    !names.is_empty()
                };
                if there {
                    enough = mid;
                } else {
                    short = mid;
                }
            }
            enough
        };
        let free = [least(0, false), least(0, true)];
        assert!(free[0] < free[1], "{free:?}");
        assert_eq!(free[1], alone);
        for deleted in [took, 1000] {
            assert_eq!(run(deleted, None).0, Ok(alone + deleted));
            for (made, free) in [false, true].into_iter().zip(free) {
                let case = format!("{deleted} before the cut, made: {made}");
                assert_eq!(least(deleted, made), free + deleted, "{case}");
                let (short, _, lost) = run(deleted, Some(free + deleted - 1));
                assert_eq!(short, Err(ErrorKind::Exhausted), "{case}");
                let (_, _, other) = run(0, Some(free - 1));
                assert_eq!(lost, other + deleted, "{case}");
            }
        }
    }
}
