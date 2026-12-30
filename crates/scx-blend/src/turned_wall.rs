// Written for solidcorex. Apache-2.0.
//! A blend whose ends' planes meet before its contact line (row `PF9124`): told of, never refused.
//!
//! Where a side turns out past a picked edge's end by more than the edge runs on through, the blend ends on
//! the turned wall's plane, carried on over the edge. Off the edge that plane leans back along it: at `x` in
//! from a side turned by the angle `a` it stands `x / tan a` back from the end. A blend takes its section
//! between its two ends' planes, clipped to the part, at every size (t2 1299D). Once the planes meet within the
//! section, the contact line on that face is gone and the blend ends short of it: the volume is right, and
//! who asked for a blend between two faces is told that it reaches one of them no more
//! ([`WarningKind::BlendLostContact`]), and up to what size it does.
//!
//! Only where the part is there: the planes meet along a line, and the contact is lost to them where the
//! section takes a point of that line with material beside it, between the planes ([`along`]). Beside a face
//! narrower than that, or over a hole or a notch there, the blend ends on the part's own faces first. What
//! the part does elsewhere is not asked. Where it can't be told whether a contact is lost, or the budget
//! ends first, that is said ([`WarningKind::BlendContactsUnread`]).
//!
//! A curved wall turned out past the end, an arc's say, ends the blend on its tangent plane at the vertex, and
//! is told of alike (t2 1301U). Where a round is asked to follow that wall itself, or the wall's side is not read
//! there, or it is a chamfer's end, no tangent plane tells what the blend reaches: that is said, unless the wall is a
//! cylinder that carried on stops short of the edge's other end over the whole section ([`stops_short`]).

use scx_bodyq::PointClass;
use scx_brep::op::{Cx, Mm, NotHonoured, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, Entity, FaceId};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::carry_on::{Wedge, concave_edge, stopped, stops, wedge_read};
use crate::flat::Flats;
use crate::insert::Blended;
use crate::{BlendAsk, BlendOptions, InsertError, Overflow, Plan, Size, SurfaceExtension};

/// The plane a blend ends on at one end of its edge.
struct End {
    /// How far back along the edge the plane stands, for each unit in along either face.
    back: [f64; 2],
    /// Whether it is a wall's turned out past the end; `None` where that is not read.
    turned: Option<bool>,
    /// The wall it is the plane of, or the plane tangent to it at the vertex; `None` for a square end.
    wall: Option<FaceId>,
    /// Whether that wall is flat.
    flat: bool,
    /// Whether the blend ends on that wall's own curved surface carried on, past the edge's end: `back` is not
    /// its plane then.
    carried: bool,
}

/// What is known of the contact lines of one edge's blend.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Contacts {
    /// None is lost to where the ends' planes meet, or the edge is none this asks of.
    Kept,
    /// The one on this face is, and up to this size it is there; `None` where only that size is not read.
    Lost(FaceId, Option<f64>),
    /// Whether one is lost is not known.
    Unread,
}

/// What stands along a stretch of the line the ends' planes meet in, between the two planes beside it.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Beside {
    /// The part's material.
    Material,
    /// None of it.
    Nothing,
    /// Not read.
    Unread,
}

/// The end of `w`'s edge at its vertex `i`, for no other asked edge there. `None` where the blend ends on
/// no one plane face there.
fn end_of(
    body: &Brep,
    w: &Wedge,
    (i, size, follows): (usize, f64, bool),
    asked: &dyn Fn(EdgeId) -> bool,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<End>, InsertError> {
    let square = End {
        back: [0.0; 2],
        turned: Some(false),
        wall: None,
        flat: true,
        carried: false,
    };
    let Some(&v) = w.vertices.get(i) else {
        return Ok(None);
    };
    let Some(at) = body.vertex(v) else {
        return Ok(None);
    };
    let others: Vec<EdgeId> = at
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| e != w.edge)
        .collect();
    if others.iter().any(|&e| asked(e)) {
        return Ok(None);
    }
    if crate::side_trim::runs_on(body, w.edge, v) {
        return Ok(Some(square));
    }
    let [a, b] = others.as_slice() else {
        return Ok(None);
    };
    let past = |e: EdgeId| -> Vec<FaceId> {
        let fins = body.edge(e).into_iter().flat_map(scx_brep::Edge::fins);
        fins.map(|f| f.face)
            .filter(|f| !w.faces.contains(f))
            .collect()
    };
    let on_b = past(*b);
    let Some(wall) = past(*a).into_iter().find(|f| on_b.contains(f)) else {
        return Ok(None);
    };
    let plane = flats.outward(body, wall, budget, cx)?;
    let flat = plane.is_some();
    // followed, a curved wall ends the blend on its own surface carried on, which no plane bounds
    if follows && !flat && crate::side_trim::clear(body, w.edge, v) {
        let mut carried = false;
        for &foot in &[*a, *b] {
            carried = carried || concave_edge(body, foot, size, budget, cx)? != Some(false);
        }
        if carried {
            return Ok(Some(End {
                back: [0.0; 2],
                turned: None,
                wall: Some(wall),
                flat,
                carried,
            }));
        }
    }
    // else it ends it on its tangent plane at the vertex (t2 1301U)
    let Some(out) = plane.or_else(|| crate::outline::outward_at(body, wall, (v, at.point())))
    else {
        let past_end = crate::side_trim::clear(body, w.edge, v);
        // where the blend ends is not read, then, nor what it reaches
        return Ok(past_end.then_some(End {
            back: [f64::INFINITY; 2],
            turned: None,
            wall: Some(wall),
            flat,
            carried: false,
        }));
    };
    // into the edge from this end
    let into = if i == 0 { w.along } else { w.along * -1.0 };
    let facing = out.dot(into);
    if facing.abs() <= crate::corner::FLUSH {
        return Ok(None);
    }
    // a wall whose foot runs back over the edge covers a part of it, and bounds the blend only there
    // (row PF8917): it is not past the end
    let past_end = facing > 0.0 && crate::side_trim::clear(body, w.edge, v);
    let mut turned = Some(false);
    for &foot in &[*a, *b] {
        if past_end && turned != Some(true) {
            match concave_edge(body, foot, size, budget, cx)? {
                Some(false) => {}
                read => turned = read,
            }
        }
    }
    Ok(Some(End {
        back: w.into.map(|x| -x.dot(out) / facing),
        turned,
        wall: Some(wall),
        flat,
        carried: false,
    }))
}

/// Whether a wall can be turned out past an end of `e`: the edge runs on through neither smoothly nor
/// between convex edges alone.
fn may_turn(body: &Brep, e: EdgeId) -> bool {
    let ends = body.edge(e).into_iter().flat_map(scx_brep::Edge::ends);
    ends.filter_map(|v| body.vertex(v)).any(|at| {
        let v = at.id();
        let mut others = at.edges().map(scx_brep::Edge::id).filter(|&o| o != e);
        others.any(|o| !crate::side_trim::convex(body, o, v))
            && !crate::side_trim::runs_on(body, e, v)
    })
}

/// The part of its size at which a blend first takes a point of its section, whose shares of the two legs are
/// `at`: the smallest `f` whose section, `f` of the whole one, holds it.
///
/// Between its contacts a chamfer, a ball round and a conic are each one conic tangent to both faces: with
/// `x` and `y` a point's shares of the legs, `(1 - x - y)^2 = k x y`, where `k` is 0 for the chord,
/// `2 (1 - cos)` of the angle between the faces for the circle and `(2 rho / (1 - rho))^2` for a conic.
/// `f` of it passes `at` where `f = x + y + sqrt(k x y)`. `None` for a point off both faces of a section of
/// another kind, whose curve is not read; on a face every section reaches as far as its contact.
fn first_taken(section: Section, cosine: f64, at: [f64; 2]) -> Option<f64> {
    let [x, y] = at.map(|v| v.max(0.0));
    let k = match section {
        _ if x * y == 0.0 => 0.0,
        Section::Chord => 0.0,
        Section::Circle => 2.0 * (1.0 - cosine),
        Section::Conic(rho) => {
            let r = 2.0 * rho.get() / (1.0 - rho.get());
            r * r
        }
        _ => return None,
    };
    Some(x + y + (k * x * y).sqrt())
}

/// Where the line `back . x = room` crosses the triangle of the section's corner and its two `legs`: the
/// places, in along either face, at which the band between the two ends' planes has no length left. `None`
/// where the whole triangle leaves it some.
fn gone(back: [f64; 2], legs: [f64; 2], room: f64) -> Option<[[f64; 2]; 2]> {
    let [ga, gb] = [back[0] * legs[0], back[1] * legs[1]];
    let along_a = (ga >= room).then(|| [legs[0] * room / ga, 0.0]);
    let along_b = (gb >= room).then(|| [0.0, legs[1] * room / gb]);
    let across = || {
        let t = ((ga - room) / (ga - gb)).clamp(0.0, 1.0);
        [legs[0] * (1.0 - t), legs[1] * t]
    };
    match (along_a, along_b) {
        (Some(a), Some(b)) => Some([a, b]),
        (Some(a), None) => Some([a, across()]),
        (None, Some(b)) => Some([across(), b]),
        (None, None) => None,
    }
}

/// Whether the part has material beside `at`, a point of its line inside a stretch, in the angle between the
/// two ends' planes, which opens from the line to the edge's vertices `ends`.
///
/// Inside a region that is the region's. The line may lie in a face or along an edge of the part: a square
/// end's own face holds it, as does the wall of a notch flush with it. The part beside it is then what lies
/// under the plane faces there, all of them at a convex edge and any at a concave one.
fn beside(
    body: &Brep,
    (at, along): (Point3, Vec3),
    ends: [Point3; 2],
    size: f64,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Beside, InsertError> {
    let read = scx_bodyq::classify_witness_under(body, at, cx.settings.proofs, budget, cx.stop);
    let (faces, concave) = match read {
        Ok(PointClass::In(r)) => {
            let solid = body.region(r).is_some_and(scx_brep::Region::is_solid);
            return Ok(if solid {
                Beside::Material
            } else {
                Beside::Nothing
            });
        }
        Ok(PointClass::On(Entity::Face(f))) => (vec![f], false),
        Ok(PointClass::On(Entity::Edge(e))) => {
            let fins = body.edge(e).into_iter().flat_map(scx_brep::Edge::fins);
            let faces: Vec<FaceId> = fins.map(|f| f.face).collect();
            let Some(concave) = concave_edge(body, e, size, budget, cx)? else {
                return Ok(Beside::Unread);
            };
            if faces.len() != 2 {
                return Ok(Beside::Unread);
            }
            (faces, concave)
        }
        Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
        Ok(_) | Err(_) => return Ok(Beside::Unread),
    };
    // the angle's two sides, across the line, and the way midway between them
    let across = ends.map(|end| {
        let to = end - at;
        let (_, unit) = (to - along * to.dot(along)).length_and_unit()?;
        Some(Vec3::from(unit))
    });
    let [Some(one), Some(two)] = across else {
        return Ok(Beside::Unread);
    };
    let middle = one + two;
    // of each face, whether the angle is all outside it, and whether its middle is under it
    let mut outside = Vec::with_capacity(faces.len());
    let mut under = Vec::with_capacity(faces.len());
    for f in faces {
        let Some(out) = flats.outward(body, f, budget, cx)? else {
            return Ok(Beside::Unread);
        };
        if out.dot(along).abs() > crate::corner::FLUSH {
            return Ok(Beside::Unread);
        }
        let sides = [out.dot(one), out.dot(two)];
        outside.push(sides.iter().all(|s| *s >= -crate::corner::FLUSH));
        under.push(out.dot(middle) < -crate::corner::FLUSH);
    }
    let any = |of: &[bool]| of.iter().any(|x| *x);
    let all = |of: &[bool]| of.iter().all(|x| *x);
    Ok(if concave || outside.len() == 1 {
        // (an angle not all outside a face is under it in part)
        if all(&outside) {
            Beside::Nothing
        } else {
            Beside::Material
        }
    } else if any(&outside) {
        Beside::Nothing
    } else if all(&under) {
        Beside::Material
    } else {
        Beside::Unread
    })
}

/// The stretches of the segment `line` longer than the part's resolution, each by its two ends' shares of the way
/// and what stands [`beside`] it: between the places the segment meets the part's faces that is one
/// thing, read at the middle. A flat face is met by its plane within the face's box: a place outside its
/// trim parts a stretch into two alike. Where a face is not read the whole segment is not.
fn along(
    body: &Brep,
    line: [Point3; 2],
    (ends, size): ([Point3; 2], f64),
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<([f64; 2], Beside)>, InsertError> {
    let [from, to] = line;
    let tol = body.resolution().approx().mm();
    let unread = || Ok(vec![([0.0, 1.0], Beside::Unread)]);
    let Some((long, unit)) = (to - from).length_and_unit() else {
        return Ok(Vec::new());
    };
    if long <= tol {
        return Ok(Vec::new());
    }
    let unit = Vec3::from(unit);
    let Some(reach) = Extent3d::spanning(from, to) else {
        return unread();
    };
    let near = 2.0 * body.resolution().zone().mm();
    let mut cuts = vec![long];
    for f in body.faces() {
        if f.bounding_box()
            .is_some_and(|b| b.are_disjoint(&reach, near))
        {
            continue;
        }
        if let Some(plane) = flats.plane(body, f.id(), 0, budget, cx)? {
            let up = Vec3::from(plane.frame().z());
            let [a, b] = [from, to].map(|p| up.dot(p - plane.frame().origin()));
            // (a face the segment lies in, or beside, has no one place)
            if (a.abs() > tol || b.abs() > tol) && a * b <= 0.0 {
                cuts.push(long * a / (a - b));
            }
            continue;
        }
        match scx_bodyq::face_line_hits(body, f.id(), from, unit, budget, cx.stop) {
            Ok(hits) => cuts.extend(hits.iter().map(|h| h.t).filter(|t| *t > 0.0 && *t < long)),
            Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
            Err(_) => return unread(),
        }
    }
    cuts.sort_by(f64::total_cmp);
    let mut read = Vec::new();
    let mut a = 0.0;
    // (a cut within the resolution of the one before is the same cut)
    for b in cuts {
        if b - a <= tol {
            continue;
        }
        let middle = from + unit * (0.5 * (a + b));
        let what = beside(body, (middle, unit), ends, size, flats, budget, cx)?;
        read.push(([a / long, b / long], what));
        a = b;
    }
    Ok(read)
}

/// `made`, the blend of `asks` on `body`, told of each contact line its ends' planes meet before (the module
/// docs). The work is charged to what `spent`, the blend's own, left of the operation's budget, and is
/// in the report. A budget that ends in the read takes nothing from the blend, and is told of.
///
/// # Errors
///
/// [`InsertError::Stopped`].
// perf: PF9124: on every edge asked: whether the edges at its ends are convex. Only where one is not: the
// edge's faces and its ends' (a NURBS one proved flat); one line against the body's faces near it, and a point in it for
// each stretch between them, only where the ends' planes meet within the section
pub(crate) fn noted(
    body: &Brep,
    asks: &[BlendAsk],
    mut made: Blended,
    (spent, opts): (u64, &BlendOptions),
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut budget = cx.budget();
    budget.record(spent);
    let asked = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    let mut flats = Flats::default();
    let mut found = Vec::new();
    for (ask, &e) in asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |e| (a, e)))
    {
        // a chamfer ends on a curved wall carried on, and a round where it is asked to or said to
        // (`EndFollowsFace`)
        let asked_to = |v| {
            let listed = &opts.edge_extensions;
            crate::corner::extension_at(opts.surface_extension, listed, e, v)
                .is_some_and(SurfaceExtension::follows)
        };
        // the contacts are read edge by edge: one end asked to follow is enough
        let follows = (body.edge(e)).is_some_and(|x| x.ends().into_iter().any(asked_to))
            || ask.section == Section::Chord
            || made.done.report.warnings.iter().any(|w| {
                let on_face = matches!(
                    w.kind,
                    WarningKind::PickNotHonoured {
                        why: NotHonoured::EndFollowsFace { .. }
                            | NotHonoured::EndNotVerified { .. },
                        ..
                    }
                );
                w.entity == Entity::Edge(e) && on_face
            });
        let kind = match contacts(body, (ask, e, follows), &asked, &mut flats, &mut budget, cx) {
            Ok(Contacts::Kept) => continue,
            Ok(Contacts::Lost(face, up_to)) => WarningKind::BlendLostContact {
                face,
                up_to: up_to.map(Mm::new),
            },
            Ok(Contacts::Unread) => WarningKind::BlendContactsUnread,
            Err(e) if e.kind() == ErrorKind::Exhausted => WarningKind::BlendContactsUnread,
            Err(stopped) => return Err(stopped),
        };
        found.push(Warning {
            entity: Entity::Edge(e),
            kind,
        });
    }
    // the charge a budget ends at is recorded, and was not granted
    let work = (budget.used().min(budget.limit())).saturating_sub(spent);
    cx.scratch.note_charged(work);
    let report = &mut made.done.report;
    report.work += work;
    if !found.is_empty() {
        report.warnings.extend(found);
        report.warnings.sort();
        report.warnings.dedup();
    }
    Ok(made)
}

/// A blend between two planes whose two ends are planes, one or both a wall's turned out.
struct Between {
    /// The edge and its faces.
    w: Wedge,
    /// How far in along either face the section reaches.
    legs: [f64; 2],
    /// The cosine of the angle between the faces.
    cosine: f64,
    /// Its ends, at the edge's start and its end.
    ends: [End; 2],
    /// How far the two planes close on each other along the edge, for each unit in along either face.
    back: [f64; 2],
}

/// The blend of `edge` by `ask` between its ends' planes, `follows` where a round is asked to end on a
/// curved wall itself. `None` for an edge not between two planes, a concave one, a size by a law, another
/// asked edge at an end, or ends neither of which is on a wall turned out.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
fn between(
    body: &Brep,
    (ask, edge, follows): (&BlendAsk, EdgeId, bool),
    asked: &dyn Fn(EdgeId) -> bool,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Between>, InsertError> {
    if matches!(ask.size, Size::Law(_)) || !may_turn(body, edge) {
        return Ok(None);
    }
    let size = ask.size.scale().mm();
    // (a NURBS face proved a plane is read on it, as the ends are)
    let read = wedge_read(
        body,
        edge,
        size,
        |f, b| flats.outward(body, f, b, cx),
        budget,
        cx,
    )?;
    let Some(w) = read.filter(|w| !w.concave) else {
        return Ok(None);
    };
    let cosine = w.into[0].dot(w.into[1]);
    let angle = fmath::acos(cosine.clamp(-1.0, 1.0));
    let legs = match &ask.size {
        Size::Radius(r) => [r.mm() / fmath::tan(0.5 * angle); 2],
        size => match size.setbacks(edge, w.faces, angle) {
            Ok(Some(b)) => b,
            _ => return Ok(None),
        },
    };
    if !legs.iter().all(|l| l.is_finite() && *l > 0.0) {
        return Ok(None);
    }
    let ends = [
        end_of(body, &w, (0, size, follows), asked, flats, budget, cx)?,
        end_of(body, &w, (1, size, follows), asked, flats, budget, cx)?,
    ];
    let [Some(near), Some(far)] = ends else {
        return Ok(None);
    };
    if near.turned == Some(false) && far.turned == Some(false) {
        return Ok(None);
    }
    let back = [near.back[0] + far.back[0], near.back[1] + far.back[1]];
    Ok(Some(Between {
        w,
        legs,
        cosine,
        ends: [near, far],
        back,
    }))
}

/// The end of the first blend of `plan` whose two ends' planes meet before its contact line on a face: that
/// line has no length on the face, so no loop of rails closes the blend's own, and a rail run out to the one end's plane is
/// past the other's (row `PF9282`). The crease trim takes the region between the two planes from the body
/// as it stands ([`crate::crease`]). `None` where every contact line is left some length, and in a plan the trim
/// does not cut.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
// perf: PF9282: [`between`] for every edge of a plan that comes here
pub(crate) fn ends_meet(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Overflow>, InsertError> {
    let asked = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    let mut flats = Flats::default();
    for (chain, planned) in plan.chains().iter().enumerate() {
        let ([link], Some(ask)) = (planned.chain().links(), asks.get(planned.ask())) else {
            continue;
        };
        // (the crease trim takes no conic)
        if !matches!(ask.section, Section::Chord | Section::Circle) {
            continue;
        }
        // (a pair a support's seam parts, row PF7118, is left to the routes that follow)
        let Some(e) = link.pieces().single() else {
            continue;
        };
        let Some(b) = between(body, (ask, e, false), &asked, &mut flats, budget, cx)? else {
            continue;
        };
        // (beside a curved wall the routes that end a round on its tangent plane take it)
        if b.ends.iter().any(|x| !x.flat) {
            continue;
        }
        let room = (b.w.end - b.w.start).length() - body.resolution().zone().mm();
        if gone(b.back, b.legs, room).is_none() {
            continue;
        }
        let mut ends = b.w.vertices.into_iter().zip(&b.ends);
        let turned =
            ends.find_map(|(v, end)| Some((v, end.wall.filter(|_| end.turned == Some(true))?)));
        if let Some((vertex, face)) = turned
            && crate::crease::crease_shaped(body, plan, cx.doc.resolution().approx().mm())
        {
            return Ok(Some(Overflow::End {
                chain,
                vertex,
                face,
                met: None,
            }));
        }
    }
    Ok(None)
}

/// Whether the one end of `b` carried on over a cylinder is shown to stop before the other end's plane, over the
/// whole section there: that end's triangle and the edge all lie on the blend's side of the cylinder, by more than
/// the zone, so both contact lines have some length. `false` for any other wall, two such ends, and where it
/// is not shown.
fn stops_short(body: &Brep, b: &Between) -> bool {
    let w = &b.w;
    let (end, other, from, at, into) = match &b.ends {
        [end, other] if end.carried => (end, other, w.start, w.end, w.along),
        [other, end] => (end, other, w.end, w.start, w.along * -1.0),
    };
    let wall = end.wall.and_then(|f| body.face(f));
    let Some(Surface::Cylinder(c)) = wall.map(scx_brep::Face::surface) else {
        return false;
    };
    if other.carried || !other.flat || other.turned.is_none() {
        return false;
    }
    let (origin, axis) = (c.frame().origin(), Vec3::from(c.frame().z()));
    let off = |p: Point3| {
        let d = p - origin;
        d - axis * d.dot(axis)
    };
    let foot = |k: usize| {
        let (way, leg, back) = (w.into.get(k)?, b.legs.get(k)?, other.back.get(k)?);
        Some(off(at + *way * *leg - into * (back * leg)))
    };
    let (Some(one), Some(two)) = (foot(0), foot(1)) else {
        return false;
    };
    let ends = [off(at), one, two];
    let (radius, zone) = (c.radius().mm(), body.resolution().zone().mm());
    // which side the edge leaves the wall to: the distance from the axis is convex, so inside the cylinder the three
    // corners hold the triangle and the edge, and outside a plane past the cylinder does
    let leaves = off(from).dot(into);
    if leaves < 0.0 {
        return ends.iter().all(|p| p.length() < radius - zone);
    }
    let middle = ends[0] + ends[1] + ends[2];
    let Some(way) = middle.normalized() else {
        return false;
    };
    leaves > 0.0 && ends.iter().all(|p| p.dot(way.as_vec()) > radius + zone)
}

/// Whether the blend of `edge` by `ask` loses a contact line where its ends' planes meet, on which face, and the
/// size up to which it has one. It is asked of an edge between two planes, of a fixed size, with no
/// other asked edge at its ends, one of which is on a wall turned out.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
fn contacts(
    body: &Brep,
    (ask, edge, follows): (&BlendAsk, EdgeId, bool),
    asked: &dyn Fn(EdgeId) -> bool,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Contacts, InsertError> {
    let Some(b) = between(body, (ask, edge, follows), asked, flats, budget, cx)? else {
        return Ok(Contacts::Kept);
    };
    if b.ends.iter().any(|end| end.carried) {
        return Ok(if stops_short(body, &b) {
            Contacts::Kept
        } else {
            Contacts::Unread
        });
    }
    let size = ask.size.scale().mm();
    let Between {
        w,
        legs,
        cosine,
        ends: [near, far],
        back,
    } = b;
    // the two planes meet along a line; where it runs in the part, within the section, the blend ends
    // there (a contact no longer than the zone is none)
    let long = (w.end - w.start).length();
    let room = long - body.resolution().zone().mm();
    if gone(back, legs, room).is_none() {
        return Ok(Contacts::Kept);
    }
    if near.turned.is_none() || far.turned.is_none() {
        return Ok(Contacts::Unread);
    }
    // over twice the section: at a size just past the first loss the line is only grazed
    let Some([from, to]) = gone(back, legs.map(|l| 2.0 * l), long) else {
        return Ok(Contacts::Kept);
    };
    let place = |[a, b]: [f64; 2]| {
        let off = a * near.back[0] + b * near.back[1];
        w.start + w.along * off + w.into[0] * a + w.into[1] * b
    };
    let [f0, f1] = w.faces;
    let face = if back[1] * legs[1] > back[0] * legs[0] {
        f1
    } else {
        f0
    };
    let line = [from, to].map(place);
    let read = along(body, line, ([w.start, w.end], size), flats, budget, cx)?;
    // the size a stretch is first taken at is least at one of its ends: `x + y` is linear along it and
    // `sqrt(k x y)` concave. No section takes a point before the chord does, at `x + y`, so what is not read
    // is not lost before that.
    let (mut first, mut maybe) = (f64::INFINITY, f64::INFINITY);
    for (ends, what) in read {
        for t in ends {
            let share = |a: f64, b: f64, leg: f64| (a * (1.0 - t) + b * t) / leg;
            let at = [
                share(from[0], to[0], legs[0]),
                share(from[1], to[1], legs[1]),
            ];
            match (what, first_taken(ask.section, cosine, at)) {
                (Beside::Nothing, _) => {}
                (Beside::Material, Some(f)) => first = first.min(f),
                _ => maybe = maybe.min(at[0] + at[1]),
            }
        }
    }
    // (a contact no longer than the zone is none)
    let lost = |f: f64| f * room < long;
    Ok(if lost(first) {
        Contacts::Lost(face, (first <= maybe).then_some(first * size))
    } else if lost(maybe) {
        Contacts::Unread
    } else {
        Contacts::Kept
    })
}

#[cfg(test)]
mod tests;
