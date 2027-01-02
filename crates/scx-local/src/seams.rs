// Written for solidcorex. Apache-2.0.
//! The seam step of the face replacement (research 80 `SE1d`, the seam proposal researched
//! by N3MI): [`replace_faces`](crate::replace_faces), and through it
//! [`move_faces`](crate::move_faces) and the offset of faces.
//!
//! Before the faces are replaced, each face that keeps its surface, meets a replaced face
//! along an edge and wraps about its axis has its seam turned clear of its own loops
//! ([`Region::Loops`]): a loop the replacement moves across that seam then stays inside one
//! period of the face. After the replacement the faces it kept turn back ([`turn_back_past`]).
//!
//! Only those neighbours are asked: a face no replaced face meets keeps its loops, so its
//! seam needs no room. A neighbour whose seam already sits clear pays the hull test alone.
//! A face the step cannot place or turn (no gap, a pole or apex the bound does not clear, a
//! rim of several edges) is left on its input seam, and the replacement runs on it as it did
//! before the step: any refusal is the replacement's own.
//!
//! A replaced face normally takes its supplied seam. Two joined ruling seams
//! at an eccentric rim need the same vertex (see [`fixed_rulings`]).

use std::collections::{BTreeMap, BTreeSet};

use crate::error::LocalError;
use crate::replace::{ReplaceRefusal, Verdict};
use crate::runs_on::Meter;
use scx_brep::op::{Cx, Done};
use scx_brep::seam::{
    Hull, Region, SeamRoom, Turned, cut_frame, or_left, seam_frame, seam_room, seam_room_beside,
    seam_room_clear_of, turn_back_past, turn_seam, turn_seam_fitting,
};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Face, FaceId};
use scx_curve::{Curve, CurveError, enclosure_units};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::trig::Trig;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cone, CurveSurfaceHit, Plane, Surface, intersect_curve};

pub(crate) mod ball;
mod net;
pub(crate) mod poles;
mod rim;

/// A complete band with one straight seam and two closed rims.
/// At a junction between two such walls, the seam of the fixed wall
/// determines the start of the section, not the old seam azimuth of
/// the wall being moved. A plane cap imposes no such constraint.
fn fixed_rulings<'a>(
    body: &'a Brep,
    face: Face<'a>,
    moved: &BTreeMap<FaceId, Surface>,
) -> Option<Vec<(&'a Curve, Point3)>> {
    let [lp] = &face.record().loops[..] else {
        return None;
    };
    if lp.uses.len() != 4 || !wraps(face) {
        return None;
    }
    let mut lines = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        let [a, b] = e.ends();
        if a != b {
            if !e.fins().all(|f| f.face == face.id())
                || !matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            {
                return None;
            }
            continue;
        }
        let peer = e.fins().find(|f| f.face != face.id())?.face;
        let other = body.face(peer)?;
        if matches!(other.surface(), Surface::Plane(_)) {
            continue;
        }
        if moved.contains_key(&peer)
            || !matches!(other.surface(), Surface::Cylinder(_) | Surface::Cone(_))
        {
            return None;
        }
        let junction = body.vertex(a)?;
        if junction.edges().count() != 3 {
            return None;
        }
        let seam = junction.edges().find(|edge| {
            edge.id() != e.id() && edge.fins().len() == 2 && edge.fins().all(|f| f.face == peer)
        })?;
        let EdgeShape::Curve {
            curve: curve @ Curve::Line(_),
            ..
        } = seam.shape()
        else {
            return None;
        };
        lines.push((curve, junction.point()));
    }
    (!lines.is_empty()).then_some(lines)
}

/// A cone can have a different radius at each junction. The same
/// angular discrepancy must be within tolerance at both, regardless
/// of loop order. Keep the ray from the wider end. A moved wall takes this
/// ray for its seam; without one it keeps its own.
#[must_use]
pub fn common_ray(a: (Vec3, f64), b: (Vec3, f64), tol: f64) -> Option<(Vec3, f64)> {
    let wide = if a.1 >= b.1 { a } else { b };
    ((a.0 - b.0).length() * wide.1 <= tol).then_some(wide)
}

/// Make both ruling seams end at the same vertex. Intersect the fixed
/// line with the new support by the same rule that places the vertex,
/// then turn the moving chart to that ray before tracing the section.
/// A single seam must serve both ends of the band.
pub(crate) fn align_rims(
    work: &mut crate::replace::Work<'_, '_>,
    with: &[(FaceId, Surface)],
) -> Result<(), LocalError> {
    let body = work.body;
    let mut corners = None;
    let size = body.bounding_box().map_or(0.0, |b| {
        let ends = b.corners();
        ends.iter().fold(0.0_f64, |m, p| m.max(p.to_vec().length()))
    });
    'wall: for (id, new) in with {
        let Some(face) = body.face(*id) else { continue };
        let frame = match (face.surface(), new) {
            (Surface::Cylinder(_), Surface::Cylinder(c)) => c.frame(),
            (Surface::Cone(_), Surface::Cone(c)) => c.frame(),
            _ => continue,
        };
        // An axis off by more than rounding takes the seam off the fixed one: a move under the
        // tolerance is turned too, or the band's ends stand that far off the shared vertex.
        let still = rounding_of_copies(size.max(frame.origin().to_vec().length())).mm();
        if !work.new.contains_key(id) || coaxial(face.surface(), new, still) {
            continue;
        }
        let Some(lines) = fixed_rulings(body, face, &work.new) else {
            continue;
        };
        let mut target = None;
        let axis = frame.z().as_vec();
        for (line, old) in lines {
            let bounds = if let Some(b) = corners {
                b
            } else {
                let Some(b) = unless_spent(work.work_box(&BTreeSet::new()))? else {
                    return Ok(());
                };
                corners = Some(b);
                b
            };
            // A hit that is not read leaves the wall to the replacement, whose refusal it is.
            let Some(Some(point)) = unless_spent(work.hit(line, new, old, &bounds))? else {
                continue 'wall;
            };
            let v = point - frame.origin();
            // Square to the axis twice over: far along a slim wall the first leaves a
            // rounding of the height, more than a frame takes.
            let square = |v: Vec3| (v - axis * v.dot(axis)).length_and_unit();
            let Some((r, x)) = square(v) else {
                continue 'wall;
            };
            let Some((_, x)) = square(x.as_vec()) else {
                continue 'wall;
            };
            let x = x.as_vec();
            if r <= work.tol || (old - frame.origin()).dot(x) <= work.tol {
                continue 'wall;
            }
            target = match target {
                None => Some((x, r)),
                Some(previous) => {
                    let Some(shared) = common_ray(previous, (x, r), work.tol) else {
                        continue 'wall;
                    };
                    Some(shared)
                }
            };
        }
        // The supplied seam already ends at every fixed one: read at the wider rim, as
        // the two rays are.
        let turned = target.filter(|&(x, r)| (x - frame.x().as_vec()).length() * r > still);
        if let Some(surface) = turned.and_then(|(x, _)| with_seam(new, x)) {
            work.new.insert(*id, surface);
            // A rigid carry would put the old seam back. Reintersect
            // this wall instead, including its other rim.
            if let Some(held) = &mut work.carry {
                held.faces.remove(id);
            }
        }
    }
    Ok(())
}

/// A body with its asked faces' seams turned clear of their loops.
pub(crate) struct Cleared {
    /// The turned body.
    pub(crate) body: Brep,
    changes: Changes,
    turned: Vec<Turned>,
}

/// Whether `face` lies on a surface a rotation turns and wraps about its axis: one of its
/// edges bounds it twice (its seam).
fn wraps(face: Face<'_>) -> bool {
    if !matches!(
        face.surface(),
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    ) {
        return false;
    }
    let mut seen = BTreeSet::new();
    let mut uses = face.record().loops.iter().flat_map(|l| l.uses.iter());
    uses.any(|u| !seen.insert(u.edge))
}

/// The faces outside `replaced` that share an edge with one in it and wrap.
fn neighbours(body: &Brep, replaced: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    let mut out = BTreeSet::new();
    for &f in replaced {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            let Some(edge) = body.edge(u.record().edge) else {
                continue;
            };
            for fin in edge.fins() {
                if !replaced.contains(&fin.face) && !out.contains(&fin.face) {
                    out.insert(fin.face);
                }
            }
        }
    }
    out.retain(|&g| body.face(g).is_some_and(wraps));
    out
}

/// The surface `with` gives each of its faces, the first where it names one twice.
fn surfaces(with: &[(FaceId, Surface)]) -> BTreeMap<FaceId, &Surface> {
    with.iter().rev().map(|(f, s)| (*f, s)).collect()
}

/// `body` with the seam of every wrapping neighbour of `replaced` turned clear of the face's
/// loops, and of the lens its new loop will cut off ([`lens`]) or of what its moved rim loses
/// ([`rim::passed`]), where one is to turn; `None`
/// where none is (the replacement runs on `body`). `with` are the replaced faces' new
/// surfaces.
///
/// # Errors
///
/// As [`room`].
pub(crate) fn clear(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Option<Cleared>, LocalError> {
    let mut budget = cx.budget();
    let made = clear_on(
        body,
        with,
        replaced,
        &mut Meter::new(&mut budget, cx.stop),
        cx,
    );
    // the balls' reading, which no report carries
    let spent = budget.used().min(budget.limit());
    cx.scratch.note_unreported(spent);
    made
}

/// [`clear`], the balls read on `meter`.
fn clear_on(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    meter: &mut Meter<'_>,
    cx: &Cx<'_>,
) -> Result<Option<Cleared>, LocalError> {
    let mut draft = None;
    let mut turned = Vec::new();
    let res = cx.doc.resolution();
    // the surface each face is given, the first where there are several: read once there is a ball
    let mut given: Option<BTreeMap<FaceId, &Surface>> = None;
    for g in neighbours(body, replaced) {
        // A ball whose seam is laid again needs no room for the old one.
        if let Some(face) = body.face(g)
            && matches!(face.surface(), Surface::Sphere(_))
        {
            if given.is_none() {
                meter.spend(with.len())?;
            }
            let to = given.get_or_insert_with(|| surfaces(with));
            if ball::lifted(body, face, |f| to.get(&f).copied(), res, meter)?.is_some() {
                continue;
            }
        }
        let Some(room) = room(body, g, with, replaced, cx)? else {
            continue;
        };
        // A refused turn leaves the draft as it was: the face keeps its input seam.
        if let Ok(t) = or_left(
            turn_seam(draft.get_or_insert_with(|| body.edit()), g, &room, cx.doc),
            cx.trace,
        ) {
            turned.push(t);
        }
    }
    if turned.is_empty() {
        return Ok(None);
    }
    let finished = draft.and_then(|d| d.finish(cx.doc).ok());
    Ok(finished.map(|(body, changes)| Cleared {
        body,
        changes,
        turned,
    }))
}

/// The turn that clears the seam of wrapping neighbour `g` of its loops and of what the
/// replacement takes from the face: the lens its new loop cuts off ([`lens`]), or else what
/// its moved rim loses ([`rim::passed`]). `None` where the seam stays. Both are read on one
/// budget, the operation's for this face.
///
/// # Errors
///
/// [`LocalError::Stopped`], or the spent budget's cause ([`LocalError::spent`]): not an
/// answer that nothing is cut away. Whatever else is not read leaves the loops alone to say.
fn room(
    body: &Brep,
    g: FaceId,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<Option<SeamRoom>, LocalError> {
    let Some(face) = body.face(g) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    let uses = Uses::read(body, face, &mut budget, cx.stop)?;
    let room = if let Some(band) = lens(body, g, &uses, with, replaced, &mut budget, cx)? {
        seam_room_clear_of(body, g, &band)
    } else if let Some(band) = rim::passed(body, g, &uses, with, replaced, &mut budget, cx)? {
        seam_room_beside(body, g, &band)
    } else {
        seam_room(body, g, &Region::Loops)
    };
    Ok(or_left(room, cx.trace)
        .ok()
        .filter(|r| matches!(r, SeamRoom::Turn { .. })))
}

/// The edges of a wrapping face, its loops counted once for every reader of [`room`].
struct Uses {
    /// The edges its loops use once, in their order.
    once: Vec<EdgeId>,
    /// The edges they use more than once: its seams.
    seams: Vec<EdgeId>,
    /// The faces on those edges.
    beside: BTreeSet<FaceId>,
}

impl Uses {
    /// The uses of `face`, a unit of `budget` each.
    ///
    /// # Errors
    ///
    /// As [`turn`].
    fn read(
        body: &Brep,
        face: Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LocalError> {
        let mut order = Vec::new();
        let mut times: BTreeMap<EdgeId, u32> = BTreeMap::new();
        let mut beside = BTreeSet::new();
        for u in face.record().loops.iter().flat_map(|l| l.uses.iter()) {
            turn(budget, stop)?;
            let seen = times.entry(u.edge).or_insert(0);
            *seen += 1;
            if *seen == 1 {
                order.push(u.edge);
                beside.extend(
                    body.edge(u.edge)
                        .iter()
                        .flat_map(|e| e.fins())
                        .map(|n| n.face),
                );
            }
        }
        let (once, seams) = order
            .into_iter()
            .partition(|e| times.get(e).is_some_and(|&n| n == 1));
        Ok(Self {
            once,
            seams,
            beside,
        })
    }
}

/// One turn of a loop over a face's edges or the asked surfaces: polls `stop` and charges a
/// unit.
///
/// # Errors
///
/// [`LocalError::Stopped`], or the spent budget's cause ([`LocalError::spent`]).
pub(crate) fn turn(budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    budget.charge(1).map_err(CurveError::from)?;
    Ok(())
}

/// `read`, `None` where it is refused; a stop or a spent budget is passed on.
fn unless_spent<T, E: Into<LocalError>>(read: Result<T, E>) -> Result<Option<T>, LocalError> {
    match read.map_err(Into::into) {
        Ok(t) => Ok(Some(t)),
        Err(e) if e.spent() => Err(e),
        Err(_) => Ok(None),
    }
}

/// A body with its seams turned, and the replaced faces' new surfaces turned with them.
pub(crate) type Aligned = (Cleared, Vec<(FaceId, Surface)>);

/// [`clear`] for the replacement's second try (the pin's `local_operation_for_thread`,
/// `Attempt::SeamsTurnedClear`, row PF4886): the wrapping neighbours as [`clear`] turns them,
/// and each replaced face on a cylinder or cone that wraps and whose new surface is a
/// cylinder or cone on the same axis turned clear of its loops and its rims' features too
/// ([`Region::Features`], the pin's `shell_seams::placement` as `clear_cone_seams` asks it
/// for a moving face with a seam edge), its new surface turned with it so that its seam lies
/// where the face's does (the pin's `align_replacement`). `with` again with those new
/// surfaces; `None` where no replaced face turns (the pin's attempt then returns without
/// running: nothing would differ from the first).
///
/// # Errors
///
/// As [`room`].
pub(crate) fn clear_moving(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<Option<Aligned>, LocalError> {
    let mut draft = body.edit();
    let mut turned = Vec::new();
    let mut aligned = with.to_vec();
    let mut moved_any = false;
    let mut budget = cx.budget();
    for (f, new) in &mut aligned {
        if !replaced.contains(f) {
            continue;
        }
        let Some(face) = body.face(*f) else { continue };
        if !wraps(face) || !coaxial(face.surface(), new, body.resolution().zone().mm()) {
            continue;
        }
        let Ok(room @ SeamRoom::Turn { .. }) =
            or_left(seam_room(body, *f, &Region::Features), cx.trace)
        else {
            continue;
        };
        // A refused turn leaves the draft as it was: the face keeps its input seam.
        let Ok(t) = or_left(
            turn_seam_fitting(&mut draft, *f, &room, cx.doc, &mut budget, cx.stop),
            cx.trace,
        ) else {
            continue;
        };
        let Some(seam) = draft
            .face(*f)
            .and_then(|g| seam_frame(g.surface(), *f).ok())
            .map(|fr| fr.x())
        else {
            continue;
        };
        let Some(turned_new) = with_seam(new, seam.as_vec()) else {
            continue;
        };
        *new = turned_new;
        turned.push(t);
        moved_any = true;
    }
    if !moved_any {
        return Ok(None);
    }
    for g in neighbours(body, replaced) {
        let Some(room) = room(body, g, with, replaced, cx)? else {
            continue;
        };
        if let Ok(t) = or_left(turn_seam(&mut draft, g, &room, cx.doc), cx.trace) {
            turned.push(t);
        }
    }
    let finished = draft.finish(cx.doc).ok();
    Ok(finished.map(|(body, changes)| {
        let cleared = Cleared {
            body,
            changes,
            turned,
        };
        (cleared, aligned)
    }))
}

/// Whether `old` and `new` are cylinders or cones on one axis line: parallel axes (the pin's
/// `1e-9` on the cross of the unit axes) and `new`'s origin within `tol` of `old`'s axis.
fn coaxial(old: &Surface, new: &Surface, tol: f64) -> bool {
    let frame = |s: &Surface| match s {
        Surface::Cylinder(c) => Some(*c.frame()),
        Surface::Cone(c) => Some(*c.frame()),
        _ => None,
    };
    let (Some(a), Some(b)) = (frame(old), frame(new)) else {
        return false;
    };
    let z = a.z().as_vec();
    z.cross(b.z().as_vec()).length() <= 1e-9 && (b.origin() - a.origin()).cross(z).length() <= tol
}

/// Cylinder or cone `s` with its seam turned about its axis to run along `x` (the pin's
/// `align_replacement`): the same point set. `None` for another surface, or an `x` along the
/// axis.
fn with_seam(s: &Surface, x: Vec3) -> Option<Surface> {
    match s {
        Surface::Cylinder(c) => {
            let frame =
                scx_num::frame::Frame::from_axes(c.frame().origin(), x, c.frame().z().as_vec())
                    .ok()?;
            Some(Surface::Cylinder(
                scx_surface::Cylinder::new(frame, c.radius(), c.sense()).ok()?,
            ))
        }
        Surface::Cone(c) => {
            let frame =
                scx_num::frame::Frame::from_axes(c.frame().origin(), x, c.frame().z().as_vec())
                    .ok()?;
            Some(Surface::Cone(
                Cone::new(frame, c.radius(), c.half_angle(), c.sense()).ok()?,
            ))
        }
        _ => None,
    }
}

/// The stretches of wrapping face `g`'s own edges that a replaced face's new surface will
/// cut away (PF2012), as a hull on `g`'s seam frame; `None` where there are none, or where they
/// are not read (the face keeps [`Region::Loops`] alone).
///
/// A wall standing on a replaced face `f` has its foot carried along it onto `f`'s new surface.
/// Where the new surface passes the wall's other rim, that rim lies behind it (on `f`'s
/// material side) and the wall's loop crosses itself there: the replacement cuts the lens
/// between the crossings away (`crate::crossing::itself`). A seam inside it would have its
/// foot carried past its other end (`GapDoesNotClose`), so the seam is turned clear of those
/// stretches, as of the loops: the result does not hang on where the seam lay. Each edge of
/// `g` not on a replaced face and not its seam gives what the new surface leaves behind and the old
/// one did not ([`newly_cut`]): only what lies between the two is cut away. The old surface may be
/// a plane (a pocket's floor), another closed form (a drum's rims, to the wall of a hole in the
/// drum) or a net, read on the net itself whatever shape it has (rows PF5711, PF10421). Decided up
/// front, from the input and the asked surfaces.
///
/// perf: an edge the new surface leaves behind is cut with an old closed form too, and its
/// stretches read against it; every edge is read against a new net.
///
/// # Errors
///
/// As [`room`].
fn lens(
    body: &Brep,
    g: FaceId,
    uses: &Uses,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Hull>, LocalError> {
    let Ok((frame, spread)) = or_left(cut_frame(body, g), cx.trace) else {
        return Ok(None);
    };
    let res = body.resolution();
    let zone = res.zone().mm();
    let Some(corners) = body.bounding_box().map(|b| b.corners()) else {
        return Ok(None);
    };
    let m = corners[0].distance(corners[7]);
    let mut hull = Hull::new();
    for (f, s) in with {
        let on_f = |e: EdgeId| body.edge(e).is_some_and(|e| e.fins().any(|n| n.face == *f));
        if !replaced.contains(f) || !uses.beside.contains(f) {
            continue;
        }
        let Ok(Some(out)) = crate::draft::out_side(body, *f) else {
            continue;
        };
        // `out` is the old face's: the new surface's normal is read against the old one's as
        // the replacement turns it (PF2064: a valley cylinder over a boss faces down where the
        // top it replaces faces up, and its material side is then the other one).
        let Some(old) = body.face(*f) else { continue };
        let points = crate::replace::side_points(old);
        let alike = crate::replace::faces_alike(
            old.surface(),
            s,
            points,
            || crate::replace::inner_place(old),
            res.zone(),
            budget,
            cx.stop,
        );
        let Some(Some(alike)) = unless_spent(alike)? else {
            continue;
        };
        let new_out = if alike { out } else { -out };
        let from = old.surface();
        let is_net = net::is_net(from);
        // The new surface's extent over the body's box (its feet, and the box's size past).
        let Some(se) = over_box(s, &corners, m, budget, cx)? else {
            return Ok(None);
        };
        // Where the old closed form is met, over the same box.
        let oe = if is_net {
            None
        } else {
            over_box(from, &corners, m, budget, cx)?
        };
        let was = Wall {
            surface: from,
            out,
            over: oe.as_ref(),
        };
        let now = Wall {
            surface: s,
            out: new_out,
            over: Some(&se),
        };
        // Not the seam (used twice), nor an edge the replaced face moves.
        for &e in &uses.once {
            turn(budget, cx.stop)?;
            if on_f(e) {
                continue;
            }
            let Some(edge) = body.edge(e) else {
                return Ok(None);
            };
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                // A collapsed edge (a pole or apex) is its vertex: on the axis, the hull holds
                // it as the axis where it stands behind.
                let p = edge.start().point();
                match behind(s, new_out, p, zone, budget, cx.stop)? {
                    None => return Ok(None),
                    Some(true) => hull.add_points(&frame, &[p], zone + spread.mm()),
                    Some(false) => {}
                }
                continue;
            };
            let Some(cut) = newly_cut(curve, *interval, &was, &now, res, budget, cx.stop)? else {
                return Ok(None);
            };
            for part in cut {
                hull.add_curve(&frame, curve, part, zone + spread.mm());
            }
        }
    }
    Ok((hull.is_whole() || !hull.arcs().is_empty()).then_some(hull))
}

/// A replaced face's surface, old or new, as [`newly_cut`] reads it.
struct Wall<'a> {
    surface: &'a Surface,
    /// The sign of its normal that points out of the material.
    out: f64,
    /// Its extent over the body's box; `None` where that is not read.
    over: Option<&'a Extent2d>,
}

/// The stretches of `curve` over `interval` that the wall `now` leaves behind and the wall `was`
/// did not, in their order; `None` where the new wall is not read. What is not shown to be one or
/// the other stays among them.
///
/// A new closed form is met where the edge passes it, so between two meetings the middle tells
/// for all. A new net ends at its rim and an edge can pass round it without a meeting: there the
/// middle tells of nothing but itself, and every piece is read by [`net::not_in_front`]. The old wall is read only where the new one leaves something.
///
/// # Errors
///
/// As [`turn`].
fn newly_cut(
    curve: &Curve,
    interval: Extent1d,
    was: &Wall<'_>,
    now: &Wall<'_>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Extent1d>>, LocalError> {
    let zone = res.zone().mm();
    let (old, new) = (was.surface, now.surface);
    if matches!(old, Surface::Plane(_))
        && was_behind(old, was.out, curve, interval, zone, budget, stop)?
    {
        return Ok(Some(Vec::new()));
    }
    let Some(over) = now.over else {
        return Ok(None);
    };
    let Some(cuts) = meetings(curve, interval, new, over, res, budget, stop)? else {
        return Ok(None);
    };
    let parts = pieces(interval, &cuts);
    let gone = if net::is_net(new) {
        net::not_in_front(new, now.out, curve, parts, zone, budget, stop)?
    } else {
        let mut gone = Vec::new();
        for piece in parts {
            let mid = curve.point(0.5 * (piece.min() + piece.max()));
            match behind(new, now.out, mid, zone, budget, stop)? {
                None => return Ok(None),
                Some(true) => gone.push(piece),
                Some(false) => {}
            }
        }
        gone
    };
    if net::is_net(old) {
        return net::not_behind(old, was.out, curve, gone, zone, budget, stop).map(Some);
    }
    let mut kept = Vec::new();
    if gone.is_empty()
        || !matches!(old, Surface::Plane(_))
            && was_behind(old, was.out, curve, interval, zone, budget, stop)?
    {
        return Ok(Some(kept));
    }
    // Where the edge meets the old surface says only where to part it: each stretch is shown to
    // be behind by itself, or stays.
    let old_cuts = match was.over {
        Some(over) => meetings(curve, interval, old, over, res, budget, stop)?,
        None => None,
    }
    .unwrap_or_default();
    for piece in gone {
        for part in pieces(piece, &old_cuts) {
            if part == interval || !was_behind(old, was.out, curve, part, zone, budget, stop)? {
                kept.push(part);
            }
        }
    }
    Ok(Some(kept))
}

/// Where `curve` over `interval` crosses or touches `s` over `over`, in rising order; `None` where
/// that is not read.
///
/// # Errors
///
/// As [`turn`].
fn meetings(
    curve: &Curve,
    interval: Extent1d,
    s: &Surface,
    over: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<f64>>, LocalError> {
    let hits = unless_spent(intersect_curve(
        curve, &interval, s, over, res, budget, stop,
    ))?;
    Ok(hits.map(|hits| {
        let mut at: Vec<f64> = hits
            .iter()
            .filter_map(|h| match h {
                CurveSurfaceHit::Point { t, .. } => Some(*t),
                CurveSurfaceHit::Overlap { .. } => None,
            })
            .collect();
        at.sort_by(f64::total_cmp);
        at
    }))
}

/// `over` parted at those of the rising `cuts` that are inside it, found by two searches.
fn pieces(over: Extent1d, cuts: &[f64]) -> Vec<Extent1d> {
    let first = cuts.partition_point(|&t| t <= over.min());
    let last = cuts.partition_point(|&t| t < over.max()).max(first);
    let inside = cuts.get(first..last).unwrap_or_default();
    let mut from = over.min();
    let mut out = Vec::with_capacity(inside.len() + 1);
    for &to in inside.iter().chain([&over.max()]) {
        if to > from {
            out.extend(Extent1d::new(from, to));
        }
        from = to;
    }
    out
}

/// Whether `p` stands behind `s` (the side `-out` of its normal) by more than `zone`; `None`
/// where its foot is not found.
///
/// # Errors
///
/// As [`turn`].
fn behind(
    s: &Surface,
    out: f64,
    p: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, LocalError> {
    let Some(at) = unless_spent(s.invert(p, None, None, budget, stop))? else {
        return Ok(None);
    };
    let uv = at.foot().at;
    Ok(s.normal(uv, [Approach::Above; 2])
        .map(|n| (p - s.point(uv)).dot(n.as_vec() * out) < -zone))
}

/// [`stays_behind`] for an old surface that is a cylinder, a cone, a ball or a ring: whether
/// `curve` over `interval` is shown to stand behind `old` (the side `-out` of its normal) all
/// along: none of it in front by more than `zone`, its middle behind by more. So a notch's
/// floor and its mouth, inside a cone's old side, are not what the side's move cuts away, nor
/// are a drum's rims, outside the old wall of a hole in it. It may end on the surface.
///
/// Each of these, whole, parts all of space in two, and how far a point is in front is a
/// closed form of it ([`Excess`]). Its upper bound over the whole edge is what is read, in
/// outward arithmetic, on cells halved until each is shown to be no more than `zone` in front.
/// Not read from where the curve meets the surface: a curve that touches it and turns has one
/// meeting there, and says nothing of how far it goes in front beside it.
///
/// An old plane is read by [`stays_behind`]. `false` for a net, which [`net::not_behind`] reads,
/// where a cell is shown to go in front, or past the cell cap with one not decided.
///
/// perf: a few enclosures of the edge, for one whose middle is behind an old closed form.
///
/// # Errors
///
/// As [`turn`].
fn was_behind(
    old: &Surface,
    out: f64,
    curve: &Curve,
    interval: Extent1d,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    if let Surface::Plane(plane) = old {
        return stays_behind(plane, out, curve, interval, zone, budget, stop);
    }
    let Some(excess) = Excess::new(old, out) else {
        return Ok(false);
    };
    let (start, end) = (interval.min(), interval.max());
    turn(budget, stop)?;
    let middle = excess.of(curve.point_over(Ivl::from(0.5 * (start + end))));
    // On the upper end, and so that no NaN passes.
    let inside = middle.hi < -zone;
    if !inside {
        return Ok(false);
    }
    let units = enclosure_units(curve);
    let mut cells = Vec::new();
    if start < end {
        cells.push((start, end));
    }
    let mut read = 0u32;
    while let Some((from, to)) = cells.pop() {
        read += 1;
        if read > MAX_BEHIND_CELLS {
            return Ok(false);
        }
        stop.check().map_err(|_| LocalError::Stopped)?;
        budget.charge(units).map_err(CurveError::from)?;
        let jet = curve.enclose_jet_over(from, to);
        if excess.of(jet.point).hi <= zone {
            continue;
        }
        let mid = 0.5 * (from + to);
        let centre = excess.of(curve.point_over(Ivl::from(mid)));
        if centre.lo > zone {
            return Ok(false);
        }
        // The mean value theorem, piecewise over a kink: no farther than the middle and the
        // slopes over the cell.
        let [slope] = jet.d;
        let off = Ivl::new(from, to) - Ivl::from(mid);
        let reach = centre + excess.rate(jet.point, slope) * off;
        if reach.is_finite() && reach.hi <= zone {
            continue;
        }
        if !(from < mid && mid < to) {
            return Ok(false);
        }
        cells.push((mid, to));
        cells.push((from, mid));
    }
    Ok(true)
}

/// Cells one edge is read in against an old surface before it is left undecided: as many as the
/// spline's search along a direction takes ([`Curve::ends_along_within`]).
const MAX_BEHIND_CELLS: u32 = 4096;

/// How far a point lies in front of a whole cylinder, cone, ball or ring, square to its wall,
/// enclosed. Its zeros are that surface alone, and `out` signs it, so that positive is the side
/// `out` of the normal.
struct Excess {
    origin: Point3,
    axes: [Vec3<Ivl>; 3],
    form: Form,
    out: Ivl,
}

/// How far out of its closed form a point lies whose distance from the axis is `rho` and whose
/// height is `h`.
enum Form {
    /// `rho cos - radius - h rise`: the distance from the axis less the cone's radius at the
    /// point's height, by the cosine of the half-angle, with which `radius` and `rise` are
    /// given. Past the apex it is positive outside, where the radius is below zero. A cylinder
    /// is the cone of cosine 1 that does not rise.
    Nappe { radius: Ivl, rise: Ivl, cos: Ivl },
    /// `|(rho - major, h)| - minor`: the distance from the tube's centre circle less the
    /// tube's radius, inside the ring's eye as beyond it. A ball is the ring of `major` 0.
    Tube { major: Ivl, minor: Ivl },
}

impl Excess {
    /// Of `s` with the side `out` of its normal in front; `None` for a plane, which
    /// [`stays_behind`] reads, and for a net.
    fn new(s: &Surface, out: f64) -> Option<Self> {
        let of = |l: scx_num::units::Length| Ivl::from(l.mm());
        let (frame, sense, form) = match s {
            Surface::Cylinder(c) => {
                let (radius, rise, cos) = (of(c.radius()), Ivl::from(0.0), Ivl::from(1.0));
                (c.frame(), c.sense(), Form::Nappe { radius, rise, cos })
            }
            Surface::Cone(c) => {
                let (rise, cos) = Ivl::from(c.half_angle()).sin_cos();
                let radius = of(c.radius()) * cos;
                (c.frame(), c.sense(), Form::Nappe { radius, rise, cos })
            }
            Surface::Sphere(b) => {
                let (major, minor) = (Ivl::from(0.0), of(b.radius()));
                (b.frame(), b.sense(), Form::Tube { major, minor })
            }
            Surface::Torus(t) => {
                let (major, minor) = (of(t.major()), of(t.minor()));
                (t.frame(), t.sense(), Form::Tube { major, minor })
            }
            _ => return None,
        };
        let sense = sense.sign();
        // A cone's height runs with its sense; the other forms do not tell up from down.
        let axes = [
            frame.x().as_vec(),
            frame.y().as_vec(),
            frame.z().as_vec() * sense,
        ]
        .map(|v| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)));
        Some(Self {
            origin: frame.origin(),
            axes,
            form,
            out: Ivl::from(out * sense),
        })
    }

    /// `p` in the surface's axes.
    fn local(&self, p: Point3<Ivl>) -> [Ivl; 3] {
        let o = self.origin;
        let off = Vec3::new(
            p.x - Ivl::from(o.x),
            p.y - Ivl::from(o.y),
            p.z - Ivl::from(o.z),
        );
        self.axes.map(|a| a.dot(off))
    }

    /// How far the points of the box `p` lie in front.
    fn of(&self, p: Point3<Ivl>) -> Ivl {
        let [x, y, h] = self.local(p);
        let rho = (x.square() + y.square()).sqrt();
        self.out
            * match self.form {
                Form::Nappe { radius, rise, cos } => rho * cos - radius - h * rise,
                Form::Tube { major, minor } => ((rho - major).square() + h.square()).sqrt() - minor,
            }
    }

    /// How fast that changes along the direction `d` from the points of the box `p`.
    fn rate(&self, p: Point3<Ivl>, d: Vec3<Ivl>) -> Ivl {
        let [x, y, h] = self.local(p);
        let [dx, dy, dh] = self.axes.map(|a| a.dot(d));
        let away = length_rate([x, dx], [y, dy]);
        self.out
            * match self.form {
                Form::Nappe { rise, cos, .. } => away * cos - dh * rise,
                Form::Tube { major, .. } => {
                    let rho = (x.square() + y.square()).sqrt();
                    length_rate([rho - major, away], [h, dh])
                }
            }
    }
}

/// How fast the length of `(a, b)` changes, each part given with its own rate. The unit
/// direction is taken from the ratio of the two parts, so that a box long in that direction, as
/// an edge near a generator has, does not widen it. Where both may be nought, the length
/// changes no faster than the point moves.
fn length_rate([a, da]: [Ivl; 2], [b, db]: [Ivl; 2]) -> Ivl {
    // `(a da + b db) / |(a, b)|`, where the box is clear of `a = 0`.
    let along = |[a, da]: [Ivl; 2], [b, db]: [Ivl; 2]| {
        let ratio = b / a;
        let side = Ivl::from(if a.lo > 0.0 { 1.0 } else { -1.0 });
        side * (da + ratio * db) / (Ivl::from(1.0) + ratio.square()).sqrt()
    };
    if a.mig() > 0.0 && a.mig() >= b.mig() {
        along([a, da], [b, db])
    } else if b.mig() > 0.0 {
        along([b, db], [a, da])
    } else {
        let most = (da.square() + db.square()).sqrt().hi;
        Ivl::new(-most, most)
    }
}

/// Whether `curve` over `interval` is shown to stand behind `plane` (the side `-out` of its
/// normal) all along: none of it in front by more than `zone`, some of it behind by more. It
/// may end on the plane, as a pocket's side edges do. Read over the whole edge from the
/// curve's proved extremes along the normal ([`Curve::ends_along_within`]), never from a sample
/// of it; `false` where they are not proved. An edge that reaches both sides is never taken as
/// behind. Cut in two on the plane, its part behind is an edge of its own and is.
///
/// # Errors
///
/// As [`turn`], from a spline's search.
fn stays_behind(
    plane: &Plane,
    out: f64,
    curve: &Curve,
    interval: Extent1d,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let n = plane.frame().z().as_vec() * out;
    let height = |p: Point3| (p - plane.frame().origin()).dot(n);
    let ends = curve.ends_along_within(interval.min(), interval.max(), n, budget, stop)?;
    Ok(ends.is_some_and(|[low, high]| height(low) < -zone && height(high) <= zone))
}

/// The extent of `s` over the feet of `corners` on it, grown by `m`.
///
/// # Errors
///
/// As [`room`].
fn over_box(
    s: &Surface,
    corners: &[Point3],
    m: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Extent2d>, LocalError> {
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for &c in corners {
        let Some(at) = unless_spent(s.invert(c, None, None, budget, cx.stop))? else {
            return Ok(None);
        };
        let uv = at.foot().at;
        lo = Point2::new(lo.x.min(uv.x), lo.y.min(uv.y));
        hi = Point2::new(hi.x.max(uv.x), hi.y.max(uv.y));
    }
    let d = s.domain();
    Ok(crate::replace::range(d.u, lo.x, hi.x, m)
        .zip(crate::replace::range(d.v, lo.y, hi.y, m))
        .map(|(u, v)| Extent2d::from_intervals(u, v)))
}

/// `done`, the replacement on `cleared`'s body, with the faces it kept turned back to their
/// input seams, and its changes composed with the turn's and the turn back's.
///
/// A hole that moved to where it only touches the input seam of its face stays a loop of its own,
/// the seam running past it: joined to it at the touch, the seam would run along the hole's edge
/// within the resolution on both sides.
///
/// Whether the joined loop crosses itself is read on the body with it, and the seams are put back
/// again past such holes: [`Owed::ScxRetry`], recorded on a result made so.
pub(crate) fn back<C>(cleared: Cleared, done: Done<C>, cx: &mut Cx<'_>) -> Done<C> {
    let Done {
        body,
        changes,
        report,
    } = done;
    let changes = cleared.changes.then(changes, &body, |o| o);
    let mut turned = cleared.turned;
    let mut past: BTreeSet<FaceId> = BTreeSet::new();
    loop {
        let mut draft = body.edit();
        // A face the writer refuses on its input surface keeps the turned seam, as does one
        // whose moved loop now crosses its input seam. Owed::ScxRetry (PF1227, G10) where a
        // refusal is read so: scx's own fallback (the pin turns seams back only in shell_seams):
        // the turn back was refused and the body keeps the turned seams, which move no point.
        let back = match turn_back_past(&mut draft, &turned, &past, cx.doc) {
            Ok(b) if !b.back.is_empty() => b.back,
            Ok(_) => return Done::new(body, changes, report),
            Err(_) => {
                cx.scratch.owe(Owed::ScxRetry, None);
                return Done::new(body, changes, report);
            }
        };
        let Ok((made, more)) = draft.finish(cx.doc) else {
            cx.scratch.owe(Owed::ScxRetry, None);
            return Done::new(body, changes, report);
        };
        // perf: the uv loops of a face whose seam was cut across a hole of it
        let mut crossed: Vec<FaceId> = Vec::new();
        for f in back {
            let loops = |b: &Brep| b.face(f).map(|f| f.loops().len());
            if loops(&made) >= loops(&body) {
                continue;
            }
            // the loop as it stands, not by the cut that joined it: a touch is what is looked for
            let (as_it_stands, mut budget) = (crate::replace::SeamsCut::new(), cx.budget());
            let paid = (&mut *budget, cx.stop);
            match crate::replace::one_loop_verdict(&made, f, &as_it_stands, paid) {
                Ok(Some(Verdict::Refused(ReplaceRefusal::LoopCrossesItself { .. }))) => {
                    crossed.push(f);
                }
                // (a stop: the loop is not read, and the body stands on its turned seams)
                Err(e) if e.spent() => return Done::new(body, changes, report),
                Ok(_) | Err(_) => {}
            }
        }
        if crossed.is_empty() {
            if !past.is_empty() {
                cx.scratch.owe(Owed::ScxRetry, None);
            }
            let changes = changes.then(more, &made, |o| o);
            return Done::new(made, changes, report);
        }
        // each face past the touch once, then on its turned seam
        turned.retain(|t| !(crossed.contains(&t.face()) && past.contains(&t.face())));
        past.extend(crossed);
    }
}

#[cfg(test)]
mod tests;
