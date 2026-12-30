// Written for solidcorex. Apache-2.0.
//! A flat on a round bar drafted past the bar's far rim, built as the bar made whole again and
//! cut by the drafted plane (the pin's `draft_rim` and `recut_drafted_flat`, #30655).
//!
//! Drafting the flat of a D-shaped bar about a chord on one end cap tilts it out of the bar;
//! past some angle it leaves the cylinder before the other cap, and the cylinder between the
//! flat's old rim and the new plane comes back. [`replace_faces`](crate::replace_faces) has no
//! face for that strip of wall and refuses it. Here it is the bar with the flat taken off and
//! its neighbours run on across the gap ([`delete_faces`](crate::delete_faces): the round wall
//! closes and the caps grow to full discs), less what lies in front of the new plane (one
//! Boolean with a block whose top face is the drafted surface).
//!
//! The route is chosen by geometry before anything is built, as the pin chooses it, and an
//! error on it is the draft's error: nothing falls back to `replace_faces`. It is taken where:
//!
//! 1. one planar face of one loop is drafted onto a plane;
//! 2. the faces across its edges are cylinder walls on one cylinder, whose axis lies in the
//!    flat's old plane, and exactly two planes, the caps, square to the axis and facing apart;
//! 3. the new plane leaves one cap's whole disc behind it (by more than the tolerance) and
//!    crosses the other's (the neutral cap: the plane's hinge is on it);
//! 4. the body is lumps and nothing else: every face has a solid on one side and space on the
//!    other, with no sheet, wire or lone vertex; the flat's lump is of one shell, every edge of
//!    it between two faces, and every face that is not the flat or one of its neighbours is a
//!    cylinder whose box lies behind the new plane (a bore through the bar, say), so the cut
//!    touches none of them;
//! 5. one line edge of the flat on the neutral cap has both ends on the new plane: the chord
//!    the flat turns about.
//!
//! The bar is the lump the flat bounds. The cut goes through all of space, so a bar beside other
//! lumps is drafted as a body of its own and the others are joined to it after (row `PF8395`).
//! [`Brep::part`] carries no loose sheet, wire or lone vertex, and the join would melt two lumps
//! that share a wall into one: hence check 4. The parallel and coaxial checks of 2 are held over
//! the whole body's box, so a lump far off makes them stricter than for the bar alone.
//!
//! The pin makes the bar whole two ways: a lone wall with two plain caps from a cylinder of
//! the bar's size (`DraftCylinderCompletion`), anything else by its defeature
//! (`ExtendSurface`). [`delete_faces`](crate::delete_faces) closes both, so here there is one
//! way.
//!
//! The result is checked as the pin checks it before it is kept: one solid of one shell, every
//! face but the new one an image of one of the body's faces other than the flat (the wall's
//! pieces may join), one face on the new plane facing out, and an edge of it on the neutral
//! cap's image between the chord's ends. That edge is the chord in the lineage, and the new face
//! is the flat. A result that fails is refused ([`DraftUnsupported::RimRebuilt`]) and the body
//! is left as it was.

use core::f64::consts::TAU;
use scx_boolean::{BooleanError, BooleanOp};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::seam::{Gap, SeamRoom, or_left, seam_frame, turn_seam};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Origin};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::{DraftUnsupported, Drafted, out_side};
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::roof::{own_shell, solid_behind};
use crate::wedge::operand_as;

/// The route, chosen: the flat, its new plane (a point and the outward normal), the neutral
/// cap and the chord on it with its ends.
pub(super) struct Rim {
    face: FaceId,
    point: Point3,
    normal: Vec3,
    /// The drafted surface, which the cut's face takes as it is, its frame's x axis and its
    /// own normal.
    surface: Surface,
    x: Vec3,
    own: Vec3,
    cap: FaceId,
    chord: EdgeId,
    ends: [Point3; 2],
    /// The cylinder walls across the flat's edges, and the flat's old outward normal.
    walls: Vec<FaceId>,
    old_out: Vec3,
}

/// A plane face's outward normal: its surface's normal, turned to point out of the material;
/// `None` for another surface or a face with no material side.
fn plane_out(body: &Brep, f: FaceId) -> Result<Option<(Point3, Vec3)>, LocalError> {
    let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
    let Surface::Plane(p) = face.surface() else {
        return Ok(None);
    };
    let Some(sign) = out_side(body, f)? else {
        return Ok(None);
    };
    Ok(Some((p.frame().origin(), p.frame().z().as_vec() * sign)))
}

fn ivl(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// The route for drafting the faces `with` (module docs), or `None` where it is not taken.
pub(super) fn choose(body: &Brep, with: &[(FaceId, Surface)]) -> Result<Option<Rim>, LocalError> {
    // 1. One plane drafted onto a plane, one loop.
    let [(f, new)] = with else {
        return Ok(None);
    };
    let Surface::Plane(drafted) = new else {
        return Ok(None);
    };
    let face = body.face(*f).ok_or(LocalRefusal::NoFace(*f))?;
    if face.loops().len() != 1 {
        return Ok(None);
    }
    let Some((_, old_out)) = plane_out(body, *f)? else {
        return Ok(None);
    };
    let point = drafted.frame().origin();
    let raw = drafted.frame().z().as_vec();
    let normal = if raw.dot(old_out) > 0.0 { raw } else { -raw };
    // 2. The neighbours: two caps and the walls of one cylinder.
    let mut around: Vec<FaceId> = Vec::new();
    for u in face.uses() {
        for fin in u.edge().fins() {
            if fin.face != *f && !around.contains(&fin.face) {
                around.push(fin.face);
            }
        }
    }
    let mut caps = Vec::new();
    let mut walls = Vec::new();
    let mut wall_faces = Vec::new();
    for &side in &around {
        let s = body.face(side).ok_or(LocalRefusal::NoFace(side))?;
        match s.surface() {
            Surface::Plane(_) => match plane_out(body, side)? {
                Some((p, n)) => caps.push((side, p, n)),
                None => return Ok(None),
            },
            Surface::Cylinder(c) => {
                walls.push((c.frame().origin(), c.frame().z().as_vec(), c.radius().mm()));
                wall_faces.push(side);
            }
            _ => return Ok(None),
        }
    }
    let ([first, second], Some(&(origin, axis, radius))) = (caps.as_slice(), walls.first()) else {
        return Ok(None);
    };
    let tol = body.resolution().xsect().mm();
    let Some(bounds) = body.bounding_box() else {
        return Ok(None);
    };
    let scale = Ivl::from(bounds.size().length());
    let parallel = |a: Vec3, b: Vec3| (ivl(a).cross(ivl(b)).norm() * scale).hi <= tol;
    if !parallel(first.2, second.2) || ivl(first.2).dot(ivl(second.2)).hi >= 0.0 {
        return Ok(None);
    }
    // One cylinder: every wall on the first's axis line and radius.
    for &(o, a, r) in &walls {
        let off = ivl(o - origin).cross(ivl(axis));
        if !parallel(a, axis) || off.norm().hi > tol || (r - radius).abs() > tol {
            return Ok(None);
        }
    }
    // The axis in the flat's old plane.
    let lean = ivl(old_out).dot(ivl(axis)) * scale;
    if !(lean.lo >= -tol && lean.hi <= tol) {
        return Ok(None);
    }
    // 3. Each cap's disc against the new plane: the signed distance of its centre and the
    // reach of its radius along the plane's normal (the plane's normal taken along the axis
    // onto the cap, which counts the cap's own small tilt).
    let extent = |&(_, cap_point, cap_normal): &(FaceId, Point3, Vec3)| -> Option<(Ivl, Ivl)> {
        let (n, a) = (ivl(cap_normal), ivl(axis));
        let axial = n.dot(a);
        if !parallel(cap_normal, axis) || (axial.lo <= 0.0 && axial.hi >= 0.0) {
            return None;
        }
        let p = ivl(normal);
        let ratio = p.dot(a) / axial;
        let middle = ivl(origin - point).dot(p) + ivl(cap_point - origin).dot(n) * ratio;
        let radial = p - n.map(|x| x * ratio);
        let reach = Ivl::from(radius) * radial.norm();
        let (lo, hi) = (middle - reach, middle + reach);
        (lo.lo.is_finite() && hi.hi.is_finite()).then_some((lo, hi))
    };
    let (Some((a_lo, a_hi)), Some((b_lo, b_hi))) = (extent(first), extent(second)) else {
        return Ok(None);
    };
    let cap = if a_hi.hi < -tol && b_lo.hi < -tol && b_hi.lo > tol {
        second.0
    } else if b_hi.hi < -tol && a_lo.hi < -tol && a_hi.lo > tol {
        first.0
    } else {
        return Ok(None);
    };
    // 4. Lumps and nothing else, so the parts and their join carry the whole body.
    let solid = |g: scx_brep::Face<'_>, side| g.shell(side).region().is_solid();
    let loose =
        |s: scx_brep::Shell<'_>| s.wires().next().is_some() || s.lone_vertices().next().is_some();
    if body
        .faces()
        .any(|g| solid(g, FaceSide::Front) == solid(g, FaceSide::Back))
        || body.shells().any(loose)
    {
        return Ok(None);
    }
    // The flat's lump of one shell, manifold; any other face a cylinder behind the new plane.
    let Some(own) = own_shell(body, *f) else {
        return Ok(None);
    };
    let faces = || own.iter().filter_map(|&g| body.face(g));
    if faces().any(|g| g.uses().any(|u| u.edge().fins().len() != 2)) {
        return Ok(None);
    }
    for g in faces() {
        if g.id() == *f || around.contains(&g.id()) {
            continue;
        }
        let behind = g
            .bounding_box()
            .is_some_and(|b| b.corners().iter().all(|&c| (c - point).dot(normal) < -tol));
        if !matches!(g.surface(), Surface::Cylinder(_)) || !behind {
            return Ok(None);
        }
    }
    // 5. The chord: the one line edge of the flat on the neutral cap with both ends on the
    // new plane.
    let mut chord = None;
    for u in face.uses() {
        let e = u.edge();
        if !e.fins().any(|fin| fin.face == cap) {
            continue;
        }
        if !matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) {
            continue;
        }
        let ends = [e.start().point(), e.end().point()];
        if ends.iter().all(|&p| (p - point).dot(normal).abs() <= tol)
            && chord.replace((e.id(), ends)).is_some()
        {
            return Ok(None);
        }
    }
    let Some((chord, ends)) = chord else {
        return Ok(None);
    };
    Ok(Some(Rim {
        face: *f,
        point,
        normal,
        surface: new.clone(),
        x: drafted.frame().x().as_vec(),
        own: raw,
        cap,
        chord,
        ends,
        walls: wall_faces,
        old_out,
    }))
}

/// The draft along the route `rim` (module docs), on the flat's lump alone; the others are joined
/// to it as they are.
///
/// # Errors
///
/// Those of [`build_alone`] and the join's Boolean.
// perf: beside other lumps, two parts and one Boolean more than the bar alone.
pub(super) fn build(body: &Brep, rim: &Rim, cx: &mut Cx<'_>) -> Result<Done<Drafted>, LocalError> {
    let not_rebuilt = || -> LocalError { DraftUnsupported::RimRebuilt { face: rim.face }.into() };
    let own = solid_behind(body, rim.face).ok_or_else(not_rebuilt)?;
    let others: Vec<_> = body.lumps().filter(|&l| l != own).collect();
    if others.is_empty() {
        return build_alone(body, rim, cx);
    }
    let (mut bar, apart) = body.part(&[own], cx.doc).map_err(|_| not_rebuilt())?;
    let (mut rest, _) = body.part(&others, cx.doc).map_err(|_| not_rebuilt())?;
    // Each feature the body left out before stays on one part, the one holding its contact where
    // it names one, so the join lists each once without dropping a contact on the other lumps.
    let count = body.removed().len();
    if count > 0 {
        let on_rest: Vec<bool> = (0..count)
            .map(|i| rest.removed_on(i).is_some() && bar.removed_on(i).is_none())
            .collect();
        let any_on_rest = on_rest.iter().any(|&b| b);
        let any_on_bar = (0..count).any(|i| bar.removed_on(i).is_some());
        // When only `rest` holds contacts, carry the whole list on `rest` to keep its order.
        let rest_keeps =
            |i: usize| (!any_on_bar && any_on_rest) || on_rest.get(i).copied().unwrap_or(false);
        if (0..count).any(rest_keeps) {
            let mut d = bar.edit();
            d.retain_removed(|i| !rest_keeps(i));
            (bar, _) = d.finish(cx.doc).map_err(|_| not_rebuilt())?;
        }
        if (0..count).any(|i| !rest_keeps(i)) {
            let mut d = rest.edit();
            d.retain_removed(rest_keeps);
            (rest, _) = d.finish(cx.doc).map_err(|_| not_rebuilt())?;
        }
    }
    let made = build_alone(&bar, rim, cx)?;
    let joined = match scx_boolean::boolean(&made.body, &rest, BooleanOp::Union, cx) {
        Ok(done) => done,
        Err(BooleanError::Cancelled) => return Err(LocalError::Stopped),
        Err(e) => return Err(LocalError::Boolean(e)),
    };
    // The others left with the part and come back from the join, whose operand keeps their ids.
    let mut done = Done::new(bar, apart, Report::empty(0))
        .then(made)
        .then(joined.kind());
    let operand = scx_brep::Operand::from_raw(1);
    operand_as(&mut done.changes, |op, x| match x {
        _ if op != operand => Vec::new(),
        Entity::Face(g) => vec![Origin::Face(g)],
        Entity::Edge(e) => vec![Origin::Edge(e)],
        Entity::Vertex(v) => vec![Origin::Vertex(v)],
        _ => Vec::new(),
    });
    Ok(done)
}

/// [`build`] of a bar with nothing beside it.
///
/// # Errors
///
/// Those of [`delete_faces`](crate::delete_faces) and the Boolean;
/// [`DraftUnsupported::RimRebuilt`] where the result fails the route's checks.
fn build_alone(body: &Brep, rim: &Rim, cx: &mut Cx<'_>) -> Result<Done<Drafted>, LocalError> {
    let tol = body.resolution().xsect().mm();
    let not_rebuilt = || -> LocalError { DraftUnsupported::RimRebuilt { face: rim.face }.into() };
    // The bar made whole, its wall's seam turned to the side the flat was on.
    let whole = crate::delete::delete_once(body, &[rim.face], cx)?;
    let whole = seam_to_flat_side(whole.kind(), rim, cx)?;
    // The block behind the new plane, its top face on it: a square of half-side `s` about the
    // plane's point, `s` deep, where every point of the whole bar's box is within `s / 2` of
    // the point.
    let b = whole.body.bounding_box().ok_or_else(not_rebuilt)?;
    let s = 2.0 * ((b.mid() - rim.point).length() + 0.5 * b.size().length());
    let Some(frame) = Frame::new(rim.point, rim.normal, rim.x) else {
        return Err(not_rebuilt());
    };
    let corner = rim.point - frame.x().as_vec() * s - frame.y().as_vec() * s - rim.normal * s;
    let Some(frame) = Frame::new(corner, rim.normal, frame.x().as_vec()) else {
        return Err(not_rebuilt());
    };
    let size = [
        Length::from_mm(2.0 * s),
        Length::from_mm(2.0 * s),
        Length::from_mm(s),
    ];
    let made = scx_make::block(&frame, size, cx).map_err(LocalDefect::Make)?;
    let top = made.faces.top;
    // The top takes the drafted surface itself, turned where its normal faces in.
    let doc = cx.doc;
    let mut tool = made.body.edit();
    let turned = rim.own.dot(rim.normal) < 0.0;
    let rec = tool.face_mut(top).ok_or(LocalRefusal::NoFace(top))?;
    rec.surface = if turned {
        rim.surface.reversed(ParamAxis::U).0
    } else {
        rim.surface.clone()
    };
    tool.write_pcurves(top, doc).map_err(LocalDefect::Pcurves)?;
    let (tool, _) = tool.finish(doc).map_err(|u| LocalDefect::Finish(u.cause))?;
    let cut = match scx_boolean::boolean(&whole.body, &tool, BooleanOp::Intersect, cx) {
        Ok(done) => done,
        Err(BooleanError::Cancelled) => return Err(LocalError::Stopped),
        Err(e) => return Err(LocalError::Boolean(e)),
    };
    let done = whole.then(cut.kind());
    let result = &done.body;
    // The checks: one solid of one shell; one face on the new plane, facing out, from the
    // block's top; every other face an image of one of the body's other than the flat.
    let solids = result.regions().filter(|r| r.is_solid()).count();
    if solids != 1 || result.shells().len() != 2 {
        return Err(not_rebuilt());
    }
    let operand = scx_brep::Operand::from_raw(1);
    let from_top = |g: FaceId| {
        done.changes
            .faces
            .origins(g)
            .is_some_and(|os| os.contains(Origin::Operand(operand, Entity::Face(top))))
    };
    let mut section = None;
    for g in result.faces() {
        if !from_top(g.id()) {
            continue;
        }
        let Some((_, out)) = plane_out(result, g.id())? else {
            return Err(not_rebuilt());
        };
        if out.dot(rim.normal) <= 0.0 || section.replace(g.id()).is_some() {
            return Err(not_rebuilt());
        }
    }
    let section = section.ok_or_else(not_rebuilt)?;
    let images: Vec<FaceId> = body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&g| g != rim.face)
        .flat_map(|g| done.changes.faces.kept(g))
        .collect();
    if result
        .faces()
        .any(|g| g.id() != section && !images.contains(&g.id()))
    {
        return Err(not_rebuilt());
    }
    // The chord again: the edge between the new face and the neutral cap's image whose ends
    // are the old chord's.
    let caps = done.changes.faces.kept(rim.cap);
    let near = |a: Point3, b: Point3| (a - b).length() <= tol;
    let [a, z] = rim.ends;
    let mut replacement = None;
    for u in result.face(section).ok_or_else(not_rebuilt)?.uses() {
        let e = u.edge();
        if !e.fins().any(|fin| caps.contains(&fin.face)) {
            continue;
        }
        let (p, q) = (e.start().point(), e.end().point());
        if ((near(a, p) && near(z, q)) || (near(a, q) && near(z, p)))
            && replacement.replace(e.id()).is_some()
        {
            return Err(not_rebuilt());
        }
    }
    let replacement = replacement.ok_or_else(not_rebuilt)?;
    // The lineage: the block's top is the flat, the chord's replacement the chord.
    let Done {
        body: result,
        mut changes,
        report,
    } = done;
    operand_as(&mut changes, |op, x| match x {
        _ if op != operand => Vec::new(),
        Entity::Face(g) if g == top => vec![Origin::Face(rim.face)],
        _ => Vec::new(),
    });
    if let Some((_, os)) = changes
        .edges
        .created
        .iter_mut()
        .find(|(e, _)| *e == replacement)
    {
        *os = scx_brep::Origins::new(vec![Origin::Edge(rim.chord)]);
    }
    Ok(Done::new(result, changes, report))
}

/// `whole` with the seam of each wall its walls became turned about the axis to face the
/// flat's old outward normal: where the new plane cuts the wall, the seam then runs from the
/// far cap up to the cut, and no vertex of the seam lands on the chord's ends or the rim the
/// flat kept (a seam ending at a chord end gives that corner a fourth edge, which a later
/// round of the rim cannot end at). The pin turns its completed stock's seam the other way,
/// onto the kept wall. A wall whose seam is not turned (not a wrapping cylinder, a turn the
/// writer refuses) keeps it where it is: the cut is right either way.
fn seam_to_flat_side(
    whole: Done<Drafted>,
    rim: &Rim,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, LocalError> {
    let mut images: Vec<FaceId> = rim
        .walls
        .iter()
        .flat_map(|&w| whole.changes.faces.kept(w))
        .collect();
    images.sort_unstable();
    images.dedup();
    let mut draft = None;
    for g in images {
        let Some(face) = whole.body.face(g) else {
            continue;
        };
        let Ok(frame) = seam_frame(face.surface(), g) else {
            continue;
        };
        let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
        let angle = |v: Vec3| fmath::atan2(v.dot(y), v.dot(x));
        // The turn is measured from where the seam edge is, not from the frame's `x`: the
        // wall `delete_faces` closed keeps its surface's frame, but its seam is the edge the
        // closing left (at one of the chord's ends).
        let at = face
            .uses()
            .find_map(|u| {
                let e = u.edge();
                (e.fins().filter(|fin| fin.face == g).count() >= 2).then_some(e)
            })
            .map_or(0.0, |e| angle(e.start().point() - frame.origin()));
        let by = ((angle(rim.old_out) - at) / TAU).rem_euclid(1.0);
        if !(by > 0.0 && by < 1.0) {
            continue;
        }
        let room = SeamRoom::Turn {
            by,
            gap: Gap::WHOLE,
        };
        // A refused turn leaves the draft as it was: the wall keeps its seam.
        let _kept_where_refused = or_left(
            turn_seam(
                draft.get_or_insert_with(|| whole.body.edit()),
                g,
                &room,
                cx.doc,
            ),
            cx.trace,
        );
    }
    let Some(draft) = draft else {
        return Ok(whole);
    };
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    Ok(whole.then(Done::new(body, changes, Report::empty(0))))
}
