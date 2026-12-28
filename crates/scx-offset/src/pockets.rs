// Written for solidcorex. Apache-2.0.
//! Plain pockets opening on a face that a draft closes off, filled before the draft and cut
//! again after it (the pin's #32349, `offset_faces/pockets.rs`: `sine`, `is_wall`,
//! `pocket_from`, `prism`, `clear_above`, `closed_pockets`, `draft_without_pockets` and
//! `fill_draft_cut`; row `PF4578`).
//!
//! **The event.** A draft replaces each drafted face by its drafted surface and extends or trims
//! the faces around it. A face beside the drafted faces that also bounds a pocket, such as the
//! top of a shelled box's walls, is trimmed towards the pocket's mouth as the drafted sides
//! lean in. Where they lean in as far as the pocket's walls, the face's outer loop meets its
//! inner loop; past them, the outer loop crosses to the inside of the inner loop. What should
//! happen there is that the face goes, and the drafted faces cut the pocket's walls instead,
//! below the face: a change of topology the draft's replacement does not make.
//!
//! **What is built.** The part as modelled is the draft made before the pocket was cut: the
//! body with the pocket filled (its faces deleted, [`scx_local::passes::deleted`], so the face
//! it opens on runs on across its mouth), drafted, and the pocket cut again along the same
//! walls from the same floor up past the face (its floor's loop extruded along the face's
//! normal from the floor to twice the depth, [`scx_make::extrude_joined`], taken out by the
//! Boolean). As sets, with `O` the filled body, `P` the pocket (`B = O - P`) and `W` what the
//! draft takes away (leaning in) or adds (leaning out): `W` lies between the drafted faces' old
//! and new surfaces, bounded by the faces around them, which `B` and `O` share but for the
//! face the pocket opens on, whose plane is the same in both. So `(O - W) - P = B - W`, and
//! `(O + W) - P = B + W` since `W` lies outside `O` and `P` inside it.
//!
//! **Which pockets.** Only a plain pocket ([`pocket_from`]): walls that are planes or
//! cylinders along the normal of the plane face it opens on, one flat floor below that face
//! facing the same way, the floor bounded only by the walls and the walls only by the floor,
//! one another and the face, the pocket touching no other face, not even at a vertex; and no
//! face of the body over the pocket's mouth within the cut's reach ([`clear_above`]).
//!
//! **When.** As the pin does it: only after the draft refuses, and only where such a pocket
//! opens on a face beside a drafted face. The draft as it always was runs first; where it
//! refuses and a pocket was found, the draft is made again this way, and where that fails too
//! the first refusal stands. That second try is the pin's own retry (`move_draft_onto`): a
//! result built by it owes [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry).
//!
//! **Left out of the pin's route** (`pin-shape`): the pin checks the cut with two volumes
//! (it must take material and no more than the pocket holds); scx operations do not check
//! their own results (the set identity above is the argument, the tests the check). The pin's
//! pockets are filled one at a time and found again after each fill, as its faces renumber;
//! scx keeps face ids across the deletion, so they are found once and filled one at a time.

use std::collections::BTreeSet;

use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_local::passes::{PassError, deleted};
use scx_local::{Drafted, LocalError};
use scx_make::Span;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::extinct::{Halfspace, plane_of};

/// A plain pocket, as found before it is filled: its faces, and what cuts it again.
#[derive(Clone)]
pub(crate) struct Pocket {
    /// Its walls and its floor.
    faces: Vec<FaceId>,
    /// The same, to look one up.
    held: BTreeSet<FaceId>,
    /// The floor's edges, each its curve over the edge's interval.
    floor: Vec<(Curve, Extent1d)>,
    /// The floor's plane, its normal out of the material (into the pocket).
    floor_plane: Halfspace,
    /// The floor's box.
    floor_box: Extent3d,
    /// The outward unit normal of the face the pocket opens on.
    normal: Vec3,
    /// The floor's depth below that face, along its normal.
    depth: f64,
}

/// How far the unit vectors `a` and `b` turn apart, as the sine of the angle between them:
/// the pin's `sine`.
fn sine(a: Vec3, b: Vec3) -> f64 {
    a.cross(b).length()
}

/// The faces across each edge of face `f` (not `f` itself), each edge once, in the order `f`
/// first uses it: none for an edge `f` has alone (a cylinder wall's own seam). The edges seen
/// are kept in a set, as the pin's `GetEdges` keeps them (`loopuse::edges`), so a face with
/// many edges (a comb's top) is read in `n log n`, not `n²`.
fn across(body: &Brep, f: FaceId) -> Vec<Vec<FaceId>> {
    let Some(face) = body.face(f) else {
        return Vec::new();
    };
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        if !seen.insert(e.id()) {
            continue;
        }
        let mut others: Vec<FaceId> = Vec::new();
        for fin in e.fins() {
            if fin.face != f && !others.contains(&fin.face) {
                others.push(fin.face);
            }
        }
        out.push(others);
    }
    out
}

/// Whether face `f` is a wall of a pocket opening on a face with outward unit normal
/// `normal`, `depth` deep: a plane through the normal, or a cylinder along it, near enough that
/// over the depth it stands off the prism the floor's loop sweeps by at most `tol` (the pin's
/// `is_wall`).
fn is_wall(body: &Brep, f: FaceId, normal: Vec3, depth: f64, tol: f64) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    match face.surface() {
        Surface::Plane(p) => p.frame().z().as_vec().dot(normal).abs() * depth <= tol,
        Surface::Cylinder(c) => sine(c.frame().z().as_vec(), normal) * depth <= tol,
        _ => false,
    }
}

/// The plain pocket whose walls hold `start`, opening on the plane face `host` (its plane
/// `plane`, normal out of the material) and reaching none of the drafted faces `moved`, or
/// `None` for anything else (a boss, a slot through a side, a pocket with a round or a step
/// in it, walls not along the normal, a floor across it): the pin's `pocket_from`.
///
/// The walls are the faces reached from `start` without crossing `host` or the floor; the
/// floor is the one face among those reached that is a plane facing out along `plane`'s
/// normal. The depth decides how near the normal a wall must run ([`is_wall`]), so it is read
/// first, from the floor, and the walls are checked after.
fn pocket_from(
    body: &Brep,
    start: FaceId,
    host: FaceId,
    plane: Halfspace,
    moved: &BTreeSet<FaceId>,
    tol: f64,
) -> Option<Pocket> {
    // the faces reached without crossing the host, and the floor among them
    let mut faces = vec![start];
    let mut held = BTreeSet::from([start]);
    let mut floor: Option<(FaceId, Halfspace)> = None;
    let mut i = 0usize;
    while let Some(&f) = faces.get(i) {
        i += 1;
        if floor.is_some_and(|(g, _)| g == f) {
            continue;
        }
        for others in across(body, f) {
            let g = match others.as_slice() {
                // a cylinder wall's own seam
                [] => continue,
                [g] => *g,
                // an edge that is not manifold is no pocket
                _ => return None,
            };
            if g == host || held.contains(&g) {
                continue;
            }
            // a pocket reaches no moved face: past one, this is the body's outside
            if moved.contains(&g) {
                return None;
            }
            match plane_of(body, g) {
                // a plane facing out along the host's normal: the floor, the only one
                Some(p) if p.outward.dot(plane.outward) > 0.5 => {
                    if floor.is_some() {
                        return None;
                    }
                    floor = Some((g, p));
                    faces.push(g);
                }
                // anything else is a wall, checked once the depth is known
                _ => faces.push(g),
            }
            held.insert(g);
        }
    }
    let (floor, floor_plane) = floor?;
    let depth = plane.outward.dot(plane.origin - floor_plane.origin);
    if depth.is_nan() || depth <= tol {
        return None;
    }
    // the floor parallel to the host to `tol` across its own extent
    let floor_box = body.face(floor)?.bounding_box()?;
    if sine(floor_plane.outward, plane.outward) * floor_box.max_length() > tol {
        return None;
    }
    let walls: Vec<FaceId> = faces.iter().copied().filter(|&f| f != floor).collect();
    for &w in &walls {
        if !is_wall(body, w, plane.outward, depth, tol) {
            return None;
        }
        // a wall bounded by the host, the floor and the other walls only
        for others in across(body, w) {
            if others.iter().any(|g| *g != host && !held.contains(g)) {
                return None;
            }
        }
    }
    // the floor bounded by the walls alone (an island would stand on it with a top facing
    // out, a second floor, refused above)
    let mut curves = Vec::new();
    let floor_face = body.face(floor)?;
    let mut seen = BTreeSet::new();
    for u in floor_face.uses() {
        let e = u.edge();
        if !seen.insert(e.id()) {
            continue;
        }
        let mut fins = e.fins().filter(|x| x.face != floor);
        match (fins.next(), fins.next()) {
            (Some(x), None) if held.contains(&x.face) => {}
            _ => return None,
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        curves.push((curve.clone(), *interval));
    }
    // touching nothing but the host, not even at a vertex
    for &f in &faces {
        for u in body.face(f)?.uses() {
            let e = u.edge();
            for v in [e.start(), e.end()] {
                for g in v.edges() {
                    if g.fins().any(|x| x.face != host && !held.contains(&x.face)) {
                        return None;
                    }
                }
            }
        }
    }
    Some(Pocket {
        faces,
        held,
        floor: curves,
        floor_plane,
        floor_box,
        normal: plane.outward,
        depth,
    })
}

/// Whether no face of `body` but `pocket`'s and `host`'s reaches over the pocket's mouth
/// within the prism's reach past the host's plane: the box of the prism's part past the plane
/// (from `2 tol` past it, where faces ending on the plane stop) is apart from each face's
/// box, or the face's box lies wholly on the material side of the plane (the pin's
/// `clear_above`). Boxes are axis aligned, so a turned body can be refused here that has
/// nothing there; never the other way.
fn clear_above(body: &Brep, pocket: &Pocket, host: FaceId, plane: Halfspace, tol: f64) -> bool {
    let (from, to) = (pocket.depth + 2.0 * tol, 2.0 * pocket.depth);
    let mut hull = Hull3d::EMPTY;
    for p in pocket.floor_box.corners() {
        hull.add(p + pocket.normal * from);
        hull.add(p + pocket.normal * to);
    }
    let Some(above) = hull.finish() else {
        return false;
    };
    // a face without a box is among them
    body.faces_meeting(above).all(|g| {
        if g.id() == host || pocket.held.contains(&g.id()) {
            return true;
        }
        let Some(gb) = g.bounding_box() else {
            return false;
        };
        let [_, high] = gb.span_along(plane.origin, plane.outward);
        high < 2.0 * tol
    })
}

/// The plain pockets opening on a plane face beside one of the drafted faces `moved` (a face
/// sharing an edge with one, itself not drafted), each once, with the face each opens on:
/// the pin's `closed_pockets`.
pub(crate) fn closed_pockets(body: &Brep, moved: &[FaceId]) -> Vec<(Pocket, FaceId)> {
    let tol = body.resolution().zone().mm();
    let mut found: Vec<(Pocket, FaceId)> = Vec::new();
    // perf: each host is looked at once (the pin looks again from every drafted face beside
    // it, and skips only hosts it found a pocket on). Same result: looking again at a host
    // finds nothing new, as each start gives what it gave before or is now skipped as one
    // of a pocket's faces. PF5816 (a comb's top beside each of N tips: N² edges read).
    let mut looked: BTreeSet<FaceId> = BTreeSet::new();
    let drafted: BTreeSet<FaceId> = moved.iter().copied().collect();
    let mut taken: BTreeSet<FaceId> = BTreeSet::new();
    for &m in moved {
        for others in across(body, m) {
            let &[host] = others.as_slice() else {
                continue;
            };
            if drafted.contains(&host) || !looked.insert(host) {
                continue;
            }
            let Some(plane) = plane_of(body, host) else {
                continue;
            };
            for starts in across(body, host) {
                let &[start] = starts.as_slice() else {
                    continue;
                };
                if drafted.contains(&start) || taken.contains(&start) {
                    continue;
                }
                if let Some(pocket) = pocket_from(body, start, host, plane, &drafted, tol)
                    && clear_above(body, &pocket, host, plane, tol)
                {
                    taken.extend(&pocket.held);
                    found.push((pocket, host));
                }
            }
        }
    }
    found
}

/// The draft of `faces` made with the `pockets` filled (module docs): each pocket's faces
/// deleted, the face it opens on run on across its mouth; the body drafted by `draft`; each
/// pocket cut again by its floor's loop extruded from the floor to twice its depth (the pin's
/// `draft_without_pockets` and `fill_draft_cut`). `None` where a pocket does not come off, or
/// comes off leaving a drafted face or its mouth apart from its face, or its prism is not
/// made: the pin's refusals on this route, which leave the draft's first refusal standing.
///
/// # Errors
///
/// The draft's errors; the Boolean's as [`OffsetError::Local`] ([`LocalError::Boolean`]);
/// [`OffsetError::Stopped`] when the stop flag was set.
pub(crate) fn draft_without_pockets(
    body: &Brep,
    faces: &[FaceId],
    pockets: &[Pocket],
    cx: &mut Cx<'_>,
    draft: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<Drafted>, OffsetError>,
) -> Result<Option<Done<Drafted>>, OffsetError> {
    let mut filled: Option<Done<Drafted>> = None;
    for pocket in pockets {
        let on = filled.as_ref().map_or(body, |d| &d.body);
        let before = on.faces().len();
        let removed: Done<Drafted> = match deleted(on, &pocket.faces, faces, cx) {
            Ok(removed) => removed,
            Err(PassError::Stopped | PassError::Local(LocalError::Stopped)) => {
                return Err(OffsetError::Stopped);
            }
            Err(_) => return Ok(None),
        };
        // the face run on across the pocket's mouth: one face fewer for each of the pocket's
        if removed.body.faces().len() + pocket.faces.len() != before
            || faces.iter().any(|&f| removed.body.face(f).is_none())
        {
            return Ok(None);
        }
        filled = Some(match filled {
            None => removed,
            Some(d) => d.then(removed),
        });
    }
    let Some(filled) = filled else {
        return Ok(None);
    };
    let made = draft(&filled.body, cx)?;
    let mut done = filled.then(made);
    // each pocket cut again, from its floor up past the face it opened on
    for pocket in pockets {
        let Some(prism) = prism(pocket, cx)? else {
            return Ok(None);
        };
        let cut = match scx_boolean::boolean(&done.body, &prism, BooleanOp::Subtract, cx) {
            Ok(cut) => cut,
            Err(BooleanError::Cancelled) => return Err(OffsetError::Stopped),
            Err(e) => return Err(OffsetError::Local(LocalError::Boolean(e))),
        };
        done = done.then(cut.kind());
    }
    Ok(Some(done))
}

/// The prism that cuts `pocket` again: its floor's loop extruded along the host's normal from
/// the floor to the host's plane and on as far again, so the prism's end is clear of the
/// plane, where the draft leaves the face the pocket opened on (the pin's `prism`, a linear
/// sweep of the floor's edge curves). `None` where the loop bounds no one region or the
/// extrusion is refused.
///
/// # Errors
///
/// [`OffsetError::Stopped`] when the stop flag was set.
fn prism(pocket: &Pocket, cx: &mut Cx<'_>) -> Result<Option<Brep>, OffsetError> {
    let origin = pocket.floor_plane.origin;
    let Some(frame) = [Vec3::X, Vec3::Y]
        .into_iter()
        .find_map(|hint| Frame::new(origin, pocket.normal, hint))
    else {
        return Ok(None);
    };
    let res = cx.doc.resolution();
    let mut budget = cx.budget();
    let regions =
        match scx_planar::regions_in_frame(&pocket.floor, &frame, res, &mut budget, cx.stop) {
            Ok(r) => r,
            Err(_) if cx.stop.check().is_err() => return Err(OffsetError::Stopped),
            Err(_) => return Ok(None),
        };
    let [region] = regions.as_slice() else {
        return Ok(None);
    };
    let span = Span::new(Length::ZERO, Length::from_mm(2.0 * pocket.depth));
    match scx_make::extrude_joined(&region.region, &region.joins, &frame, span, cx) {
        Ok(m) => Ok(Some(m.body)),
        Err(e) => OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
    }
}
