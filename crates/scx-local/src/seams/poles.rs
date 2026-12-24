// Written for solidcorex. Apache-2.0.
//! A sphere cap's poles taken off a moved plane's rim before the face replacement (the pin's
//! `local_operation::clear_sphere_poles`, tangency-labs/solidcore#3478 and #3479).
//!
//! A sphere face whose rim runs through its sphere's poles (a half ball cut along a great
//! circle through them) carries a collapsed edge at each pole on the rim. When the plane
//! that makes the rim moves off the pole, the replacement has no curve to put the pole on and
//! refuses it ([`ReplaceUnsupported::Collapsed`](crate::replace)). The same cap with its
//! poles off the rim moves as any other face. So before the replacement, such a face is given
//! its own sphere placed again about the axis of its rim: the same point set, facing the same
//! way, its rim now a parallel, one pole at the middle of the cap and the other off it.
//!
//! The pin places the new axis through the point at the middle of the face's parameter box
//! and lets `turn_seam` put the seam in wherever it crosses the face. scx takes the case it can
//! build exactly: a face of one loop whose edges, the old seam and poles aside, all lie on one
//! circle. The rim is then a parallel of the new placement, the face its polar cap, and the
//! new seam the meridian from a rim vertex to the new pole: no edge is split and no point of
//! the body moves. A rim of other edges (a cap cut by two planes, say) is left as it is, and
//! the replacement refuses it as before.
//!
//! The pin's conditions hold here too: every moved face beside the cap is a plane given a
//! plane; a pole on the rim is a vertex of one of them and leaves its new position by more
//! than the zone; and each new pole lies more than a margin off the rim and strictly on one
//! side of every moved plane, the same side before and after the move.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::record::{EdgeGeom, EdgeShape, EdgeUse, LoopRecord, UseGeom, VertexRecord};
use scx_brep::{Absent, Brep, Changes, Entity, Face, FaceId, VertexId};
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Sphere, Surface};

use crate::error::{LocalDefect, LocalError};

/// A plane before and after the move: its origin and unit normal each.
type Moved = [(Point3, Vec3); 2];

/// `body` with every sphere face beside a moved plane whose pole leaves the plane's rim placed
/// again about its rim's axis, and the changes; `None` where there is none to place (or none
/// the draft takes: the replacement then runs on `body`).
pub(crate) fn clear(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Option<(Brep, Changes)> {
    let zone = cx.doc.resolution().zone().mm();
    let mut out: Option<(Brep, Changes)> = None;
    for g in caps(body, replaced) {
        let now = out.as_ref().map_or(body, |(b, _)| b);
        let Some(face) = now.face(g) else { continue };
        let Some(planes) = moved_planes(now, face, replaced, with) else {
            continue;
        };
        let Some(cap) = Cap::read(now, face, &planes, zone) else {
            continue;
        };
        let mut draft = now.edit();
        if cap.place(&mut draft, g, cx).is_err() {
            continue;
        }
        let Ok((made, changes)) = draft.finish(cx.doc) else {
            continue;
        };
        out = Some(match out {
            None => (made, changes),
            Some((_, before)) => {
                let changes = before.then(changes, &made, |o| o);
                (made, changes)
            }
        });
    }
    out
}

/// `body` with every sphere face whose rims lie on one circle about an axis other than its
/// sphere's, and whose sphere placed about that axis has both poles clear of the rim, given
/// that sphere ([`Cap::place`]): the changes, and the faces placed; `None` where none is (the
/// pin's shell `Clearance::SpherePoles`, `shell_seams::poles_clear_of_rims`, solidcraft#31454).
///
/// A ball standing on a block's side, its centre on the side, has both poles on the rim where
/// the two meet, and with its centre inside the block the poles lie beside the rim, where an
/// offset of the rim can pass over them. Placed about the rim's axis, the rim is a parallel, as
/// on the block's top, and stays one in the offset. The same point set, facing the same way:
/// no point of the body moves. An axis within the parallel angle of the sphere's own leaves the
/// face (the pin's `Leave::AlreadyClear`), and so does a rim off one circle (the pin takes the
/// area vector of any rim; a rim of arcs on several planes, as at a block's corner, is left
/// here, which the pin's full check of that shell refuses in the end).
pub fn poles_off_rims(body: &Brep, cx: &Cx<'_>) -> Option<(Brep, Changes, Vec<FaceId>)> {
    let zone = cx.doc.resolution().zone().mm();
    let spheres: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(Face::id)
        .collect();
    let mut out: Option<(Brep, Changes)> = None;
    let mut placed = Vec::new();
    for g in spheres {
        let now = out.as_ref().map_or(body, |(b, _)| b);
        let Some(face) = now.face(g) else { continue };
        let Some(cap) = Cap::rims(now, face, &BTreeSet::new(), zone) else {
            continue;
        };
        let Surface::Sphere(sphere) = face.surface() else {
            continue;
        };
        let along = sphere.frame().z().as_vec();
        if scx_num::tol::are_parallel(cap.axis, along, scx_num::consts::PARALLEL_ANGLE_RAD)
            || cap.poles_clear(now, zone) != Some(true)
        {
            continue;
        }
        let mut draft = now.edit();
        if cap.place(&mut draft, g, cx).is_err() {
            continue;
        }
        let Ok((made, changes)) = draft.finish(cx.doc) else {
            continue;
        };
        placed.push(g);
        out = Some(match out {
            None => (made, changes),
            Some((_, before)) => {
                let changes = before.then(changes, &made, |o| o);
                (made, changes)
            }
        });
    }
    out.map(|(b, c)| (b, c, placed))
}

/// `body` with the faces `flats` gone and the sphere face `dome` run on over them: the whole cap
/// its other rim bounds, written again from that rim ([`Cap::place`]), so that nothing of the
/// old rims, seam or poles is left on it. `None` where an edge of `flats` is not on `dome`, what
/// is left of the dome's rims is not one circle, or the sphere's axis is not that circle's: the
/// cap would then lie about another axis than `body`'s dome, and a Boolean of the two does not
/// end where their faces on the one sphere lie apart (row `PF7727`).
///
/// # Errors
///
/// [`LocalDefect::Cap`], naming `dome`, where those tests take the dome and the edit then fails:
/// never `None`, which would leave the caller to build on without the cap.
pub fn cap_run_on(
    body: &Brep,
    dome: FaceId,
    flats: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, LocalError> {
    let Some(cap) = capped_by(body, dome, flats, cx) else {
        return Ok(None);
    };
    let edit = || -> Result<(Brep, Changes), LocalDefect> {
        let mut draft = body.edit();
        for &f in flats {
            let there = draft.remove_face(f);
            there.ok_or_else(|| LocalDefect::Absent(Absent { entity: f.into() }))?;
        }
        cap.place(&mut draft, dome, cx)?;
        let made = draft.finish(cx.doc);
        made.map_err(|un| LocalDefect::Finish(un.cause))
    };
    match edit() {
        Ok(made) => Ok(Some(made)),
        Err(cause) => Err(LocalError::Defect(LocalDefect::Cap {
            face: dome,
            cause: Box::new(cause),
        })),
    }
}

/// The cap [`cap_run_on`] writes, where its tests take `dome`.
fn capped_by(body: &Brep, dome: FaceId, flats: &BTreeSet<FaceId>, cx: &Cx<'_>) -> Option<Cap> {
    let zone = cx.doc.resolution().zone().mm();
    for &f in flats {
        let mut uses = body.face(f)?.uses();
        if !uses.all(|u| u.edge().fins().any(|n| n.face == dome)) {
            return None;
        }
    }
    let cap = Cap::rims(body, body.face(dome)?, flats, zone)?;
    let along = cap.sphere.frame().z().as_vec();
    if cap.poles_clear(body, zone) != Some(true)
        || !scx_num::tol::are_parallel(cap.axis, along, scx_num::consts::PARALLEL_ANGLE_RAD)
    {
        return None;
    }
    Some(cap)
}

/// The sphere faces outside `replaced` that share an edge with one in it and carry a pole.
fn caps(body: &Brep, replaced: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    // A broad face can border many of the moved faces. Only spheres can
    // need a new axis. Search each such neighbour for a pole just once.
    let mut spheres = BTreeSet::new();
    for &f in replaced {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            for fin in u.edge().fins() {
                if !replaced.contains(&fin.face)
                    && body
                        .face(fin.face)
                        .is_some_and(|g| matches!(g.surface(), Surface::Sphere(_)))
                {
                    spheres.insert(fin.face);
                }
            }
        }
    }
    spheres.retain(|&f| {
        body.face(f).is_some_and(|g| {
            g.uses()
                .any(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
        })
    });
    spheres
}

/// The moved faces beside `face` (sharing an edge with it), each with the vertices it holds
/// and its plane before and after; `None` where one of them is not a plane given a plane
/// (the pin's `moved_planes`).
fn moved_planes(
    body: &Brep,
    face: Face<'_>,
    replaced: &BTreeSet<FaceId>,
    with: &[(FaceId, Surface)],
) -> Option<Vec<(BTreeSet<VertexId>, Moved)>> {
    let mut seen: Vec<FaceId> = Vec::new();
    let mut out = Vec::new();
    for u in face.uses() {
        let edge = body.edge(u.record().edge)?;
        for fin in edge.fins() {
            let n = fin.face;
            if n == face.id() || !replaced.contains(&n) || seen.contains(&n) {
                continue;
            }
            seen.push(n);
            let moved = body.face(n)?;
            let given = with.iter().find(|(f, _)| *f == n).map(|(_, s)| s)?;
            let (Surface::Plane(old), Surface::Plane(new)) = (moved.surface(), given) else {
                return None;
            };
            let vertices = moved
                .uses()
                .filter_map(|w| body.edge(w.record().edge).map(|e| e.geometry().ends))
                .flatten()
                .collect();
            out.push((vertices, [frame_of(old), frame_of(new)]));
        }
    }
    (!out.is_empty()).then_some(out)
}

/// A plane's origin and unit normal.
fn frame_of(p: &Plane) -> (Point3, Vec3) {
    (p.frame().origin(), p.frame().z().as_vec())
}

/// A cap read off its face: the sphere, the rim's uses in loop order, the edges that go, the
/// new placement's axis and the rim vertex the new seam ends at.
struct Cap {
    sphere: Sphere,
    rim: Vec<EdgeUse>,
    gone: BTreeSet<scx_brep::EdgeId>,
    axis: Vec3,
    seam_end: (VertexId, Point3),
    poles: Vec<VertexId>,
    /// The vertices of the edges that go which no rim edge holds (the old poles and seam
    /// ends of a face whose rim is an inner loop): they go too.
    loose: BTreeSet<VertexId>,
}

impl Cap {
    /// The cap `face` is, beside moved `planes`, when the pin's conditions hold (module docs);
    /// `None` otherwise.
    fn read(
        body: &Brep,
        face: Face<'_>,
        planes: &[(BTreeSet<VertexId>, Moved)],
        zone: f64,
    ) -> Option<Self> {
        let [lp] = face.record().loops.as_slice() else {
            return None;
        };
        let cap = Self::rims(body, face, &BTreeSet::new(), zone)?;
        let (centre, radius) = (cap.sphere.frame().origin(), cap.sphere.radius().mm());
        let (rim, axis, poles) = (&cap.rim, cap.axis, &cap.poles);
        let ends = |u: &EdgeUse| -> Option<[VertexId; 2]> {
            let [a, z] = body.edge(u.edge)?.geometry().ends;
            Some(if u.sense == Sense::Forward {
                [a, z]
            } else {
                [z, a]
            })
        };
        // Every pole is a vertex of the rim, so taking its collapsed edge out leaves the
        // vertex on the rim's edges.
        let on_rim: BTreeSet<VertexId> = rim.iter().filter_map(|u| ends(u).map(|e| e[0])).collect();
        if poles.iter().any(|p| !on_rim.contains(p)) {
            return None;
        }
        // A pole on the rim leaves a moved plane: a vertex of the plane's face more than the
        // zone off its new position.
        let leaves = planes.iter().any(|(vertices, [_, (o, n)])| {
            lp.uses.iter().any(|u| {
                body.edge(u.edge).is_some_and(|e| {
                    matches!(e.geometry().shape, EdgeShape::Collapsed)
                        && vertices.contains(&e.geometry().ends[0])
                        && body
                            .vertex(e.geometry().ends[0])
                            .is_some_and(|v| (v.point() - *o).dot(*n).abs() > zone)
                })
            })
        });
        if !leaves || poles.is_empty() {
            return None;
        }
        // Each new pole off the rim, and strictly on one side of every moved plane, the same
        // before and after; the margin takes the rounding of `c + r a` and of the dot.
        if !cap.poles_clear(body, zone)? {
            return None;
        }
        let scale = radius + mag(centre);
        let margin = zone + 8.0 * scx_num::certified::gamma(8) * scale;
        for q in [centre + axis * radius, centre - axis * radius] {
            for (_, [(o0, n0), (o1, n1)]) in planes {
                let (a, z) = ((q - *o0).dot(*n0), (q - *o1).dot(*n1));
                let rounding = scale + mag(*o0) + mag(*o1);
                let reach = margin + 8.0 * scx_num::certified::gamma(8) * rounding;
                // the sides as the old plane faces, whichever way the new one is given
                let z = z * n0.dot(*n1).signum();
                let kept = a.abs() > reach && z.abs() > reach && a.signum() == z.signum();
                if !kept {
                    return None;
                }
            }
        }
        Some(cap)
    }

    /// The rims of sphere face `face` read for its sphere placed again about their axis: every
    /// edge of its loops but its seam and its poles' collapsed edges lies on one circle, and
    /// those edges chain end to start round one loop. The edges it shares with the faces
    /// `without` go as the seam does. `None` for any other face.
    fn rims(body: &Brep, face: Face<'_>, without: &BTreeSet<FaceId>, zone: f64) -> Option<Self> {
        let Surface::Sphere(sphere) = face.surface() else {
            return None;
        };
        let mut rim: Vec<EdgeUse> = Vec::new();
        let mut gone = BTreeSet::new();
        let mut poles: Vec<VertexId> = Vec::new();
        for lp in &face.record().loops {
            let mut here: Vec<EdgeUse> = Vec::new();
            for u in &lp.uses {
                let edge = body.edge(u.edge)?;
                let geom = edge.geometry();
                match &geom.shape {
                    EdgeShape::Collapsed => {
                        gone.insert(u.edge);
                        poles.push(geom.ends[0]);
                    }
                    // the old seam: both its fins on this face
                    EdgeShape::Curve { .. }
                        if edge
                            .fins()
                            .all(|f| f.face == face.id() || without.contains(&f.face)) =>
                    {
                        gone.insert(u.edge);
                    }
                    EdgeShape::Curve { .. } => here.push(u.clone()),
                }
            }
            // the rim lies on one loop: the others hold only the seam and poles
            if !here.is_empty() && !core::mem::replace(&mut rim, here).is_empty() {
                return None;
            }
        }
        // The rim: circle arcs on one circle, chained end to start round the loop.
        let first = rim.first()?;
        let ring = circle_of(body.edge(first.edge)?.geometry())?;
        let (rc, rz, rr) = (
            ring.frame().origin(),
            ring.frame().z().as_vec(),
            ring.radius().mm(),
        );
        let ends = |u: &EdgeUse| -> Option<[VertexId; 2]> {
            let [a, z] = body.edge(u.edge)?.geometry().ends;
            Some(if u.sense == Sense::Forward {
                [a, z]
            } else {
                [z, a]
            })
        };
        for (i, u) in rim.iter().enumerate() {
            let c = circle_of(body.edge(u.edge)?.geometry())?;
            let on = (c.frame().origin() - rc).length() <= zone
                && (c.radius().mm() - rr).abs() <= zone
                && c.frame().z().as_vec().dot(rz).abs() >= 1.0 - 1e-12;
            let next = rim.get((i + 1) % rim.len())?;
            if !on || ends(u)?[1] != ends(next)?[0] {
                return None;
            }
        }
        // The rim runs counter-clockwise about the face's normal at the cap's middle, which
        // is the outward normal for a forward sphere: so the cap lies along `w` times the
        // sphere's sense, `w` the axis the rim runs counter-clockwise about.
        let axis = rz * (ring.sense().sign() * first.sense.sign() * sphere.sense().sign());
        let start = ends(first)?[0];
        let seam_end = (start, body.vertex(start)?.point());
        let held: BTreeSet<VertexId> = rim
            .iter()
            .filter_map(|u| body.edge(u.edge).map(|e| e.geometry().ends))
            .flatten()
            .collect();
        let loose = gone
            .iter()
            .filter_map(|&e| body.edge(e).map(|e| e.geometry().ends))
            .flatten()
            .filter(|v| !held.contains(v))
            .collect();
        Some(Self {
            sphere: *sphere,
            rim,
            gone,
            axis,
            seam_end,
            poles,
            loose,
        })
    }

    /// Whether both poles of the sphere placed about [`Self::axis`] lie more than the zone
    /// and a rounding margin off the rim's circle (the pin's `poles_clear_of_rims`: each new
    /// pole's distance to each rim edge past the edge's tolerance).
    fn poles_clear(&self, body: &Brep, zone: f64) -> Option<bool> {
        let centre = self.sphere.frame().origin();
        let radius = self.sphere.radius().mm();
        let ring = circle_of(body.edge(self.rim.first()?.edge)?.geometry())?;
        let (rc, rr) = (ring.frame().origin(), ring.radius().mm());
        let margin = zone + 8.0 * scx_num::certified::gamma(8) * (radius + mag(centre));
        Some(
            [centre + self.axis * radius, centre - self.axis * radius]
                .iter()
                .all(|&q| {
                    let h = (q - rc).dot(self.axis);
                    (rr * rr + h * h).sqrt() > margin
                }),
        )
    }

    /// Places the cap's sphere again about its axis in `draft` (face `g`): the old seam and
    /// pole edges out, the new pole and seam in, the loop the new seam down, the rim round,
    /// the seam up and round the new pole, every pcurve written again exactly.
    ///
    /// # Errors
    ///
    /// The cause where the frame, the curve or the writer refuses (the draft is then dropped).
    fn place(
        &self,
        draft: &mut scx_brep::Draft,
        g: FaceId,
        cx: &Cx<'_>,
    ) -> Result<(), LocalDefect> {
        let absent = |entity: Entity| LocalDefect::Absent(Absent { entity });
        let centre = self.sphere.frame().origin();
        let r = self.sphere.radius();
        let (v, at) = self.seam_end;
        let d = at - centre;
        let frame = Frame::new(centre, self.axis, d - self.axis * d.dot(self.axis))
            .ok_or(LocalDefect::Boundary)?;
        let (x, y, z) = (frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec());
        let placed = Sphere::new(frame, r, self.sphere.sense()).map_err(LocalDefect::Surface)?;
        // The meridian through the frame's x: `centre + r (cos t x + sin t z)`, from the rim
        // vertex (`t` its latitude) up to the new pole at a quarter turn.
        let plane = Frame::new(centre, -y, x).ok_or(LocalDefect::Boundary)?;
        let meridian = Circle::new(plane, r, Sense::Forward).map_err(LocalDefect::Curve)?;
        let from = scx_num::fmath::atan2(d.dot(z), d.dot(x));
        let interval =
            Extent1d::new(from, core::f64::consts::FRAC_PI_2).ok_or(LocalDefect::Boundary)?;
        let pole = draft
            .add_vertex(VertexRecord::new(centre + z * r.mm()))
            .map_err(LocalDefect::Full)?;
        let seam = draft
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Circle(meridian),
                    interval,
                },
                [v, pole],
            ))
            .map_err(LocalDefect::Full)?;
        let cap = draft
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [pole, pole]))
            .map_err(LocalDefect::Full)?;
        let at_rest = UseGeom::Point(Point2::new(0.0, 0.0));
        let mut uses = vec![EdgeUse::new(seam, Sense::Reversed, at_rest.clone())];
        uses.extend(self.rim.iter().cloned());
        uses.push(EdgeUse::new(seam, Sense::Forward, at_rest.clone()));
        uses.push(EdgeUse::new(cap, Sense::Forward, at_rest));
        draft
            .edit_face(g, |rec| {
                rec.surface = Surface::Sphere(placed);
                rec.loops = vec![LoopRecord::new(uses)];
            })
            .ok_or_else(|| absent(g.into()))?;
        for &e in &self.gone {
            draft.remove_edge(e).ok_or_else(|| absent(e.into()))?;
        }
        for &v in &self.loose {
            draft.remove_vertex(v).ok_or_else(|| absent(v.into()))?;
        }
        draft.write_pcurves(g, cx.doc).map_err(LocalDefect::Pcurves)
    }
}

/// The sum of a point's coordinates' magnitudes.
fn mag(p: Point3) -> f64 {
    p.x.abs() + p.y.abs() + p.z.abs()
}

/// The circle an edge runs on, if it is a circle's arc.
fn circle_of(geom: &EdgeGeom) -> Option<Circle> {
    match &geom.shape {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => Some(*c),
        _ => None,
    }
}

#[cfg(test)]
mod tests;
