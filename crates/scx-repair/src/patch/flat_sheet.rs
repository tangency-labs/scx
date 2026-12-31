// Written for solidcorex. Apache-2.0.
//! A patch on the outline of a flat sheet (#2759): it bounds the sheet itself and no hole in it. Laid
//! beside the sheet it would cover it a second time, so it takes the sheet's place, on the outline's
//! own edges and facing the way the sheet does. The pin's `patch_edges` makes the same face, alone.
//!
//! The sheet is every face reached from the rim across shared edges, all within less than the resolution of
//! one plane: one face or many, planes or nets. What else the body holds stays. A rim inside the sheet that
//! was not picked goes with the faces round it: the patch fills the whole outline.
//!
//! **What stands in the way.** The patch fills holes that were open, and other material of the body can
//! stand in one: another sheet, a post, the end of a solid in the same plane. The patch is held against
//! every kept face its box meets, and where one crosses or touches it, or that is not decided, the
//! patch is refused ([`PatchCause::Obstructed`]). Only a face that touched the sheet before may go on
//! touching it there, where it is proved clear of every hole that the patch fills, the hole's rim included,
//! and shares no vertex with the sheet inside its outline: the patch has none there.
//!
//! **Outline or hole.** The one rim of a flat sheet is its outline. Of several the loop's area tells, by
//! its proved sign: about the face it is a loop of, or else about the sheet's plane. Where neither can
//! be read (a sheet of several nets with several rims), or the sign is not proved, the loop is taken as a
//! hole, as before: that older way can still cover the sheet a second time.

use std::collections::{BTreeSet, VecDeque};

use scx_brep::{
    Brep, Document, Draft, EdgeId, EdgeUse, Entity, Face, FaceId, FaceRecord, LoopRecord, ShellId,
    UseGeom, VertexId,
};
use scx_check::{CheckError, Finding, Undecided};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::tol::least_apart_along;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, plane_bound};

use super::{
    Fail, Fill, Placed, Raise, Run, STATIONS, defect, holed, loops, pcurve_fail, plane_of,
    raise_to, sides_of,
};
use crate::error::{PatchCause, RepairCause, RepairDefect, RepairError};

/// A flat sheet whose outline is patched.
pub(super) struct Sheet {
    /// Its faces, all replaced by the patch.
    faces: BTreeSet<FaceId>,
    /// The edges and vertices only they use, off the outline.
    edges: BTreeSet<EdgeId>,
    vertices: BTreeSet<VertexId>,
    pub sides: [ShellId; 2],
    /// Its plane, facing as its faces do.
    frame: Frame,
    /// The outline as the sheet runs it, from its lowest edge.
    pub outline: Vec<Run>,
    /// How far its edges may stand off the plane: the resolution, or the widest accuracy recorded of
    /// one of them.
    within: Length,
}

/// What the reading is charged to.
struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Meter<'_> {
    fn pay(&mut self, n: u64) -> Result<(), RepairError> {
        self.stop.check().map_err(|_| RepairError::Cancelled)?;
        let out = |_| RepairError::Exhausted { item: 0, work: 0 };
        self.budget.charge(n).map_err(out)
    }

    /// Pays for the face's box over its trims and for what it keeps.
    fn region(&mut self, face: Face<'_>) -> Result<(), RepairError> {
        for u in face.uses() {
            self.pay(1 + u.geom().stored_points())?;
        }
        face.uv_box_by(|n| self.pay(n)).map(drop)
    }

    /// Whether the loop is proved to bound its region on `surface` from outside.
    fn is_outer(&mut self, surface: &Surface, l: &LoopRecord) -> Result<bool, RepairError> {
        for u in &l.uses {
            self.pay(1 + u.geom.stored_points())?;
        }
        let outer = l.is_outer_paid(surface, |n| self.pay(n as u64))?;
        Ok(outer == Some(true))
    }
}

/// The faces reached from the rim, and their edges.
struct Reached {
    faces: BTreeSet<FaceId>,
    nets: Vec<FaceId>,
    /// The first plane met.
    plane: Option<Plane>,
    /// The edges with a face on one side only, and those between two.
    open: BTreeSet<EdgeId>,
    inner: BTreeSet<EdgeId>,
}

/// The flat sheet that the open loop `hole`, run as a hole of it, is the outline of; `None` where it is
/// a hole, or what it bounds is not proved flat.
// perf: the walk ends at the first face off the plane, so a missing wall of a solid is told from the
// face or two beside it. A large flat sheet is read whole.
pub(super) fn outlined(
    body: &Brep,
    hole: &[Run],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Sheet>, RepairError> {
    let bug = || RepairError::Defect(RepairDefect::Draft);
    let mut meter = Meter { budget, stop };
    let zone = body.resolution().zone().mm();
    meter.pay(1 + hole.len() as u64)?;
    let Some(first) = hole.first() else {
        return Ok(None);
    };
    let from = body.edge(first.edge).ok_or_else(bug)?;
    let from = from.fins().next().ok_or_else(bug)?.face;
    let sides = body.face(from).ok_or_else(bug)?.record().sides;
    let flat = flat_within(body, hole)?;
    let Some(reached) = reach(body, from, sides, flat, &mut meter)? else {
        return Ok(None);
    };
    let rim: BTreeSet<EdgeId> = hole.iter().map(|r| r.edge).collect();
    if !rim.is_subset(&reached.open) {
        return Ok(None);
    }
    // A hole runs against the faces round it. The patch takes their place, so it runs as they do.
    let mut outline = holed::reversed(hole);
    outline.rotate_right(1);
    let frame = match reached.plane {
        Some(p) => *p.frame(),
        None => match plane_round(body, &outline, zone, &mut meter)? {
            Some(frame) => frame,
            None => return Ok(None),
        },
    };
    for &id in &reached.nets {
        let net = body.face(id).ok_or_else(bug)?;
        meter.region(net)?;
        // With what the net goes on by past an open end that a trim reaches.
        let Some(over) = net.uv_reach_by(|n| meter.pay(n))? else {
            return Ok(None);
        };
        let over = [over.x_interval(), over.y_interval()].map(|i| Ivl::new(i.min(), i.max()));
        let plane = (frame.origin(), frame.z().as_vec());
        if !scx_surface::net_on_plane_by(net.surface(), over, plane, flat, |n| meter.pay(n))? {
            return Ok(None);
        }
    }
    let mut within = body.resolution().zone();
    for r in &outline {
        let edge = body.edge(r.edge).ok_or_else(bug)?;
        if let Some(own) = edge.accuracy() {
            within = Length::from_mm(within.mm().max(own.acc.length().mm()));
        }
    }
    let mut sheet = Sheet {
        faces: reached.faces,
        edges: &reached.inner | &(&reached.open - &rim),
        vertices: BTreeSet::new(),
        sides,
        frame,
        outline,
        within,
    };
    if reached.open.len() > rim.len() {
        // A plane read from the loop itself always faces so that the loop is an outline.
        let known = reached.plane.is_some();
        if !is_outline(body, &sheet, from, known, doc, &mut meter)? {
            return Ok(None);
        }
    }
    sheet.vertices = left_alone(body, hole, &sheet.edges, &mut meter)?;
    Ok(Some(sheet))
}

/// The vertices off the outline `hole` that only the edges `gone` use.
fn left_alone(
    body: &Brep,
    hole: &[Run],
    gone: &BTreeSet<EdgeId>,
    meter: &mut Meter<'_>,
) -> Result<BTreeSet<VertexId>, RepairError> {
    let bug = || RepairError::Defect(RepairDefect::Draft);
    let mut alone = BTreeSet::new();
    if gone.is_empty() {
        return Ok(alone);
    }
    // The first read of a vertex's edges finds those of all of them.
    body.read_stars_by(|n| meter.pay(n as u64))?;
    // Each vertex is read once, a kept one too.
    let mut read: BTreeSet<VertexId> = hole.iter().flat_map(|r| [r.start, r.end]).collect();
    for &e in gone {
        meter.pay(1)?;
        for v in body.edge(e).ok_or_else(bug)?.ends() {
            if !read.insert(v) {
                continue;
            }
            let mut only = true;
            for at in body.vertex(v).ok_or_else(bug)?.edges() {
                meter.pay(1)?;
                if !gone.contains(&at.id()) {
                    only = false;
                    break;
                }
            }
            if only {
                alone.insert(v);
            }
        }
    }
    Ok(alone)
}

/// The kept faces that `found` names, each against `fill`: with a point where one crosses it (`true`) or
/// only meets it, or without where that is open.
fn met(
    (list, open): (Vec<Finding>, Vec<Undecided>),
    fill: FaceId,
) -> Result<Vec<(FaceId, Option<Point3>, bool)>, RepairError> {
    if open.iter().any(Undecided::ran_short) {
        return Err(RepairError::Exhausted { item: 0, work: 0 });
    }
    let other = |a: FaceId, b: FaceId| if a == fill { b } else { a };
    let mut met = Vec::new();
    for f in list {
        match f {
            Finding::FacesCross { a, b, witness, .. } => {
                met.push((other(a, b), Some(witness), true));
            }
            Finding::ShellsTouch { a, b, witness, .. } => {
                met.push((other(a, b), Some(witness), false));
            }
            _ => {}
        }
    }
    for u in open {
        match u {
            Undecided::ShellsTouch { a, b, .. } => met.push((other(a, b), None, false)),
            Undecided::FacesCross { a, b, .. }
            | Undecided::SsiRefused { a, b, .. }
            | Undecided::FacesTangent { a, b, .. } => met.push((other(a, b), None, true)),
            _ => return Err(RepairError::Defect(RepairDefect::Draft)),
        }
    }
    Ok(met)
}

/// Where `face` has one of the vertices `of`.
fn shared(
    body: &Brep,
    face: FaceId,
    of: Option<&BTreeSet<VertexId>>,
    meter: &mut Meter<'_>,
) -> Result<Option<Point3>, RepairError> {
    let bug = || RepairError::Defect(RepairDefect::Draft);
    for u in body.face(face).ok_or_else(bug)?.uses() {
        meter.pay(1)?;
        let v = u.start();
        if of.is_some_and(|of| of.contains(&v.id())) {
            return Ok(Some(v.point()));
        }
    }
    Ok(None)
}

/// How far a face of a flat sheet may stand off its plane: less than the resolution. One that stands off by
/// exactly that is a shape of its own and stays (D190), also where it is drawn a rounding under it
/// ([`least_apart_along`], the way that rounds most from the places the loop reaches).
fn flat_within(body: &Brep, hole: &[Run]) -> Result<f64, RepairError> {
    let mut at = [0.0_f64; 3];
    for r in hole {
        let v = body.vertex(r.start);
        let p = v.ok_or(RepairError::Defect(RepairDefect::Draft))?.point();
        for (a, c) in at.iter_mut().zip([p.x, p.y, p.z]) {
            *a = a.max(c.abs());
        }
    }
    let [x, y, z] = at;
    let res = body.resolution();
    let least = least_apart_along(res, Vec3::new(x, y, z), at);
    // Where the rounding is more than that rule allows for, by its own limit.
    Ok(least
        .map_or_else(|| res.zone().mm() * (15.0 / 16.0), Length::mm)
        .next_down())
}

/// The faces joined to `from` across shared edges; `None` as soon as one is neither a plane within
/// `zone` of the first, facing its way, nor a net, or where the faces are not one sheet with `sides` on
/// both.
fn reach(
    body: &Brep,
    from: FaceId,
    sides: [ShellId; 2],
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Reached>, RepairError> {
    let bug = || RepairError::Defect(RepairDefect::Draft);
    let mut of = Reached {
        faces: BTreeSet::from([from]),
        nets: Vec::new(),
        plane: None,
        open: BTreeSet::new(),
        inner: BTreeSet::new(),
    };
    let mut next = VecDeque::from([from]);
    while let Some(id) = next.pop_front() {
        meter.pay(1)?;
        let face = body.face(id).ok_or_else(bug)?;
        if face.record().sides != sides || sides[0] != sides[1] {
            return Ok(None);
        }
        match face.surface() {
            Surface::Plane(p) => match &of.plane {
                None => of.plane = Some(*p),
                Some(q) => {
                    // At one corner first, which tells a wall without reading its trims.
                    let at = |b: Option<Extent3d>| {
                        b.is_some_and(|b| plane_bound(p, q, &b).is_ok_and(|gap| gap <= zone))
                    };
                    let corner = face.uses().next().map(|u| u.start().point());
                    if !at(corner.and_then(|c| Extent3d::from_corners(c, c))) {
                        return Ok(None);
                    }
                    meter.region(face)?;
                    if !at(face.surface_box()) {
                        return Ok(None);
                    }
                }
            },
            Surface::Nurbs(_) => of.nets.push(id),
            _ => return Ok(None),
        }
        for u in face.uses() {
            meter.pay(1)?;
            let edge = u.edge();
            let mut fins = edge.fins();
            match (fins.next(), fins.next(), fins.next()) {
                (Some(_), None, _) => {
                    of.open.insert(edge.id());
                }
                // Two uses that run against each other: both faces face one way.
                (Some(a), Some(b), None) if a.sense != b.sense => {
                    of.inner.insert(edge.id());
                    for f in [a.face, b.face] {
                        if of.faces.insert(f) {
                            next.push_back(f);
                        }
                    }
                }
                _ => return Ok(None),
            }
        }
    }
    Ok(Some(of))
}

/// The plane the loop `runs` lies on within `zone`, facing so that it runs counter-clockwise.
fn plane_round(
    body: &Brep,
    runs: &[Run],
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Frame>, RepairError> {
    let sides = sides_of(body, runs).map_err(|_| RepairError::Defect(RepairDefect::Draft))?;
    for (curve, _, _) in &sides {
        let poles = match curve {
            Curve::Nurbs(net) => net.points().len() as u64,
            _ => 0,
        };
        meter.pay(STATIONS as u64 + poles)?;
    }
    Ok(plane_of(&sides, zone))
}

/// Whether the loop is the outline of a `sheet` with other rims, by the proved sign of its area: of the
/// face `from` it is a loop of, or on the plane, where that is `known` to face as the sheet does.
fn is_outline(
    body: &Brep,
    sheet: &Sheet,
    from: FaceId,
    known: bool,
    doc: Document,
    meter: &mut Meter<'_>,
) -> Result<bool, RepairError> {
    let bug = || RepairError::Defect(RepairDefect::Draft);
    let rim: BTreeSet<EdgeId> = sheet.outline.iter().map(|r| r.edge).collect();
    let face = body.face(from).ok_or_else(bug)?;
    let whole =
        |l: &&LoopRecord| l.uses.len() == rim.len() && l.uses.iter().all(|u| rim.contains(&u.edge));
    if let Some(l) = face.record().loops.iter().find(whole) {
        return meter.is_outer(face.surface(), l);
    }
    if !known {
        return Ok(false);
    }
    // Several faces share the loop: it is drawn on the plane, on a draft of its own.
    meter.pay(sheet.outline.len() as u64)?;
    let mut draft = body.edit();
    let id = match sheet.face_in(&mut draft, doc, meter.budget, meter.stop) {
        Ok((id, _)) => id,
        Err(Fail::Error(e)) => return Err(e),
        Err(Fail::Item(_)) => return Ok(false),
    };
    let made = draft.face(id).ok_or_else(bug)?.record();
    let lone = made.loops.first().ok_or_else(bug)?;
    meter.is_outer(&made.surface, lone)
}

/// Raises each edge of `projected` that stands farther off the plane than it says to that.
fn raise(
    draft: &mut Draft,
    projected: &[scx_brep::Projected],
    doc: Document,
) -> Result<Vec<Raise>, Fail> {
    let mut raised = Vec::new();
    for p in projected {
        let at = Entity::Edge(p.edge);
        raise_to(draft, at, p.gap.upper(), doc.resolution(), &mut raised)?;
    }
    Ok(raised)
}

impl Sheet {
    /// The body without the sheet, its outline left with no face.
    pub fn taken_off(&self, body: &Brep) -> Result<Draft, RepairError> {
        let bug = || RepairError::Defect(RepairDefect::Draft);
        let mut draft = body.edit();
        for &f in &self.faces {
            draft.remove_face(f).ok_or_else(bug)?;
        }
        for &e in &self.edges {
            draft.remove_edge(e).ok_or_else(bug)?;
        }
        for &v in &self.vertices {
            draft.remove_vertex(v).ok_or_else(bug)?;
        }
        Ok(draft)
    }

    /// Whether the patch `fill` of `made` is clear of all that `body` keeps beside the sheet.
    ///
    /// A face that crosses or touches the patch stands in its way. One that touched the sheet before, as a
    /// sheet laid against its outline does, may go on touching it there: it is clear of all that the patch
    /// covers anew, the holes with their rims. It holds no vertex of the sheet inside the outline either:
    /// the patch would touch that point without it.
    ///
    /// # Errors
    ///
    /// [`PatchCause::Obstructed`], naming the face, also where it is not decided; the budget, the stop.
    // perf: every face whose box meets the patch's is asked, a face that only stands beside the sheet too.
    pub fn clear(
        &self,
        body: &Brep,
        (made, fill): (&Brep, FaceId),
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), RepairError> {
        let pairs = |on: &Brep, of: FaceId, meter: &mut Meter<'_>| {
            on.read_boxes_by(|n| meter.pay(n as u64))?;
            let mut pairs = Vec::new();
            if let Some(b) = on.face(of).and_then(Face::bounding_box) {
                let pay = |n| meter.pay(n as u64);
                on.walk_faces_meeting(b, pay, |f| pairs.push(f.id()))?;
            }
            pairs.sort_unstable();
            Ok::<_, RepairError>(pairs)
        };
        let asked = |on: &Brep, of: FaceId, with: Vec<FaceId>, budget: &mut Budget| {
            let pairs: Vec<_> = with.iter().map(|&g| (g.min(of), g.max(of))).collect();
            let found = scx_check::faces_touch_pairs(on, &pairs, budget, stop);
            let found = found.map_err(|e| match e {
                CheckError::Cancelled => RepairError::Cancelled,
                _ => RepairError::Exhausted { item: 0, work: 0 },
            })?;
            met(found, of)
        };
        let mut beside = pairs(made, fill, &mut Meter { budget, stop })?;
        beside.retain(|&g| g != fill);
        // The holes filled, made once a face asks for them.
        let mut filled = None;
        let mut inside = None;
        for (face, mut at, crosses) in asked(made, fill, beside, budget)? {
            let mut held = None;
            if !crosses && at.is_some() {
                let meter = &mut Meter { budget, stop };
                if inside.is_none() {
                    inside = Some(self.vertices_inside(body, meter)?);
                }
                // Contact that a shared vertex holds is no finding of the pair.
                held = shared(body, face, inside.as_ref(), meter)?;
            }
            if held.is_some() {
                at = held;
            } else if !crosses && at.is_some() {
                let mut before = pairs(body, face, &mut Meter { budget, stop })?;
                before.retain(|g| self.faces.contains(g));
                let before = asked(body, face, before, budget)?;
                if before.iter().any(|(_, at, _)| at.is_some()) {
                    if filled.is_none() {
                        filled = Some(self.holes_filled(body, doc, budget, stop)?);
                    }
                    if let Some(Some((on, holes))) = &filled {
                        let anew = asked(on, face, holes.clone(), budget)?;
                        let Some(first) = anew.first() else {
                            continue;
                        };
                        at = first.1;
                    }
                }
            }
            let edges = self.outline.iter().map(|r| r.edge).collect();
            let cause = PatchCause::Obstructed { edges, face, at };
            return Err(RepairError::Cause(RepairCause::Patch(cause)));
        }
        Ok(())
    }

    /// The vertices of the sheet's edges that are not on its outline: the patch has none of them.
    fn vertices_inside(
        &self,
        body: &Brep,
        meter: &mut Meter<'_>,
    ) -> Result<BTreeSet<VertexId>, RepairError> {
        let bug = || RepairError::Defect(RepairDefect::Draft);
        meter.pay(self.outline.len() as u64 + self.edges.len() as u64)?;
        let on: BTreeSet<VertexId> = self.outline.iter().flat_map(|r| [r.start, r.end]).collect();
        let mut inside = BTreeSet::new();
        for &e in &self.edges {
            inside.extend(body.edge(e).ok_or_else(bug)?.ends());
        }
        Ok(&inside - &on)
    }

    /// `body` with a face on the sheet's plane in each hole of the sheet, and those faces: what the patch
    /// covers and the sheet did not. `None` where one cannot be made.
    fn holes_filled(
        &self,
        body: &Brep,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Brep, Vec<FaceId>)>, RepairError> {
        let bug = || RepairError::Defect(RepairDefect::Draft);
        let mut meter = Meter { budget, stop };
        let (mut open, mut within) = (Vec::new(), self.within);
        for &e in &self.edges {
            meter.pay(1)?;
            let edge = body.edge(e).ok_or_else(bug)?;
            if edge.fins().nth(1).is_none() {
                open.push(e);
                if let Some(own) = edge.accuracy() {
                    within = Length::from_mm(within.mm().max(own.acc.length().mm()));
                }
            }
        }
        let mut draft = body.edit();
        let mut holes = Vec::new();
        for hole in loops(body, &open)? {
            let Ok(hole) = hole else { return Ok(None) };
            meter.pay(1 + hole.len() as u64)?;
            let made = self
                .face_on(&hole, within, &mut draft, doc, meter.budget, stop)
                .and_then(|(face, projected)| {
                    raise(&mut draft, &projected, doc)?;
                    Ok(face)
                });
            match made {
                Ok(face) => holes.push(face),
                Err(Fail::Error(e)) => return Err(e),
                Err(Fail::Item(_)) => return Ok(None),
            }
        }
        Ok(draft.finish(&doc).ok().map(|(b, _)| (b, holes)))
    }

    /// The patch in `draft`: the sheet's plane inside its outline.
    fn face_in(
        &self,
        draft: &mut Draft,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(FaceId, Vec<scx_brep::Projected>), Fail> {
        self.face_on(&self.outline, self.within, draft, doc, budget, stop)
    }

    /// The sheet's plane inside the loop `runs`, whose edges stand off it by no more than `within`.
    fn face_on(
        &self,
        runs: &[Run],
        within: Length,
        draft: &mut Draft,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(FaceId, Vec<scx_brep::Projected>), Fail> {
        let uses = runs.iter();
        // A placeholder the writer replaces.
        let uses =
            uses.map(|r| EdgeUse::new(r.edge, r.sense, UseGeom::Point(Point2::new(0.0, 0.0))));
        let face = FaceRecord::new(
            Surface::Plane(Plane::new(self.frame)),
            self.sides,
            vec![LoopRecord::new(uses.collect())],
        );
        let face = draft.add_face(face).map_err(|_| defect())?;
        let edges: Vec<EdgeId> = runs.iter().map(|r| r.edge).collect();
        let projected = draft
            .write_pcurves_projecting(face, &doc, within, budget, stop)
            .map_err(|cause| pcurve_fail(stop, &edges, cause))?;
        Ok((face, projected))
    }

    /// The patch in the sheet's place in `draft`, an edge that stands farther off the plane than it
    /// says raised to that.
    pub fn place(
        &self,
        draft: &mut Draft,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Placed, Fail> {
        stop.check()
            .map_err(|_| Fail::Error(RepairError::Cancelled))?;
        budget
            .charge(1)
            .map_err(|_| Fail::Error(RepairError::Exhausted { item: 0, work: 0 }))?;
        let (face, projected) = self.face_in(draft, doc, budget, stop)?;
        let raised = raise(draft, &projected, doc)?;
        Ok(Placed {
            fill: Fill::Plane,
            faces: vec![face],
            inner: Vec::new(),
            jumps: Vec::new(),
            raised,
            matched: None,
            iso: None,
            owed: Vec::new(),
        })
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::pedantic)]

    use super::*;
    use scx_brep::EntityKind;
    use scx_brep::op::PlainCx;
    use scx_planar::{Region, Segment};

    /// The edges at a vertex are found from the whole tables: that is paid for and asks the stop before,
    /// on a body nothing has been read of, its empty slots too.
    #[test]
    fn the_edges_at_the_vertices_are_paid_for_before_they_are_found() {
        let doc = Document::default();
        let square = |a: f64, b: f64| {
            let at = [[a, a], [b, a], [b, b], [a, b]].map(|[x, y]| Point2::new(x, y));
            let ends = at.iter().zip(at.iter().cycle().skip(1));
            ends.map(|(p, q)| Segment::line(*p, *q)).collect::<Vec<_>>()
        };
        let region = Region::new(square(0., 20.), vec![square(5., 15.)], doc.resolution()).unwrap();
        let mut plain = PlainCx::new();
        let made = scx_make::sheet(&[region], &Frame::WORLD, &mut plain.cx(&doc));
        let sheet = made.unwrap().body;
        for empty in [0_u32, 8192, 65536] {
            let cold = || {
                let mut d = sheet.edit();
                d.skip(EntityKind::Edge, empty).unwrap();
                d.finish(&doc).map_err(|u| u.cause).unwrap().0
            };
            let read = |b: &Brep, limit: u64, stop: &Stop| {
                let near = |e: &scx_brep::Edge<'_>, x: f64| {
                    let v = e.ends().map(|v| b.vertex(v).unwrap().point());
                    v.iter()
                        .all(|p| (p.x - 10.).abs().max((p.y - 10.).abs()) == x)
                };
                let ids = |x: f64| b.edges().filter(move |e| near(e, x)).map(|e| e.id());
                let rim: Vec<EdgeId> = ids(10.).collect();
                let hole = loops(b, &rim).unwrap().remove(0).unwrap();
                let gone: BTreeSet<EdgeId> = ids(5.).collect();
                let mut budget = Budget::new(limit);
                let mut meter = Meter {
                    budget: &mut budget,
                    stop,
                };
                let alone = left_alone(b, &hole, &gone, &mut meter)?;
                assert_eq!((hole.len(), alone.len()), (4, 4));
                Ok::<u64, RepairError>(budget.used())
            };
            let going = Stop::new();
            let all = read(&cold(), u64::MAX, &going).unwrap();
            assert!(all >= u64::from(empty) + 16, "{all} for {empty}");
            assert_eq!(read(&cold(), all, &going).unwrap(), all);
            for short in [0, 1, u64::from(empty) / 2, all - 1] {
                let e = read(&cold(), short, &going).unwrap_err();
                assert!(matches!(e, RepairError::Exhausted { .. }), "{e:?}");
            }
            let set = Stop::new();
            set.set();
            let e = read(&cold(), u64::MAX, &set).unwrap_err();
            assert!(matches!(e, RepairError::Cancelled), "{e:?}");
        }
    }
}
