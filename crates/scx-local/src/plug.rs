// Written for solidcorex. Apache-2.0.
//! A hole's chamfer run on once the hole's wall is deleted, closed by Booleans (SolidCraft's
//! `heal_by_cone` and `cone_past_floor`, `kernel-solidcore/src/delete_face.rs`, over
//! `solidcore-local/src/cone_plug.rs`; #36407).
//!
//! A chamfer on a hole's rim is a cone between the top and the hole's wall. With the wall
//! deleted (and its floor, where the hole is blind) nothing is left for the cone to stop at, so
//! it runs on, narrowing, to its apex. The closure by the neighbours looks at the cone alone,
//! and [`delete_faces`](crate::delete_faces) refuses it where the cone on its way meets other
//! faces of the part: the underside of a thin plate, a bore across. The gap closes here by the
//! solids that change instead, and the Boolean trims them against every face of the body:
//!
//! - **The ring** is the part of the hole outside the cone, from the rim down to the plane the
//!   wall ended on: air that becomes material. With the apex short of that plane it is the
//!   hole's cylinder with a conical dent.
//! - **The tip** is the cone past a deleted floor, from the floor to the apex: material that
//!   becomes air. Past a kept underside there is only air, and no tip.
//!
//! The cone stops where it comes out of the material under the floor, as it does at a through
//! hole's underside: a second plate past a gap is left alone. A tip that would cut the body's
//! material into more pieces (the end of a boss under a thin plate) is no closure.
//!
//! A selection that is not this shape is `None`, and the caller keeps its refusal.

use std::collections::BTreeSet;

use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeShape, FaceId, Origin, RegionId};
use scx_curve::{Curve, CurveError};
use scx_make::{RevolveFaces, Turn, Wall};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::delete::Deleted;
use crate::error::{LocalDefect, LocalError};
use crate::wedge::tool_faces_as;

/// How far square or along directions may be off (the sine of the angle), as `cone_plug`'s.
const SQUARE: f64 = 1e-9;

/// A hole's wall deleted under its chamfer. Heights run along `axis` from the cone's apex.
#[derive(Clone, Debug)]
struct Hole {
    /// The chamfer's face.
    cone: FaceId,
    /// The kept face the wall ended on, where the hole goes through.
    end: Option<FaceId>,
    apex: Point3,
    /// The unit axis, from the apex into the cone.
    axis: Vec3,
    /// The direction from the axis to the seam of the chamfer's cone.
    seam: Vec3,
    /// The wall's radius.
    radius: f64,
    /// The height of the circle where the cone met the wall.
    rim: f64,
    /// The height of the plane the wall ended on.
    floor: f64,
}

impl Hole {
    /// The cone's radius per unit of height.
    fn slope(&self) -> f64 {
        self.radius / self.rim
    }

    /// The frame whose `x, y` plane holds `(radius, height)` and whose y axis is the hole's.
    /// The ring and the tip start on the chamfer's own seam, so the grown cone keeps one
    /// straight seam and what crosses it is cut there.
    fn plane(&self) -> Option<Frame> {
        Frame::new(self.apex, self.seam.cross(self.axis), self.seam)
    }
}

/// The hole whose wall and floor `gone` is, or `None` for any other shape.
fn hole(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    flipped: &impl Fn(FaceId) -> Result<bool, LocalError>,
    tol: f64,
) -> Result<Option<Hole>, LocalError> {
    let mut walls = Vec::new();
    let mut floors = Vec::new();
    for &f in gone {
        match body.face(f).map(scx_brep::Face::surface) {
            Some(Surface::Cylinder(c)) => walls.push(c),
            Some(Surface::Plane(p)) => floors.push((f, p)),
            _ => return Ok(None),
        }
    }
    let Some(wall) = walls.first() else {
        return Ok(None);
    };
    // The faces across the gap's edges: cones at the rim, planes at the other end.
    let mut cones = BTreeSet::new();
    let mut ends = BTreeSet::new();
    let mut rim: Option<(Point3, f64)> = None;
    for &f in gone {
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        for u in face.uses() {
            let edge = u.edge();
            for n in edge.fins().map(|x| x.face).filter(|n| !gone.contains(n)) {
                match body.face(n).map(scx_brep::Face::surface) {
                    Some(Surface::Cone(_)) => {
                        let EdgeShape::Curve {
                            curve: Curve::Circle(c),
                            ..
                        } = edge.shape()
                        else {
                            return Ok(None);
                        };
                        let (o, r) = (c.frame().origin(), c.radius().mm());
                        if rim.is_some_and(|(p, q)| p.distance(o) > tol || (q - r).abs() > tol) {
                            return Ok(None);
                        }
                        rim = rim.or(Some((o, r)));
                        cones.insert(n);
                    }
                    Some(Surface::Plane(_)) => {
                        ends.insert(n);
                    }
                    _ => return Ok(None),
                }
            }
        }
    }
    let (Some((at, radius)), Some(&cone), None) = (rim, cones.first(), cones.iter().nth(1)) else {
        return Ok(None);
    };
    let Some(Surface::Cone(c)) = body.face(cone).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    // A hole's cone, its outward side towards the axis.
    if (c.sense() == Sense::Forward) != flipped(cone)? {
        return Ok(None);
    }
    let apex = c.pole().point;
    let seam = c.frame().x().as_vec();
    let Some(axis) = (at - apex).normalized() else {
        return Ok(None);
    };
    let axis = axis.as_vec();
    let height = |p: Point3| (p - apex).dot(axis);
    let off_axis = |p: Point3| (p - apex).cross(axis).length();
    let rim = height(at);
    let along = |d: Vec3| d.cross(axis).length() <= SQUARE;
    if radius <= tol
        || rim <= tol
        || !along(c.frame().z().as_vec())
        || walls.iter().any(|w| {
            !along(w.frame().z().as_vec())
                || off_axis(w.frame().origin()) > tol
                || (w.radius().mm() - wall.radius().mm()).abs() > tol
                || (w.radius().mm() - radius).abs() > tol
        })
    {
        return Ok(None);
    }
    // One plane square to the axis ends the wall: a floor deleted with it, or a face that stays.
    let end = match (floors.as_slice(), ends.first(), ends.iter().nth(1)) {
        ([_, ..], None, _) => None,
        ([], Some(&end), None) => Some(end),
        _ => return Ok(None),
    };
    let mut floor: Option<f64> = None;
    for f in floors.iter().map(|f| f.0).chain(end) {
        let Some(Surface::Plane(p)) = body.face(f).map(scx_brep::Face::surface) else {
            return Ok(None);
        };
        let h = height(p.frame().origin());
        if !along(p.frame().z().as_vec()) || floor.is_some_and(|x| (x - h).abs() > tol) {
            return Ok(None);
        }
        floor = floor.or(Some(h));
    }
    let Some(floor) = floor.filter(|h| *h < rim - tol && h.abs() > tol) else {
        return Ok(None);
    };
    // The kept end reaches nowhere inside the wall: a narrower bore under a counterbore would
    // be closed by the ring's end.
    let narrower = |f: FaceId| {
        body.face(f)
            .is_none_or(|f| f.uses().any(|u| off_axis(u.start().point()) < radius - tol))
    };
    if end.is_some_and(narrower) {
        return Ok(None);
    }
    Ok(Some(Hole {
        cone,
        end,
        apex,
        axis,
        seam,
        radius,
        rim,
        floor,
    }))
}

/// The ring of `h` (module docs) and the face of the body each of its faces lies on.
///
/// # Errors
///
/// The stop, or the budget spent, in the maker.
#[allow(clippy::type_complexity)]
fn ring(h: &Hole, cx: &mut Cx<'_>) -> Result<Option<(Brep, Vec<(FaceId, FaceId)>)>, LocalError> {
    let dent = h.floor < 0.0;
    let inner = if dent { 0.0 } else { h.floor * h.slope() };
    let mut outline = vec![[inner, h.floor], [h.radius, h.floor], [h.radius, h.rim]];
    if dent {
        outline.push([0.0, 0.0]);
    }
    let Some(made) = turned(h, &outline, cx)? else {
        return Ok(None);
    };
    let Some(walls) = made.faces.walls.first() else {
        return Ok(None);
    };
    let on = [(0, h.end), (2, Some(h.cone))];
    let lies = on
        .into_iter()
        .filter_map(|(i, f)| match walls.get(i) {
            Some(Wall::Face(g)) => Some((*g, f?)),
            _ => None,
        })
        .collect();
    Ok(Some((made.body, lies)))
}

/// `outline`, in `(radius, height)`, turned about the hole's axis; `None` where it is no region
/// or no maker takes it.
///
/// # Errors
///
/// The stop, or the budget spent, in the maker.
fn turned(
    h: &Hole,
    outline: &[[f64; 2]],
    cx: &mut Cx<'_>,
) -> Result<Option<scx_make::Made<RevolveFaces>>, LocalError> {
    let at = |i: usize| {
        outline
            .get(i % outline.len())
            .map(|p| Point2::new(p[0], p[1]))
    };
    let sides = (0..outline.len())
        .map(|i| Some(Segment::line(at(i)?, at(i + 1)?)))
        .collect::<Option<Vec<_>>>();
    let (Some(sides), Some(plane)) = (sides, h.plane()) else {
        return Ok(None);
    };
    let Ok(region) = Region::new(sides, Vec::new(), cx.doc.resolution()) else {
        return Ok(None);
    };
    made(cx, |cx| scx_make::revolve(&region, &plane, Turn::Full, cx))
}

/// Whether an edge of the tool `body` is no longer than the Boolean's reach, the resolution and the rounding of
/// copies of its places: its two ends would be one place there.
///
/// # Errors
///
/// The stop, or the budget spent: asked for all that the tool's box reads, and for each edge before it is read.
// perf: the Boolean reads the same box next; here it costs its walk, and the chord of each edge.
fn ends_as_one(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<bool, LocalError> {
    body.read_boxes_by(|n| crate::room::pay(n, budget, stop))?;
    let size = body.bounding_box().map_or(0.0, |b| {
        let (p, q) = (b.min(), b.max());
        [p.x, p.y, p.z, q.x, q.y, q.z]
            .into_iter()
            .fold(0.0, |m: f64, c| m.max(c.abs()))
    });
    let least = coincidence_reach_3d(body.resolution(), Accuracy::ZERO, Accuracy::ZERO, size);
    for e in body.edges() {
        crate::room::pay(1, budget, stop)?;
        if let EdgeShape::Curve { curve, interval } = e.shape()
            && scx_brep::edge_within(curve, *interval, least)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// What the maker `make` made, `None` where it does not take the shape: its stop and its budget are the
/// operation's, not an answer about the shape.
///
/// A tool with an edge no longer than the Boolean's reach is none either (row PF10945). It may be a body, one of
/// exactly the resolution is, but the Boolean still reads places so near as one, so its two ends would be one
/// vertex there ([`BooleanRefusal::VerticesWithinCoincidence`](scx_boolean::BooleanRefusal)): the caller goes on
/// as where no maker takes the shape. What that look costs is noted as unreported, whatever it answers: the
/// caller adds it to the report of what it makes.
pub(crate) fn made<R>(
    cx: &mut Cx<'_>,
    make: impl FnOnce(&mut Cx<'_>) -> Result<scx_make::Made<R>, scx_make::MakeError>,
) -> Result<Option<scx_make::Made<R>>, LocalError> {
    let mut budget = cx.budget();
    match cx.metered(&mut budget, make) {
        Ok(made) => {
            // On what the maker left of the one budget.
            let before = budget.used();
            let short = ends_as_one(&made.body, &mut budget, cx.stop);
            // Charged as the makers charge theirs, and told apart, as no report has it.
            let looked = budget.used() - before;
            cx.scratch.note_charged(looked);
            cx.scratch.note_unreported(looked);
            Ok((!short?).then_some(made))
        }
        Err(e) => match e.kind() {
            ErrorKind::Cancelled => Err(LocalError::Stopped),
            ErrorKind::Exhausted => Err(LocalDefect::Curve(CurveError::Exhausted(Exhausted {
                limit: cx.budget().limit(),
            }))
            .into()),
            _ => Ok(None),
        },
    }
}

/// The tip of `h` as the body has it to lose (module docs): the whole cone past the floor, or,
/// where the material in it is in several pieces, those that reach the floor.
///
/// # Errors
///
/// [`LocalError::Stopped`] when the stop flag was set.
fn tip(body: &Brep, h: &Hole, cx: &mut Cx<'_>) -> Result<Option<Brep>, LocalError> {
    let Some(frame) = h
        .plane()
        .and_then(|p| Frame::new(h.apex, h.axis, p.x().as_vec()))
    else {
        return Ok(None);
    };
    let radii = [Length::from_mm(0.0), Length::from_mm(h.floor * h.slope())];
    let cone = made(cx, |cx| {
        scx_make::cone(&frame, radii, Length::from_mm(h.floor), cx)
    });
    let Some(cone) = cone? else {
        return Ok(None);
    };
    let shared = match scx_boolean::boolean(body, &cone.body, BooleanOp::Intersect, cx) {
        Ok(done) => {
            cx.scratch.note_unreported(done.report.work);
            done.body
        }
        Err(BooleanError::Cancelled) => return Err(LocalError::Stopped),
        Err(e @ BooleanError::Exhausted { .. }) => return Err(LocalError::Boolean(e)),
        Err(_) => return Ok(None),
    };
    if shared.lumps().count() < 2 {
        return Ok(Some(cone.body));
    }
    let tol = body.resolution().xsect().mm();
    let on_floor = |s: &Surface| {
        matches!(s, Surface::Plane(p)
            if p.frame().z().as_vec().cross(h.axis).length() <= SQUARE
                && ((p.frame().origin() - h.apex).dot(h.axis) - h.floor).abs() <= tol)
    };
    let holds = |lump: RegionId| {
        shared.region(lump).is_some_and(|r| {
            r.shells()
                .any(|s| s.faces().any(|(f, _)| on_floor(f.surface())))
        })
    };
    let under: Vec<RegionId> = shared.lumps().filter(|&l| holds(l)).collect();
    if under.is_empty() {
        return Ok(None);
    }
    Ok(shared.part(&under, cx.doc).ok().map(|(body, _)| body))
}

/// The face of `after` that carries on the body's face `f`: itself, or the face made of it.
pub(crate) fn carried(after: &Brep, changes: &Changes, f: FaceId) -> Option<FaceId> {
    if after.face(f).is_some() {
        return Some(f);
    }
    let of = |o: &Origin| *o == Origin::Face(f);
    let created = &changes.faces.created;
    created
        .iter()
        .find(|(_, os)| os.iter().any(of))
        .map(|c| c.0)
        .or_else(|| {
            let merged = &changes.faces.merged;
            merged
                .iter()
                .find(|m| m.absorbed.contains(&f) || m.taken.iter().any(of))
                .map(|m| m.survivor)
        })
}

/// The deletion of `gone`, a hole's wall under its chamfer (with its floor where the hole is
/// blind), closed by the chamfer's cone run on through the body (module docs). `None` where the
/// selection is not that shape, does not confirm against the body, or a Boolean does not
/// answer.
///
/// # Errors
///
/// [`LocalError::Stopped`] when the stop flag was set, and the defects of `flipped`.
pub(crate) fn heal_by_plug(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    flipped: impl Fn(FaceId) -> Result<bool, LocalError>,
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Deleted>>, LocalError> {
    let since = cx.scratch.unreported();
    let mut done = healed(body, gone, flipped, tol, cx)?;
    if let Some(done) = &mut done {
        done.report.work += cx.scratch.take_unreported(since);
    }
    Ok(done)
}

/// [`heal_by_plug`], what it only read noted as unreported.
fn healed(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    flipped: impl Fn(FaceId) -> Result<bool, LocalError>,
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Deleted>>, LocalError> {
    let Some(h) = hole(body, gone, &flipped, tol)? else {
        return Ok(None);
    };
    let Some((tool, lies)) = ring(&h, cx)? else {
        return Ok(None);
    };
    let step = |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| match scx_boolean::boolean(a, b, op, cx) {
        Ok(done) => Ok(Some(done)),
        Err(BooleanError::Cancelled) => Err(LocalError::Stopped),
        Err(e @ BooleanError::Exhausted { .. }) => Err(LocalError::Boolean(e)),
        Err(_) => Ok(None),
    };
    // The whole ring is air before it is added, and so is a slab of it past a kept underside:
    // material that comes in from any side (a rib across the hole) is no blind hole's.
    let mut air = vec![tool.clone()];
    if h.end.is_some() {
        let (inner, past) = ((h.floor * h.slope()).max(0.0), h.floor - 0.02 * h.radius);
        let slab = [
            [inner, past],
            [h.radius, past],
            [h.radius, h.floor],
            [inner, h.floor],
        ];
        let Some(slab) = turned(&h, &slab, cx)? else {
            return Ok(None);
        };
        air.push(slab.body);
    }
    // perf: one Boolean, two where an end is kept, on a deletion the plain closure refused.
    for a in &air {
        match step(body, a, BooleanOp::Intersect, cx)? {
            Some(shared) => {
                cx.scratch.note_unreported(shared.report.work);
                if shared.body.faces().len() > 0 {
                    return Ok(None);
                }
            }
            None => return Ok(None),
        }
    }
    let Some(filled) = step(body, &tool, BooleanOp::Union, cx)? else {
        return Ok(None);
    };
    let mut changes = filled.changes;
    tool_faces_as(&mut changes, |g| {
        lies.iter().find(|l| l.0 == g).map(|l| l.1)
    });
    let filled: Done<Deleted> = Done::new(filled.body, changes, filled.report.kind());
    if h.end.is_some() || h.floor <= 0.0 {
        return Ok(Some(filled));
    }
    let Some(tool) = tip(body, &h, cx)? else {
        cx.scratch.note_unreported(filled.report.work);
        return Ok(None);
    };
    let grown = carried(&filled.body, &filled.changes, h.cone);
    let walls: BTreeSet<FaceId> = tool
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cone(c) if c.pole().point.distance(h.apex) <= tol),
        )
        .map(scx_brep::Face::id)
        .collect();
    let Some(cut) = step(&filled.body, &tool, BooleanOp::Subtract, cx)? else {
        cx.scratch.note_unreported(filled.report.work);
        return Ok(None);
    };
    if cut.body.lumps().count() > body.lumps().count() {
        cx.scratch
            .note_unreported(filled.report.work + cut.report.work);
        return Ok(None);
    }
    let mut changes = cut.changes;
    tool_faces_as(&mut changes, |g| grown.filter(|_| walls.contains(&g)));
    Ok(Some(filled.then(Done::new(
        cut.body,
        changes,
        cut.report.kind(),
    ))))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::Document;
    use scx_num::vector3d::Vec3;

    use super::*;

    /// The prism 1 tall on the outline of ten corners whose last side is `last` long.
    fn tool(last: f64) -> Brep {
        let doc = Document::default();
        let mut at: Vec<Point2> = (0..5).map(|i| Point2::new(f64::from(i), 0.0)).collect();
        at.extend((0..4).map(|i| Point2::new(4.0 - f64::from(i), 3.0)));
        at.push(Point2::new(0.0, last));
        let side = |i: usize| Segment::line(at[i], at[(i + 1) % at.len()]);
        let region =
            Region::new((0..at.len()).map(side).collect(), vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::ZERO, Length::from_mm(1.0));
        let settings = scx_brep::op::Settings::new();
        let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        scx_make::extrude(&region, &frame, span, &mut cx)
            .unwrap()
            .body
    }

    /// The whole walk of a tool with no short edge is paid before it is read, whether or not its box was read
    /// before; one unit less, or the stop, ends it; and a short edge is found wherever it stands.
    #[test]
    fn the_look_for_an_edge_the_boolean_reads_as_a_point_is_paid() {
        let stop = Stop::new();
        for (last, short) in [
            (1.0, false),
            (1.1e-5, false),
            (1.000_1e-5, false),
            // over the resolution, so a maker takes it, by less than the numbers here round by
            (1e-5 + 5e-15, true),
        ] {
            assert_eq!(
                ends_as_one(&tool(last), &mut Budget::unlimited(), &stop).unwrap(),
                short,
                "{last:e}"
            );
        }
        let used = |b: &Brep| {
            let mut budget = Budget::unlimited();
            assert!(!ends_as_one(b, &mut budget, &stop).unwrap());
            budget.used()
        };
        let need = used(&tool(1.0));
        let read = tool(1.0);
        read.bounding_box().unwrap();
        assert_eq!(used(&read), need);
        // each face, edge and vertex and each edge's own look, at least
        assert!(need as usize >= 12 + 2 * 30 + 20, "{need}");
        assert!(!ends_as_one(&tool(1.0), &mut Budget::new(need), &stop).unwrap());
        for grant in [0, 1, need / 2, need - 30, need - 1] {
            let e = ends_as_one(&tool(1.0), &mut Budget::new(grant), &stop).unwrap_err();
            let LocalError::Defect(LocalDefect::Curve(CurveError::Exhausted(e))) = e else {
                unreachable!("{e:?}");
            };
            assert_eq!(e.limit, grant);
        }
        let stop = Stop::new();
        stop.set();
        let e = ends_as_one(&tool(1.0), &mut Budget::unlimited(), &stop).unwrap_err();
        assert!(matches!(e, LocalError::Stopped), "{e:?}");
    }
}
