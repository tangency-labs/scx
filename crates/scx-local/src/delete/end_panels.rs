// Written for solidcorex. Apache-2.0.
//! End triangles left by a chord chamfer between two supports.
//! Filling back to the original intersection shrinks each such
//! triangle to the point where its two rails used to meet.
//!
//! Such a triangle is not taken along to make a deletion work, it is gone once the chamfer's two
//! supports meet again: nothing of it is left between its section and the vertex the supports
//! run through. That is proved for each, before anything is built ([`closed_by`]). A face with a
//! hole or a further edge, or one that reaches past the supports, is not deleted: the pick stays
//! as it was, and its refusal names the face ([`EndPanels::named`]). The caller is told of each triangle
//! that closed ([`EndPanels::say`], PF9761).

use super::{Brep, DeleteRefusal, DeleteUnsupported, Deleted, FaceId, Point3, Surface};
use crate::beyond::{convex_behind, covers_hull, outward_normal};
use crate::error::{LocalCause, LocalError, LocalRefusal};
use scx_brep::need::reach;
use scx_brep::op::{Closure, Cx, Done, Mm, UsedUp};
use scx_brep::{Edge, EdgeShape, Face, Use, UseGeom, Vertex, VertexId};
use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_nurbs::Approach;
use scx_surface::{BlendSurface, Definition, blend::Section};
use std::collections::{BTreeMap, BTreeSet};

/// The actual end of a rail. A cut across a blend can trim the
/// rails at different stations, both short of the end of its net.
fn foot(net: &BlendSurface, u: Use<'_>, at: VertexId, tol: f64) -> Option<(bool, Point3)> {
    let UseGeom::Pcurve {
        curve: curve @ Curve2::Line(_),
        interval,
    } = u.geom()
    else {
        return None;
    };
    let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
    let v = net.net().domain().y_interval();
    if a.y != b.y || (a.y != v.min() && a.y != v.max()) {
        return None;
    }
    let (uv, p) = if u.edge().start().id() == at {
        (a, u.edge().start())
    } else {
        (b, u.edge().end())
    };
    let xyz = net.net().point([uv.x, uv.y], [Approach::Above; 2]).ok()?;
    if Point3::from_array(xyz).distance(p.point()) > tol {
        return None;
    }
    let t = if net.flip()[0] { -uv.x } else { uv.x };
    let t = net.base().leader().t(t);
    Some((
        a.y == v.min(),
        net.place().apply(net.base().blend().spine().point(t)),
    ))
}

/// Whether the hull of `curve` over `interval`, with its rounding, is added to `hull`: `false`
/// where a piece of it has none. A unit is charged for each point, and the stop polled at each
/// piece.
fn enclose(
    hull: &mut Vec<(Point3, f64)>,
    (curve, interval): (&Curve, Extent1d),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let (a, b) = (interval.min(), interval.max());
    let (spans, points) = match curve {
        Curve::Nurbs(n) => {
            let ks = n.knots();
            let past = ks.partition_point(|&u| u <= a);
            let spans = ks.partition_point(|&u| u < b).saturating_sub(past);
            (spans, n.degree() + 1)
        }
        // no more than its quarters, and few of them on an edge
        _ => (0, 3),
    };
    budget
        .charge(spans as u64 + 2)
        .map_err(CurveError::Exhausted)?;
    let Some(cuts) = curve.hull_breaks(a, b) else {
        return Ok(false);
    };
    for (&x, &y) in cuts.iter().zip(cuts.iter().skip(1)) {
        stop.check().map_err(|_| LocalError::Stopped)?;
        budget
            .charge(points as u64)
            .map_err(CurveError::Exhausted)?;
        let Some((piece, by)) = curve.hull_points(x, y) else {
            return Ok(false);
        };
        hull.extend(piece.into_iter().map(|p| (p, by)));
    }
    Ok(cuts.len() > 1)
}

/// Whether the flat inside `edges`, with its `corners`, is covered by `support` once that is
/// carried on over it ([`covers_hull`]), `tip` being its corner on both supports. An edge may bow
/// out past its ends (the section of a cylinder is an ellipse), so points whose hull holds all of
/// it are read, with what rounding may put them off. An edge on the support, the last of each
/// triple, needs none where the material is convex. Round a hollow it does: an arc on the wall
/// can run round the hole, so a flat that ends on such an arc is not shown to be covered.
fn covered(
    body: &Brep,
    support: FaceId,
    (tip, corners): (Point3, &[Point3]),
    edges: &[(&Curve, Extent1d, bool)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let Some(convex) = convex_behind(body, support) else {
        return Ok(false);
    };
    let mut hull: Vec<(Point3, f64)> = corners.iter().map(|&p| (p, 0.0)).collect();
    for &(curve, interval, on) in edges {
        let held = on && convex;
        if !held && !enclose(&mut hull, (curve, interval), budget, stop)? {
            return Ok(false);
        }
    }
    Ok(covers_hull(body, support, &hull, tip) == Some(true))
}

/// [`covered`] for the triangle `face`. An edge or corner that records an accuracy past the zone
/// may lie that far outside, so nothing is shown of it.
fn closed_by(
    body: &Brep,
    support: FaceId,
    face: Face<'_>,
    tip: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let res = body.resolution();
    let wide = |a| reach(a, res) > res.zone().mm();
    let (mut corners, mut edges) = (Vec::new(), Vec::new());
    for u in face.uses() {
        let edge = u.edge();
        if wide(edge.accuracy()) || wide(u.start().accuracy()) {
            return Ok(false);
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(false);
        };
        corners.push(u.start().point());
        let on = edge.fins().any(|fin| fin.face == support);
        edges.push((curve, *interval, on));
    }
    covered(body, support, (tip, &corners), &edges, budget, stop)
}

/// A chord chamfer between two supports, and what stands at its ends.
struct Chamfer {
    supports: [FaceId; 2],
    /// The flat at each end that fills the corner there. With one loop of three edges, the
    /// vertex it would shrink to: the point on both supports where its two rails used to meet.
    stands: Vec<(FaceId, Option<Point3>)>,
}

/// The chord chamfer `id` with its ends, `None` for any other face.
fn chamfer(body: &Brep, id: FaceId) -> Option<Chamfer> {
    let face = body.face(id)?;
    let Surface::Procedural(p) = face.surface() else {
        return None;
    };
    let Definition::Blend(net) = p.definition() else {
        return None;
    };
    let blend = net.base().blend();
    if !matches!(blend.section(), Section::Chord)
        || net.across().is_some()
        || net.scale().is_none()
        || face.loops().len() != 1
        || face.uses().take(5).count() != 4
    {
        return None;
    }
    let tol = body.resolution().zone().mm();
    let mut stands = Vec::new();
    let mut sections = 0;
    let mut supports = [None; 2];
    for u in face.uses() {
        let edge = u.edge();
        if edge.fins().len() != 2 {
            return None;
        }
        let other = body.face(edge.fins().find(|fin| fin.face != id)?.face)?;
        let a = u.start();
        let b = u.end();
        // A section must join opposite rails. At a skew end the
        // uncut station can be the one on either rail.
        if let (Some((i, x)), Some((j, y))) = (
            foot(net, u.prev(), a.id(), tol),
            foot(net, u.next(), b.id(), tol),
        ) {
            if i == j {
                return None;
            }
            sections += 1;
            // A plane that fills the corner between the section and where the rails met. A wall
            // the section was cut into lies on the section's other side.
            if matches!(other.surface(), Surface::Plane(_)) {
                let inward = outward_normal(body, other.id())?
                    .1
                    .cross(a.point() - b.point());
                let within = (x.midpoint(y) - a.point().midpoint(b.point())).dot(inward);
                if within > 0.0 {
                    let bare = other.loops().len() == 1 && other.uses().take(4).count() == 3;
                    let tip = other.uses().take(3).map(Use::start).find(|v| {
                        bare && v.id() != a.id()
                            && v.id() != b.id()
                            && (v.point().distance(x) <= tol || v.point().distance(y) <= tol)
                    });
                    stands.push((other.id(), tip.map(Vertex::point)));
                }
            }
            continue;
        }
        // Each rail must still have its own placed original support.
        if !other.surface().is_analytic() {
            return None;
        }
        let bounds = other.bounding_box()?.union(face.bounding_box()?);
        for (seen, s) in supports.iter_mut().zip(blend.supports()) {
            if !s.surface().is_analytic() {
                return None;
            }
            let (placed, _) = s.surface().transformed(net.place()).ok()?;
            if scx_surface::same_surface(other.surface(), &placed, &bounds, body.resolution()) {
                if seen.replace(other.id()).is_some() {
                    return None;
                }
                break;
            }
        }
    }
    let [Some(a), Some(b)] = supports else {
        return None;
    };
    if a == b || sections != 2 {
        return None;
    }
    // The supports' own edge must have a closed form: beside an arc the round is a torus, and
    // the edge traced on it can come back with a sharp start, so such a pick stays refused.
    let plane = |f: FaceId| matches!(body.face(f).map(Face::surface), Some(Surface::Plane(_)));
    let round = |f: FaceId| matches!(body.face(f).map(Face::surface), Some(Surface::Cylinder(_)));
    if !(plane(a) && (plane(b) || round(b)) || round(a) && plane(b)) {
        return None;
    }
    Some(Chamfer {
        supports: [a, b],
        stands,
    })
}

/// Gives `each` the face of every fin of `edge`. Each fin is polled and charged before it is read,
/// whatever `each` makes of it: an edge can have any number of them.
fn across(
    edge: Edge<'_>,
    budget: &mut Budget,
    stop: &Stop,
    mut each: impl FnMut(FaceId),
) -> Result<(), LocalError> {
    for fin in edge.fins() {
        stop.check().map_err(|_| LocalError::Stopped)?;
        budget.charge(1).map_err(CurveError::Exhausted)?;
        each(fin.face);
    }
    Ok(())
}

/// [`across`] for every edge of `face`, `face` itself left out.
fn beside(
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
    mut each: impl FnMut(FaceId),
) -> Result<(), LocalError> {
    for u in face.uses() {
        across(u.edge(), budget, stop, |f| {
            if f != face.id() {
                each(f);
            }
        })?;
    }
    Ok(())
}

/// [`across`] for every edge at the vertex `at`.
fn star(
    at: Vertex<'_>,
    budget: &mut Budget,
    stop: &Stop,
    mut each: impl FnMut(FaceId),
) -> Result<(), LocalError> {
    for e in at.edges() {
        across(e, budget, stop, &mut each)?;
    }
    Ok(())
}

/// The faces beside the end `face` of a chamfer and those at the corner `tip` it closes in. A
/// pierced end has no tip, and any number of edges.
fn around(
    face: Face<'_>,
    tip: Option<Point3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut near = BTreeSet::new();
    beside(face, budget, stop, |f| {
        near.insert(f);
    })?;
    if let Some(tip) = tip {
        for v in face.uses().map(Use::start).filter(|v| v.point() == tip) {
            star(v, budget, stop, |f| {
                near.insert(f);
            })?;
        }
    }
    near.remove(&face.id());
    Ok(near)
}

/// Whether `face` is a chord chamfer, stored as its net.
fn is_chord(face: Face<'_>) -> bool {
    match face.surface() {
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(net) => matches!(net.base().blend().section(), Section::Chord),
            _ => false,
        },
        _ => false,
    }
}

/// The chord chamfers among a pick, and the ends of theirs that may go with them ([`chord_ends`]).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ChordEnds {
    /// The picked faces that are chord chamfers stored as nets.
    pub chamfers: BTreeSet<FaceId>,
    /// Their end triangles, not picked, that both faces beside the chamfer are proved to cover whole
    /// once they run on.
    pub covered: BTreeSet<FaceId>,
}

/// What a reader of a blend's own ends asks before it takes one of a chord chamfer's with a person's
/// pick: whoever takes it, it goes only where it is proved covered (rows `PF9761` and `PF9234`).
/// Nothing is deleted.
///
/// # Errors
///
/// A spent budget and a set stop.
pub fn chord_ends(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<ChordEnds, LocalError> {
    let picked = faces.iter().filter_map(|&f| body.face(f));
    let chamfers: BTreeSet<FaceId> = picked.filter(|f| is_chord(*f)).map(Face::id).collect();
    if chamfers.is_empty() {
        return Ok(ChordEnds::default());
    }
    let mut budget = cx.budget();
    let ends = super::counted(&mut budget, cx, |b, stop| {
        EndPanels::of(body, faces, &[], b, stop)
    })?;
    Ok(ChordEnds {
        chamfers,
        covered: ends.closing.into_keys().collect(),
    })
}

/// `refused`, the refusal of deleting `gone` from `body`, or where the gap that failed is that of a
/// chamfer with an end in `staying`, each with its chamfer, the refusal that names the two
/// ([`DeleteUnsupported::BevelEndStays`]). For a reader of a blend's own ends that left them where
/// they are ([`chord_ends`]). Nothing is deleted, and any other refusal, a spent budget, a stop or a
/// defect keeps its own name.
#[must_use]
pub fn name_ends_left(
    body: &Brep,
    gone: &[FaceId],
    staying: BTreeMap<FaceId, FaceId>,
    refused: LocalError,
    cx: &mut Cx<'_>,
) -> LocalError {
    let closing = BTreeMap::new();
    let ends = EndPanels { closing, staying };
    let mut budget = cx.budget();
    super::counted(&mut budget, cx, |b, stop| {
        ends.named(body, gone, refused, b, stop)
    })
}

/// Whether the chord chamfer `id` runs beside a face that is neither plane nor cylinder, as the
/// round along an arc, a torus: the edge that comes back there is a traced one ([`chamfer`]).
fn beside_traced(
    body: &Brep,
    id: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let Some(face) = body.face(id) else {
        return Ok(false);
    };
    let mut traced = false;
    if is_chord(face) {
        beside(face, budget, stop, |f| {
            traced |= !matches!(
                body.face(f).map(Face::surface),
                Some(Surface::Plane(_) | Surface::Cylinder(_) | Surface::Procedural(_))
            );
        })?;
    }
    Ok(traced)
}

/// The faces of `within` joined to those of `from` by shared edges, `from` with them.
fn joined(
    body: &Brep,
    from: BTreeSet<FaceId>,
    within: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut next: Vec<FaceId> = from.iter().copied().collect();
    let mut known = from;
    while let Some(face) = next.pop().and_then(|f| body.face(f)) {
        beside(face, budget, stop, |f| {
            if within.contains(&f) && known.insert(f) {
                next.push(f);
            }
        })?;
    }
    Ok(known)
}

/// The triangles at the ends of the chord chamfers in a pick that were not picked themselves.
#[derive(Default)]
pub(super) struct EndPanels {
    /// Those the supports are shown to close over, each with the point it closes in: they go
    /// with the pick.
    closing: BTreeMap<FaceId, Point3>,
    /// Those that stay, as nothing is shown of them, each with its chamfer: with a hole or an
    /// edge more of their own, or reaching past the supports.
    staying: BTreeMap<FaceId, FaceId>,
}

impl EndPanels {
    /// Those of the pick `faces`, which takes `caps` with it. A triangle is closed over by its
    /// chamfer's supports and in the corner it stands in, so where one of those faces goes too
    /// ([`around`]) it is none of these: the pick stays as it was. The balls a deletion adds at a
    /// round's end (`round_junction`) are spheres, and no support is one.
    ///
    /// A run of picked faces with a chamfer beside a traced edge ([`beside_traced`]) has none, at
    /// either end: such a pick stays as it was.
    ///
    /// # Errors
    ///
    /// The budget's end, and the stop.
    pub(super) fn of(
        body: &Brep,
        faces: &[FaceId],
        caps: &[FaceId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LocalError> {
        let picked: BTreeSet<FaceId> = faces.iter().copied().collect();
        let going: BTreeSet<FaceId> = picked.iter().chain(caps).copied().collect();
        budget
            .charge(picked.len() as u64)
            .map_err(CurveError::Exhausted)?;
        let mut found = Vec::new();
        for &by in &picked {
            stop.check().map_err(|_| LocalError::Stopped)?;
            if let Some(c) = chamfer(body, by) {
                // its supports' boxes were read
                for face in c.supports.iter().filter_map(|&f| body.face(f)) {
                    budget
                        .charge(face.uses().count() as u64)
                        .map_err(CurveError::Exhausted)?;
                }
                found.push((by, c));
            }
        }
        let mut ends = Self::default();
        if found.is_empty() {
            return Ok(ends);
        }
        let mut traced = BTreeSet::new();
        for &f in &picked {
            if beside_traced(body, f, budget, stop)? {
                traced.insert(f);
            }
        }
        let held = joined(body, traced, &picked, budget, stop)?;
        let mut needs: Vec<(FaceId, BTreeSet<FaceId>)> = Vec::new();
        for (by, c) in found {
            if held.contains(&by) {
                continue;
            }
            for (id, tip) in c.stands {
                let Some(face) = body.face(id).filter(|_| !picked.contains(&id)) else {
                    continue;
                };
                let [a, b] = c.supports;
                let mut need = around(face, tip, budget, stop)?;
                need.extend([a, b]);
                need.remove(&by);
                if !need.is_disjoint(&going) {
                    continue;
                }
                if let Some(tip) = tip
                    && closed_by(body, a, face, tip, budget, stop)?
                    && closed_by(body, b, face, tip, budget, stop)?
                {
                    ends.closing.insert(id, tip);
                    needs.push((id, need));
                } else {
                    ends.staying.insert(id, by);
                }
            }
        }
        // The triangles go too: one that another needs leaves that one where it is.
        let all: BTreeSet<FaceId> = ends.closing.keys().copied().collect();
        for (id, need) in needs {
            if !need.is_disjoint(&all) {
                ends.closing.remove(&id);
            }
        }
        let closing = &ends.closing;
        ends.staying.retain(|f, _| !closing.contains_key(f));
        Ok(ends)
    }

    /// `faces` and the triangles that go with them.
    pub(super) fn with(&self, faces: &[FaceId]) -> Vec<FaceId> {
        faces.iter().chain(self.closing.keys()).copied().collect()
    }

    /// Whether `face` closes with the pick.
    pub(super) fn closes(&self, face: FaceId) -> bool {
        self.closing.contains_key(&face)
    }

    /// `done`, the deletion of `picked` and these from `body`, with each that closed said: one
    /// [`FaceUsedUp`](scx_brep::op::WarningKind::FaceUsedUp), where it closed.
    pub(super) fn say(
        &self,
        mut done: Done<Deleted>,
        body: &Brep,
        picked: &[FaceId],
    ) -> Done<Deleted> {
        if self.closing.is_empty() {
            return done;
        }
        // Nothing moved, so no distance; each triangle is an event of its own.
        let closed = self.closing.iter().map(|(&face, p)| Closure {
            faces: vec![UsedUp {
                face,
                at: [p.x, p.y, p.z].map(Mm::new),
                met: Vec::new(),
                asked: None,
            }],
            after: None,
        });
        done.report.closed.extend(closed);
        done.say_used_up(body, picked)
    }

    /// `refused`, the refusal of deleting `gone`, or where the gap that failed is that of a
    /// chamfer with a triangle that stays, the refusal that names the two. Any other gap keeps
    /// its own cause.
    pub(super) fn named(
        &self,
        body: &Brep,
        gone: &[FaceId],
        refused: LocalError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> LocalError {
        if self.staying.is_empty() {
            return refused;
        }
        let gone: BTreeSet<FaceId> = gone.iter().copied().collect();
        for (&face, &by) in self.staying.iter().filter(|(f, _)| !gone.contains(f)) {
            match stopped_by(body, (face, by), &gone, &refused, budget, stop) {
                Ok(true) => return DeleteUnsupported::BevelEndStays { face, by }.into(),
                Ok(false) => {}
                Err(e) => return e,
            }
        }
        refused
    }
}

/// Whether `refused` is about the gap of the chamfer `by`, whose end `face` stays: at a corner of
/// either, met by `face`, or in the piece of `gone` the chamfer is in and no other.
fn stopped_by(
    body: &Brep,
    (face, by): (FaceId, FaceId),
    gone: &BTreeSet<FaceId>,
    refused: &LocalError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let piece = match refused {
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::PatchIntersectsFace {
            face: met,
        }))
        | LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::Surface { face: met })) => {
            return Ok(*met == face);
        }
        LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::MeetsOtherFaces {
            faces,
        })) => return Ok(faces.contains(&face)),
        LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::Junction { vertex })) => {
            let at = |f: Face<'_>| f.uses().any(|u| u.edge().ends().contains(vertex));
            return Ok([face, by].iter().any(|&f| body.face(f).is_some_and(at)));
        }
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            faces, ..
        }))
        | LocalError::Unsupported(LocalCause::Delete(
            DeleteUnsupported::NeighbourCount { faces, .. }
            | DeleteUnsupported::MixedLoops { faces }
            | DeleteUnsupported::Ambiguous { faces },
        )) => faces,
        _ => return Ok(false),
    };
    if !piece.contains(&by) {
        return Ok(false);
    }
    let own = joined(body, BTreeSet::from([by]), gone, budget, stop)?;
    Ok(piece.iter().all(|f| own.contains(f)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{Cx, PlainCx};
    use scx_curve::Circle;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    fn block(low: Point3, [x, y, z]: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let at = Frame::new(low, Vec3::Z, Vec3::X).unwrap();
        let side = [x, y, z].map(Length::from_mm);
        scx_make::block(&at, side, cx).unwrap().body
    }

    fn face(b: &Brep, test: impl Fn(&Surface, Vec3) -> bool) -> FaceId {
        let mut all = b.faces();
        all.find(|f| test(f.surface(), outward_normal(b, f.id()).unwrap().1))
            .unwrap()
            .id()
    }

    /// An arc that bows a hair more than the zone past the cap at height `h`, its ends under it:
    /// far up, its rounded control points read as within. One that stays within is covered there.
    #[test]
    fn an_arc_a_hair_past_the_zone_is_not_covered_however_far_up() {
        for h in [0., 524_288., 4_294_967_296.] {
            let doc = Document::default();
            let mut pc = PlainCx::new();
            let cx = &mut pc.cx(&doc);
            let b = block(Point3::new(-5., -5., h - 8.), [10., 10., 8.], cx);
            let cap = face(&b, |_, n| n.z > 0.9);
            for (r, inside) in [(1.000_010_000_005, false), (1.000_005, true)] {
                let at = Frame::new(Point3::new(0., 0., h - 1.), Vec3::Y, Vec3::Z).unwrap();
                let arc = Circle::new(at, Length::from_mm(r), Sense::Forward).unwrap();
                let arc = Curve::Circle(arc);
                let over = Extent1d::new(-scx_num::fmath::acos(1. / r), 0.1).unwrap();
                let (tip, end) = (arc.point(over.min()), arc.point(over.max()));
                let corners = [tip, end, Point3::new(-0.2, 0., h)];
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let edges = [(&arc, over, false)];
                let is = covered(&b, cap, (tip, &corners), &edges, &mut budget, &stop);
                assert_eq!(is.unwrap(), inside, "h {h} r {r}");
            }
        }
    }

    /// A right prism on the regular `n`-gon of radius 3 about Z, from `low` to `high`, or with
    /// `point` the pyramid on it with its tip `high` up.
    fn on_ring(n: usize, low: f64, high: f64, point: bool, cx: &mut Cx<'_>) -> Brep {
        let at = |i: usize, z: f64| {
            let (y, x) = scx_num::fmath::sin_cos(core::f64::consts::TAU * i as f64 / n as f64);
            Point3::new(3. * x, 3. * y, z)
        };
        let mut points: Vec<Point3> = (0..n).map(|i| at(i, low)).collect();
        let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect()];
        if point {
            points.push(Point3::new(0., 0., high));
            rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n]));
        } else {
            points.extend((0..n).map(|i| at(i, high)));
            rings.push((n..2 * n).collect());
            rings.extend((0..n).map(|i| vec![i, (i + 1) % n, (i + 1) % n + n, i + n]));
        }
        scx_make::polyhedron(&points, &rings, cx).unwrap().body
    }

    /// The walk round an end ends within one fin of its budget and of the stop, along a pierced
    /// end's long inner rim and at a corner where many faces meet.
    #[test]
    fn the_walk_round_an_end_stops_within_one_fin() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let (free, set) = (Stop::new(), Stop::new());
        set.set();

        let b = block(Point3::new(-10., -10., 0.), [20., 20., 10.], cx);
        let pin = on_ring(100, -1., 11., false, cx);
        let cut = scx_boolean::BooleanOp::Subtract;
        let b = scx_boolean::boolean(&b, &pin, cut, cx).unwrap().body;
        let end = b.face(face(&b, |_, n| n.z > 0.9)).unwrap();
        let mut full = Budget::unlimited();
        let near = around(end, None, &mut full, &free).unwrap();
        assert_eq!((near.len(), full.used()), (104, 208));
        let mut short = Budget::new(50);
        let e = around(end, None, &mut short, &free).unwrap_err();
        assert!(e.spent());
        assert_eq!(short.used(), 51);
        let mut none = Budget::unlimited();
        let e = around(end, None, &mut none, &set).unwrap_err();
        assert!(matches!(e, LocalError::Stopped));
        assert_eq!(none.used(), 0);

        let b = on_ring(100, 0., 5., true, cx);
        let top = Point3::new(0., 0., 5.);
        let side = b.faces().find(|f| f.uses().count() == 3).unwrap();
        let mut full = Budget::unlimited();
        let near = around(side, Some(top), &mut full, &free).unwrap();
        assert_eq!((near.len(), full.used()), (100, 6 + 200));
        let mut short = Budget::new(50);
        let e = around(side, Some(top), &mut short, &free).unwrap_err();
        assert!(e.spent());
        assert_eq!(short.used(), 51);
        let at = b.vertices().find(|v| v.point() == top).unwrap();
        let mut none = Budget::unlimited();
        let e = star(at, &mut none, &set, |_| panic!("read past the stop")).unwrap_err();
        assert!(matches!(e, LocalError::Stopped));
        assert_eq!(none.used(), 0);
    }

    /// A flat whose edge on a hole's wall runs the long way round holds the hole, though all
    /// three corners are past the wall's tangent plane.
    #[test]
    fn a_flat_round_a_hole_is_not_covered_by_its_wall() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let b = block(Point3::new(-10., -10., 0.), [20., 20., 10.], cx);
        let r = Length::from_mm(3.);
        let pin = scx_make::cylinder(&Frame::WORLD, r, Length::from_mm(10.), cx).unwrap();
        let cut = scx_boolean::BooleanOp::Subtract;
        let b = scx_boolean::boolean(&b, &pin.body, cut, cx).unwrap().body;
        let wall = face(&b, |s, _| matches!(s, Surface::Cylinder(_)));
        let at = Frame::new(Point3::new(0., 0., 5.), Vec3::Z, Vec3::X).unwrap();
        let arc = Curve::Circle(Circle::new(at, r, Sense::Forward).unwrap());
        let over = Extent1d::new(0.001, core::f64::consts::TAU).unwrap();
        let tip = Point3::new(3., 0., 5.);
        let corners = [tip, arc.point(0.001), Point3::new(3.000_000_012, 0.006, 5.)];
        assert_eq!(
            covers_hull(&b, wall, &corners.map(|p| (p, 0.)), tip),
            Some(true)
        );
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let edges = [(&arc, over, true)];
        let is = covered(&b, wall, (tip, &corners), &edges, &mut budget, &stop);
        assert!(!is.unwrap());
        // The walk is charged, and ends with the budget and the stop.
        let edges = [(&arc, over, false)];
        let mut none = Budget::new(3);
        let is = covered(&b, wall, (tip, &corners), &edges, &mut none, &stop);
        assert!(is.unwrap_err().spent());
        stop.set();
        let is = covered(&b, wall, (tip, &corners), &edges, &mut budget, &stop);
        assert!(matches!(is, Err(LocalError::Stopped)));
    }
}
